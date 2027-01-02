//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once


// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <unordered_map>
#include <vector>

// Project includes
#include "includes/variables.h"
#include "solving_strategies/schemes/residual_based_implicit_time_scheme.h"
#include "utilities/openmp_utils.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

namespace Kratos
{

/**
 * @class DampingVelocityInterface
 * @ingroup StructuralMechanicsApplication
 * @brief What a builder needs of a scheme to add more damping forces, C v
 */
class DampingVelocityInterface
{
public:
    virtual ~DampingVelocityInterface() = default;

    /// Velocity in the equilibrium equation of the step
    virtual double GetDampingVelocity(const Dof<double>& rDof) const = 0;

    /// Velocity at the end of the step, or at the end of an older one
    virtual double GetVelocity(const Dof<double>& rDof, const std::size_t Step) const = 0;

    /// Derivative of the velocity of the equilibrium with respect to the displacement of the end of the step
    virtual double GetDampingVelocityDerivative() const = 0;
};

/**
 * @class StructuralDynamicsScheme
 * @ingroup StructuralMechanicsApplication
 * @brief Implicit integration in time with controlled dissipation of the high frequencies, for displacements and rotations
 * @details The methods, all of second order, are:
 *
 * - "generalized_alpha": J. Chung, G.M. Hulbert, A time integration algorithm for structural dynamics with improved numerical dissipation: the generalized-alpha method, Journal of Applied Mechanics 60, 1993. The equilibrium of the step is
 *       M ((1 - am) a_n+1 + am a_n) + C ((1 - af) v_n+1 + af v_n) = (1 - af) R_n+1 + af R_n,     R: external forces minus the ones of the stresses
 *   with Newmark's formulas and am = (2 r - 1) / (r + 1), af = r / (r + 1). r, "spectral_radius", between 0 and 1, is the one for infinite frequencies: 1 does not dissipate, and 0 removes them in one step.
 *   Displacements and velocities are of second order, and ACCELERATION is the one of the time t_n+1 - (af - am) dt.
 *   R is an average of forces, and not the force of an average displacement, so the laws only see the states of the steps.
 * - "hht": am = 0, af = (1 - r) / (1 + r), r between 0.5 and 1. H.M. Hilber, T.J.R. Hughes, R.L. Taylor, Improved numerical dissipation for time integration algorithms in structural dynamics, 1977
 * - "bossak": af = 0, am = (r - 1) / (r + 1). W.L. Wood, M. Bossak, O.C. Zienkiewicz, An alpha modification of Newmark's method, 1980
 * - "newmark": average acceleration
 * - "tr_bdf2": R.E. Bank et al., Transient simulation of silicon devices and circuits, 1985, and K.J. Bathe, M.M.I. Baig, On a composite implicit time integration procedure for nonlinear dynamics, 2005. A step is made by two steps of Kratos,
 *   the first one, with the trapezoidal rule, of (2 - sqrt(2)) dt, and the second one, of the rest, with the backward differences of second order (see GetFractionOfFirstStage). It removes the infinite frequencies. GetErrorEstimate gives
 *   the local error, for an adaptive step.
 *
 * The first step of the methods with af > 0 needs R_0, and it is taken from the initial accelerations and velocities, M a_0 + C v_0.
 * With nonlinear dampers (elements whose matrix C is the derivative of their force) the forces of the end of each step are the ones that enter in the average.
 * The formulas are also applied to ROTATION, ANGULAR_VELOCITY and ANGULAR_ACCELERATION. Velocities and accelerations can be prescribed if they have degrees of freedom.
 */
template<class TSparseSpace, class TDenseSpace>
class StructuralDynamicsScheme
    : public ResidualBasedImplicitTimeScheme<TSparseSpace, TDenseSpace>,
      public DampingVelocityInterface
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(StructuralDynamicsScheme);

    using BaseType = Scheme<TSparseSpace, TDenseSpace>;
    using ImplicitBaseType = ResidualBasedImplicitTimeScheme<TSparseSpace, TDenseSpace>;
    using ClassType = StructuralDynamicsScheme<TSparseSpace, TDenseSpace>;
    using DofsArrayType = typename ImplicitBaseType::DofsArrayType;
    using TSystemMatrixType = typename ImplicitBaseType::TSystemMatrixType;
    using TSystemVectorType = typename ImplicitBaseType::TSystemVectorType;
    using LocalSystemVectorType = typename ImplicitBaseType::LocalSystemVectorType;
    using LocalSystemMatrixType = typename ImplicitBaseType::LocalSystemMatrixType;
    using IndexType = std::size_t;

    enum class Method { GeneralizedAlpha, TRBDF2 };

    explicit StructuralDynamicsScheme(Parameters ThisParameters)
        : ImplicitBaseType()
    {
        KRATOS_TRY

        ThisParameters = this->ValidateAndAssignParameters(ThisParameters, GetDefaultParameters());
        this->AssignSettings(ThisParameters);
        const std::size_t number_of_threads = ParallelUtilities::GetNumThreads();
        mCurrent.resize(number_of_threads);
        mPrevious.resize(number_of_threads);

        KRATOS_CATCH("")
    }

    /// The copy has the same parameters, and it does not have the forces and times of the last step
    explicit StructuralDynamicsScheme(StructuralDynamicsScheme& rOther)
        : ImplicitBaseType(rOther),
          mMethod(rOther.mMethod),
          mAlphaM(rOther.mAlphaM),
          mAlphaF(rOther.mAlphaF),
          mBeta(rOther.mBeta),
          mGamma(rOther.mGamma),
          mCurrent(rOther.mCurrent),
          mPrevious(rOther.mPrevious)
    {
    }

    typename BaseType::Pointer Clone() override { return Kratos::make_shared<ClassType>(*this); }

    typename BaseType::Pointer Create(Parameters ThisParameters) const override { return Kratos::make_shared<ClassType>(ThisParameters); }

    /// Part of the time step of "tr_bdf2" that is the first stage
    static double GetFractionOfFirstStage() { return 2.0 - std::sqrt(2.0); }

    /// If the next step of Kratos is the first stage of "tr_bdf2"
    bool NextStageIsFirst() const { return !mIsSecondStage; }

    /// Estimation of the local error of the last complete step of "tr_bdf2", relative to the largest displacement and velocity
    double GetErrorEstimate() const { return mErrorEstimate; }

    /// The parameters am, af, beta and gamma
    std::array<double, 4> GetCoefficients() const { return {mAlphaM, mAlphaF, mBeta, mGamma}; }

    void InitializeSolutionStep(
        ModelPart& rModelPart,
        TSystemMatrixType& rA,
        TSystemVectorType& rDx,
        TSystemVectorType& rb) override
    {
        KRATOS_TRY

        ImplicitBaseType::InitializeSolutionStep(rModelPart, rA, rDx, rb);
        CalculateStepCoefficients(rModelPart.GetProcessInfo());
        SetVariables(rModelPart);

        // The equations are for the displacements, so they are also fixed with a prescribed velocity or acceleration
        block_for_each(rModelPart.Nodes(), [this](Node& rNode) {
            for (const auto& r_variables : mVariables) {
                const auto& [p_displacement, p_velocity, p_acceleration] = r_variables;
                if (rNode.HasDofFor(*p_displacement) && ((rNode.HasDofFor(*p_acceleration) && rNode.IsFixed(*p_acceleration)) || (rNode.HasDofFor(*p_velocity) && rNode.IsFixed(*p_velocity)))) rNode.Fix(*p_displacement);
            }
        });

        KRATOS_CATCH("")
    }

    void Predict(
        ModelPart& rModelPart,
        DofsArrayType& rDofSet,
        TSystemMatrixType& rA,
        TSystemVectorType& rDx,
        TSystemVectorType& rb) override
    {
        KRATOS_TRY

        const double delta_time = rModelPart.GetProcessInfo()[DELTA_TIME];
        CalculateStepCoefficients(rModelPart.GetProcessInfo());
        SetVariables(rModelPart);
        block_for_each(rModelPart.Nodes(), [&](Node& rNode) {
            for (const auto& r_variables : mVariables) {
                const auto& [p_displacement, p_velocity, p_acceleration] = r_variables;
                if (!rNode.HasDofFor(*p_displacement)) continue;
                double& r_displacement = rNode.FastGetSolutionStepValue(*p_displacement);
                const auto [velocity, acceleration] = CalculateHistory(rNode, r_variables);
                if (rNode.HasDofFor(*p_acceleration) && rNode.IsFixed(*p_acceleration)) {
                    r_displacement = (rNode.FastGetSolutionStepValue(*p_acceleration) - acceleration) / mAcceleration;
                } else if (rNode.HasDofFor(*p_velocity) && rNode.IsFixed(*p_velocity)) {
                    r_displacement = (rNode.FastGetSolutionStepValue(*p_velocity) - velocity) / mVelocity;
                } else if (!rNode.IsFixed(*p_displacement)) {
                    r_displacement = rNode.FastGetSolutionStepValue(*p_displacement, 1) + delta_time * (rNode.FastGetSolutionStepValue(*p_velocity, 1) + 0.5 * delta_time * rNode.FastGetSolutionStepValue(*p_acceleration, 1));
                }
            }
        });
        UpdateDerivatives(rModelPart);

        KRATOS_CATCH("")
    }

    void Update(
        ModelPart& rModelPart,
        DofsArrayType& rDofSet,
        TSystemMatrixType& rA,
        TSystemVectorType& rDx,
        TSystemVectorType& rb) override
    {
        KRATOS_TRY

        mpDofUpdater->UpdateDofs(rDofSet, rDx);
        UpdateDerivatives(rModelPart);

        KRATOS_CATCH("")
    }

    void FinalizeSolutionStep(
        ModelPart& rModelPart,
        TSystemMatrixType& rA,
        TSystemVectorType& rDx,
        TSystemVectorType& rb) override
    {
        KRATOS_TRY

        // Before the laws are finalized
        if (mAlphaF > 0.0) {
            StoreResiduals(rModelPart.Elements(), mElementResiduals, rModelPart.GetProcessInfo());
            StoreResiduals(rModelPart.Conditions(), mConditionResiduals, rModelPart.GetProcessInfo());
            mHasPreviousResiduals = true;
        }
        if (mMethod == Method::TRBDF2) {
            if (mIsSecondStage) CalculateErrorEstimate(rModelPart);
            mPreviousDeltaTime = rModelPart.GetProcessInfo()[DELTA_TIME];
            mIsSecondStage = !mIsSecondStage;
        }
        ImplicitBaseType::FinalizeSolutionStep(rModelPart, rA, rDx, rb);

        KRATOS_CATCH("")
    }

    int Check(const ModelPart& rModelPart) const override
    {
        KRATOS_TRY

        const int error = ImplicitBaseType::Check(rModelPart);
        if (error != 0) return error;
        for (const auto& r_node : rModelPart.Nodes()) {
            KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DISPLACEMENT, r_node)
            KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(VELOCITY, r_node)
            KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(ACCELERATION, r_node)
            if (r_node.HasDofFor(ROTATION_X) || r_node.HasDofFor(ROTATION_Z)) {
                KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(ANGULAR_VELOCITY, r_node)
                KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(ANGULAR_ACCELERATION, r_node)
            }
        }
        const std::size_t buffer_size = mMethod == Method::TRBDF2 ? 3 : 2;
        KRATOS_ERROR_IF(rModelPart.GetBufferSize() < buffer_size) << "The buffer size must be at least " << buffer_size << ", and it is " << rModelPart.GetBufferSize() << "." << std::endl;
        return 0;

        KRATOS_CATCH("")
    }

    void Clear() override
    {
        mpDofUpdater->Clear();
        mElementResiduals.clear();
        mConditionResiduals.clear();
        mHasPreviousResiduals = false;
    }

    Parameters GetDefaultParameters() const override
    {
        Parameters default_parameters(R"({
            "name"            : "structural_dynamics_scheme",
            "method"          : "generalized_alpha",
            "spectral_radius" : 0.8
        })");
        default_parameters.RecursivelyAddMissingParameters(ImplicitBaseType::GetDefaultParameters());
        return default_parameters;
    }

    static std::string Name() { return "structural_dynamics_scheme"; }

    double GetVelocity(const Dof<double>& rDof, const std::size_t Step) const override
    {
        for (const auto& r_variables : mVariables) {
            if (rDof.GetVariable() == *r_variables[0]) return const_cast<Dof<double>&>(rDof).GetSolutionStepsData()->FastGetValue(*r_variables[1], Step);
        }
        return 0.0;
    }

    double GetDampingVelocity(const Dof<double>& rDof) const override
    {
        // In the first step the old damping force is also in the old residual, M a_0 + C v_0
        if (mAlphaF == 0.0 || !mHasPreviousResiduals) return (1.0 - mAlphaF) * GetVelocity(rDof, 0);
        return (1.0 - mAlphaF) * GetVelocity(rDof, 0) + mAlphaF * GetVelocity(rDof, 1);
    }

    double GetDampingVelocityDerivative() const override { return (1.0 - mAlphaF) * mVelocity; }

    std::string Info() const override { return "StructuralDynamicsScheme"; }

    void PrintInfo(std::ostream& rOStream) const override { rOStream << Info(); }

    void PrintData(std::ostream& rOStream) const override { rOStream << "am = " << mAlphaM << ", af = " << mAlphaF << ", beta = " << mBeta << ", gamma = " << mGamma; }

protected:
    void AssignSettings(const Parameters ThisParameters) override
    {
        KRATOS_TRY

        ImplicitBaseType::AssignSettings(ThisParameters);
        const std::string method = ThisParameters["method"].GetString();
        const double r = ThisParameters["spectral_radius"].GetDouble();
        KRATOS_ERROR_IF(r < 0.0 || r > 1.0) << "\"spectral_radius\" must be between 0 and 1, and it is " << r << "." << std::endl;
        mAlphaM = 0.0;
        mAlphaF = 0.0;
        mMethod = Method::GeneralizedAlpha;
        if (method == "generalized_alpha") {
            mAlphaM = (2.0 * r - 1.0) / (r + 1.0);
            mAlphaF = r / (r + 1.0);
        } else if (method == "hht") {
            KRATOS_ERROR_IF(r < 0.5) << "\"spectral_radius\" must be between 0.5 and 1 in the method \"hht\", and it is " << r << "." << std::endl;
            mAlphaF = (1.0 - r) / (1.0 + r);
        } else if (method == "bossak") {
            mAlphaM = (r - 1.0) / (r + 1.0);
        } else if (method == "tr_bdf2") {
            mMethod = Method::TRBDF2;
        } else {
            KRATOS_ERROR_IF_NOT(method == "newmark") << "Unknown method \"" << method << "\". The options are \"generalized_alpha\", \"hht\", \"bossak\", \"newmark\" and \"tr_bdf2\"." << std::endl;
        }
        mGamma = 0.5 - mAlphaM + mAlphaF;
        mBeta = 0.25 * (1.0 - mAlphaM + mAlphaF) * (1.0 - mAlphaM + mAlphaF);

        KRATOS_CATCH("")
    }

    /// (1 - af) K + (1 - am) ca M + (1 - af) cv C
    void AddDynamicsToLHS(
        LocalSystemMatrixType& rLHSContribution,
        LocalSystemMatrixType& rD,
        LocalSystemMatrixType& rM,
        const ProcessInfo& rCurrentProcessInfo) override
    {
        if (mAlphaF > 0.0) rLHSContribution *= 1.0 - mAlphaF;
        if (rM.size1() != 0) noalias(rLHSContribution) += (1.0 - mAlphaM) * mAcceleration * rM;
        if (rD.size1() != 0) noalias(rLHSContribution) += (1.0 - mAlphaF) * mVelocity * rD;
    }

    void AddDynamicsToRHS(
        Element& rElement,
        LocalSystemVectorType& rRHSContribution,
        LocalSystemMatrixType& rD,
        LocalSystemMatrixType& rM,
        const ProcessInfo& rCurrentProcessInfo) override
    {
        AddDynamicForces(rElement, mElementResiduals, rRHSContribution, rD, rM);
    }

    void AddDynamicsToRHS(
        Condition& rCondition,
        LocalSystemVectorType& rRHSContribution,
        LocalSystemMatrixType& rD,
        LocalSystemMatrixType& rM,
        const ProcessInfo& rCurrentProcessInfo) override
    {
        AddDynamicForces(rCondition, mConditionResiduals, rRHSContribution, rD, rM);
    }

private:
    using VariablesType = std::array<const Variable<double>*, 3>;
    using ResidualsType = std::unordered_map<IndexType, Vector>;

    Method mMethod = Method::GeneralizedAlpha;
    double mAlphaM = 0.0, mAlphaF = 0.0, mBeta = 0.25, mGamma = 0.5;

    /// v = mVelocity u + sum_k (mVelocityHistory[k] . (u, v, a) of the step n - k), and the same for the acceleration
    double mVelocity = 0.0, mAcceleration = 0.0;
    std::array<std::array<double, 3>, 2> mVelocityHistory{}, mAccelerationHistory{};

    bool mIsSecondStage = false;
    double mPreviousDeltaTime = 0.0, mErrorEstimate = 0.0, mLargestDisplacement = 0.0, mLargestVelocity = 0.0;

    std::vector<VariablesType> mVariables;      /// Displacement, velocity and acceleration, for each component
    ResidualsType mElementResiduals, mConditionResiduals;   /// R_n - C v_n, by id
    bool mHasPreviousResiduals = false;
    std::vector<Vector> mCurrent, mPrevious;    /// For each thread

    typename TSparseSpace::DofUpdaterPointerType mpDofUpdater = TSparseSpace::CreateDofUpdater();

    void SetVariables(const ModelPart& rModelPart)
    {
        if (!mVariables.empty()) return;
        mVariables = {{&DISPLACEMENT_X, &VELOCITY_X, &ACCELERATION_X}, {&DISPLACEMENT_Y, &VELOCITY_Y, &ACCELERATION_Y}, {&DISPLACEMENT_Z, &VELOCITY_Z, &ACCELERATION_Z}};
        if (rModelPart.HasNodalSolutionStepVariable(ROTATION) && rModelPart.HasNodalSolutionStepVariable(ANGULAR_VELOCITY) && rModelPart.HasNodalSolutionStepVariable(ANGULAR_ACCELERATION)) {
            mVariables.push_back({&ROTATION_X, &ANGULAR_VELOCITY_X, &ANGULAR_ACCELERATION_X});
            mVariables.push_back({&ROTATION_Y, &ANGULAR_VELOCITY_Y, &ANGULAR_ACCELERATION_Y});
            mVariables.push_back({&ROTATION_Z, &ANGULAR_VELOCITY_Z, &ANGULAR_ACCELERATION_Z});
        }
    }

    void CalculateStepCoefficients(const ProcessInfo& rProcessInfo)
    {
        const double h = rProcessInfo[DELTA_TIME];
        mVelocityHistory = {};
        mAccelerationHistory = {};
        if (mMethod == Method::TRBDF2 && mIsSecondStage) {
            // Backward differences with two different steps, applied twice
            const double g = mPreviousDeltaTime;
            const double c0 = (2.0 * h + g) / (h * (h + g)), c1 = -(h + g) / (h * g), c2 = h / (g * (h + g));
            mVelocity = c0;
            mVelocityHistory = {{{c1, 0.0, 0.0}, {c2, 0.0, 0.0}}};
            mAcceleration = c0 * c0;
            mAccelerationHistory = {{{c0 * c1, c1, 0.0}, {c0 * c2, c2, 0.0}}};
        } else {
            mAcceleration = 1.0 / (mBeta * h * h);
            mAccelerationHistory[0] = {-mAcceleration, -1.0 / (mBeta * h), 1.0 - 0.5 / mBeta};
            mVelocity = mGamma / (mBeta * h);
            mVelocityHistory[0] = {-mVelocity, 1.0 - mGamma / mBeta, h * (1.0 - 0.5 * mGamma / mBeta)};
        }
    }

    std::pair<double, double> CalculateHistory(
        const Node& rNode,
        const VariablesType& rVariables) const
    {
        double velocity = 0.0, acceleration = 0.0;
        const IndexType number_of_steps = mMethod == Method::TRBDF2 && mIsSecondStage ? 2 : 1;
        for (IndexType k = 0; k < number_of_steps; ++k) {
            for (IndexType i = 0; i < 3; ++i) {
                const double value = rNode.FastGetSolutionStepValue(*rVariables[i], k + 1);
                velocity += mVelocityHistory[k][i] * value;
                acceleration += mAccelerationHistory[k][i] * value;
            }
        }
        return {velocity, acceleration};
    }

    void UpdateDerivatives(ModelPart& rModelPart)
    {
        block_for_each(rModelPart.Nodes(), [this](Node& rNode) {
            for (const auto& r_variables : mVariables) {
                const double displacement = rNode.FastGetSolutionStepValue(*r_variables[0]);
                const auto history = CalculateHistory(rNode, r_variables);
                rNode.FastGetSolutionStepValue(*r_variables[1]) = mVelocity * displacement + history.first;
                rNode.FastGetSolutionStepValue(*r_variables[2]) = mAcceleration * displacement + history.second;
            }
        });
    }

    template<class TEntity>
    void AddDynamicForces(
        const TEntity& rEntity,
        const ResidualsType& rResiduals,
        LocalSystemVectorType& rRHSContribution,
        const LocalSystemMatrixType& rD,
        const LocalSystemMatrixType& rM)
    {
        const IndexType thread = OpenMPUtils::ThisThread();
        Vector& r_current = mCurrent[thread];
        Vector& r_previous = mPrevious[thread];
        if (mAlphaF > 0.0) {
            rRHSContribution *= 1.0 - mAlphaF;
            if (mHasPreviousResiduals) {
                // New entities, like the ones of the contact, did not have any force
                const auto it = rResiduals.find(rEntity.Id());
                if (it != rResiduals.end() && it->second.size() == rRHSContribution.size()) noalias(rRHSContribution) += mAlphaF * it->second;
            } else if (rM.size1() != 0) {
                // R_0 - C v_0 = M a_0
                rEntity.GetSecondDerivativesVector(r_previous, 1);
                noalias(rRHSContribution) += mAlphaF * prod(rM, r_previous);
            }
        }
        if (rM.size1() != 0) {
            rEntity.GetSecondDerivativesVector(r_current, 0);
            if (mAlphaM != 0.0) {
                rEntity.GetSecondDerivativesVector(r_previous, 1);
                r_current = (1.0 - mAlphaM) * r_current + mAlphaM * r_previous;
            }
            noalias(rRHSContribution) -= prod(rM, r_current);
        }
        if (rD.size1() != 0) {
            // The old one is in the stored residual, because the matrix can change: with nonlinear dampers, C v is not their force
            rEntity.GetFirstDerivativesVector(r_current, 0);
            noalias(rRHSContribution) -= (1.0 - mAlphaF) * prod(rD, r_current);
        }
    }

    template<class TContainer>
    void StoreResiduals(
        TContainer& rEntities,
        ResidualsType& rResiduals,
        const ProcessInfo& rProcessInfo) const
    {
        rResiduals.clear();
        rResiduals.reserve(rEntities.size());
        for (const auto& r_entity : rEntities) if (r_entity.IsActive()) rResiduals[r_entity.Id()];
        struct LocalData { LocalSystemMatrixType Damping; Vector Velocity; };
        block_for_each(rEntities, LocalData(), [&](auto& rEntity, LocalData& rData) {
            if (!rEntity.IsActive()) return;
            Vector& r_residual = rResiduals.find(rEntity.Id())->second;
            rEntity.CalculateRightHandSide(r_residual, rProcessInfo);
            rEntity.CalculateDampingMatrix(rData.Damping, rProcessInfo);
            if (rData.Damping.size1() == 0) return;
            rEntity.GetFirstDerivativesVector(rData.Velocity, 0);
            noalias(r_residual) -= prod(rData.Damping, rData.Velocity);
        });
    }

    void CalculateErrorEstimate(const ModelPart& rModelPart)
    {
        // Error of a step: C H^3 y''', where y''' is taken from the derivatives in the three times
        const double h = rModelPart.GetProcessInfo()[DELTA_TIME], total = h + mPreviousDeltaTime, c = mPreviousDeltaTime / total;
        const double factor = 2.0 * total * (-3.0 * c * c + 4.0 * c - 2.0) / (12.0 * (2.0 - c));
        using Reduction = CombinedReduction<SumReduction<double>, SumReduction<double>, SumReduction<double>, SumReduction<double>>;
        const auto sums = block_for_each<Reduction>(rModelPart.Nodes(), [&](const Node& rNode) {
            std::array<double, 4> local{};
            for (const auto& r_variables : mVariables) {
                if (!rNode.HasDofFor(*r_variables[0]) || rNode.IsFixed(*r_variables[0])) continue;
                for (IndexType i = 0; i < 2; ++i) {
                    const auto& r_derivative = *r_variables[i + 1];
                    const double error = factor * (rNode.FastGetSolutionStepValue(r_derivative, 2) / c - rNode.FastGetSolutionStepValue(r_derivative, 1) / (c * (1.0 - c)) + rNode.FastGetSolutionStepValue(r_derivative) / (1.0 - c));
                    const double value = rNode.FastGetSolutionStepValue(*r_variables[i]);
                    local[i] += error * error;
                    local[i + 2] += value * value;
                }
            }
            return std::make_tuple(local[0], local[1], local[2], local[3]);
        });
        mLargestDisplacement = std::max(mLargestDisplacement, std::sqrt(std::get<2>(sums)));
        mLargestVelocity = std::max(mLargestVelocity, std::sqrt(std::get<3>(sums)));
        const auto divide = [](const double A, const double B) { return B > 0.0 ? A / B : 0.0; };
        mErrorEstimate = std::max(divide(std::sqrt(std::get<0>(sums)), mLargestDisplacement), divide(std::sqrt(std::get<1>(sums)), mLargestVelocity));
    }
};

} // namespace Kratos
