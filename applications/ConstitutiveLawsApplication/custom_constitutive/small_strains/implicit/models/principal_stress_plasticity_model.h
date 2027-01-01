// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: ConstitutiveLawsApplication/license.txt
//

#pragma once

// System includes
#include <algorithm>
#include <array>
#include <cmath>

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"
#include "custom_constitutive/small_strains/implicit/models/principal_stress_criteria.h"
#include "custom_utilities/dual_number.h"
#include "custom_utilities/local_newton_solver.h"
#include "custom_utilities/voigt_operations.h"

namespace Kratos
{

/**
 * @class PrincipalStressPlasticityModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Plasticity with an isotropic criterion written with the principal stresses, for SmallStrainImplicitLaw
 * @details With isotropic elasticity and isotropic flow the principal directions of the elastic strain do not change in the return, so it is done with the
 * three principal stresses. Here they are compressions, sorted from the largest to the smallest one: s_1 >= s_2 >= s_3.
 *
 * If the criterion has corners, it is a function of s_1 and s_3, and the same function applies to each pair of stresses. The return is to the face (s_1, s_3), to the edge s_1 = s_2 with the
 * faces (s_1, s_3) and (s_2, s_3), to the edge s_2 = s_3 with the faces (s_1, s_3) and (s_1, s_2), or to the apex s_1 = s_2 = s_3. Each option is solved
 * with the exact derivatives, and the first one which is admissible is the solution. The ideas are in J. Clausen, L. Damkilde, An exact implementation of the Hoek-Brown criterion for
 * elasto-plastic finite element calculations, Int. J. Rock Mech. Min. Sci. 45, 2008. Without corners there are only the surface and, if the flow has no volume, the apex.
 *
 * The softening depends on the equivalent plastic strain, with the increments sqrt(2/3 deps_p : deps_p).
 *
 * The state has the elastic strain and the equivalent plastic strain.
 * @tparam TCriterion HoekBrownCriterion, MohrCoulombCriterion or SmoothMohrCoulombCriterion
 */
template<class TCriterion>
class PrincipalStressPlasticityModel
{
public:
    static constexpr bool IntegratesItself = true;
    /// STRENGTH_REDUCTION_FACTOR divides the shear strength
    static constexpr bool HasStrengthReduction = true;
    static constexpr std::size_t StrainSize = 6;
    static constexpr std::size_t StateSize = 7;

    using StrainType = std::array<double, StrainSize>;
    using StateType = std::array<double, StateSize>;
    using StateStrainMatrixType = std::array<StrainType, StateSize>;

    explicit PrincipalStressPlasticityModel(ConstitutiveLaw::Parameters& rValues)
        : mCriterion(rValues)
    {
        ImplicitModelUtilities::CalculateElasticModuli(rValues, mBulkModulus, mShearModulus);
    }

    static int Check(const Properties& rMaterialProperties)
    {
        ImplicitModelUtilities::CheckElasticModuli(rMaterialProperties);
        TCriterion::Check(rMaterialProperties);
        return 0;
    }

    static bool GetInternalVariable(const StateType& rState, const Variable<double>& rVariable, double& rValue)
    {
        if (rVariable != EQUIVALENT_PLASTIC_STRAIN && rVariable != ACCUMULATED_PLASTIC_STRAIN) return false;
        rValue = rState[6];
        return true;
    }

    template<class T>
    void CalculateElasticStress(const std::array<T, 6>& rElasticStrain, std::array<T, 6>& rStress) const
    {
        rStress = VoigtOperations::ElasticStress(rElasticStrain, mBulkModulus, mShearModulus);
    }

    bool Integrate(
        const StateType& rPreviousState,
        const StrainType& rStrainIncrement,
        const double DeltaTime,
        StateType& rState,
        StateStrainMatrixType* pStateDerivative,
        std::size_t& rIterations) const
    {
        rIterations = 0;
        StrainType trial_strain;
        for (std::size_t i = 0; i < 6; ++i) trial_strain[i] = rPreviousState[i] + rStrainIncrement[i];

        // The principal strains, and the directions sorted from the largest compression
        std::array<std::array<double, 3>, 3> columns, directions;
        VoigtOperations::PrincipalDirections(trial_strain, true, columns);
        std::array<double, 3> values, trial_values;
        for (std::size_t i = 0; i < 3; ++i) {
            const double x = columns[0][i], y = columns[1][i], z = columns[2][i];
            values[i] = x * x * trial_strain[0] + y * y * trial_strain[1] + z * z * trial_strain[2] + x * y * trial_strain[3] + y * z * trial_strain[4] + x * z * trial_strain[5];
        }
        std::array<std::size_t, 3> order = {0, 1, 2};
        std::sort(order.begin(), order.end(), [&values](const std::size_t i, const std::size_t j) { return values[i] < values[j]; });
        for (std::size_t i = 0; i < 3; ++i) {
            trial_values[i] = values[order[i]];
            for (std::size_t j = 0; j < 3; ++j) directions[i][j] = columns[j][order[i]];
        }

        ReturnResult result;
        result.Trial = CalculateCompressions(trial_values);
        result.PreviousPlasticStrain = rPreviousState[6];
        if (IsElastic(result)) {
            std::copy(trial_strain.begin(), trial_strain.end(), rState.begin());
            rState[6] = rPreviousState[6];
            if (pStateDerivative) {
                *pStateDerivative = StateStrainMatrixType{};
                for (std::size_t i = 0; i < 6; ++i) (*pStateDerivative)[i][i] = 1.0;
            }
            return true;
        }
        if (!Return(result)) return false;
        rIterations = std::max<std::size_t>(result.Iterations, 1);

        const std::array<double, 3> elastic_values = CalculateStrains(result.Stress);
        rState.fill(0.0);
        for (std::size_t i = 0; i < 3; ++i) {
            const StrainType projection = CalculateProjection(directions[i], directions[i]);
            for (std::size_t k = 0; k < 6; ++k) rState[k] += elastic_values[i] * (k < 3 ? 1.0 : 2.0) * projection[k];
        }
        rState[6] = result.PlasticStrain;
        if (pStateDerivative) CalculateStateDerivative(result, trial_values, elastic_values, directions, *pStateDerivative);
        return true;
    }

private:
    TCriterion mCriterion;
    double mBulkModulus, mShearModulus;

    struct ReturnResult
    {
        std::array<double, 3> Trial;                            /// Compressions of the elastic prediction
        double PreviousPlasticStrain;
        std::array<double, 3> Stress;                           /// The final compressions
        double PlasticStrain;
        std::array<std::array<double, 3>, 3> StressDerivative;  /// With respect to the ones of the prediction
        std::array<double, 3> PlasticStrainDerivative;
        std::size_t Iterations = 0;
        bool IsApex = false;
    };

    enum class Region
    {
        Face,
        EdgeOfLargest,      /// s_1 = s_2
        EdgeOfSmallest,     /// s_2 = s_3
        Apex
    };

    std::array<double, 3> CalculateCompressions(const std::array<double, 3>& rStrains) const
    {
        const double volumetric = (mBulkModulus - 2.0 / 3.0 * mShearModulus) * (rStrains[0] + rStrains[1] + rStrains[2]);
        return {-volumetric - 2.0 * mShearModulus * rStrains[0], -volumetric - 2.0 * mShearModulus * rStrains[1], -volumetric - 2.0 * mShearModulus * rStrains[2]};
    }

    template<class T>
    std::array<T, 3> CalculateStrains(const std::array<T, 3>& rCompressions) const
    {
        const T mean = (rCompressions[0] + rCompressions[1] + rCompressions[2]) / 3.0;
        std::array<T, 3> strains;
        for (std::size_t i = 0; i < 3; ++i) strains[i] = -(rCompressions[i] - mean) / (2.0 * mShearModulus) - mean / (3.0 * mBulkModulus);
        return strains;
    }

    /// The symmetric part of a b^T, with the components of a stress
    static StrainType CalculateProjection(const std::array<double, 3>& rA, const std::array<double, 3>& rB)
    {
        return {rA[0] * rB[0], rA[1] * rB[1], rA[2] * rB[2], 0.5 * (rA[0] * rB[1] + rA[1] * rB[0]), 0.5 * (rA[1] * rB[2] + rA[2] * rB[1]), 0.5 * (rA[0] * rB[2] + rA[2] * rB[0])};
    }

    double CalculateStressScale(const ReturnResult& rResult) const
    {
        double scale = std::max(std::abs(rResult.Trial[0]), std::abs(rResult.Trial[2]));
        if (mCriterion.HasApex()) scale = std::max(scale, std::abs(mCriterion.CalculateApex(rResult.PreviousPlasticStrain)));
        return scale;
    }

    bool IsElastic(const ReturnResult& rResult) const
    {
        double yield;
        if constexpr (TCriterion::HasCorners) {
            double sin_dilatancy;
            mCriterion.CalculateSurface(rResult.Trial[0], rResult.Trial[2], rResult.PreviousPlasticStrain, yield, sin_dilatancy);
        } else {
            std::array<double, 3> flow;
            mCriterion.CalculateSurface(rResult.Trial, rResult.PreviousPlasticStrain, yield, flow);
        }
        return yield <= 1.0e-10 * CalculateStressScale(rResult);
    }

    bool Return(ReturnResult& rResult) const
    {
        if constexpr (TCriterion::HasCorners) {
            if (Solve<4>(Region::Face, rResult)) return true;
            // The stress that the face has made larger than another one tells which is the edge
            const bool largest_first = rResult.Trial[0] - rResult.Trial[1] <= rResult.Trial[1] - rResult.Trial[2];
            if (Solve<5>(largest_first ? Region::EdgeOfLargest : Region::EdgeOfSmallest, rResult)) return true;
            if (Solve<5>(largest_first ? Region::EdgeOfSmallest : Region::EdgeOfLargest, rResult)) return true;
        } else {
            if (Solve<4>(Region::Face, rResult, true) || Solve<4>(Region::Face, rResult)) return true;
            // With volume in the flow the solution is always in the surface
            if (HasVolume(rResult)) return false;
        }
        return mCriterion.HasApex() && Solve<1>(Region::Apex, rResult);
    }

    bool HasVolume(const ReturnResult& rResult) const
    {
        double yield;
        std::array<double, 3> flow;
        mCriterion.CalculateSurface(rResult.Trial, rResult.PreviousPlasticStrain, yield, flow);
        return std::abs(flow[0] + flow[1] + flow[2]) > 1.0e-12;
    }

    /**
     * @brief The equations of a region
     * @param rUnknowns The three stresses and the plastic multipliers, which have units of stress, or the pressure of the apex
     * @param rPlasticStrain The final equivalent plastic strain
     */
    template<std::size_t TSize, class T>
    void CalculateResidual(
        const Region ThisRegion,
        const std::array<T, TSize>& rUnknowns,
        const std::array<T, 3>& rTrial,
        const double PreviousPlasticStrain,
        std::array<T, TSize>& rResidual,
        T& rPlasticStrain) const
    {
        using std::sqrt;
        if constexpr (TSize == 1) {
            const std::array<T, 3> plastic_strain = CalculateStrains(std::array<T, 3>{rTrial[0] - rUnknowns[0], rTrial[1] - rUnknowns[0], rTrial[2] - rUnknowns[0]});
            rPlasticStrain = PreviousPlasticStrain + CalculateEquivalentStrain(plastic_strain);
            rResidual[0] = rUnknowns[0] - mCriterion.CalculateApex(rPlasticStrain);
        } else {
            // The sum of the flows, which are compressions, multiplied by 2 G
            const std::array<T, 3> stress = {rUnknowns[0], rUnknowns[1], rUnknowns[2]};
            std::array<T, 3> flow;
            // The direction of the flow is the one of the previous plastic strain, so the new plastic strain is an explicit function of the unknowns
            const T previous = T(PreviousPlasticStrain);
            T yield;
            if constexpr (TCriterion::HasCorners) {
                T sin_dilatancy;
                mCriterion.CalculateSurface(stress[0], stress[2], previous, yield, sin_dilatancy);
                flow = {rUnknowns[3] * (1.0 - sin_dilatancy), T(0.0), -rUnknowns[3] * (1.0 + sin_dilatancy)};
                if constexpr (TSize == 5) {
                    // The two faces have the same stresses in the edge
                    if (ThisRegion == Region::EdgeOfLargest) {
                        flow[1] = rUnknowns[4] * (1.0 - sin_dilatancy);
                        flow[2] -= rUnknowns[4] * (1.0 + sin_dilatancy);
                    } else {
                        flow[0] += rUnknowns[4] * (1.0 - sin_dilatancy);
                        flow[1] = -rUnknowns[4] * (1.0 + sin_dilatancy);
                    }
                }
            } else {
                mCriterion.CalculateSurface(stress, previous, yield, flow);
                for (auto& r_component : flow) r_component *= rUnknowns[3];
            }
            rPlasticStrain = PreviousPlasticStrain + CalculateEquivalentStrain(flow) / (2.0 * mShearModulus);
            if constexpr (TCriterion::HasCorners) {
                T sin_dilatancy;
                mCriterion.CalculateSurface(stress[0], stress[2], rPlasticStrain, yield, sin_dilatancy);
            } else {
                std::array<T, 3> unused;
                mCriterion.CalculateSurface(stress, rPlasticStrain, yield, unused);
            }
            const T volumetric = (mBulkModulus / (2.0 * mShearModulus) - 1.0 / 3.0) * (flow[0] + flow[1] + flow[2]);
            for (std::size_t i = 0; i < 3; ++i) rResidual[i] = stress[i] - rTrial[i] + flow[i] + volumetric;
            rResidual[3] = yield;
            if constexpr (TSize == 5) rResidual[4] = ThisRegion == Region::EdgeOfLargest ? stress[0] - stress[1] : stress[1] - stress[2];
        }
    }

    template<class T>
    static T CalculateEquivalentStrain(const std::array<T, 3>& rStrain)
    {
        using std::sqrt;
        const T square = 2.0 / 3.0 * (rStrain[0] * rStrain[0] + rStrain[1] * rStrain[1] + rStrain[2] * rStrain[2]);
        return GetScalarValue(square) > 0.0 ? T(sqrt(square)) : T(0.0);
    }

    /// Return to a region. It is false if there is no admissible solution in it, or if it has to start near the apex and the prediction is not beyond it
    template<std::size_t TSize>
    bool Solve(
        const Region ThisRegion,
        ReturnResult& rResult,
        const bool StartsNearApex = false) const
    {
        using VectorType = std::array<double, TSize>;
        const double scale = CalculateStressScale(rResult);
        const auto residual = [&](const VectorType& rUnknowns, VectorType& rResidual) {
            double plastic_strain;
            CalculateResidual(ThisRegion, rUnknowns, rResult.Trial, rResult.PreviousPlasticStrain, rResidual, plastic_strain);
        };
        const auto jacobian = [&](const VectorType& rUnknowns, std::array<VectorType, TSize>& rJacobian) {
            using DualType = DualNumber<TSize>;
            std::array<DualType, TSize> unknowns, values;
            for (std::size_t i = 0; i < TSize; ++i) unknowns[i] = DualType::Variable(rUnknowns[i], i);
            DualType plastic_strain;
            CalculateResidual(ThisRegion, unknowns, {DualType(rResult.Trial[0]), DualType(rResult.Trial[1]), DualType(rResult.Trial[2])}, rResult.PreviousPlasticStrain, values, plastic_strain);
            for (std::size_t i = 0; i < TSize; ++i) rJacobian[i] = values[i].Derivatives;
        };

        VectorType unknowns{};
        if constexpr (TSize == 1) {
            unknowns[0] = mCriterion.CalculateApex(rResult.PreviousPlasticStrain);
        } else {
            std::copy(rResult.Trial.begin(), rResult.Trial.end(), unknowns.begin());
            if (ThisRegion == Region::EdgeOfLargest) unknowns[0] = unknowns[1] = 0.5 * (unknowns[0] + unknowns[1]);
            if (ThisRegion == Region::EdgeOfSmallest) unknowns[1] = unknowns[2] = 0.5 * (unknowns[1] + unknowns[2]);
        }
        if constexpr (TSize == 4 && !TCriterion::HasCorners) {
            if (StartsNearApex && !mCriterion.EstimateNearApex(rResult.Trial, rResult.PreviousPlasticStrain, mBulkModulus / (2.0 * mShearModulus), unknowns)) return false;
        }
        typename LocalNewtonSolver<TSize>::Settings settings;
        settings.Tolerance = 1.0e-12 * scale;
        settings.MaximumIterations = 60;
        const auto result = LocalNewtonSolver<TSize>::Solve(residual, jacobian, unknowns, settings);
        rResult.Iterations += result.Iterations;
        if (result.Status != LocalSolverStatus::Converged) {
            // The smallest residual can be a little above with rounding errors
            if (!(result.ResidualNorm <= 1.0e3 * settings.Tolerance)) return false;
        }

        if constexpr (TSize > 1) {
            const double tolerance = 1.0e-10 * scale;
            if (unknowns[0] < unknowns[2] - tolerance) return false;
            for (std::size_t i = 3; i < TSize; ++i) {
                if (unknowns[i] < -tolerance) return false;
            }
            if constexpr (TCriterion::HasCorners) {
                if (unknowns[1] > unknowns[0] + tolerance || unknowns[1] < unknowns[2] - tolerance) return false;
                // The function of the surface continues beyond the apex
                if (mCriterion.HasApex() && unknowns[2] < mCriterion.CalculateApex(rResult.PreviousPlasticStrain) - tolerance) return false;
            }
        }

        // The derivatives of the solution
        using DualType = DualNumber<TSize + 3>;
        std::array<DualType, TSize> variables, values;
        std::array<DualType, 3> trial;
        for (std::size_t i = 0; i < TSize; ++i) variables[i] = DualType::Variable(unknowns[i], i);
        for (std::size_t i = 0; i < 3; ++i) trial[i] = DualType::Variable(rResult.Trial[i], TSize + i);
        DualType plastic_strain;
        CalculateResidual(ThisRegion, variables, trial, rResult.PreviousPlasticStrain, values, plastic_strain);
        std::array<VectorType, TSize> matrix;
        for (std::size_t i = 0; i < TSize; ++i) std::copy(values[i].Derivatives.begin(), values[i].Derivatives.begin() + TSize, matrix[i].begin());
        SmallMatrixFactorization<TSize> factorization;
        if (!factorization.Factorize(matrix)) return false;
        for (std::size_t j = 0; j < 3; ++j) {
            VectorType right_hand_side;
            for (std::size_t i = 0; i < TSize; ++i) right_hand_side[i] = -values[i].Derivatives[TSize + j];
            const VectorType derivative = factorization.Solve(right_hand_side);
            for (std::size_t i = 0; i < 3; ++i) rResult.StressDerivative[i][j] = derivative[TSize == 1 ? 0 : i];
            rResult.PlasticStrainDerivative[j] = plastic_strain.Derivatives[TSize + j];
            for (std::size_t i = 0; i < TSize; ++i) rResult.PlasticStrainDerivative[j] += plastic_strain.Derivatives[i] * derivative[i];
        }
        for (std::size_t i = 0; i < 3; ++i) rResult.Stress[i] = unknowns[TSize == 1 ? 0 : i];
        rResult.PlasticStrain = plastic_strain.Value;
        rResult.IsApex = ThisRegion == Region::Apex;
        return true;
    }

    /// The derivative of an isotropic function of the strain, from the one of its principal values
    void CalculateStateDerivative(
        const ReturnResult& rResult,
        const std::array<double, 3>& rTrialValues,
        const std::array<double, 3>& rElasticValues,
        const std::array<std::array<double, 3>, 3>& rDirections,
        StateStrainMatrixType& rDerivative) const
    {
        // Each column is the derivative with respect to one principal strain
        std::array<std::array<double, 3>, 3> derivative;
        std::array<double, 3> plastic_strain_derivative;
        for (std::size_t j = 0; j < 3; ++j) {
            std::array<double, 3> unit{}, column{};
            unit[j] = 1.0;
            const std::array<double, 3> trial = CalculateCompressions(unit);
            plastic_strain_derivative[j] = 0.0;
            for (std::size_t k = 0; k < 3; ++k) {
                plastic_strain_derivative[j] += rResult.PlasticStrainDerivative[k] * trial[k];
                for (std::size_t i = 0; i < 3; ++i) column[i] += rResult.StressDerivative[i][k] * trial[k];
            }
            column = CalculateStrains(column);
            for (std::size_t i = 0; i < 3; ++i) derivative[i][j] = column[i];
        }

        rDerivative = StateStrainMatrixType{};
        std::array<StrainType, 3> projections;
        for (std::size_t i = 0; i < 3; ++i) projections[i] = CalculateProjection(rDirections[i], rDirections[i]);
        for (std::size_t j = 0; j < 3; ++j) {
            StrainType column{};
            for (std::size_t i = 0; i < 3; ++i) {
                for (std::size_t k = 0; k < 6; ++k) column[k] += derivative[i][j] * (k < 3 ? 1.0 : 2.0) * projections[i][k];
            }
            for (std::size_t l = 0; l < 6; ++l) {
                for (std::size_t k = 0; k < 6; ++k) rDerivative[k][l] += column[k] * projections[j][l];
                rDerivative[6][l] += plastic_strain_derivative[j] * projections[j][l];
            }
        }

        // The rotation of the directions
        const double size = std::max(std::abs(rTrialValues[0]), std::abs(rTrialValues[2]));
        for (std::size_t i = 0; i < 2; ++i) {
            for (std::size_t j = i + 1; j < 3; ++j) {
                const double difference = rTrialValues[i] - rTrialValues[j];
                const double ratio = std::abs(difference) > 1.0e-8 * size ? (rElasticValues[i] - rElasticValues[j]) / difference
                    : 0.5 * (derivative[i][i] - derivative[i][j] + derivative[j][j] - derivative[j][i]);
                const StrainType projection = CalculateProjection(rDirections[i], rDirections[j]);
                for (std::size_t k = 0; k < 6; ++k) {
                    for (std::size_t l = 0; l < 6; ++l) rDerivative[k][l] += 2.0 * ratio * (k < 3 ? 1.0 : 2.0) * projection[k] * projection[l];
                }
            }
        }

        // The stress of the apex is constant, and a node with all its elements there would have no stiffness
        if (rResult.IsApex) {
            for (std::size_t i = 0; i < 6; ++i) rDerivative[i][i] += 1.0e-6;
        }
    }
};

using HoekBrownModel = PrincipalStressPlasticityModel<HoekBrownCriterion>;
using MohrCoulombModel = PrincipalStressPlasticityModel<MohrCoulombCriterion>;
using SmoothMohrCoulombModel = PrincipalStressPlasticityModel<SmoothMohrCoulombCriterion>;

} // namespace Kratos
