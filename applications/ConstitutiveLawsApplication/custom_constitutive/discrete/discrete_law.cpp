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

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <map>

// Project includes
#include "includes/global_variables.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/discrete/discrete_law.h"
#include "custom_constitutive/discrete/discrete_law_utilities.h"
#include "custom_constitutive/discrete/breathing_crack_component.h"
#include "custom_constitutive/discrete/footing_component.h"
#include "custom_constitutive/wrappers/wrapper_3d_law.h"
#include "custom_utilities/dual_number.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

namespace DiscreteLawInternals
{

using IndexType = std::size_t;
using Response = DiscreteComponent::Response;
using Input = DiscreteComponent::Input;

IndexType GetDirection(const std::string& rName)
{
    const std::array<std::string, 6> names{"X", "Y", "Z", "RX", "RY", "RZ"};
    const auto it = std::find(names.begin(), names.end(), rName);
    KRATOS_ERROR_IF(it == names.end()) << "Unknown direction \"" << rName << "\". The options are X, Y, Z, RX, RY and RZ." << std::endl;
    return it - names.begin();
}

std::array<double, 6> ReadSix(Parameters Settings)
{
    KRATOS_ERROR_IF(Settings.size() != 6) << "The list must have 6 values, and it has " << Settings.size() << "." << std::endl;
    std::array<double, 6> result;
    for (IndexType i = 0; i < 6; ++i) result[i] = Settings[i].GetDouble();
    return result;
}

/// Names of the settings of a component that are not in the list
void CheckSettings(Parameters Settings, const Parameters Defaults)
{
    for (auto it = Settings.begin(); it != Settings.end(); ++it) {
        KRATOS_ERROR_IF_NOT(it.name() == "type" || Defaults.Has(it.name())) << "Unknown setting \"" << it.name() << "\" of a component. The settings are:\n" << Defaults.PrettyPrintJsonString() << std::endl;
    }
}

/***********************************************************************************/
/***********************************************************************************/

/// Coefficient of friction that depends on the velocity
struct Friction
{
    double Static = 0.0, Dynamic = 0.0, DecayVelocity = 0.0;

    static Parameters GetDefaults()
    {
        return Parameters(R"({"friction" : -1.0, "static_friction" : 0.0, "dynamic_friction" : 0.0, "decay_velocity" : 0.0})");
    }

    explicit Friction(Parameters Settings)
    {
        const double constant = Settings["friction"].GetDouble();
        if (constant >= 0.0) {
            Static = Dynamic = constant;
        } else {
            Static = ReadNotNegative(Settings, "static_friction");
            Dynamic = ReadNotNegative(Settings, "dynamic_friction");
            DecayVelocity = ReadNotNegative(Settings, "decay_velocity");
            KRATOS_ERROR_IF(Static != Dynamic && DecayVelocity == 0.0) << "A friction that changes with the velocity needs \"decay_velocity\"." << std::endl;
        }
    }

    template<class TNumber>
    TNumber GetCoefficient(const TNumber& rVelocityNorm) const
    {
        if (Static == Dynamic) return TNumber(Dynamic);
        return Dynamic - (Dynamic - Static) * exp(-rVelocityNorm / DecayVelocity);
    }
};

template<class TNumber, std::size_t TSize>
TNumber Norm(const std::array<TNumber, TSize>& rVector)
{
    TNumber square(0.0);
    for (const auto& r_value : rVector) square += r_value * r_value;
    return GetScalarValue(square) > 0.0 ? sqrt(square) : TNumber(0.0);
}

/// Linear interpolation, constant out of the table
struct PiecewiseTable
{
    std::vector<std::array<double, 2>> Points;

    explicit PiecewiseTable(Parameters Settings, const std::string& rName)
    {
        if (Settings.IsNumber()) {
            Points.push_back({0.0, Settings.GetDouble()});
        } else {
            for (const auto& r_row : Settings) {
                KRATOS_ERROR_IF(r_row.size() != 2) << "Each row of \"" << rName << "\" must have two values." << std::endl;
                Points.push_back({r_row[0].GetDouble(), r_row[1].GetDouble()});
            }
        }
        KRATOS_ERROR_IF(Points.empty()) << "\"" << rName << "\" is empty." << std::endl;
        for (IndexType i = 0; i < Points.size(); ++i) {
            KRATOS_ERROR_IF_NOT(Points[i][1] > 0.0) << "The values of \"" << rName << "\" must be positive." << std::endl;
            KRATOS_ERROR_IF(i > 0 && Points[i][0] <= Points[i - 1][0]) << "The first column of \"" << rName << "\" must increase." << std::endl;
        }
    }

    template<class TNumber>
    TNumber GetValue(const TNumber& rX) const
    {
        const double x = GetScalarValue(rX);
        if (x <= Points.front()[0]) return TNumber(Points.front()[1]);
        for (IndexType i = 1; i < Points.size(); ++i) {
            if (x <= Points[i][0]) return Points[i - 1][1] + (Points[i][1] - Points[i - 1][1]) / (Points[i][0] - Points[i - 1][0]) * (rX - Points[i - 1][0]);
        }
        return TNumber(Points.back()[1]);
    }
};

/***********************************************************************************/
/***********************************************************************************/

/// Components that are written for TSize directions with dual numbers of the displacements and the velocities
template<class TDerived, std::size_t TSize>
class DirectionalComponent
    : public DiscreteComponent
{
public:
    using Dual = DualNumber<2 * TSize>;
    using DualArray = std::array<Dual, TSize>;

    std::unique_ptr<DiscreteComponent> Clone() const override { return std::make_unique<TDerived>(static_cast<const TDerived&>(*this)); }

    void AddResponse(ConstitutiveLaw::Parameters& rValues, const Input& rInput, Response& rResponse, const bool Finalize) override
    {
        DualArray displacement, velocity, force;
        std::array<double, TSize> previous;
        for (IndexType i = 0; i < TSize; ++i) {
            displacement[i] = Dual::Variable(rInput.Displacement[mDirections[i]], i);
            velocity[i] = Dual::Variable(rInput.Velocity[mDirections[i]], TSize + i);
            previous[i] = rInput.PreviousDisplacement[mDirections[i]];
            force[i] = Dual(0.0);
        }
        std::vector<double> state(mState);
        static_cast<const TDerived&>(*this).Calculate(displacement, velocity, previous, rInput.DeltaTime, force, state);
        for (IndexType i = 0; i < TSize; ++i) {
            rResponse.Force[mDirections[i]] += force[i].Value;
            for (IndexType j = 0; j < TSize; ++j) {
                rResponse.Stiffness(mDirections[i], mDirections[j]) += force[i].Derivatives[j];
                rResponse.Damping(mDirections[i], mDirections[j]) += force[i].Derivatives[TSize + j];
            }
        }
        if (Finalize) mState = state;
    }

protected:
    std::array<IndexType, TSize> mDirections;

    void ReadDirections(Parameters Names)
    {
        KRATOS_ERROR_IF(Names.size() != TSize) << "\"directions\" must have " << TSize << " names, and it has " << Names.size() << "." << std::endl;
        for (IndexType i = 0; i < TSize; ++i) mDirections[i] = GetDirection(Names[i].GetString());
    }
};

/***********************************************************************************/
/***********************************************************************************/

class LinearComponent
    : public DiscreteComponent
{
public:
    explicit LinearComponent(Parameters Settings)
    {
        Settings.ValidateAndAssignDefaults(Parameters(R"({"type" : "", "stiffness" : [0.0, 0.0, 0.0, 0.0, 0.0, 0.0], "damping" : [0.0, 0.0, 0.0, 0.0, 0.0, 0.0]})"));
        mStiffness = ReadSix(Settings["stiffness"]);
        mDamping = ReadSix(Settings["damping"]);
    }

    std::unique_ptr<DiscreteComponent> Clone() const override { return std::make_unique<LinearComponent>(*this); }

    void AddResponse(ConstitutiveLaw::Parameters& rValues, const Input& rInput, Response& rResponse, const bool Finalize) override
    {
        for (IndexType i = 0; i < 6; ++i) {
            rResponse.Force[i] += mStiffness[i] * rInput.Displacement[i] + mDamping[i] * rInput.Velocity[i];
            rResponse.Stiffness(i, i) += mStiffness[i];
            rResponse.Damping(i, i) += mDamping[i];
        }
    }

private:
    std::array<double, 6> mStiffness, mDamping;
};

/***********************************************************************************/
/***********************************************************************************/

class StabilizerComponent
    : public DiscreteComponent
{
public:
    explicit StabilizerComponent(Parameters Settings)
    {
        CheckSettings(Settings, Parameters(R"({"coefficients" : []})"));
        mCoefficients = ReadSix(Settings["coefficients"]);
        mState.assign(6, 0.0); // The force of the last step, for the results after its end
    }

    std::unique_ptr<DiscreteComponent> Clone() const override { return std::make_unique<StabilizerComponent>(*this); }

    void AddResponse(ConstitutiveLaw::Parameters& rValues, const Input& rInput, Response& rResponse, const bool Finalize) override
    {
        for (IndexType i = 0; i < 6; ++i) {
            const double force = mCoefficients[i] * (rInput.Displacement[i] - rInput.PreviousDisplacement[i]);
            rResponse.Force[i] += rInput.DeltaTime > 0.0 ? force : mState[i];
            rResponse.Stiffness(i, i) += mCoefficients[i];
            if (Finalize) mState[i] = force;
        }
    }

private:
    std::array<double, 6> mCoefficients;
};

/***********************************************************************************/
/***********************************************************************************/

class UniaxialComponent
    : public DiscreteComponent
{
public:
    UniaxialComponent(Parameters Settings, const Properties& rProperties)
    {
        const Parameters defaults(R"({"base_law" : "", "direction" : "X", "area" : 1.0, "length" : 1.0})");
        CheckSettings(Settings, defaults);
        KRATOS_ERROR_IF_NOT(Settings.Has("base_law")) << "The component \"uniaxial\" needs \"base_law\"." << std::endl;
        Settings.AddMissingParameters(defaults);
        mpLaw = Wrapper3DLaw<6>::CreateLawFromSettings(Settings, rProperties, 1);
        mDirection = GetDirection(Settings["direction"].GetString());
        mArea = ReadPositive(Settings, "area");
        mLength = ReadPositive(Settings, "length");
    }

    UniaxialComponent(const UniaxialComponent& rOther)
        : DiscreteComponent(rOther), mpLaw(rOther.mpLaw->Clone()), mDirection(rOther.mDirection), mArea(rOther.mArea), mLength(rOther.mLength)
    {
    }

    std::unique_ptr<DiscreteComponent> Clone() const override { return std::make_unique<UniaxialComponent>(*this); }

    void Initialize(const Properties& rProperties, const ConstitutiveLaw::GeometryType& rGeometry, const Vector& rShapeFunctions) override { mpLaw->InitializeMaterial(rProperties, rGeometry, rShapeFunctions); }

    void AddResponse(ConstitutiveLaw::Parameters& rValues, const Input& rInput, Response& rResponse, const bool Finalize) override
    {
        ConstitutiveLaw::Parameters values(rValues.GetElementGeometry(), rValues.GetMaterialProperties(), rValues.GetProcessInfo());
        if (rValues.IsSetShapeFunctionsValues()) values.SetShapeFunctionsValues(rValues.GetShapeFunctionsValues());
        Vector strain(1, rInput.Displacement[mDirection] / mLength), stress = ZeroVector(1);
        Matrix tangent = ZeroMatrix(1, 1);
        values.SetStrainVector(strain);
        values.SetStressVector(stress);
        values.SetConstitutiveMatrix(tangent);
        values.Set(ConstitutiveLaw::COMPUTE_STRESS);
        values.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN);
        mpLaw->CalculateMaterialResponsePK2(values);
        rResponse.Force[mDirection] += mArea * stress[0];
        double modulus = 0.0;
        mpLaw->CalculateValue(values, TANGENT_MODULUS, modulus);
        rResponse.Stiffness(mDirection, mDirection) += mArea * modulus / mLength;
        if (Finalize && mpLaw->RequiresFinalizeMaterialResponse()) {
            strain[0] = rInput.Displacement[mDirection] / mLength;
            mpLaw->FinalizeMaterialResponsePK2(values);
        }
    }

    Vector GetState() const override
    {
        Vector state;
        if (mpLaw->Has(INTERNAL_VARIABLES)) mpLaw->GetValue(INTERNAL_VARIABLES, state);
        return state;
    }

    void SetState(const Vector& rState) override { if (rState.size() > 0) mpLaw->SetValue(INTERNAL_VARIABLES, rState, ProcessInfo()); }

    int Check(const Properties& rProperties, const ConstitutiveLaw::GeometryType& rGeometry, const ProcessInfo& rProcessInfo) const override { return mpLaw->Check(rProperties, rGeometry, rProcessInfo); }

    ConstitutiveLaw::Pointer GetLaw() const override { return mpLaw; }

    void SetLaw(ConstitutiveLaw::Pointer pLaw) override { mpLaw = pLaw; }

private:
    ConstitutiveLaw::Pointer mpLaw;
    IndexType mDirection;
    double mArea, mLength;
};

/***********************************************************************************/
/***********************************************************************************/

/// State: the plastic displacements
template<std::size_t TSize>
class PlasticComponent
    : public DirectionalComponent<PlasticComponent<TSize>, TSize>
{
public:
    using BaseType = DirectionalComponent<PlasticComponent<TSize>, TSize>;
    using typename BaseType::DualArray;
    using typename BaseType::Dual;

    explicit PlasticComponent(Parameters Settings)
    {
        this->ReadDirections(Settings["directions"]);
        mStiffness = ReadPositive(Settings, "stiffness");
        mYieldForce = ReadPositive(Settings, "yield_force");
        mHardening = ReadNotNegative(Settings, "hardening");
        this->mState.assign(TSize, 0.0);
    }

    void Calculate(const DualArray& rDisplacement, const DualArray& rVelocity, const std::array<double, TSize>& rPrevious, const double DeltaTime, DualArray& rForce, std::vector<double>& rState) const
    {
        DualArray difference;
        for (IndexType i = 0; i < TSize; ++i) {
            rForce[i] = mStiffness * (rDisplacement[i] - rState[i]);
            difference[i] = rForce[i] - mHardening * rState[i];
        }
        const Dual norm = Norm(difference);
        if (norm.Value <= mYieldForce) return;
        const Dual multiplier = (norm - mYieldForce) / (mStiffness + mHardening);
        for (IndexType i = 0; i < TSize; ++i) {
            const Dual increment = multiplier * difference[i] / norm;
            rForce[i] -= mStiffness * increment;
            rState[i] += increment.Value;
        }
    }

private:
    double mStiffness, mYieldForce, mHardening;
};

/***********************************************************************************/
/***********************************************************************************/

/// The normal force, and the force of friction with its elastic part. Used by the stop and by the pendulum. State: the force of friction
struct SlidingContact
{
    double Gap, NormalStiffness, NormalDamping, TangentialStiffness;
    Friction Law;

    static Parameters GetDefaults()
    {
        auto defaults = Friction::GetDefaults();
        defaults.AddMissingParameters(Parameters(R"({"directions" : ["X", "Y", "Z"], "gap" : 0.0, "normal_stiffness" : 0.0, "normal_damping" : 0.0, "tangential_stiffness" : 0.0})"));
        return defaults;
    }

    explicit SlidingContact(Parameters Settings)
        : Gap(Settings["gap"].GetDouble()), NormalStiffness(ReadPositive(Settings, "normal_stiffness")), NormalDamping(ReadNotNegative(Settings, "normal_damping")),
          TangentialStiffness(ReadNotNegative(Settings, "tangential_stiffness")), Law(Settings)
    {
        KRATOS_ERROR_IF(TangentialStiffness == 0.0 && (Law.Static > 0.0 || Law.Dynamic > 0.0)) << "The friction needs \"tangential_stiffness\", the one before the sliding." << std::endl;
    }

    /// Returns the compression
    template<class TDual>
    TDual Calculate(const std::array<TDual, 3>& rDisplacement, const std::array<TDual, 3>& rVelocity, const std::array<double, 3>& rPrevious, std::array<TDual, 3>& rForce, std::vector<double>& rState) const
    {
        const TDual opening = rDisplacement[0] + Gap;
        TDual compression(0.0);
        if (opening.Value < 0.0) compression = -NormalStiffness * opening - NormalDamping * rVelocity[0];
        if (compression.Value <= 0.0) {
            rState[0] = rState[1] = 0.0;
            return TDual(0.0);
        }
        rForce[0] = -compression;
        if (TangentialStiffness == 0.0) return compression;
        std::array<TDual, 2> trial, sliding_velocity{rVelocity[1], rVelocity[2]};
        for (IndexType i = 0; i < 2; ++i) trial[i] = rState[i] + TangentialStiffness * (rDisplacement[i + 1] - rPrevious[i + 1]);
        const TDual norm = Norm(trial);
        const TDual limit = Law.GetCoefficient(Norm(sliding_velocity)) * compression;
        const TDual factor = norm.Value > limit.Value ? limit / norm : TDual(1.0);
        for (IndexType i = 0; i < 2; ++i) {
            rForce[i + 1] = factor * trial[i];
            rState[i] = rForce[i + 1].Value;
        }
        return compression;
    }
};

class GapFrictionComponent
    : public DirectionalComponent<GapFrictionComponent, 3>
{
public:
    explicit GapFrictionComponent(Parameters Settings)
        : mContact(Settings)
    {
        ReadDirections(Settings["directions"]);
        mState.assign(2, 0.0);
    }

    void Calculate(const DualArray& rDisplacement, const DualArray& rVelocity, const std::array<double, 3>& rPrevious, const double DeltaTime, DualArray& rForce, std::vector<double>& rState) const
    {
        mContact.Calculate(rDisplacement, rVelocity, rPrevious, rForce, rState);
    }

private:
    SlidingContact mContact;
};

class FrictionPendulumComponent
    : public DirectionalComponent<FrictionPendulumComponent, 3>
{
public:
    explicit FrictionPendulumComponent(Parameters Settings)
        : mContact(Settings),
          mRadius(ReadPositive(Settings, "radius"))
    {
        ReadDirections(Settings["directions"]);
        mState.assign(2, 0.0);
    }

    void Calculate(const DualArray& rDisplacement, const DualArray& rVelocity, const std::array<double, 3>& rPrevious, const double DeltaTime, DualArray& rForce, std::vector<double>& rState) const
    {
        const Dual compression = mContact.Calculate(rDisplacement, rVelocity, rPrevious, rForce, rState);
        for (IndexType i = 1; i < 3; ++i) rForce[i] += compression * rDisplacement[i] / mRadius;
    }

private:
    SlidingContact mContact;
    double mRadius;
};

/***********************************************************************************/
/***********************************************************************************/

/// State: z
template<std::size_t TSize>
class BoucWenComponent
    : public DirectionalComponent<BoucWenComponent<TSize>, TSize>
{
public:
    using BaseType = DirectionalComponent<BoucWenComponent<TSize>, TSize>;
    using typename BaseType::DualArray;
    using typename BaseType::Dual;

    explicit BoucWenComponent(Parameters Settings)
    {
        this->ReadDirections(Settings["directions"]);
        mStiffness = ReadPositive(Settings, "stiffness");
        mYieldForce = ReadPositive(Settings, "yield_force");
        mRatio = ReadNotNegative(Settings, "hardening_ratio");
        mDamping = ReadNotNegative(Settings, "damping");
        mBeta = Settings["beta"].GetDouble();
        mGamma = Settings["gamma"].GetDouble();
        KRATOS_ERROR_IF(mRatio > 1.0) << "\"hardening_ratio\" must be between 0 and 1." << std::endl;
        KRATOS_ERROR_IF_NOT(mBeta + mGamma > 0.0 && mBeta >= std::abs(mGamma)) << "\"beta\" must be positive and not smaller than the absolute value of \"gamma\", or the cycles would give energy." << std::endl;
        this->mState.assign(TSize, 0.0);
    }

    void Calculate(const DualArray& rDisplacement, const DualArray& rVelocity, const std::array<double, TSize>& rPrevious, const double DeltaTime, DualArray& rForce, std::vector<double>& rState) const
    {
        // The equation does not depend on the time. Implicit midpoint rule in substeps of the size of a part of the displacement of yielding
        const double yield_displacement = mYieldForce / mStiffness;
        DualArray increment, z;
        double size = 0.0;
        for (IndexType i = 0; i < TSize; ++i) {
            increment[i] = (rDisplacement[i] - rPrevious[i]) / yield_displacement;
            z[i] = Dual(rState[i]);
            size += increment[i].Value * increment[i].Value;
        }
        const int number = std::clamp(static_cast<int>(std::ceil(std::sqrt(size) / 0.1)), 1, 200);
        for (auto& r_value : increment) r_value /= static_cast<double>(number);
        for (int step = 0; step < number; ++step) {
            // z_m (1 + c s / 2) = z + D / 2, where s = z_m . D and c = gamma + beta sign(s). The sign of s is the one of (z + D / 2) . D
            DualArray middle;
            Dual product(0.0);
            for (IndexType i = 0; i < TSize; ++i) {
                middle[i] = z[i] + 0.5 * increment[i];
                product += middle[i] * increment[i];
            }
            const double c = product.Value >= 0.0 ? mGamma + mBeta : mGamma - mBeta;
            // s (1 + c s / 2) = product
            const Dual s = 2.0 * product / (1.0 + sqrt(max(Dual(0.0), 1.0 + 2.0 * c * product)));
            const Dual factor = 1.0 / (1.0 + 0.5 * c * s);
            for (IndexType i = 0; i < TSize; ++i) z[i] = 2.0 * factor * middle[i] - z[i];
        }
        for (IndexType i = 0; i < TSize; ++i) {
            rForce[i] = mRatio * mStiffness * rDisplacement[i] + (1.0 - mRatio) * mYieldForce * z[i] + mDamping * rVelocity[i];
            rState[i] = z[i].Value;
        }
    }

private:
    double mStiffness, mYieldForce, mRatio, mDamping, mBeta, mGamma;
};

/***********************************************************************************/
/***********************************************************************************/

/// State: the force, with a spring in series
class ViscousComponent
    : public DirectionalComponent<ViscousComponent, 1>
{
public:
    explicit ViscousComponent(Parameters Settings)
        : mCoefficient(ReadPositive(Settings, "coefficient")), mExponent(ReadPositive(Settings, "exponent")), mLinearVelocity(ReadNotNegative(Settings, "linear_velocity")), mStiffness(ReadNotNegative(Settings, "stiffness"))
    {
        mDirections[0] = GetDirection(Settings["direction"].GetString());
        mState.assign(1, 0.0);
        KRATOS_ERROR_IF(mExponent < 1.0 && mLinearVelocity == 0.0) << "The viscous component with an exponent smaller than one needs \"linear_velocity\"." << std::endl;
    }

    void Calculate(const DualArray& rDisplacement, const DualArray& rVelocity, const std::array<double, 1>& rPrevious, const double DeltaTime, DualArray& rForce, std::vector<double>& rState) const
    {
        if (mStiffness == 0.0) {
            rForce[0] = GetForce(rVelocity[0]);
            return;
        }
        // F = F_n + k (D - dt v), where v is the velocity of the dashpot: the unknown, in the direction of the trial force
        const Dual trial = rState[0] + mStiffness * (rDisplacement[0] - rPrevious[0]);
        const double sign = trial.Value < 0.0 ? -1.0 : 1.0;
        if (DeltaTime == 0.0 || trial.Value == 0.0) {
            rForce[0] = trial;
            if (DeltaTime > 0.0) rForce[0] = trial * (GetForce(Dual::Variable(0.0, 0)).Derivatives[0] / (GetForce(Dual::Variable(0.0, 0)).Derivatives[0] + mStiffness * DeltaTime));
        } else {
            const auto residual = [&](const Dual& rV) { return sign * trial - mStiffness * DeltaTime * rV - GetForce(rV); };
            const Dual velocity = SolveDecreasing<Dual>(residual, 0.0, std::abs(trial.Value) / (mStiffness * DeltaTime) * 1.0e-3);
            rForce[0] = trial - sign * mStiffness * DeltaTime * velocity;
        }
        rState[0] = rForce[0].Value;
    }

private:
    double mCoefficient, mExponent, mLinearVelocity, mStiffness;

    Dual GetForce(const Dual& rVelocity) const
    {
        const double size = std::abs(rVelocity.Value);
        if (size <= mLinearVelocity) return mCoefficient * std::pow(mLinearVelocity, mExponent - 1.0) * rVelocity;
        if (size == 0.0) return (mExponent == 1.0 ? mCoefficient : 0.0) * rVelocity;
        return (rVelocity.Value < 0.0 ? -mCoefficient : mCoefficient) * pow(abs(rVelocity), mExponent);
    }
};

/***********************************************************************************/
/***********************************************************************************/

/// State: the force of the branch
class ZenerComponent
    : public DirectionalComponent<ZenerComponent, 1>
{
public:
    explicit ZenerComponent(Parameters Settings)
        : mStiffness(ReadNotNegative(Settings, "stiffness")), mBranchStiffness(ReadPositive(Settings, "branch_stiffness")), mTime(ReadPositive(Settings, "relaxation_time"))
    {
        mDirections[0] = GetDirection(Settings["direction"].GetString());
        mState.assign(1, 0.0);
    }

    void Calculate(const DualArray& rDisplacement, const DualArray& rVelocity, const std::array<double, 1>& rPrevious, const double DeltaTime, DualArray& rForce, std::vector<double>& rState) const
    {
        // Exact for a linear displacement in the step
        const double x = DeltaTime / mTime;
        const double factor = x > 1.0e-8 ? -std::expm1(-x) / x : 1.0 - 0.5 * x;
        const Dual branch = std::exp(-x) * rState[0] + mBranchStiffness * factor * (rDisplacement[0] - rPrevious[0]);
        rForce[0] = mStiffness * rDisplacement[0] + branch;
        rState[0] = branch.Value;
    }

private:
    double mStiffness, mBranchStiffness, mTime;
};

/***********************************************************************************/
/***********************************************************************************/

/// State: the crush
class ImpactComponent
    : public DirectionalComponent<ImpactComponent, 1>
{
public:
    explicit ImpactComponent(Parameters Settings)
        : mGap(Settings["gap"].GetDouble()), mDamping(ReadNotNegative(Settings, "damping")), mCapacity(Settings["capacity"], "capacity"), mStiffness(Settings["stiffness"], "stiffness")
    {
        mDirections[0] = GetDirection(Settings["direction"].GetString());
        mState.assign(1, 0.0);
    }

    void Calculate(const DualArray& rDisplacement, const DualArray& rVelocity, const std::array<double, 1>& rPrevious, const double DeltaTime, DualArray& rForce, std::vector<double>& rState) const
    {
        const Dual penetration = -rDisplacement[0] - mGap;
        const auto residual = [&](const Dual& rCrush) { return mStiffness.GetValue(rCrush) * (penetration - rCrush) - mCapacity.GetValue(rCrush); };
        Dual crush(rState[0]);
        if (penetration.Value <= crush.Value) return;
        if (residual(crush).Value > 0.0) crush = SolveDecreasing<Dual>(residual, rState[0], 1.0e-3 * (penetration.Value - rState[0]));
        Dual force = mStiffness.GetValue(crush) * (penetration - crush) - mDamping * rVelocity[0];
        // The damping cannot pull, and it cannot give more than the capacity
        if (force.Value <= 0.0) force = Dual(0.0);
        const Dual capacity = mCapacity.GetValue(crush);
        rForce[0] = -min(force, capacity);
        rState[0] = crush.Value;
    }

private:
    double mGap, mDamping;
    PiecewiseTable mCapacity, mStiffness;
};

/***********************************************************************************/
/***********************************************************************************/

/// State: plastic rotation, and the largest elastic rotation of each sign
class HingeComponent
    : public DirectionalComponent<HingeComponent, 1>
{
public:
    explicit HingeComponent(Parameters Settings)
        : mStiffness(ReadPositive(Settings, "stiffness")), mCrackedRatio(ReadPositive(Settings, "cracked_ratio")), mHardening(ReadNotNegative(Settings, "hardening"))
    {
        mDirections[0] = GetDirection(Settings["direction"].GetString());
        mCracking = ReadTwo(Settings, "cracking_moment");
        mYield = ReadTwo(Settings, "yield_moment");
        KRATOS_ERROR_IF(mCrackedRatio > 1.0) << "\"cracked_ratio\" must be between 0 and 1." << std::endl;
        mState.assign(3, 0.0);
    }

    void Calculate(const DualArray& rDisplacement, const DualArray& rVelocity, const std::array<double, 1>& rPrevious, const double DeltaTime, DualArray& rForce, std::vector<double>& rState) const
    {
        const std::array<double, 2> largest{rState[1], rState[2]};
        Dual plastic(rState[0]);
        Dual moment = GetMoment(rDisplacement[0] - plastic, largest);
        for (IndexType side = 0; side < 2; ++side) {
            const double sign = side == 0 ? 1.0 : -1.0;
            // With t = sign (plastic - old one), the yield function decreases with t
            const auto yield = [&](const Dual& rT) { return sign * (GetMoment(rDisplacement[0] - rState[0] - sign * rT, largest) - mHardening * (rState[0] + sign * rT)) - mYield[side]; };
            if (yield(Dual(0.0)).Value <= 0.0) continue;
            const Dual increment = SolveDecreasing<Dual>(yield, 0.0, yield(Dual(0.0)).Value / mStiffness);
            plastic = rState[0] + sign * increment;
            moment = GetMoment(rDisplacement[0] - plastic, largest);
            break;
        }
        rForce[0] = moment;
        const double elastic = rDisplacement[0].Value - plastic.Value;
        rState[0] = plastic.Value;
        rState[1] = std::max(rState[1], elastic);
        rState[2] = std::max(rState[2], -elastic);
    }

private:
    double mStiffness, mCrackedRatio, mHardening;
    std::array<double, 2> mCracking, mYield;

    static std::array<double, 2> ReadTwo(Parameters Settings, const std::string& rName)
    {
        std::array<double, 2> result;
        if (Settings[rName].IsNumber()) {
            result.fill(Settings[rName].GetDouble());
        } else {
            KRATOS_ERROR_IF(Settings[rName].size() != 2) << "\"" << rName << "\" must be a number, or the values of the positive and the negative rotations." << std::endl;
            result = {Settings[rName][0].GetDouble(), Settings[rName][1].GetDouble()};
        }
        KRATOS_ERROR_IF_NOT(result[0] > 0.0 && result[1] > 0.0) << "\"" << rName << "\" must be positive, also for the negative rotations." << std::endl;
        return result;
    }

    template<class TNumber>
    TNumber GetEnvelope(const TNumber& rRotation, const IndexType Side) const
    {
        const double limit = mCracking[Side] / mStiffness;
        if (GetScalarValue(rRotation) <= limit) return mStiffness * rRotation;
        return mCracking[Side] + mCrackedRatio * mStiffness * (rRotation - limit);
    }

    /// Secant to the largest rotation of the same sign
    Dual GetMoment(const Dual& rRotation, const std::array<double, 2>& rLargest) const
    {
        const IndexType side = rRotation.Value >= 0.0 ? 0 : 1;
        const double sign = side == 0 ? 1.0 : -1.0;
        const Dual size = sign * rRotation;
        if (size.Value >= rLargest[side]) return sign * GetEnvelope(size, side);
        return GetEnvelope(rLargest[side], side) / rLargest[side] * rRotation;
    }
};

} // namespace DiscreteLawInternals

/***********************************************************************************/
/***********************************************************************************/

std::unique_ptr<DiscreteComponent> DiscreteComponent::Create(Parameters Settings, const Properties& rProperties)
{
    KRATOS_TRY

    using namespace DiscreteLawInternals;

    KRATOS_ERROR_IF_NOT(Settings.Has("type")) << "A component does not have \"type\"." << std::endl;
    const std::string type = Settings["type"].GetString();
    if (type == "linear") return std::make_unique<LinearComponent>(Settings);
    if (type == "stabilizer") return std::make_unique<StabilizerComponent>(Settings);
    if (type == "uniaxial") return std::make_unique<UniaxialComponent>(Settings, rProperties);

    std::map<std::string, Parameters> defaults{
        {"footing", FootingComponent::GetDefaults()},
        {"breathing_crack", BreathingCrackComponent::GetDefaults()},
        {"plastic", Parameters(R"({"directions" : ["X"], "stiffness" : 0.0, "yield_force" : 0.0, "hardening" : 0.0})")},
        {"gap_friction", SlidingContact::GetDefaults()},
        {"friction_pendulum", SlidingContact::GetDefaults()},
        {"bouc_wen", Parameters(R"({"directions" : ["Y", "Z"], "stiffness" : 0.0, "yield_force" : 0.0, "hardening_ratio" : 0.0, "damping" : 0.0, "beta" : 0.5, "gamma" : 0.5})")},
        {"viscous", Parameters(R"({"direction" : "X", "coefficient" : 0.0, "exponent" : 1.0, "linear_velocity" : 0.0, "stiffness" : 0.0})")},
        {"zener", Parameters(R"({"direction" : "X", "stiffness" : 0.0, "branch_stiffness" : 0.0, "relaxation_time" : 0.0})")},
        {"impact", Parameters(R"({"direction" : "X", "gap" : 0.0, "capacity" : [], "stiffness" : 0.0, "damping" : 0.0})")},
        {"hinge", Parameters(R"({"direction" : "RY", "stiffness" : 0.0, "cracking_moment" : 0.0, "cracked_ratio" : 1.0, "yield_moment" : 0.0, "hardening" : 0.0})")}};
    defaults.at("friction_pendulum").AddDouble("radius", 0.0);
    const auto it = defaults.find(type);
    KRATOS_ERROR_IF(it == defaults.end()) << "Unknown type of component \"" << type << "\". The options are linear, uniaxial, plastic, gap_friction, friction_pendulum, bouc_wen, viscous, zener, impact, hinge, footing, breathing_crack and stabilizer." << std::endl;
    CheckSettings(Settings, it->second);
    Settings.AddMissingParameters(it->second);

    if (type == "breathing_crack") return std::make_unique<BreathingCrackComponent>(Settings);
    if (type == "footing") return std::make_unique<FootingComponent>(Settings);
    if (type == "gap_friction") return std::make_unique<GapFrictionComponent>(Settings);
    if (type == "friction_pendulum") return std::make_unique<FrictionPendulumComponent>(Settings);
    if (type == "viscous") return std::make_unique<ViscousComponent>(Settings);
    if (type == "zener") return std::make_unique<ZenerComponent>(Settings);
    if (type == "impact") return std::make_unique<ImpactComponent>(Settings);
    if (type == "hinge") return std::make_unique<HingeComponent>(Settings);
    const std::size_t number = Settings["directions"].size();
    if (type == "bouc_wen") {
        if (number == 1) return std::make_unique<BoucWenComponent<1>>(Settings);
        return std::make_unique<BoucWenComponent<2>>(Settings);
    }
    if (number == 1) return std::make_unique<PlasticComponent<1>>(Settings);
    if (number == 2) return std::make_unique<PlasticComponent<2>>(Settings);
    return std::make_unique<PlasticComponent<3>>(Settings);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

DiscreteLaw::DiscreteLaw(const DiscreteLaw& rOther)
    : BaseType(rOther),
      mSettings(rOther.mSettings),
      mPreviousDisplacement(rOther.mPreviousDisplacement),
      mPreviousVelocity(rOther.mPreviousVelocity),
      mStepTime(rOther.mStepTime)
{
    for (const auto& rp_component : rOther.mComponents) mComponents.push_back(rp_component->Clone());
}

ConstitutiveLaw::Pointer DiscreteLaw::Create(Kratos::Parameters NewParameters, const Properties& rProperties) const
{
    KRATOS_ERROR_IF_NOT(NewParameters.Has("components") && NewParameters["components"].size() > 0) << "DiscreteLaw needs the list \"components\"." << std::endl;
    auto p_law = Kratos::make_shared<DiscreteLaw>();
    p_law->mSettings = NewParameters["components"].WriteJsonString();
    p_law->CreateComponents(rProperties);
    return p_law;
}

void DiscreteLaw::CreateComponents(const Properties& rProperties)
{
    mComponents.clear();
    if (mSettings.empty()) return;
    for (auto settings : Kratos::Parameters(mSettings)) mComponents.push_back(DiscreteComponent::Create(settings, rProperties));
}

void DiscreteLaw::InitializeMaterial(const Properties& rMaterialProperties, const GeometryType& rElementGeometry, const Vector& rShapeFunctionsValues)
{
    for (auto& rp_component : mComponents) rp_component->Initialize(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    noalias(mPreviousDisplacement) = ZeroVector(6);
    noalias(mPreviousVelocity) = ZeroVector(6);
    mStepTime.Reset();
}

/***********************************************************************************/
/***********************************************************************************/

void DiscreteLaw::CalculateResponse(ConstitutiveLaw::Parameters& rValues, const VectorType* pVelocity, Response& rResponse, const bool Finalize)
{
    KRATOS_TRY

    DiscreteComponent::Input input;
    noalias(input.Displacement) = rValues.GetStrainVector();
    noalias(input.PreviousDisplacement) = mPreviousDisplacement;
    input.DeltaTime = mStepTime.GetDeltaTime(rValues.GetProcessInfo());
    if (pVelocity) {
        noalias(input.Velocity) = *pVelocity;
    } else if (input.DeltaTime > 0.0) {
        noalias(input.Velocity) = (input.Displacement - mPreviousDisplacement) / input.DeltaTime;
    } else {
        noalias(input.Velocity) = mPreviousVelocity;
    }
    for (auto& rp_component : mComponents) rp_component->AddResponse(rValues, input, rResponse, Finalize);
    if (!pVelocity) {
        if (input.DeltaTime > 0.0) noalias(rResponse.Stiffness) += rResponse.Damping / input.DeltaTime;
        noalias(rResponse.Damping) = ZeroMatrix(6, 6);
    }
    if (Finalize) {
        noalias(mPreviousDisplacement) = input.Displacement;
        noalias(mPreviousVelocity) = input.Velocity;
        mStepTime.Finish(rValues.GetProcessInfo());
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Vector DiscreteLaw::GetState() const
{
    std::vector<double> values(mPreviousDisplacement.begin(), mPreviousDisplacement.end());
    values.insert(values.end(), mPreviousVelocity.begin(), mPreviousVelocity.end());
    for (const auto& rp_component : mComponents) {
        const Vector state = rp_component->GetState();
        values.insert(values.end(), state.begin(), state.end());
    }
    Vector result(values.size());
    std::copy(values.begin(), values.end(), result.begin());
    return result;
}

void DiscreteLaw::SetState(const Vector& rState)
{
    KRATOS_ERROR_IF(rState.size() < 12) << "INTERNAL_VARIABLES has " << rState.size() << " values." << std::endl;
    std::copy(rState.begin(), rState.begin() + 6, mPreviousDisplacement.begin());
    std::copy(rState.begin() + 6, rState.begin() + 12, mPreviousVelocity.begin());
    std::size_t position = 12;
    for (auto& rp_component : mComponents) {
        const std::size_t size = rp_component->GetState().size();
        KRATOS_ERROR_IF(position + size > rState.size()) << "INTERNAL_VARIABLES has only " << rState.size() << " values." << std::endl;
        Vector state(size);
        std::copy(rState.begin() + position, rState.begin() + position + size, state.begin());
        rp_component->SetState(state);
        position += size;
    }
    KRATOS_ERROR_IF(position != rState.size()) << "INTERNAL_VARIABLES has " << rState.size() << " values instead of " << position << "." << std::endl;
}

bool DiscreteLaw::Has(const Variable<Vector>& rThisVariable)
{
    return rThisVariable == INTERNAL_VARIABLES;
}

Vector& DiscreteLaw::GetValue(const Variable<Vector>& rThisVariable, Vector& rValue)
{
    if (rThisVariable == INTERNAL_VARIABLES) rValue = GetState();
    return rValue;
}

void DiscreteLaw::SetValue(const Variable<Vector>& rThisVariable, const Vector& rValue, const ProcessInfo& rCurrentProcessInfo)
{
    if (rThisVariable == INTERNAL_VARIABLES) SetState(rValue);
}

int DiscreteLaw::Check(const Properties& rMaterialProperties, const GeometryType& rElementGeometry, const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_ERROR_IF(mComponents.empty()) << "DiscreteLaw does not have components. It must be created with its settings." << std::endl;
    for (const auto& rp_component : mComponents) rp_component->Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
    return 0;
}

/***********************************************************************************/
/***********************************************************************************/

void DiscreteLaw::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, DiscreteElementLaw)
    rSerializer.save("Settings", mSettings);
    rSerializer.save("State", GetState());
    rSerializer.save("StepTime", mStepTime);
    for (const auto& rp_component : mComponents) if (rp_component->GetLaw()) rSerializer.save("Law", rp_component->GetLaw());
}

void DiscreteLaw::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, DiscreteElementLaw)
    rSerializer.load("Settings", mSettings);
    CreateComponents(Properties(0));
    Vector state;
    rSerializer.load("State", state);
    SetState(state);
    rSerializer.load("StepTime", mStepTime);
    for (auto& rp_component : mComponents) {
        if (!rp_component->GetLaw()) continue;
        ConstitutiveLaw::Pointer p_law;
        rSerializer.load("Law", p_law);
        rp_component->SetLaw(p_law);
    }
}

} // namespace Kratos
