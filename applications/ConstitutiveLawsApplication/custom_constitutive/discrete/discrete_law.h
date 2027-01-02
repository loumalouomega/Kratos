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
#include <memory>
#include <vector>

// Project includes
#include "custom_constitutive/discrete_element_law.h"

// Application includes
#include "custom_utilities/finalized_step_time.h"

namespace Kratos
{

/**
 * @class DiscreteComponent
 * @ingroup ConstitutiveLawsApplication
 * @brief A part of DiscreteLaw: a device that acts in some of the directions
 */
class DiscreteComponent
{
public:
    using VectorType = DiscreteElementLaw::VectorType;
    using Response = DiscreteElementLaw::Response;

    /// What changes in a step
    struct Input
    {
        VectorType Displacement;
        VectorType PreviousDisplacement;
        VectorType Velocity;
        double DeltaTime;   /// Zero after the end of the step
    };

    virtual ~DiscreteComponent() = default;

    virtual std::unique_ptr<DiscreteComponent> Clone() const = 0;

    virtual void Initialize(const Properties& rProperties, const ConstitutiveLaw::GeometryType& rGeometry, const Vector& rShapeFunctions) { for (double& r_value : mState) r_value = 0.0; }

    /// Adds its force and its derivatives. The state only changes if Finalize is true
    virtual void AddResponse(ConstitutiveLaw::Parameters& rValues, const Input& rInput, Response& rResponse, const bool Finalize) = 0;

    virtual Vector GetState() const
    {
        Vector result(mState.size());
        std::copy(mState.begin(), mState.end(), result.begin());
        return result;
    }

    virtual void SetState(const Vector& rState)
    {
        KRATOS_ERROR_IF(rState.size() != mState.size()) << "The state has " << rState.size() << " values instead of " << mState.size() << "." << std::endl;
        std::copy(rState.begin(), rState.end(), mState.begin());
    }

    virtual int Check(const Properties& rProperties, const ConstitutiveLaw::GeometryType& rGeometry, const ProcessInfo& rProcessInfo) const { return 0; }

    /// The base law of the uniaxial component. The rest of them do not have one
    virtual ConstitutiveLaw::Pointer GetLaw() const { return nullptr; }

    virtual void SetLaw(ConstitutiveLaw::Pointer pLaw) {}

    /// Creates a component from its settings, see DiscreteLaw
    static std::unique_ptr<DiscreteComponent> Create(Parameters Settings, const Properties& rProperties);

protected:
    std::vector<double> mState;
};

/**
 * @class DiscreteLaw
 * @ingroup ConstitutiveLawsApplication
 * @brief Law of DiscreteElement with any number of devices in parallel
 * @details Each item of "components" has a "type" and its parameters. The directions are "X", "Y", "Z", "RX", "RY", "RZ": displacements and rotations in the local axes of the element. X is the normal of the contacts and bearings, and it is
 * negative when the nodes approach. The forces have the same signs. The types are:
 *
 * - "linear": "stiffness" and "damping", lists with the 6 values.
 * - "uniaxial": any uniaxial law ("base_law") in "direction", with the force A sigma(d / L): "area" and "length", 1 by default.
 * - "plastic": "directions", "stiffness", "yield_force", "hardening" (kinematic). The norm of the force of all the directions yields.
 * - "gap_friction": stop with friction. "directions" (normal and tangents), "gap", "normal_stiffness", "normal_damping", "tangential_stiffness" and the friction. The normal force is never of tension.
 * - "friction_pendulum": "radius" R, "normal_stiffness", "tangential_stiffness" before the sliding and the friction. With the compression N the horizontal force is N d / R plus the friction. It can lift.
 *       The friction of the last two has the coefficient  dynamic - (dynamic - static) exp(-|v| / decay_velocity):  "static_friction", "dynamic_friction" and "decay_velocity". With only "friction" it is constant.
 * - "bouc_wen": isolator. "directions" (one or two), "stiffness" k, "yield_force" f, "hardening_ratio" a, "damping", and "beta" and "gamma" (0.5). With the displacement of yielding y = f / k,
 *       F = a k d + (1 - a) f z + c v,   y dz/dt = v - z (beta |z . v| + gamma z . v)
 *       See Y.J. Park, Y.K. Wen, A.H.S. Ang, Random vibration of hysteretic systems under bi-directional ground motions, 1986.
 * - "viscous": F = c |v|^a in "direction": "coefficient", "exponent", "linear_velocity" (under it the force is linear, because with a < 1 the derivative is infinite), and "stiffness" of a spring in series (without it, rigid).
 * - "zener": "stiffness" in parallel with "branch_stiffness" and a dashpot with its "relaxation_time", in "direction".
 * - "impact": stop that is crushed, in "direction" X. "gap", "damping", and tables with the crush p: "capacity" [[p, force], ...], the largest force, and "stiffness" [[p, k], ...] (or a number). The gap increases with p.
 * - "hinge": joint of a wall and a slab, in "direction" RY. "stiffness", "cracking_moment", "cracked_ratio" (slope after cracking divided by the stiffness), "yield_moment" and "hardening" (kinematic). The cracking is different for each sign of the
 *       rotation, with secant unloading. The moments can be lists with the values of positive and negative rotations.
 * - "footing": shallow foundation that slides, sinks and lifts, see FootingComponent.
 * - "breathing_crack": crack of a shaft that opens and closes as it turns, see BreathingCrackComponent.
 * - "stabilizer": F = c (d_n+1 - d_n), "coefficients", a list with 6 values. It is not a damper: it holds the rigid motions in the first steps of static analyses, and disappears when the motion stops.
 *
 * Inspired by the laws of discrete elements of the manuals R5.03.17 and R5.05.05 of Code_Aster. INTERNAL_VARIABLES has the state of all of them.
 */
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) DiscreteLaw
    : public DiscreteElementLaw
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(DiscreteLaw);

    using BaseType = DiscreteElementLaw;
    using ConstitutiveLaw::GetValue;
    using ConstitutiveLaw::SetValue;
    using ConstitutiveLaw::Has;

    DiscreteLaw() = default;

    DiscreteLaw(const DiscreteLaw& rOther);

    ConstitutiveLaw::Pointer Clone() const override { return Kratos::make_shared<DiscreteLaw>(*this); }

    ConstitutiveLaw::Pointer Create(Kratos::Parameters NewParameters, const Properties& rProperties) const override;

    void InitializeMaterial(const Properties& rMaterialProperties, const GeometryType& rElementGeometry, const Vector& rShapeFunctionsValues) override;

    void ResetMaterial(const Properties& rMaterialProperties, const GeometryType& rElementGeometry, const Vector& rShapeFunctionsValues) override { InitializeMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues); }

    void CalculateResponse(ConstitutiveLaw::Parameters& rValues, const VectorType* pVelocity, Response& rResponse, const bool Finalize) override;

    bool Has(const Variable<Vector>& rThisVariable) override;

    Vector& GetValue(const Variable<Vector>& rThisVariable, Vector& rValue) override;

    void SetValue(const Variable<Vector>& rThisVariable, const Vector& rValue, const ProcessInfo& rCurrentProcessInfo) override;

    int Check(const Properties& rMaterialProperties, const GeometryType& rElementGeometry, const ProcessInfo& rCurrentProcessInfo) const override;

private:
    std::string mSettings;  /// To create the components again
    std::vector<std::unique_ptr<DiscreteComponent>> mComponents;
    VectorType mPreviousDisplacement = ZeroVector(6), mPreviousVelocity = ZeroVector(6);
    FinalizedStepTime mStepTime;

    void CreateComponents(const Properties& rProperties);

    Vector GetState() const;

    void SetState(const Vector& rState);

    friend class Serializer;

    void save(Serializer& rSerializer) const override;

    void load(Serializer& rSerializer) override;
};

} // namespace Kratos
