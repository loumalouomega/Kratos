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
#include "utilities/function_parser_utility.h"

// Application includes
#include "custom_constitutive/discrete/discrete_law.h"

namespace Kratos
{

/**
 * @class BreathingCrackComponent
 * @ingroup ConstitutiveLawsApplication
 * @brief Hinge of a cracked shaft, whose crack opens and closes as the shaft turns
 * @details Component "breathing_crack" of DiscreteLaw. The shaft is in the axis X of the element, and the nodes of both sides of the crack are in the same position. Only the rotations around Y and Z are used: the other directions need a
 * "linear" component with large stiffnesses.
 *
 * In axes that turn with the shaft, the rotation of the hinge is |r| (cos p, sin p), and its energy is
 *     W = c / 2 k(p) |r|^2,        M = c [ k  -k'/2 ;  k'/2  k ] r
 * "stiffness" is c. For a part of shaft of length L with the crack, c = E I / (2 L) gives the usual W = E I k(p) |r|^2 / (4 L). "angular_stiffness" has the pairs [p in degrees, k(p)], in one turn. They come from a 3D static model of the cracked
 * part with contact between the faces. Between them there is a periodic cubic spline, because the moment has the derivative of k. "shaft_angle" is a function of t with the angle of the shaft, in radians, for example "314.16 * t".
 *
 * The energy must be convex, k (k + k'' / 2) > k'^2 / 4, and there is a warning if it is not.
 *
 * S. Andrieux, C. Vare, A 3D cracked beam model with unilateral contact. Application to rotors, European Journal of Mechanics A/Solids 21, 2002.
 */
class BreathingCrackComponent
    : public DiscreteComponent
{
public:
    explicit BreathingCrackComponent(Parameters Settings);

    BreathingCrackComponent(const BreathingCrackComponent& rOther);

    static Parameters GetDefaults();

    std::unique_ptr<DiscreteComponent> Clone() const override { return std::make_unique<BreathingCrackComponent>(*this); }

    void AddResponse(ConstitutiveLaw::Parameters& rValues, const Input& rInput, Response& rResponse, const bool Finalize) override;

private:
    double mStiffness;
    std::vector<double> mAngles, mValues, mCurvatures;  /// The last point is the first one, a turn later
    GenericFunctionUtility mShaftAngle;

    /// k and its two first derivatives
    std::array<double, 3> CalculateStiffness(double Angle) const;
};

} // namespace Kratos
