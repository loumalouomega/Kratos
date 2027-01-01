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
#include <cstddef>

namespace Kratos
{

/// Assumptions of the elements that a law can work with
enum class LawHypothesis
{
    ThreeDimensional,
    PlaneStrain,
    PlaneStress,
    Axisymmetric
};

/// Size of the strain vector of the element
constexpr std::size_t GetHypothesisStrainSize(const LawHypothesis Hypothesis)
{
    return Hypothesis == LawHypothesis::ThreeDimensional ? 6 : (Hypothesis == LawHypothesis::Axisymmetric ? 4 : 3);
}

} // namespace Kratos
