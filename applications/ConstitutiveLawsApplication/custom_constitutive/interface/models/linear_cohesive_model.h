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
#include "includes/process_info.h"
#include "includes/variables.h"

// Application includes
#include "constitutive_laws_application_variables.h"
#include "custom_constitutive/small_strains/implicit/implicit_model_utilities.h"

namespace Kratos
{

/**
 * @class LinearCohesiveModel
 * @ingroup ConstitutiveLawsApplication
 * @brief Linear elastic interface. For CohesiveLaw. Parameters: COHESIVE_NORMAL_STIFFNESS and COHESIVE_SHEAR_STIFFNESS, in units of stress by length
 */
class LinearCohesiveModel
{
public:
    static constexpr std::size_t StateSize = 0;
    using StateType = std::array<double, StateSize>;

    explicit LinearCohesiveModel(const Properties& rMaterialProperties)
        : mNormalStiffness(rMaterialProperties[COHESIVE_NORMAL_STIFFNESS]),
          mShearStiffness(rMaterialProperties[COHESIVE_SHEAR_STIFFNESS])
    {
    }

    static int Check(const Properties& rMaterialProperties)
    {
        ImplicitModelUtilities::CheckPositive(COHESIVE_NORMAL_STIFFNESS, rMaterialProperties);
        ImplicitModelUtilities::CheckNotNegative(COHESIVE_SHEAR_STIFFNESS, rMaterialProperties);
        return 0;
    }

    static bool GetInternalVariable(const StateType&, const Variable<double>&, double&) { return false; }

    template<class T>
    void CalculateTraction(const std::array<T, 3>& rOpening, const StateType&, const ProcessInfo&, std::array<T, 3>& rTraction, std::array<T, StateSize>&) const
    {
        rTraction = {mShearStiffness * rOpening[0], mShearStiffness * rOpening[1], mNormalStiffness * rOpening[2]};
    }

    double CalculateStrainEnergy(const std::array<double, 3>& rOpening, const StateType&) const
    {
        return 0.5 * (mShearStiffness * (rOpening[0] * rOpening[0] + rOpening[1] * rOpening[1]) + mNormalStiffness * rOpening[2] * rOpening[2]);
    }

private:
    double mNormalStiffness, mShearStiffness;
};

} // namespace Kratos
