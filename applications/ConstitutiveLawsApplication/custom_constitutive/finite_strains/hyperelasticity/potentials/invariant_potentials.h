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

// Application includes
#include "constitutive_laws_application_variables.h"

namespace Kratos
{

/**
 * @brief Derivatives of an isochoric potential W(I1, I2), where I1 and I2 are the isochoric invariants
 */
struct InvariantPotentialDerivatives
{
    double Energy = 0.0;
    double D1 = 0.0, D2 = 0.0;
    double D11 = 0.0, D12 = 0.0, D22 = 0.0;
};

/**
 * @class MooneyRivlinPotential
 * @ingroup ConstitutiveLawsApplication
 * @brief W = C10 (I1 - 3) + C01 (I2 - 3)
 * @details With C01 = 0 it is the neo-Hookean potential. M. Mooney, A theory of large elastic deformation, J. Appl. Phys. 11, 1940.
 * R.S. Rivlin, Large elastic deformations of isotropic materials IV, Phil. Trans. R. Soc. A 241, 1948.
 */
class MooneyRivlinPotential
{
public:
    static InvariantPotentialDerivatives Calculate(const Properties& rProperties, const double I1, const double I2)
    {
        InvariantPotentialDerivatives result;
        result.D1 = rProperties[HYPERELASTIC_C10];
        result.D2 = rProperties[HYPERELASTIC_C01];
        result.Energy = result.D1 * (I1 - 3.0) + result.D2 * (I2 - 3.0);
        return result;
    }

    static void Check(const Properties& rProperties)
    {
        KRATOS_ERROR_IF_NOT(rProperties.Has(HYPERELASTIC_C10)) << "HYPERELASTIC_C10 is not defined in the properties." << std::endl;
        KRATOS_ERROR_IF_NOT(rProperties.Has(HYPERELASTIC_C01)) << "HYPERELASTIC_C01 is not defined in the properties." << std::endl;
    }
};

/**
 * @class YeohPotential
 * @ingroup ConstitutiveLawsApplication
 * @brief W = C10 (I1 - 3) + C20 (I1 - 3)^2 + C30 (I1 - 3)^3
 * @details O.H. Yeoh, Some forms of the strain energy function for rubber, Rubber Chem. Technol. 66, 1993
 */
class YeohPotential
{
public:
    static InvariantPotentialDerivatives Calculate(const Properties& rProperties, const double I1, const double I2)
    {
        const double x = I1 - 3.0;
        const double c_1 = rProperties[HYPERELASTIC_C10], c_2 = rProperties[HYPERELASTIC_C20], c_3 = rProperties[HYPERELASTIC_C30];
        InvariantPotentialDerivatives result;
        result.Energy = x * (c_1 + x * (c_2 + x * c_3));
        result.D1 = c_1 + x * (2.0 * c_2 + 3.0 * x * c_3);
        result.D11 = 2.0 * c_2 + 6.0 * x * c_3;
        return result;
    }

    static void Check(const Properties& rProperties)
    {
        KRATOS_ERROR_IF_NOT(rProperties.Has(HYPERELASTIC_C10)) << "HYPERELASTIC_C10 is not defined in the properties." << std::endl;
        KRATOS_ERROR_IF_NOT(rProperties.Has(HYPERELASTIC_C20)) << "HYPERELASTIC_C20 is not defined in the properties." << std::endl;
        KRATOS_ERROR_IF_NOT(rProperties.Has(HYPERELASTIC_C30)) << "HYPERELASTIC_C30 is not defined in the properties." << std::endl;
    }
};

} // namespace Kratos
