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
#pragma once

// Project includes
#include "includes/constitutive_law.h"

// Application includes
#include "constitutive_laws_application_variables.h"

namespace Kratos
{

/**
 * @namespace ImplicitModelUtilities
 * @ingroup ConstitutiveLawsApplication
 * @brief Material parameters of the models used with ImplicitIntegrator
 */
namespace ImplicitModelUtilities
{

inline bool HasParameter(const Variable<double>& rVariable, const Properties& rMaterialProperties)
{
    return rMaterialProperties.Has(rVariable) || rMaterialProperties.HasAccessor(rVariable);
}

/// Value of a parameter. If it has an accessor (for example, a table that depends on the temperature), it is used
inline double GetParameter(const Variable<double>& rVariable, ConstitutiveLaw::Parameters& rValues)
{
    const Properties& r_properties = rValues.GetMaterialProperties();
    if (r_properties.HasAccessor(rVariable)) {
        return r_properties.GetValue(rVariable, rValues.GetElementGeometry(), rValues.GetShapeFunctionsValues(), rValues.GetProcessInfo());
    }
    return r_properties[rVariable];
}

inline double GetParameter(const Variable<double>& rVariable, ConstitutiveLaw::Parameters& rValues, const double DefaultValue)
{
    return HasParameter(rVariable, rValues.GetMaterialProperties()) ? GetParameter(rVariable, rValues) : DefaultValue;
}

inline void CalculateElasticModuli(ConstitutiveLaw::Parameters& rValues, double& rBulkModulus, double& rShearModulus)
{
    const double young_modulus = GetParameter(YOUNG_MODULUS, rValues);
    const double poisson_ratio = GetParameter(POISSON_RATIO, rValues);
    rBulkModulus = young_modulus / (3.0 * (1.0 - 2.0 * poisson_ratio));
    rShearModulus = young_modulus / (2.0 * (1.0 + poisson_ratio));
}

inline void CheckDefined(const Variable<double>& rVariable, const Properties& rMaterialProperties)
{
    KRATOS_ERROR_IF_NOT(HasParameter(rVariable, rMaterialProperties)) << rVariable.Name() << " is not defined." << std::endl;
}

/// The values given by an accessor cannot be checked
inline void CheckPositive(const Variable<double>& rVariable, const Properties& rMaterialProperties)
{
    CheckDefined(rVariable, rMaterialProperties);
    KRATOS_ERROR_IF(rMaterialProperties.Has(rVariable) && !(rMaterialProperties[rVariable] > 0.0)) << rVariable.Name() << " must be positive." << std::endl;
}

inline void CheckNotNegative(const Variable<double>& rVariable, const Properties& rMaterialProperties)
{
    CheckDefined(rVariable, rMaterialProperties);
    KRATOS_ERROR_IF(rMaterialProperties.Has(rVariable) && !(rMaterialProperties[rVariable] >= 0.0)) << rVariable.Name() << " is negative." << std::endl;
}

inline void CheckElasticModuli(const Properties& rMaterialProperties)
{
    CheckPositive(YOUNG_MODULUS, rMaterialProperties);
    CheckDefined(POISSON_RATIO, rMaterialProperties);
    if (rMaterialProperties.Has(POISSON_RATIO)) {
        const double poisson_ratio = rMaterialProperties[POISSON_RATIO];
        KRATOS_ERROR_IF_NOT(poisson_ratio > -1.0 && poisson_ratio < 0.5) << "POISSON_RATIO must be between -1 and 0.5." << std::endl;
    }
}

} // namespace ImplicitModelUtilities

} // namespace Kratos
