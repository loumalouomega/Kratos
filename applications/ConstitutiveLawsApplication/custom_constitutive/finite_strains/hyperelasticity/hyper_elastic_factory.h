// KRATOS ___                _   _ _         _   _             __                       _
//       / __\___  _ __  ___| |_(_) |_ _   _| |_(_)_   _____  / /  __ ___      _____   /_\  _ __  _ __
//      / /  / _ \| '_ \/ __| __| | __| | | | __| \ \ / / _ \/ /  / _` \ \ /\ / / __| //_\\| '_ \| '_  |
//     / /__| (_) | | | \__ \ |_| | |_| |_| | |_| |\ V /  __/ /__| (_| |\ V  V /\__ \/  _  \ |_) | |_) |
//     \____/\___/|_| |_|___/\__|_|\__|\__,_|\__|_| \_/ \___\____/\__,_| \_/\_/ |___/\_/ \_/ .__/| .__/
//                                                                                         |_|   |_|
//
//  License:         BSD License
//                   license: structural_mechanics_application/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

#pragma once

// System includes

// External includes

// Project includes
#include "includes/constitutive_law.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class HyperElasticFactory
 * @ingroup ConstitutiveLawsApplication
 * @brief Creates the generic hyperelastic laws from the name of the strain energy potential
 * @details The configuration is
 *      "constitutive_law" : {
 *          "name"      : "HyperElasticFactory",
 *          "potential" : "NeoHookean",
 *          "law_type"  : "3D",
 *          "thermal"   : false
 *      }
 * which is equivalent to the name "GenericHyperElasticNeoHookean3DLaw", or to "GenericThermalHyperElasticNeoHookean3DLaw"
 * if "thermal" is true. The default "law_type" is "3D" and the default "thermal" is false
 * @author Vicente Mataix Ferrandiz
 */
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) HyperElasticFactory
    : public ConstitutiveLaw
{
public:
    ///@name Type Definitions
    ///@{

    /// Pointer definition of HyperElasticFactory
    KRATOS_CLASS_POINTER_DEFINITION(HyperElasticFactory);

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Creates a new constitutive law pointer
     * @param NewParameters The configuration parameters of the new constitutive law
     * @return A pointer to the new constitutive law
     */
    ConstitutiveLaw::Pointer Create(Kratos::Parameters NewParameters) const override;

    ///@}

}; // Class HyperElasticFactory

///@}
} // namespace Kratos
