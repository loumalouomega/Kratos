//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: ConstitutiveLawsApplication/license.txt
//

#pragma once

// System includes
#include <array>

// Project includes
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @class MaterialStabilityUtility
 * @ingroup ConstitutiveLawsApplication
 * @brief Indicators of the constitutive laws in the points of the elements: loss of ellipticity, and change of the direction of the stress
 * @details LOCALIZATION_INDICATOR is the smallest value, for all the unit vectors n, of det(n . D . n) / det(n . D0 . n), where D is the tangent matrix and D0 the one of the beginning. It is 1 in an
 * elastic material, and with 0 or less a band with the normal LOCALIZATION_DIRECTION can have a jump of the gradient of the displacement (Rice, 1976; Ottosen and Runesson, 1991). From there the
 * results of a local law depend on the mesh.
 *
 * STRESS_PATH_INDICATOR is the largest value until now of 1 - (s : ds) / (|s| |ds|), where s is the stress and ds its increment in a step: 0 with a proportional load, 1 if the increment is normal to
 * the stress, and 2 in the unloading. If it is not small, the results of the deformation theory of plasticity, and the J integral, are not valid.
 *
 * They are not historical values of the elements, the ones of their worst point. Call Update when the step is solved and before it is finalized: after that, the tangent of a plastic law can be the one
 * of the unloading. The tangent is the one that the element uses, so a secant or an initial matrix does not give a valid indicator.
 */
class KRATOS_API(CONSTITUTIVE_LAWS_APPLICATION) MaterialStabilityUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(MaterialStabilityUtility);

    struct Localization
    {
        double Value;                       /// Smallest relative determinant
        array_1d<double, 3> Direction;      /// Normal of the band
    };

    explicit MaterialStabilityUtility(ModelPart& rModelPart) : mrModelPart(rModelPart) {}

    /// Saves the initial tangent matrices and stresses
    void Initialize();

    /// Computes the indicators and sets the values of the elements
    void Update();

    /**
     * @brief Smallest determinant of the acoustic tensor
     * @param rTangent Matrix of 6 components (3D), 4 (axisymmetric) or 3 (plane strain and plane stress)
     * @param rReference Initial matrix. The determinants are divided by its ones
     */
    static Localization CalculateLocalization(
        const Matrix& rTangent,
        const Matrix& rReference);

    /// 1 - (s : ds) / (|s| |ds|), with vectors in Voigt notation, and zero if one of them is zero
    static double CalculateStressPathIndicator(
        const Vector& rOldStress,
        const Vector& rNewStress);

private:
    struct PointData
    {
        Matrix InitialTangent;
        Vector Stress;
    };

    ModelPart& mrModelPart;
    std::vector<std::vector<PointData>> mData;
};

} // namespace Kratos
