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

// System includes

// External includes

// Project includes
#include "utilities/math_utils.h"

// Application includes
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_spectral_law_3d.h"
#include "custom_constitutive/finite_strains/hyperelasticity/generic_hyper_elastic_potentials.h"

namespace Kratos
{

template<class TPotential>
ConstitutiveLaw::Pointer GenericHyperElasticSpectralLaw3D<TPotential>::Clone() const
{
    return Kratos::make_shared<GenericHyperElasticSpectralLaw3D<TPotential>>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
double GenericHyperElasticSpectralLaw3D<TPotential>::CalculateStrainEnergy(
    const KinematicVariables& rKinematics,
    const Properties& rMaterialProperties
    ) const
{
    array_1d<double, 3> stretches;
    BoundedMatrix<double, 3, 3> directions;
    CalculatePrincipalStretches(rKinematics, stretches, directions);

    return TPotential::StrainEnergy(stretches, rKinematics.JMinusOne, TPotential::GetParameters(rMaterialProperties));
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
void GenericHyperElasticSpectralLaw3D<TPotential>::CalculatePK2Response(
    const KinematicVariables& rKinematics,
    const Properties& rMaterialProperties,
    const bool ComputeStress,
    const bool ComputeConstitutiveMatrix,
    VoigtVectorType& rStress,
    VoigtMatrixType& rConstitutiveMatrix
    ) const
{
    array_1d<double, 3> stretches, gradient;
    BoundedMatrix<double, 3, 3> directions, hessian;
    CalculatePrincipalStretches(rKinematics, stretches, directions);
    TPotential::Derivatives(stretches, rKinematics.JMinusOne, TPotential::GetParameters(rMaterialProperties), gradient, hessian);

    // The symmetric part of N_a x N_b, in Voigt notation
    const auto calculate_basis = [&directions](const IndexType a, const IndexType b) {
        VoigtVectorType basis;
        for (IndexType k = 0; k < 6; ++k) {
            const IndexType i = Utilities::VoigtIndexes[k][0];
            const IndexType j = Utilities::VoigtIndexes[k][1];
            basis[k] = 0.5 * (directions(i, a) * directions(j, b) + directions(i, b) * directions(j, a));
        }
        return basis;
    };
    const std::array<VoigtVectorType, 3> principal_basis{calculate_basis(0, 0), calculate_basis(1, 1), calculate_basis(2, 2)};

    // The principal PK2 stresses
    array_1d<double, 3> principal_stress;
    for (IndexType a = 0; a < 3; ++a) {
        principal_stress[a] = gradient[a] / stretches[a];
    }

    if (ComputeStress) {
        noalias(rStress) = principal_stress[0] * principal_basis[0] + principal_stress[1] * principal_basis[1] + principal_stress[2] * principal_basis[2];
    }

    if (ComputeConstitutiveMatrix) {
        // principal_tangent(a, b) = 1/lambda_b dS_a/dlambda_b
        BoundedMatrix<double, 3, 3> principal_tangent;
        for (IndexType a = 0; a < 3; ++a) {
            for (IndexType b = 0; b < 3; ++b) {
                principal_tangent(a, b) = hessian(a, b) / (stretches[a] * stretches[b]);
            }
            principal_tangent(a, a) -= principal_stress[a] / (stretches[a] * stretches[a]);
        }

        rConstitutiveMatrix.clear();
        for (IndexType a = 0; a < 3; ++a) {
            for (IndexType b = 0; b < 3; ++b) {
                noalias(rConstitutiveMatrix) += principal_tangent(a, b) * outer_prod(principal_basis[a], principal_basis[b]);
            }
        }
        for (IndexType a = 0; a < 3; ++a) {
            for (IndexType b = a + 1; b < 3; ++b) {
                double shear_tangent;
                if (std::abs(stretches[b] - stretches[a]) > StretchTolerance) {
                    shear_tangent = (principal_stress[b] - principal_stress[a]) / ((stretches[b] - stretches[a]) * (stretches[b] + stretches[a]));
                } else {
                    // Average of the derivatives with respect to lambda_a^2 and lambda_b^2 of the numerator
                    shear_tangent = 0.25 * (principal_tangent(a, a) + principal_tangent(b, b) - principal_tangent(a, b) - principal_tangent(b, a));
                }
                const auto shear_basis = calculate_basis(a, b);
                noalias(rConstitutiveMatrix) += 4.0 * shear_tangent * outer_prod(shear_basis, shear_basis);
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential>
void GenericHyperElasticSpectralLaw3D<TPotential>::CalculatePrincipalStretches(
    const KinematicVariables& rKinematics,
    array_1d<double, 3>& rStretches,
    BoundedMatrix<double, 3, 3>& rDirections
    )
{
    // The eigenvectors of E and C = I + 2E are the same, but the eigenvalues of E are more accurate with small strains
    BoundedMatrix<double, 3, 3> strain, principal_strains;
    for (IndexType i = 0; i < 3; ++i) {
        for (IndexType j = 0; j < 3; ++j) {
            strain(i, j) = (i == j ? 1.0 : 0.5) * rKinematics.Strain[Utilities::VoigtComponent(i, j)];
        }
    }
    MathUtils<double>::GaussSeidelEigenSystem(strain, rDirections, principal_strains);
    for (IndexType a = 0; a < 3; ++a) {
        rStretches[a] = std::sqrt(1.0 + 2.0 * principal_strains(a, a));
    }
}

/***********************************************************************************/
/***********************************************************************************/

template class GenericHyperElasticSpectralLaw3D<OgdenPotential>;

} // namespace Kratos
