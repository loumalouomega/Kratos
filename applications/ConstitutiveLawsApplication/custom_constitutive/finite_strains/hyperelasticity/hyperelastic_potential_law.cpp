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

// Project includes
#include "utilities/math_utils.h"

// Application includes
#include "custom_constitutive/finite_strains/hyperelasticity/hyperelastic_potential_law.h"
#include "custom_constitutive/finite_strains/hyperelasticity/potentials/invariant_potentials.h"
#include "custom_constitutive/finite_strains/hyperelasticity/potentials/stretch_potentials.h"

namespace Kratos
{

template<LawHypothesis THypothesis>
typename HyperelasticPotentialLaw<THypothesis>::Response& HyperelasticPotentialLaw<THypothesis>::Response::operator+=(const Response& rOther)
{
    Energy += rOther.Energy;
    for (std::size_t i = 0; i < 6; ++i) {
        Stress[i] += rOther.Stress[i];
        for (std::size_t j = 0; j < 6; ++j) Tangent[i][j] += rOther.Tangent[i][j];
    }
    return *this;
}

template<LawHypothesis THypothesis>
HyperelasticPotentialLaw<THypothesis>::Kinematics::Kinematics(const Tensor& rC)
    : C(rC)
{
    const double determinant = MathUtils<double>::Det3(rC);
    KRATOS_ERROR_IF_NOT(determinant > 0.0) << "The determinant of the right Cauchy-Green tensor is " << determinant << ". The element is too distorted." << std::endl;
    double inverse_determinant;
    MathUtils<double>::InvertMatrix3(rC, InverseC, inverse_determinant);
    J = std::sqrt(determinant);
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
void HyperelasticPotentialLaw<THypothesis>::GetLawFeatures(typename ConstitutiveLaw::Features& rFeatures)
{
    BaseType::GetLawFeatures(rFeatures);
    if constexpr (THypothesis == LawHypothesis::PlaneStress) {
        rFeatures.mOptions.Set(ConstitutiveLaw::PLANE_STRAIN_LAW, false);
        rFeatures.mOptions.Set(ConstitutiveLaw::PLANE_STRESS_LAW);
    }
    rFeatures.mOptions.Set(ConstitutiveLaw::INFINITESIMAL_STRAINS, false);
    rFeatures.mOptions.Set(ConstitutiveLaw::FINITE_STRAINS);
    rFeatures.mStrainMeasures = {ConstitutiveLaw::StrainMeasure_Deformation_Gradient, ConstitutiveLaw::StrainMeasure_GreenLagrange};
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
void HyperelasticPotentialLaw<THypothesis>::AddProduct(
    const double Factor,
    const VoigtVector& rA,
    const VoigtVector& rB,
    VoigtMatrix& rTangent)
{
    for (std::size_t i = 0; i < 6; ++i) {
        for (std::size_t j = 0; j < 6; ++j) rTangent[i][j] += Factor * rA[i] * rB[j];
    }
}

template<LawHypothesis THypothesis>
void HyperelasticPotentialLaw<THypothesis>::AddSymmetricProduct(
    const double Factor,
    const Tensor& rA,
    VoigtMatrix& rTangent)
{
    constexpr std::size_t first[6] = {0, 1, 2, 0, 1, 0}, second[6] = {0, 1, 2, 1, 2, 2};
    for (std::size_t a = 0; a < 6; ++a) {
        for (std::size_t b = 0; b < 6; ++b) {
            const std::size_t i = first[a], j = second[a], k = first[b], l = second[b];
            rTangent[a][b] += 0.5 * Factor * (rA(i, k) * rA(j, l) + rA(i, l) * rA(j, k));
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
double HyperelasticPotentialLaw<THypothesis>::GetInitialBulkModulus(const Properties& rProperties) const
{
    if (rProperties.Has(BULK_MODULUS)) return rProperties[BULK_MODULUS];
    const double poisson_ratio = rProperties[POISSON_RATIO];
    return 2.0 * GetInitialShearModulus(rProperties) * (1.0 + poisson_ratio) / (3.0 * (1.0 - 2.0 * poisson_ratio));
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
typename HyperelasticPotentialLaw<THypothesis>::Response HyperelasticPotentialLaw<THypothesis>::CalculateIsochoricResponse(
    const Properties& rProperties,
    const Kinematics& rKinematics) const
{
    KRATOS_ERROR << "The potential of the hyperelastic law is not defined." << std::endl;
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
typename HyperelasticPotentialLaw<THypothesis>::Response HyperelasticPotentialLaw<THypothesis>::CalculateVolumetricResponse(
    const Properties& rProperties,
    const Kinematics& rKinematics) const
{
    Response response;
    if (!HasVolumetricPart()) return response;

    // S = J U' C^-1, and dS/dE = J (U' + J U'') C^-1 x C^-1 - 2 J U' (C^-1 (.) C^-1)
    const double bulk_modulus = GetInitialBulkModulus(rProperties);
    const double J = rKinematics.J;
    const double pressure = bulk_modulus * (J - 1.0);
    const VoigtVector inverse_C = FiniteStrainResponseUtilities::TensorToStress(rKinematics.InverseC);
    response.Energy = 0.5 * bulk_modulus * (J - 1.0) * (J - 1.0);
    for (std::size_t i = 0; i < 6; ++i) response.Stress[i] = J * pressure * inverse_C[i];
    AddProduct(J * (pressure + J * bulk_modulus), inverse_C, inverse_C, response.Tangent);
    AddSymmetricProduct(-2.0 * J * pressure, rKinematics.InverseC, response.Tangent);
    return response;
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
typename HyperelasticPotentialLaw<THypothesis>::Response HyperelasticPotentialLaw<THypothesis>::CalculateResponse(
    const Properties& rProperties,
    const Tensor& rC) const
{
    const Kinematics kinematics(rC);
    Response response = CalculateIsochoricResponse(rProperties, kinematics);
    response += CalculateVolumetricResponse(rProperties, kinematics);
    return response;
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
typename HyperelasticPotentialLaw<THypothesis>::Response HyperelasticPotentialLaw<THypothesis>::CalculatePlaneStressResponse(
    const Properties& rProperties,
    Tensor& rC) const
{
    const double area_change_2 = rC(0, 0) * rC(1, 1) - rC(0, 1) * rC(1, 0);
    KRATOS_ERROR_IF_NOT(area_change_2 > 0.0) << "The determinant of the right Cauchy-Green tensor in the plane is " << area_change_2 << ". The element is too distorted." << std::endl;

    // Newton iterations for the logarithm of the stretch of the thickness. The start is the solution for small strain
    const double shear_modulus = GetInitialShearModulus(rProperties), bulk_modulus = GetInitialBulkModulus(rProperties);
    const double poisson_ratio = 0.5 * (3.0 * bulk_modulus - 2.0 * shear_modulus) / (3.0 * bulk_modulus + shear_modulus);
    double log_stretch = -0.5 * std::log(area_change_2) * poisson_ratio / (1.0 - poisson_ratio);
    constexpr std::size_t max_iterations = 100;
    constexpr double max_increment = 0.5, tolerance = 1.0e-9; // The error after the last correction is of the order of its square
    Response response;
    bool is_converged = false;
    for (std::size_t iteration = 0; iteration <= max_iterations; ++iteration) {
        rC(2, 2) = std::exp(2.0 * log_stretch);
        response = CalculateResponse(rProperties, rC);
        if (is_converged) break;
        KRATOS_ERROR_IF(iteration == max_iterations) << "The thickness of the plane stress law has not been found. The potential may be unstable for this strain." << std::endl;
        const double stress = rC(2, 2) * response.Stress[2];
        const double slope = 2.0 * stress + rC(2, 2) * rC(2, 2) * response.Tangent[2][2];
        double increment = slope > 0.0 ? -stress / slope : (stress > 0.0 ? -max_increment : max_increment);
        is_converged = slope > 0.0 && std::abs(increment) < tolerance;
        increment = std::clamp(increment, -max_increment, max_increment);
        log_stretch += increment;
    }

    // The strain of the thickness is condensed
    KRATOS_ERROR_IF_NOT(response.Tangent[2][2] > 0.0) << "The thickness of the plane stress law is not stable." << std::endl;
    const VoigtMatrix tangent = response.Tangent;
    for (std::size_t i = 0; i < 6; ++i) {
        for (std::size_t j = 0; j < 6; ++j) response.Tangent[i][j] -= tangent[i][2] * tangent[2][j] / tangent[2][2];
    }
    return response;
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
typename HyperelasticPotentialLaw<THypothesis>::Response HyperelasticPotentialLaw<THypothesis>::CalculateElementResponse(
    ConstitutiveLaw::Parameters& rValues,
    const bool IsSpatial,
    Tensor& rC) const
{
    KRATOS_ERROR_IF(this->HasInitialState()) << "The hyperelastic laws of this class do not accept an initial state." << std::endl;

    // Some elements, as the membranes, only give the strain
    if (!IsSpatial && rValues.GetOptions().Is(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN)) {
        const Vector& r_strain = rValues.GetStrainVector();
        VoigtVector strain{};
        for (std::size_t i = 0; i < VoigtSize; ++i) {
            const std::size_t index = BaseType::GetModelIndex(i);
            strain[index] = index < 3 ? 2.0 * r_strain[i] : r_strain[i];
        }
        noalias(rC) = IdentityMatrix(3) + FiniteStrainResponseUtilities::StressToTensor(strain);
    } else {
        KRATOS_ERROR_IF(THypothesis == LawHypothesis::Axisymmetric && rValues.IsSetDeformationGradientF() && rValues.GetDeformationGradientF().size1() != 3)
            << "The axisymmetric law needs the deformation gradient with 3 x 3 components." << std::endl;
        const Tensor deformation_gradient = FiniteStrainResponseUtilities::GetDeformationGradient(rValues);
        noalias(rC) = prod(trans(deformation_gradient), deformation_gradient);
    }
    if constexpr (THypothesis == LawHypothesis::PlaneStress) {
        return CalculatePlaneStressResponse(rValues.GetMaterialProperties(), rC);
    } else {
        return CalculateResponse(rValues.GetMaterialProperties(), rC);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
void HyperelasticPotentialLaw<THypothesis>::CalculateMaterialResponse(
    ConstitutiveLaw::Parameters& rValues,
    const bool IsSpatial,
    const bool DivideByJacobian)
{
    KRATOS_TRY

    const Flags& r_options = rValues.GetOptions();
    const bool compute_stress = r_options.Is(ConstitutiveLaw::COMPUTE_STRESS);
    const bool compute_tangent = r_options.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
    if (r_options.IsNot(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN) && rValues.IsSetStrainVector()) {
        this->SetStress(FiniteStrainResponseUtilities::CalculateStrain(FiniteStrainResponseUtilities::GetDeformationGradient(rValues), IsSpatial), rValues.GetStrainVector());
    }
    if (!compute_stress && !compute_tangent) return;

    PrepareResponse(rValues);
    Tensor C;
    Response response = CalculateElementResponse(rValues, IsSpatial, C);
    if (IsSpatial) {
        Tensor deformation_gradient = FiniteStrainResponseUtilities::GetDeformationGradient(rValues);
        if constexpr (THypothesis == LawHypothesis::PlaneStress) deformation_gradient(2, 2) = std::sqrt(C(2, 2));
        const double factor = DivideByJacobian ? 1.0 / MathUtils<double>::Det3(deformation_gradient) : 1.0;
        FiniteStrainResponseUtilities::PushForward(deformation_gradient, factor, response.Stress, response.Tangent);
    }
    if (compute_stress) this->SetStress(response.Stress, rValues.GetStressVector());
    if (compute_tangent) this->SetTangent(response.Tangent, rValues.GetConstitutiveMatrix());

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
void HyperelasticPotentialLaw<THypothesis>::CalculateMaterialResponsePK2(ConstitutiveLaw::Parameters& rValues)
{
    CalculateMaterialResponse(rValues, false, false);
}

template<LawHypothesis THypothesis>
void HyperelasticPotentialLaw<THypothesis>::CalculateMaterialResponseKirchhoff(ConstitutiveLaw::Parameters& rValues)
{
    CalculateMaterialResponse(rValues, true, false);
}

template<LawHypothesis THypothesis>
void HyperelasticPotentialLaw<THypothesis>::CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    CalculateMaterialResponse(rValues, true, true);
}

template<LawHypothesis THypothesis>
void HyperelasticPotentialLaw<THypothesis>::CalculateMaterialResponsePK1(ConstitutiveLaw::Parameters& rValues)
{
    CalculateMaterialResponsePK2(rValues);
    if (rValues.GetOptions().Is(ConstitutiveLaw::COMPUTE_STRESS)) {
        this->TransformStresses(rValues.GetStressVector(), rValues.GetDeformationGradientF(), rValues.GetDeterminantF(), ConstitutiveLaw::StressMeasure_PK2, ConstitutiveLaw::StressMeasure_PK1);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
double& HyperelasticPotentialLaw<THypothesis>::CalculateValue(
    ConstitutiveLaw::Parameters& rValues,
    const Variable<double>& rVariable,
    double& rValue)
{
    rValue = 0.0;
    if (rVariable == STRAIN_ENERGY || (THypothesis == LawHypothesis::PlaneStress && rVariable == OUT_OF_PLANE_STRAIN)) {
        PrepareResponse(rValues);
        Tensor C;
        const Response response = CalculateElementResponse(rValues, false, C);
        rValue = rVariable == STRAIN_ENERGY ? response.Energy : 0.5 * (C(2, 2) - 1.0);
    }
    return rValue;
}

/***********************************************************************************/
/***********************************************************************************/

template<LawHypothesis THypothesis>
int HyperelasticPotentialLaw<THypothesis>::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    const double shear_modulus = GetInitialShearModulus(rMaterialProperties);
    KRATOS_ERROR_IF_NOT(shear_modulus > 0.0) << "The initial shear modulus of the potential must be positive. Its value is " << shear_modulus << "." << std::endl;
    if (HasVolumetricPart()) {
        KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(BULK_MODULUS) || rMaterialProperties.Has(POISSON_RATIO)) << "Neither BULK_MODULUS nor POISSON_RATIO is defined in the properties." << std::endl;
        KRATOS_ERROR_IF(!rMaterialProperties.Has(BULK_MODULUS) && (rMaterialProperties[POISSON_RATIO] >= 0.5 || rMaterialProperties[POISSON_RATIO] <= -1.0))
            << "POISSON_RATIO must be between -1 and 0.5." << std::endl;
    }
    const double bulk_modulus = GetInitialBulkModulus(rMaterialProperties);
    KRATOS_ERROR_IF_NOT(bulk_modulus > 0.0) << "The initial bulk modulus must be positive. Its value is " << bulk_modulus << "." << std::endl;
    return 0;
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential, LawHypothesis THypothesis>
typename InvariantHyperelasticLaw<TPotential, THypothesis>::Response InvariantHyperelasticLaw<TPotential, THypothesis>::CalculateIsochoricResponse(
    const Properties& rProperties,
    const Kinematics& rKinematics) const
{
    using VoigtVector = typename BaseType::VoigtVector;
    const Tensor& r_C = rKinematics.C;
    const double trace = r_C(0, 0) + r_C(1, 1) + r_C(2, 2);
    const Tensor D = trace * IdentityMatrix(3) - r_C; // Derivative of the second invariant
    const double second_invariant = 0.5 * inner_prod(row(r_C, 0), row(D, 0)) + 0.5 * inner_prod(row(r_C, 1), row(D, 1)) + 0.5 * inner_prod(row(r_C, 2), row(D, 2));
    const double factor_1 = std::pow(rKinematics.J, -2.0 / 3.0), factor_2 = factor_1 * factor_1;
    const auto potential = TPotential::Calculate(rProperties, factor_1 * trace, factor_2 * second_invariant);

    // First derivatives of the isochoric invariants with respect to C
    const VoigtVector identity{1.0, 1.0, 1.0, 0.0, 0.0, 0.0};
    const VoigtVector inverse_C = FiniteStrainResponseUtilities::TensorToStress(rKinematics.InverseC);
    const VoigtVector D_vector = FiniteStrainResponseUtilities::TensorToStress(D);
    VoigtVector derivative_1, derivative_2;
    Response response;
    response.Energy = potential.Energy;
    for (std::size_t i = 0; i < 6; ++i) {
        derivative_1[i] = factor_1 * (identity[i] - trace / 3.0 * inverse_C[i]);
        derivative_2[i] = factor_2 * (D_vector[i] - 2.0 / 3.0 * second_invariant * inverse_C[i]);
        response.Stress[i] = 2.0 * (potential.D1 * derivative_1[i] + potential.D2 * derivative_2[i]);
    }

    // Second derivatives
    auto& r_tangent = response.Tangent;
    const double k_1 = 4.0 * potential.D1 * factor_1, k_2 = 4.0 * potential.D2 * factor_2;
    BaseType::AddProduct(-k_1 / 3.0, identity, inverse_C, r_tangent);
    BaseType::AddProduct(-k_1 / 3.0, inverse_C, identity, r_tangent);
    BaseType::AddProduct(k_1 * trace / 9.0 + k_2 * 4.0 / 9.0 * second_invariant, inverse_C, inverse_C, r_tangent);
    BaseType::AddSymmetricProduct(k_1 * trace / 3.0 + k_2 * 2.0 / 3.0 * second_invariant, rKinematics.InverseC, r_tangent);
    if (potential.D2 != 0.0) {
        BaseType::AddProduct(k_2, identity, identity, r_tangent);
        BaseType::AddSymmetricProduct(-k_2, IdentityMatrix(3), r_tangent);
        BaseType::AddProduct(-2.0 / 3.0 * k_2, D_vector, inverse_C, r_tangent);
        BaseType::AddProduct(-2.0 / 3.0 * k_2, inverse_C, D_vector, r_tangent);
    }
    BaseType::AddProduct(4.0 * potential.D11, derivative_1, derivative_1, r_tangent);
    BaseType::AddProduct(4.0 * potential.D22, derivative_2, derivative_2, r_tangent);
    BaseType::AddProduct(4.0 * potential.D12, derivative_1, derivative_2, r_tangent);
    BaseType::AddProduct(4.0 * potential.D12, derivative_2, derivative_1, r_tangent);
    return response;
}

template<class TPotential, LawHypothesis THypothesis>
double InvariantHyperelasticLaw<TPotential, THypothesis>::GetInitialShearModulus(const Properties& rProperties) const
{
    const auto potential = TPotential::Calculate(rProperties, 3.0, 3.0);
    return 2.0 * (potential.D1 + potential.D2);
}

template<class TPotential, LawHypothesis THypothesis>
int InvariantHyperelasticLaw<TPotential, THypothesis>::Check(
    const Properties& rMaterialProperties,
    const ConstitutiveLaw::GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    TPotential::Check(rMaterialProperties);
    return BaseType::Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

template<class TPotential, LawHypothesis THypothesis>
typename StretchHyperelasticLaw<TPotential, THypothesis>::Response StretchHyperelasticLaw<TPotential, THypothesis>::CalculateIsochoricResponse(
    const Properties& rProperties,
    const Kinematics& rKinematics) const
{
    std::array<double, 3> eigenvalues, log_stretches;
    Tensor eigenvectors;
    LogarithmicStrainUtilities::CalculateEigenSystem(rKinematics.C, eigenvalues, eigenvectors);
    for (std::size_t i = 0; i < 3; ++i) log_stretches[i] = 0.5 * std::log(eigenvalues[i]);
    const auto potential = TPotential::Calculate(rProperties, log_stretches);

    // Symmetric part of N_i x N_j
    const auto product = [&eigenvectors](const std::size_t i, const std::size_t j) {
        const auto component = [&](const std::size_t a, const std::size_t b) {
            return 0.5 * (eigenvectors(a, i) * eigenvectors(b, j) + eigenvectors(b, i) * eigenvectors(a, j));
        };
        return VoigtVector{component(0, 0), component(1, 1), component(2, 2), component(0, 1), component(1, 2), component(0, 2)};
    };
    const std::array<VoigtVector, 3> bases{product(0, 0), product(1, 1), product(2, 2)};

    Response response;
    response.Energy = potential.Energy;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t a = 0; a < 6; ++a) response.Stress[a] += potential.Stress[i] / eigenvalues[i] * bases[i][a];
        for (std::size_t j = 0; j < 3; ++j) {
            const double derivative = potential.Tangent[i][j] - (i == j ? 2.0 * potential.Stress[i] : 0.0);
            BaseType::AddProduct(derivative / (eigenvalues[i] * eigenvalues[j]), bases[i], bases[j], response.Tangent);
        }

        // (S_i - S_j) / (x_i - x_j), with x the eigenvalues of C
        const std::size_t j = i == 2 ? 0 : i + 1;
        const double slope = potential.Slopes[i] * LogarithmicStrainUtilities::FirstDividedDifference(eigenvalues[i], eigenvalues[j]);
        const double quotient = (slope * eigenvalues[i] - potential.Stress[i]) / (eigenvalues[i] * eigenvalues[j]);
        const VoigtVector shear_basis = product(i, j);
        BaseType::AddProduct(4.0 * quotient, shear_basis, shear_basis, response.Tangent);
    }
    return response;
}

template<class TPotential, LawHypothesis THypothesis>
double StretchHyperelasticLaw<TPotential, THypothesis>::GetInitialShearModulus(const Properties& rProperties) const
{
    return TPotential::GetShearModulus(rProperties);
}

template<class TPotential, LawHypothesis THypothesis>
double StretchHyperelasticLaw<TPotential, THypothesis>::GetInitialBulkModulus(const Properties& rProperties) const
{
    if constexpr (TPotential::HasVolumetricPart) return BaseType::GetInitialBulkModulus(rProperties);
    else return TPotential::GetBulkModulus(rProperties);
}

template<class TPotential, LawHypothesis THypothesis>
int StretchHyperelasticLaw<TPotential, THypothesis>::Check(
    const Properties& rMaterialProperties,
    const ConstitutiveLaw::GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    TPotential::Check(rMaterialProperties);
    return BaseType::Check(rMaterialProperties, rElementGeometry, rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

template class HyperelasticPotentialLaw<LawHypothesis::ThreeDimensional>;
template class InvariantHyperelasticLaw<MooneyRivlinPotential, LawHypothesis::ThreeDimensional>;
template class InvariantHyperelasticLaw<YeohPotential, LawHypothesis::ThreeDimensional>;
template class StretchHyperelasticLaw<OgdenPotential, LawHypothesis::ThreeDimensional>;
template class StretchHyperelasticLaw<FoamPotential, LawHypothesis::ThreeDimensional>;

template class HyperelasticPotentialLaw<LawHypothesis::PlaneStrain>;
template class InvariantHyperelasticLaw<MooneyRivlinPotential, LawHypothesis::PlaneStrain>;
template class InvariantHyperelasticLaw<YeohPotential, LawHypothesis::PlaneStrain>;
template class StretchHyperelasticLaw<OgdenPotential, LawHypothesis::PlaneStrain>;
template class StretchHyperelasticLaw<FoamPotential, LawHypothesis::PlaneStrain>;

template class HyperelasticPotentialLaw<LawHypothesis::PlaneStress>;
template class InvariantHyperelasticLaw<MooneyRivlinPotential, LawHypothesis::PlaneStress>;
template class InvariantHyperelasticLaw<YeohPotential, LawHypothesis::PlaneStress>;
template class StretchHyperelasticLaw<OgdenPotential, LawHypothesis::PlaneStress>;
template class StretchHyperelasticLaw<FoamPotential, LawHypothesis::PlaneStress>;

template class HyperelasticPotentialLaw<LawHypothesis::Axisymmetric>;
template class InvariantHyperelasticLaw<MooneyRivlinPotential, LawHypothesis::Axisymmetric>;
template class InvariantHyperelasticLaw<YeohPotential, LawHypothesis::Axisymmetric>;
template class StretchHyperelasticLaw<OgdenPotential, LawHypothesis::Axisymmetric>;
template class StretchHyperelasticLaw<FoamPotential, LawHypothesis::Axisymmetric>;

} // namespace Kratos
