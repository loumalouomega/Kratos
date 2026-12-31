// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <type_traits>

// External includes

// Project includes
#include "solid_shell_element_ssolag_3D8N.h"
#include "integration/integration_point_utilities.h"
#include "structural_mechanics_application_variables.h"
#include "custom_utilities/structural_mechanics_element_utilities.h"
#include "utilities/integration_utilities.h"
#include "utilities/math_utils.h"

namespace Kratos
{

namespace
{

/// Number of points across the thickness for each integration order, the same as in the SPRISM element
constexpr std::array<std::size_t, 5> ThicknessPoints = {2, 3, 5, 7, 11};

/// Local coordinates of the middle of the sides, in the order A, B, C, D
constexpr double SideCoordinates[4][2] = {{-1.0, 0.0}, {0.0, -1.0}, {1.0, 0.0}, {0.0, 1.0}};

/// Local direction of the sides: xi = 0, eta = 1
constexpr std::size_t SideDirection[4] = {1, 0, 1, 0};

/// Default stabilization factors
constexpr double DefaultStabilization = 0.15;

/// Integral of the square of the linear shear strains on the face. This is the value used in the paper, the exact one is 1/3
constexpr double ShearStabilizationIntegral = 4.0 / 9.0;

/// Solution of the enhanced parameter. The convergence is quadratic, so the error is much lower than the tolerance of the last increment
constexpr std::size_t MaxEnhancedIterations = 20;
constexpr double EnhancedTolerance = 1.0e-8;

/// First divided difference of the logarithm, (ln(a) - ln(b)) / (a - b)
double LogarithmDifference(const double A, const double B)
{
    const double x = (A - B) / B;
    return (x == 0.0 ? 1.0 : std::log1p(x) / x) / B;
}

/// Second divided difference of the logarithm. It is symmetric, and also defined when some values are equal
double LogarithmDifference(const double A, const double B, const double C)
{
    std::array<double, 3> values{A, B, C};
    std::sort(values.begin(), values.end());
    const double gap = values[2] - values[0];
    const double mean = (A + B + C) / 3.0;
    if (gap < 1.0e-4 * mean) { // Series around the mean, to avoid the cancellation errors
        const double sum = std::pow(A - mean, 2) + std::pow(B - mean, 2) + std::pow(C - mean, 2);
        return -(0.5 + 0.125 * sum / (mean * mean)) / (mean * mean);
    }
    return (LogarithmDifference(values[2], values[1]) - LogarithmDifference(values[1], values[0])) / gap;
}

/// Eigenvalues of C = F^T F. The eigenvectors are the columns of the matrix
array_1d<double, 3> CalculatePrincipalValues(const Matrix& rF, Matrix& rEigenvectors)
{
    const Matrix C = prod(trans(rF), rF);
    Matrix eigenvalues;
    MathUtils<double>::GaussSeidelEigenSystem(C, rEigenvectors, eigenvalues, 1.0e-24, 100);
    array_1d<double, 3> principal_values;
    for (std::size_t i = 0; i < 3; ++i) {
        principal_values[i] = eigenvalues(i, i);
        KRATOS_ERROR_IF(principal_values[i] <= 0.0) << "The right Cauchy-Green tensor is not positive definite: " << C << std::endl;
    }
    return principal_values;
}

/// Logarithmic strain, in Voigt notation
Vector CalculateLogarithmicStrain(const Matrix& rF)
{
    Matrix eigenvectors;
    const array_1d<double, 3> principal_values = CalculatePrincipalValues(rF, eigenvectors);
    Matrix strain = ZeroMatrix(3, 3);
    for (std::size_t i = 0; i < 3; ++i) {
        noalias(strain) += 0.5 * std::log(principal_values[i]) * outer_prod(column(eigenvectors, i), column(eigenvectors, i));
    }
    return MathUtils<double>::StrainTensorToVector(strain, 6);
}

/**
 * @brief Transforms the stress conjugate to the logarithmic strain to PK2, and its constitutive matrix (if requested) to dS/dE
 * @details With E the Green-Lagrange strain, e the logarithmic one, and all the components in the principal axes of C:
 *     de_ab = ln[a,b] dE_ab,   S_ab = ln[a,b] T_ab,   T : d2e = 2 T_ab ln[a,c,b] (dE1_ac dE2_cb + dE2_ac dE1_cb)
 * where ln[...] are the divided differences of the logarithm at the eigenvalues of C
 */
void TransformLogarithmicResponse(
    const Matrix& rF,
    Vector& rStress,
    Matrix* pConstitutiveMatrix
    )
{
    Matrix Q;
    const array_1d<double, 3> c = CalculatePrincipalValues(rF, Q);

    // The unit Green-Lagrange strains in the principal axes, and P = de/dE
    std::array<Matrix, 6> unit_strains;
    Matrix P(6, 6);
    for (std::size_t i = 0; i < 6; ++i) {
        Vector unit_vector = ZeroVector(6);
        unit_vector[i] = 1.0;
        const Matrix unit_strain = MathUtils<double>::StrainVectorToTensor(unit_vector);
        const Matrix aux = prod(unit_strain, Q);
        unit_strains[i] = prod(trans(Q), aux);
        Matrix logarithmic_strain(3, 3);
        for (std::size_t a = 0; a < 3; ++a) {
            for (std::size_t b = 0; b < 3; ++b) {
                logarithmic_strain(a, b) = LogarithmDifference(c[a], c[b]) * unit_strains[i](a, b);
            }
        }
        const Matrix aux_rotated = prod(logarithmic_strain, trans(Q));
        const Matrix rotated_strain = prod(Q, aux_rotated);
        noalias(column(P, i)) = MathUtils<double>::StrainTensorToVector(rotated_strain, 6);
    }

    if (pConstitutiveMatrix != nullptr) {
        const Matrix D_P = prod(*pConstitutiveMatrix, P);
        noalias(*pConstitutiveMatrix) = prod(trans(P), D_P);

        const Matrix stress = MathUtils<double>::StressVectorToTensor(rStress);
        const Matrix aux = prod(stress, Q);
        const Matrix T = prod(trans(Q), aux);
        for (std::size_t a = 0; a < 3; ++a) {
            for (std::size_t b = 0; b < 3; ++b) {
                for (std::size_t k = 0; k < 3; ++k) {
                    const double factor = 2.0 * T(a, b) * LogarithmDifference(c[a], c[k], c[b]);
                    for (std::size_t i = 0; i < 6; ++i) {
                        for (std::size_t j = 0; j < 6; ++j) {
                            (*pConstitutiveMatrix)(i, j) += factor * (unit_strains[i](a, k) * unit_strains[j](k, b) + unit_strains[j](a, k) * unit_strains[i](k, b));
                        }
                    }
                }
            }
        }
    }

    const Vector logarithmic_stress = rStress;
    noalias(rStress) = prod(trans(P), logarithmic_stress);
}

std::size_t RuleIndex(const GeometryData::IntegrationMethod ThisMethod)
{
    const std::size_t index = static_cast<std::size_t>(ThisMethod);
    KRATOS_DEBUG_ERROR_IF(index >= ThicknessPoints.size()) << "Integration method not available in SolidShellElementSsolag3D8N" << std::endl;
    return index;
}

/// One point in the plane, Gauss-Legendre across the thickness
const Element::GeometryType::IntegrationPointsArrayType& ThicknessRule(const GeometryData::IntegrationMethod ThisMethod)
{
    static const auto s_rules = []() {
        std::array<Element::GeometryType::IntegrationPointsArrayType, ThicknessPoints.size()> rules;
        for (std::size_t i = 0; i < rules.size(); ++i) {
            Element::GeometryType::IntegrationPointsArrayType line_points;
            IntegrationPointUtilities::CreateIntegrationPoints1DGauss(line_points, {-1.0, 1.0}, ThicknessPoints[i]);
            for (const auto& r_point : line_points) {
                rules[i].push_back(IntegrationPoint<3>(0.0, 0.0, r_point.X(), 4.0 * r_point.Weight())); // 4 is the area of the plane xi-eta
            }
        }
        return rules;
    }();
    return s_rules[RuleIndex(ThisMethod)];
}

/// Rows and columns of the in-plane part of the Jacobian in the given axes
BoundedMatrix<double, 2, 2> InPlaneJacobian(
    const BoundedMatrix<double, 3, 3>& rJ0,
    const BoundedMatrix<double, 3, 3>& rAxes
    )
{
    BoundedMatrix<double, 2, 2> j_plane = ZeroMatrix(2, 2);
    for (std::size_t i = 0; i < 2; ++i) {
        for (std::size_t j = 0; j < 2; ++j) {
            for (std::size_t k = 0; k < 3; ++k) {
                j_plane(i, j) += rAxes(k, i) * rJ0(k, j);
            }
        }
    }
    return j_plane;
}

/// Unit normal to the xi-eta plane
array_1d<double, 3> UnitNormal(const BoundedMatrix<double, 3, 3>& rJ0)
{
    const array_1d<double, 3> x_xi = column(rJ0, 0);
    const array_1d<double, 3> x_eta = column(rJ0, 1);
    array_1d<double, 3> normal;
    MathUtils<double>::CrossProduct(normal, x_xi, x_eta);
    normal /= norm_2(normal);
    return normal;
}

/// The axes of the element centre, rotated around the intersection of both tangent planes until t3 is normal to the xi-eta plane of the point
BoundedMatrix<double, 3, 3> RotateAxesToPoint(
    const BoundedMatrix<double, 3, 3>& rCentreAxes,
    const BoundedMatrix<double, 3, 3>& rJ0
    )
{
    const array_1d<double, 3> centre_normal = column(rCentreAxes, 2);
    const array_1d<double, 3> normal = UnitNormal(rJ0);
    // The axis of rotation, with the sine of the angle as length. It does not need to be a unit vector, so parallel planes are not a special case
    array_1d<double, 3> axis;
    MathUtils<double>::CrossProduct(axis, centre_normal, normal);
    const double cosine = inner_prod(centre_normal, normal);

    BoundedMatrix<double, 3, 3> axes;
    for (std::size_t i = 0; i < 3; ++i) {
        const array_1d<double, 3> t = column(rCentreAxes, i);
        array_1d<double, 3> axis_x_t;
        MathUtils<double>::CrossProduct(axis_x_t, axis, t);
        const double projection = inner_prod(axis, t) / (1.0 + cosine);
        for (std::size_t j = 0; j < 3; ++j) {
            axes(j, i) = cosine * t[j] + axis_x_t[j] + projection * axis[j];
        }
    }
    return axes;
}

/// Derivatives of the shape functions along t3
array_1d<double, 8> CalculateNormalDerivatives(
    const Matrix& rDN_De,
    const BoundedMatrix<double, 3, 3>& rJ0,
    const BoundedMatrix<double, 3, 3>& rAxes
    )
{
    BoundedMatrix<double, 3, 3> inv_J0;
    double det_J0;
    MathUtils<double>::InvertMatrix(rJ0, inv_J0, det_J0);
    const array_1d<double, 3> normal = column(rAxes, 2);
    const array_1d<double, 3> local_normal = prod(inv_J0, normal);
    const array_1d<double, 8> derivatives = prod(rDN_De, local_normal);
    return derivatives;
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

SolidShellElementSsolag3D8N::SolidShellElementSsolag3D8N(IndexType NewId, GeometryType::Pointer pGeometry)
    : BaseType(NewId, pGeometry)
{
    mThisIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_1; // Two points across the thickness
}

/***********************************************************************************/
/***********************************************************************************/

SolidShellElementSsolag3D8N::SolidShellElementSsolag3D8N(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties)
    : BaseType(NewId, pGeometry, pProperties)
{
    mThisIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_1; // Two points across the thickness
}

/***********************************************************************************/
/***********************************************************************************/

Element::Pointer SolidShellElementSsolag3D8N::Create(
    IndexType NewId,
    GeometryType::Pointer pGeom,
    PropertiesType::Pointer pProperties
    ) const
{
    return Kratos::make_intrusive<SolidShellElementSsolag3D8N>(NewId, pGeom, pProperties);
}

/***********************************************************************************/
/***********************************************************************************/

Element::Pointer SolidShellElementSsolag3D8N::Create(
    IndexType NewId,
    NodesArrayType const& rThisNodes,
    PropertiesType::Pointer pProperties
    ) const
{
    return Kratos::make_intrusive<SolidShellElementSsolag3D8N>(NewId, GetGeometry().Create(rThisNodes), pProperties);
}

/***********************************************************************************/
/***********************************************************************************/

Element::Pointer SolidShellElementSsolag3D8N::Clone(
    IndexType NewId,
    NodesArrayType const& rThisNodes
    ) const
{
    KRATOS_TRY

    auto p_new_elem = Kratos::make_intrusive<SolidShellElementSsolag3D8N>(NewId, GetGeometry().Create(rThisNodes), pGetProperties());
    p_new_elem->SetData(this->GetData());
    p_new_elem->Set(Flags(*this));
    p_new_elem->SetIntegrationMethod(mThisIntegrationMethod);

    // The laws may have history, so they can not be shared
    std::vector<ConstitutiveLaw::Pointer> constitutive_laws;
    for (const auto& rp_law : mConstitutiveLawVector) {
        constitutive_laws.push_back(rp_law->Clone());
    }
    p_new_elem->SetConstitutiveLawVector(constitutive_laws);
    p_new_elem->mElasticStrainRatios = mElasticStrainRatios;

    return p_new_elem;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    // Initialization should not be done again in a restart!
    if (!rCurrentProcessInfo[IS_RESTARTED] && GetProperties().Has(INTEGRATION_ORDER)) {
        const int integration_order = GetProperties()[INTEGRATION_ORDER];
        KRATOS_ERROR_IF(integration_order < 0 || integration_order >= static_cast<int>(ThicknessPoints.size()))
            << "INTEGRATION_ORDER " << integration_order << " is not available in SolidShellElementSsolag3D8N, it must be between 0 and 4" << std::endl;
        mThisIntegrationMethod = static_cast<IntegrationMethod>(integration_order);
    }

    BaseType::Initialize(rCurrentProcessInfo);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

bool SolidShellElementSsolag3D8N::IsExplicit() const
{
    const auto& r_properties = GetProperties();
    return r_properties.Has(PURE_EXPLICIT_RHS_COMPUTATION) && r_properties[PURE_EXPLICIT_RHS_COMPUTATION];
}

/***********************************************************************************/
/***********************************************************************************/

bool SolidShellElementSsolag3D8N::UseElementProvidedStrain() const
{
    const auto& r_properties = GetProperties();
    return r_properties.Has(CONSIDER_LOGARITHMIC_STRAIN_SSOLAG_ELEMENT) && r_properties[CONSIDER_LOGARITHMIC_STRAIN_SSOLAG_ELEMENT];
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::SetConstitutiveVariables(
    KinematicVariables& rThisKinematicVariables,
    ConstitutiveVariables& rThisConstitutiveVariables,
    ConstitutiveLaw::Parameters& rValues,
    const IndexType PointNumber,
    const GeometryType::IntegrationPointsArrayType& IntegrationPoints
    )
{
    BaseType::SetConstitutiveVariables(rThisKinematicVariables, rThisConstitutiveVariables, rValues, PointNumber, IntegrationPoints);

    if (UseElementProvidedStrain()) {
        noalias(rThisConstitutiveVariables.StrainVector) = CalculateLogarithmicStrain(rThisKinematicVariables.F);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateConstitutiveVariables(
    KinematicVariables& rThisKinematicVariables,
    ConstitutiveVariables& rThisConstitutiveVariables,
    ConstitutiveLaw::Parameters& rValues,
    const IndexType PointNumber,
    const GeometryType::IntegrationPointsArrayType& IntegrationPoints,
    const ConstitutiveLaw::StressMeasure ThisStressMeasure,
    const bool IsElementRotated
    )
{
    if (!UseElementProvidedStrain()) {
        BaseType::CalculateConstitutiveVariables(rThisKinematicVariables, rThisConstitutiveVariables, rValues, PointNumber, IntegrationPoints, ThisStressMeasure, IsElementRotated);
        return;
    }

    // The transformation of the constitutive matrix needs the stress
    Flags& r_options = rValues.GetOptions();
    const bool compute_stress = r_options.Is(ConstitutiveLaw::COMPUTE_STRESS);
    const bool compute_tensor = r_options.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
    r_options.Set(ConstitutiveLaw::COMPUTE_STRESS, compute_stress || compute_tensor);
    BaseType::CalculateConstitutiveVariables(rThisKinematicVariables, rThisConstitutiveVariables, rValues, PointNumber, IntegrationPoints, GetStressMeasure(), false);
    r_options.Set(ConstitutiveLaw::COMPUTE_STRESS, compute_stress);

    const Matrix& r_F = rThisKinematicVariables.F;
    if (compute_stress || compute_tensor) {
        TransformLogarithmicResponse(r_F, rThisConstitutiveVariables.StressVector, compute_tensor ? &rThisConstitutiveVariables.D : nullptr);
    }
    const Matrix green_lagrange_strain = 0.5 * (prod(trans(r_F), r_F) - IdentityMatrix(3));
    noalias(rThisConstitutiveVariables.StrainVector) = MathUtils<double>::StrainTensorToVector(green_lagrange_strain, 6);
}

/***********************************************************************************/
/***********************************************************************************/

bool SolidShellElementSsolag3D8N::IsDeformationGradientEnhanced() const
{
    const auto& r_properties = GetProperties();
    return r_properties.Has(ENHANCED_DEFORMATION_GRADIENT_SSOLAG_ELEMENT) && r_properties[ENHANCED_DEFORMATION_GRADIENT_SSOLAG_ELEMENT];
}

/***********************************************************************************/
/***********************************************************************************/

double SolidShellElementSsolag3D8N::CalculateExplicitCouplingProduct() const
{
    const auto& r_geometry = GetGeometry();
    double product = 0.0;
    for (IndexType i = 0; i < 24; ++i) {
        product += mExplicitCoupling[i] * r_geometry[i / 3].FastGetSolutionStepValue(DISPLACEMENT)[i % 3];
    }
    return product;
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::FinalizeNonLinearIteration(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    BaseType::FinalizeNonLinearIteration(rCurrentProcessInfo);

    if (IsExplicit()) {
        const double product = CalculateExplicitCouplingProduct();
        this->GetValue(ALPHA_EAS) -= product - mExplicitReference;
        mExplicitReference = product;
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    // The laws must be updated with the parameter of the final displacements
    AssumedStrains assumed_strains;
    CalculateAssumedStrains(assumed_strains);
    if (!IsExplicit()) {
        SolveEnhancedParameter(assumed_strains, rCurrentProcessInfo);
    }

    BaseType::FinalizeSolutionStep(rCurrentProcessInfo);

    // PLASTIC_STRAIN_VECTOR is defined in the ConstitutiveLawsApplication, which depends on this one
    const std::string variable_name = "PLASTIC_STRAIN_VECTOR";
    if (!KratosComponents<Variable<Vector>>::Has(variable_name)) {
        return;
    }
    const auto& r_plastic_strain_variable = KratosComponents<Variable<Vector>>::Get(variable_name);
    if (!mConstitutiveLawVector[0]->Has(r_plastic_strain_variable)) {
        return;
    }

    noalias(mElasticStrainRatios) = ZeroVector(2);
    const auto& integration_points = ThicknessRule(mThisIntegrationMethod);
    KinematicVariables this_kinematic_variables(6, 3, 8);
    Vector plastic_strain;
    for (IndexType i_point = 0; i_point < integration_points.size(); ++i_point) {
        const double zeta = integration_points[i_point].Z();
        double shear_strain = 0.5 * (1.0 - zeta) * assumed_strains.Faces[0].CMembrane[2] + 0.5 * (1.0 + zeta) * assumed_strains.Faces[1].CMembrane[2];
        if (UseElementProvidedStrain()) {
            CalculateKinematicVariables(this_kinematic_variables, assumed_strains, this->GetValue(ALPHA_EAS), i_point);
            shear_strain = CalculateLogarithmicStrain(this_kinematic_variables.F)[3];
        }
        double ratio = 1.0;
        if (std::abs(shear_strain) > 1.0e-12) {
            mConstitutiveLawVector[i_point]->GetValue(r_plastic_strain_variable, plastic_strain);
            ratio = std::clamp(1.0 - plastic_strain[3] / shear_strain, 0.0, 1.0);
        }
        // The weights of the points, divided by the area of the plane, add up to 2. The functions of each face have an integral of 1
        const double weight = 0.25 * integration_points[i_point].Weight();
        mElasticStrainRatios[0] += 0.5 * (1.0 - zeta) * weight * ratio;
        mElasticStrainRatios[1] += 0.5 * (1.0 + zeta) * weight * ratio;
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

const Element::GeometryType::IntegrationPointsArrayType SolidShellElementSsolag3D8N::IntegrationPoints() const
{
    return ThicknessRule(mThisIntegrationMethod);
}

/***********************************************************************************/
/***********************************************************************************/

const Element::GeometryType::IntegrationPointsArrayType SolidShellElementSsolag3D8N::IntegrationPoints(IntegrationMethod ThisMethod) const
{
    return ThicknessRule(mThisIntegrationMethod);
}

/***********************************************************************************/
/***********************************************************************************/

const Matrix& SolidShellElementSsolag3D8N::ShapeFunctionsValues(IntegrationMethod ThisMethod) const
{
    static const auto s_values = []() {
        std::array<Matrix, ThicknessPoints.size()> values;
        for (std::size_t i = 0; i < values.size(); ++i) {
            const auto& points = ThicknessRule(static_cast<IntegrationMethod>(i));
            values[i].resize(points.size(), 8, false);
            for (std::size_t j = 0; j < points.size(); ++j) {
                for (std::size_t k = 0; k < 8; ++k) {
                    values[i](j, k) = 0.125 * (k < 4 ? 1.0 - points[j].Z() : 1.0 + points[j].Z());
                }
            }
        }
        return values;
    }();
    return s_values[RuleIndex(mThisIntegrationMethod)];
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateMassMatrix(
    MatrixType& rMassMatrix,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    KRATOS_TRY

    const auto& r_properties = GetProperties();
    KRATOS_ERROR_IF_NOT(r_properties.Has(DENSITY)) << "DENSITY has to be provided for the calculation of the MassMatrix!" << std::endl;

    if (StructuralMechanicsElementUtilities::ComputeLumpedMassMatrix(r_properties, rCurrentProcessInfo)) {
        BaseType::CalculateMassMatrix(rMassMatrix, rCurrentProcessInfo);
        return;
    }

    if (rMassMatrix.size1() != 24 || rMassMatrix.size2() != 24) {
        rMassMatrix.resize(24, 24, false);
    }
    noalias(rMassMatrix) = ZeroMatrix(24, 24);

    const auto& r_geometry = GetGeometry();
    const double density = StructuralMechanicsElementUtilities::GetDensityForMassMatrixComputation(*this);
    const auto integration_method = IntegrationUtilities::GetIntegrationMethodForExactMassMatrixEvaluation(r_geometry);
    const auto& r_integration_points = r_geometry.IntegrationPoints(integration_method);
    const Matrix& r_N_values = r_geometry.ShapeFunctionsValues(integration_method);

    Matrix DN_De;
    BoundedMatrix<double, 3, 3> J0;
    for (IndexType i_point = 0; i_point < r_integration_points.size(); ++i_point) {
        const auto& r_point = r_integration_points[i_point];
        CalculateReferenceJacobian(r_point.X(), r_point.Y(), r_point.Z(), DN_De, J0);
        const double weight = density * r_point.Weight() * MathUtils<double>::Det(J0);
        for (IndexType i = 0; i < 8; ++i) {
            for (IndexType j = 0; j < 8; ++j) {
                const double value = weight * r_N_values(i_point, i) * r_N_values(i_point, j);
                for (IndexType k = 0; k < 3; ++k) {
                    rMassMatrix(3 * i + k, 3 * j + k) += value;
                }
            }
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateLumpedMassVector(
    VectorType& rLumpedMassVector,
    const ProcessInfo& rCurrentProcessInfo
    ) const
{
    KRATOS_TRY

    if (rLumpedMassVector.size() != 24) {
        rLumpedMassVector.resize(24, false);
    }

    const auto& r_geometry = GetGeometry();
    const double total_mass = r_geometry.DomainSize() * StructuralMechanicsElementUtilities::GetDensityForMassMatrixComputation(*this);

    Vector lumping_factors;
    lumping_factors = r_geometry.LumpingFactors(lumping_factors);
    for (IndexType i = 0; i < 24; ++i) {
        rLumpedMassVector[i] = lumping_factors[i / 3] * total_mass;
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<class TDataType>
void SolidShellElementSsolag3D8N::InterpolateToOutputPoints(std::vector<TDataType>& rValues) const
{
    const auto& r_points = ThicknessRule(mThisIntegrationMethod);
    const auto& r_output_points = GetGeometry().IntegrationPoints(this->GetIntegrationMethod());

    const std::vector<TDataType> values = rValues;
    KRATOS_ERROR_IF(values.size() != r_points.size()) << "Wrong number of values: " << values.size() << std::endl;
    rValues.resize(r_output_points.size());
    for (IndexType i = 0; i < r_output_points.size(); ++i) {
        const double zeta = r_output_points[i].Z();
        IndexType upper = 1;
        while (upper + 1 < r_points.size() && r_points[upper].Z() < zeta) {
            ++upper;
        }
        const double weight = (zeta - r_points[upper - 1].Z()) / (r_points[upper].Z() - r_points[upper - 1].Z());
        if constexpr (std::is_integral_v<TDataType>) { // It can not be interpolated
            rValues[i] = weight < 0.5 ? values[upper - 1] : values[upper];
        } else {
            rValues[i] = (1.0 - weight) * values[upper - 1] + weight * values[upper];
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateOnIntegrationPoints(
    const Variable<bool>& rVariable,
    std::vector<bool>& rOutput,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    BaseType::CalculateOnIntegrationPoints(rVariable, rOutput, rCurrentProcessInfo);
    InterpolateToOutputPoints(rOutput);
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateOnIntegrationPoints(
    const Variable<int>& rVariable,
    std::vector<int>& rOutput,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    BaseType::CalculateOnIntegrationPoints(rVariable, rOutput, rCurrentProcessInfo);
    InterpolateToOutputPoints(rOutput);
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateOnIntegrationPoints(
    const Variable<double>& rVariable,
    std::vector<double>& rOutput,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    // The base class mixes the points of the element and the ones of the output
    KRATOS_ERROR_IF(rVariable == ERROR_INTEGRATION_POINT) << "ERROR_INTEGRATION_POINT is not available in SolidShellElementSsolag3D8N" << std::endl;

    BaseType::CalculateOnIntegrationPoints(rVariable, rOutput, rCurrentProcessInfo);
    InterpolateToOutputPoints(rOutput);

    if (rVariable == INTEGRATION_WEIGHT) { // They must add up to the volume
        const auto& r_points = ThicknessRule(mThisIntegrationMethod);
        AssumedStrains assumed_strains;
        CalculateAssumedStrains(assumed_strains);
        KinematicVariables this_kinematic_variables(6, 3, 8);
        double volume = 0.0;
        for (IndexType i_point = 0; i_point < r_points.size(); ++i_point) {
            CalculateKinematicVariables(this_kinematic_variables, assumed_strains, this->GetValue(ALPHA_EAS), i_point);
            volume += GetIntegrationWeight(r_points, i_point, this_kinematic_variables.detJ0);
        }
        std::fill(rOutput.begin(), rOutput.end(), volume / rOutput.size());
    }
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateOnIntegrationPoints(
    const Variable<array_1d<double, 3>>& rVariable,
    std::vector<array_1d<double, 3>>& rOutput,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    BaseType::CalculateOnIntegrationPoints(rVariable, rOutput, rCurrentProcessInfo);
    InterpolateToOutputPoints(rOutput);
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateOnIntegrationPoints(
    const Variable<array_1d<double, 6>>& rVariable,
    std::vector<array_1d<double, 6>>& rOutput,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    BaseType::CalculateOnIntegrationPoints(rVariable, rOutput, rCurrentProcessInfo);
    InterpolateToOutputPoints(rOutput);
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateOnIntegrationPoints(
    const Variable<Vector>& rVariable,
    std::vector<Vector>& rOutput,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    KRATOS_TRY

    if (rVariable != CAUCHY_STRESS_VECTOR) {
        BaseType::CalculateOnIntegrationPoints(rVariable, rOutput, rCurrentProcessInfo);
        InterpolateToOutputPoints(rOutput);
        return;
    }

    BaseType::CalculateOnIntegrationPoints(PK2_STRESS_VECTOR, rOutput, rCurrentProcessInfo);

    AssumedStrains assumed_strains;
    CalculateAssumedStrains(assumed_strains);
    KinematicVariables this_kinematic_variables(6, 3, 8);
    for (IndexType i_point = 0; i_point < rOutput.size(); ++i_point) {
        CalculateKinematicVariables(this_kinematic_variables, assumed_strains, this->GetValue(ALPHA_EAS), i_point);
        const Matrix& r_F = this_kinematic_variables.F;
        const Matrix pk2_stress = MathUtils<double>::StressVectorToTensor(rOutput[i_point]);
        const Matrix pk2_Ft = prod(pk2_stress, trans(r_F));
        const Matrix cauchy_stress = prod(r_F, pk2_Ft) / this_kinematic_variables.detF;
        noalias(rOutput[i_point]) = MathUtils<double>::StressTensorToVector(cauchy_stress, 6);
    }
    InterpolateToOutputPoints(rOutput);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateOnIntegrationPoints(
    const Variable<Matrix>& rVariable,
    std::vector<Matrix>& rOutput,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    // The tensors are the vectors of the output points, which are already interpolated
    const bool is_stress = rVariable == CAUCHY_STRESS_TENSOR || rVariable == PK2_STRESS_TENSOR;
    if (is_stress || rVariable == GREEN_LAGRANGE_STRAIN_TENSOR || rVariable == ALMANSI_STRAIN_TENSOR) {
        const auto& r_vector_variable = rVariable == CAUCHY_STRESS_TENSOR ? CAUCHY_STRESS_VECTOR :
            rVariable == PK2_STRESS_TENSOR ? PK2_STRESS_VECTOR :
            rVariable == GREEN_LAGRANGE_STRAIN_TENSOR ? GREEN_LAGRANGE_STRAIN_VECTOR : ALMANSI_STRAIN_VECTOR;
        std::vector<Vector> values;
        this->CalculateOnIntegrationPoints(r_vector_variable, values, rCurrentProcessInfo);
        rOutput.resize(values.size());
        for (IndexType i = 0; i < values.size(); ++i) {
            rOutput[i] = is_stress ? MathUtils<double>::StressVectorToTensor(values[i]) : MathUtils<double>::StrainVectorToTensor(values[i]);
        }
        return;
    }

    BaseType::CalculateOnIntegrationPoints(rVariable, rOutput, rCurrentProcessInfo);
    InterpolateToOutputPoints(rOutput);
}

/***********************************************************************************/
/***********************************************************************************/

int SolidShellElementSsolag3D8N::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const int check = BaseType::Check(rCurrentProcessInfo);

    KRATOS_ERROR_IF(GetGeometry().size() != 8) << "SolidShellElementSsolag3D8N " << this->Id() << " needs a geometry with 8 nodes" << std::endl;

    // The local axes are always the ones of the element
    KRATOS_ERROR_IF(this->Has(LOCAL_AXIS_1) || this->Has(LOCAL_AXIS_2)) << "SolidShellElementSsolag3D8N " << this->Id() << " does not support LOCAL_AXIS_1 and LOCAL_AXIS_2" << std::endl;

    // The stabilization uses the elastic constants
    const auto& r_properties = GetProperties();
    KRATOS_ERROR_IF_NOT(r_properties.Has(YOUNG_MODULUS) && r_properties.Has(POISSON_RATIO)) << "SolidShellElementSsolag3D8N " << this->Id() << " needs YOUNG_MODULUS and POISSON_RATIO for the stabilization" << std::endl;
    KRATOS_ERROR_IF(r_properties.Has(MEMBRANE_STABILIZATION_SSOLAG_ELEMENT) && r_properties[MEMBRANE_STABILIZATION_SSOLAG_ELEMENT] < 0.0) << "MEMBRANE_STABILIZATION_SSOLAG_ELEMENT is negative" << std::endl;
    KRATOS_ERROR_IF(r_properties.Has(SHEAR_STABILIZATION_SSOLAG_ELEMENT) && r_properties[SHEAR_STABILIZATION_SSOLAG_ELEMENT] < 0.0) << "SHEAR_STABILIZATION_SSOLAG_ELEMENT is negative" << std::endl;

    // The strains are given to the constitutive law with the deformation gradient, except the logarithmic ones
    ConstitutiveLaw::Features law_features;
    GetProperties().GetValue(CONSTITUTIVE_LAW)->GetLawFeatures(law_features);
    bool correct_strain_measure = false;
    for (const auto strain_measure : law_features.mStrainMeasures) {
        if (strain_measure == ConstitutiveLaw::StrainMeasure_Infinitesimal || (strain_measure == ConstitutiveLaw::StrainMeasure_Deformation_Gradient && !UseElementProvidedStrain())) {
            correct_strain_measure = true;
        }
    }
    KRATOS_ERROR_IF_NOT(correct_strain_measure) << "Constitutive law is not compatible with the element type SolidShellElementSsolag3D8N" << std::endl;

    return check;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateAll(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo,
    const bool CalculateStiffnessMatrixFlag,
    const bool CalculateResidualVectorFlag
    )
{
    KRATOS_TRY

    if (CalculateStiffnessMatrixFlag) {
        if (rLeftHandSideMatrix.size1() != 24 || rLeftHandSideMatrix.size2() != 24) {
            rLeftHandSideMatrix.resize(24, 24, false);
        }
        noalias(rLeftHandSideMatrix) = ZeroMatrix(24, 24);
    }
    if (CalculateResidualVectorFlag) {
        if (rRightHandSideVector.size() != 24) {
            rRightHandSideVector.resize(24, false);
        }
        noalias(rRightHandSideVector) = ZeroVector(24);
    }

    KinematicVariables this_kinematic_variables(6, 3, 8);
    ConstitutiveVariables this_constitutive_variables(6);

    ConstitutiveLaw::Parameters cl_values(GetGeometry(), GetProperties(), rCurrentProcessInfo);
    Flags& r_cl_options = cl_values.GetOptions();
    r_cl_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, UseElementProvidedStrain());
    r_cl_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    cl_values.SetStrainVector(this_constitutive_variables.StrainVector);

    AssumedStrains assumed_strains;
    CalculateAssumedStrains(assumed_strains);

    // When the parameter is converged its residual is zero, and the condensation does not modify the internal forces
    const bool is_explicit = !CalculateStiffnessMatrixFlag && IsExplicit();
    const bool condense_residual = is_explicit || !SolveEnhancedParameter(assumed_strains, rCurrentProcessInfo);
    const bool condense = CalculateStiffnessMatrixFlag || condense_residual;
    const double alpha = this->GetValue(ALPHA_EAS);
    EnhancedOperators enhanced_operators;
    r_cl_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, condense && !is_explicit);
    if (is_explicit) { // Only used for the enhanced parameter
        const double young_modulus = GetProperties()[YOUNG_MODULUS];
        const double poisson_ratio = GetProperties()[POISSON_RATIO];
        const double factor = young_modulus / ((1.0 + poisson_ratio) * (1.0 - 2.0 * poisson_ratio));
        noalias(this_constitutive_variables.D) = ZeroMatrix(6, 6);
        for (IndexType i = 0; i < 3; ++i) {
            for (IndexType j = 0; j < 3; ++j) {
                this_constitutive_variables.D(i, j) = factor * (i == j ? 1.0 - poisson_ratio : poisson_ratio);
            }
            this_constitutive_variables.D(i + 3, i + 3) = 0.5 * young_modulus / (1.0 + poisson_ratio);
        }
    }

    // Stress resultants of the faces, used in the geometric stiffness
    std::array<array_1d<double, 3>, 2> membrane_forces{ZeroVector(3), ZeroVector(3)}; // S11, S22, S12
    std::array<array_1d<double, 2>, 2> shear_forces{ZeroVector(2), ZeroVector(2)};    // S13, S23 (* exp(alpha * zeta) if F is enhanced)
    double normal_force = 0.0;                                                        // S33 * exp(2 * alpha * zeta)

    const auto& integration_points = ThicknessRule(mThisIntegrationMethod);
    for (IndexType i_point = 0; i_point < integration_points.size(); ++i_point) {
        CalculateKinematicVariables(this_kinematic_variables, assumed_strains, alpha, i_point);
        CalculateConstitutiveVariables(this_kinematic_variables, this_constitutive_variables, cl_values, i_point, integration_points, GetStressMeasure(), false);

        const double weight = GetIntegrationWeight(integration_points, i_point, this_kinematic_variables.detJ0);
        const double zeta = integration_points[i_point].Z();
        const Vector& r_stress = this_constitutive_variables.StressVector;

        if (condense) {
            AddEnhancedOperators(enhanced_operators, this_kinematic_variables, this_constitutive_variables, zeta, weight);
        }

        if (CalculateStiffnessMatrixFlag) {
            CalculateAndAddKm(rLeftHandSideMatrix, this_kinematic_variables.B, this_constitutive_variables.D, weight);

            const double face_weights[2] = {0.5 * (1.0 - zeta) * weight, 0.5 * (1.0 + zeta) * weight};
            const double shear_factor = IsDeformationGradientEnhanced() ? std::exp(alpha * zeta) : 1.0;
            for (IndexType i_face = 0; i_face < 2; ++i_face) {
                membrane_forces[i_face][0] += face_weights[i_face] * r_stress[0];
                membrane_forces[i_face][1] += face_weights[i_face] * r_stress[1];
                membrane_forces[i_face][2] += face_weights[i_face] * r_stress[3];
                shear_forces[i_face][0] += shear_factor * face_weights[i_face] * r_stress[5];
                shear_forces[i_face][1] += shear_factor * face_weights[i_face] * r_stress[4];
            }
            normal_force += weight * std::exp(2.0 * alpha * zeta) * r_stress[2];
        }

        if (CalculateResidualVectorFlag) {
            const array_1d<double, 3> body_force = this->GetBodyForce(integration_points, i_point);
            CalculateAndAddResidualVector(rRightHandSideVector, this_kinematic_variables, rCurrentProcessInfo, body_force, r_stress, weight);
        }
    }

    if (CalculateStiffnessMatrixFlag) {
        Matrix reduced_Kg = normal_force * outer_prod(assumed_strains.NormalDerivatives, assumed_strains.NormalDerivatives);
        for (IndexType i_face = 0; i_face < 2; ++i_face) {
            const auto& r_face = assumed_strains.Faces[i_face];
            const auto& r_membrane = membrane_forces[i_face];
            const array_1d<double, 2> covariant_shear = prod(trans(r_face.CovariantToLocal), shear_forces[i_face]);
            for (IndexType i_side = 0; i_side < 4; ++i_side) {
                const auto& r_side = r_face.SidePoints[i_side];

                // Membrane part
                const auto& r_DN = r_side.InPlaneDerivatives;
                for (IndexType i = 0; i < 4; ++i) {
                    for (IndexType j = 0; j < 4; ++j) {
                        reduced_Kg(4 * i_face + i, 4 * i_face + j) += r_side.Weight * (r_membrane[0] * r_DN(i, 0) * r_DN(j, 0) + r_membrane[1] * r_DN(i, 1) * r_DN(j, 1)
                            + r_membrane[2] * (r_DN(i, 0) * r_DN(j, 1) + r_DN(i, 1) * r_DN(j, 0)));
                    }
                }

                // Transverse shear part
                const double side_shear = 0.5 * covariant_shear[SideDirection[i_side]];
                noalias(reduced_Kg) += side_shear * outer_prod(r_side.TangentDerivatives, r_side.NormalDerivatives);
                noalias(reduced_Kg) += side_shear * outer_prod(r_side.NormalDerivatives, r_side.TangentDerivatives);
            }
        }
        MathUtils<double>::ExpandAndAddReducedMatrix(rLeftHandSideMatrix, reduced_Kg, 3);

        noalias(rLeftHandSideMatrix) -= outer_prod(enhanced_operators.Coupling, enhanced_operators.Coupling) / enhanced_operators.Stiffness;
    }

    if (CalculateResidualVectorFlag && condense_residual) {
        noalias(rRightHandSideVector) += (enhanced_operators.Residual / enhanced_operators.Stiffness) * enhanced_operators.Coupling;
    }

    if (is_explicit) {
        KRATOS_ERROR_IF(enhanced_operators.Stiffness <= 0.0) << "The stiffness of the enhanced parameter of element " << this->Id() << " is not positive. With the Green-Lagrange strain it happens in large compressions, see CONSIDER_LOGARITHMIC_STRAIN_SSOLAG_ELEMENT" << std::endl;
        this->GetValue(ALPHA_EAS) -= enhanced_operators.Residual / enhanced_operators.Stiffness;
        noalias(mExplicitCoupling) = enhanced_operators.Coupling / enhanced_operators.Stiffness;
        mExplicitReference = CalculateExplicitCouplingProduct();
    }

    CalculateAndAddStabilization(rLeftHandSideMatrix, rRightHandSideVector, assumed_strains, CalculateStiffnessMatrixFlag, CalculateResidualVectorFlag);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::AddEnhancedOperators(
    EnhancedOperators& rOperators,
    const KinematicVariables& rThisKinematicVariables,
    const ConstitutiveVariables& rThisConstitutiveVariables,
    const double Zeta,
    const double Weight
    ) const
{
    const Matrix& r_F = rThisKinematicVariables.F;
    const Matrix& r_B = rThisKinematicVariables.B;
    const Matrix& r_D = rThisConstitutiveVariables.D;
    const Vector& r_S = rThisConstitutiveVariables.StressVector;

    // Derivatives of the strains with respect to the parameter, divided by zeta. The ones of C33, C23 and C13 are 2 * C33, C23 and C13
    const Matrix C = prod(trans(r_F), r_F);
    Vector strain_derivative = ZeroVector(6);
    strain_derivative[2] = C(2, 2);
    double second_derivative = 2.0 * r_S[2] * C(2, 2);
    Vector stress_derivative = 2.0 * r_S[2] * row(r_B, 2);
    if (IsDeformationGradientEnhanced()) {
        strain_derivative[4] = C(1, 2);
        strain_derivative[5] = C(0, 2);
        second_derivative += r_S[4] * C(1, 2) + r_S[5] * C(0, 2);
        noalias(stress_derivative) += r_S[4] * row(r_B, 4) + r_S[5] * row(r_B, 5);
    }

    const Vector D_strain = prod(r_D, strain_derivative);
    rOperators.Residual += Weight * Zeta * inner_prod(r_S, strain_derivative);
    rOperators.Stiffness += Weight * Zeta * Zeta * (inner_prod(strain_derivative, D_strain) + second_derivative);
    noalias(rOperators.Coupling) += Weight * Zeta * (prod(trans(r_B), D_strain) + stress_derivative);
}

/***********************************************************************************/
/***********************************************************************************/

bool SolidShellElementSsolag3D8N::SolveEnhancedParameter(
    const AssumedStrains& rAssumedStrains,
    const ProcessInfo& rCurrentProcessInfo
    )
{
    KRATOS_TRY

    KinematicVariables this_kinematic_variables(6, 3, 8);
    ConstitutiveVariables this_constitutive_variables(6);
    ConstitutiveLaw::Parameters cl_values(GetGeometry(), GetProperties(), rCurrentProcessInfo);
    Flags& r_cl_options = cl_values.GetOptions();
    r_cl_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, UseElementProvidedStrain());
    r_cl_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    r_cl_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
    cl_values.SetStrainVector(this_constitutive_variables.StrainVector);

    double& r_alpha = this->GetValue(ALPHA_EAS);
    const auto& integration_points = ThicknessRule(mThisIntegrationMethod);
    for (IndexType iteration = 0; iteration < MaxEnhancedIterations; ++iteration) {
        EnhancedOperators operators;
        for (IndexType i_point = 0; i_point < integration_points.size(); ++i_point) {
            CalculateKinematicVariables(this_kinematic_variables, rAssumedStrains, r_alpha, i_point);
            CalculateConstitutiveVariables(this_kinematic_variables, this_constitutive_variables, cl_values, i_point, integration_points, GetStressMeasure(), false);
            const double weight = GetIntegrationWeight(integration_points, i_point, this_kinematic_variables.detJ0);
            AddEnhancedOperators(operators, this_kinematic_variables, this_constitutive_variables, integration_points[i_point].Z(), weight);
        }
        KRATOS_ERROR_IF(operators.Stiffness <= 0.0) << "The stiffness of the enhanced parameter of element " << this->Id() << " is not positive. With the Green-Lagrange strain it happens in large compressions, see CONSIDER_LOGARITHMIC_STRAIN_SSOLAG_ELEMENT" << std::endl;

        const double increment = -operators.Residual / operators.Stiffness;
        r_alpha += increment;
        if (std::abs(increment) < EnhancedTolerance) {
            return true;
        }
    }

    return false;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

array_1d<double, 2> SolidShellElementSsolag3D8N::CalculateStabilizationModuli() const
{
    const auto& r_properties = GetProperties();
    const double membrane_factor = r_properties.Has(MEMBRANE_STABILIZATION_SSOLAG_ELEMENT) ? r_properties[MEMBRANE_STABILIZATION_SSOLAG_ELEMENT] : DefaultStabilization;
    const double shear_factor = r_properties.Has(SHEAR_STABILIZATION_SSOLAG_ELEMENT) ? r_properties[SHEAR_STABILIZATION_SSOLAG_ELEMENT] : DefaultStabilization;
    const double young_modulus = r_properties[YOUNG_MODULUS];
    const double shear_modulus = 0.5 * young_modulus / (1.0 + r_properties[POISSON_RATIO]);

    Matrix DN_De;
    BoundedMatrix<double, 3, 3> J0;
    CalculateReferenceJacobian(0.0, 0.0, 0.0, DN_De, J0);
    const double det_J0 = MathUtils<double>::Det(J0);

    array_1d<double, 2> moduli;
    moduli[0] = det_J0 * young_modulus * membrane_factor;
    moduli[1] = det_J0 * shear_modulus * shear_factor;
    return moduli;
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateAndAddStabilization(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const AssumedStrains& rAssumedStrains,
    const bool CalculateStiffnessMatrixFlag,
    const bool CalculateResidualVectorFlag
    ) const
{
    KRATOS_TRY

    const array_1d<double, 2> moduli = CalculateStabilizationModuli();
    Matrix reduced_Kg = ZeroMatrix(8, 8);

    for (IndexType i_face = 0; i_face < 2; ++i_face) {
        const auto& r_face = rAssumedStrains.Faces[i_face];

        // Membrane part, from the difference between C12 at the sides and its average on the face
        for (const auto& r_side : r_face.SidePoints) {
            const double stiffness = 4.0 * mElasticStrainRatios[i_face] * moduli[0] * r_side.Weight;
            const double force = stiffness * (r_side.C12 - r_face.CMembrane[2]);
            const array_1d<double, 24> B = r_side.B12 - row(r_face.BMembrane, 2);
            if (CalculateResidualVectorFlag) {
                noalias(rRightHandSideVector) -= force * B;
            }
            if (CalculateStiffnessMatrixFlag) {
                noalias(rLeftHandSideMatrix) += stiffness * outer_prod(B, B);
                // The forces of the sides of a face add up to zero, so the average has no geometric stiffness
                const auto& r_DN = r_side.InPlaneDerivatives;
                for (IndexType i = 0; i < 4; ++i) {
                    for (IndexType j = 0; j < 4; ++j) {
                        reduced_Kg(4 * i_face + i, 4 * i_face + j) += force * (r_DN(i, 0) * r_DN(j, 1) + r_DN(i, 1) * r_DN(j, 0));
                    }
                }
            }
        }

        // Transverse shear part, from the difference between opposite sides: D - B along xi, C - A along eta
        for (IndexType i_direction = 0; i_direction < 2; ++i_direction) {
            const auto& r_first_side = r_face.SidePoints[1 - i_direction];
            const auto& r_second_side = r_face.SidePoints[3 - i_direction];
            const array_1d<double, 2> local_components = column(r_face.CovariantToLocal, i_direction);
            const double stiffness = ShearStabilizationIntegral * moduli[1] * inner_prod(local_components, local_components);
            const double force = stiffness * (r_second_side.CovariantShear - r_first_side.CovariantShear);
            const array_1d<double, 24> B = r_second_side.BCovariantShear - r_first_side.BCovariantShear;
            if (CalculateResidualVectorFlag) {
                noalias(rRightHandSideVector) -= force * B;
            }
            if (CalculateStiffnessMatrixFlag) {
                noalias(rLeftHandSideMatrix) += stiffness * outer_prod(B, B);
                noalias(reduced_Kg) += force * outer_prod(r_second_side.TangentDerivatives, r_second_side.NormalDerivatives);
                noalias(reduced_Kg) += force * outer_prod(r_second_side.NormalDerivatives, r_second_side.TangentDerivatives);
                noalias(reduced_Kg) -= force * outer_prod(r_first_side.TangentDerivatives, r_first_side.NormalDerivatives);
                noalias(reduced_Kg) -= force * outer_prod(r_first_side.NormalDerivatives, r_first_side.TangentDerivatives);
            }
        }
    }

    if (CalculateStiffnessMatrixFlag) {
        MathUtils<double>::ExpandAndAddReducedMatrix(rLeftHandSideMatrix, reduced_Kg, 3);
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateKinematicVariables(
    KinematicVariables& rThisKinematicVariables,
    const IndexType PointNumber,
    const GeometryType::IntegrationMethod& rIntegrationMethod
    )
{
    AssumedStrains assumed_strains;
    CalculateAssumedStrains(assumed_strains);
    CalculateKinematicVariables(rThisKinematicVariables, assumed_strains, this->GetValue(ALPHA_EAS), PointNumber);
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateReferenceJacobian(
    const double Xi,
    const double Eta,
    const double Zeta,
    Matrix& rDN_De,
    BoundedMatrix<double, 3, 3>& rJ0
    ) const
{
    const auto& r_geometry = GetGeometry();
    GeometryType::CoordinatesArrayType local_coordinates;
    local_coordinates[0] = Xi;
    local_coordinates[1] = Eta;
    local_coordinates[2] = Zeta;
    r_geometry.ShapeFunctionsLocalGradients(rDN_De, local_coordinates);

    noalias(rJ0) = ZeroMatrix(3, 3);
    for (IndexType i_node = 0; i_node < 8; ++i_node) {
        const auto& r_position = r_geometry[i_node].GetInitialPosition().Coordinates();
        for (IndexType i = 0; i < 3; ++i) {
            for (IndexType j = 0; j < 3; ++j) {
                rJ0(i, j) += r_position[i] * rDN_De(i_node, j);
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateAssumedStrains(AssumedStrains& rAssumedStrains) const
{
    KRATOS_TRY

    const auto& r_geometry = GetGeometry();
    BoundedMatrix<double, 8, 3> current_position;
    for (IndexType i = 0; i < 8; ++i) {
        const array_1d<double, 3> position = r_geometry[i].GetInitialPosition().Coordinates() + r_geometry[i].FastGetSolutionStepValue(DISPLACEMENT);
        noalias(row(current_position, i)) = position;
    }

    // Local axes at the element centre
    Matrix DN_De;
    BoundedMatrix<double, 3, 3> J0;
    CalculateReferenceJacobian(0.0, 0.0, 0.0, DN_De, J0);
    const array_1d<double, 3> t3 = UnitNormal(J0);
    array_1d<double, 3> t1 = column(J0, 0);
    t1 /= norm_2(t1);
    array_1d<double, 3> t2;
    MathUtils<double>::CrossProduct(t2, t3, t1);
    noalias(column(rAssumedStrains.LocalAxes, 0)) = t1;
    noalias(column(rAssumedStrains.LocalAxes, 1)) = t2;
    noalias(column(rAssumedStrains.LocalAxes, 2)) = t3;

    // Membrane and transverse shear components
    for (IndexType i_face = 0; i_face < 2; ++i_face) {
        CalculateFaceStrains(rAssumedStrains.Faces[i_face], i_face, rAssumedStrains.LocalAxes, current_position);
    }

    // Transverse normal component
    noalias(rAssumedStrains.NormalDerivatives) = CalculateNormalDerivatives(DN_De, J0, rAssumedStrains.LocalAxes);
    const array_1d<double, 3> f3 = prod(trans(current_position), rAssumedStrains.NormalDerivatives);
    rAssumedStrains.CNormal = inner_prod(f3, f3);
    for (IndexType i = 0; i < 24; ++i) {
        rAssumedStrains.BNormal(0, i) = rAssumedStrains.NormalDerivatives[i / 3] * f3[i % 3];
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateFaceStrains(
    FaceStrains& rFace,
    const IndexType FaceIndex,
    const BoundedMatrix<double, 3, 3>& rLocalAxes,
    const BoundedMatrix<double, 8, 3>& rCurrentPosition
    ) const
{
    const double zeta = FaceIndex == 0 ? -1.0 : 1.0;
    const IndexType first_node = 4 * FaceIndex;

    noalias(rFace.CMembrane) = ZeroVector(3);
    noalias(rFace.BMembrane) = ZeroMatrix(3, 24);
    array_1d<double, 2> covariant_shear = ZeroVector(2);
    BoundedMatrix<double, 2, 24> covariant_B = ZeroMatrix(2, 24);

    Matrix DN_De;
    BoundedMatrix<double, 3, 3> J0;
    BoundedMatrix<double, 2, 2> inv_J_plane;
    double det_J_plane;
    double face_jacobian = 0.0;

    for (IndexType i_side = 0; i_side < 4; ++i_side) {
        auto& r_side = rFace.SidePoints[i_side];
        CalculateReferenceJacobian(SideCoordinates[i_side][0], SideCoordinates[i_side][1], zeta, DN_De, J0);
        const BoundedMatrix<double, 3, 3> axes = RotateAxesToPoint(rLocalAxes, J0);
        const BoundedMatrix<double, 2, 2> J_plane = InPlaneJacobian(J0, axes);
        MathUtils<double>::InvertMatrix(J_plane, inv_J_plane, det_J_plane);
        face_jacobian += det_J_plane;

        // Membrane part. Weighted here with the Jacobian, divided by the sum on the face after the loop
        r_side.Weight = det_J_plane;
        array_1d<double, 3> f1 = ZeroVector(3);
        array_1d<double, 3> f2 = ZeroVector(3);
        for (IndexType i = 0; i < 4; ++i) {
            for (IndexType j = 0; j < 2; ++j) {
                r_side.InPlaneDerivatives(i, j) = DN_De(first_node + i, 0) * inv_J_plane(0, j) + DN_De(first_node + i, 1) * inv_J_plane(1, j);
            }
            noalias(f1) += r_side.InPlaneDerivatives(i, 0) * row(rCurrentPosition, first_node + i);
            noalias(f2) += r_side.InPlaneDerivatives(i, 1) * row(rCurrentPosition, first_node + i);
        }
        rFace.CMembrane[0] += det_J_plane * inner_prod(f1, f1);
        rFace.CMembrane[1] += det_J_plane * inner_prod(f2, f2);
        r_side.C12 = inner_prod(f1, f2);
        rFace.CMembrane[2] += det_J_plane * r_side.C12;
        noalias(r_side.B12) = ZeroVector(24);
        for (IndexType i = 0; i < 4; ++i) {
            const double N1 = r_side.InPlaneDerivatives(i, 0);
            const double N2 = r_side.InPlaneDerivatives(i, 1);
            for (IndexType j = 0; j < 3; ++j) {
                const IndexType index = 3 * (first_node + i) + j;
                rFace.BMembrane(0, index) += det_J_plane * N1 * f1[j];
                rFace.BMembrane(1, index) += det_J_plane * N2 * f2[j];
                r_side.B12[index] = N1 * f2[j] + N2 * f1[j];
                rFace.BMembrane(2, index) += det_J_plane * r_side.B12[index];
            }
        }

        // Transverse shear part
        const IndexType direction = SideDirection[i_side];
        noalias(r_side.TangentDerivatives) = column(DN_De, direction);
        noalias(r_side.NormalDerivatives) = CalculateNormalDerivatives(DN_De, J0, axes);
        const array_1d<double, 3> ft = prod(trans(rCurrentPosition), r_side.TangentDerivatives);
        const array_1d<double, 3> f3 = prod(trans(rCurrentPosition), r_side.NormalDerivatives);
        r_side.CovariantShear = inner_prod(ft, f3);
        covariant_shear[direction] += 0.5 * r_side.CovariantShear;
        for (IndexType i = 0; i < 24; ++i) {
            r_side.BCovariantShear[i] = r_side.TangentDerivatives[i / 3] * f3[i % 3] + r_side.NormalDerivatives[i / 3] * ft[i % 3];
            covariant_B(direction, i) += 0.5 * r_side.BCovariantShear[i];
        }
    }

    for (auto& r_side : rFace.SidePoints) {
        r_side.Weight /= face_jacobian;
    }
    rFace.CMembrane /= face_jacobian;
    rFace.BMembrane /= face_jacobian;

    // From the covariant shear components at the face centre to the local ones
    CalculateReferenceJacobian(0.0, 0.0, zeta, DN_De, J0);
    const BoundedMatrix<double, 2, 2> J_plane = InPlaneJacobian(J0, RotateAxesToPoint(rLocalAxes, J0));
    MathUtils<double>::InvertMatrix(J_plane, inv_J_plane, det_J_plane);
    noalias(rFace.CovariantToLocal) = trans(inv_J_plane);
    noalias(rFace.CShear) = prod(rFace.CovariantToLocal, covariant_shear);
    noalias(rFace.BShear) = prod(rFace.CovariantToLocal, covariant_B);
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::CalculateKinematicVariables(
    KinematicVariables& rThisKinematicVariables,
    const AssumedStrains& rAssumedStrains,
    const double Alpha,
    const IndexType PointNumber
    ) const
{
    KRATOS_TRY

    noalias(rThisKinematicVariables.N) = row(this->ShapeFunctionsValues(mThisIntegrationMethod), PointNumber);
    rThisKinematicVariables.detJ0 = CalculateDerivativesOnReferenceConfiguration(rThisKinematicVariables.J0, rThisKinematicVariables.InvJ0, rThisKinematicVariables.DN_DX, PointNumber, mThisIntegrationMethod);
    KRATOS_ERROR_IF(rThisKinematicVariables.detJ0 <= 0.0) << "Element " << this->Id() << " is inverted. The Jacobian is " << rThisKinematicVariables.detJ0 << std::endl;

    // Interpolate C and B from the faces
    const double zeta = ThicknessRule(mThisIntegrationMethod)[PointNumber].Z();
    const double face_weights[2] = {0.5 * (1.0 - zeta), 0.5 * (1.0 + zeta)};
    Matrix C = ZeroMatrix(3, 3);
    const double enhanced_factor = std::exp(2.0 * Alpha * zeta);
    const double shear_factor = IsDeformationGradientEnhanced() ? std::exp(Alpha * zeta) : 1.0;
    C(2, 2) = enhanced_factor * rAssumedStrains.CNormal;
    noalias(rThisKinematicVariables.B) = ZeroMatrix(6, 24);
    noalias(row(rThisKinematicVariables.B, 2)) = enhanced_factor * row(rAssumedStrains.BNormal, 0);
    for (IndexType i_face = 0; i_face < 2; ++i_face) {
        const auto& r_face = rAssumedStrains.Faces[i_face];
        const double weight = face_weights[i_face];
        C(0, 0) += weight * r_face.CMembrane[0];
        C(1, 1) += weight * r_face.CMembrane[1];
        C(0, 1) += weight * r_face.CMembrane[2];
        C(0, 2) += shear_factor * weight * r_face.CShear[0];
        C(1, 2) += shear_factor * weight * r_face.CShear[1];
        noalias(row(rThisKinematicVariables.B, 0)) += weight * row(r_face.BMembrane, 0);
        noalias(row(rThisKinematicVariables.B, 1)) += weight * row(r_face.BMembrane, 1);
        noalias(row(rThisKinematicVariables.B, 3)) += weight * row(r_face.BMembrane, 2);
        noalias(row(rThisKinematicVariables.B, 4)) += shear_factor * weight * row(r_face.BShear, 1);
        noalias(row(rThisKinematicVariables.B, 5)) += shear_factor * weight * row(r_face.BShear, 0);
    }
    C(1, 0) = C(0, 1);
    C(2, 0) = C(0, 2);
    C(2, 1) = C(1, 2);

    const double det_C = MathUtils<double>::Det(C);
    KRATOS_ERROR_IF(C(0, 0) <= 0.0 || C(0, 0) * C(1, 1) - C(0, 1) * C(1, 0) <= 0.0 || det_C <= 0.0)
        << "The right Cauchy-Green tensor of element " << this->Id() << " is not positive definite: " << C << std::endl;

    // Rotation of the displacement based deformation gradient
    // NOTE: ConstitutiveLawUtilities::PolarDecomposition can not be used, as its R is not the rotation of F (it is multiplied by the eigenvectors)
    const auto& r_geometry = GetGeometry();
    Matrix F = ZeroMatrix(3, 3);
    for (IndexType i_node = 0; i_node < 8; ++i_node) {
        const array_1d<double, 3> position = r_geometry[i_node].GetInitialPosition().Coordinates() + r_geometry[i_node].FastGetSolutionStepValue(DISPLACEMENT);
        noalias(F) += outer_prod(position, row(rThisKinematicVariables.DN_DX, i_node));
    }
    const double tolerance = 1.0e-24;
    const SizeType max_iterations = 100;
    const Matrix C_displacement = prod(trans(F), F);
    Matrix U_displacement(3, 3), inv_U_displacement(3, 3), U(3, 3);
    MathUtils<double>::MatrixSquareRoot(C_displacement, U_displacement, tolerance, max_iterations);
    double det_U_displacement;
    MathUtils<double>::InvertMatrix(U_displacement, inv_U_displacement, det_U_displacement);
    const Matrix R = prod(F, inv_U_displacement);

    // The deformation gradient that corresponds to the modified C, in local axes in the reference configuration
    MathUtils<double>::MatrixSquareRoot(C, U, tolerance, max_iterations);
    const Matrix R_local = prod(R, rAssumedStrains.LocalAxes);
    noalias(rThisKinematicVariables.F) = prod(R_local, U);
    rThisKinematicVariables.detF = std::sqrt(det_C);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseSolidElement);
    // The base class saves the rule of the output
    rSerializer.save("ThicknessIntegrationMethod", static_cast<int>(mThisIntegrationMethod));
    rSerializer.save("ElasticStrainRatios", mElasticStrainRatios);
}

/***********************************************************************************/
/***********************************************************************************/

void SolidShellElementSsolag3D8N::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseSolidElement);
    int integration_method;
    rSerializer.load("ThicknessIntegrationMethod", integration_method);
    mThisIntegrationMethod = static_cast<IntegrationMethod>(integration_method);
    rSerializer.load("ElasticStrainRatios", mElasticStrainRatios);
}

} // namespace Kratos
