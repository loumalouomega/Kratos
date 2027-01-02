//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//



// System includes
#include <array>
#include <cmath>

// Project includes
#include "includes/checks.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_elements/solid_elements/mixed_u_p_theta_element.h"
#include "custom_utilities/structural_mechanics_element_utilities.h"
#include "custom_utilities/structural_mechanics_math_utilities.hpp"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

namespace MixedUPThetaInternals
{

/// Components of each strain
const std::vector<std::array<std::size_t, 2>>& GetIndices(const std::size_t StrainSize)
{
    static const std::vector<std::array<std::size_t, 2>> plane{{0, 0}, {1, 1}, {0, 1}}, axisymmetric{{0, 0}, {1, 1}, {2, 2}, {0, 1}}, solid{{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}};
    return StrainSize == 3 ? plane : StrainSize == 4 ? axisymmetric : solid;
}

} // namespace MixedUPThetaInternals

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
Element::Pointer MixedUPThetaElement<TIsFinite>::Clone(
    IndexType NewId,
    NodesArrayType const& rNodes) const
{
    auto p_element = Kratos::make_intrusive<MixedUPThetaElement>(NewId, GetGeometry().Create(rNodes), pGetProperties());
    p_element->SetData(GetData());
    p_element->Set(Flags(*this));
    p_element->SetIntegrationMethod(mThisIntegrationMethod);
    std::vector<ConstitutiveLaw::Pointer> laws;
    for (const auto& rp_law : mConstitutiveLawVector) laws.push_back(rp_law->Clone());
    p_element->SetConstitutiveLawVector(laws);
    return p_element;
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
bool MixedUPThetaElement<TIsFinite>::UseGeometryIntegrationMethod() const
{
    const bool is_linear_simplex = GetGeometry().size() == GetGeometry().WorkingSpaceDimension() + 1;
    return !is_linear_simplex || (GetProperties().Has(INTEGRATION_ORDER) && GetProperties()[INTEGRATION_ORDER] > 1);
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
void MixedUPThetaElement<TIsFinite>::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    if (!rCurrentProcessInfo[IS_RESTARTED] && !UseGeometryIntegrationMethod()) mThisIntegrationMethod = GeometryData::IntegrationMethod::GI_GAUSS_2;
    BaseSolidElement::Initialize(rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
typename MixedUPThetaElement<TIsFinite>::SizeType MixedUPThetaElement<TIsFinite>::GetNumberOfCorners() const
{
    const auto& r_geometry = GetGeometry();
    return r_geometry.WorkingSpaceDimension() == 2 ? r_geometry.EdgesNumber() : r_geometry.EdgesNumber() == 6 ? 4 : r_geometry.EdgesNumber() == 9 ? 6 : 8;
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
void MixedUPThetaElement<TIsFinite>::CalculateLinearFunctions(
    array_1d<double, 8>& rFunctions,
    const array_1d<double, 3>& rLocalCoordinates) const
{
    const double x = rLocalCoordinates[0], y = rLocalCoordinates[1], z = rLocalCoordinates[2];
    noalias(rFunctions) = ZeroVector(8);
    constexpr std::array<double, 8> signs_x{-1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0, -1.0}, signs_y{-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0};
    const bool is_plane = GetGeometry().WorkingSpaceDimension() == 2;
    switch (GetNumberOfCorners()) {
        case 3:
            rFunctions[0] = 1.0 - x - y;
            rFunctions[1] = x;
            rFunctions[2] = y;
            break;
        case 4:
            if (is_plane) {
                for (IndexType i = 0; i < 4; ++i) rFunctions[i] = 0.25 * (1.0 + signs_x[i] * x) * (1.0 + signs_y[i] * y);
            } else {
                rFunctions[0] = 1.0 - x - y - z;
                rFunctions[1] = x;
                rFunctions[2] = y;
                rFunctions[3] = z;
            }
            break;
        case 6: // The third coordinate of the prisms goes from 0 to 1
            for (IndexType i = 0; i < 2; ++i) {
                const double factor = i == 0 ? 1.0 - z : z;
                rFunctions[3 * i] = factor * (1.0 - x - y);
                rFunctions[3 * i + 1] = factor * x;
                rFunctions[3 * i + 2] = factor * y;
            }
            break;
        default:
            for (IndexType i = 0; i < 8; ++i) rFunctions[i] = 0.125 * (1.0 + signs_x[i] * x) * (1.0 + signs_y[i] * y) * (1.0 + (i < 4 ? -z : z));
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
void MixedUPThetaElement<TIsFinite>::EquationIdVector(
    EquationIdVectorType& rResult,
    const ProcessInfo& rCurrentProcessInfo) const
{
    BaseSolidElement::EquationIdVector(rResult, rCurrentProcessInfo);
    const SizeType number_of_corners = GetNumberOfCorners();
    for (const auto p_variable : {&PRESSURE, &VOLUMETRIC_STRAIN}) {
        for (IndexType i = 0; i < number_of_corners; ++i) rResult.push_back(GetGeometry()[i].GetDof(*p_variable).EquationId());
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
void MixedUPThetaElement<TIsFinite>::GetDofList(
    DofsVectorType& rElementalDofList,
    const ProcessInfo& rCurrentProcessInfo) const
{
    BaseSolidElement::GetDofList(rElementalDofList, rCurrentProcessInfo);
    const SizeType number_of_corners = GetNumberOfCorners();
    for (const auto p_variable : {&PRESSURE, &VOLUMETRIC_STRAIN}) {
        for (IndexType i = 0; i < number_of_corners; ++i) rElementalDofList.push_back(GetGeometry()[i].pGetDof(*p_variable));
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
void MixedUPThetaElement<TIsFinite>::GetValuesVector(
    Vector& rValues,
    int Step) const
{
    BaseSolidElement::GetValuesVector(rValues, Step);
    const SizeType number_of_corners = GetNumberOfCorners();
    IndexType index = rValues.size();
    rValues.resize(GetLocalSize(), true);
    for (const auto p_variable : {&PRESSURE, &VOLUMETRIC_STRAIN}) {
        for (IndexType i = 0; i < number_of_corners; ++i) rValues[index++] = GetGeometry()[i].FastGetSolutionStepValue(*p_variable, Step);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
void MixedUPThetaElement<TIsFinite>::GetFirstDerivativesVector(
    Vector& rValues,
    int Step) const
{
    BaseSolidElement::GetFirstDerivativesVector(rValues, Step);
    const IndexType begin = rValues.size();
    rValues.resize(GetLocalSize(), true);
    for (IndexType i = begin; i < rValues.size(); ++i) rValues[i] = 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
void MixedUPThetaElement<TIsFinite>::GetSecondDerivativesVector(
    Vector& rValues,
    int Step) const
{
    BaseSolidElement::GetSecondDerivativesVector(rValues, Step);
    const IndexType begin = rValues.size();
    rValues.resize(GetLocalSize(), true);
    for (IndexType i = begin; i < rValues.size(); ++i) rValues[i] = 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
void MixedUPThetaElement<TIsFinite>::CalculateMassMatrix(
    MatrixType& rMassMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    Matrix mass;
    BaseSolidElement::CalculateMassMatrix(mass, rCurrentProcessInfo);
    const SizeType size = GetLocalSize();
    if (rMassMatrix.size1() != size || rMassMatrix.size2() != size) rMassMatrix.resize(size, size, false);
    noalias(rMassMatrix) = ZeroMatrix(size, size);
    for (IndexType i = 0; i < mass.size1(); ++i) for (IndexType j = 0; j < mass.size2(); ++j) rMassMatrix(i, j) = mass(i, j);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
void MixedUPThetaElement<TIsFinite>::CalculateDampingMatrix(
    MatrixType& rDampingMatrix,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const SizeType size = GetLocalSize(), displacement_size = GetGeometry().size() * GetGeometry().WorkingSpaceDimension();
    if (rDampingMatrix.size1() != size || rDampingMatrix.size2() != size) rDampingMatrix.resize(size, size, false);
    noalias(rDampingMatrix) = ZeroMatrix(size, size);
    const auto& r_properties = GetProperties();
    const double alpha = StructuralMechanicsElementUtilities::GetRayleighAlpha(r_properties, rCurrentProcessInfo);
    const double beta = StructuralMechanicsElementUtilities::GetRayleighBeta(r_properties, rCurrentProcessInfo);
    Matrix matrix;
    if (alpha != 0.0) {
        CalculateMassMatrix(matrix, rCurrentProcessInfo);
        noalias(rDampingMatrix) += alpha * matrix;
    }
    if (beta != 0.0) {
        CalculateLeftHandSide(matrix, rCurrentProcessInfo);
        for (IndexType i = 0; i < displacement_size; ++i) for (IndexType j = 0; j < displacement_size; ++j) rDampingMatrix(i, j) += beta * matrix(i, j);
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
double MixedUPThetaElement<TIsFinite>::GetIntegrationWeight(
    const GeometryType::IntegrationPointsArrayType& rThisIntegrationPoints,
    const IndexType PointNumber,
    const double detJ) const
{
    double weight = rThisIntegrationPoints[PointNumber].Weight() * detJ;
    if (IsAxisymmetric()) {
        Vector N;
        const Geometry<Node>& r_geometry = GetGeometry();
        N = r_geometry.ShapeFunctionsValues(N, rThisIntegrationPoints[PointNumber].Coordinates());
        // The thickness multiplies it later
        const double thickness = GetProperties().Has(THICKNESS) ? GetProperties()[THICKNESS] : 1.0;
        weight *= 2.0 * Globals::Pi * StructuralMechanicsMathUtilities::CalculateUndeformedRadius(N, GetGeometry()) / thickness;
    }
    return weight;
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
void MixedUPThetaElement<TIsFinite>::CalculatePointData(
    PointData& rData,
    const KinematicVariables& rKinematicVariables,
    const array_1d<double, 3>& rLocalCoordinates) const
{
    const auto& r_geometry = GetGeometry();
    const SizeType dimension = r_geometry.WorkingSpaceDimension();
    const SizeType number_of_corners = GetNumberOfCorners();
    noalias(rData.F) = ZeroMatrix(3, 3);
    for (IndexType node = 0; node < r_geometry.size(); ++node) {
        const auto& r_displacement = r_geometry[node].FastGetSolutionStepValue(DISPLACEMENT);
        for (IndexType i = 0; i < dimension; ++i) for (IndexType j = 0; j < dimension; ++j) rData.F(i, j) += r_displacement[i] * rKinematicVariables.DN_DX(node, j);
    }
    if (IsAxisymmetric()) {
        rData.Radius = StructuralMechanicsMathUtilities::CalculateUndeformedRadius(rKinematicVariables.N, r_geometry);
        for (IndexType node = 0; node < r_geometry.size(); ++node) rData.F(2, 2) += rKinematicVariables.N[node] * r_geometry[node].FastGetSolutionStepValue(DISPLACEMENT_X) / rData.Radius;
    }
    if constexpr (TIsFinite) {
        for (IndexType i = 0; i < 3; ++i) rData.F(i, i) += 1.0;
        const double determinant = MathUtils<double>::Det3(rData.F);
        KRATOS_ERROR_IF(determinant <= 0.0) << "The " << Info() << " is inverted. The determinant of its deformation gradient is " << determinant << std::endl;
        rData.Volume = std::log(determinant);
    } else {
        rData.Volume = rData.F(0, 0) + rData.F(1, 1) + rData.F(2, 2);
    }
    CalculateLinearFunctions(rData.LinearFunctions, rLocalCoordinates);
    rData.Pressure = 0.0;
    rData.VolumetricStrain = 0.0;
    for (IndexType i = 0; i < number_of_corners; ++i) {
        rData.Pressure += rData.LinearFunctions[i] * r_geometry[i].FastGetSolutionStepValue(PRESSURE);
        rData.VolumetricStrain += rData.LinearFunctions[i] * r_geometry[i].FastGetSolutionStepValue(VOLUMETRIC_STRAIN);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
void MixedUPThetaElement<TIsFinite>::CalculateKinematicVariables(
    KinematicVariables& rThisKinematicVariables,
    const IndexType PointNumber,
    const GeometryType::IntegrationMethod& rIntegrationMethod)
{
    KRATOS_TRY

    noalias(rThisKinematicVariables.N) = row(GetGeometry().ShapeFunctionsValues(rIntegrationMethod), PointNumber);
    rThisKinematicVariables.detJ0 = CalculateDerivativesOnReferenceConfiguration(rThisKinematicVariables.J0, rThisKinematicVariables.InvJ0, rThisKinematicVariables.DN_DX, PointNumber, rIntegrationMethod);
    KRATOS_ERROR_IF(rThisKinematicVariables.detJ0 <= 0.0) << "The " << Info() << " is inverted in its initial position." << std::endl;

    PointData data;
    CalculatePointData(data, rThisKinematicVariables, IntegrationPoints(rIntegrationMethod)[PointNumber].Coordinates());
    const IndexType n = GetVolumetricDimension();
    Tensor modified = data.F;
    if constexpr (TIsFinite) {
        const double factor = std::exp((data.VolumetricStrain - data.Volume) / n);
        for (IndexType i = 0; i < n; ++i) for (IndexType j = 0; j < n; ++j) modified(i, j) *= factor;
        rThisKinematicVariables.detF = std::exp(data.VolumetricStrain);
    } else {
        // The displacement gradient, with the trace changed
        for (IndexType i = 0; i < n; ++i) modified(i, i) += (data.VolumetricStrain - data.Volume) / n;
        rThisKinematicVariables.detF = 1.0;
    }
    const SizeType size = IsAxisymmetric() ? 3 : GetGeometry().WorkingSpaceDimension();
    if (rThisKinematicVariables.F.size1() != size) rThisKinematicVariables.F.resize(size, size, false);
    for (IndexType i = 0; i < size; ++i) for (IndexType j = 0; j < size; ++j) rThisKinematicVariables.F(i, j) = modified(i, j);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
void MixedUPThetaElement<TIsFinite>::SetConstitutiveVariables(
    KinematicVariables& rThisKinematicVariables,
    ConstitutiveVariables& rThisConstitutiveVariables,
    ConstitutiveLaw::Parameters& rValues,
    const IndexType PointNumber,
    const GeometryType::IntegrationPointsArrayType& IntegrationPoints)
{
    // The strain of F*, and the gradient that the laws expect
    auto& r_F = rThisKinematicVariables.F;
    const SizeType size = r_F.size1();
    Matrix strain(size, size);
    if constexpr (TIsFinite) {
        noalias(strain) = 0.5 * (prod(trans(r_F), r_F) - IdentityMatrix(size));
    } else {
        noalias(strain) = 0.5 * (r_F + trans(r_F));
        noalias(r_F) = IdentityMatrix(size);
        for (IndexType i = 0; i < size; ++i) for (IndexType j = 0; j < size; ++j) r_F(i, j) += strain(i, j);
    }
    const auto& r_indices = MixedUPThetaInternals::GetIndices(rThisConstitutiveVariables.StrainVector.size());
    for (IndexType i = 0; i < r_indices.size(); ++i) rThisConstitutiveVariables.StrainVector[i] = (r_indices[i][0] == r_indices[i][1] ? 1.0 : 2.0) * strain(r_indices[i][0], r_indices[i][1]);
    rValues.SetStrainVector(rThisConstitutiveVariables.StrainVector);
    BaseSolidElement::SetConstitutiveVariables(rThisKinematicVariables, rThisConstitutiveVariables, rValues, PointNumber, IntegrationPoints);
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
void MixedUPThetaElement<TIsFinite>::CalculateAll(
    MatrixType& rLeftHandSideMatrix,
    VectorType& rRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo,
    const bool CalculateStiffnessMatrixFlag,
    const bool CalculateResidualVectorFlag)
{
    KRATOS_TRY

    const auto& r_geometry = GetGeometry();
    const SizeType number_of_nodes = r_geometry.size(), dimension = r_geometry.WorkingSpaceDimension(), number_of_corners = GetNumberOfCorners();
    const SizeType strain_size = mConstitutiveLawVector[0]->GetStrainSize(), size = GetLocalSize();
    const IndexType pressure_index = number_of_nodes * dimension, volume_index = pressure_index + number_of_corners;
    const IndexType n = GetVolumetricDimension();
    const bool is_axisymmetric = IsAxisymmetric(), is_rotated = IsElementRotated();
    const auto& r_indices = MixedUPThetaInternals::GetIndices(strain_size);

    if (CalculateStiffnessMatrixFlag) {
        if (rLeftHandSideMatrix.size1() != size || rLeftHandSideMatrix.size2() != size) rLeftHandSideMatrix.resize(size, size, false);
        noalias(rLeftHandSideMatrix) = ZeroMatrix(size, size);
    }
    if (CalculateResidualVectorFlag) {
        if (rRightHandSideVector.size() != size) rRightHandSideVector.resize(size, false);
        noalias(rRightHandSideVector) = ZeroVector(size);
    }

    KinematicVariables kinematic_variables(strain_size, dimension, number_of_nodes);
    ConstitutiveVariables constitutive_variables(strain_size);
    ConstitutiveLaw::Parameters values(r_geometry, GetProperties(), rCurrentProcessInfo);
    auto& r_options = values.GetOptions();
    r_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, UseElementProvidedStrain());
    r_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    r_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, CalculateStiffnessMatrixFlag);
    values.SetStrainVector(constitutive_variables.StrainVector);

    // The components of the gradient that are not zero
    std::vector<std::array<IndexType, 2>> components;
    for (IndexType i = 0; i < dimension; ++i) for (IndexType j = 0; j < dimension; ++j) components.push_back({i, j});
    if (is_axisymmetric) components.push_back({2, 2});
    const SizeType number_of_components = components.size();

    const double penalty = !TIsFinite && GetProperties().Has(PENALTY_COEFFICIENT) ? GetProperties()[PENALTY_COEFFICIENT] : 0.0;
    const auto is_volumetric = [&](const IndexType Component) { return components[Component][0] == components[Component][1] && components[Component][0] < n; };

    // Products of the pressure functions, for the stabilisation
    const bool is_stabilised = number_of_corners == number_of_nodes;
    BoundedMatrix<double, 8, 8> products = ZeroMatrix(8, 8);
    array_1d<double, 8> integrals = ZeroVector(8);
    double volume = 0.0;

    const auto& r_integration_points = IntegrationPoints(GetIntegrationMethod());
    Matrix gradient_operator(number_of_components, number_of_nodes * dimension), auxiliary(number_of_components, number_of_nodes * dimension);
    for (IndexType point = 0; point < r_integration_points.size(); ++point) {
        CalculateKinematicVariables(kinematic_variables, point, GetIntegrationMethod());
        PointData data;
        CalculatePointData(data, kinematic_variables, r_integration_points[point].Coordinates());
        Tensor modified_F = IdentityMatrix(3);
        if constexpr (TIsFinite) for (IndexType i = 0; i < kinematic_variables.F.size1(); ++i) for (IndexType j = 0; j < kinematic_variables.F.size1(); ++j) modified_F(i, j) = kinematic_variables.F(i, j);
        CalculateConstitutiveVariables(kinematic_variables, constitutive_variables, values, point, r_integration_points, GetStressMeasure(), is_rotated);

        double weight = GetIntegrationWeight(r_integration_points, point, kinematic_variables.detJ0);
        if (dimension == 2 && GetProperties().Has(THICKNESS)) weight *= GetProperties()[THICKNESS];

        // Kirchhoff stress of the law
        const auto push_forward = [&](const Vector& rStress) {
            Tensor stress = ZeroMatrix(3, 3);
            for (IndexType i = 0; i < r_indices.size(); ++i) stress(r_indices[i][0], r_indices[i][1]) = stress(r_indices[i][1], r_indices[i][0]) = rStress[i];
            if constexpr (TIsFinite) {
                const Tensor half = prod(modified_F, stress);
                stress = prod(half, trans(modified_F));
            }
            return stress;
        };
        const auto trace = [n](const Tensor& rTensor) {
            double result = 0.0;
            for (IndexType i = 0; i < n; ++i) result += rTensor(i, i);
            return result;
        };
        const auto add_diagonal = [n](Tensor& rTensor, const double Value) { for (IndexType i = 0; i < n; ++i) rTensor(i, i) += Value; };

        const Tensor law_stress = push_forward(constitutive_variables.StressVector);
        const double law_pressure = trace(law_stress) / n;
        Tensor stress = law_stress;
        add_diagonal(stress, data.Pressure - law_pressure);

        Tensor inverse_F = IdentityMatrix(3);
        if constexpr (TIsFinite) {
            double determinant;
            MathUtils<double>::InvertMatrix3(data.F, inverse_F, determinant);
        }
        // First Piola-Kirchhoff stress
        const Tensor first_stress = prod(stress, trans(inverse_F));

        noalias(gradient_operator) = ZeroMatrix(number_of_components, number_of_nodes * dimension);
        for (IndexType a = 0; a < number_of_components; ++a) {
            const auto [i, j] = components[a];
            for (IndexType node = 0; node < number_of_nodes; ++node) {
                if (i == 2 && is_axisymmetric) gradient_operator(a, node * dimension) = kinematic_variables.N[node] / data.Radius;
                else gradient_operator(a, node * dimension + i) = kinematic_variables.DN_DX(node, j);
            }
        }

        if (CalculateResidualVectorFlag) {
            const array_1d<double, 3> body_force = GetBodyForce(r_integration_points, point);
            for (IndexType node = 0; node < number_of_nodes; ++node) {
                for (IndexType i = 0; i < dimension; ++i) {
                    double internal = 0.0;
                    for (IndexType a = 0; a < number_of_components; ++a) internal += gradient_operator(a, node * dimension + i) * first_stress(components[a][0], components[a][1]);
                    rRightHandSideVector[node * dimension + i] += weight * (kinematic_variables.N[node] * body_force[i] - internal);
                }
            }
            if (penalty > 0.0) {
                const double excess = weight * penalty * (data.Volume - data.VolumetricStrain);
                for (IndexType i = 0; i < pressure_index; ++i) {
                    for (IndexType a = 0; a < number_of_components; ++a) if (is_volumetric(a)) rRightHandSideVector[i] -= excess * gradient_operator(a, i);
                }
                for (IndexType i = 0; i < number_of_corners; ++i) rRightHandSideVector[volume_index + i] += excess * data.LinearFunctions[i];
            }
            for (IndexType i = 0; i < number_of_corners; ++i) {
                rRightHandSideVector[pressure_index + i] -= weight * data.LinearFunctions[i] * (data.Volume - data.VolumetricStrain);
                rRightHandSideVector[volume_index + i] -= weight * data.LinearFunctions[i] * (law_pressure - data.Pressure);
            }
        }

        if (CalculateStiffnessMatrixFlag) {
            // Derivatives of the stress of the law with respect to a gradient of the increment of F*
            const auto differentiate = [&](const Tensor& rGradient) {
                Tensor strain = 0.5 * (rGradient + trans(rGradient));
                if constexpr (TIsFinite) {
                    const Tensor half = prod(trans(modified_F), strain);
                    strain = prod(half, modified_F);
                }
                Vector strain_vector(strain_size);
                for (IndexType i = 0; i < r_indices.size(); ++i) strain_vector[i] = (r_indices[i][0] == r_indices[i][1] ? 1.0 : 2.0) * strain(r_indices[i][0], r_indices[i][1]);
                const Vector stress_vector = prod(constitutive_variables.D, strain_vector);
                Tensor result = push_forward(stress_vector);
                if constexpr (TIsFinite) {
                    noalias(result) += prod(rGradient, law_stress);
                    noalias(result) += prod(law_stress, trans(rGradient));
                }
                return result;
            };

            Matrix tangent(number_of_components, number_of_components);
            Vector volume_gradient(number_of_components), pressure_derivative(number_of_components), volume_derivative(number_of_components);
            for (IndexType b = 0; b < number_of_components; ++b) {
                Tensor increment = ZeroMatrix(3, 3);
                increment(components[b][0], components[b][1]) = 1.0;
                const Tensor gradient = prod(increment, inverse_F);
                Tensor modified_gradient = gradient;
                volume_gradient[b] = trace(gradient);
                add_diagonal(modified_gradient, -volume_gradient[b] / n);
                Tensor stress_increment = differentiate(modified_gradient);
                pressure_derivative[b] = trace(stress_increment) / n;
                add_diagonal(stress_increment, -pressure_derivative[b]);
                if constexpr (TIsFinite) noalias(stress_increment) -= prod(stress, trans(gradient));
                const Tensor first_increment = prod(stress_increment, trans(inverse_F));
                for (IndexType a = 0; a < number_of_components; ++a) tangent(a, b) = first_increment(components[a][0], components[a][1]);
            }
            Tensor volume_increment = ZeroMatrix(3, 3);
            add_diagonal(volume_increment, 1.0 / n);
            Tensor stress_increment = differentiate(volume_increment);
            const double bulk = trace(stress_increment) / n;
            add_diagonal(stress_increment, -bulk);
            const Tensor first_increment = prod(stress_increment, trans(inverse_F));
            for (IndexType a = 0; a < number_of_components; ++a) volume_derivative[a] = first_increment(components[a][0], components[a][1]);

            if (penalty > 0.0) {
                for (IndexType a = 0; a < number_of_components; ++a) {
                    for (IndexType b = 0; b < number_of_components; ++b) if (is_volumetric(a) && is_volumetric(b)) tangent(a, b) += penalty;
                    if (is_volumetric(a)) {
                        pressure_derivative[a] -= penalty;
                        volume_derivative[a] -= penalty;
                    }
                }
            }
            const double volumetric_stiffness = bulk + penalty;
            noalias(auxiliary) = prod(tangent, gradient_operator);
            for (IndexType i = 0; i < pressure_index; ++i) {
                for (IndexType j = 0; j < pressure_index; ++j) {
                    double value = 0.0;
                    for (IndexType a = 0; a < number_of_components; ++a) value += gradient_operator(a, i) * auxiliary(a, j);
                    rLeftHandSideMatrix(i, j) += weight * value;
                }
                double pressure_value = 0.0, volume_value = 0.0, law_value = 0.0;
                for (IndexType a = 0; a < number_of_components; ++a) {
                    pressure_value += gradient_operator(a, i) * volume_gradient[a];
                    volume_value += gradient_operator(a, i) * volume_derivative[a];
                    law_value += gradient_operator(a, i) * pressure_derivative[a];
                }
                for (IndexType j = 0; j < number_of_corners; ++j) {
                    const double function = weight * data.LinearFunctions[j];
                    rLeftHandSideMatrix(i, pressure_index + j) += function * pressure_value;
                    rLeftHandSideMatrix(pressure_index + j, i) += function * pressure_value;
                    rLeftHandSideMatrix(i, volume_index + j) += function * volume_value;
                    rLeftHandSideMatrix(volume_index + j, i) += function * law_value;
                }
            }
            for (IndexType i = 0; i < number_of_corners; ++i) {
                for (IndexType j = 0; j < number_of_corners; ++j) {
                    const double product = weight * data.LinearFunctions[i] * data.LinearFunctions[j];
                    rLeftHandSideMatrix(pressure_index + i, volume_index + j) -= product;
                    rLeftHandSideMatrix(volume_index + i, pressure_index + j) -= product;
                    rLeftHandSideMatrix(volume_index + i, volume_index + j) += volumetric_stiffness * product;
                }
            }
        }
        if (is_stabilised) {
            noalias(products) += weight * outer_prod(data.LinearFunctions, data.LinearFunctions);
            noalias(integrals) += weight * data.LinearFunctions;
            volume += weight;
        }
    }

    if (is_stabilised) {
        const auto& r_properties = GetProperties();
        const double shear_modulus = r_properties.Has(SHEAR_MODULUS) ? r_properties[SHEAR_MODULUS] : r_properties[YOUNG_MODULUS] / (2.0 * (1.0 + r_properties[POISSON_RATIO]));
        const double factor = (r_properties.Has(STABILIZATION_FACTOR) ? r_properties[STABILIZATION_FACTOR] : 1.0) / shear_modulus;
        noalias(products) -= outer_prod(integrals, integrals) / volume;
        for (IndexType i = 0; i < number_of_corners; ++i) {
            for (IndexType j = 0; j < number_of_corners; ++j) {
                const double value = factor * products(i, j);
                if (CalculateStiffnessMatrixFlag) rLeftHandSideMatrix(pressure_index + i, pressure_index + j) -= value;
                if (CalculateResidualVectorFlag) rRightHandSideVector[pressure_index + i] += value * r_geometry[j].FastGetSolutionStepValue(PRESSURE);
            }
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
int MixedUPThetaElement<TIsFinite>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const int result = BaseSolidElement::Check(rCurrentProcessInfo);
    const auto& r_geometry = GetGeometry();
    const auto& r_properties = GetProperties();
    for (IndexType i = 0; i < GetNumberOfCorners(); ++i) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(PRESSURE, r_geometry[i])
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(VOLUMETRIC_STRAIN, r_geometry[i])
        KRATOS_CHECK_DOF_IN_NODE(PRESSURE, r_geometry[i])
        KRATOS_CHECK_DOF_IN_NODE(VOLUMETRIC_STRAIN, r_geometry[i])
    }
    KRATOS_ERROR_IF(GetNumberOfCorners() == r_geometry.size() && !r_properties.Has(SHEAR_MODULUS) && !(r_properties.Has(YOUNG_MODULUS) && r_properties.Has(POISSON_RATIO)))
        << "The " << Info() << " has linear functions, and its stabilisation needs SHEAR_MODULUS, or YOUNG_MODULUS and POISSON_RATIO, in the properties." << std::endl;

    const SizeType strain_size = r_properties[CONSTITUTIVE_LAW]->GetStrainSize();
    KRATOS_ERROR_IF(r_geometry.WorkingSpaceDimension() == 3 ? strain_size != 6 : (strain_size != 3 && strain_size != 4)) << "The law of the " << Info() << " has " << strain_size << " strains." << std::endl;
    ConstitutiveLaw::Features features;
    r_properties[CONSTITUTIVE_LAW]->GetLawFeatures(features);
    KRATOS_ERROR_IF(features.GetOptions().Is(ConstitutiveLaw::PLANE_STRESS_LAW)) << "The " << Info() << " cannot have a law of plane stress. In that case there is no locking, so use other element." << std::endl;
    return result;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TIsFinite>
const Parameters MixedUPThetaElement<TIsFinite>::GetSpecifications() const
{
    Parameters specifications(R"({
        "time_integration"           : ["static","implicit"],
        "framework"                  : "lagrangian",
        "symmetric_lhs"              : true,
        "positive_definite_lhs"      : false,
        "output"                     : {
            "gauss_point"            : ["INTEGRATION_WEIGHT","CAUCHY_STRESS_VECTOR","VON_MISES_STRESS"],
            "nodal_historical"       : ["DISPLACEMENT","PRESSURE","VOLUMETRIC_STRAIN"],
            "nodal_non_historical"   : [],
            "entity"                 : []
        },
        "required_variables"         : ["DISPLACEMENT","PRESSURE","VOLUMETRIC_STRAIN"],
        "required_dofs"              : ["PRESSURE","VOLUMETRIC_STRAIN"],
        "flags_used"                 : [],
        "compatible_geometries"      : ["Triangle2D3","Triangle2D6","Quadrilateral2D4","Quadrilateral2D8","Quadrilateral2D9","Tetrahedra3D4","Tetrahedra3D10","Prism3D6","Hexahedra3D8","Hexahedra3D20","Hexahedra3D27"],
        "element_integrates_in_time" : false,
        "compatible_constitutive_laws" : {"type" : ["PlaneStrain","Axisymmetric","ThreeDimensional"], "dimension" : ["2D","2D","3D"], "strain_size" : [3,4,6]},
        "required_polynomial_degree_of_geometry" : -1,
        "documentation"              : "Displacement, pressure and volumetric strain. For materials that are almost incompressible, with small or finite strains."
    })");
    if (GetGeometry().WorkingSpaceDimension() == 2) specifications["required_dofs"].SetStringArray({"DISPLACEMENT_X", "DISPLACEMENT_Y", "PRESSURE", "VOLUMETRIC_STRAIN"});
    else specifications["required_dofs"].SetStringArray({"DISPLACEMENT_X", "DISPLACEMENT_Y", "DISPLACEMENT_Z", "PRESSURE", "VOLUMETRIC_STRAIN"});
    return specifications;
}

/***********************************************************************************/
/***********************************************************************************/

template class MixedUPThetaElement<false>;
template class MixedUPThetaElement<true>;

} // namespace Kratos
