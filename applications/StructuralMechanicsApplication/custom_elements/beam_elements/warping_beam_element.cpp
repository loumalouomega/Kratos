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

// Project includes
#include "includes/checks.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_elements/beam_elements/warping_beam_element.h"
#include "custom_utilities/second_order_dual_number.h"
#include "custom_utilities/structural_mechanics_element_utilities.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

namespace
{

/// The translations are the variables 0-2 and 6-8, and the turns 3-5 and 9-11
using BeamDual = SecondOrderDualNumber<12>;
using BeamDualVector = std::array<BeamDual, 3>;

/// The vector after a small turn of a node, with its terms of second order: t + w x t + w x (w x t) / 2
BeamDualVector TurnVector(const array_1d<double, 3>& rVector, const std::size_t FirstIndex)
{
    BeamDualVector result;
    for (std::size_t i = 0; i < 3; ++i) {
        result[i] = BeamDual(rVector[i]);
        const std::size_t j = (i + 1) % 3, k = (i + 2) % 3;
        result[i].Gradient[FirstIndex + j] = rVector[k];
        result[i].Gradient[FirstIndex + k] = -rVector[j];
        for (std::size_t a = 0; a < 3; ++a) {
            for (std::size_t b = 0; b < 3; ++b) {
                result[i].Hessian[FirstIndex + a][FirstIndex + b] = 0.5 * ((i == a ? rVector[b] : 0.0) + (i == b ? rVector[a] : 0.0)) - (a == b ? rVector[i] : 0.0);
            }
        }
    }
    return result;
}

BeamDual DotProduct(const BeamDualVector& rA, const BeamDualVector& rB)
{
    return rA[0] * rB[0] + rA[1] * rB[1] + rA[2] * rB[2];
}

BeamDualVector CrossProduct(const BeamDualVector& rA, const BeamDualVector& rB)
{
    return {rA[1] * rB[2] - rA[2] * rB[1], rA[2] * rB[0] - rA[0] * rB[2], rA[0] * rB[1] - rA[1] * rB[0]};
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

template<bool TLargeRotation>
Element::Pointer WarpingBeamElement<TLargeRotation>::Create(IndexType NewId, NodesArrayType const& rThisNodes, PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<WarpingBeamElement>(NewId, GetGeometry().Create(rThisNodes), pProperties);
}

template<bool TLargeRotation>
Element::Pointer WarpingBeamElement<TLargeRotation>::Create(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<WarpingBeamElement>(NewId, pGeometry, pProperties);
}

template<bool TLargeRotation>
Element::Pointer WarpingBeamElement<TLargeRotation>::Clone(IndexType NewId, NodesArrayType const& rThisNodes) const
{
    auto p_element = Kratos::make_intrusive<WarpingBeamElement>(NewId, GetGeometry().Create(rThisNodes), pGetProperties());
    p_element->SetData(GetData());
    p_element->Set(Flags(*this));
    p_element->mQuaternions = mQuaternions;
    p_element->mRotationVectors = mRotationVectors;
    for (const auto& rp_law : mConstitutiveLawVector) p_element->mConstitutiveLawVector.push_back(rp_law->Clone());
    return p_element;
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TLargeRotation>
double WarpingBeamElement<TLargeRotation>::CalculateLength() const
{
    return norm_2(GetGeometry()[1].GetInitialPosition() - GetGeometry()[0].GetInitialPosition());
}

template<bool TLargeRotation>
std::array<double, 2> WarpingBeamElement<TLargeRotation>::GetShearCenter() const
{
    const auto& r_properties = GetProperties();
    return {r_properties.Has(SHEAR_CENTER_Y) ? r_properties[SHEAR_CENTER_Y] : 0.0, r_properties.Has(SHEAR_CENTER_Z) ? r_properties[SHEAR_CENTER_Z] : 0.0};
}

template<bool TLargeRotation>
const typename Element::GeometryType::IntegrationPointsArrayType& WarpingBeamElement<TLargeRotation>::GetPoints() const
{
    const auto& r_properties = GetProperties();
    const int order = r_properties.Has(INTEGRATION_ORDER) ? r_properties[INTEGRATION_ORDER] : 3;
    KRATOS_ERROR_IF(order < 2 || order > 5) << "INTEGRATION_ORDER of the element " << Id() << " must be between 2 and 5." << std::endl;
    return GetGeometry().IntegrationPoints(static_cast<GeometryData::IntegrationMethod>(order - 1));
}

template<bool TLargeRotation>
Quaternion<double> WarpingBeamElement<TLargeRotation>::GetQuaternion(const IndexType Node) const
{
    const array_1d<double, 3> increment = GetGeometry()[Node].FastGetSolutionStepValue(ROTATION) - mRotationVectors[Node];
    auto result = Quaternion<double>::FromRotationVector(increment) * mQuaternions[Node];
    result.normalize();
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    if (rCurrentProcessInfo[IS_RESTARTED]) return;
    const auto& r_properties = GetProperties();
    KRATOS_ERROR_IF_NOT(r_properties.Has(CONSTITUTIVE_LAW) && r_properties[CONSTITUTIVE_LAW]) << "A constitutive law needs to be specified for the element " << Id() << "." << std::endl;
    const auto& r_points = GetPoints();
    if (mConstitutiveLawVector.size() != r_points.size()) {
        mConstitutiveLawVector.resize(r_points.size());
        for (IndexType g = 0; g < r_points.size(); ++g) {
            Vector N(2);
            N[1] = 0.5 * (1.0 + r_points[g].X());
            N[0] = 1.0 - N[1];
            mConstitutiveLawVector[g] = r_properties[CONSTITUTIVE_LAW]->Clone();
            mConstitutiveLawVector[g]->InitializeMaterial(r_properties, GetGeometry(), N);
        }
    }

    KRATOS_CATCH("")
}

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    Kinematics kinematics;
    CalculateKinematics(kinematics);
    LocalResponse response;
    CalculateLocalResponse(kinematics, response, rCurrentProcessInfo, true);
    if constexpr (TLargeRotation) {
        for (IndexType i = 0; i < 2; ++i) {
            mQuaternions[i] = GetQuaternion(i);
            mRotationVectors[i] = GetGeometry()[i].FastGetSolutionStepValue(ROTATION);
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const
{
    DofsVectorType dofs;
    GetDofList(dofs, rCurrentProcessInfo);
    rResult.resize(SystemSize);
    for (IndexType i = 0; i < SystemSize; ++i) rResult[i] = dofs[i]->EquationId();
}

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const
{
    rElementalDofList.clear();
    rElementalDofList.reserve(SystemSize);
    for (const auto& r_node : GetGeometry()) {
        for (const auto* p_variable : {&DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z, &ROTATION_X, &ROTATION_Y, &ROTATION_Z, &WARPING}) rElementalDofList.push_back(r_node.pGetDof(*p_variable));
    }
}

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::GetNodalVector(Vector& rValues, const Variable<array_1d<double, 3>>& rTranslation, const Variable<array_1d<double, 3>>& rRotation, const int Step) const
{
    if (rValues.size() != SystemSize) rValues.resize(SystemSize, false);
    for (IndexType n = 0; n < 2; ++n) {
        const auto& r_translation = GetGeometry()[n].FastGetSolutionStepValue(rTranslation, Step);
        const auto& r_rotation = GetGeometry()[n].FastGetSolutionStepValue(rRotation, Step);
        for (IndexType i = 0; i < 3; ++i) {
            rValues[BlockSize * n + i] = r_translation[i];
            rValues[BlockSize * n + 3 + i] = r_rotation[i];
        }
        rValues[BlockSize * n + 6] = 0.0;
    }
}

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::GetValuesVector(Vector& rValues, int Step) const
{
    GetNodalVector(rValues, DISPLACEMENT, ROTATION, Step);
    for (IndexType n = 0; n < 2; ++n) rValues[BlockSize * n + 6] = GetGeometry()[n].FastGetSolutionStepValue(WARPING, Step);
}

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::GetFirstDerivativesVector(Vector& rValues, int Step) const
{
    GetNodalVector(rValues, VELOCITY, ANGULAR_VELOCITY, Step);
}

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::GetSecondDerivativesVector(Vector& rValues, int Step) const
{
    GetNodalVector(rValues, ACCELERATION, ANGULAR_ACCELERATION, Step);
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::CalculateKinematics(Kinematics& rKinematics) const
{
    const auto& r_geometry = GetGeometry();
    const double length = CalculateLength();
    const BoundedMatrix<double, 3, 3> axes = StructuralMechanicsElementUtilities::GetFrenetSerretMatrix3D(*this, false);
    auto& r_B = rKinematics.B;
    for (IndexType n = 0; n < 2; ++n) {
        rKinematics.Deformations[7 + n] = r_geometry[n].FastGetSolutionStepValue(WARPING);
        r_B(7 + n, BlockSize * n + 6) = 1.0;
    }

    if constexpr (!TLargeRotation) {
        noalias(rKinematics.Axes) = axes;
        Vector values;
        GetValuesVector(values);
        for (IndexType j = 0; j < 3; ++j) {
            r_B(0, j) = -axes(0, j);
            r_B(0, BlockSize + j) = axes(0, j);
            for (IndexType n = 0; n < 2; ++n) {
                for (IndexType i = 0; i < 3; ++i) r_B(1 + 3 * n + i, BlockSize * n + 3 + j) = axes(i, j);
                // The line between the nodes turns -(w2 - w1) / L around y, and (v2 - v1) / L around z
                for (IndexType m = 0; m < 2; ++m) {
                    const double sign = m == 0 ? -1.0 : 1.0;
                    r_B(2 + 3 * n, BlockSize * m + j) = sign * axes(2, j) / length;
                    r_B(3 + 3 * n, BlockSize * m + j) = -sign * axes(1, j) / length;
                }
            }
        }
        for (IndexType i = 0; i < 7; ++i) {
            double value = 0.0;
            for (IndexType j = 0; j < SystemSize; ++j) value += r_B(i, j) * values[j];
            rKinematics.Deformations[i] = value;
        }
    } else {
        BeamDualVector difference;
        const array_1d<double, 3> initial = r_geometry[1].GetInitialPosition() - r_geometry[0].GetInitialPosition();
        const array_1d<double, 3> displacement = r_geometry[1].FastGetSolutionStepValue(DISPLACEMENT) - r_geometry[0].FastGetSolutionStepValue(DISPLACEMENT);
        for (IndexType j = 0; j < 3; ++j) {
            difference[j] = BeamDual(initial[j] + displacement[j]);
            difference[j].Gradient[j] = -1.0;
            difference[j].Gradient[6 + j] = 1.0;
        }
        std::array<std::array<BeamDualVector, 3>, 2> triads; // Axes of both sections
        for (IndexType n = 0; n < 2; ++n) {
            const auto quaternion = GetQuaternion(n);
            for (IndexType i = 0; i < 3; ++i) {
                const array_1d<double, 3> axis = row(axes, i);
                array_1d<double, 3> turned;
                quaternion.RotateVector3(axis, turned);
                triads[n][i] = TurnVector(turned, 6 * n + 3);
            }
        }

        // The first axis is the line between the nodes, and the second one is near the mean of the ones of the sections
        const BeamDual square = DotProduct(difference, difference);
        const BeamDual inverse_length = InverseSquareRoot(square);
        std::array<BeamDualVector, 3> frame;
        for (IndexType j = 0; j < 3; ++j) frame[0][j] = difference[j] * inverse_length;
        BeamDualVector mean;
        for (IndexType j = 0; j < 3; ++j) mean[j] = triads[0][1][j] + triads[1][1][j];
        frame[2] = CrossProduct(frame[0], mean);
        const BeamDual factor = InverseSquareRoot(DotProduct(frame[2], frame[2]));
        for (IndexType j = 0; j < 3; ++j) frame[2][j] = frame[2][j] * factor;
        frame[1] = CrossProduct(frame[2], frame[0]);
        for (IndexType i = 0; i < 3; ++i) for (IndexType j = 0; j < 3; ++j) rKinematics.Axes(i, j) = frame[i][j].Value;

        std::array<BeamDual, 7> deformations;
        deformations[0] = square * inverse_length - BeamDual(length);
        for (IndexType n = 0; n < 2; ++n) {
            // Sine of the angle multiplied by the axis
            BeamDualVector sine;
            for (IndexType i = 0; i < 3; ++i) {
                const IndexType j = (i + 1) % 3, k = (i + 2) % 3;
                sine[i] = BeamDual(0.5) * (DotProduct(frame[k], triads[n][j]) - DotProduct(frame[j], triads[n][k]));
            }
            const BeamDual angle_factor = BeamDual(1.0) + BeamDual(1.0 / 6.0) * DotProduct(sine, sine);
            for (IndexType i = 0; i < 3; ++i) deformations[1 + 3 * n + i] = sine[i] * angle_factor;
        }
        const auto get_index = [](const IndexType Index) { return Index < 6 ? Index : Index + 1; }; // The warping of the first node
        for (IndexType i = 0; i < 7; ++i) {
            rKinematics.Deformations[i] = deformations[i].Value;
            noalias(rKinematics.SecondDerivatives[i]) = ZeroMatrix(SystemSize, SystemSize);
            for (IndexType a = 0; a < 12; ++a) {
                r_B(i, get_index(a)) = deformations[i].Gradient[a];
                for (IndexType b = 0; b < 12; ++b) rKinematics.SecondDerivatives[i](get_index(a), get_index(b)) = deformations[i].Hessian[a][b];
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::CalculateLocalResponse(const Kinematics& rKinematics, LocalResponse& rResponse, const ProcessInfo& rCurrentProcessInfo, const bool Finalize) const
{
    const auto& r_points = GetPoints();
    KRATOS_ERROR_IF(mConstitutiveLawVector.size() != r_points.size()) << "The element " << Id() << " is not initialized." << std::endl;
    const double L = CalculateLength();
    const auto [y_s, z_s] = GetShearCenter();
    const auto& r_d = rKinematics.Deformations;

    ConstitutiveLaw::Parameters values(GetGeometry(), GetProperties(), rCurrentProcessInfo);
    values.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
    Vector N(2), strain(StrainSize), stress(StrainSize);
    Matrix tangent(StrainSize, StrainSize);
    values.SetStrainVector(strain);
    values.SetStressVector(stress);
    values.SetConstitutiveMatrix(tangent);

    // Elongation of a cubic line between the nodes, with the slopes of both ends. The slopes of the line of the centroids are the ones of the shear centre plus the turn of the arm
    BoundedMatrix<double, 4, DeformationSize> slopes = ZeroMatrix(4, DeformationSize);
    for (IndexType n = 0; n < 2; ++n) {
        slopes(n, 3 + 3 * n) = 1.0;
        slopes(n, 7 + n) = z_s;
        slopes(2 + n, 2 + 3 * n) = -1.0;
        slopes(2 + n, 7 + n) = -y_s;
    }
    DeformationVector elongation_gradient = ZeroVector(DeformationSize);
    DeformationMatrix elongation_hessian = ZeroMatrix(DeformationSize, DeformationSize);
    elongation_gradient[0] = 1.0 / L;
    double elongation = r_d[0] / L;
    if constexpr (TLargeRotation) {
        for (IndexType direction = 0; direction < 2; ++direction) {
            for (IndexType i = 0; i < DeformationSize; ++i) for (IndexType j = 0; j < DeformationSize; ++j) {
                const double s1_i = slopes(2 * direction, i), s2_i = slopes(2 * direction + 1, i), s1_j = slopes(2 * direction, j), s2_j = slopes(2 * direction + 1, j);
                elongation_hessian(i, j) += (4.0 * (s1_i * s1_j + s2_i * s2_j) - s1_i * s2_j - s2_i * s1_j) / 30.0;
            }
        }
        const DeformationVector product = prod(elongation_hessian, r_d);
        noalias(elongation_gradient) += product;
        elongation += 0.5 * inner_prod(product, r_d);
    }

    rResponse.Strains.resize(r_points.size());
    rResponse.Stresses.resize(r_points.size());
    for (IndexType g = 0; g < r_points.size(); ++g) {
        const double x = 0.5 * (1.0 + r_points[g].X()), weight = 0.5 * r_points[g].Weight() * L;
        N[1] = x;
        N[0] = 1.0 - x;
        values.SetShapeFunctionsValues(N);
        // Derivatives of the cubic functions of the values and of the slopes in both ends
        const std::array<double, 4> first{6.0 * (x * x - x) / L, 1.0 - 4.0 * x + 3.0 * x * x, 6.0 * (x - x * x) / L, 3.0 * x * x - 2.0 * x};
        const std::array<double, 4> second{(12.0 * x - 6.0) / (L * L), (6.0 * x - 4.0) / L, (6.0 - 12.0 * x) / (L * L), (6.0 * x - 2.0) / L};

        BoundedMatrix<double, StrainSize, DeformationSize> B = ZeroMatrix(StrainSize, DeformationSize);
        for (IndexType i = 0; i < DeformationSize; ++i) B(0, i) = elongation_gradient[i];
        for (IndexType n = 0; n < 2; ++n) {
            const IndexType twist = 1 + 3 * n, rate = 7 + n;
            B(1, twist) = first[2 * n];
            B(1, rate) = first[2 * n + 1];
            B(6, twist) = second[2 * n];
            B(6, rate) = second[2 * n + 1];
            // The shear centre moves (-z_s, y_s) for an unit twist. The curvatures are the derivatives of the rotations: -w_s'' and v_s''
            B(2, twist) = -y_s * second[2 * n];
            B(2, twist + 1) = second[2 * n + 1];
            B(3, twist) = -z_s * second[2 * n];
            B(3, twist + 2) = second[2 * n + 1];
        }
        for (IndexType i = 0; i < StrainSize; ++i) {
            strain[i] = 0.0;
            if (i > 0) for (IndexType j = 0; j < DeformationSize; ++j) strain[i] += B(i, j) * r_d[j];
        }
        strain[0] = elongation;
        if constexpr (TLargeRotation) {
            strain[7] = 0.5 * strain[1] * strain[1];
            for (IndexType j = 0; j < DeformationSize; ++j) B(7, j) = strain[1] * B(1, j);
        }
        rResponse.Strains[g] = strain;

        auto& r_law = *mConstitutiveLawVector[g];
        r_law.CalculateMaterialResponseCauchy(values);
        rResponse.Stresses[g] = stress;
        noalias(rResponse.Forces) += weight * prod(trans(B), stress);
        const BoundedMatrix<double, StrainSize, DeformationSize> product = prod(tangent, B);
        noalias(rResponse.Stiffness) += weight * prod(trans(B), product);
        if constexpr (TLargeRotation) {
            noalias(rResponse.Stiffness) += weight * stress[0] * elongation_hessian;
            for (IndexType i = 0; i < DeformationSize; ++i) for (IndexType j = 0; j < DeformationSize; ++j) rResponse.Stiffness(i, j) += weight * stress[7] * B(1, i) * B(1, j);
        }
        if (Finalize && r_law.RequiresFinalizeMaterialResponse()) {
            noalias(strain) = rResponse.Strains[g];
            r_law.FinalizeMaterialResponseCauchy(values);
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::CalculateAll(MatrixType* pLeftHandSideMatrix, VectorType* pRightHandSideVector, const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    Kinematics kinematics;
    CalculateKinematics(kinematics);
    LocalResponse response;
    CalculateLocalResponse(kinematics, response, rCurrentProcessInfo);

    if (pLeftHandSideMatrix != nullptr) {
        auto& r_matrix = *pLeftHandSideMatrix;
        if (r_matrix.size1() != SystemSize || r_matrix.size2() != SystemSize) r_matrix.resize(SystemSize, SystemSize, false);
        const BoundedMatrix<double, DeformationSize, SystemSize> product = prod(response.Stiffness, kinematics.B);
        noalias(r_matrix) = prod(trans(kinematics.B), product);
        if constexpr (TLargeRotation) for (IndexType i = 0; i < 7; ++i) noalias(r_matrix) += response.Forces[i] * kinematics.SecondDerivatives[i];
    }
    if (pRightHandSideVector != nullptr) {
        auto& r_vector = *pRightHandSideVector;
        if (r_vector.size() != SystemSize) r_vector.resize(SystemSize, false);
        noalias(r_vector) = -prod(trans(kinematics.B), response.Forces);

        // Weight, as the inertia of an acceleration
        const auto& r_geometry = GetGeometry();
        if (r_geometry[0].SolutionStepsDataHas(VOLUME_ACCELERATION) && GetProperties().Has(DENSITY)) {
            Vector acceleration = ZeroVector(SystemSize);
            for (IndexType n = 0; n < 2; ++n) for (IndexType i = 0; i < 3; ++i) acceleration[BlockSize * n + i] = r_geometry[n].FastGetSolutionStepValue(VOLUME_ACCELERATION)[i];
            if (norm_2(acceleration) > 0.0) {
                Matrix mass;
                CalculateMass(mass, kinematics.Axes);
                noalias(r_vector) += prod(mass, acceleration);
            }
        }
    }

    KRATOS_CATCH("")
}

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, &rRightHandSideVector, rCurrentProcessInfo);
}

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, nullptr, rCurrentProcessInfo);
}

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(nullptr, &rRightHandSideVector, rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::CalculateMass(MatrixType& rMassMatrix, const BoundedMatrix<double, 3, 3>& rAxes) const
{
    const auto& r_properties = GetProperties();
    const double L = CalculateLength(), density = r_properties[DENSITY];
    const double mass = density * r_properties[CROSS_AREA], inertia_y = density * r_properties[I22], inertia_z = density * r_properties[I33];

    // In local axes
    BoundedMatrix<double, 12, 12> local = ZeroMatrix(12, 12);
    for (const auto& r_point : GetGeometry().IntegrationPoints(GeometryData::IntegrationMethod::GI_GAUSS_4)) {
        const double x = 0.5 * (1.0 + r_point.X()), weight = 0.5 * r_point.Weight() * L;
        const std::array<double, 2> linear{1.0 - x, x};
        const std::array<double, 4> cubic{1.0 - 3.0 * x * x + 2.0 * x * x * x, L * (x - 2.0 * x * x + x * x * x), 3.0 * x * x - 2.0 * x * x * x, L * (x * x * x - x * x)};
        const std::array<double, 4> first{6.0 * (x * x - x) / L, 1.0 - 4.0 * x + 3.0 * x * x, 6.0 * (x - x * x) / L, 3.0 * x * x - 2.0 * x};
        const auto add = [&](const std::array<std::pair<IndexType, double>, 4>& rTerms, const double Factor) {
            for (const auto& [i, a] : rTerms) for (const auto& [j, b] : rTerms) local(i, j) += weight * Factor * a * b;
        };
        for (IndexType n = 0; n < 2; ++n) for (IndexType m = 0; m < 2; ++m) {
            local(6 * n, 6 * m) += weight * mass * linear[n] * linear[m];
            local(6 * n + 3, 6 * m + 3) += weight * (inertia_y + inertia_z) * linear[n] * linear[m];
        }
        for (const auto& [p_functions, factor_y, factor_z] : {std::make_tuple(&cubic, mass, mass), std::make_tuple(&first, inertia_z, inertia_y)}) {
            const auto& r_f = *p_functions;
            add({{{1, r_f[0]}, {5, r_f[1]}, {7, r_f[2]}, {11, r_f[3]}}}, factor_y);
            add({{{2, r_f[0]}, {4, -r_f[1]}, {8, r_f[2]}, {10, -r_f[3]}}}, factor_z);
        }
    }

    if (rMassMatrix.size1() != SystemSize || rMassMatrix.size2() != SystemSize) rMassMatrix.resize(SystemSize, SystemSize, false);
    noalias(rMassMatrix) = ZeroMatrix(SystemSize, SystemSize);
    const std::array<IndexType, 4> positions{0, 3, BlockSize, BlockSize + 3};
    for (IndexType a = 0; a < 4; ++a) for (IndexType b = 0; b < 4; ++b) {
        for (IndexType i = 0; i < 3; ++i) for (IndexType j = 0; j < 3; ++j) {
            double value = 0.0;
            for (IndexType k = 0; k < 3; ++k) for (IndexType l = 0; l < 3; ++l) value += rAxes(k, i) * local(3 * a + k, 3 * b + l) * rAxes(l, j);
            rMassMatrix(positions[a] + i, positions[b] + j) = value;
        }
    }
}

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::CalculateMassMatrix(MatrixType& rMassMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    if (!GetProperties().Has(DENSITY)) {
        rMassMatrix = ZeroMatrix(SystemSize, SystemSize);
        return;
    }
    Kinematics kinematics;
    CalculateKinematics(kinematics);
    CalculateMass(rMassMatrix, kinematics.Axes);

    KRATOS_CATCH("")
}

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::CalculateDampingMatrix(MatrixType& rDampingMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    StructuralMechanicsElementUtilities::CalculateRayleighDampingMatrix(*this, rDampingMatrix, rCurrentProcessInfo, SystemSize);
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::CalculateOnIntegrationPoints(const Variable<double>& rVariable, std::vector<double>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const auto& r_points = GetPoints();
    const double L = CalculateLength();
    rOutput.assign(r_points.size(), 0.0);
    if (rVariable == INTEGRATION_WEIGHT) {
        for (IndexType g = 0; g < r_points.size(); ++g) rOutput[g] = 0.5 * r_points[g].Weight() * L;
        return;
    }
    const std::array<const Variable<double>*, 11> variables{&AXIAL_FORCE, &BENDING_MOMENT_Y, &BENDING_MOMENT_Z, &WARPING_MOMENT, &AXIAL_STRAIN, &BENDING_STRAIN_X, &BENDING_STRAIN_Y, &BENDING_STRAIN_Z, &BENDING_MOMENT_X, &SHEAR_FORCE_Y, &SHEAR_FORCE_Z};
    const std::array<IndexType, 8> components{0, 2, 3, 6, 0, 1, 2, 3};
    const IndexType position = std::find_if(variables.begin(), variables.end(), [&rVariable](const auto* pVariable) { return *pVariable == rVariable; }) - variables.begin();
    if (position == variables.size()) return;

    Kinematics kinematics;
    CalculateKinematics(kinematics);
    LocalResponse response;
    CalculateLocalResponse(kinematics, response, rCurrentProcessInfo);
    const auto& r_forces = response.Forces;
    for (IndexType g = 0; g < r_points.size(); ++g) {
        const double x = 0.5 * (1.0 + r_points[g].X());
        if (position < 8) rOutput[g] = (position < 4 ? response.Stresses : response.Strains)[g][components[position]];
        // From the equilibrium of the element
        else if (position == 8) rOutput[g] = x * r_forces[4] - (1.0 - x) * r_forces[1];
        else if (position == 9) rOutput[g] = -(r_forces[3] + r_forces[6]) / L;
        else rOutput[g] = (r_forces[2] + r_forces[5]) / L;
    }

    KRATOS_CATCH("")
}

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::CalculateOnIntegrationPoints(const Variable<array_1d<double, 3>>& rVariable, std::vector<array_1d<double, 3>>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    const auto& r_points = GetPoints();
    rOutput.assign(r_points.size(), ZeroVector(3));
    if (rVariable == INTEGRATION_COORDINATES) {
        for (IndexType g = 0; g < r_points.size(); ++g) {
            const double x = 0.5 * (1.0 + r_points[g].X());
            noalias(rOutput[g]) = (1.0 - x) * GetGeometry()[0].Coordinates() + x * GetGeometry()[1].Coordinates();
        }
    } else if (rVariable == LOCAL_AXIS_1 || rVariable == LOCAL_AXIS_2 || rVariable == LOCAL_AXIS_3) {
        Kinematics kinematics;
        CalculateKinematics(kinematics);
        const array_1d<double, 3> axis = row(kinematics.Axes, rVariable == LOCAL_AXIS_1 ? 0 : (rVariable == LOCAL_AXIS_2 ? 1 : 2));
        std::fill(rOutput.begin(), rOutput.end(), axis);
    } else if (rVariable == FORCE || rVariable == MOMENT) {
        const std::array<const Variable<double>*, 3> variables = rVariable == FORCE ? std::array<const Variable<double>*, 3>{&AXIAL_FORCE, &SHEAR_FORCE_Y, &SHEAR_FORCE_Z}
            : std::array<const Variable<double>*, 3>{&BENDING_MOMENT_X, &BENDING_MOMENT_Y, &BENDING_MOMENT_Z};
        std::vector<double> values;
        for (IndexType i = 0; i < 3; ++i) {
            CalculateOnIntegrationPoints(*variables[i], values, rCurrentProcessInfo);
            for (IndexType g = 0; g < r_points.size(); ++g) rOutput[g][i] = values[g];
        }
    }
}

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::CalculateOnIntegrationPoints(const Variable<ConstitutiveLaw::Pointer>& rVariable, std::vector<ConstitutiveLaw::Pointer>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    if (rVariable == CONSTITUTIVE_LAW) rOutput = mConstitutiveLawVector;
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TLargeRotation>
int WarpingBeamElement<TLargeRotation>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const auto& r_properties = GetProperties();
    KRATOS_ERROR_IF_NOT(CalculateLength() > 0.0) << "The element " << Id() << " has no length." << std::endl;
    KRATOS_ERROR_IF_NOT(r_properties.Has(CONSTITUTIVE_LAW) && r_properties[CONSTITUTIVE_LAW]) << "A constitutive law needs to be specified for the element " << Id() << "." << std::endl;
    KRATOS_ERROR_IF(r_properties[CONSTITUTIVE_LAW]->GetStrainSize() != StrainSize) << "The element " << Id() << " needs a law for beam sections with warping, like WarpingBeamElasticConstitutiveLaw." << std::endl;
    for (const auto& r_node : GetGeometry()) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DISPLACEMENT, r_node)
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(ROTATION, r_node)
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(WARPING, r_node)
        for (const auto* p_variable : {&DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z, &ROTATION_X, &ROTATION_Y, &ROTATION_Z, &WARPING}) KRATOS_ERROR_IF_NOT(r_node.HasDofFor(*p_variable)) << "The node " << r_node.Id() << " of the element " << Id() << " does not have the degree of freedom " << p_variable->Name() << "." << std::endl;
    }
    return r_properties[CONSTITUTIVE_LAW]->Check(r_properties, GetGeometry(), rCurrentProcessInfo);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element)
    rSerializer.save("ConstitutiveLawVector", mConstitutiveLawVector);
    for (IndexType i = 0; i < 2; ++i) {
        rSerializer.save("Quaternion", mQuaternions[i]);
        rSerializer.save("RotationVector", mRotationVectors[i]);
    }
}

template<bool TLargeRotation>
void WarpingBeamElement<TLargeRotation>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element)
    rSerializer.load("ConstitutiveLawVector", mConstitutiveLawVector);
    for (IndexType i = 0; i < 2; ++i) {
        rSerializer.load("Quaternion", mQuaternions[i]);
        rSerializer.load("RotationVector", mRotationVectors[i]);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template class WarpingBeamElement<false>;
template class WarpingBeamElement<true>;

} // namespace Kratos
