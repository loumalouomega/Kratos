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
#include <cmath>

// Project includes
#include "includes/checks.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_elements/nodal_elements/discrete_element.h"
#include "custom_utilities/second_order_dual_number.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

namespace
{

template<class TNumber>
std::array<TNumber, 4> MultiplyQuaternions(const std::array<TNumber, 4>& rA, const std::array<TNumber, 4>& rB)
{
    return {rA[0] * rB[0] - rA[1] * rB[1] - rA[2] * rB[2] - rA[3] * rB[3],
            rA[0] * rB[1] + rA[1] * rB[0] + rA[2] * rB[3] - rA[3] * rB[2],
            rA[0] * rB[2] - rA[1] * rB[3] + rA[2] * rB[0] + rA[3] * rB[1],
            rA[0] * rB[3] + rA[1] * rB[2] - rA[2] * rB[1] + rA[3] * rB[0]};
}

template<class TNumber>
std::array<TNumber, 4> ConjugateQuaternion(const std::array<TNumber, 4>& rA)
{
    const TNumber zero(0.0);
    return {rA[0], zero - rA[1], zero - rA[2], zero - rA[3]};
}

/// Of an unit quaternion
template<class TNumber>
std::array<TNumber, 3> RotateWithQuaternion(const std::array<TNumber, 4>& rQuaternion, const std::array<TNumber, 3>& rVector)
{
    const TNumber zero(0.0);
    const auto result = MultiplyQuaternions(MultiplyQuaternions(rQuaternion, std::array<TNumber, 4>{zero, rVector[0], rVector[1], rVector[2]}), ConjugateQuaternion(rQuaternion));
    return {result[1], result[2], result[3]};
}

/// Rotation vector of an unit quaternion, whose norm is not larger than pi: 2 h(w) v, with h = acos(w) / sqrt(1 - w^2)
template<std::size_t TSize>
std::array<SecondOrderDualNumber<TSize>, 3> GetRotationVector(std::array<SecondOrderDualNumber<TSize>, 4> Quaternion)
{
    if (Quaternion[0].Value < 0.0) for (auto& r_value : Quaternion) r_value = r_value * SecondOrderDualNumber<TSize>(-1.0);
    const double w = std::min(Quaternion[0].Value, 1.0), x = 1.0 - w;
    double value = 0.0, first = 0.0, second = 0.0;
    if (x < 0.1) {
        double coefficient = 1.0;
        for (int n = 0; n < 16; ++n) {
            if (n > 0) coefficient *= n / (2.0 * n + 1.0);
            value += coefficient * std::pow(x, n);
            if (n > 0) first -= n * coefficient * std::pow(x, n - 1);
            if (n > 1) second += n * (n - 1) * coefficient * std::pow(x, n - 2);
        }
    } else {
        const double square = 1.0 - w * w;
        value = std::acos(w) / std::sqrt(square);
        first = (w * value - 1.0) / square;
        second = (value + 3.0 * w * first) / square;
    }
    const auto factor = Quaternion[0].Compose(2.0 * value, 2.0 * first, 2.0 * second);
    return {factor * Quaternion[1], factor * Quaternion[2], factor * Quaternion[3]};
}

std::array<double, 4> CreateQuaternion(const array_1d<double, 3>& rRotationVector)
{
    const double angle = norm_2(rRotationVector);
    const double factor = angle > 1.0e-6 ? std::sin(0.5 * angle) / angle : 0.5 - angle * angle / 48.0;
    return {std::cos(0.5 * angle), factor * rRotationVector[0], factor * rRotationVector[1], factor * rRotationVector[2]};
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, bool LargeRotation>
Element::Pointer DiscreteElement<TNumNodes, LargeRotation>::Create(IndexType NewId, NodesArrayType const& rThisNodes, PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<DiscreteElement<TNumNodes, LargeRotation>>(NewId, GetGeometry().Create(rThisNodes), pProperties);
}

template<std::size_t TNumNodes, bool LargeRotation>
Element::Pointer DiscreteElement<TNumNodes, LargeRotation>::Create(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<DiscreteElement<TNumNodes, LargeRotation>>(NewId, pGeometry, pProperties);
}

template<std::size_t TNumNodes, bool LargeRotation>
Element::Pointer DiscreteElement<TNumNodes, LargeRotation>::Clone(IndexType NewId, NodesArrayType const& rThisNodes) const
{
    auto p_element = Kratos::make_intrusive<DiscreteElement<TNumNodes, LargeRotation>>(NewId, GetGeometry().Create(rThisNodes), pGetProperties());
    p_element->SetData(this->GetData());
    p_element->Set(Flags(*this));
    p_element->mpLaw = mpLaw ? mpLaw->Clone() : nullptr;
    p_element->mQuaternions = mQuaternions;
    p_element->mRotationVectors = mRotationVectors;
    return p_element;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const
{
    rElementalDofList.clear();
    rElementalDofList.reserve(GetSize());
    for (const auto& r_node : GetGeometry()) {
        for (const auto p_variable : {&DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z}) rElementalDofList.push_back(r_node.pGetDof(*p_variable));
        if (HasRotations()) for (const auto p_variable : {&ROTATION_X, &ROTATION_Y, &ROTATION_Z}) rElementalDofList.push_back(r_node.pGetDof(*p_variable));
    }
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const
{
    DofsVectorType dofs;
    GetDofList(dofs, rCurrentProcessInfo);
    rResult.resize(dofs.size());
    for (IndexType i = 0; i < dofs.size(); ++i) rResult[i] = dofs[i]->EquationId();
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::GetNodalVector(const Variable<array_1d<double, 3>>& rTranslation, const Variable<array_1d<double, 3>>& rRotation, Vector& rValues, const int Step) const
{
    const std::size_t block = HasRotations() ? 6 : 3;
    if (rValues.size() != block * TNumNodes) rValues.resize(block * TNumNodes, false);
    for (IndexType i = 0; i < TNumNodes; ++i) {
        const auto& r_node = GetGeometry()[i];
        for (IndexType j = 0; j < block; ++j) rValues[block * i + j] = j < 3 ? r_node.FastGetSolutionStepValue(rTranslation, Step)[j] : r_node.FastGetSolutionStepValue(rRotation, Step)[j - 3];
    }
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::GetValuesVector(Vector& rValues, int Step) const
{
    GetNodalVector(DISPLACEMENT, ROTATION, rValues, Step);
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::GetFirstDerivativesVector(Vector& rValues, int Step) const
{
    GetNodalVector(VELOCITY, ANGULAR_VELOCITY, rValues, Step);
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::GetSecondDerivativesVector(Vector& rValues, int Step) const
{
    GetNodalVector(ACCELERATION, ANGULAR_ACCELERATION, rValues, Step);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    if (rCurrentProcessInfo[IS_RESTARTED]) return;
    mpLaw = nullptr;
    if (HasParameter(CONSTITUTIVE_LAW) && GetParameter(CONSTITUTIVE_LAW)) {
        mpLaw = GetParameter(CONSTITUTIVE_LAW)->Clone();
        mpLaw->InitializeMaterial(GetProperties(), GetGeometry(), Vector(TNumNodes, 1.0 / TNumNodes));
    }
    for (IndexType i = 0; i < TNumNodes; ++i) {
        mQuaternions[i] = {1.0, 0.0, 0.0, 0.0};
        mRotationVectors[i] = ZeroVector(3);
    }
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::InitializeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    if (!mpLaw || !mpLaw->RequiresInitializeMaterialResponse()) return;
    Kinematics kinematics;
    CalculateKinematics(kinematics);
    ConstitutiveLaw::Parameters values(GetGeometry(), GetProperties(), rCurrentProcessInfo);
    Vector strain = kinematics.Strain, stress(6);
    Matrix tangent(6, 6);
    values.SetStrainVector(strain);
    values.SetStressVector(stress);
    values.SetConstitutiveMatrix(tangent);
    values.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN);
    mpLaw->InitializeMaterialResponseCauchy(values);
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    Kinematics kinematics;
    CalculateKinematics(kinematics);
    LawResponse response;
    CalculateLaw(kinematics, response, rCurrentProcessInfo, true);
    if constexpr (LargeRotation) {
        for (IndexType i = 0; i < TNumNodes; ++i) {
            mQuaternions[i] = GetQuaternion(i);
            mRotationVectors[i] = GetGeometry()[i].FastGetSolutionStepValue(ROTATION);
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, bool LargeRotation>
BoundedMatrix<double, 3, 3> DiscreteElement<TNumNodes, LargeRotation>::GetLocalAxes() const
{
    std::array<array_1d<double, 3>, 3> axes;
    for (IndexType i = 0; i < 3; ++i) for (IndexType j = 0; j < 3; ++j) axes[i][j] = i == j ? 1.0 : 0.0;
    bool is_global = true;
    if (HasParameter(LOCAL_AXIS_1)) {
        axes[0] = GetParameter(LOCAL_AXIS_1);
        is_global = false;
    } else if constexpr (TNumNodes == 2) {
        const array_1d<double, 3> difference = GetGeometry()[1].GetInitialPosition().Coordinates() - GetGeometry()[0].GetInitialPosition().Coordinates();
        if (norm_2(difference) > 1.0e-12 * (norm_2(GetGeometry()[0].GetInitialPosition().Coordinates()) + 1.0e-12)) {
            axes[0] = difference;
            is_global = false;
        }
    }
    KRATOS_ERROR_IF(is_global && HasParameter(LOCAL_AXIS_2)) << "The element " << Id() << " needs LOCAL_AXIS_1 to use LOCAL_AXIS_2." << std::endl;
    if (!is_global) {
        KRATOS_ERROR_IF(norm_2(axes[0]) == 0.0) << "LOCAL_AXIS_1 of the element " << Id() << " is zero." << std::endl;
        axes[0] /= norm_2(axes[0]);
        if (HasParameter(LOCAL_AXIS_2)) {
            axes[1] = GetParameter(LOCAL_AXIS_2);
        } else {
            // Horizontal, or the global Y if the first axis is vertical
            axes[1] = ZeroVector(3);
            if (std::abs(axes[0][2]) > 1.0 - 1.0e-6) axes[1][1] = 1.0;
            else {
                axes[1][0] = -axes[0][1];
                axes[1][1] = axes[0][0];
            }
        }
        axes[1] -= inner_prod(axes[0], axes[1]) * axes[0];
        KRATOS_ERROR_IF(norm_2(axes[1]) < 1.0e-8) << "LOCAL_AXIS_2 of the element " << Id() << " is parallel to the first axis." << std::endl;
        axes[1] /= norm_2(axes[1]);
        MathUtils<double>::CrossProduct(axes[2], axes[0], axes[1]);
    }
    BoundedMatrix<double, 3, 3> result;
    for (IndexType i = 0; i < 3; ++i) for (IndexType j = 0; j < 3; ++j) result(j, i) = axes[i][j];
    return result;
}

template<std::size_t TNumNodes, bool LargeRotation>
std::array<array_1d<double, 3>, TNumNodes> DiscreteElement<TNumNodes, LargeRotation>::GetArms() const
{
    std::array<array_1d<double, 3>, TNumNodes> arms;
    for (auto& r_arm : arms) r_arm = ZeroVector(3);
    if (HasParameter(RIGID_OFFSET_FIRST_NODE)) arms[0] = GetParameter(RIGID_OFFSET_FIRST_NODE);
    if constexpr (TNumNodes == 2) {
        const array_1d<double, 3> difference = GetGeometry()[1].GetInitialPosition().Coordinates() - GetGeometry()[0].GetInitialPosition().Coordinates();
        const bool has_first = HasParameter(RIGID_OFFSET_FIRST_NODE), has_second = HasParameter(RIGID_OFFSET_SECOND_NODE);
        if (has_second) arms[1] = GetParameter(RIGID_OFFSET_SECOND_NODE);
        if (!has_first && !has_second) noalias(arms[0]) = 0.5 * difference;
        if (!has_first && has_second) noalias(arms[0]) = difference + arms[1];
        if (!has_second) noalias(arms[1]) = arms[0] - difference;
    }
    return arms;
}

template<std::size_t TNumNodes, bool LargeRotation>
std::array<double, 4> DiscreteElement<TNumNodes, LargeRotation>::GetQuaternion(const IndexType Node) const
{
    const array_1d<double, 3> increment = GetGeometry()[Node].FastGetSolutionStepValue(ROTATION) - mRotationVectors[Node];
    auto result = MultiplyQuaternions(CreateQuaternion(increment), mQuaternions[Node]);
    double norm = 0.0;
    for (const double value : result) norm += value * value;
    for (double& r_value : result) r_value /= std::sqrt(norm);
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::CalculateKinematics(Kinematics& rKinematics) const
{
    const auto axes = GetLocalAxes();
    const auto arms = GetArms();
    const auto& r_geometry = GetGeometry();
    const bool has_rotations = HasRotations();
    noalias(rKinematics.B) = ZeroMatrix(6, MaximumSize);

    if constexpr (!LargeRotation) {
        noalias(rKinematics.Strain) = ZeroVector(6);
        for (IndexType n = 0; n < TNumNodes; ++n) {
            const double sign = n + 1 == TNumNodes ? 1.0 : -1.0;
            const auto& r_arm = arms[n];
            BoundedMatrix<double, 3, 3> skew = ZeroMatrix(3, 3); // t x e = skew t
            skew(0, 1) = r_arm[2];
            skew(0, 2) = -r_arm[1];
            skew(1, 0) = -r_arm[2];
            skew(1, 2) = r_arm[0];
            skew(2, 0) = r_arm[1];
            skew(2, 1) = -r_arm[0];
            const BoundedMatrix<double, 3, 3> local_skew = prod(trans(axes), skew);
            const auto& r_displacement = r_geometry[n].FastGetSolutionStepValue(DISPLACEMENT);
            for (IndexType i = 0; i < 3; ++i) {
                for (IndexType j = 0; j < 3; ++j) {
                    rKinematics.B(i, 6 * n + j) = sign * axes(j, i);
                    if (!has_rotations) continue;
                    rKinematics.B(i, 6 * n + 3 + j) = sign * local_skew(i, j);
                    rKinematics.B(i + 3, 6 * n + 3 + j) = sign * axes(j, i);
                }
            }
            array_1d<double, 6> values = ZeroVector(6);
            for (IndexType j = 0; j < 3; ++j) values[j] = r_displacement[j];
            if (has_rotations) for (IndexType j = 0; j < 3; ++j) values[j + 3] = r_geometry[n].FastGetSolutionStepValue(ROTATION)[j];
            for (IndexType i = 0; i < 6; ++i) for (IndexType j = 0; j < 6; ++j) rKinematics.Strain[i] += rKinematics.B(i, 6 * n + j) * values[j];
        }
    } else {
        using Dual = SecondOrderDualNumber<MaximumSize>;
        std::array<std::array<Dual, 3>, TNumNodes> points;
        std::array<std::array<Dual, 4>, TNumNodes> quaternions;
        for (IndexType n = 0; n < TNumNodes; ++n) {
            // A small turn, with its second order terms, after the current rotation
            std::array<Dual, 3> turn;
            for (IndexType j = 0; j < 3; ++j) turn[j] = Dual::Variable(0.0, 6 * n + 3 + j);
            const Dual half(0.5);
            const std::array<Dual, 4> small{Dual(1.0) - Dual(0.125) * (turn[0] * turn[0] + turn[1] * turn[1] + turn[2] * turn[2]), half * turn[0], half * turn[1], half * turn[2]};
            const auto current = GetQuaternion(n);
            quaternions[n] = MultiplyQuaternions(small, std::array<Dual, 4>{Dual(current[0]), Dual(current[1]), Dual(current[2]), Dual(current[3])});
            points[n] = RotateWithQuaternion(quaternions[n], std::array<Dual, 3>{Dual(arms[n][0]), Dual(arms[n][1]), Dual(arms[n][2])});
            for (IndexType j = 0; j < 3; ++j) points[n][j] = points[n][j] + Dual::Variable(r_geometry[n].FastGetSolutionStepValue(DISPLACEMENT)[j], 6 * n + j) - Dual(arms[n][j]);
        }
        std::array<Dual, 3> difference = points[TNumNodes - 1], rotation;
        if constexpr (TNumNodes == 2) {
            // The points were in the same place, except with two arms that do not match
            const auto& r_first = r_geometry[0].GetInitialPosition().Coordinates();
            const auto& r_second = r_geometry[1].GetInitialPosition().Coordinates();
            std::array<Dual, 3> initial;
            for (IndexType j = 0; j < 3; ++j) {
                const double gap = r_second[j] + arms[1][j] - r_first[j] - arms[0][j];
                difference[j] = difference[j] - points[0][j] + Dual(gap);
                initial[j] = Dual(gap);
            }
            const auto inverse = ConjugateQuaternion(quaternions[0]);
            difference = RotateWithQuaternion(inverse, difference);
            for (IndexType j = 0; j < 3; ++j) difference[j] = difference[j] - initial[j];
            rotation = GetRotationVector(MultiplyQuaternions(inverse, quaternions[1]));
        } else {
            rotation = GetRotationVector(quaternions[0]);
        }
        for (IndexType i = 0; i < 3; ++i) {
            Dual displacement(0.0), angle(0.0);
            for (IndexType j = 0; j < 3; ++j) {
                displacement = displacement + Dual(axes(j, i)) * difference[j];
                angle = angle + Dual(axes(j, i)) * rotation[j];
            }
            for (const auto& [p_value, row] : {std::pair<const Dual*, IndexType>{&displacement, i}, std::pair<const Dual*, IndexType>{&angle, i + 3}}) {
                rKinematics.Strain[row] = p_value->Value;
                for (IndexType a = 0; a < MaximumSize; ++a) {
                    rKinematics.B(row, a) = p_value->Gradient[a];
                    for (IndexType b = 0; b < MaximumSize; ++b) rKinematics.SecondDerivatives[row](a, b) = p_value->Hessian[a][b];
                }
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, bool LargeRotation>
array_1d<double, 6> DiscreteElement<TNumNodes, LargeRotation>::CalculateLaw(const Kinematics& rKinematics, LawResponse& rResponse, const ProcessInfo& rCurrentProcessInfo, const bool Finalize)
{
    array_1d<double, 6> velocity = ZeroVector(6);
    const bool has_rotations = HasRotations();
    const bool has_velocities = GetGeometry()[0].SolutionStepsDataHas(VELOCITY) && (!has_rotations || GetGeometry()[0].SolutionStepsDataHas(ANGULAR_VELOCITY));
    if (has_velocities) {
        for (IndexType n = 0; n < TNumNodes; ++n) {
            const auto& r_velocity = GetGeometry()[n].FastGetSolutionStepValue(VELOCITY);
            for (IndexType i = 0; i < 6; ++i) for (IndexType j = 0; j < 3; ++j) velocity[i] += rKinematics.B(i, 6 * n + j) * r_velocity[j];
            if (!has_rotations) continue;
            const auto& r_angular_velocity = GetGeometry()[n].FastGetSolutionStepValue(ANGULAR_VELOCITY);
            for (IndexType i = 0; i < 6; ++i) for (IndexType j = 0; j < 3; ++j) velocity[i] += rKinematics.B(i, 6 * n + 3 + j) * r_angular_velocity[j];
        }
    }
    if (mpLaw) {
        ConstitutiveLaw::Parameters values(GetGeometry(), GetProperties(), rCurrentProcessInfo);
        const Vector shape_functions(TNumNodes, 1.0 / TNumNodes);
        Vector strain = rKinematics.Strain, stress = ZeroVector(6);
        Matrix tangent = ZeroMatrix(6, 6);
        values.SetShapeFunctionsValues(shape_functions);
        values.SetStrainVector(strain);
        values.SetStressVector(stress);
        values.SetConstitutiveMatrix(tangent);
        values.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN);
        values.Set(ConstitutiveLaw::COMPUTE_STRESS);
        values.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
        if (auto p_law = dynamic_cast<DiscreteElementLaw*>(mpLaw.get())) {
            p_law->CalculateResponse(values, has_velocities ? &velocity : nullptr, rResponse, Finalize);
        } else {
            mpLaw->CalculateMaterialResponseCauchy(values);
            noalias(rResponse.Force) = stress;
            noalias(rResponse.Stiffness) = tangent;
            if (Finalize && mpLaw->RequiresFinalizeMaterialResponse()) mpLaw->FinalizeMaterialResponseCauchy(values);
        }
    }
    if (HasParameter(DISCRETE_STIFFNESS_MATRIX) && !IsNodalMatrix(DISCRETE_STIFFNESS_MATRIX)) {
        const Matrix& r_stiffness = GetParameter(DISCRETE_STIFFNESS_MATRIX);
        noalias(rResponse.Stiffness) += r_stiffness;
        noalias(rResponse.Force) += prod(r_stiffness, rKinematics.Strain);
    }
    if (HasParameter(DISCRETE_DAMPING_MATRIX) && !IsNodalMatrix(DISCRETE_DAMPING_MATRIX)) {
        const Matrix& r_damping = GetParameter(DISCRETE_DAMPING_MATRIX);
        noalias(rResponse.Damping) += r_damping;
        noalias(rResponse.Force) += prod(r_damping, velocity);
    }
    return velocity;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, bool LargeRotation>
BoundedMatrix<double, DiscreteElement<TNumNodes, LargeRotation>::MaximumSize, DiscreteElement<TNumNodes, LargeRotation>::MaximumSize> DiscreteElement<TNumNodes, LargeRotation>::RotateMatrix(const Matrix& rMatrix) const
{
    // The blocks of three of the degrees of freedom of the element
    const auto axes = GetLocalAxes();
    BoundedMatrix<double, MaximumSize, MaximumSize> result = ZeroMatrix(MaximumSize, MaximumSize);
    for (IndexType a = 0; a < rMatrix.size1() / 3; ++a) {
        for (IndexType b = 0; b < rMatrix.size2() / 3; ++b) {
            for (IndexType i = 0; i < 3; ++i) for (IndexType j = 0; j < 3; ++j) for (IndexType k = 0; k < 3; ++k) for (IndexType l = 0; l < 3; ++l) {
                result(3 * a + i, 3 * b + j) += axes(i, k) * rMatrix(3 * a + k, 3 * b + l) * axes(j, l);
            }
        }
    }
    return result;
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::CalculateAll(MatrixType* pLeftHandSide, VectorType* pRightHandSide, const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    Kinematics kinematics;
    CalculateKinematics(kinematics);
    LawResponse response;
    const auto velocity = CalculateLaw(kinematics, response, rCurrentProcessInfo, false);
    const std::size_t size = GetSize();
    if (pRightHandSide) {
        const array_1d<double, 6> force = response.Force - prod(response.Damping, velocity);
        const array_1d<double, MaximumSize> nodal_force = prod(trans(kinematics.B), force);
        pRightHandSide->resize(size, false);
        for (IndexType i = 0; i < size; ++i) (*pRightHandSide)[i] = -nodal_force[GetIndex(i)];
    }
    if (pLeftHandSide) {
        const BoundedMatrix<double, 6, MaximumSize> product = prod(response.Stiffness, kinematics.B);
        BoundedMatrix<double, MaximumSize, MaximumSize> stiffness = prod(trans(kinematics.B), product);
        if constexpr (LargeRotation) for (IndexType i = 0; i < 6; ++i) noalias(stiffness) += response.Force[i] * kinematics.SecondDerivatives[i];
        pLeftHandSide->resize(size, size, false);
        for (IndexType i = 0; i < size; ++i) for (IndexType j = 0; j < size; ++j) (*pLeftHandSide)(i, j) = stiffness(GetIndex(i), GetIndex(j));
    }
    if (IsNodalMatrix(DISCRETE_STIFFNESS_MATRIX)) {
        const auto stiffness = RotateMatrix(GetParameter(DISCRETE_STIFFNESS_MATRIX));
        if (pLeftHandSide) noalias(*pLeftHandSide) += project(stiffness, range(0, size), range(0, size));
        if (pRightHandSide) {
            Vector values;
            GetValuesVector(values);
            noalias(*pRightHandSide) -= prod(project(stiffness, range(0, size), range(0, size)), values);
        }
    }

    KRATOS_CATCH("In the element " + std::to_string(Id()))
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, &rRightHandSideVector, rCurrentProcessInfo);
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, nullptr, rCurrentProcessInfo);
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(nullptr, &rRightHandSideVector, rCurrentProcessInfo);
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::CalculateMassMatrix(MatrixType& rMassMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    const std::size_t size = GetSize();
    rMassMatrix = ZeroMatrix(size, size);
    if (HasParameter(DISCRETE_MASS_MATRIX)) noalias(rMassMatrix) = project(RotateMatrix(GetParameter(DISCRETE_MASS_MATRIX)), range(0, size), range(0, size));
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::CalculateDampingMatrix(MatrixType& rDampingMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    Kinematics kinematics;
    CalculateKinematics(kinematics);
    LawResponse response;
    CalculateLaw(kinematics, response, rCurrentProcessInfo, false);
    const std::size_t size = GetSize();
    const BoundedMatrix<double, 6, MaximumSize> product = prod(response.Damping, kinematics.B);
    const BoundedMatrix<double, MaximumSize, MaximumSize> damping = prod(trans(kinematics.B), product);
    rDampingMatrix.resize(size, size, false);
    for (IndexType i = 0; i < size; ++i) for (IndexType j = 0; j < size; ++j) rDampingMatrix(i, j) = damping(GetIndex(i), GetIndex(j));
    if (IsNodalMatrix(DISCRETE_DAMPING_MATRIX)) noalias(rDampingMatrix) += project(RotateMatrix(GetParameter(DISCRETE_DAMPING_MATRIX)), range(0, size), range(0, size));

    KRATOS_CATCH("In the element " + std::to_string(Id()))
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::CalculateOnIntegrationPoints(const Variable<array_1d<double, 3>>& rVariable, std::vector<array_1d<double, 3>>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    rOutput.assign(1, ZeroVector(3));
    const bool is_force = rVariable == FORCE || rVariable == MOMENT;
    if (is_force || rVariable == RELATIVE_DISPLACEMENT || rVariable == RELATIVE_ROTATION) {
        Kinematics kinematics;
        CalculateKinematics(kinematics);
        LawResponse response;
        if (is_force) CalculateLaw(kinematics, response, rCurrentProcessInfo, false);
        const IndexType first = rVariable == MOMENT || rVariable == RELATIVE_ROTATION ? 3 : 0;
        for (IndexType i = 0; i < 3; ++i) rOutput[0][i] = is_force ? response.Force[first + i] : kinematics.Strain[first + i];
    } else if (rVariable == LOCAL_AXIS_1 || rVariable == LOCAL_AXIS_2 || rVariable == LOCAL_AXIS_3) {
        const auto axes = GetLocalAxes();
        noalias(rOutput[0]) = column(axes, rVariable == LOCAL_AXIS_1 ? 0 : (rVariable == LOCAL_AXIS_2 ? 1 : 2));
    }
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::CalculateOnIntegrationPoints(const Variable<double>& rVariable, std::vector<double>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    rOutput.assign(1, 0.0);
    if (mpLaw && mpLaw->Has(rVariable)) mpLaw->GetValue(rVariable, rOutput[0]);
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::CalculateOnIntegrationPoints(const Variable<Vector>& rVariable, std::vector<Vector>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    rOutput.assign(1, Vector());
    if (mpLaw && mpLaw->Has(rVariable)) mpLaw->GetValue(rVariable, rOutput[0]);
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::CalculateOnIntegrationPoints(const Variable<ConstitutiveLaw::Pointer>& rVariable, std::vector<ConstitutiveLaw::Pointer>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    rOutput.assign(1, rVariable == CONSTITUTIVE_LAW ? mpLaw : nullptr);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, bool LargeRotation>
int DiscreteElement<TNumNodes, LargeRotation>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    for (const auto& r_node : GetGeometry()) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DISPLACEMENT, r_node)
        for (const auto p_variable : {&DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z}) KRATOS_ERROR_IF_NOT(r_node.HasDofFor(*p_variable)) << "The node " << r_node.Id() << " does not have " << p_variable->Name() << "." << std::endl;
        KRATOS_ERROR_IF(r_node.HasDofFor(ROTATION_X) != HasRotations()) << "Only one of the nodes of the element " << Id() << " has rotations." << std::endl;
    }
    const std::size_t size = GetSize();
    KRATOS_ERROR_IF(LargeRotation && !HasRotations()) << "The element " << Id() << " needs nodes with ROTATION." << std::endl;
    KRATOS_ERROR_IF(!HasRotations() && (HasParameter(RIGID_OFFSET_FIRST_NODE) || HasParameter(RIGID_OFFSET_SECOND_NODE))) << "The nodes of the element " << Id() << " do not have ROTATION, so it cannot have rigid offsets." << std::endl;
    GetLocalAxes();
    for (const auto p_variable : {&DISCRETE_STIFFNESS_MATRIX, &DISCRETE_DAMPING_MATRIX, &DISCRETE_MASS_MATRIX}) {
        if (!HasParameter(*p_variable)) continue;
        const Matrix& r_matrix = GetParameter(*p_variable);
        const bool is_mass = p_variable == &DISCRETE_MASS_MATRIX;
        KRATOS_ERROR_IF(r_matrix.size1() != r_matrix.size2() || (r_matrix.size1() != size && (is_mass || r_matrix.size1() != 6))) << p_variable->Name() << " of the element " << Id() << " has the size " << r_matrix.size1() << " x "
            << r_matrix.size2() << ". It must be " << size << (is_mass ? "" : " or 6") << "." << std::endl;
        KRATOS_ERROR_IF(LargeRotation && r_matrix.size1() != 6) << p_variable->Name() << " of the element " << Id() << " must have size 6, because with large rotations it can only act on the relative motion." << std::endl;
    }
    if (HasParameter(CONSTITUTIVE_LAW) && GetParameter(CONSTITUTIVE_LAW)) {
        const auto p_law = GetParameter(CONSTITUTIVE_LAW);
        KRATOS_ERROR_IF(p_law->GetStrainSize() != 6) << "The law of the element " << Id() << " must have 6 strains, and it has " << p_law->GetStrainSize() << "." << std::endl;
        p_law->Check(GetProperties(), GetGeometry(), rCurrentProcessInfo);
    } else {
        KRATOS_ERROR_IF_NOT(HasParameter(DISCRETE_STIFFNESS_MATRIX) || HasParameter(DISCRETE_DAMPING_MATRIX) || HasParameter(DISCRETE_MASS_MATRIX)) << "The element " << Id() << " has neither a law nor matrices." << std::endl;
    }
    return 0;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element)
    rSerializer.save("Law", mpLaw);
    for (IndexType i = 0; i < TNumNodes; ++i) {
        for (const double value : mQuaternions[i]) rSerializer.save("Quaternion", value);
        rSerializer.save("RotationVector", mRotationVectors[i]);
    }
}

template<std::size_t TNumNodes, bool LargeRotation>
void DiscreteElement<TNumNodes, LargeRotation>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element)
    rSerializer.load("Law", mpLaw);
    for (IndexType i = 0; i < TNumNodes; ++i) {
        for (double& r_value : mQuaternions[i]) rSerializer.load("Quaternion", r_value);
        rSerializer.load("RotationVector", mRotationVectors[i]);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template class DiscreteElement<1, false>;
template class DiscreteElement<1, true>;
template class DiscreteElement<2, false>;
template class DiscreteElement<2, true>;

} // namespace Kratos
