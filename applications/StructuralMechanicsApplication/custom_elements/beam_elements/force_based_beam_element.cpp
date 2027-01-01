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
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

// Project includes
#include "includes/checks.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_elements/beam_elements/force_based_beam_element.h"
#include "custom_utilities/structural_mechanics_element_utilities.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

namespace
{
    /// Legendre polynomials of order n and n - 1
    std::array<double, 2> CalculateLegendrePolynomials(const int Order, const double X)
    {
        double previous = 1.0, current = X;
        if (Order == 0) return {1.0, 0.0};
        for (int k = 2; k <= Order; ++k) {
            const double next = ((2.0 * k - 1.0) * X * current - (k - 1.0) * previous) / k;
            previous = current;
            current = next;
        }
        return {current, previous};
    }

    /// Points between -1 and 1 and weights, with the order of the points
    void AddLobattoPoints(const int Number, std::vector<double>& rPoints, std::vector<double>& rWeights)
    {
        for (int i = 0; i < Number; ++i) {
            double x = -std::cos(Globals::Pi * i / (Number - 1));
            std::array<double, 2> p = CalculateLegendrePolynomials(Number - 1, x);
            if (i > 0 && i < Number - 1) {
                for (int iteration = 0; iteration < 50; ++iteration) {
                    const double increment = (x * p[0] - p[1]) / (Number * p[0]);
                    x -= increment;
                    p = CalculateLegendrePolynomials(Number - 1, x);
                    if (std::abs(increment) < 1.0e-15) break;
                }
            }
            rPoints.push_back(x);
            rWeights.push_back(2.0 / (Number * (Number - 1.0) * p[0] * p[0]));
        }
    }

    void AddLegendrePoints(const int Number, std::vector<double>& rPoints, std::vector<double>& rWeights)
    {
        for (int i = 0; i < Number; ++i) {
            double x = -std::cos(Globals::Pi * (i + 0.75) / (Number + 0.5));
            double derivative = 1.0;
            for (int iteration = 0; iteration < 50; ++iteration) {
                const auto p = CalculateLegendrePolynomials(Number, x);
                derivative = Number * (x * p[0] - p[1]) / (x * x - 1.0);
                const double increment = p[0] / derivative;
                x -= increment;
                if (std::abs(increment) < 1.0e-15) break;
            }
            rPoints.push_back(x);
            rWeights.push_back(2.0 / ((1.0 - x * x) * derivative * derivative));
        }
    }

    /**
     * Inverse of a small matrix divided by the sizes rScale of its diagonal. If it is almost singular, like the one of a section where all the fibres have yielded, a very small part of the scale is
     * added to the diagonal. Returns false in that case.
     */
    template<class TMatrixType, class TScaleType>
    bool InvertScaledMatrix(const TMatrixType& rMatrix, const TScaleType& rScale, Matrix& rInverse)
    {
        const std::size_t n = rMatrix.size1();
        Vector factors(n);
        for (std::size_t i = 0; i < n; ++i) factors[i] = 1.0 / std::sqrt(rScale[i]);
        for (const double regularization : {0.0, 1.0e-7, -3.0e-7}) {
            Matrix a(n, n);
            for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) a(i, j) = factors[i] * rMatrix(i, j) * factors[j] + (i == j ? regularization : 0.0);
            rInverse = IdentityMatrix(n);
            double smallest_pivot = std::numeric_limits<double>::max();
            for (std::size_t k = 0; k < n; ++k) {
                std::size_t pivot = k;
                for (std::size_t i = k + 1; i < n; ++i) if (std::abs(a(i, k)) > std::abs(a(pivot, k))) pivot = i;
                smallest_pivot = std::min(smallest_pivot, std::abs(a(pivot, k)));
                if (!(smallest_pivot > 1.0e-9)) break;
                if (pivot != k) for (std::size_t j = 0; j < n; ++j) {
                    std::swap(a(k, j), a(pivot, j));
                    std::swap(rInverse(k, j), rInverse(pivot, j));
                }
                const double inverse_pivot = 1.0 / a(k, k);
                for (std::size_t j = 0; j < n; ++j) {
                    a(k, j) *= inverse_pivot;
                    rInverse(k, j) *= inverse_pivot;
                }
                for (std::size_t i = 0; i < n; ++i) {
                    const double factor = a(i, k);
                    if (i == k || factor == 0.0) continue;
                    for (std::size_t j = 0; j < n; ++j) {
                        a(i, j) -= factor * a(k, j);
                        rInverse(i, j) -= factor * rInverse(k, j);
                    }
                }
            }
            if (!(smallest_pivot > 1.0e-9)) continue;
            for (std::size_t i = 0; i < n; ++i) for (std::size_t j = 0; j < n; ++j) rInverse(i, j) *= factors[i] * factors[j];
            return regularization == 0.0;
        }
        KRATOS_ERROR << "The tangent of a section or the flexibility of a force based beam cannot be inverted: " << rMatrix << std::endl;
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
Element::Pointer ForceBasedBeamElement<TDim>::Create(IndexType NewId, NodesArrayType const& rThisNodes, PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<ForceBasedBeamElement>(NewId, GetGeometry().Create(rThisNodes), pProperties);
}

template<std::size_t TDim>
Element::Pointer ForceBasedBeamElement<TDim>::Create(IndexType NewId, GeometryType::Pointer pGeometry, PropertiesType::Pointer pProperties) const
{
    return Kratos::make_intrusive<ForceBasedBeamElement>(NewId, pGeometry, pProperties);
}

template<std::size_t TDim>
Element::Pointer ForceBasedBeamElement<TDim>::Clone(IndexType NewId, NodesArrayType const& rThisNodes) const
{
    auto p_element = Kratos::make_intrusive<ForceBasedBeamElement>(NewId, GetGeometry().Create(rThisNodes), pGetProperties());
    p_element->SetData(this->GetData());
    p_element->Set(Flags(*this));
    p_element->mPositions = mPositions;
    p_element->mWeights = mWeights;
    p_element->mElasticMatrices = mElasticMatrices;
    p_element->mState = mState;
    p_element->mOldState = mOldState;
    p_element->mLargestEnergy = mLargestEnergy;
    for (const auto& rp_law : mConstitutiveLawVector) p_element->mConstitutiveLawVector.push_back(rp_law->Clone());
    return p_element;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
double ForceBasedBeamElement<TDim>::CalculateLength() const
{
    const auto& r_geometry = GetGeometry();
    return norm_2(r_geometry[1].GetInitialPosition() - r_geometry[0].GetInitialPosition());
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
BoundedMatrix<double, TDim, TDim> ForceBasedBeamElement<TDim>::CalculateLocalAxes() const
{
    BoundedMatrix<double, TDim, TDim> axes;
    if constexpr (TDim == 3) {
        noalias(axes) = StructuralMechanicsElementUtilities::GetFrenetSerretMatrix3D(*this, false);
    } else {
        const auto& r_geometry = GetGeometry();
        const array_1d<double, 3> direction = (r_geometry[1].GetInitialPosition() - r_geometry[0].GetInitialPosition()) / CalculateLength();
        axes(0, 0) = axes(1, 1) = direction[0];
        axes(0, 1) = direction[1];
        axes(1, 0) = -direction[1];
    }
    return axes;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::CalculateIntegrationRule()
{
    KRATOS_TRY

    const auto& r_properties = GetProperties();
    const double length = CalculateLength();
    KRATOS_ERROR_IF_NOT(length > 0.0) << "The element " << Id() << " has no length." << std::endl;
    const double hinge = r_properties.Has(PLASTIC_HINGE_LENGTH) ? r_properties[PLASTIC_HINGE_LENGTH] / length : 0.0;
    mPositions.clear();
    mWeights.clear();
    std::vector<double> points, weights;
    if (hinge > 0.0) {
        KRATOS_ERROR_IF(hinge > 0.125 + 1.0e-12) << "PLASTIC_HINGE_LENGTH of the element " << Id() << " must not be larger than 1/8 of its length, " << length << "." << std::endl;
        const int number = r_properties.Has(INTEGRATION_ORDER) ? r_properties[INTEGRATION_ORDER] : 2;
        KRATOS_ERROR_IF(number < 1 || number > 20) << "INTEGRATION_ORDER of the element " << Id() << " must be between 1 and 20." << std::endl;
        const double interior = 1.0 - 8.0 * hinge;
        mPositions = {0.0, 8.0 / 3.0 * hinge};
        mWeights = {hinge, 3.0 * hinge};
        if (interior > 1.0e-9) {
            AddLegendrePoints(number, points, weights);
            for (std::size_t i = 0; i < points.size(); ++i) {
                mPositions.push_back(4.0 * hinge + 0.5 * (1.0 + points[i]) * interior);
                mWeights.push_back(0.5 * weights[i] * interior);
            }
        }
        mPositions.push_back(1.0 - 8.0 / 3.0 * hinge);
        mPositions.push_back(1.0);
        mWeights.push_back(3.0 * hinge);
        mWeights.push_back(hinge);
    } else {
        const int number = r_properties.Has(INTEGRATION_ORDER) ? r_properties[INTEGRATION_ORDER] : 5;
        KRATOS_ERROR_IF(number < 3 || number > 20) << "INTEGRATION_ORDER of the element " << Id() << " must be between 3 and 20." << std::endl;
        AddLobattoPoints(number, points, weights);
        for (std::size_t i = 0; i < points.size(); ++i) {
            mPositions.push_back(0.5 * (1.0 + points[i]));
            mWeights.push_back(0.5 * weights[i]);
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::Initialize(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    if (rCurrentProcessInfo[IS_RESTARTED]) return;

    const auto& r_properties = GetProperties();
    KRATOS_ERROR_IF_NOT(r_properties.Has(CONSTITUTIVE_LAW) && r_properties[CONSTITUTIVE_LAW]) << "A constitutive law needs to be specified for the element " << Id() << "." << std::endl;
    KRATOS_ERROR_IF(r_properties[CONSTITUTIVE_LAW]->GetStrainSize() != StrainSize) << "The element " << Id() << " needs a law for beam sections with " << StrainSize << " strains." << std::endl;

    CalculateIntegrationRule();
    const std::size_t number_of_points = mPositions.size();
    mConstitutiveLawVector.resize(number_of_points);
    mElasticMatrices.resize(number_of_points);
    mState = StateType();
    mState.Strains.assign(number_of_points, ZeroVector(StrainSize));
    mLargestEnergy = 0.0;

    Vector strain = ZeroVector(StrainSize), stress(StrainSize);
    Matrix tangent(StrainSize, StrainSize), inverse;
    ConstitutiveLaw::Parameters values(GetGeometry(), r_properties, rCurrentProcessInfo);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
    values.SetStrainVector(strain);
    values.SetStressVector(stress);
    values.SetConstitutiveMatrix(tangent);
    for (std::size_t i = 0; i < number_of_points; ++i) {
        mConstitutiveLawVector[i] = r_properties[CONSTITUTIVE_LAW]->Clone();
        mConstitutiveLawVector[i]->InitializeMaterial(r_properties, GetGeometry(), Vector());
        strain.clear();
        mConstitutiveLawVector[i]->CalculateMaterialResponseCauchy(values);
        for (std::size_t j = 0; j < StrainSize; ++j) {
            KRATOS_ERROR_IF_NOT(tangent(j, j) > 0.0) << "The initial stiffness " << j << " of the section of the element " << Id() << " is not positive." << std::endl;
        }
        mElasticMatrices[i] = tangent;
    }
    mOldState = mState;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
typename ForceBasedBeamElement<TDim>::CompatibilityMatrix ForceBasedBeamElement<TDim>::CalculateCompatibilityMatrix() const
{
    const double inverse_length = 1.0 / CalculateLength();
    const auto axes = CalculateLocalAxes();
    CompatibilityMatrix result = ZeroMatrix(BasicSize, SystemSize);
    const auto add_translation = [&](const std::size_t Row, const std::size_t Axis, const double Factor) {
        for (std::size_t i = 0; i < TDim; ++i) {
            result(Row, i) -= Factor * axes(Axis, i);
            result(Row, BlockSize + i) += Factor * axes(Axis, i);
        }
    };
    add_translation(0, 0, 1.0);
    if constexpr (TDim == 3) {
        for (std::size_t i = 0; i < 3; ++i) {
            result(1, 3 + i) = -axes(0, i);
            result(1, 9 + i) = axes(0, i);
            result(2, 3 + i) = result(3, 9 + i) = axes(1, i);
            result(4, 3 + i) = result(5, 9 + i) = axes(2, i);
        }
        // The rotation of the line between the nodes is -w'/L around y and v'/L around z
        add_translation(2, 2, inverse_length);
        add_translation(3, 2, inverse_length);
        add_translation(4, 1, -inverse_length);
        add_translation(5, 1, -inverse_length);
    } else {
        result(1, 2) = result(2, 5) = 1.0;
        add_translation(1, 1, -inverse_length);
        add_translation(2, 1, -inverse_length);
    }
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
typename ForceBasedBeamElement<TDim>::InterpolationMatrix ForceBasedBeamElement<TDim>::CalculateInterpolation(const double X) const
{
    const double inverse_length = 1.0 / CalculateLength();
    InterpolationMatrix result = ZeroMatrix(StrainSize, BasicSize);
    result(0, 0) = 1.0;
    if constexpr (TDim == 3) {
        result(1, 1) = 1.0;
        result(2, 2) = result(3, 4) = X - 1.0;
        result(2, 3) = result(3, 5) = X;
        // The shear forces are V_y = -dM_z/dx and V_z = dM_y/dx
        result(4, 4) = result(4, 5) = -inverse_length;
        result(5, 2) = result(5, 3) = inverse_length;
    } else {
        result(1, 1) = X - 1.0;
        result(1, 2) = X;
        result(2, 1) = result(2, 2) = -inverse_length;
    }
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
array_1d<double, 3> ForceBasedBeamElement<TDim>::CalculateDistributedLoad() const
{
    const auto& r_geometry = GetGeometry();
    const auto& r_properties = GetProperties();
    array_1d<double, 3> acceleration = ZeroVector(3), result = ZeroVector(3);
    if (!r_properties.Has(DENSITY)) return result;
    if (r_properties.Has(VOLUME_ACCELERATION)) noalias(acceleration) += r_properties[VOLUME_ACCELERATION];
    if (r_geometry[0].SolutionStepsDataHas(VOLUME_ACCELERATION)) {
        noalias(acceleration) += 0.5 * (r_geometry[0].FastGetSolutionStepValue(VOLUME_ACCELERATION) + r_geometry[1].FastGetSolutionStepValue(VOLUME_ACCELERATION));
    }
    const double factor = r_properties[DENSITY] * r_properties[CROSS_AREA];
    const auto axes = CalculateLocalAxes();
    for (std::size_t i = 0; i < TDim; ++i) for (std::size_t j = 0; j < TDim; ++j) result[i] += factor * axes(i, j) * acceleration[j];
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
BoundedVector<double, ForceBasedBeamElement<TDim>::StrainSize> ForceBasedBeamElement<TDim>::CalculateLoadForces(const double X, const array_1d<double, 3>& rLoad) const
{
    // In a beam with supports in both ends, where only the first one has an axial reaction
    const double length = CalculateLength();
    const double moment_factor = 0.5 * X * (1.0 - X) * length * length;
    const double shear_factor = (0.5 - X) * length;
    BoundedVector<double, StrainSize> result = ZeroVector(StrainSize);
    result[0] = rLoad[0] * (1.0 - X) * length;
    if constexpr (TDim == 3) {
        result[2] = rLoad[2] * moment_factor;
        result[3] = -rLoad[1] * moment_factor;
        result[4] = rLoad[1] * shear_factor;
        result[5] = rLoad[2] * shear_factor;
    } else {
        result[1] = -rLoad[1] * moment_factor;
        result[2] = rLoad[1] * shear_factor;
    }
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
bool ForceBasedBeamElement<TDim>::Solve(
    StateType& rState,
    const BasicVector& rDeformations,
    const array_1d<double, 3>& rLoad,
    const ProcessInfo& rCurrentProcessInfo)
{
    constexpr int maximum_iterations = 30;
    constexpr int maximum_line_search_iterations = 10;
    constexpr double tolerance = 1.0e-16; // Of the energy, so the error of the forces is its square root

    const std::size_t number_of_points = mPositions.size();
    const double length = CalculateLength();

    Vector strain(StrainSize), stress(StrainSize);
    Matrix tangent(StrainSize, StrainSize), inverse_flexibility;
    ConstitutiveLaw::Parameters values(GetGeometry(), GetProperties(), rCurrentProcessInfo);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
    values.SetStrainVector(strain);
    values.SetStressVector(stress);
    values.SetConstitutiveMatrix(tangent);

    std::vector<InterpolationMatrix> interpolation;
    std::vector<BoundedVector<double, StrainSize>> load_forces;
    for (const double x : mPositions) {
        interpolation.push_back(CalculateInterpolation(x));
        load_forces.push_back(CalculateLoadForces(x, rLoad));
    }
    std::vector<Matrix> tangents(number_of_points), section_flexibilities(number_of_points);
    std::vector<Vector> stresses(number_of_points), residuals(number_of_points), strain_increments(number_of_points);

    // Stresses and tangents with the current strains. Returns false if they are not finite
    const auto calculate_sections = [&]() {
        double energy = 0.0;
        for (std::size_t i = 0; i < number_of_points; ++i) {
            noalias(strain) = rState.Strains[i];
            mConstitutiveLawVector[i]->CalculateMaterialResponseCauchy(values);
            stresses[i] = stress;
            tangents[i] = tangent;
            for (std::size_t j = 0; j < StrainSize; ++j) energy += mWeights[i] * length * stress[j] * stress[j] / mElasticMatrices[i](j, j);
        }
        if (!std::isfinite(energy)) return false;
        mLargestEnergy = std::max(mLargestEnergy, energy);
        return true;
    };

    if (!calculate_sections()) return false;
    for (int iteration = 0; iteration < maximum_iterations; ++iteration) {
        rState.Flexibility.clear();
        BasicVector deformations = ZeroVector(BasicSize);
        for (std::size_t i = 0; i < number_of_points; ++i) {
            const double weight = mWeights[i] * length;
            Vector scale(StrainSize);
            for (std::size_t j = 0; j < StrainSize; ++j) scale[j] = mElasticMatrices[i](j, j);
            InvertScaledMatrix(tangents[i], scale, section_flexibilities[i]);
            residuals[i] = prod(interpolation[i], rState.Forces) + load_forces[i] - stresses[i];
            const Matrix flexibility_interpolation = prod(section_flexibilities[i], interpolation[i]);
            noalias(rState.Flexibility) += weight * prod(trans(interpolation[i]), flexibility_interpolation);
            const Vector linear_strain = rState.Strains[i] + prod(section_flexibilities[i], residuals[i]);
            noalias(deformations) += weight * prod(trans(interpolation[i]), linear_strain);
        }

        Vector flexibility_scale(BasicSize);
        for (std::size_t j = 0; j < BasicSize; ++j) flexibility_scale[j] = std::max(std::abs(rState.Flexibility(j, j)), std::numeric_limits<double>::min());
        InvertScaledMatrix(rState.Flexibility, flexibility_scale, inverse_flexibility);
        const Vector force_increment = prod(inverse_flexibility, rDeformations - deformations);
        noalias(rState.Forces) += force_increment;

        double increment_energy = 0.0;
        for (std::size_t i = 0; i < number_of_points; ++i) {
            const Vector force_residual = residuals[i] + prod(interpolation[i], force_increment);
            strain_increments[i] = prod(section_flexibilities[i], force_residual);
            noalias(rState.Strains[i]) += strain_increments[i];
            double value = 0.0;
            for (std::size_t j = 0; j < StrainSize; ++j) value += strain_increments[i][j] * strain_increments[i][j] * mElasticMatrices[i](j, j) + force_residual[j] * force_residual[j] / mElasticMatrices[i](j, j);
            increment_energy += mWeights[i] * length * value;
        }
        if (!std::isfinite(increment_energy)) return false;
        if (increment_energy <= tolerance * mLargestEnergy) {
            noalias(rState.Deformations) = rDeformations;
            return true;
        }

        // After the first iteration the strains give the deformations of the element, which are linear. So the solution is a minimum of the potential of the sections with the forces of the load,
        // and the derivative of it in the direction of the increment must decrease. Without this, the cracks that open and close can give a cycle
        const auto calculate_derivative = [&]() {
            double result = 0.0;
            for (std::size_t i = 0; i < number_of_points; ++i) result += mWeights[i] * inner_prod(strain_increments[i], stresses[i] - load_forces[i]);
            return result;
        };
        const double initial_derivative = iteration > 0 ? calculate_derivative() : 0.0;
        if (!calculate_sections()) return false;
        if (initial_derivative < 0.0) {
            const double limit = 0.5 * std::abs(initial_derivative);
            double derivative = calculate_derivative();
            double factor = 1.0, lower = 0.0, upper = 1.0, lower_derivative = initial_derivative, upper_derivative = derivative;
            for (int i = 0; i < maximum_line_search_iterations && upper_derivative > limit && std::abs(derivative) > limit; ++i) {
                // Secant, limited to the interior of the interval where the derivative changes its sign
                const double secant = (upper * lower_derivative - lower * upper_derivative) / (lower_derivative - upper_derivative);
                const double new_factor = std::min(std::max(secant, 0.9 * lower + 0.1 * upper), 0.4 * lower + 0.6 * upper);
                for (std::size_t k = 0; k < number_of_points; ++k) noalias(rState.Strains[k]) += (new_factor - factor) * strain_increments[k];
                factor = new_factor;
                if (!calculate_sections()) return false;
                derivative = calculate_derivative();
                if (derivative > 0.0) {
                    upper = factor;
                    upper_derivative = derivative;
                } else {
                    lower = factor;
                    lower_derivative = derivative;
                }
            }
        }
    }
    return false;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::UpdateState(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mConstitutiveLawVector.empty()) << "The element " << Id() << " is not initialized." << std::endl;
    Vector displacements;
    GetValuesVector(displacements);
    const BasicVector deformations = prod(CalculateCompatibilityMatrix(), displacements);
    const auto load = CalculateDistributedLoad();

    StateType state = mState;
    mIsInEquilibrium = true;
    if (Solve(state, deformations, load, rCurrentProcessInfo)) {
        mState = state;
        return;
    }

    // Again from the last step, with the deformation in parts
    StateType converged = mOldState;
    double position = 0.0, increment = 0.25;
    while (position < 1.0) {
        const double next = std::min(1.0, position + increment);
        const BasicVector target = next == 1.0 ? deformations : BasicVector(mOldState.Deformations + next * (deformations - mOldState.Deformations));
        state = converged;
        if (Solve(state, target, load, rCurrentProcessInfo)) {
            converged = state;
            position = next;
            increment *= 1.5;
        } else {
            increment *= 0.5;
            if (increment < 1.0e-3) break;
        }
    }
    mState = converged;
    if (position < 1.0) {
        // It can be only a bad iteration of the model. The element is linear from the last solution, and FinalizeSolutionStep gives an error if the step ends like this
        mIsInEquilibrium = false;
        if (position > 0.0) {
            Vector scale(BasicSize);
            for (std::size_t j = 0; j < BasicSize; ++j) scale[j] = std::abs(mState.Flexibility(j, j));
            Matrix stiffness;
            InvertScaledMatrix(mState.Flexibility, scale, stiffness);
            noalias(mState.Forces) += prod(stiffness, deformations - mState.Deformations);
        } else {
            // With the flexibility of its last iteration
            if (std::isfinite(norm_2(state.Forces)) && std::isfinite(norm_frobenius(state.Flexibility))) mState = state;
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::CalculateAll(
    MatrixType* pLeftHandSideMatrix,
    VectorType* pRightHandSideVector,
    const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    UpdateState(rCurrentProcessInfo);
    const auto compatibility = CalculateCompatibilityMatrix();

    if (pLeftHandSideMatrix != nullptr) {
        auto& r_matrix = *pLeftHandSideMatrix;
        if (r_matrix.size1() != SystemSize || r_matrix.size2() != SystemSize) r_matrix.resize(SystemSize, SystemSize, false);
        Vector scale(BasicSize);
        for (std::size_t j = 0; j < BasicSize; ++j) scale[j] = std::abs(mState.Flexibility(j, j));
        Matrix stiffness;
        InvertScaledMatrix(mState.Flexibility, scale, stiffness);
        const Matrix product = prod(stiffness, compatibility);
        noalias(r_matrix) = prod(trans(compatibility), product);
    }

    if (pRightHandSideVector != nullptr) {
        auto& r_vector = *pRightHandSideVector;
        if (r_vector.size() != SystemSize) r_vector.resize(SystemSize, false);
        noalias(r_vector) = -prod(trans(compatibility), mState.Forces);
        // Reactions of the beam where the forces of the load are calculated
        const double length = CalculateLength();
        const auto load = CalculateDistributedLoad();
        const auto axes = CalculateLocalAxes();
        for (std::size_t i = 0; i < TDim; ++i) {
            r_vector[i] += axes(0, i) * load[0] * length;
            for (std::size_t j = 1; j < TDim; ++j) {
                r_vector[i] += 0.5 * axes(j, i) * load[j] * length;
                r_vector[BlockSize + i] += 0.5 * axes(j, i) * load[j] * length;
            }
        }
    }

    KRATOS_CATCH("")
}

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::CalculateLocalSystem(MatrixType& rLeftHandSideMatrix, VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, &rRightHandSideVector, rCurrentProcessInfo);
}

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::CalculateLeftHandSide(MatrixType& rLeftHandSideMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(&rLeftHandSideMatrix, nullptr, rCurrentProcessInfo);
}

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::CalculateRightHandSide(VectorType& rRightHandSideVector, const ProcessInfo& rCurrentProcessInfo)
{
    CalculateAll(nullptr, &rRightHandSideVector, rCurrentProcessInfo);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::FinalizeSolutionStep(const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    UpdateState(rCurrentProcessInfo);
    KRATOS_ERROR_IF_NOT(mIsInEquilibrium) << "The equilibrium of the sections of the force based beam " << Id() << " does not converge. Use a smaller step." << std::endl;
    Vector strain(StrainSize), stress(StrainSize);
    ConstitutiveLaw::Parameters values(GetGeometry(), GetProperties(), rCurrentProcessInfo);
    values.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    values.SetStrainVector(strain);
    values.SetStressVector(stress);
    for (std::size_t i = 0; i < mConstitutiveLawVector.size(); ++i) {
        if (!mConstitutiveLawVector[i]->RequiresFinalizeMaterialResponse()) continue;
        noalias(strain) = mState.Strains[i];
        mConstitutiveLawVector[i]->FinalizeMaterialResponseCauchy(values);
    }
    mOldState = mState;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::GetDofList(DofsVectorType& rElementalDofList, const ProcessInfo& rCurrentProcessInfo) const
{
    rElementalDofList.clear();
    rElementalDofList.reserve(SystemSize);
    for (const auto& r_node : GetGeometry()) {
        rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_X));
        rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Y));
        if constexpr (TDim == 3) {
            rElementalDofList.push_back(r_node.pGetDof(DISPLACEMENT_Z));
            rElementalDofList.push_back(r_node.pGetDof(ROTATION_X));
            rElementalDofList.push_back(r_node.pGetDof(ROTATION_Y));
        }
        rElementalDofList.push_back(r_node.pGetDof(ROTATION_Z));
    }
}

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::EquationIdVector(EquationIdVectorType& rResult, const ProcessInfo& rCurrentProcessInfo) const
{
    DofsVectorType dofs;
    GetDofList(dofs, rCurrentProcessInfo);
    rResult.resize(dofs.size());
    for (std::size_t i = 0; i < dofs.size(); ++i) rResult[i] = dofs[i]->EquationId();
}

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::GetNodalVector(
    Vector& rValues,
    const Variable<array_1d<double, 3>>& rTranslation,
    const Variable<array_1d<double, 3>>& rRotation,
    const int Step) const
{
    if (rValues.size() != SystemSize) rValues.resize(SystemSize, false);
    for (std::size_t i = 0; i < 2; ++i) {
        const auto& r_translation = GetGeometry()[i].FastGetSolutionStepValue(rTranslation, Step);
        const auto& r_rotation = GetGeometry()[i].FastGetSolutionStepValue(rRotation, Step);
        for (std::size_t j = 0; j < TDim; ++j) rValues[i * BlockSize + j] = r_translation[j];
        if constexpr (TDim == 3) {
            for (std::size_t j = 0; j < 3; ++j) rValues[i * BlockSize + 3 + j] = r_rotation[j];
        } else {
            rValues[i * BlockSize + 2] = r_rotation[2];
        }
    }
}

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::GetValuesVector(Vector& rValues, int Step) const
{
    GetNodalVector(rValues, DISPLACEMENT, ROTATION, Step);
}

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::GetFirstDerivativesVector(Vector& rValues, int Step) const
{
    GetNodalVector(rValues, VELOCITY, ANGULAR_VELOCITY, Step);
}

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::GetSecondDerivativesVector(Vector& rValues, int Step) const
{
    GetNodalVector(rValues, ACCELERATION, ANGULAR_ACCELERATION, Step);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::CalculateMassMatrix(MatrixType& rMassMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const auto& r_properties = GetProperties();
    const double density = r_properties[DENSITY];
    const double length = CalculateLength();

    // Of each node with itself, in global axes
    BoundedMatrix<double, BlockSize, BlockSize> mass = ZeroMatrix(BlockSize, BlockSize);
    for (std::size_t i = 0; i < TDim; ++i) mass(i, i) = density * r_properties[CROSS_AREA] * length / 3.0;
    if constexpr (TDim == 3) {
        const auto axes = CalculateLocalAxes();
        const std::array<double, 3> inertia = {r_properties.Has(IT) ? r_properties[IT] : r_properties[I22] + r_properties[I33], r_properties[I22], r_properties[I33]};
        for (std::size_t i = 0; i < 3; ++i) for (std::size_t j = 0; j < 3; ++j) for (std::size_t k = 0; k < 3; ++k) mass(3 + i, 3 + j) += density * length / 3.0 * inertia[k] * axes(k, i) * axes(k, j);
    } else {
        mass(2, 2) = density * r_properties[I33] * length / 3.0;
    }

    if (rMassMatrix.size1() != SystemSize || rMassMatrix.size2() != SystemSize) rMassMatrix.resize(SystemSize, SystemSize, false);
    for (std::size_t a = 0; a < 2; ++a) for (std::size_t b = 0; b < 2; ++b) {
        for (std::size_t i = 0; i < BlockSize; ++i) for (std::size_t j = 0; j < BlockSize; ++j) rMassMatrix(a * BlockSize + i, b * BlockSize + j) = (a == b ? 1.0 : 0.5) * mass(i, j);
    }

    KRATOS_CATCH("")
}

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::CalculateDampingMatrix(MatrixType& rDampingMatrix, const ProcessInfo& rCurrentProcessInfo)
{
    StructuralMechanicsElementUtilities::CalculateRayleighDampingMatrix(*this, rDampingMatrix, rCurrentProcessInfo, SystemSize);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::CalculateOnIntegrationPoints(const Variable<double>& rVariable, std::vector<double>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    KRATOS_TRY

    const std::size_t number_of_points = mPositions.size();
    rOutput.assign(number_of_points, 0.0);
    if (rVariable == INTEGRATION_WEIGHT) {
        for (std::size_t i = 0; i < number_of_points; ++i) rOutput[i] = mWeights[i] * CalculateLength();
        return;
    }

    std::vector<const Variable<double>*> forces, strains;
    if constexpr (TDim == 3) {
        forces = {&AXIAL_FORCE, &BENDING_MOMENT_X, &BENDING_MOMENT_Y, &BENDING_MOMENT_Z, &SHEAR_FORCE_Y, &SHEAR_FORCE_Z};
        strains = {&AXIAL_STRAIN, &BENDING_STRAIN_X, &BENDING_STRAIN_Y, &BENDING_STRAIN_Z, &SHEAR_STRAIN_Y, &SHEAR_STRAIN_Z};
    } else {
        forces = {&AXIAL_FORCE, &BENDING_MOMENT, &SHEAR_FORCE};
        strains = {&AXIAL_STRAIN, &BENDING_STRAIN, &SHEAR_STRAIN};
    }
    for (std::size_t j = 0; j < StrainSize; ++j) {
        if (rVariable == *forces[j]) {
            UpdateState(rCurrentProcessInfo);
            const auto load = CalculateDistributedLoad();
            for (std::size_t i = 0; i < number_of_points; ++i) rOutput[i] = inner_prod(row(CalculateInterpolation(mPositions[i]), j), mState.Forces) + CalculateLoadForces(mPositions[i], load)[j];
        } else if (rVariable == *strains[j]) {
            UpdateState(rCurrentProcessInfo);
            for (std::size_t i = 0; i < number_of_points; ++i) rOutput[i] = mState.Strains[i][j];
        }
    }

    KRATOS_CATCH("")
}

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::CalculateOnIntegrationPoints(const Variable<array_1d<double, 3>>& rVariable, std::vector<array_1d<double, 3>>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    rOutput.assign(mPositions.size(), ZeroVector(3));
    if (rVariable == INTEGRATION_COORDINATES) {
        const auto& r_geometry = GetGeometry();
        for (std::size_t i = 0; i < mPositions.size(); ++i) noalias(rOutput[i]) = (1.0 - mPositions[i]) * r_geometry[0].Coordinates() + mPositions[i] * r_geometry[1].Coordinates();
    } else if (rVariable == LOCAL_AXIS_1 || rVariable == LOCAL_AXIS_2 || rVariable == LOCAL_AXIS_3) {
        const std::size_t axis = rVariable == LOCAL_AXIS_1 ? 0 : (rVariable == LOCAL_AXIS_2 ? 1 : 2);
        array_1d<double, 3> direction = ZeroVector(3);
        if (axis < TDim) {
            const auto axes = CalculateLocalAxes();
            for (std::size_t j = 0; j < TDim; ++j) direction[j] = axes(axis, j);
        } else {
            direction[2] = 1.0;
        }
        std::fill(rOutput.begin(), rOutput.end(), direction);
    }
}

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::CalculateOnIntegrationPoints(const Variable<ConstitutiveLaw::Pointer>& rVariable, std::vector<ConstitutiveLaw::Pointer>& rOutput, const ProcessInfo& rCurrentProcessInfo)
{
    if (rVariable == CONSTITUTIVE_LAW) rOutput = mConstitutiveLawVector;
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
int ForceBasedBeamElement<TDim>::Check(const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    const auto& r_properties = GetProperties();
    KRATOS_ERROR_IF_NOT(CalculateLength() > 0.0) << "The element " << Id() << " has no length." << std::endl;
    KRATOS_ERROR_IF_NOT(r_properties.Has(CONSTITUTIVE_LAW) && r_properties[CONSTITUTIVE_LAW]) << "A constitutive law needs to be specified for the element " << Id() << "." << std::endl;
    KRATOS_ERROR_IF(r_properties[CONSTITUTIVE_LAW]->GetStrainSize() != StrainSize) << "The element " << Id() << " needs a law for beam sections with " << StrainSize << " strains." << std::endl;
    for (const auto& r_node : GetGeometry()) {
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(DISPLACEMENT, r_node)
        KRATOS_CHECK_VARIABLE_IN_NODAL_DATA(ROTATION, r_node)
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_X, r_node)
        KRATOS_CHECK_DOF_IN_NODE(DISPLACEMENT_Y, r_node)
        KRATOS_CHECK_DOF_IN_NODE(ROTATION_Z, r_node)
    }
    return r_properties[CONSTITUTIVE_LAW]->Check(r_properties, GetGeometry(), rCurrentProcessInfo);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, Element)
    rSerializer.save("Positions", mPositions);
    rSerializer.save("Weights", mWeights);
    rSerializer.save("ConstitutiveLawVector", mConstitutiveLawVector);
    rSerializer.save("ElasticMatrices", mElasticMatrices);
    rSerializer.save("LargestEnergy", mLargestEnergy);
    for (const auto* p_state : {&mState, &mOldState}) {
        rSerializer.save("Forces", Vector(p_state->Forces));
        rSerializer.save("Deformations", Vector(p_state->Deformations));
        rSerializer.save("Flexibility", Matrix(p_state->Flexibility));
        rSerializer.save("Strains", p_state->Strains);
    }
}

template<std::size_t TDim>
void ForceBasedBeamElement<TDim>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, Element)
    rSerializer.load("Positions", mPositions);
    rSerializer.load("Weights", mWeights);
    rSerializer.load("ConstitutiveLawVector", mConstitutiveLawVector);
    rSerializer.load("ElasticMatrices", mElasticMatrices);
    rSerializer.load("LargestEnergy", mLargestEnergy);
    for (auto* p_state : {&mState, &mOldState}) {
        Vector vector;
        Matrix matrix;
        rSerializer.load("Forces", vector);
        noalias(p_state->Forces) = vector;
        rSerializer.load("Deformations", vector);
        noalias(p_state->Deformations) = vector;
        rSerializer.load("Flexibility", matrix);
        noalias(p_state->Flexibility) = matrix;
        rSerializer.load("Strains", p_state->Strains);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template class ForceBasedBeamElement<2>;
template class ForceBasedBeamElement<3>;

} // namespace Kratos
