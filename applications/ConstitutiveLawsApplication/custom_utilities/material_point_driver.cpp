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

// System includes
#include <algorithm>
#include <cmath>
#include <limits>

// Project includes
#include "geometries/tetrahedra_3d_4.h"
#include "geometries/triangle_2d_3.h"
#include "includes/stream_serializer.h"
#include "includes/kratos_components.h"
#include "includes/variables.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_utilities/material_point_driver.h"

namespace Kratos
{

namespace
{

/// Indices of the tensor components in the Voigt notation of Kratos
std::pair<std::size_t, std::size_t> GetTensorIndices(
    const std::size_t Component,
    const std::size_t StrainSize)
{
    static constexpr std::size_t rows[6] = {0, 1, 2, 0, 1, 0};
    static constexpr std::size_t cols[6] = {0, 1, 2, 1, 2, 2};
    if (StrainSize == 3 && Component == 2) {
        return {0, 1};
    }
    return {rows[Component], cols[Component]};
}

/// The laws of some applications only save their history if IS_CONVERGED is true. The variable belongs to those applications
void SetIsConverged(
    ProcessInfo& rProcessInfo,
    const bool Value)
{
    if (KratosComponents<Variable<bool>>::Has("IS_CONVERGED")) {
        rProcessInfo.SetValue(KratosComponents<Variable<bool>>::Get("IS_CONVERGED"), Value);
    }
}

double MaxAbs(const Vector& rVector)
{
    return rVector.size() == 0 ? 0.0 : norm_inf(rVector);
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

MaterialPointDriver::MaterialPointDriver(
    const ConstitutiveLaw& rConstitutiveLaw,
    Properties::Pointer pProperties,
    Parameters Settings)
    : mpConstitutiveLaw(rConstitutiveLaw.Clone()),
      mpProperties(pProperties),
      mSettings(Settings)
{
    KRATOS_TRY

    mSettings.ValidateAndAssignDefaults(GetDefaultParameters());

    const std::string strain_measure = mSettings["strain_measure"].GetString();
    KRATOS_ERROR_IF(strain_measure != "infinitesimal" && strain_measure != "deformation_gradient")
        << "Unknown \"strain_measure\" : \"" << strain_measure << "\". The options are \"infinitesimal\" and \"deformation_gradient\"." << std::endl;
    mIsFiniteStrain = strain_measure == "deformation_gradient";

    const std::size_t strain_size = mpConstitutiveLaw->GetStrainSize();
    const std::size_t dimension = mpConstitutiveLaw->WorkingSpaceDimension();
    KRATOS_ERROR_IF(strain_size == 8 && mIsFiniteStrain) << "The generalised laws of shells need \"strain_measure\" : \"infinitesimal\"." << std::endl;
    KRATOS_ERROR_IF(strain_size != 1 && strain_size != 3 && strain_size != 4 && strain_size != 6 && strain_size != 8)
        << "The material point driver needs a law with 1, 3, 4, 6 or 8 strain components, but this one has " << strain_size << "." << std::endl;

    // One element. Some laws ask for the geometry and its size
    mpModelPart = &mModel.CreateModelPart("material_point", 2);
    mpModelPart->AddNodalSolutionStepVariable(TEMPERATURE);
    mpModelPart->AddNodalSolutionStepVariable(DISPLACEMENT);
    for (const std::string& r_name : mSettings["nodal_variables"].GetStringArray()) mpModelPart->AddNodalSolutionStepVariable(KratosComponents<Variable<double>>::Get(r_name));
    const double size = mSettings["element_size"].GetDouble();
    auto p_node_1 = mpModelPart->CreateNewNode(1, 0.0, 0.0, 0.0);
    auto p_node_2 = mpModelPart->CreateNewNode(2, size, 0.0, 0.0);
    auto p_node_3 = mpModelPart->CreateNewNode(3, 0.0, size, 0.0);
    if (dimension == 3) {
        auto p_node_4 = mpModelPart->CreateNewNode(4, 0.0, 0.0, size);
        mpGeometry = Kratos::make_shared<Tetrahedra3D4<Node>>(p_node_1, p_node_2, p_node_3, p_node_4);
    } else {
        mpGeometry = Kratos::make_shared<Triangle2D3<Node>>(p_node_1, p_node_2, p_node_3);
    }
    mShapeFunctions = Vector(mpGeometry->size(), 1.0 / static_cast<double>(mpGeometry->size()));
    mShapeFunctionsDerivatives = ZeroMatrix(mpGeometry->size(), dimension);
    for (std::size_t i = 0; i < dimension; ++i) {
        mShapeFunctionsDerivatives(0, i) = -1.0 / size;
        mShapeFunctionsDerivatives(i + 1, i) = 1.0 / size;
    }

    auto& r_process_info = mpModelPart->GetProcessInfo();
    r_process_info[TIME] = 0.0;
    r_process_info[DELTA_TIME] = 0.0;
    r_process_info[STEP] = 0;
    SetIsConverged(r_process_info, false);
    SetTemperature(mSettings["initial_temperature"].GetDouble());

    mStrain = ZeroVector(strain_size);
    mStress = ZeroVector(strain_size);
    mPreviousStrain = mStrain;
    mPreviousStress = mStress;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

MaterialPointDriver::Pointer MaterialPointDriver::CopyWithLaw(const ConstitutiveLaw& rConstitutiveLaw) const
{
    auto p_copy = Kratos::make_shared<MaterialPointDriver>(rConstitutiveLaw, mpProperties, mSettings.Clone());
    static_cast<DataValueContainer&>(p_copy->mpModelPart->GetProcessInfo()) = static_cast<const DataValueContainer&>(mpModelPart->GetProcessInfo());
    p_copy->SetTemperature(mTemperature);
    for (const std::string& r_name : mSettings["nodal_variables"].GetStringArray()) {
        const auto& r_variable = KratosComponents<Variable<double>>::Get(r_name);
        p_copy->SetNodalVariable(r_variable, mpModelPart->NodesBegin()->FastGetSolutionStepValue(r_variable));
    }
    p_copy->mPreviousTime = mPreviousTime;
    p_copy->mStiffness = mStiffness;
    p_copy->mIsLawInitialized = mIsLawInitialized;
    p_copy->mIsStepInitialized = mIsStepInitialized;
    p_copy->mStrain = mStrain;
    p_copy->mStress = mStress;
    p_copy->mPreviousStrain = mPreviousStrain;
    p_copy->mPreviousStress = mPreviousStress;
    return p_copy;
}

/***********************************************************************************/
/***********************************************************************************/

MaterialPointDriver::Pointer MaterialPointDriver::Clone() const
{
    return CopyWithLaw(*mpConstitutiveLaw);
}

/***********************************************************************************/
/***********************************************************************************/

MaterialPointDriver::Pointer MaterialPointDriver::RestartedCopy() const
{
    KRATOS_TRY

    StreamSerializer serializer;
    serializer.save("constitutive_law", mpConstitutiveLaw);
    ConstitutiveLaw::Pointer p_loaded_law;
    serializer.load("constitutive_law", p_loaded_law);
    auto p_copy = CopyWithLaw(*p_loaded_law);
    p_copy->mpConstitutiveLaw = p_loaded_law; // Not a clone, which could hide or add errors
    return p_copy;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

int MaterialPointDriver::Check() const
{
    return mpConstitutiveLaw->Check(*mpProperties, *mpGeometry, mpModelPart->GetProcessInfo());
}

/***********************************************************************************/
/***********************************************************************************/

void MaterialPointDriver::SetTime(const double Time)
{
    auto& r_process_info = mpModelPart->GetProcessInfo();
    r_process_info[TIME] = Time;
    r_process_info[DELTA_TIME] = Time - mPreviousTime;
    mIsStepInitialized = false;
}

/***********************************************************************************/
/***********************************************************************************/

void MaterialPointDriver::SetNodalVariable(const Variable<double>& rVariable, const double Value)
{
    KRATOS_ERROR_IF_NOT(mpModelPart->HasNodalSolutionStepVariable(rVariable)) << rVariable.Name() << " is not in the \"nodal_variables\" of the material point driver." << std::endl;
    for (auto& r_node : mpModelPart->Nodes()) r_node.FastGetSolutionStepValue(rVariable) = Value;
}

/***********************************************************************************/
/***********************************************************************************/

void MaterialPointDriver::SetTemperature(const double Temperature)
{
    mTemperature = Temperature;
    for (auto& r_node : mpModelPart->Nodes()) {
        r_node.FastGetSolutionStepValue(TEMPERATURE) = Temperature;
    }
}

/***********************************************************************************/
/***********************************************************************************/

void MaterialPointDriver::SetInitialState(
    const Vector& rInitialStrain,
    const Vector& rInitialStress)
{
    KRATOS_ERROR_IF(rInitialStrain.size() != mStrain.size() || rInitialStress.size() != mStrain.size()) << "The initial strain and stress must have "
        << mStrain.size() << " components." << std::endl;
    mpConstitutiveLaw->SetInitialState(Kratos::make_intrusive<InitialState>(rInitialStrain, rInitialStress));
}

/***********************************************************************************/
/***********************************************************************************/

void MaterialPointDriver::PrepareParameters(
    const Vector& rStrain,
    const bool ComputeTangent)
{
    const std::size_t strain_size = mStrain.size();
    KRATOS_ERROR_IF(rStrain.size() != strain_size) << "The strain has " << rStrain.size() << " components instead of " << strain_size << "." << std::endl;

    // The deformation gradient has the size of the space, with the hoop direction in the axisymmetric laws with finite strains.
    // With small strains an out of plane strain only goes to the strain vector
    const std::size_t dimension = mIsFiniteStrain && strain_size == 4 ? 3 : mpConstitutiveLaw->WorkingSpaceDimension();
    mDeformationGradient = IdentityMatrix(dimension);
    for (std::size_t i = 0; i < strain_size; ++i) {
        const auto [row, col] = GetTensorIndices(i, strain_size);
        if (row >= dimension || col >= dimension) continue;
        if (row == col) {
            mDeformationGradient(row, col) += rStrain[i];
        } else {
            mDeformationGradient(row, col) += 0.5 * rStrain[i];
            mDeformationGradient(col, row) += 0.5 * rStrain[i];
        }
    }

    // The laws may write on all of these, so they are filled in every call
    mParametersStrain = rStrain;
    mParametersStress = mPreviousStress;
    mParametersTangent = ZeroMatrix(strain_size, strain_size);

    mParameters.SetElementGeometry(*mpGeometry);
    mParameters.SetMaterialProperties(*mpProperties);
    mParameters.SetProcessInfo(mpModelPart->GetProcessInfo());
    mParameters.SetShapeFunctionsValues(mShapeFunctions);
    mParameters.SetShapeFunctionsDerivatives(mShapeFunctionsDerivatives);
    mParameters.SetDeformationGradientF(mDeformationGradient);
    mParameters.SetDeterminantF(mIsFiniteStrain ? MathUtils<double>::Det(mDeformationGradient) : 1.0);
    mParameters.SetStrainVector(mParametersStrain);
    mParameters.SetStressVector(mParametersStress);
    mParameters.SetConstitutiveMatrix(mParametersTangent);

    auto& r_options = mParameters.GetOptions();
    r_options.Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, !mIsFiniteStrain);
    r_options.Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    r_options.Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, ComputeTangent);
}

/***********************************************************************************/
/***********************************************************************************/

Vector MaterialPointDriver::CalculateStress(const Vector& rStrain)
{
    KRATOS_TRY

    InitializeLawAndStep();
    PrepareParameters(rStrain, false);
    mpConstitutiveLaw->CalculateMaterialResponseCauchy(mParameters);
    return mParametersStress;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Matrix MaterialPointDriver::CalculateTangent(const Vector& rStrain)
{
    KRATOS_TRY

    InitializeLawAndStep();
    PrepareParameters(rStrain, true);
    mpConstitutiveLaw->CalculateMaterialResponseCauchy(mParameters);
    return mParametersTangent;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Matrix MaterialPointDriver::CalculateNumericalTangent(
    const Vector& rStrain,
    const double Perturbation)
{
    KRATOS_TRY

    const std::size_t strain_size = mStrain.size();
    // Optimal step of the central differences for functions with a relative precision equal to the machine one
    const double step = Perturbation > 0.0 ? Perturbation :
        std::cbrt(std::numeric_limits<double>::epsilon()) * std::max(MaxAbs(rStrain), mSettings["minimum_strain_scale"].GetDouble());

    Matrix tangent(strain_size, strain_size);
    Vector strain(rStrain);
    for (std::size_t j = 0; j < strain_size; ++j) {
        strain[j] = rStrain[j] + step;
        const double upper_strain = strain[j];
        const Vector upper_stress = CalculateStress(strain);
        strain[j] = rStrain[j] - step;
        const double lower_strain = strain[j];
        const Vector lower_stress = CalculateStress(strain);
        strain[j] = rStrain[j];
        for (std::size_t i = 0; i < strain_size; ++i) {
            tangent(i, j) = (upper_stress[i] - lower_stress[i]) / (upper_strain - lower_strain);
        }
    }
    return tangent;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

double MaterialPointDriver::CalculateTangentError(
    const Vector& rStrain,
    const double Perturbation)
{
    KRATOS_TRY

    if (!mIsFiniteStrain) {
        const Matrix numerical_tangent = CalculateNumericalTangent(rStrain, Perturbation);
        return norm_frobenius(CalculateTangent(rStrain) - numerical_tangent) / norm_frobenius(numerical_tangent);
    }

    const std::size_t strain_size = mStrain.size();
    const double step = Perturbation > 0.0 ? Perturbation :
        std::cbrt(std::numeric_limits<double>::epsilon()) * std::max(MaxAbs(rStrain), mSettings["minimum_strain_scale"].GetDouble());

    InitializeLawAndStep();

    // The Green-Lagrange strain and the second Piola-Kirchhoff stress
    const auto calculate_response = [&](const Vector& rCurrentStrain, Vector& rGreenLagrangeStrain, Vector& rStress, const bool ComputeTangent) {
        PrepareParameters(rCurrentStrain, ComputeTangent);
        const Matrix green_lagrange_tensor = 0.5 * (prod(trans(mDeformationGradient), mDeformationGradient) - IdentityMatrix(mDeformationGradient.size1()));
        rGreenLagrangeStrain = rCurrentStrain;
        for (std::size_t i = 0; i < strain_size; ++i) {
            const auto [row, col] = GetTensorIndices(i, strain_size);
            if (row >= green_lagrange_tensor.size1() || col >= green_lagrange_tensor.size1()) continue;
            rGreenLagrangeStrain[i] = (row == col ? 1.0 : 2.0) * green_lagrange_tensor(row, col);
        }
        mpConstitutiveLaw->CalculateMaterialResponsePK2(mParameters);
        rStress = mParametersStress;
    };

    Matrix stress_derivative(strain_size, strain_size), strain_derivative(strain_size, strain_size);
    Vector upper_strain, lower_strain, upper_stress, lower_stress, strain(rStrain);
    for (std::size_t j = 0; j < strain_size; ++j) {
        strain[j] = rStrain[j] + step;
        calculate_response(strain, upper_strain, upper_stress, false);
        strain[j] = rStrain[j] - step;
        calculate_response(strain, lower_strain, lower_stress, false);
        strain[j] = rStrain[j];
        for (std::size_t i = 0; i < strain_size; ++i) {
            stress_derivative(i, j) = (upper_stress[i] - lower_stress[i]) / (2.0 * step);
            strain_derivative(i, j) = (upper_strain[i] - lower_strain[i]) / (2.0 * step);
        }
    }
    calculate_response(rStrain, upper_strain, upper_stress, true);
    return norm_frobenius(prod(mParametersTangent, strain_derivative) - stress_derivative) / norm_frobenius(stress_derivative);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void MaterialPointDriver::InitializeLawAndStep()
{
    if (!mIsLawInitialized) {
        mpConstitutiveLaw->InitializeMaterial(*mpProperties, *mpGeometry, mShapeFunctions);
        mIsLawInitialized = true;
    }
    if (!mIsStepInitialized) {
        mIsStepInitialized = true;
        if (mpConstitutiveLaw->RequiresInitializeMaterialResponse()) {
            PrepareParameters(mPreviousStrain, false);
            mpConstitutiveLaw->InitializeMaterialResponseCauchy(mParameters);
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

bool MaterialPointDriver::SolveWithTangent(
    const Matrix& rStressFactors,
    const Matrix& rStrainFactors,
    const Vector& rTarget,
    const bool UseNumericalTangent)
{
    const std::size_t strain_size = mStrain.size();
    const std::size_t max_iterations = mSettings["max_iterations"].GetInt();
    const double relative_tolerance = mSettings["relative_tolerance"].GetDouble();
    const double strain_tolerance = mSettings["absolute_strain_tolerance"].GetDouble();

    // Every condition is divided by its own stiffness, so all the residuals have the units of a strain
    Vector scaling(strain_size);
    for (std::size_t i = 0; i < strain_size; ++i) {
        scaling[i] = 1.0 / (norm_inf(Vector(row(rStressFactors, i))) * mStiffness + norm_inf(Vector(row(rStrainFactors, i))));
    }

    const auto calculate_residual = [&](const Vector& rStrain, const Vector& rStress) {
        Vector residual = prod(rStressFactors, rStress) + prod(rStrainFactors, rStrain) - rTarget;
        for (std::size_t i = 0; i < strain_size; ++i) residual[i] *= scaling[i];
        return residual;
    };

    Vector strain = mPreviousStrain;
    Vector stress = CalculateStress(strain);
    Vector residual = calculate_residual(strain, stress);

    for (std::size_t iteration = 0; iteration <= max_iterations; ++iteration) {
        const double scale = std::max(MaxAbs(strain), MaxAbs(stress) / mStiffness);
        const double residual_norm = MaxAbs(residual);
        if (!std::isfinite(residual_norm)) return false;
        if (residual_norm <= std::max(strain_tolerance, relative_tolerance * scale)) {
            mStrain = strain;
            mStress = stress;
            return true;
        }
        if (iteration == max_iterations) return false;
        ++mNumberOfIterations;

        const Matrix tangent = UseNumericalTangent ? CalculateNumericalTangent(strain) : CalculateTangent(strain);
        Matrix jacobian = prod(rStressFactors, tangent) + rStrainFactors;
        for (std::size_t i = 0; i < strain_size; ++i) {
            for (std::size_t j = 0; j < strain_size; ++j) jacobian(i, j) *= scaling[i];
        }

        double determinant;
        Matrix inverse(strain_size, strain_size);
        MathUtils<double>::GeneralizedInvertMatrix(jacobian, inverse, determinant, -1.0);
        if (!std::isfinite(determinant) || std::abs(determinant) < std::numeric_limits<double>::min()) return false;
        const Vector increment = -prod(inverse, residual);
        if (!std::isfinite(MaxAbs(increment))) return false;

        // Line search by bisection. If nothing reduces the residual, the full step is taken
        Vector best_strain, best_stress, best_residual;
        double best_norm = std::numeric_limits<double>::max();
        double factor = 1.0;
        for (std::size_t i = 0; i < 6; ++i, factor *= 0.5) {
            const Vector trial_strain = strain + factor * increment;
            const Vector trial_stress = CalculateStress(trial_strain);
            const Vector trial_residual = calculate_residual(trial_strain, trial_stress);
            const double trial_norm = norm_2(trial_residual);
            if (i == 0 || trial_norm < best_norm) {
                best_strain = trial_strain;
                best_stress = trial_stress;
                best_residual = trial_residual;
                best_norm = trial_norm;
            }
            if (trial_norm < norm_2(residual)) break;
        }
        strain = best_strain;
        stress = best_stress;
        residual = best_residual;
    }
    return false;
}

/***********************************************************************************/
/***********************************************************************************/

bool MaterialPointDriver::SolveStep(
    const Matrix& rStressFactors,
    const Matrix& rStrainFactors,
    const Vector& rTarget)
{
    KRATOS_TRY

    const std::size_t strain_size = mStrain.size();
    KRATOS_ERROR_IF(rStressFactors.size1() != strain_size || rStressFactors.size2() != strain_size ||
        rStrainFactors.size1() != strain_size || rStrainFactors.size2() != strain_size || rTarget.size() != strain_size)
        << "The conditions must be given by two " << strain_size << "x" << strain_size << " matrices and a vector of size " << strain_size << "." << std::endl;
    for (std::size_t i = 0; i < strain_size; ++i) {
        KRATOS_ERROR_IF(norm_inf(Vector(row(rStressFactors, i))) == 0.0 && norm_inf(Vector(row(rStrainFactors, i))) == 0.0)
            << "The condition " << i << " has neither stresses nor strains." << std::endl;
    }

    if (mStiffness == 0.0) {
        const Matrix tangent = CalculateTangent(mPreviousStrain);
        for (std::size_t i = 0; i < strain_size; ++i) mStiffness = std::max(mStiffness, std::abs(tangent(i, i)));
        if (mStiffness == 0.0) { // The law has no tangent
            const Matrix numerical_tangent = CalculateNumericalTangent(mPreviousStrain);
            for (std::size_t i = 0; i < strain_size; ++i) mStiffness = std::max(mStiffness, std::abs(numerical_tangent(i, i)));
        }
        KRATOS_ERROR_IF(mStiffness == 0.0 || !std::isfinite(mStiffness)) << "The law has no stiffness at the initial state." << std::endl;
    }

    mStrain = mPreviousStrain;
    mStress = mPreviousStress;
    mNumberOfIterations = 0;

    // All the strains are known. There is nothing to solve
    if (norm_frobenius(rStressFactors) == 0.0 && norm_frobenius(Matrix(rStrainFactors - IdentityMatrix(strain_size))) == 0.0) {
        mStrain = rTarget;
        mStress = CalculateStress(mStrain);
        return std::isfinite(MaxAbs(mStress));
    }

    const std::string tangent_type = mSettings["tangent"].GetString();
    KRATOS_ERROR_IF(tangent_type != "law" && tangent_type != "numerical")
        << "Unknown \"tangent\" : \"" << tangent_type << "\". The options are \"law\" and \"numerical\"." << std::endl;
    if (tangent_type == "law" && SolveWithTangent(rStressFactors, rStrainFactors, rTarget, false)) {
        return true;
    }
    return SolveWithTangent(rStressFactors, rStrainFactors, rTarget, true);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void MaterialPointDriver::FinalizeStep()
{
    KRATOS_TRY

    InitializeLawAndStep();
    auto& r_process_info = mpModelPart->GetProcessInfo();
    SetIsConverged(r_process_info, true);
    if (mpConstitutiveLaw->RequiresFinalizeMaterialResponse()) {
        PrepareParameters(mStrain, false);
        mParametersStress = mStress;
        mpConstitutiveLaw->FinalizeMaterialResponseCauchy(mParameters);
    }
    SetIsConverged(r_process_info, false);
    r_process_info[STEP] += 1;

    mPreviousTime = r_process_info[TIME];
    mPreviousStrain = mStrain;
    mPreviousStress = mStress;
    mIsStepInitialized = false;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

ConstitutiveLaw::Pointer MaterialPointDriver::pGetConstitutiveLaw() const
{
    return mpConstitutiveLaw;
}

const Vector& MaterialPointDriver::GetStrain() const
{
    return mStrain;
}

const Vector& MaterialPointDriver::GetStress() const
{
    return mStress;
}

const ProcessInfo& MaterialPointDriver::GetProcessInfo() const
{
    return mpModelPart->GetProcessInfo();
}

ConstitutiveLaw::Parameters& MaterialPointDriver::GetConstitutiveLawParameters()
{
    PrepareParameters(mStrain, false);
    return mParameters;
}

std::size_t MaterialPointDriver::GetNumberOfIterations() const
{
    return mNumberOfIterations;
}

/***********************************************************************************/
/***********************************************************************************/

Parameters MaterialPointDriver::GetDefaultParameters()
{
    return Parameters(R"({
        "strain_measure"            : "infinitesimal",
        "element_size"              : 1.0,
        "initial_temperature"       : 0.0,
        "nodal_variables"           : [],
        "tangent"                   : "law",
        "max_iterations"            : 30,
        "relative_tolerance"        : 1.0e-12,
        "absolute_strain_tolerance" : 1.0e-18,
        "minimum_strain_scale"      : 1.0e-4
    })");
}

} // namespace Kratos
