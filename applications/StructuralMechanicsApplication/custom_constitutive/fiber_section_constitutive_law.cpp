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
#include <cmath>
#include <limits>

// Project includes
#include "includes/checks.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_constitutive/fiber_section_constitutive_law.h"
#include "custom_utilities/constitutive_law_utilities.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

FiberSection::FiberSection(Kratos::Parameters Settings)
{
    KRATOS_TRY

    Settings.ValidateAndAssignDefaults(Kratos::Parameters(R"({"patches" : [], "bars" : [], "fibers" : []})"));
    for (auto patch : Settings["patches"]) AddPatch(patch);
    for (auto bars : Settings["bars"]) AddBars(bars);
    if (Settings["fibers"].size() > 0) {
        const Matrix fibers = Settings["fibers"].GetMatrix();
        KRATOS_ERROR_IF(fibers.size2() != 4 && fibers.size2() != 5) << "The rows of \"fibers\" are y, z, area and properties id, and optionally the warping." << std::endl;
        for (std::size_t i = 0; i < fibers.size1(); ++i) Add(fibers(i, 0), fibers(i, 1), fibers(i, 2), static_cast<int>(std::lround(fibers(i, 3))), fibers.size2() == 5 ? fibers(i, 4) : 0.0);
    }
    KRATOS_ERROR_IF(mFibers.empty()) << "The section does not have fibres." << std::endl;
    KRATOS_ERROR_IF_NOT(GetArea() > 0.0) << "The area of the section is not positive." << std::endl;

    KRATOS_CATCH("")
}

double FiberSection::GetArea() const
{
    double area = 0.0;
    for (const auto& r_fiber : mFibers) area += r_fiber.Area;
    return area;
}

void FiberSection::Add(
    const double Y,
    const double Z,
    const double Area,
    const int PropertiesId,
    const double Warping)
{
    KRATOS_ERROR_IF(PropertiesId < 0) << "The \"properties_id\" of a patch or of a bar of the section is missing." << std::endl;
    auto it_material = std::find(mMaterials.begin(), mMaterials.end(), static_cast<std::size_t>(PropertiesId));
    if (it_material == mMaterials.end()) it_material = mMaterials.insert(mMaterials.end(), PropertiesId);
    mFibers.push_back({Y, Z, Area, static_cast<std::size_t>(it_material - mMaterials.begin()), Warping});
}

void FiberSection::AddPatch(Kratos::Parameters Settings)
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(Settings.Has("type")) << "A patch of the section does not have \"type\"." << std::endl;
    const std::string type = Settings["type"].GetString();
    Kratos::Parameters defaults(R"({"type" : "", "divisions" : [1, 1], "properties_id" : -1})");
    if (type == "rectangle") {
        defaults.AddValue("y", Kratos::Parameters("[0.0, 0.0]"));
        defaults.AddValue("z", Kratos::Parameters("[0.0, 0.0]"));
    } else if (type == "quadrilateral") {
        defaults.AddValue("points", Kratos::Parameters("[]"));
    } else if (type == "circle") {
        defaults.AddValue("center", Kratos::Parameters("[0.0, 0.0]"));
        defaults.AddDouble("radius", 0.0);
        defaults.AddDouble("inner_radius", 0.0);
    } else {
        KRATOS_ERROR << "The type of a patch is \"rectangle\", \"quadrilateral\" or \"circle\", not \"" << type << "\"." << std::endl;
    }
    Settings.ValidateAndAssignDefaults(defaults);
    const int id = Settings["properties_id"].GetInt();
    KRATOS_ERROR_IF(Settings["divisions"].size() != 2) << "A patch has two \"divisions\"." << std::endl;
    const int n1 = Settings["divisions"][0].GetInt();
    const int n2 = Settings["divisions"][1].GetInt();
    KRATOS_ERROR_IF(n1 < 1 || n2 < 1) << "The \"divisions\" of a patch must be positive." << std::endl;

    if (type == "circle") {
        const Vector center = Settings["center"].GetVector();
        const double radius = Settings["radius"].GetDouble();
        const double inner_radius = Settings["inner_radius"].GetDouble();
        KRATOS_ERROR_IF(center.size() != 2 || inner_radius < 0.0 || radius <= inner_radius) << "The \"center\" has two coordinates, and \"radius\" must be larger than \"inner_radius\"." << std::endl;
        KRATOS_ERROR_IF(n2 < 3) << "A circle needs at least three divisions of the angle." << std::endl;
        const double angle = 2.0 * Globals::Pi / n2;
        for (int i = 0; i < n1; ++i) {
            const double r1 = inner_radius + (radius - inner_radius) * i / n1;
            const double r2 = inner_radius + (radius - inner_radius) * (i + 1) / n1;
            const double area = 0.5 * angle * (r2 * r2 - r1 * r1);
            const double r = 2.0 / 3.0 * (r2 * r2 * r2 - r1 * r1 * r1) / (r2 * r2 - r1 * r1) * std::sin(0.5 * angle) / (0.5 * angle); // Centroid
            for (int j = 0; j < n2; ++j) Add(center[0] + r * std::cos((j + 0.5) * angle), center[1] + r * std::sin((j + 0.5) * angle), area, id);
        }
        return;
    }

    Matrix points(4, 2);
    if (type == "rectangle") {
        const Vector y = Settings["y"].GetVector();
        const Vector z = Settings["z"].GetVector();
        KRATOS_ERROR_IF(y.size() != 2 || z.size() != 2 || y[1] <= y[0] || z[1] <= z[0]) << "The limits \"y\" and \"z\" of a rectangle have the smallest value first." << std::endl;
        points(0, 0) = points(3, 0) = y[0];
        points(1, 0) = points(2, 0) = y[1];
        points(0, 1) = points(1, 1) = z[0];
        points(2, 1) = points(3, 1) = z[1];
    } else {
        points = Settings["points"].GetMatrix();
        KRATOS_ERROR_IF(points.size1() != 4 || points.size2() != 2) << "A quadrilateral has four \"points\" with two coordinates." << std::endl;
    }
    const auto get_point = [&points, n1, n2](const int i, const int j) {
        const double a = static_cast<double>(i) / n1;
        const double b = static_cast<double>(j) / n2;
        array_1d<double, 2> point;
        for (std::size_t k = 0; k < 2; ++k) point[k] = (1.0 - b) * ((1.0 - a) * points(0, k) + a * points(1, k)) + b * ((1.0 - a) * points(3, k) + a * points(2, k));
        return point;
    };
    for (int i = 0; i < n1; ++i) {
        for (int j = 0; j < n2; ++j) {
            const std::array<array_1d<double, 2>, 4> corners = {get_point(i, j), get_point(i + 1, j), get_point(i + 1, j + 1), get_point(i, j + 1)};
            // Two triangles
            double area = 0.0;
            array_1d<double, 2> center = ZeroVector(2);
            for (std::size_t k = 1; k < 3; ++k) {
                const array_1d<double, 2> a = corners[k] - corners[0];
                const array_1d<double, 2> b = corners[k + 1] - corners[0];
                const double triangle_area = 0.5 * (a[0] * b[1] - a[1] * b[0]);
                area += triangle_area;
                noalias(center) += triangle_area / 3.0 * (corners[0] + corners[k] + corners[k + 1]);
            }
            KRATOS_ERROR_IF(std::abs(area) < std::numeric_limits<double>::min()) << "A patch of the section has no area." << std::endl;
            center /= area;
            Add(center[0], center[1], std::abs(area), id);
        }
    }

    KRATOS_CATCH("")
}

void FiberSection::AddBars(Kratos::Parameters Settings)
{
    KRATOS_TRY

    const bool is_row = Settings.Has("start");
    Kratos::Parameters defaults(R"({"diameter" : 0.0, "area" : 0.0, "properties_id" : -1, "displaced_properties_id" : -1})");
    if (is_row) {
        defaults.AddValue("start", Kratos::Parameters("[0.0, 0.0]"));
        defaults.AddValue("end", Kratos::Parameters("[0.0, 0.0]"));
        defaults.AddInt("number", 2);
    } else {
        defaults.AddDouble("y", 0.0);
        defaults.AddDouble("z", 0.0);
    }
    Settings.ValidateAndAssignDefaults(defaults);
    const double diameter = Settings["diameter"].GetDouble();
    const double area = diameter > 0.0 ? 0.25 * Globals::Pi * diameter * diameter : Settings["area"].GetDouble();
    KRATOS_ERROR_IF_NOT(area > 0.0) << "A bar of the section does not have \"diameter\" or \"area\"." << std::endl;
    Vector start(2), end(2);
    int number = 1;
    if (is_row) {
        start = Settings["start"].GetVector();
        end = Settings["end"].GetVector();
        number = Settings["number"].GetInt();
        KRATOS_ERROR_IF(start.size() != 2 || end.size() != 2 || number < 2) << "A row of bars has \"start\" and \"end\" with two coordinates, and a \"number\" of two or more." << std::endl;
    } else {
        start[0] = end[0] = Settings["y"].GetDouble();
        start[1] = end[1] = Settings["z"].GetDouble();
    }
    const int displaced_id = Settings["displaced_properties_id"].GetInt();
    for (int i = 0; i < number; ++i) {
        const double x = number > 1 ? static_cast<double>(i) / (number - 1) : 0.0;
        const double y = (1.0 - x) * start[0] + x * end[0];
        const double z = (1.0 - x) * start[1] + x * end[1];
        Add(y, z, area, Settings["properties_id"].GetInt());
        if (displaced_id >= 0) Add(y, z, -area, displaced_id);
    }

    KRATOS_CATCH("")
}

void FiberSection::save(Serializer& rSerializer) const
{
    Matrix fibers(mFibers.size(), 5);
    for (std::size_t i = 0; i < mFibers.size(); ++i) {
        fibers(i, 0) = mFibers[i].Y;
        fibers(i, 1) = mFibers[i].Z;
        fibers(i, 2) = mFibers[i].Area;
        fibers(i, 3) = static_cast<double>(mFibers[i].Material);
        fibers(i, 4) = mFibers[i].Warping;
    }
    rSerializer.save("Fibers", fibers);
    rSerializer.save("Materials", mMaterials);
}

void FiberSection::load(Serializer& rSerializer)
{
    Matrix fibers;
    rSerializer.load("Fibers", fibers);
    rSerializer.load("Materials", mMaterials);
    mFibers.resize(fibers.size1());
    for (std::size_t i = 0; i < mFibers.size(); ++i) mFibers[i] = {fibers(i, 0), fibers(i, 1), fibers(i, 2), static_cast<std::size_t>(std::lround(fibers(i, 3))), fibers(i, 4)};
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
FiberSectionConstitutiveLaw<TStrainSize>::FiberSectionConstitutiveLaw(const FiberSectionConstitutiveLaw& rOther)
    : BaseType(rOther),
      mpSection(rOther.mpSection),
      mElasticConstants(rOther.mElasticConstants),
      mFiberStrains(rOther.mFiberStrains),
      mFiberStresses(rOther.mFiberStresses),
      mFiberTemperatures(rOther.mFiberTemperatures)
{
    mFiberLaws.reserve(rOther.mFiberLaws.size());
    for (const auto& rp_law : rOther.mFiberLaws) mFiberLaws.push_back(rp_law->Clone());
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
ConstitutiveLaw::Pointer FiberSectionConstitutiveLaw<TStrainSize>::Clone() const
{
    return Kratos::make_shared<FiberSectionConstitutiveLaw>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
ConstitutiveLaw::Pointer FiberSectionConstitutiveLaw<TStrainSize>::Create(Kratos::Parameters NewParameters) const
{
    KRATOS_TRY

    NewParameters.ValidateAndAssignDefaults(Kratos::Parameters(R"({
        "name"    : "",
        "section" : {},
        "shear"   : {}
    })"));
    auto shear = NewParameters["shear"];
    shear.ValidateAndAssignDefaults(Kratos::Parameters(R"({"model" : "elastic", "area_y" : 0.0, "area_z" : 0.0, "torsion_constant" : 0.0})"));
    KRATOS_ERROR_IF(shear["model"].GetString() != "elastic") << "The only \"model\" for the shear of the fibre sections is \"elastic\"." << std::endl;

    auto p_law = Kratos::make_shared<FiberSectionConstitutiveLaw>();
    p_law->mpSection = Kratos::make_shared<FiberSection>(NewParameters["section"]);
    p_law->mElasticConstants = {shear["area_y"].GetDouble(), shear["area_z"].GetDouble(), shear["torsion_constant"].GetDouble()};
    return p_law;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
void FiberSectionConstitutiveLaw<TStrainSize>::GetLawFeatures(Features& rFeatures)
{
    rFeatures.mOptions.Set(INFINITESIMAL_STRAINS);
    rFeatures.mStrainMeasures.push_back(StrainMeasure_Infinitesimal);
    rFeatures.mStrainSize = TStrainSize;
    rFeatures.mSpaceDimension = WorkingSpaceDimension();
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
void FiberSectionConstitutiveLaw<TStrainSize>::InitializeMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(mpSection) << "The fibre section needs its settings, in \"constitutive_law\" of the materials or with the function Create." << std::endl;
    const auto& r_fibers = mpSection->GetFibers();
    std::vector<const Properties*> properties;
    for (const std::size_t id : mpSection->GetMaterials()) {
        KRATOS_ERROR_IF_NOT(rMaterialProperties.HasSubProperties(id)) << "The properties " << rMaterialProperties.Id() << " do not have the sub properties " << id << " of the fibre section." << std::endl;
        properties.push_back(&rMaterialProperties.GetSubProperties(id));
        KRATOS_ERROR_IF_NOT(properties.back()->Has(CONSTITUTIVE_LAW) && (*properties.back())[CONSTITUTIVE_LAW]) << "The sub properties " << id << " of the fibre section do not have a constitutive law." << std::endl;
    }
    mFiberLaws.resize(r_fibers.size());
    for (std::size_t i = 0; i < r_fibers.size(); ++i) {
        const Properties& r_properties = *properties[r_fibers[i].Material];
        mFiberLaws[i] = r_properties[CONSTITUTIVE_LAW]->Clone();
        mFiberLaws[i]->InitializeMaterial(r_properties, rElementGeometry, rShapeFunctionsValues);
    }
    mFiberStrains = ZeroVector(r_fibers.size());
    mFiberStresses = ZeroVector(r_fibers.size());

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
void FiberSectionConstitutiveLaw<TStrainSize>::ResetMaterial(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues)
{
    InitializeMaterial(rMaterialProperties, rElementGeometry, rShapeFunctionsValues);
    mFiberTemperatures.resize(0, false);
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
std::array<double, 3> FiberSectionConstitutiveLaw<TStrainSize>::CalculateElasticStiffness(const Properties& rMaterialProperties) const
{
    const double shear_modulus = ConstitutiveLawUtilities<3>::CalculateShearModulus(rMaterialProperties);
    // Without shear area the shear force is zero, which is only possible with warping, where the elements do not have shear strain
    const auto get_value = [&](const std::size_t Index, const Variable<double>& rVariable) {
        return shear_modulus * (mElasticConstants[Index] > 0.0 || !rMaterialProperties.Has(rVariable) ? mElasticConstants[Index] : rMaterialProperties[rVariable]);
    };
    return {get_value(0, AREA_EFFECTIVE_Y), TStrainSize != 3 ? get_value(1, AREA_EFFECTIVE_Z) : 0.0, TStrainSize != 3 ? get_value(2, IT) : 0.0};
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
template<class TOperation>
void FiberSectionConstitutiveLaw<TStrainSize>::ForEachFiber(
    ConstitutiveLaw::Parameters& rValues,
    const Vector& rStrainVector,
    TOperation&& rOperation) const
{
    const auto& r_fibers = mpSection->GetFibers();
    const auto& r_materials = mpSection->GetMaterials();
    KRATOS_ERROR_IF(mFiberLaws.size() != r_fibers.size()) << "The fibre section is not initialized." << std::endl;

    // All the fibres of a material use the same values
    Vector strain(1), stress(1);
    Matrix tangent(1, 1);
    std::vector<ConstitutiveLaw::Parameters> values;
    std::vector<double> expansion;
    values.reserve(r_materials.size());
    for (const std::size_t id : r_materials) {
        const Properties& r_properties = rValues.GetMaterialProperties().GetSubProperties(id);
        values.emplace_back(rValues.GetElementGeometry(), r_properties, rValues.GetProcessInfo());
        auto& r_values = values.back();
        r_values.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
        r_values.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
        r_values.SetStrainVector(strain);
        r_values.SetStressVector(stress);
        r_values.SetConstitutiveMatrix(tangent);
        expansion.push_back(mFiberTemperatures.size() > 0 && r_properties.Has(THERMAL_EXPANSION_COEFFICIENT) ? r_properties[THERMAL_EXPANSION_COEFFICIENT] : 0.0);
    }

    DerivativesType derivatives{1.0, 0.0, 0.0, 0.0, 0.0};
    for (std::size_t i = 0; i < r_fibers.size(); ++i) {
        const auto& r_fiber = r_fibers[i];
        double total_strain;
        if constexpr (TStrainSize != 3) {
            derivatives[1] = r_fiber.Z;
            derivatives[2] = -r_fiber.Y;
            total_strain = rStrainVector[0] + r_fiber.Z * rStrainVector[2] - r_fiber.Y * rStrainVector[3];
            if constexpr (TStrainSize == 8) {
                derivatives[3] = r_fiber.Warping;
                derivatives[4] = r_fiber.Y * r_fiber.Y + r_fiber.Z * r_fiber.Z;
                total_strain += derivatives[3] * rStrainVector[6] + derivatives[4] * rStrainVector[7];
            }
        } else {
            derivatives[1] = -r_fiber.Y;
            total_strain = rStrainVector[0] - r_fiber.Y * rStrainVector[1];
        }
        const double thermal_strain = expansion[r_fiber.Material] != 0.0 ? expansion[r_fiber.Material] * mFiberTemperatures[i] : 0.0;
        strain[0] = total_strain - thermal_strain;
        rOperation(i, r_fiber.Area, total_strain, thermal_strain, derivatives, values[r_fiber.Material]);
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
void FiberSectionConstitutiveLaw<TStrainSize>::CalculateMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    const auto& r_options = rValues.GetOptions();
    const bool compute_stress = r_options.Is(ConstitutiveLaw::COMPUTE_STRESS);
    const bool compute_tangent = r_options.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);
    if (!compute_stress && !compute_tangent) return;

    Vector strain_vector(rValues.GetStrainVector());
    AddInitialStrainVectorContribution(strain_vector);

    DerivativesType forces{};
    BoundedMatrix<double, 5, 5> stiffness = ZeroMatrix(5, 5);
    ForEachFiber(rValues, strain_vector, [&](const std::size_t Index, const double Area, const double, const double, const DerivativesType& rDerivatives, ConstitutiveLaw::Parameters& rFiberValues) {
        auto& r_law = *mFiberLaws[Index];
        Matrix& r_tangent = rFiberValues.GetConstitutiveMatrix();
        r_tangent(0, 0) = std::numeric_limits<double>::quiet_NaN();
        r_law.CalculateMaterialResponsePK2(rFiberValues);
        // Some laws only give the tangent as a value
        if (compute_tangent && std::isnan(r_tangent(0, 0))) r_law.CalculateValue(rFiberValues, TANGENT_MODULUS, r_tangent(0, 0));
        const double force = rFiberValues.GetStressVector()[0] * Area;
        for (std::size_t i = 0; i < NumberOfFiberStrains; ++i) {
            forces[i] += force * rDerivatives[i];
            if (compute_tangent) for (std::size_t j = 0; j < NumberOfFiberStrains; ++j) stiffness(i, j) += r_tangent(0, 0) * Area * rDerivatives[i] * rDerivatives[j];
        }
    });

    const auto elastic_stiffness = CalculateElasticStiffness(rValues.GetMaterialProperties());
    // Position of the components of the fibres
    constexpr std::array<std::size_t, 5> positions = TStrainSize != 3 ? std::array<std::size_t, 5>{0, 2, 3, 6, 7} : std::array<std::size_t, 5>{0, 1, 0, 0, 0};

    if (compute_stress) {
        Vector& r_stress_vector = rValues.GetStressVector();
        if (r_stress_vector.size() != TStrainSize) r_stress_vector.resize(TStrainSize, false);
        for (std::size_t i = 0; i < NumberOfFiberStrains; ++i) r_stress_vector[positions[i]] = forces[i];
        if constexpr (TStrainSize != 3) {
            r_stress_vector[1] = elastic_stiffness[2] * strain_vector[1];
            r_stress_vector[4] = elastic_stiffness[0] * strain_vector[4];
            r_stress_vector[5] = elastic_stiffness[1] * strain_vector[5];
        } else {
            r_stress_vector[2] = elastic_stiffness[0] * strain_vector[2];
        }
        AddInitialStressVectorContribution(r_stress_vector);
    }
    if (compute_tangent) {
        Matrix& r_matrix = rValues.GetConstitutiveMatrix();
        if (r_matrix.size1() != TStrainSize || r_matrix.size2() != TStrainSize) r_matrix.resize(TStrainSize, TStrainSize, false);
        r_matrix.clear();
        for (std::size_t i = 0; i < NumberOfFiberStrains; ++i) for (std::size_t j = 0; j < NumberOfFiberStrains; ++j) r_matrix(positions[i], positions[j]) = stiffness(i, j);
        if constexpr (TStrainSize != 3) {
            r_matrix(1, 1) = elastic_stiffness[2];
            r_matrix(4, 4) = elastic_stiffness[0];
            r_matrix(5, 5) = elastic_stiffness[1];
        } else {
            r_matrix(2, 2) = elastic_stiffness[0];
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
void FiberSectionConstitutiveLaw<TStrainSize>::FinalizeMaterialResponseCauchy(ConstitutiveLaw::Parameters& rValues)
{
    KRATOS_TRY

    Vector strain_vector(rValues.GetStrainVector());
    AddInitialStrainVectorContribution(strain_vector);
    ForEachFiber(rValues, strain_vector, [&](const std::size_t Index, const double, const double TotalStrain, const double ThermalStrain, const DerivativesType&, ConstitutiveLaw::Parameters& rFiberValues) {
        auto& r_law = *mFiberLaws[Index];
        // First the stress, because the state changes, and some laws change the strain
        r_law.CalculateMaterialResponsePK2(rFiberValues);
        mFiberStrains[Index] = TotalStrain;
        mFiberStresses[Index] = rFiberValues.GetStressVector()[0];
        rFiberValues.GetStrainVector()[0] = TotalStrain - ThermalStrain;
        r_law.FinalizeMaterialResponsePK2(rFiberValues);
    });

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
bool FiberSectionConstitutiveLaw<TStrainSize>::Has(const Variable<bool>& rThisVariable)
{
    return rThisVariable == RIGHT_HANDED_CURVATURES;
}

template<std::size_t TStrainSize>
bool FiberSectionConstitutiveLaw<TStrainSize>::Has(const Variable<Vector>& rThisVariable)
{
    return rThisVariable == FIBER_STRESS || rThisVariable == FIBER_STRAIN || rThisVariable == FIBER_TEMPERATURE;
}

template<std::size_t TStrainSize>
Vector& FiberSectionConstitutiveLaw<TStrainSize>::GetValue(const Variable<Vector>& rThisVariable, Vector& rValue)
{
    if (rThisVariable == FIBER_STRESS) {
        rValue = mFiberStresses;
    } else if (rThisVariable == FIBER_STRAIN) {
        rValue = mFiberStrains;
    } else if (rThisVariable == FIBER_TEMPERATURE) {
        rValue = mFiberTemperatures;
        if (rValue.size() == 0 && mpSection) rValue = ZeroVector(mpSection->GetFibers().size());
    }
    return rValue;
}

template<std::size_t TStrainSize>
bool FiberSectionConstitutiveLaw<TStrainSize>::Has(const Variable<Matrix>& rThisVariable)
{
    return rThisVariable == FIBER_GEOMETRY;
}

template<std::size_t TStrainSize>
Matrix& FiberSectionConstitutiveLaw<TStrainSize>::GetValue(const Variable<Matrix>& rThisVariable, Matrix& rValue)
{
    if (rThisVariable == FIBER_GEOMETRY && mpSection) {
        const auto& r_fibers = mpSection->GetFibers();
        rValue.resize(r_fibers.size(), TStrainSize == 8 ? 5 : 4, false);
        for (std::size_t i = 0; i < r_fibers.size(); ++i) {
            rValue(i, 0) = r_fibers[i].Y;
            rValue(i, 1) = r_fibers[i].Z;
            rValue(i, 2) = r_fibers[i].Area;
            rValue(i, 3) = static_cast<double>(mpSection->GetMaterials()[r_fibers[i].Material]);
            if constexpr (TStrainSize == 8) rValue(i, 4) = r_fibers[i].Warping;
        }
    }
    return rValue;
}

template<std::size_t TStrainSize>
void FiberSectionConstitutiveLaw<TStrainSize>::SetValue(
    const Variable<Vector>& rThisVariable,
    const Vector& rValue,
    const ProcessInfo& rCurrentProcessInfo)
{
    if (rThisVariable == FIBER_TEMPERATURE) {
        KRATOS_ERROR_IF(mpSection && rValue.size() != mpSection->GetFibers().size()) << "FIBER_TEMPERATURE has " << rValue.size() << " values, and the section has " << mpSection->GetFibers().size() << " fibres." << std::endl;
        mFiberTemperatures = rValue;
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
int FiberSectionConstitutiveLaw<TStrainSize>::Check(
    const Properties& rMaterialProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(mpSection) << "The fibre section needs its settings, in \"constitutive_law\" of the materials or with the function Create." << std::endl;
    for (const std::size_t id : mpSection->GetMaterials()) {
        const Properties& r_properties = rMaterialProperties.GetSubProperties(id);
        const auto& r_law = *r_properties[CONSTITUTIVE_LAW];
        KRATOS_ERROR_IF(r_law.GetStrainSize() != 1) << "The laws of the fibres have one component, and the one of the sub properties " << id << " has " << r_law.GetStrainSize() << "." << std::endl;
        r_law.Check(r_properties, rElementGeometry, rCurrentProcessInfo);
    }
    // The elements use these ones, also for the mass, the loads and the shape functions
    std::vector<const Variable<double>*> variables = {&YOUNG_MODULUS, &CROSS_AREA, &I33};
    if constexpr (TStrainSize != 8) variables.push_back(&AREA_EFFECTIVE_Y);
    if constexpr (TStrainSize == 6) variables.insert(variables.end(), {&I22, &AREA_EFFECTIVE_Z});
    for (const auto* p_variable : variables) {
        KRATOS_ERROR_IF_NOT(rMaterialProperties.Has(*p_variable)) << "The properties " << rMaterialProperties.Id() << " of a fibre section need " << p_variable->Name() << "." << std::endl;
    }
    KRATOS_ERROR_IF(TStrainSize != 3 && mElasticConstants[2] <= 0.0 && !rMaterialProperties.Has(IT)) << "The fibre section of the properties " << rMaterialProperties.Id() << " needs \"torsion_constant\" or IT." << std::endl;
    const auto stiffness = CalculateElasticStiffness(rMaterialProperties);
    KRATOS_ERROR_IF(TStrainSize == 8 && stiffness[2] <= 0.0) << "The torsion constant of the fibre section of the properties " << rMaterialProperties.Id() << " must be positive." << std::endl;
    KRATOS_ERROR_IF(TStrainSize != 8 && (stiffness[0] <= 0.0 || (TStrainSize == 6 && (stiffness[1] <= 0.0 || stiffness[2] <= 0.0)))) << "The shear areas and the torsion constant of the fibre section of the properties "
        << rMaterialProperties.Id() << " must be positive." << std::endl;
    return 0;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<std::size_t TStrainSize>
void FiberSectionConstitutiveLaw<TStrainSize>::save(Serializer& rSerializer) const
{
    KRATOS_SERIALIZE_SAVE_BASE_CLASS(rSerializer, BaseType)
    rSerializer.save("Section", mpSection);
    rSerializer.save("ElasticConstants", mElasticConstants);
    rSerializer.save("FiberLaws", mFiberLaws);
    rSerializer.save("FiberStrains", mFiberStrains);
    rSerializer.save("FiberStresses", mFiberStresses);
    rSerializer.save("FiberTemperatures", mFiberTemperatures);
}

template<std::size_t TStrainSize>
void FiberSectionConstitutiveLaw<TStrainSize>::load(Serializer& rSerializer)
{
    KRATOS_SERIALIZE_LOAD_BASE_CLASS(rSerializer, BaseType)
    rSerializer.load("Section", mpSection);
    rSerializer.load("ElasticConstants", mElasticConstants);
    rSerializer.load("FiberLaws", mFiberLaws);
    rSerializer.load("FiberStrains", mFiberStrains);
    rSerializer.load("FiberStresses", mFiberStresses);
    rSerializer.load("FiberTemperatures", mFiberTemperatures);
}

/***********************************************************************************/
/***********************************************************************************/

template class FiberSectionConstitutiveLaw<3>;
template class FiberSectionConstitutiveLaw<6>;
template class FiberSectionConstitutiveLaw<8>;

} // namespace Kratos
