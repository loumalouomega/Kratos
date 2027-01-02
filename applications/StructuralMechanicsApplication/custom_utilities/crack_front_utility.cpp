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
#include <map>
#include <set>

// Project includes
#include "containers/model.h"
#include "includes/variables.h"
#include "utilities/atomic_utilities.h"
#include "utilities/geometry_utilities.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

// Application includes
#include "custom_utilities/crack_front_utility.h"
#include "custom_utilities/element_results_utilities.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

namespace
{
    using Vector3 = array_1d<double, 3>;

    Vector3 CrackCrossProduct(const Vector3& rA, const Vector3& rB)
    {
        Vector3 result;
        MathUtils<double>::CrossProduct(result, rA, rB);
        return result;
    }

    Vector3 CrackUnitVector(const Vector3& rVector)
    {
        const double norm = norm_2(rVector);
        return norm > 0.0 ? Vector3(rVector / norm) : rVector;
    }

    /// As in the thermal laws
    double GetCrackReferenceTemperature(const Element& rElement)
    {
        if (rElement.GetGeometry().Has(REFERENCE_TEMPERATURE)) return rElement.GetGeometry().GetValue(REFERENCE_TEMPERATURE);
        return rElement.GetProperties().Has(REFERENCE_TEMPERATURE) ? rElement.GetProperties()[REFERENCE_TEMPERATURE] : 0.0;
    }

    /// Gauss elimination with the largest pivot. rValues has the right hand sides in its columns, and then the solutions
    void SolveCrackSystem(Matrix A, Matrix& rValues)
    {
        const std::size_t size = A.size1();
        for (std::size_t k = 0; k < size; ++k) {
            std::size_t pivot = k;
            for (std::size_t i = k + 1; i < size; ++i) if (std::abs(A(i, k)) > std::abs(A(pivot, k))) pivot = i;
            KRATOS_ERROR_IF(A(pivot, k) == 0.0) << "The functions of the smoothing are not independent." << std::endl;
            if (pivot != k) {
                for (std::size_t j = 0; j < size; ++j) std::swap(A(k, j), A(pivot, j));
                for (std::size_t j = 0; j < rValues.size2(); ++j) std::swap(rValues(k, j), rValues(pivot, j));
            }
            for (std::size_t i = 0; i < size; ++i) {
                if (i == k || A(i, k) == 0.0) continue;
                const double factor = A(i, k) / A(k, k);
                for (std::size_t j = k; j < size; ++j) A(i, j) -= factor * A(k, j);
                for (std::size_t j = 0; j < rValues.size2(); ++j) rValues(i, j) -= factor * rValues(k, j);
            }
        }
        for (std::size_t i = 0; i < size; ++i) {
            for (std::size_t j = 0; j < rValues.size2(); ++j) rValues(i, j) /= A(i, i);
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

Parameters CrackFrontUtility::GetDefaultParameters()
{
    return Parameters(R"({
        "crack_front_part" : "PLEASE_SPECIFY",
        "crack_lips_part"  : "PLEASE_SPECIFY",
        "ring_radii"       : [],
        "crack_normal"     : [],
        "symmetry"         : false,
        "smoothing"        : {"type" : "legendre", "degree" : 5, "number_of_points" : 0},
        "accumulated_work" : false,
        "finite_strain"    : false,
        "initial_strain_inner_radius" : 0.0
    })");
}

/***********************************************************************************/
/***********************************************************************************/

CrackFrontUtility::CrackFrontUtility(
    ModelPart& rModelPart,
    Parameters ThisParameters)
    : mrModelPart(rModelPart),
      mrFrontModelPart(rModelPart.GetModel().GetModelPart(ThisParameters["crack_front_part"].GetString()))
{
    KRATOS_TRY

    ThisParameters.RecursivelyValidateAndAssignDefaults(GetDefaultParameters());
    KRATOS_ERROR_IF(rModelPart.IsDistributed()) << "CrackFrontUtility does not work in MPI." << std::endl;
    mpLipsModelPart = &rModelPart.GetModel().GetModelPart(ThisParameters["crack_lips_part"].GetString());
    mSymmetry = ThisParameters["symmetry"].GetBool();
    mAccumulatedWork = ThisParameters["accumulated_work"].GetBool();
    mFiniteStrain = ThisParameters["finite_strain"].GetBool();
    mInitialStrainRadius = ThisParameters["initial_strain_inner_radius"].GetDouble();
    KRATOS_ERROR_IF(mFiniteStrain && !mAccumulatedWork) << "With \"finite_strain\", \"accumulated_work\" must be true." << std::endl;
    mSmoothingType = ThisParameters["smoothing"]["type"].GetString();
    KRATOS_ERROR_IF_NOT(mSmoothingType == "legendre" || mSmoothingType == "linear") << "The smoothing must be \"legendre\" or \"linear\", and not \"" << mSmoothingType << "\"." << std::endl;
    mSmoothingDegree = ThisParameters["smoothing"]["degree"].GetInt();
    mSmoothingPoints = ThisParameters["smoothing"]["number_of_points"].GetInt();

    const Parameters radii = ThisParameters["ring_radii"];
    KRATOS_ERROR_IF_NOT(radii.size() > 0) << "\"ring_radii\" is empty." << std::endl;
    if (radii[0].IsArray()) {
        for (const auto& r_ring : radii) mRings.push_back({r_ring[0].GetDouble(), r_ring[1].GetDouble()});
    } else {
        KRATOS_ERROR_IF_NOT(radii.size() == 2) << "\"ring_radii\" must have the inner and the outer radii." << std::endl;
        mRings.push_back({radii[0].GetDouble(), radii[1].GetDouble()});
    }
    for (const auto& r_ring : mRings) {
        KRATOS_ERROR_IF_NOT(r_ring[0] >= 0.0 && r_ring[1] > r_ring[0]) << "The outer radius of a ring must be larger than the inner one." << std::endl;
        mMaximumRadius = std::max(mMaximumRadius, r_ring[1]);
    }

    // The dimension is the one of the elements
    KRATOS_ERROR_IF(rModelPart.NumberOfElements() == 0) << "The model part " << rModelPart.FullName() << " does not have elements." << std::endl;
    mDimension = rModelPart.ElementsBegin()->GetGeometry().LocalSpaceDimension();

    SortFrontNodes();
    CalculateLocalBases(ThisParameters);
    SelectElements();
    ReadMaterial();
    FindEndFaces();

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void CrackFrontUtility::SortFrontNodes()
{
    KRATOS_ERROR_IF(mrFrontModelPart.NumberOfNodes() == 0) << "The front of the crack does not have nodes." << std::endl;
    if (mDimension == 2) {
        KRATOS_ERROR_IF(mrFrontModelPart.NumberOfNodes() != 1) << "In 2D the front of the crack must have only one node." << std::endl;
        mNodeIds.push_back(mrFrontModelPart.NodesBegin()->Id());
        mIsCorner.push_back(true);
        return;
    }

    // Edges of the front: the two ends and the node in the middle, or zero
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> edges;
    const auto add_edge = [&](const Geometry<Node>& rEdge) {
        for (const auto& r_node : rEdge) if (!mrFrontModelPart.HasNode(r_node.Id())) return;
        edges[std::minmax(rEdge[0].Id(), rEdge[1].Id())] = rEdge.size() > 2 ? rEdge[2].Id() : 0;
    };
    bool has_lines = false;
    for (const auto& r_condition : mrFrontModelPart.Conditions()) {
        if (r_condition.GetGeometry().LocalSpaceDimension() != 1) continue;
        add_edge(r_condition.GetGeometry());
        has_lines = true;
    }
    if (!has_lines) {
        for (const auto& r_element : mrModelPart.Elements()) {
            const auto& r_geometry = r_element.GetGeometry();
            const auto number = std::count_if(r_geometry.begin(), r_geometry.end(), [&](const auto& rNode) { return mrFrontModelPart.HasNode(rNode.Id()); });
            if (number < 2) continue;
            const auto element_edges = r_geometry.GenerateEdges();
            for (const auto& r_edge : element_edges) add_edge(r_edge);
        }
    }

    std::map<std::size_t, std::vector<std::size_t>> neighbours;
    for (const auto& r_edge : edges) {
        neighbours[r_edge.first.first].push_back(r_edge.first.second);
        neighbours[r_edge.first.second].push_back(r_edge.first.first);
    }
    KRATOS_ERROR_IF(neighbours.empty()) << "The nodes of the front are not joined by edges of the elements." << std::endl;
    std::vector<std::size_t> ends;
    for (const auto& r_node : neighbours) {
        KRATOS_ERROR_IF(r_node.second.size() > 2) << "More than two edges of the front start in the node " << r_node.first << ". Each front needs its own model part, or lines as conditions." << std::endl;
        if (r_node.second.size() == 1) ends.push_back(r_node.first);
    }
    KRATOS_ERROR_IF(ends.size() > 2) << "The front of the crack has more than one part." << std::endl;
    mIsClosed = ends.empty();

    std::size_t previous = 0, current = mIsClosed ? neighbours.begin()->first : std::min(ends[0], ends[1]);
    const std::size_t first = current;
    std::size_t number_of_corners = 1;
    mNodeIds.push_back(current);
    mIsCorner.push_back(true);
    while (true) {
        const auto& r_neighbours = neighbours[current];
        std::size_t next = 0;
        for (const std::size_t candidate : r_neighbours) if (candidate != previous) { next = candidate; break; }
        if (next == 0) break;
        const std::size_t middle = edges[std::minmax(current, next)];
        if (middle != 0) {
            mNodeIds.push_back(middle);
            mIsCorner.push_back(false);
        }
        if (next == first) break;
        mNodeIds.push_back(next);
        mIsCorner.push_back(true);
        ++number_of_corners;
        previous = current;
        current = next;
    }
    KRATOS_ERROR_IF(number_of_corners != neighbours.size()) << "The front of the crack has more than one part." << std::endl;
    KRATOS_ERROR_IF(mNodeIds.size() != mrFrontModelPart.NumberOfNodes()) << "The front has " << mrFrontModelPart.NumberOfNodes() << " nodes, but only " << mNodeIds.size()
        << " are joined by edges." << std::endl;
}

/***********************************************************************************/
/***********************************************************************************/

void CrackFrontUtility::CalculateLocalBases(Parameters ThisParameters)
{
    Array3 given_normal = ZeroVector(3);
    const bool has_normal = ThisParameters["crack_normal"].size() > 0;
    if (has_normal) {
        KRATOS_ERROR_IF_NOT(ThisParameters["crack_normal"].size() == 3) << "\"crack_normal\" must have three components." << std::endl;
        for (std::size_t i = 0; i < 3; ++i) given_normal[i] = ThisParameters["crack_normal"][i].GetDouble();
        given_normal = CrackUnitVector(given_normal);
    }

    const auto create_front = [&]() {
        const std::size_t size = mNodeIds.size();
        mFront.assign(size, FrontPoint());
        mLength = 0.0;
        for (std::size_t i = 0; i < size; ++i) {
            mFront[i].Coordinates = mrFrontModelPart.GetNode(mNodeIds[i]).GetInitialPosition().Coordinates();
            if (i > 0) mLength += norm_2(mFront[i].Coordinates - mFront[i - 1].Coordinates);
            mFront[i].Abscissa = mLength;
        }
        if (mIsClosed) mLength += norm_2(mFront[0].Coordinates - mFront[size - 1].Coordinates);

        // Tangent of the parabola that goes through three nodes. It is exact in the nodes of a circle with the same distance between them
        for (std::size_t i = 0; i < size; ++i) {
            if (mDimension == 2) {
                mFront[i].Tangent[2] = 1.0;
            } else if (size == 2) {
                mFront[i].Tangent = CrackUnitVector(mFront[1].Coordinates - mFront[0].Coordinates);
            } else {
                const std::size_t center = mIsClosed ? i : std::clamp<std::size_t>(i, 1, size - 2);
                const Array3 before = mFront[center].Coordinates - mFront[(center + size - 1) % size].Coordinates;
                const Array3 after = mFront[(center + 1) % size].Coordinates - mFront[center].Coordinates;
                const double h1 = norm_2(before), h2 = norm_2(after);
                // Position with respect to the node in the center
                const double x = i == center ? 0.0 : (i < center ? -h1 : h2);
                const Array3 second = (after / h2 - before / h1) / (h1 + h2);
                mFront[i].Tangent = CrackUnitVector(before / h1 + (2.0 * x + h1) * second);
            }
        }
    };
    create_front();

    std::vector<Array3> lips;
    for (const auto& r_node : mpLipsModelPart->Nodes()) {
        if (!mrFrontModelPart.HasNode(r_node.Id())) lips.push_back(r_node.GetInitialPosition().Coordinates());
    }
    KRATOS_ERROR_IF(lips.empty()) << "The lips of the crack do not have nodes out of the front." << std::endl;

    for (std::size_t pass = 0; pass < 2; ++pass) {
        bool reverse = false;
        for (std::size_t i = 0; i < mFront.size(); ++i) {
            FrontPoint& r_point = mFront[i];

            // Vectors from the nodes of the lips to the front, without the component in its direction
            double radius = mMaximumRadius;
            double closest = std::numeric_limits<double>::max();
            for (const auto& r_coordinates : lips) closest = std::min(closest, norm_2(r_coordinates - r_point.Coordinates));
            radius = std::max(radius, 1.5 * closest);
            std::vector<Array3> vectors;
            Array3 sum = ZeroVector(3);
            for (const auto& r_coordinates : lips) {
                Array3 vector = r_point.Coordinates - r_coordinates;
                if (norm_2(vector) > radius) continue;
                vector -= inner_prod(vector, r_point.Tangent) * r_point.Tangent;
                vectors.push_back(vector);
                sum += vector;
            }

            if (has_normal) {
                r_point.Normal = CrackUnitVector(given_normal - inner_prod(given_normal, r_point.Tangent) * r_point.Tangent);
            } else if (mDimension == 2) {
                r_point.Normal = CrackCrossProduct(r_point.Tangent, CrackUnitVector(sum));
            } else {
                // The normal of the plane, with the tangent, that fits the vectors
                const Array3 e1 = CrackUnitVector(std::abs(r_point.Tangent[0]) < 0.9 ? CrackCrossProduct(r_point.Tangent, Array3{1.0, 0.0, 0.0}) : CrackCrossProduct(r_point.Tangent, Array3{0.0, 1.0, 0.0}));
                const Array3 e2 = CrackCrossProduct(r_point.Tangent, e1);
                double a = 0.0, b = 0.0, c = 0.0;
                for (const auto& r_vector : vectors) {
                    const double x = inner_prod(r_vector, e1), y = inner_prod(r_vector, e2);
                    a += x * x;
                    b += y * y;
                    c += x * y;
                }
                const double angle = 0.5 * std::atan2(2.0 * c, a - b) + 0.5 * Globals::Pi; // The perpendicular to the direction with the largest value
                r_point.Normal = std::cos(angle) * e1 + std::sin(angle) * e2;
                const auto largest = std::max_element(r_point.Normal.begin(), r_point.Normal.end(), [](const double A, const double B) { return std::abs(A) < std::abs(B) - 1.0e-9; });
                if (i == 0 ? *largest < 0.0 : inner_prod(r_point.Normal, mFront[i - 1].Normal) < 0.0) r_point.Normal = -r_point.Normal;
            }
            r_point.Direction = CrackCrossProduct(r_point.Normal, r_point.Tangent);
            if (i == 0 && inner_prod(r_point.Direction, sum) < 0.0) reverse = true;
        }
        if (!reverse) break;
        if (mDimension == 2) { // With a given normal the tangent changes
            mFront[0].Tangent = -mFront[0].Tangent;
            mFront[0].Direction = -mFront[0].Direction;
            break;
        }
        std::reverse(mNodeIds.begin(), mNodeIds.end());
        std::reverse(mIsCorner.begin(), mIsCorner.end());
        create_front();
    }

    const std::size_t size = mFront.size();
    if (size < 3) return;
    for (std::size_t i = 0; i < size; ++i) {
        const std::size_t center = mIsClosed ? i : std::clamp<std::size_t>(i, 1, size - 2);
        const Array3 before = mFront[center].Coordinates - mFront[(center + size - 1) % size].Coordinates;
        const Array3 after = mFront[(center + 1) % size].Coordinates - mFront[center].Coordinates;
        const double h1 = norm_2(before), h2 = norm_2(after);
        mFront[i].Curvature = -2.0 * inner_prod(after / h2 - before / h1, mFront[i].Direction) / (h1 + h2);
    }
}

/***********************************************************************************/
/***********************************************************************************/

CrackFrontUtility::Projection CrackFrontUtility::Project(const Array3& rPoint) const
{
    Projection result;
    if (mFront.size() == 1) {
        result.Point = mFront[0];
        Array3 vector = rPoint - mFront[0].Coordinates;
        vector[2] = 0.0;
        result.Distance = norm_2(vector);
        return result;
    }

    const std::size_t size = mFront.size();
    double minimum = std::numeric_limits<double>::max(), coordinate = 0.0;
    std::size_t segment = 0;
    for (std::size_t i = 0; i < (mIsClosed ? size : size - 1); ++i) {
        const Array3& r_start = mFront[i].Coordinates;
        const Array3 direction = mFront[(i + 1) % size].Coordinates - r_start;
        const double x = std::clamp(inner_prod(rPoint - r_start, direction) / inner_prod(direction, direction), 0.0, 1.0);
        const double distance = norm_2(rPoint - r_start - x * direction);
        if (distance < minimum) {
            minimum = distance;
            segment = i;
            coordinate = x;
        }
    }
    const FrontPoint& r_first = mFront[segment];
    const FrontPoint& r_second = mFront[(segment + 1) % size];
    const double length = norm_2(r_second.Coordinates - r_first.Coordinates);
    result.Point.Abscissa = r_first.Abscissa + coordinate * length;
    result.Point.Curvature = (1.0 - coordinate) * r_first.Curvature + coordinate * r_second.Curvature;

    // The position in a cubic curve with the tangents of the nodes, which represents better the curved fronts
    const double x = coordinate, x2 = x * x, x3 = x2 * x;
    result.Point.Coordinates = (2.0 * x3 - 3.0 * x2 + 1.0) * r_first.Coordinates + (3.0 * x2 - 2.0 * x3) * r_second.Coordinates
        + length * ((x3 - 2.0 * x2 + x) * r_first.Tangent + (x3 - x2) * r_second.Tangent);
    result.Point.Tangent = CrackUnitVector((1.0 - x) * r_first.Tangent + x * r_second.Tangent);
    Array3 normal = (1.0 - x) * r_first.Normal + x * r_second.Normal;
    normal -= inner_prod(normal, result.Point.Tangent) * result.Point.Tangent;
    result.Point.Normal = CrackUnitVector(normal);
    result.Point.Direction = CrackCrossProduct(result.Point.Normal, result.Point.Tangent);
    result.Distance = norm_2(rPoint - result.Point.Coordinates);
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

void CrackFrontUtility::SelectElements()
{
    std::vector<Node*> nodes;
    nodes.reserve(mrModelPart.NumberOfNodes());
    for (auto& r_node : mrModelPart.Nodes()) nodes.push_back(&r_node);
    std::vector<Projection> projections(nodes.size());
    IndexPartition<std::size_t>(nodes.size()).for_each([&](const std::size_t i) {
        projections[i] = Project(nodes[i]->GetInitialPosition().Coordinates());
    });
    std::set<std::size_t> near_nodes;
    for (std::size_t i = 0; i < nodes.size(); ++i) if (projections[i].Distance < mMaximumRadius) near_nodes.insert(nodes[i]->Id());

    std::set<std::size_t> element_nodes;
    for (auto& r_element : mrModelPart.Elements()) {
        const auto& r_geometry = r_element.GetGeometry();
        if (!r_element.IsActive() || r_geometry.LocalSpaceDimension() != mDimension) continue;
        if (std::none_of(r_geometry.begin(), r_geometry.end(), [&](const auto& rNode) { return near_nodes.count(rNode.Id()) > 0; })) continue;
        mElements.push_back(&r_element);
        for (const auto& r_node : r_geometry) element_nodes.insert(r_node.Id());
    }
    KRATOS_ERROR_IF(mElements.empty()) << "There are not elements in the ring." << std::endl;
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        if (element_nodes.count(nodes[i]->Id()) == 0) continue;
        mNodeIndices[nodes[i]->Id()] = mNodes.size();
        mNodes.push_back(nodes[i]);
        mProjections.push_back(projections[i]);
    }
    mHistory.resize(mElements.size());
}

/***********************************************************************************/
/***********************************************************************************/

void CrackFrontUtility::ReadMaterial()
{
    // The one of an element with a node of the front
    Element* p_element = nullptr;
    for (auto* p_candidate : mElements) {
        const auto& r_geometry = p_candidate->GetGeometry();
        if (std::any_of(r_geometry.begin(), r_geometry.end(), [&](const auto& rNode) { return rNode.Id() == mNodeIds[0]; })) {
            p_element = p_candidate;
            break;
        }
    }
    KRATOS_ERROR_IF_NOT(p_element) << "The elements of " << mrModelPart.FullName() << " do not have the first node of the front." << std::endl;
    const Properties& r_properties = p_element->GetProperties();
    if (mDimension == 2) {
        if (r_properties.Has(THICKNESS)) mThickness = r_properties[THICKNESS];
        if (r_properties.Has(CONSTITUTIVE_LAW)) {
            ConstitutiveLaw::Features features;
            r_properties[CONSTITUTIVE_LAW]->GetLawFeatures(features);
            mIsPlaneStress = features.mOptions.Is(ConstitutiveLaw::PLANE_STRESS_LAW);
        }
        // The laws with four components are also used in plane strain, so the volume of the element is what says if it is axisymmetric
        std::vector<PointGeometry> geometry;
        CalculateGeometry(p_element->GetGeometry(), p_element->GetIntegrationMethod(), false, geometry);
        const auto weights = ElementResultsUtilities::CalculateWeights(*p_element, mrModelPart.GetProcessInfo());
        double plane_error = 0.0, axisymmetric_error = 0.0;
        for (std::size_t g = 0; g < std::min(weights.size(), geometry.size()); ++g) {
            plane_error += std::abs(weights[g] - mThickness * geometry[g].Weight);
            axisymmetric_error += std::abs(weights[g] - 2.0 * Globals::Pi * geometry[g].Coordinates[0] * geometry[g].Weight);
        }
        mIsAxisymmetric = axisymmetric_error < plane_error;
        if (mIsAxisymmetric) mThickness = 1.0;
    }
    mHasElasticConstants = r_properties.Has(YOUNG_MODULUS) && r_properties.Has(POISSON_RATIO);
    if (!mHasElasticConstants) return;
    const double young_modulus = r_properties[YOUNG_MODULUS], nu = r_properties[POISSON_RATIO];
    mConstants.YoungModulus = young_modulus;
    mConstants.Expansion = r_properties.Has(THERMAL_EXPANSION_COEFFICIENT) ? r_properties[THERMAL_EXPANSION_COEFFICIENT] : 0.0;
    mConstants.ReferenceTemperature = GetCrackReferenceTemperature(*p_element);
    mConstants.PoissonRatio = nu;
    const double mu = young_modulus / (2.0 * (1.0 + nu));
    const double lambda = young_modulus * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    mConstants.ShearModulus = mu;
    mConstants.Kappa = mIsPlaneStress ? (3.0 - nu) / (1.0 + nu) : 3.0 - 4.0 * nu;
    mConstants.Lambda = mIsPlaneStress ? 2.0 * lambda * mu / (lambda + 2.0 * mu) : lambda;
}

/***********************************************************************************/
/***********************************************************************************/

void CrackFrontUtility::CalculateGeometry(
    const Geometry<Node>& rGeometry,
    const GeometryData::IntegrationMethod Method,
    const bool IsAxisymmetric,
    std::vector<PointGeometry>& rPoints)
{
    const auto& r_integration_points = rGeometry.IntegrationPoints(Method);
    const Matrix& r_N = rGeometry.ShapeFunctionsValues(Method);
    const std::size_t number_of_nodes = rGeometry.size();
    const std::size_t local_dimension = rGeometry.LocalSpaceDimension();
    rPoints.resize(r_integration_points.size());
    for (std::size_t g = 0; g < r_integration_points.size(); ++g) {
        PointGeometry& r_point = rPoints[g];
        r_point.N = row(r_N, g);
        const Matrix& r_DN_De = rGeometry.ShapeFunctionLocalGradient(g, Method);
        Matrix jacobian = ZeroMatrix(3, local_dimension);
        r_point.Coordinates = ZeroVector(3);
        for (std::size_t a = 0; a < number_of_nodes; ++a) {
            const auto& r_coordinates = rGeometry[a].GetInitialPosition().Coordinates();
            noalias(r_point.Coordinates) += r_point.N[a] * r_coordinates;
            for (std::size_t i = 0; i < 3; ++i) {
                for (std::size_t j = 0; j < local_dimension; ++j) jacobian(i, j) += r_coordinates[i] * r_DN_De(a, j);
            }
        }
        // Gradient in the tangent space, valid for solids and surfaces
        const Matrix metric = prod(trans(jacobian), jacobian);
        Matrix inverse_metric(local_dimension, local_dimension);
        double determinant;
        MathUtils<double>::InvertMatrix(metric, inverse_metric, determinant, -1.0);
        r_point.DN_DX = prod(r_DN_De, Matrix(prod(inverse_metric, trans(jacobian))));
        r_point.Weight = r_integration_points[g].Weight() * std::sqrt(determinant);
        if (IsAxisymmetric) r_point.Weight *= 2.0 * Globals::Pi * r_point.Coordinates[0];
    }
}

/***********************************************************************************/
/***********************************************************************************/

void CrackFrontUtility::CalculateStates(
    Element& rElement,
    const std::vector<PointGeometry>& rGeometry,
    std::vector<PointState>& rStates) const
{
    const auto& r_geometry = rElement.GetGeometry();
    std::vector<Vector> stresses;
    rElement.CalculateOnIntegrationPoints(mFiniteStrain ? PK2_STRESS_VECTOR : CAUCHY_STRESS_VECTOR, stresses, mrModelPart.GetProcessInfo());
    KRATOS_ERROR_IF(stresses.size() != rGeometry.size()) << "The element " << rElement.Id() << " gives " << stresses.size() << " stresses, and it has " << rGeometry.size()
        << " integration points." << std::endl;

    rStates.assign(rGeometry.size(), PointState());
    const Properties& r_properties = rElement.GetProperties();
    const bool has_temperature = r_geometry[0].SolutionStepsDataHas(TEMPERATURE);
    for (std::size_t g = 0; g < rGeometry.size(); ++g) {
        PointState& r_state = rStates[g];
        const PointGeometry& r_point = rGeometry[g];
        for (std::size_t a = 0; a < r_geometry.size(); ++a) {
            const auto& r_displacement = r_geometry[a].FastGetSolutionStepValue(DISPLACEMENT);
            for (std::size_t i = 0; i < 3; ++i) {
                for (std::size_t j = 0; j < 3; ++j) r_state.Gradient(i, j) += r_displacement[i] * r_point.DN_DX(a, j);
            }
            if (mIsAxisymmetric) r_state.Gradient(2, 2) += r_point.N[a] * r_displacement[0] / r_point.Coordinates[0];
            if (has_temperature) r_state.Temperature += r_point.N[a] * r_geometry[a].FastGetSolutionStepValue(TEMPERATURE);
        }

        const Vector& r_stress = stresses[g];
        const std::size_t size = r_stress.size();
        KRATOS_ERROR_IF_NOT(size == 3 || size == 4 || size == 6) << "The element " << rElement.Id() << " is not a solid." << std::endl;
        auto& r_tensor = r_state.Stress;
        r_tensor(0, 0) = r_stress[0];
        r_tensor(1, 1) = r_stress[1];
        if (size > 3) {
            r_tensor(2, 2) = r_stress[2];
        } else if (!mIsPlaneStress && mHasElasticConstants) { // It only works with the thermal strain. The elastic stress is used
            r_tensor(2, 2) = mConstants.PoissonRatio * (r_stress[0] + r_stress[1]);
            if (has_temperature && r_properties.Has(THERMAL_EXPANSION_COEFFICIENT)) {
                r_tensor(2, 2) -= mConstants.YoungModulus * r_properties[THERMAL_EXPANSION_COEFFICIENT] * (r_state.Temperature - GetCrackReferenceTemperature(rElement));
            }
        }
        r_tensor(0, 1) = r_tensor(1, 0) = r_stress[size == 3 ? 2 : 3];
        if (size == 6) {
            r_tensor(1, 2) = r_tensor(2, 1) = r_stress[4];
            r_tensor(0, 2) = r_tensor(2, 0) = r_stress[5];
        }
        const double mean = (r_tensor(0, 0) + r_tensor(1, 1) + r_tensor(2, 2)) / 3.0;
        noalias(r_state.Deviator) = r_tensor - mean * IdentityMatrix(3);
        if (mFiniteStrain) {
            const Matrix3 deformation = r_state.Gradient + IdentityMatrix(3);
            r_tensor = Matrix3(prod(deformation, r_tensor));
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

void CrackFrontUtility::Update()
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(mAccumulatedWork) << "\"accumulated_work\" is false." << std::endl;
    const auto sums = IndexPartition<std::size_t>(mElements.size()).for_each<CombinedReduction<SumReduction<double>, SumReduction<double>>>([&](const std::size_t e) {
        Element& r_element = *mElements[e];
        std::vector<PointGeometry> geometry;
        std::vector<PointState> states;
        CalculateGeometry(r_element.GetGeometry(), r_element.GetIntegrationMethod(), mIsAxisymmetric, geometry);
        CalculateStates(r_element, geometry, states);
        const Properties& r_properties = r_element.GetProperties();
        const double expansion = r_properties.Has(THERMAL_EXPANSION_COEFFICIENT) ? r_properties[THERMAL_EXPANSION_COEFFICIENT] : 0.0;
        auto& r_history = mHistory[e];
        double change = 0.0, scale = 0.0;
        // Only where theta changes
        const auto is_in_ring = [&](const Array3& rPoint) {
            const double distance = Project(rPoint).Distance;
            return std::any_of(mRings.begin(), mRings.end(), [&](const auto& rRing) { return distance >= rRing[0] && distance <= rRing[1]; });
        };
        if (r_history.empty()) {
            r_history.resize(states.size());
            for (auto& r_state : r_history) r_state.Temperature = GetCrackReferenceTemperature(r_element);
        }
        for (std::size_t g = 0; g < states.size(); ++g) {
            const PointState& r_old = r_history[g];
            PointState& r_new = states[g];
            r_new.Work = r_old.Work;
            const double thermal_increment = expansion * (r_new.Temperature - r_old.Temperature);
            double product = 0.0, norm = 0.0, increment_norm = 0.0;
            for (std::size_t i = 0; i < 3; ++i) {
                for (std::size_t j = 0; j < 3; ++j) {
                    const double strain_increment = r_new.Gradient(i, j) - r_old.Gradient(i, j) - (i == j ? thermal_increment : 0.0);
                    r_new.Work += 0.5 * (r_new.Stress(i, j) + r_old.Stress(i, j)) * strain_increment;
                    const double increment = r_new.Deviator(i, j) - r_old.Deviator(i, j);
                    product += r_old.Deviator(i, j) * increment;
                    norm += std::pow(r_old.Deviator(i, j), 2);
                    increment_norm += std::pow(increment, 2);
                }
            }
            if (is_in_ring(geometry[g].Coordinates)) {
                const double norms = geometry[g].Weight * std::sqrt(norm * increment_norm);
                change += norms - geometry[g].Weight * product;
                scale += norms;
            }
        }
        r_history = states;
        return std::make_tuple(change, scale);
    });
    if (std::get<1>(sums) > 0.0) mNonProportionality = std::max(mNonProportionality, std::get<0>(sums) / std::get<1>(sums));

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void CrackFrontUtility::SetInitialState()
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mFiniteStrain) << "The initial state is only for small strains." << std::endl;
    KRATOS_ERROR_IF_NOT(mHasElasticConstants) << "YOUNG_MODULUS and POISSON_RATIO are needed for the initial state." << std::endl;
    mInitialStrains.assign(mElements.size(), {});
    std::vector<Matrix3> nodal_strains(mNodes.size(), ZeroMatrix(3, 3));
    std::vector<double> number_of_elements(mNodes.size(), 0.0);
    IndexPartition<std::size_t>(mElements.size()).for_each([&](const std::size_t e) {
        Element& r_element = *mElements[e];
        const auto& r_geometry = r_element.GetGeometry();
        std::vector<PointGeometry> geometry;
        std::vector<PointState> states;
        CalculateGeometry(r_geometry, r_element.GetIntegrationMethod(), mIsAxisymmetric, geometry);
        CalculateStates(r_element, geometry, states);
        const double young_modulus = r_element.GetProperties()[YOUNG_MODULUS], nu = r_element.GetProperties()[POISSON_RATIO];
        auto& r_strains = mInitialStrains[e];
        r_strains.resize(states.size());
        for (std::size_t g = 0; g < states.size(); ++g) {
            auto& r_state = states[g];
            const double trace = r_state.Stress(0, 0) + r_state.Stress(1, 1) + r_state.Stress(2, 2);
            const Matrix3 elastic_strain = (1.0 + nu) / young_modulus * r_state.Stress - nu / young_modulus * trace * IdentityMatrix(3);
            noalias(r_strains[g]) = 0.5 * (r_state.Gradient + trans(r_state.Gradient)) - elastic_strain;
            r_state.Work = 0.0;
            for (std::size_t i = 0; i < 3; ++i) for (std::size_t j = 0; j < 3; ++j) r_state.Work += 0.5 * r_state.Stress(i, j) * elastic_strain(i, j);
        }

        // Linear function that fits the values of the integration points, or the mean if there are few of them
        const std::size_t number_of_points = states.size();
        const std::size_t size = number_of_points > mDimension ? mDimension + 1 : 1;
        Array3 center = ZeroVector(3);
        for (const auto& r_point : geometry) noalias(center) += r_point.Coordinates / static_cast<double>(number_of_points);
        const double length = norm_2(r_geometry[0].GetInitialPosition().Coordinates() - center);
        const auto get_function = [&](const Array3& rPoint, const std::size_t Index) { return Index == 0 ? 1.0 : (rPoint[Index - 1] - center[Index - 1]) / length; };
        Matrix mass = ZeroMatrix(size, size), coefficients = ZeroMatrix(size, 9);
        for (std::size_t g = 0; g < number_of_points; ++g) {
            for (std::size_t i = 0; i < size; ++i) {
                const double function = get_function(geometry[g].Coordinates, i);
                for (std::size_t j = 0; j < size; ++j) mass(i, j) += function * get_function(geometry[g].Coordinates, j);
                for (std::size_t k = 0; k < 9; ++k) coefficients(i, k) += function * r_strains[g](k / 3, k % 3);
            }
        }
        SolveCrackSystem(mass, coefficients);
        for (const auto& r_node : r_geometry) {
            const std::size_t index = mNodeIndices.at(r_node.Id());
            for (std::size_t k = 0; k < 9; ++k) {
                double value = 0.0;
                for (std::size_t i = 0; i < size; ++i) value += coefficients(i, k) * get_function(r_node.GetInitialPosition().Coordinates(), i);
                AtomicAdd(nodal_strains[index](k / 3, k % 3), value);
            }
            AtomicAdd(number_of_elements[index], 1.0);
        }
        mHistory[e] = states;
    });
    for (std::size_t i = 0; i < mNodes.size(); ++i) nodal_strains[i] /= number_of_elements[i];
    mNodalInitialStrains = nodal_strains;
    mInitialTemperatures.assign(mNodes.size(), 0.0);
    if (mNodes[0]->SolutionStepsDataHas(TEMPERATURE)) {
        for (std::size_t i = 0; i < mNodes.size(); ++i) mInitialTemperatures[i] = mNodes[i]->FastGetSolutionStepValue(TEMPERATURE);
    }
    mNonProportionality = 0.0;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void CrackFrontUtility::CalculateAsymptoticSolution(
    const std::size_t Mode,
    const Projection& rProjection,
    const Array3& rPoint,
    const double Side,
    Array3& rDisplacement,
    Matrix3& rGradient) const
{
    const FrontPoint& r_front = rProjection.Point;
    const Array3 vector = rPoint - r_front.Coordinates;
    const double x = inner_prod(vector, r_front.Direction);
    const double y = Side == 0.0 ? inner_prod(vector, r_front.Normal) : Side * 1.0e-12 * norm_2(vector);
    const double r = std::hypot(x, y);
    const double angle = std::atan2(y, x);
    const double kappa = mConstants.Kappa, mu = mConstants.ShearModulus;
    const double cosine = std::cos(angle), sine = std::sin(angle);

    // Displacement in the local axes, and its derivatives with respect to r and to the angle
    Array3 u = ZeroVector(3), u_r = ZeroVector(3), u_angle = ZeroVector(3);
    if (Mode < 3) {
        const double c = std::sqrt(r / (2.0 * Globals::Pi)) / (2.0 * mu);
        const double half_cosine = std::cos(0.5 * angle), half_sine = std::sin(0.5 * angle);
        if (Mode == 0) {
            u[0] = c * half_cosine * (kappa - cosine);
            u[1] = c * half_sine * (kappa - cosine);
            u_angle[0] = c * (-0.5 * half_sine * (kappa - cosine) + half_cosine * sine);
            u_angle[1] = c * (0.5 * half_cosine * (kappa - cosine) + half_sine * sine);
        } else if (Mode == 1) {
            u[0] = c * half_sine * (kappa + 2.0 + cosine);
            u[1] = -c * half_cosine * (kappa - 2.0 + cosine);
            u_angle[0] = c * (0.5 * half_cosine * (kappa + 2.0 + cosine) - half_sine * sine);
            u_angle[1] = c * (0.5 * half_sine * (kappa - 2.0 + cosine) + half_cosine * sine);
        } else {
            u[2] = 4.0 * c * half_sine;
            u_angle[2] = 2.0 * c * half_cosine;
        }
        u_r = 0.5 * u / r;
    } else {
        // Unit force in the front, in the direction b
        const double c = 1.0 / (8.0 * Globals::Pi * mu);
        u[0] = -c * ((kappa + 1.0) * std::log(r / mMaximumRadius) + 2.0 * sine * sine);
        u[1] = -c * ((kappa - 1.0) * angle - 2.0 * sine * cosine);
        u_r[0] = -c * (kappa + 1.0) / r;
        u_angle[0] = -4.0 * c * sine * cosine;
        u_angle[1] = -c * (kappa - 1.0 - 2.0 * (cosine * cosine - sine * sine));
    }

    const std::array<const Array3*, 3> basis{&r_front.Direction, &r_front.Normal, &r_front.Tangent};
    noalias(rDisplacement) = ZeroVector(3);
    noalias(rGradient) = ZeroMatrix(3, 3);
    for (std::size_t k = 0; k < 3; ++k) {
        const double derivative_x = cosine * u_r[k] - sine * u_angle[k] / r;
        const double derivative_y = sine * u_r[k] + cosine * u_angle[k] / r;
        noalias(rDisplacement) += u[k] * (*basis[k]);
        noalias(rGradient) += outer_prod(*basis[k], derivative_x * r_front.Direction + derivative_y * r_front.Normal);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void CrackFrontUtility::CalculateAuxiliaryFields(
    const std::size_t Mode,
    const Array3& rPoint,
    const double Side,
    AuxiliaryFields& rFields) const
{
    const Projection projection = Project(rPoint);
    const double lambda = mConstants.Lambda, mu = mConstants.ShearModulus;
    CalculateAsymptoticSolution(Mode, projection, rPoint, Side, rFields.Displacement, rFields.StraightGradient);
    const Matrix3& r_gradient = rFields.StraightGradient;
    noalias(rFields.Stress) = mu * (r_gradient + trans(r_gradient)) + lambda * (r_gradient(0, 0) + r_gradient(1, 1) + r_gradient(2, 2)) * IdentityMatrix(3);
    if (mIsPlaneStress) rFields.Stress(2, 2) = 0.0;

    if (mIsAxisymmetric) {
        rFields.Radial = Array3{1.0, 0.0, 0.0};
        rFields.Hoop = Array3{0.0, 0.0, 1.0};
        rFields.Curvature = 1.0 / rPoint[0];
    } else {
        const FrontPoint& r_front = projection.Point;
        rFields.Radial = r_front.Direction;
        rFields.Hoop = r_front.Tangent;
        rFields.Curvature = r_front.Curvature / std::max(0.1, 1.0 + r_front.Curvature * inner_prod(rPoint - r_front.Coordinates, r_front.Direction));
    }

    // In a curved front the gradient has more terms, and the stress is not in equilibrium
    const Array3 &r_radial = rFields.Radial, &r_hoop = rFields.Hoop;
    const Array3 radial_stress = prod(rFields.Stress, r_radial);
    const double hoop_stress = inner_prod(r_hoop, Array3(prod(rFields.Stress, r_hoop)));
    noalias(rFields.StressDivergence) = rFields.Curvature * (radial_stress - hoop_stress * r_radial + inner_prod(radial_stress, r_hoop) * r_hoop);
    noalias(rFields.Gradient) = r_gradient
        + rFields.Curvature * (inner_prod(rFields.Displacement, r_radial) * outer_prod(r_hoop, r_hoop) - inner_prod(rFields.Displacement, r_hoop) * outer_prod(r_radial, r_hoop));
}

/***********************************************************************************/
/***********************************************************************************/

void CrackFrontUtility::FindEndFaces()
{
    if (mFront.size() < 2 || mIsClosed) return;
    std::map<std::vector<std::size_t>, std::vector<EndFace>> faces;
    for (std::size_t e = 0; e < mElements.size(); ++e) {
        auto& r_geometry = mElements[e]->GetGeometry();
        Matrix local_coordinates;
        r_geometry.PointsLocalCoordinates(local_coordinates);
        auto element_faces = r_geometry.GenerateFaces();
        for (std::size_t f = 0; f < element_faces.size(); ++f) {
            const auto p_face = element_faces(f);
            EndFace face{e, p_face, ZeroMatrix(p_face->size(), 3), ZeroVector(3)};
            std::vector<std::size_t> ids;
            Array3 center = ZeroVector(3), element_center = ZeroVector(3);
            for (std::size_t i = 0; i < p_face->size(); ++i) {
                ids.push_back((*p_face)[i].Id());
                noalias(center) += (*p_face)[i].GetInitialPosition().Coordinates() / static_cast<double>(p_face->size());
                for (std::size_t a = 0; a < r_geometry.size(); ++a) if (r_geometry[a].Id() == ids.back()) row(face.LocalCoordinates, i) = row(local_coordinates, a);
            }
            for (const auto& r_node : r_geometry) noalias(element_center) += r_node.GetInitialPosition().Coordinates() / static_cast<double>(r_geometry.size());
            const Array3& r_origin = (*p_face)[0].GetInitialPosition().Coordinates();
            face.Normal = CrackUnitVector(CrackCrossProduct((*p_face)[1].GetInitialPosition().Coordinates() - r_origin, (*p_face)[2].GetInitialPosition().Coordinates() - r_origin));
            if (inner_prod(face.Normal, center - element_center) < 0.0) face.Normal = -face.Normal;
            std::sort(ids.begin(), ids.end());
            faces[ids].push_back(face);
        }
    }
    for (const auto& r_face : faces) {
        if (r_face.second.size() != 1) continue;
        const EndFace& r_end = r_face.second[0];
        Array3 center = ZeroVector(3);
        for (const auto& r_node : *r_end.pGeometry) noalias(center) += r_node.GetInitialPosition().Coordinates() / static_cast<double>(r_end.pGeometry->size());
        if (std::abs(inner_prod(r_end.Normal, Project(center).Point.Tangent)) > 0.5) mEndFaces.push_back(r_end);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void CrackFrontUtility::AddEndFace(
    const EndFace& rFace,
    std::vector<NodalIntegralsType>& rIntegrals) const
{
    const Element& r_element = *mElements[rFace.ElementIndex];
    const auto& r_geometry = r_element.GetGeometry();
    const std::size_t number_of_nodes = r_geometry.size();
    const bool has_temperature = r_geometry[0].SolutionStepsDataHas(TEMPERATURE);
    const double reference_temperature = HasInitialState() ? 0.0 : GetCrackReferenceTemperature(r_element);
    std::vector<PointGeometry> geometry;
    CalculateGeometry(*rFace.pGeometry, GeometryData::IntegrationMethod::GI_GAUSS_3, false, geometry);

    // Without fixed displacements there is no traction, and the one of the elements has an error
    const std::array<const Variable<double>*, 3> components{&DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z};
    std::array<bool, 3> is_fixed;
    for (std::size_t i = 0; i < 3; ++i) {
        is_fixed[i] = std::any_of(rFace.pGeometry->begin(), rFace.pGeometry->end(), [&](const auto& rNode) { return rNode.IsFixed(*components[i]); });
    }

    Vector N;
    Matrix DN_De;
    for (const auto& r_point : geometry) {
        Array3 local_coordinates = prod(trans(rFace.LocalCoordinates), r_point.N);
        r_geometry.ShapeFunctionsValues(N, local_coordinates);
        r_geometry.ShapeFunctionsLocalGradients(DN_De, local_coordinates);
        Matrix3 jacobian = ZeroMatrix(3, 3), inverse, local_gradient = ZeroMatrix(3, 3), initial_strain = ZeroMatrix(3, 3);
        double determinant, temperature = 0.0;
        for (std::size_t a = 0; a < number_of_nodes; ++a) {
            noalias(jacobian) += outer_prod(r_geometry[a].GetInitialPosition().Coordinates(), row(DN_De, a));
            noalias(local_gradient) += outer_prod(r_geometry[a].FastGetSolutionStepValue(DISPLACEMENT), row(DN_De, a));
            if (has_temperature) temperature += N[a] * r_geometry[a].FastGetSolutionStepValue(TEMPERATURE);
            if (HasInitialState()) {
                const std::size_t index = mNodeIndices.at(r_geometry[a].Id());
                noalias(initial_strain) += N[a] * mNodalInitialStrains[index];
                temperature -= N[a] * mInitialTemperatures[index];
            }
        }
        MathUtils<double>::InvertMatrix(jacobian, inverse, determinant, -1.0);
        const Matrix3 gradient = prod(local_gradient, inverse);
        const double thermal_strain = has_temperature ? mConstants.Expansion * (temperature - reference_temperature) : 0.0;
        const Matrix3 strain = 0.5 * (gradient + trans(gradient)) - initial_strain;
        const double pressure = mConstants.Lambda * (strain(0, 0) + strain(1, 1) + strain(2, 2)) - (3.0 * mConstants.Lambda + 2.0 * mConstants.ShearModulus) * thermal_strain;
        const Matrix3 stress = 2.0 * mConstants.ShearModulus * strain + pressure * IdentityMatrix(3);
        Array3 traction = prod(stress, rFace.Normal);
        for (std::size_t i = 0; i < 3; ++i) if (!is_fixed[i]) traction[i] = 0.0;
        for (std::size_t mode = 0; mode < 4; ++mode) {
            if (mSymmetry && (mode == 1 || mode == 2)) continue;
            AuxiliaryFields fields;
            CalculateAuxiliaryFields(mode, r_point.Coordinates, 0.0, fields);
            const Array3 auxiliary_traction = prod(fields.Stress, rFace.Normal);
            const Array3 work = prod(trans(fields.Gradient), traction) + prod(trans(gradient), auxiliary_traction);
            for (std::size_t a = 0; a < number_of_nodes; ++a) {
                if (std::abs(N[a]) < 1.0e-12) continue;
                const Array3 value = -r_point.Weight * N[a] * work;
                AtomicAdd(rIntegrals[mNodeIndices.at(r_geometry[a].Id())][1 + mode], value);
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

void CrackFrontUtility::AddElement(
    const std::size_t ElementIndex,
    const bool ComputeModes,
    std::vector<NodalIntegralsType>& rIntegrals) const
{
    Element& r_element = *mElements[ElementIndex];
    const auto& r_geometry = r_element.GetGeometry();
    const Properties& r_properties = r_element.GetProperties();
    std::vector<PointGeometry> geometry;
    std::vector<PointState> states;
    CalculateGeometry(r_geometry, r_element.GetIntegrationMethod(), mIsAxisymmetric, geometry);
    CalculateStates(r_element, geometry, states);

    const bool has_temperature = r_geometry[0].SolutionStepsDataHas(TEMPERATURE) && r_properties.Has(THERMAL_EXPANSION_COEFFICIENT);
    const double expansion = has_temperature ? r_properties[THERMAL_EXPANSION_COEFFICIENT] : 0.0;
    const bool has_initial_state = HasInitialState();
    const double density = r_properties.Has(DENSITY) ? r_properties[DENSITY] : 0.0;
    const bool has_body_force = density != 0.0 && r_geometry[0].SolutionStepsDataHas(VOLUME_ACCELERATION);
    const bool has_inertia = density != 0.0 && r_geometry[0].SolutionStepsDataHas(ACCELERATION);
    const std::size_t number_of_nodes = r_geometry.size();

    std::vector<NodalIntegralsType> element_integrals(number_of_nodes);
    for (auto& r_integrals : element_integrals) r_integrals.fill(ZeroVector(3));

    for (std::size_t g = 0; g < geometry.size(); ++g) {
        const PointGeometry& r_point = geometry[g];
        const PointState& r_state = states[g];

        Array3 temperature_gradient = ZeroVector(3), body_force = ZeroVector(3), displacement = ZeroVector(3), acceleration = ZeroVector(3);
        Matrix3 force_gradient = ZeroMatrix(3, 3);
        double temperature_change = has_initial_state ? 0.0 : r_state.Temperature - GetCrackReferenceTemperature(r_element);
        std::array<Matrix3, 3> initial_strain_gradient;
        initial_strain_gradient.fill(ZeroMatrix(3, 3));
        const bool has_initial_gradient = has_initial_state && Project(r_point.Coordinates).Distance >= mInitialStrainRadius;
        for (std::size_t a = 0; a < number_of_nodes; ++a) {
            const auto& r_node = r_geometry[a];
            const Array3 gradient = row(r_point.DN_DX, a);
            noalias(displacement) += r_point.N[a] * r_node.FastGetSolutionStepValue(DISPLACEMENT);
            if (has_temperature) {
                double temperature = r_node.FastGetSolutionStepValue(TEMPERATURE);
                if (has_initial_state) {
                    temperature -= mInitialTemperatures[mNodeIndices.at(r_node.Id())];
                    temperature_change += r_point.N[a] * temperature;
                }
                noalias(temperature_gradient) += temperature * gradient;
            }
            if (has_initial_gradient) for (std::size_t k = 0; k < 3; ++k) noalias(initial_strain_gradient[k]) += gradient[k] * mNodalInitialStrains[mNodeIndices.at(r_node.Id())];
            if (has_body_force) {
                const Array3 force = density * r_node.FastGetSolutionStepValue(VOLUME_ACCELERATION);
                noalias(body_force) += r_point.N[a] * force;
                noalias(force_gradient) += outer_prod(force, gradient);
            }
            if (has_inertia) noalias(acceleration) += density * r_point.N[a] * r_node.FastGetSolutionStepValue(ACCELERATION);
        }

        // flux(k, j) multiplies d theta_k / d x_j, and source(k) multiplies theta_k
        const auto add = [&](const std::size_t Integral, const Matrix3& rFlux, const Array3& rSource) {
            for (std::size_t a = 0; a < number_of_nodes; ++a) {
                auto& r_value = element_integrals[a][Integral];
                for (std::size_t k = 0; k < 3; ++k) {
                    double value = r_point.N[a] * rSource[k];
                    for (std::size_t j = 0; j < 3; ++j) value += rFlux(k, j) * r_point.DN_DX(a, j);
                    r_value[k] += r_point.Weight * value;
                }
                if (mIsAxisymmetric) r_value[0] += r_point.Weight * r_point.N[a] / r_point.Coordinates[0] * rFlux(2, 2);
            }
        };

        // Work of a stress with the gradient of the initial strain
        const auto calculate_initial_source = [&](const Matrix3& rStress) {
            Array3 result = ZeroVector(3);
            if (!has_initial_gradient) return result;
            for (std::size_t k = 0; k < 3; ++k) for (std::size_t i = 0; i < 3; ++i) for (std::size_t j = 0; j < 3; ++j) result[k] += rStress(i, j) * initial_strain_gradient[k](i, j);
            return result;
        };

        double work;
        if (mAccumulatedWork) {
            work = mHistory[ElementIndex].empty() ? 0.0 : mHistory[ElementIndex][g].Work;
        } else {
            work = 0.0;
            const double thermal_strain = expansion * temperature_change;
            for (std::size_t i = 0; i < 3; ++i) {
                for (std::size_t j = 0; j < 3; ++j) work += 0.5 * r_state.Stress(i, j) * (r_state.Gradient(i, j) - (i == j ? thermal_strain : 0.0) - (has_initial_state ? mInitialStrains[ElementIndex][g](i, j) : 0.0));
            }
        }
        const double stress_trace = r_state.Stress(0, 0) + r_state.Stress(1, 1) + r_state.Stress(2, 2);
        Matrix3 flux = prod(trans(r_state.Gradient), r_state.Stress);
        noalias(flux) += (inner_prod(body_force, displacement) - work) * IdentityMatrix(3);
        Array3 source = expansion * stress_trace * temperature_gradient;
        noalias(source) += prod(trans(force_gradient), displacement) + prod(trans(r_state.Gradient), acceleration) + calculate_initial_source(r_state.Stress);
        add(0, flux, source);
        if (!ComputeModes) continue;

        for (std::size_t mode = 0; mode < 4; ++mode) {
            if (mDimension == 2 && mode == 2) continue;
            if (mSymmetry && (mode == 1 || mode == 2)) continue;
            AuxiliaryFields fields;
            CalculateAuxiliaryFields(mode, r_point.Coordinates, 0.0, fields);
            double mutual_work = 0.0;
            for (std::size_t i = 0; i < 3; ++i) for (std::size_t j = 0; j < 3; ++j) mutual_work += r_state.Stress(i, j) * fields.StraightGradient(i, j);

            noalias(flux) = prod(trans(fields.Gradient), r_state.Stress) + prod(trans(r_state.Gradient), fields.Stress);
            noalias(flux) += (inner_prod(body_force, fields.Displacement) - mutual_work) * IdentityMatrix(3);
            noalias(source) = expansion * (fields.Stress(0, 0) + fields.Stress(1, 1) + fields.Stress(2, 2)) * temperature_gradient;
            noalias(source) += prod(trans(force_gradient), fields.Displacement) + prod(trans(fields.Gradient), acceleration) + prod(trans(r_state.Gradient), fields.StressDivergence);
            noalias(source) += calculate_initial_source(fields.Stress);
            if (fields.Curvature != 0.0) {
                // Gradient of the part of the strain that is not related with the stress
                const double q = fields.Curvature;
                const Array3 stress_hoop = prod(r_state.Stress, fields.Hoop);
                const Array3 radial_gradient = q * Array3(prod(trans(fields.StraightGradient), fields.Radial)) - q * q * inner_prod(fields.Displacement, fields.Radial) * fields.Radial;
                const Array3 hoop_gradient = q * Array3(prod(trans(fields.StraightGradient), fields.Hoop)) - q * q * inner_prod(fields.Displacement, fields.Hoop) * fields.Radial;
                noalias(source) += inner_prod(stress_hoop, fields.Hoop) * radial_gradient - inner_prod(stress_hoop, fields.Radial) * hoop_gradient;
            }
            add(1 + mode, flux, source);
        }
    }

    for (std::size_t a = 0; a < number_of_nodes; ++a) {
        auto& r_integrals = rIntegrals[mNodeIndices.at(r_geometry[a].Id())];
        for (std::size_t i = 0; i < NumberOfIntegrals; ++i) AtomicAdd(r_integrals[i], element_integrals[a][i]);
    }
}

/***********************************************************************************/
/***********************************************************************************/

double CrackFrontUtility::CalculateSide(const Geometry<Node>& rGeometry) const
{
    // The element that has all the nodes
    for (const auto* p_element : mElements) {
        const auto& r_geometry = p_element->GetGeometry();
        if (std::all_of(rGeometry.begin(), rGeometry.end(), [&](const auto& rNode) {
            return std::any_of(r_geometry.begin(), r_geometry.end(), [&](const auto& rOther) { return rOther.Id() == rNode.Id(); }); })) {
            Array3 center = ZeroVector(3), entity_center = ZeroVector(3);
            for (const auto& r_node : r_geometry) noalias(center) += r_node.GetInitialPosition().Coordinates() / static_cast<double>(r_geometry.size());
            for (const auto& r_node : rGeometry) noalias(entity_center) += r_node.GetInitialPosition().Coordinates() / static_cast<double>(rGeometry.size());
            return inner_prod(center - entity_center, Project(entity_center).Point.Normal) > 0.0 ? 1.0 : -1.0;
        }
    }
    return 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

void CrackFrontUtility::AddLipLoads(
    Condition& rCondition,
    const bool ComputeModes,
    std::vector<NodalIntegralsType>& rIntegrals)
{
    const auto& r_geometry = rCondition.GetGeometry();
    const std::size_t number_of_nodes = r_geometry.size();
    if (!rCondition.IsActive() || r_geometry.LocalSpaceDimension() + 1 != mDimension) return;
    for (const auto& r_node : r_geometry) if (mNodeIndices.count(r_node.Id()) == 0) return;

    // The loads of the nodes are the ones of the tractions multiplied by the mass matrix, so this works for any type of load
    Vector forces;
    rCondition.CalculateRightHandSide(forces, mrModelPart.GetProcessInfo());
    if (forces.size() != number_of_nodes * mDimension || norm_2(forces) == 0.0) return;
    std::vector<PointGeometry> geometry;
    CalculateGeometry(r_geometry, GeometryData::IntegrationMethod::GI_GAUSS_3, mIsAxisymmetric, geometry);
    Matrix mass = ZeroMatrix(number_of_nodes, number_of_nodes);
    for (const auto& r_point : geometry) noalias(mass) += r_point.Weight * outer_prod(r_point.N, r_point.N);
    Matrix tractions = ZeroMatrix(number_of_nodes, 3);
    for (std::size_t a = 0; a < number_of_nodes; ++a) {
        for (std::size_t i = 0; i < mDimension; ++i) tractions(a, i) = forces[a * mDimension + i] / mThickness;
    }
    SolveCrackSystem(mass, tractions);
    const double side = CalculateSide(r_geometry);
    for (std::size_t a = 0; a < number_of_nodes; ++a) {
        if (!mrFrontModelPart.HasNode(r_geometry[a].Id())) continue;
        auto& r_stress = mFrontNormalStress[r_geometry[a].Id()];
        r_stress[0] -= side * inner_prod(row(tractions, a), mProjections[mNodeIndices.at(r_geometry[a].Id())].Point.Normal);
        r_stress[1] += 1.0;
    }

    for (const auto& r_point : geometry) {
        Array3 displacement = ZeroVector(3);
        const Array3 traction = prod(trans(tractions), r_point.N);
        const Matrix3 traction_gradient = prod(trans(tractions), r_point.DN_DX);
        for (std::size_t a = 0; a < number_of_nodes; ++a) noalias(displacement) += r_point.N[a] * r_geometry[a].FastGetSolutionStepValue(DISPLACEMENT);
        const Projection projection = Project(r_point.Coordinates);
        for (std::size_t integral = 0; integral < (ComputeModes ? NumberOfIntegrals : 1); ++integral) {
            if ((mDimension == 2 && integral == 3) || (mSymmetry && (integral == 2 || integral == 3))) continue;
            if (integral > 0) {
                Matrix3 gradient;
                CalculateAsymptoticSolution(integral - 1, projection, r_point.Coordinates, side, displacement, gradient);
            }
            const double work = inner_prod(traction, displacement);
            const Array3 source = prod(trans(traction_gradient), displacement);
            for (std::size_t a = 0; a < number_of_nodes; ++a) {
                Array3 value = r_point.Weight * (work * Array3(row(r_point.DN_DX, a)) + r_point.N[a] * source);
                if (mIsAxisymmetric) value[0] += r_point.Weight * work * r_point.N[a] / r_point.Coordinates[0];
                AtomicAdd(rIntegrals[mNodeIndices.at(r_geometry[a].Id())][integral], value);
            }
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<double> CrackFrontUtility::CalculateSmoothingFunctions(const double Abscissa) const
{
    if (mFront.size() == 1) return {1.0};
    std::vector<double> values;
    if (mSmoothingType == "legendre") {
        values.assign(mIsClosed ? 2 * mSmoothingDegree + 1 : mSmoothingDegree + 1, 1.0);
        if (mIsClosed) {
            const double angle = 2.0 * Globals::Pi * Abscissa / mLength;
            for (std::size_t k = 1; k <= mSmoothingDegree; ++k) {
                values[2 * k - 1] = std::cos(k * angle);
                values[2 * k] = std::sin(k * angle);
            }
        } else {
            const double x = 2.0 * Abscissa / mLength - 1.0;
            if (mSmoothingDegree > 0) values[1] = x;
            for (std::size_t k = 2; k <= mSmoothingDegree; ++k) values[k] = ((2.0 * k - 1.0) * x * values[k - 1] - (k - 1.0) * values[k - 2]) / k;
        }
        return values;
    }

    // Straight lines between points
    std::vector<double> points;
    if (mSmoothingPoints > 0) {
        KRATOS_ERROR_IF(mSmoothingPoints < 2) << "\"number_of_points\" must be 2 or more." << std::endl;
        for (std::size_t i = 0; i < mSmoothingPoints; ++i) points.push_back(mLength * i / (mIsClosed ? mSmoothingPoints : mSmoothingPoints - 1));
    } else {
        for (std::size_t i = 0; i < mFront.size(); ++i) if (mIsCorner[i]) points.push_back(mFront[i].Abscissa);
    }
    values.assign(points.size(), 0.0);
    const std::size_t number_of_intervals = mIsClosed ? points.size() : points.size() - 1;
    for (std::size_t i = 0; i < number_of_intervals; ++i) {
        const double end = i + 1 < points.size() ? points[i + 1] : mLength;
        if (Abscissa <= end || i + 1 == number_of_intervals) {
            const double x = std::clamp((Abscissa - points[i]) / (end - points[i]), 0.0, 1.0);
            values[i] += 1.0 - x;
            values[(i + 1) % points.size()] += x;
            break;
        }
    }
    return values;
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<double> CrackFrontUtility::CalculateTangentStrain() const
{
    const std::size_t size = mFront.size();
    std::vector<double> strains(size, 0.0);
    const auto displacement = [&](const std::size_t Index) -> const Array3& { return mrFrontModelPart.GetNode(mNodeIds[Index]).FastGetSolutionStepValue(DISPLACEMENT); };
    if (size == 1) {
        if (mIsAxisymmetric) strains[0] = displacement(0)[0] / mFront[0].Coordinates[0];
        return strains;
    }
    if (size == 2) {
        const double strain = inner_prod(displacement(1) - displacement(0), mFront[0].Tangent) / mLength;
        return {strain, strain};
    }
    for (std::size_t i = 0; i < size; ++i) {
        const std::size_t center = mIsClosed ? i : std::clamp<std::size_t>(i, 1, size - 2);
        const std::size_t before = (center + size - 1) % size, after = (center + 1) % size;
        const double h1 = norm_2(mFront[center].Coordinates - mFront[before].Coordinates), h2 = norm_2(mFront[after].Coordinates - mFront[center].Coordinates);
        const double x = i == center ? 0.0 : (i < center ? -h1 : h2);
        const Array3 first_slope = (displacement(center) - displacement(before)) / h1, second_slope = (displacement(after) - displacement(center)) / h2;
        strains[i] = inner_prod(first_slope + (2.0 * x + h1) / (h1 + h2) * (second_slope - first_slope), mFront[i].Tangent);
    }
    return strains;
}

/***********************************************************************************/
/***********************************************************************************/

Matrix CrackFrontUtility::Calculate(
    const std::size_t RingIndex,
    const bool ComputeModes)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(RingIndex >= mRings.size()) << "There are only " << mRings.size() << " rings." << std::endl;
    KRATOS_ERROR_IF(ComputeModes && !mHasElasticConstants) << "YOUNG_MODULUS and POISSON_RATIO are needed for the intensity factors." << std::endl;

    NodalIntegralsType zero;
    zero.fill(ZeroVector(3));
    std::vector<NodalIntegralsType> integrals(mNodes.size(), zero);
    IndexPartition<std::size_t>(mElements.size()).for_each([&](const std::size_t i) { AddElement(i, ComputeModes, integrals); });
    if (ComputeModes) IndexPartition<std::size_t>(mEndFaces.size()).for_each([&](const std::size_t i) { AddEndFace(mEndFaces[i], integrals); });
    mFrontNormalStress.clear();
    for (auto& r_condition : mpLipsModelPart->Conditions()) AddLipLoads(r_condition, ComputeModes, integrals);

    // Integrals with each extension of the crack
    const std::size_t number_of_functions = CalculateSmoothingFunctions(0.0).size();
    Matrix solution = ZeroMatrix(number_of_functions, NumberOfIntegrals);
    const auto& r_ring = mRings[RingIndex];
    for (std::size_t a = 0; a < mNodes.size(); ++a) {
        const Projection& r_projection = mProjections[a];
        if (r_projection.Distance >= r_ring[1]) continue;
        const double weight = r_projection.Distance <= r_ring[0] ? 1.0 : (r_ring[1] - r_projection.Distance) / (r_ring[1] - r_ring[0]);
        const auto functions = CalculateSmoothingFunctions(r_projection.Point.Abscissa);
        for (std::size_t j = 0; j < NumberOfIntegrals; ++j) {
            const double value = weight * inner_prod(integrals[a][j], r_projection.Point.Direction);
            for (std::size_t i = 0; i < number_of_functions; ++i) solution(i, j) += functions[i] * value;
        }
    }

    // Length of the front, or mass matrix of the functions
    if (mFront.size() == 1) {
        if (mIsAxisymmetric) solution /= 2.0 * Globals::Pi * mFront[0].Coordinates[0];
    } else {
        // The extension is interpolated in the elements with the values of the nodes, so its functions are the interpolated ones, and the ones of the results are exact
        Matrix mass = ZeroMatrix(number_of_functions, number_of_functions);
        const double end_point = std::sqrt(0.6);
        const std::array<double, 3> points{0.5 * (1.0 - end_point), 0.5, 0.5 * (1.0 + end_point)}, weights{5.0 / 18.0, 8.0 / 18.0, 5.0 / 18.0};
        constexpr std::size_t divisions = 8;
        const std::size_t size = mFront.size();
        const auto get_abscissa = [&](const std::size_t Index) { return Index < size ? mFront[Index].Abscissa : mLength; };
        for (std::size_t start = 0; start + 1 < size + (mIsClosed ? 1 : 0);) {
            const bool is_quadratic = !mIsCorner[(start + 1) % size];
            const std::size_t end = start + (is_quadratic ? 2 : 1);
            const double s1 = get_abscissa(start), s2 = get_abscissa(end);
            const auto first = CalculateSmoothingFunctions(s1), last = CalculateSmoothingFunctions(mIsClosed && end == size ? 0.0 : s2);
            const auto middle = is_quadratic ? CalculateSmoothingFunctions(get_abscissa(start + 1)) : first;
            for (std::size_t i = 0; i < divisions; ++i) {
                for (std::size_t g = 0; g < 3; ++g) {
                    const double x = (i + points[g]) / divisions;
                    const double weight = weights[g] * (s2 - s1) / divisions;
                    const auto functions = CalculateSmoothingFunctions(s1 + x * (s2 - s1));
                    for (std::size_t j = 0; j < number_of_functions; ++j) {
                        const double interpolated = is_quadratic ? (1.0 - x) * (1.0 - 2.0 * x) * first[j] + 4.0 * x * (1.0 - x) * middle[j] + x * (2.0 * x - 1.0) * last[j]
                            : (1.0 - x) * first[j] + x * last[j];
                        for (std::size_t k = 0; k < number_of_functions; ++k) mass(j, k) += weight * interpolated * functions[k];
                    }
                }
            }
            start = end;
        }
        SolveCrackSystem(mass, solution);
    }

    const double symmetry_factor = mSymmetry ? 2.0 : 1.0;
    const double nu = mConstants.PoissonRatio;
    const double plane_modulus = mIsPlaneStress ? mConstants.YoungModulus : mConstants.YoungModulus / (1.0 - nu * nu);
    const auto tangent_strain = CalculateTangentStrain();
    Matrix results = ZeroMatrix(mFront.size(), 6);
    for (std::size_t n = 0; n < mFront.size(); ++n) {
        const auto functions = CalculateSmoothingFunctions(mFront[n].Abscissa);
        std::array<double, NumberOfIntegrals> values{};
        for (std::size_t i = 0; i < number_of_functions; ++i) {
            for (std::size_t j = 0; j < NumberOfIntegrals; ++j) values[j] += symmetry_factor * functions[i] * solution(i, j);
        }
        results(n, 0) = mFront[n].Abscissa;
        results(n, 1) = values[0];
        if (!ComputeModes) continue;
        results(n, 2) = 0.5 * plane_modulus * values[1];
        results(n, 3) = 0.5 * plane_modulus * values[2];
        results(n, 4) = mConstants.ShearModulus * values[3];
        const auto it_stress = mFrontNormalStress.find(mNodeIds[n]);
        const double normal_stress = it_stress == mFrontNormalStress.end() ? 0.0 : it_stress->second[0] / it_stress->second[1];
        const Node& r_node = mrFrontModelPart.GetNode(mNodeIds[n]);
        double thermal_strain = r_node.SolutionStepsDataHas(TEMPERATURE) ? mConstants.Expansion * (r_node.FastGetSolutionStepValue(TEMPERATURE) - mConstants.ReferenceTemperature) : 0.0;
        double direction_strain = values[4], front_strain = tangent_strain[n];
        if (HasInitialState()) {
            const std::size_t index = mNodeIndices.at(r_node.Id());
            const Matrix3& r_strain = mNodalInitialStrains[index];
            const auto project = [&](const Array3& rAxis) { return inner_prod(rAxis, Array3(prod(r_strain, rAxis))); };
            thermal_strain = r_node.SolutionStepsDataHas(TEMPERATURE) ? mConstants.Expansion * (r_node.FastGetSolutionStepValue(TEMPERATURE) - mInitialTemperatures[index]) : 0.0;
            direction_strain -= project(mFront[n].Direction);
            front_strain -= project(mFront[n].Tangent);
        }
        results(n, 5) = mIsPlaneStress ? plane_modulus * (direction_strain - thermal_strain) + nu * normal_stress
            : plane_modulus * (direction_strain + nu * front_strain - (1.0 + nu) * thermal_strain) + nu / (1.0 - nu) * normal_stress;
    }
    return results;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

std::vector<Matrix> CrackFrontUtility::CalculateModes(
    const Vector& rEigenvalues,
    const std::size_t RingIndex)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mAccumulatedWork || HasInitialState()) << "The modes do not have accumulated work, nor an initial state." << std::endl;
    // Nodes used: the ones of the ring and the front
    const bool has_acceleration = mNodes[0]->SolutionStepsDataHas(ACCELERATION);
    KRATOS_ERROR_IF_NOT(has_acceleration) << "ACCELERATION is needed in the nodes for the inertia of the modes." << std::endl;
    std::vector<std::array<Array3, 2>> saved(mNodes.size());
    IndexPartition<std::size_t>(mNodes.size()).for_each([&](const std::size_t i) {
        saved[i] = {mNodes[i]->FastGetSolutionStepValue(DISPLACEMENT), mNodes[i]->FastGetSolutionStepValue(ACCELERATION)};
    });

    const std::array<const Variable<double>*, 3> components{&DISPLACEMENT_X, &DISPLACEMENT_Y, &DISPLACEMENT_Z};
    std::vector<Matrix> results;
    for (std::size_t mode = 0; mode < rEigenvalues.size(); ++mode) {
        IndexPartition<std::size_t>(mNodes.size()).for_each([&](const std::size_t i) {
            Node& r_node = *mNodes[i];
            const Matrix& r_modes = r_node.GetValue(EIGENVECTOR_MATRIX);
            KRATOS_ERROR_IF(r_modes.size1() <= mode) << "The node " << r_node.Id() << " has " << r_modes.size1() << " modes, and " << rEigenvalues.size() << " are needed." << std::endl;
            Array3 displacement = ZeroVector(3);
            const auto& r_dofs = r_node.GetDofs();
            for (std::size_t j = 0; j < r_dofs.size(); ++j) {
                for (std::size_t k = 0; k < 3; ++k) if (r_dofs[j]->GetVariable() == *components[k]) displacement[k] = r_modes(mode, j);
            }
            r_node.FastGetSolutionStepValue(DISPLACEMENT) = displacement;
            r_node.FastGetSolutionStepValue(ACCELERATION) = -rEigenvalues[mode] * displacement;
        });
        results.push_back(Calculate(RingIndex, true));
    }

    IndexPartition<std::size_t>(mNodes.size()).for_each([&](const std::size_t i) {
        mNodes[i]->FastGetSolutionStepValue(DISPLACEMENT) = saved[i][0];
        mNodes[i]->FastGetSolutionStepValue(ACCELERATION) = saved[i][1];
    });
    return results;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Matrix CrackFrontUtility::CalculateWithDisplacementExtrapolation(const double MaximumDistance)
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(mHasElasticConstants) << "YOUNG_MODULUS and POISSON_RATIO are needed for the intensity factors." << std::endl;
    KRATOS_ERROR_IF_NOT(MaximumDistance > 0.0 && MaximumDistance <= mMaximumRadius) << "The distance must be positive and smaller than the radius of the largest ring." << std::endl;

    // Side of the nodes of the lips, with the elements of each one
    std::vector<double> sides(mNodes.size(), 0.0);
    for (const auto* p_element : mElements) {
        const auto& r_geometry = p_element->GetGeometry();
        Array3 center = ZeroVector(3);
        for (const auto& r_node : r_geometry) noalias(center) += r_node.GetInitialPosition().Coordinates() / static_cast<double>(r_geometry.size());
        for (const auto& r_node : r_geometry) {
            if (!mpLipsModelPart->HasNode(r_node.Id()) || mrFrontModelPart.HasNode(r_node.Id())) continue;
            const std::size_t index = mNodeIndices.at(r_node.Id());
            sides[index] += inner_prod(center - r_node.GetInitialPosition().Coordinates(), mProjections[index].Point.Normal);
        }
    }

    const double opening_factor = mConstants.ShearModulus / (mConstants.Kappa + 1.0) * std::sqrt(2.0 * Globals::Pi) * 2.0;
    const double tearing_factor = 0.25 * mConstants.ShearModulus * std::sqrt(2.0 * Globals::Pi) * 2.0;
    Matrix results = ZeroMatrix(mFront.size(), 4);
    for (std::size_t n = 0; n < mFront.size(); ++n) {
        const FrontPoint& r_front = mFront[n];
        results(n, 0) = r_front.Abscissa;
        const Array3& r_front_displacement = mrFrontModelPart.GetNode(mNodeIds[n]).FastGetSolutionStepValue(DISPLACEMENT);

        // Nodes in front of this one: nearer than half of the distance to the next ones
        double spacing = std::numeric_limits<double>::max();
        if (mFront.size() > 1) {
            const std::size_t size = mFront.size();
            if (n > 0 || mIsClosed) spacing = std::min(spacing, norm_2(r_front.Coordinates - mFront[(n + size - 1) % size].Coordinates));
            if (n + 1 < size || mIsClosed) spacing = std::min(spacing, norm_2(r_front.Coordinates - mFront[(n + 1) % size].Coordinates));
        }
        // Straight line for each mode. The weight is the distance, which gives the least squares of the displacement: the nearest nodes are the worst ones
        double s0 = 0.0, s1 = 0.0, s2 = 0.0;
        Array3 t0 = ZeroVector(3), t1 = ZeroVector(3);
        for (std::size_t a = 0; a < mNodes.size(); ++a) {
            if (sides[a] == 0.0 || mProjections[a].Distance > MaximumDistance) continue;
            const Array3 vector = mNodes[a]->GetInitialPosition().Coordinates() - r_front.Coordinates;
            if (mFront.size() > 1 && std::abs(inner_prod(vector, r_front.Tangent)) > 0.1 * spacing) continue;
            const double distance = mProjections[a].Distance;
            const double factor = (sides[a] > 0.0 ? 1.0 : -1.0) / std::sqrt(distance);
            const Array3 displacement = mNodes[a]->FastGetSolutionStepValue(DISPLACEMENT) - r_front_displacement;
            const Array3 values{opening_factor * factor * inner_prod(displacement, r_front.Normal), opening_factor * factor * inner_prod(displacement, r_front.Direction),
                tearing_factor * factor * inner_prod(displacement, r_front.Tangent)};
            s0 += distance;
            s1 += distance * distance;
            s2 += distance * distance * distance;
            noalias(t0) += distance * values;
            noalias(t1) += distance * distance * values;
        }
        KRATOS_ERROR_IF(s0 == 0.0) << "There are no nodes of the lips in front of the node " << mNodeIds[n] << " of the crack front." << std::endl;
        const double determinant = s0 * s2 - s1 * s1;
        const bool has_line = determinant > 1.0e-10 * s0 * s2;
        for (std::size_t mode = 0; mode < (mSymmetry ? 1 : 3); ++mode) results(n, 1 + mode) = has_line ? (s2 * t0[mode] - s1 * t1[mode]) / determinant : t0[mode] / s0;
    }
    return results;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

std::size_t CrackFrontUtility::MoveMidNodesToQuarterPoints(
    ModelPart& rModelPart,
    const ModelPart& rFrontModelPart)
{
    KRATOS_TRY

    std::set<std::size_t> moved;
    for (auto& r_element : rModelPart.Elements()) {
        auto& r_geometry = r_element.GetGeometry();
        if (std::none_of(r_geometry.begin(), r_geometry.end(), [&](const auto& rNode) { return rFrontModelPart.HasNode(rNode.Id()); })) continue;
        auto edges = r_geometry.LocalSpaceDimension() == 2 ? r_geometry.GenerateBoundariesEntities() : r_geometry.GenerateEdges();
        for (auto& r_edge : edges) {
            if (r_edge.size() != 3) continue;
            const bool first = rFrontModelPart.HasNode(r_edge[0].Id()), second = rFrontModelPart.HasNode(r_edge[1].Id());
            if (first == second || !moved.insert(r_edge[2].Id()).second) continue;
            const double first_weight = first ? 0.75 : 0.25;
            auto& r_middle = r_edge[2];
            const Array3 position = first_weight * r_edge[0].GetInitialPosition().Coordinates() + (1.0 - first_weight) * r_edge[1].GetInitialPosition().Coordinates();
            const Array3 change = position - r_middle.GetInitialPosition().Coordinates();
            noalias(r_middle.GetInitialPosition().Coordinates()) += change;
            noalias(r_middle.Coordinates()) += change;
        }
    }
    return moved.size();

    KRATOS_CATCH("")
}

} // namespace Kratos
