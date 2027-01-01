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
#include <map>
#include <mutex>

// Project includes
#include "containers/model.h"
#include "linear_solvers/skyline_lu_factorization_solver.h"
#include "utilities/atomic_utilities.h"
#include "utilities/math_utils.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

// Application includes
#include "custom_utilities/periodic_cell_homogenization_utility.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

Parameters PeriodicCellHomogenizationUtility::GetDefaultParameters()
{
    return Parameters(R"({
        "cell_type"            : "solid",
        "symmetry_planes"      : false,
        "void_model_part_name" : "",
        "mesh_tolerance"       : 1.0e-5,
        "reuse_factorization"  : true
    })");
}

/***********************************************************************************/
/***********************************************************************************/

PeriodicCellHomogenizationUtility::PeriodicCellHomogenizationUtility(
    ModelPart& rModelPart,
    Parameters ThisParameters,
    LinearSolverType::Pointer pLinearSolver)
    : mrModelPart(rModelPart),
      mpLinearSolver(pLinearSolver)
{
    KRATOS_TRY

    ThisParameters.ValidateAndAssignDefaults(GetDefaultParameters());
    const std::string cell_type = ThisParameters["cell_type"].GetString();
    KRATOS_ERROR_IF_NOT(cell_type == "solid" || cell_type == "plate") << "The \"cell_type\" must be \"solid\" or \"plate\", not \"" << cell_type << "\"" << std::endl;
    mIsPlate = cell_type == "plate";
    mHasSymmetryPlanes = ThisParameters["symmetry_planes"].GetBool();
    mVoidModelPartName = ThisParameters["void_model_part_name"].GetString();
    mReuseFactorization = ThisParameters["reuse_factorization"].GetBool();
    if (!mpLinearSolver) {
        // This solver does not have the factorisation and the solution in different methods
        mpLinearSolver = Kratos::make_shared<SkylineLUFactorizationSolver<SparseSpaceType, LocalSpaceType>>();
        mReuseFactorization = false;
    }

    KRATOS_ERROR_IF(rModelPart.IsDistributed()) << "The homogenisation does not work in MPI" << std::endl;
    KRATOS_ERROR_IF(rModelPart.NumberOfElements() == 0) << "The model part " << rModelPart.FullName() << " does not have elements" << std::endl;
    mDimension = rModelPart.ElementsBegin()->GetGeometry().WorkingSpaceDimension();
    mStrainSize = mDimension == 3 ? 6 : 3;
    KRATOS_ERROR_IF(mIsPlate && mDimension == 2) << "The cells of plates must be 3D" << std::endl;
    KRATOS_ERROR_IF(mIsPlate && mHasSymmetryPlanes) << "The \"symmetry_planes\" are only for the cells of solids" << std::endl;

    mElements.reserve(rModelPart.NumberOfElements());
    mOffsets.assign(1, 0);
    for (const auto& r_element : rModelPart.Elements()) {
        const auto& r_geometry = r_element.GetGeometry();
        KRATOS_ERROR_IF(r_geometry.LocalSpaceDimension() != mDimension || r_geometry.WorkingSpaceDimension() != mDimension) << "The element " << r_element.Id() << " of the cell is not a solid one" << std::endl;
        mElements.push_back(&r_element);
        mOffsets.push_back(mOffsets.back() + r_geometry.IntegrationPointsNumber(r_element.GetIntegrationMethod()));
        for (const auto& r_node : r_geometry) mNodeIndices.try_emplace(r_node.Id(), 0);
    }

    // The nodes without elements are not in the cell
    for (IndexType i = 0; i < 3; ++i) {
        mLowerCorner[i] = std::numeric_limits<double>::max();
        mUpperCorner[i] = std::numeric_limits<double>::lowest();
    }
    IndexType counter = 0;
    for (const auto& r_node : rModelPart.Nodes()) {
        const auto it_index = mNodeIndices.find(r_node.Id());
        if (it_index == mNodeIndices.end()) continue;
        it_index->second = counter++;
        for (IndexType i = 0; i < 3; ++i) {
            mLowerCorner[i] = std::min(mLowerCorner[i], r_node.GetInitialPosition()[i]);
            mUpperCorner[i] = std::max(mUpperCorner[i], r_node.GetInitialPosition()[i]);
        }
    }
    mCentre = 0.5 * (mLowerCorner + mUpperCorner);
    mVolume = 1.0;
    for (IndexType i = 0; i < (mIsPlate ? 2 : mDimension); ++i) mVolume *= mUpperCorner[i] - mLowerCorner[i];

    FindMasters(ThisParameters["mesh_tolerance"].GetDouble());

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void PeriodicCellHomogenizationUtility::FindMasters(const double Tolerance)
{
    const IndexType number_of_nodes = mNodeIndices.size();
    mMasters.resize(number_of_nodes);
    for (IndexType i = 0; i < number_of_nodes; ++i) mMasters[i] = i;
    if (mHasSymmetryPlanes) return;

    const double tolerance = Tolerance * norm_2(mUpperCorner - mLowerCorner);
    const IndexType number_of_directions = mIsPlate ? 2 : mDimension;

    // The nodes of the lower faces in boxes of the size of the tolerance
    using KeyType = std::array<long long, 3>;
    const auto get_key = [&](const array_1d<double, 3>& rCoordinates) {
        KeyType key;
        for (IndexType i = 0; i < 3; ++i) key[i] = std::llround((rCoordinates[i] - mLowerCorner[i]) / (4.0 * tolerance));
        return key;
    };
    std::map<KeyType, std::vector<const Node*>> boxes;
    for (const auto& r_node : mrModelPart.Nodes()) {
        if (mNodeIndices.find(r_node.Id()) == mNodeIndices.end()) continue;
        bool is_lower = false;
        for (IndexType i = 0; i < number_of_directions; ++i) is_lower = is_lower || r_node.GetInitialPosition()[i] < mLowerCorner[i] + tolerance;
        if (is_lower) boxes[get_key(r_node.GetInitialPosition())].push_back(&r_node);
    }

    for (const auto& r_node : mrModelPart.Nodes()) {
        const auto it_index = mNodeIndices.find(r_node.Id());
        if (it_index == mNodeIndices.end()) continue;
        array_1d<double, 3> target = r_node.GetInitialPosition();
        bool is_upper = false;
        for (IndexType i = 0; i < number_of_directions; ++i) {
            if (target[i] > mUpperCorner[i] - tolerance) {
                target[i] -= mUpperCorner[i] - mLowerCorner[i];
                is_upper = true;
            }
        }
        if (!is_upper) continue;
        const Node* p_master = nullptr;
        const auto key = get_key(target);
        for (long long i = -1; i <= 1; ++i) for (long long j = -1; j <= 1; ++j) for (long long k = -1; k <= 1; ++k) {
            const auto it_box = boxes.find(KeyType{key[0] + i, key[1] + j, key[2] + k});
            if (it_box == boxes.end()) continue;
            for (const auto* p_node : it_box->second) if (norm_2(p_node->GetInitialPosition() - target) < 2.0 * tolerance) p_master = p_node;
        }
        KRATOS_ERROR_IF(p_master == nullptr) << "The node " << r_node.Id() << " does not have other node in the opposite face of the cell, in " << target << ". The opposite faces must have the same mesh" << std::endl;
        mMasters[it_index->second] = mNodeIndices.at(p_master->Id());
    }
}

/***********************************************************************************/
/***********************************************************************************/

void PeriodicCellHomogenizationUtility::CalculateUnitStrains(
    const array_1d<double, 3>& rCoordinates,
    Matrix& rStrains) const
{
    rStrains = ZeroMatrix(mStrainSize, GetNumberOfStrains());
    if (mIsPlate) {
        constexpr std::array<IndexType, 3> components{0, 1, 3};
        for (IndexType i = 0; i < 3; ++i) {
            rStrains(components[i], i) = 1.0;
            rStrains(components[i], i + 3) = rCoordinates[2] - mCentre[2];
        }
    } else {
        for (IndexType i = 0; i < mStrainSize; ++i) rStrains(i, i) = 1.0;
    }
}

/***********************************************************************************/
/***********************************************************************************/

double PeriodicCellHomogenizationUtility::GetExpansionCoefficient(const Element& rElement) const
{
    const auto& r_properties = rElement.GetProperties();
    if (!r_properties.Has(THERMAL_EXPANSION_COEFFICIENT)) return 0.0;
    const auto& r_geometry = rElement.GetGeometry();
    double expansion = r_properties[THERMAL_EXPANSION_COEFFICIENT];
    if (r_properties.HasAccessor(THERMAL_EXPANSION_COEFFICIENT)) {
        Vector functions(r_geometry.size());
        for (auto& r_value : functions) r_value = 1.0 / r_geometry.size();
        expansion = r_properties.GetValue(THERMAL_EXPANSION_COEFFICIENT, r_geometry, functions, mrModelPart.GetProcessInfo());
    }
    if (mDimension == 2 && r_properties.Has(CONSTITUTIVE_LAW)) {
        // The expansion out of the plane is restrained in plane strain
        ConstitutiveLaw::Features features;
        r_properties[CONSTITUTIVE_LAW]->GetLawFeatures(features);
        if (features.mOptions.IsNot(ConstitutiveLaw::PLANE_STRESS_LAW) && r_properties.Has(POISSON_RATIO)) expansion *= 1.0 + r_properties[POISSON_RATIO];
    }
    return expansion;
}

/***********************************************************************************/
/***********************************************************************************/

bool PeriodicCellHomogenizationUtility::IsFixedInSymmetryFaces(
    const IndexType Component,
    const IndexType Direction,
    const std::optional<std::pair<IndexType, IndexType>>& rShear) const
{
    // A symmetric field does not have normal displacements in the planes of symmetry. The one of a shear strain is antisymmetric in the planes normal to its two directions
    const bool is_antisymmetric = rShear && (Direction == rShear->first || Direction == rShear->second);
    return (Component == Direction) != is_antisymmetric;
}

/***********************************************************************************/
/***********************************************************************************/

void PeriodicCellHomogenizationUtility::CalculateOperator(
    const IndexType NumberOfComponents,
    const Matrix& rDN_DX,
    Matrix& rB) const
{
    const IndexType number_of_nodes = rDN_DX.size1();
    if (NumberOfComponents == 1) {
        rB = trans(rDN_DX);
        return;
    }
    rB = ZeroMatrix(mStrainSize, number_of_nodes * mDimension);
    for (IndexType i = 0; i < number_of_nodes; ++i) {
        const IndexType column = i * mDimension;
        for (IndexType j = 0; j < mDimension; ++j) rB(j, column + j) = rDN_DX(i, j);
        rB(mDimension, column) = rDN_DX(i, 1);
        rB(mDimension, column + 1) = rDN_DX(i, 0);
        if (mDimension == 3) {
            rB(4, column + 1) = rDN_DX(i, 2);
            rB(4, column + 2) = rDN_DX(i, 1);
            rB(5, column) = rDN_DX(i, 2);
            rB(5, column + 2) = rDN_DX(i, 0);
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

template<class TFunction>
void PeriodicCellHomogenizationUtility::ForEachPoint(
    const IndexType NumberOfComponents,
    const IndexType ElementIndex,
    const TFunction& rFunction) const
{
    const auto& r_element = *mElements[ElementIndex];
    const auto& r_geometry = r_element.GetGeometry();
    const auto method = r_element.GetIntegrationMethod();
    const auto& r_points = r_geometry.IntegrationPoints(method);
    const Matrix& r_functions = r_geometry.ShapeFunctionsValues(method);
    GeometryType::ShapeFunctionsGradientsType gradients;
    Vector jacobians;
    r_geometry.ShapeFunctionsIntegrationPointsGradients(gradients, jacobians, method);
    Matrix B;
    for (IndexType point = 0; point < r_points.size(); ++point) {
        const Vector functions = row(r_functions, point);
        array_1d<double, 3> coordinates = ZeroVector(3);
        for (IndexType i = 0; i < r_geometry.size(); ++i) noalias(coordinates) += functions[i] * r_geometry[i].GetInitialPosition().Coordinates();
        CalculateOperator(NumberOfComponents, gradients[point], B);
        rFunction(mOffsets[ElementIndex] + point, functions, B, r_points[point].Weight() * jacobians[point], coordinates);
    }
}

/***********************************************************************************/
/***********************************************************************************/

Matrix PeriodicCellHomogenizationUtility::GetElementValues(
    const IndexType NumberOfComponents,
    const GeometryType& rGeometry,
    const Matrix& rValues) const
{
    Matrix values(rGeometry.size() * NumberOfComponents, rValues.size2());
    for (IndexType i = 0; i < rGeometry.size(); ++i) {
        const IndexType node = mNodeIndices.at(rGeometry[i].Id());
        for (IndexType j = 0; j < NumberOfComponents; ++j) noalias(row(values, i * NumberOfComponents + j)) = row(rValues, node * NumberOfComponents + j);
    }
    return values;
}

/***********************************************************************************/
/***********************************************************************************/

Matrix PeriodicCellHomogenizationUtility::Solve(
    const IndexType NumberOfComponents,
    const std::function<bool(const IndexType, const IndexType)>& rIsFixedInFace,
    const std::function<void(const IndexType, Matrix&)>& rPointMatrix,
    const IndexType NumberOfCases,
    const PointStrainsType& rPointStrains,
    const Matrix* pForces) const
{
    KRATOS_TRY

    const IndexType number_of_nodes = mNodeIndices.size();
    const int undefined = -2;

    // Numeration of the equations
    std::vector<int> equations(number_of_nodes * NumberOfComponents, undefined);
    if (mHasSymmetryPlanes) {
        const double tolerance = 1.0e-5 * norm_2(mUpperCorner - mLowerCorner);
        for (const auto& r_node : mrModelPart.Nodes()) {
            const auto it_index = mNodeIndices.find(r_node.Id());
            if (it_index == mNodeIndices.end()) continue;
            for (IndexType direction = 0; direction < mDimension; ++direction) {
                const double coordinate = r_node.GetInitialPosition()[direction];
                if (coordinate > mLowerCorner[direction] + tolerance && coordinate < mUpperCorner[direction] - tolerance) continue;
                for (IndexType j = 0; j < NumberOfComponents; ++j) if (rIsFixedInFace(j, direction)) equations[it_index->second * NumberOfComponents + j] = -1;
            }
        }
    } else {
        // The mean displacement is removed later
        for (IndexType j = 0; j < NumberOfComponents; ++j) equations[mMasters[0] * NumberOfComponents + j] = -1;
    }
    int size = 0;
    for (IndexType i = 0; i < number_of_nodes; ++i) {
        if (mMasters[i] != i) continue;
        for (IndexType j = 0; j < NumberOfComponents; ++j) if (auto& r_equation = equations[i * NumberOfComponents + j]; r_equation == undefined) r_equation = size++;
    }
    for (IndexType i = 0; i < number_of_nodes; ++i) for (IndexType j = 0; j < NumberOfComponents; ++j) equations[i * NumberOfComponents + j] = equations[mMasters[i] * NumberOfComponents + j];
    Matrix solution = ZeroMatrix(number_of_nodes * NumberOfComponents, NumberOfCases);

    const auto get_equations = [&](const GeometryType& rGeometry) {
        std::vector<int> ids;
        ids.reserve(rGeometry.size() * NumberOfComponents);
        for (const auto& r_node : rGeometry) for (IndexType j = 0; j < NumberOfComponents; ++j) ids.push_back(equations[mNodeIndices.at(r_node.Id()) * NumberOfComponents + j]);
        return ids;
    };

    if (size > 0) {
        // Structure of the matrix
        std::vector<std::vector<IndexType>> columns(size);
        for (const auto* p_element : mElements) {
            const auto ids = get_equations(p_element->GetGeometry());
            for (const int i : ids) if (i >= 0) for (const int j : ids) if (j >= 0) columns[i].push_back(j);
        }
        block_for_each(columns, [](std::vector<IndexType>& rRow) {
            std::sort(rRow.begin(), rRow.end());
            rRow.erase(std::unique(rRow.begin(), rRow.end()), rRow.end());
        });
        IndexType number_of_values = 0;
        for (const auto& r_row : columns) number_of_values += r_row.size();
        CompressedMatrix matrix(size, size, number_of_values);
        auto* p_rows = matrix.index1_data().begin();
        auto* p_columns = matrix.index2_data().begin();
        auto* p_values = matrix.value_data().begin();
        p_rows[0] = 0;
        for (int i = 0; i < size; ++i) {
            p_rows[i + 1] = p_rows[i] + columns[i].size();
            std::copy(columns[i].begin(), columns[i].end(), p_columns + p_rows[i]);
            std::fill(p_values + p_rows[i], p_values + p_rows[i + 1], 0.0);
        }
        matrix.set_filled(size + 1, number_of_values);

        // Assembly
        Matrix right_hand_side = ZeroMatrix(size, NumberOfCases);
        IndexPartition<IndexType>(mElements.size()).for_each([&](const IndexType ElementIndex) {
            const auto ids = get_equations(mElements[ElementIndex]->GetGeometry());
            Matrix lhs = ZeroMatrix(ids.size(), ids.size()), rhs = ZeroMatrix(ids.size(), NumberOfCases), point_matrix, strains;
            ForEachPoint(NumberOfComponents, ElementIndex, [&](const IndexType Point, const Vector& rFunctions, const Matrix& rB, const double Weight, const array_1d<double, 3>& rCoordinates) {
                rPointMatrix(Point, point_matrix);
                const Matrix stresses = prod(point_matrix, rB);
                noalias(lhs) += Weight * prod(trans(rB), stresses);
                if (!rPointStrains) return;
                rPointStrains(ElementIndex, rCoordinates, strains);
                noalias(rhs) -= Weight * prod(trans(stresses), strains);
            });
            for (IndexType i = 0; i < ids.size(); ++i) {
                if (ids[i] < 0) continue;
                const auto begin = p_columns + p_rows[ids[i]], end = p_columns + p_rows[ids[i] + 1];
                for (IndexType j = 0; j < ids.size(); ++j) if (ids[j] >= 0) AtomicAdd(p_values[std::lower_bound(begin, end, static_cast<IndexType>(ids[j])) - p_columns], lhs(i, j));
                for (IndexType j = 0; j < NumberOfCases; ++j) AtomicAdd(right_hand_side(ids[i], j), rhs(i, j));
            }
        });
        if (pForces != nullptr) for (IndexType i = 0; i < equations.size(); ++i) if (equations[i] >= 0) noalias(row(right_hand_side, equations[i])) += row(*pForces, i);

        // Solution. There is only one factorisation
        Vector unknowns = ZeroVector(size), vector(size);
        bool is_factorised = false;
        for (IndexType j = 0; j < NumberOfCases; ++j) {
            noalias(vector) = column(right_hand_side, j);
            noalias(unknowns) = ZeroVector(size);
            if (norm_2(vector) == 0.0) continue;
            if (mReuseFactorization) {
                if (!is_factorised) mpLinearSolver->InitializeSolutionStep(matrix, unknowns, vector);
                is_factorised = true;
                mpLinearSolver->PerformSolutionStep(matrix, unknowns, vector);
            } else {
                // Some solvers change the matrix
                CompressedMatrix copy = matrix;
                mpLinearSolver->Solve(copy, unknowns, vector);
            }
            for (IndexType i = 0; i < equations.size(); ++i) if (equations[i] >= 0) solution(i, j) = unknowns[equations[i]];
        }
        if (mReuseFactorization) mpLinearSolver->Clear();
    }
    if (mHasSymmetryPlanes) return solution;

    // Zero mean value in the material
    Matrix mean = ZeroMatrix(NumberOfComponents, NumberOfCases);
    double volume = 0.0;
    for (IndexType e = 0; e < mElements.size(); ++e) {
        const Matrix values = GetElementValues(NumberOfComponents, mElements[e]->GetGeometry(), solution);
        ForEachPoint(NumberOfComponents, e, [&](const IndexType Point, const Vector& rFunctions, const Matrix& rB, const double Weight, const array_1d<double, 3>& rCoordinates) {
            volume += Weight;
            for (IndexType i = 0; i < rFunctions.size(); ++i) for (IndexType j = 0; j < NumberOfComponents; ++j) noalias(row(mean, j)) += Weight * rFunctions[i] * row(values, i * NumberOfComponents + j);
        });
    }
    for (IndexType i = 0; i < number_of_nodes; ++i) for (IndexType j = 0; j < NumberOfComponents; ++j) noalias(row(solution, i * NumberOfComponents + j)) -= row(mean, j) / volume;
    return solution;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Matrix PeriodicCellHomogenizationUtility::CalculateVoidForces() const
{
    KRATOS_TRY

    // Elements of each node, to know the side of the material
    std::unordered_map<IndexType, std::vector<const Element*>> node_elements;
    for (const auto* p_element : mElements) for (const auto& r_node : p_element->GetGeometry()) node_elements[r_node.Id()].push_back(p_element);

    Matrix forces = ZeroMatrix(mNodeIndices.size() * mDimension, 1);
    for (const auto& r_condition : mrModelPart.GetModel().GetModelPart(mVoidModelPartName).Conditions()) {
        const auto& r_geometry = r_condition.GetGeometry();
        const Element* p_parent = nullptr;
        for (const auto* p_element : node_elements[r_geometry[0].Id()]) {
            bool has_all = true;
            for (const auto& r_node : r_geometry) {
                const auto& r_elements = node_elements[r_node.Id()];
                has_all = has_all && std::find(r_elements.begin(), r_elements.end(), p_element) != r_elements.end();
            }
            if (has_all) p_parent = p_element;
        }
        KRATOS_ERROR_IF(p_parent == nullptr) << "The condition " << r_condition.Id() << " of the void is not in the face of an element of the cell" << std::endl;
        const array_1d<double, 3> outward = r_geometry.Center() - p_parent->GetGeometry().Center();
        const auto method = r_condition.GetIntegrationMethod();
        const auto& r_points = r_geometry.IntegrationPoints(method);
        const Matrix& r_functions = r_geometry.ShapeFunctionsValues(method);
        for (IndexType point = 0; point < r_points.size(); ++point) {
            array_1d<double, 3> normal = r_geometry.Normal(point, method);
            if (inner_prod(normal, outward) < 0.0) normal = -normal;
            // The pressure pushes the material
            for (IndexType i = 0; i < r_geometry.size(); ++i) for (IndexType j = 0; j < mDimension; ++j) forces(mNodeIndices.at(r_geometry[i].Id()) * mDimension + j, 0) -= r_points[point].Weight() * r_functions(point, i) * normal[j];
        }
    }
    // The forces of the nodes of the opposite faces are in the same equation
    for (IndexType i = 0; i < mMasters.size(); ++i) {
        if (mMasters[i] == i) continue;
        for (IndexType j = 0; j < mDimension; ++j) {
            forces(mMasters[i] * mDimension + j, 0) += forces(i * mDimension + j, 0);
            forces(i * mDimension + j, 0) = 0.0;
        }
    }
    return forces;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void PeriodicCellHomogenizationUtility::CalculateTotalStrains(
    const IndexType ElementIndex,
    const array_1d<double, 3>& rCoordinates,
    const Matrix& rB,
    Matrix& rStrains) const
{
    const auto& r_geometry = mElements[ElementIndex]->GetGeometry();
    const IndexType number_of_strains = GetNumberOfStrains();
    rStrains = ZeroMatrix(mStrainSize, number_of_strains + 4);
    Matrix unit;
    CalculateUnitStrains(rCoordinates, unit);
    noalias(subrange(rStrains, 0, mStrainSize, 0, number_of_strains)) = unit + prod(rB, GetElementValues(mDimension, r_geometry, mStrainCorrectors));
    if (mHasExpansion) {
        // The strain that makes the stress of the restrained expansion, with its sign
        const double expansion = GetExpansionCoefficient(*mElements[ElementIndex]);
        for (IndexType i = 0; i < mDimension; ++i) rStrains(i, number_of_strains) = expansion;
        noalias(subrange(rStrains, 0, mStrainSize, number_of_strains, number_of_strains + 1)) += prod(rB, GetElementValues(mDimension, r_geometry, mThermalCorrector));
    }
    if (mPressureCorrector.size1() > 0) noalias(subrange(rStrains, 0, mStrainSize, number_of_strains + 1, number_of_strains + 2)) = prod(rB, GetElementValues(mDimension, r_geometry, mPressureCorrector));
    if (mShearCorrectors.size1() > 0) noalias(subrange(rStrains, 0, mStrainSize, number_of_strains + 2, number_of_strains + 4)) = prod(rB, GetElementValues(mDimension, r_geometry, mShearCorrectors));
}

/***********************************************************************************/
/***********************************************************************************/

void PeriodicCellHomogenizationUtility::Calculate()
{
    KRATOS_TRY

    const auto& r_process_info = mrModelPart.GetProcessInfo();
    const IndexType number_of_strains = GetNumberOfStrains();

    // Materials
    mPointStiffness.assign(mOffsets.back(), Matrix());
    IndexPartition<IndexType>(mElements.size()).for_each([&](const IndexType ElementIndex) {
        std::vector<Matrix> matrices;
        const_cast<Element*>(mElements[ElementIndex])->CalculateOnIntegrationPoints(CONSTITUTIVE_MATRIX, matrices, r_process_info);
        KRATOS_ERROR_IF(matrices.size() != mOffsets[ElementIndex + 1] - mOffsets[ElementIndex] || matrices[0].size1() != mStrainSize) << "The element " << mElements[ElementIndex]->Id()
            << " does not give the CONSTITUTIVE_MATRIX of its integration points. Is it initialised?" << std::endl;
        for (IndexType i = 0; i < matrices.size(); ++i) mPointStiffness[mOffsets[ElementIndex] + i] = matrices[i];
    });
    mHasExpansion = false;
    for (const auto* p_element : mElements) mHasExpansion = mHasExpansion || GetExpansionCoefficient(*p_element) != 0.0;
    mThermalCorrector.resize(0, 0, false);
    mPressureCorrector.resize(0, 0, false);
    mShearCorrectors.resize(0, 0, false);

    const auto point_matrix = [&](const IndexType Point, Matrix& rMatrix) { rMatrix = mPointStiffness[Point]; };
    const auto thermal_strains = [&](const IndexType ElementIndex, const IndexType Column, Matrix& rStrains) {
        const double expansion = GetExpansionCoefficient(*mElements[ElementIndex]);
        for (IndexType i = 0; i < mDimension; ++i) rStrains(i, Column) = expansion;
    };
    const Matrix void_forces = mVoidModelPartName.empty() ? Matrix() : CalculateVoidForces();

    if (!mHasSymmetryPlanes) {
        const IndexType number_of_cases = number_of_strains + 2;
        Matrix forces = ZeroMatrix(mNodeIndices.size() * mDimension, number_of_cases);
        if (void_forces.size1() > 0) noalias(column(forces, number_of_strains + 1)) = column(void_forces, 0);
        const Matrix solution = Solve(mDimension, nullptr, point_matrix, number_of_cases, [&](const IndexType ElementIndex, const array_1d<double, 3>& rCoordinates, Matrix& rStrains) {
            Matrix unit;
            CalculateUnitStrains(rCoordinates, unit);
            rStrains = ZeroMatrix(mStrainSize, number_of_cases);
            noalias(subrange(rStrains, 0, mStrainSize, 0, number_of_strains)) = unit;
            thermal_strains(ElementIndex, number_of_strains, rStrains);
        }, &forces);
        mStrainCorrectors = subrange(solution, 0, solution.size1(), 0, number_of_strains);
        if (mHasExpansion) mThermalCorrector = subrange(solution, 0, solution.size1(), number_of_strains, number_of_strains + 1);
        if (void_forces.size1() > 0) mPressureCorrector = subrange(solution, 0, solution.size1(), number_of_strains + 1, number_of_strains + 2);
    } else {
        // The normal strains, the expansion and the pressure are symmetric
        mStrainCorrectors = ZeroMatrix(mNodeIndices.size() * mDimension, mStrainSize);
        const IndexType number_of_cases = mDimension + 2;
        Matrix forces = ZeroMatrix(mNodeIndices.size() * mDimension, number_of_cases);
        if (void_forces.size1() > 0) noalias(column(forces, mDimension + 1)) = column(void_forces, 0);
        const Matrix solution = Solve(mDimension, [&](const IndexType Component, const IndexType Direction) { return IsFixedInSymmetryFaces(Component, Direction, std::nullopt); }, point_matrix, number_of_cases,
            [&](const IndexType ElementIndex, const array_1d<double, 3>& rCoordinates, Matrix& rStrains) {
                rStrains = ZeroMatrix(mStrainSize, number_of_cases);
                for (IndexType i = 0; i < mDimension; ++i) rStrains(i, i) = 1.0;
                thermal_strains(ElementIndex, mDimension, rStrains);
            }, &forces);
        for (IndexType i = 0; i < mDimension; ++i) noalias(column(mStrainCorrectors, i)) = column(solution, i);
        if (mHasExpansion) mThermalCorrector = subrange(solution, 0, solution.size1(), mDimension, mDimension + 1);
        if (void_forces.size1() > 0) mPressureCorrector = subrange(solution, 0, solution.size1(), mDimension + 1, mDimension + 2);
        constexpr std::array<std::pair<IndexType, IndexType>, 3> shears{{{0, 1}, {1, 2}, {0, 2}}};
        for (IndexType k = mDimension; k < mStrainSize; ++k) {
            const auto shear = shears[k - mDimension];
            const Matrix shear_solution = Solve(mDimension, [&](const IndexType Component, const IndexType Direction) { return IsFixedInSymmetryFaces(Component, Direction, shear); }, point_matrix, 1,
                [&](const IndexType ElementIndex, const array_1d<double, 3>& rCoordinates, Matrix& rStrains) {
                    rStrains = ZeroMatrix(mStrainSize, 1);
                    rStrains(k, 0) = 1.0;
                }, nullptr);
            noalias(column(mStrainCorrectors, k)) = column(shear_solution, 0);
        }
    }

    // Averages
    struct Averages { Matrix Energy, Stresses; double Volume = 0.0, Mass = 0.0, Capacity = 0.0; };
    Averages total;
    total.Energy = ZeroMatrix(number_of_strains, number_of_strains + 2);
    total.Stresses = ZeroMatrix(number_of_strains, number_of_strains + 2);
    const Averages zero = total;
    std::mutex mutex;
    IndexPartition<IndexType>(mElements.size()).for_each([&](const IndexType ElementIndex) {
        Averages local = zero;
        const auto& r_properties = mElements[ElementIndex]->GetProperties();
        const double density = r_properties.Has(DENSITY) ? r_properties[DENSITY] : 0.0;
        const double heat = r_properties.Has(SPECIFIC_HEAT) ? r_properties[SPECIFIC_HEAT] : 0.0;
        Matrix strains, unit;
        ForEachPoint(mDimension, ElementIndex, [&](const IndexType Point, const Vector& rFunctions, const Matrix& rB, const double Weight, const array_1d<double, 3>& rCoordinates) {
            CalculateTotalStrains(ElementIndex, rCoordinates, rB, strains);
            CalculateUnitStrains(rCoordinates, unit);
            const Matrix stresses = prod(mPointStiffness[Point], subrange(strains, 0, mStrainSize, 0, number_of_strains + 2));
            // The pressure is not a strain: only its average of stresses is used
            noalias(local.Energy) += Weight * prod(trans(subrange(strains, 0, mStrainSize, 0, number_of_strains)), stresses);
            noalias(local.Stresses) += Weight * prod(trans(unit), stresses);
            local.Volume += Weight;
            local.Mass += Weight * density;
            local.Capacity += Weight * density * heat;
        });
        const std::scoped_lock lock(mutex);
        noalias(total.Energy) += local.Energy;
        noalias(total.Stresses) += local.Stresses;
        total.Volume += local.Volume;
        total.Mass += local.Mass;
        total.Capacity += local.Capacity;
    });
    const double box_volume = mIsPlate ? mVolume * GetThickness() : mVolume;
    mVolumeFraction = total.Volume / box_volume;
    mDensity = total.Mass / mVolume;
    mHeatCapacity = total.Capacity / mVolume;
    const Matrix stiffness = subrange(total.Energy, 0, number_of_strains, 0, number_of_strains) / mVolume;
    mStiffness = 0.5 * (stiffness + trans(stiffness));
    mAveragedStresses = subrange(total.Stresses, 0, number_of_strains, 0, number_of_strains) / mVolume;

    if (mHasSymmetryPlanes) {
        // These terms have the opposite sign in the other parts of the cell
        for (IndexType i = 0; i < mStrainSize; ++i) for (IndexType j = 0; j < mStrainSize; ++j) if (i != j && std::max(i, j) >= mDimension) mStiffness(i, j) = mAveragedStresses(i, j) = 0.0;
        for (IndexType i = mDimension; i < mStrainSize; ++i) for (IndexType j = number_of_strains; j < number_of_strains + 2; ++j) total.Stresses(i, j) = 0.0;
    }

    Matrix compliance;
    double determinant;
    MathUtils<double>::InvertMatrix(mStiffness, compliance, determinant, -1.0);
    const Vector thermal_stress = column(total.Stresses, number_of_strains) / mVolume;
    mThermalExpansion = prod(compliance, thermal_stress);
    mPressureCoefficients = ZeroVector(number_of_strains);
    if (mPressureCorrector.size1() > 0) {
        noalias(mPressureCoefficients) = -column(total.Stresses, number_of_strains + 1) / mVolume;
        // The fluid has its part of the macroscopic stress
        if (!mIsPlate) for (IndexType i = 0; i < mDimension; ++i) mPressureCoefficients[i] += 1.0 - mVolumeFraction;
    }

    CalculateConductivity();
    if (mIsPlate) CalculateShearStiffness();

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void PeriodicCellHomogenizationUtility::CalculateConductivity()
{
    const IndexType number_of_directions = mIsPlate ? 2 : mDimension;
    mConductivity = ZeroMatrix(number_of_directions, number_of_directions);
    for (const auto* p_element : mElements) if (!p_element->GetProperties().Has(CONDUCTIVITY)) return;

    std::vector<double> conductivities(mOffsets.back());
    IndexPartition<IndexType>(mElements.size()).for_each([&](const IndexType ElementIndex) {
        const auto& r_properties = mElements[ElementIndex]->GetProperties();
        const auto& r_geometry = mElements[ElementIndex]->GetGeometry();
        ForEachPoint(1, ElementIndex, [&](const IndexType Point, const Vector& rFunctions, const Matrix& rB, const double Weight, const array_1d<double, 3>& rCoordinates) {
            conductivities[Point] = r_properties.GetValue(CONDUCTIVITY, r_geometry, rFunctions, mrModelPart.GetProcessInfo());
        });
    });
    const auto point_matrix = [&](const IndexType Point, Matrix& rMatrix) { rMatrix = conductivities[Point] * IdentityMatrix(mDimension); };

    Matrix solution = ZeroMatrix(mNodeIndices.size(), number_of_directions);
    for (IndexType first = 0; first < number_of_directions; ++first) {
        // With planes of symmetry the supports are different in each direction
        const IndexType number_of_cases = mHasSymmetryPlanes ? 1 : number_of_directions;
        const Matrix cases = Solve(1, [&](const IndexType Component, const IndexType Direction) { return Direction == first; }, point_matrix, number_of_cases,
            [&](const IndexType ElementIndex, const array_1d<double, 3>& rCoordinates, Matrix& rStrains) {
                rStrains = ZeroMatrix(mDimension, number_of_cases);
                for (IndexType i = 0; i < number_of_cases; ++i) rStrains(first + i, i) = 1.0;
            }, nullptr);
        noalias(subrange(solution, 0, solution.size1(), first, first + number_of_cases)) = cases;
        if (!mHasSymmetryPlanes) break;
    }
    for (IndexType e = 0; e < mElements.size(); ++e) {
        const Matrix values = GetElementValues(1, mElements[e]->GetGeometry(), solution);
        ForEachPoint(1, e, [&](const IndexType Point, const Vector& rFunctions, const Matrix& rB, const double Weight, const array_1d<double, 3>& rCoordinates) {
            Matrix gradients = prod(rB, values);
            for (IndexType i = 0; i < number_of_directions; ++i) gradients(i, i) += 1.0;
            noalias(mConductivity) += Weight * conductivities[Point] / mVolume * prod(trans(gradients), gradients);
        });
    }
    if (mHasSymmetryPlanes) for (IndexType i = 0; i < number_of_directions; ++i) for (IndexType j = 0; j < number_of_directions; ++j) if (i != j) mConductivity(i, j) = 0.0;
}

/***********************************************************************************/
/***********************************************************************************/

void PeriodicCellHomogenizationUtility::CalculateShearStiffness()
{
    KRATOS_TRY

    Matrix compliance;
    double determinant;
    MathUtils<double>::InvertMatrix(mStiffness, compliance, determinant, -1.0);

    // Body forces from the stresses of the unit moments
    const IndexType number_of_rows = mNodeIndices.size() * mDimension;
    Matrix forces = ZeroMatrix(number_of_rows, 2);
    Matrix strains;
    for (IndexType e = 0; e < mElements.size(); ++e) {
        const auto& r_geometry = mElements[e]->GetGeometry();
        ForEachPoint(mDimension, e, [&](const IndexType Point, const Vector& rFunctions, const Matrix& rB, const double Weight, const array_1d<double, 3>& rCoordinates) {
            CalculateTotalStrains(e, rCoordinates, rB, strains);
            const Matrix moment_strains = prod(subrange(strains, 0, 6, 0, 6), subrange(compliance, 0, 6, 3, 6));
            const Matrix s = prod(mPointStiffness[Point], moment_strains);
            // Components of the stress in the directions 1 (XX, XY, XZ) and 2 (XY, YY, YZ)
            constexpr std::array<IndexType, 3> first{0, 3, 5}, second{3, 1, 4};
            for (IndexType i = 0; i < r_geometry.size(); ++i) {
                const IndexType node = mMasters[mNodeIndices.at(r_geometry[i].Id())];
                for (IndexType j = 0; j < 3; ++j) {
                    forces(node * 3 + j, 0) += Weight * rFunctions[i] * (2.0 * s(first[j], 0) + s(second[j], 2)) / 3.0;
                    forces(node * 3 + j, 1) += Weight * rFunctions[i] * (2.0 * s(second[j], 1) + s(first[j], 2)) / 3.0;
                }
            }
        });
    }
    mShearCorrectors = Solve(mDimension, nullptr, [&](const IndexType Point, Matrix& rMatrix) { rMatrix = mPointStiffness[Point]; }, 2, nullptr, &forces);

    // The cell is free: without forces nor moments. This only changes the cells without symmetry in Z
    Matrix resultants = ZeroMatrix(6, 2), energy = ZeroMatrix(2, 2), unit;
    for (IndexType e = 0; e < mElements.size(); ++e) {
        ForEachPoint(mDimension, e, [&](const IndexType Point, const Vector& rFunctions, const Matrix& rB, const double Weight, const array_1d<double, 3>& rCoordinates) {
            CalculateTotalStrains(e, rCoordinates, rB, strains);
            CalculateUnitStrains(rCoordinates, unit);
            const Matrix shear_strains = subrange(strains, 0, 6, 8, 10);
            const Matrix stresses = prod(mPointStiffness[Point], shear_strains);
            noalias(resultants) += Weight / mVolume * prod(trans(unit), stresses);
            noalias(energy) += Weight / mVolume * prod(trans(shear_strains), stresses);
        });
    }
    const Matrix free_strains = -prod(compliance, resultants);
    noalias(energy) += prod(trans(resultants), free_strains);
    noalias(mShearCorrectors) += prod(mStrainCorrectors, free_strains);

    Matrix shear_stiffness;
    MathUtils<double>::InvertMatrix(energy, shear_stiffness, determinant, -1.0);
    const Matrix in_plane = mStiffness;
    mStiffness = ZeroMatrix(8, 8);
    noalias(subrange(mStiffness, 0, 6, 0, 6)) = in_plane;
    // The order of the laws of the shells is YZ, XZ
    for (IndexType i = 0; i < 2; ++i) for (IndexType j = 0; j < 2; ++j) mStiffness(7 - i, 7 - j) = shear_stiffness(i, j);
    mFreeShearStrains = free_strains;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Matrix PeriodicCellHomogenizationUtility::Recover(
    const Vector& rStress,
    const double TemperatureIncrement,
    const double Pressure)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(mStiffness.size1() == 0) << "Calculate must be called before Recover" << std::endl;
    KRATOS_ERROR_IF(rStress.size() != mStiffness.size1()) << "The macroscopic stress must have " << mStiffness.size1() << " components, not " << rStress.size() << std::endl;
    const IndexType number_of_strains = GetNumberOfStrains();

    // Macroscopic strains
    Matrix compliance;
    double determinant;
    const Matrix stiffness = subrange(mStiffness, 0, number_of_strains, 0, number_of_strains);
    MathUtils<double>::InvertMatrix(stiffness, compliance, determinant, -1.0);
    Vector stress = subrange(rStress, 0, number_of_strains);
    noalias(stress) += Pressure * mPressureCoefficients;
    const Vector strain = prod(compliance, stress) + TemperatureIncrement * mThermalExpansion;

    // Factors of the cases
    Vector factors = ZeroVector(number_of_strains + 4);
    noalias(subrange(factors, 0, number_of_strains)) = strain;
    factors[number_of_strains] = -TemperatureIncrement;
    factors[number_of_strains + 1] = Pressure;
    if (mIsPlate) {
        factors[number_of_strains + 2] = rStress[7];
        factors[number_of_strains + 3] = rStress[6];
        Vector shear(2);
        shear[0] = rStress[7];
        shear[1] = rStress[6];
        noalias(subrange(factors, 0, number_of_strains)) += prod(mFreeShearStrains, shear);
    }
    const Vector total_strain = subrange(factors, 0, number_of_strains);

    block_for_each(mrModelPart.Nodes(), [&](Node& rNode) {
        const auto it_index = mNodeIndices.find(rNode.Id());
        if (it_index == mNodeIndices.end()) return;
        const array_1d<double, 3> x = rNode.GetInitialPosition() - mCentre;
        array_1d<double, 3> displacement = ZeroVector(3);
        for (IndexType i = 0; i < mDimension; ++i) {
            const IndexType index = it_index->second * mDimension + i;
            displacement[i] = inner_prod(row(mStrainCorrectors, index), strain);
            if (mHasExpansion) displacement[i] -= TemperatureIncrement * mThermalCorrector(index, 0);
            if (mPressureCorrector.size1() > 0) displacement[i] += Pressure * mPressureCorrector(index, 0);
            if (mIsPlate) displacement[i] += rStress[7] * mShearCorrectors(index, 0) + rStress[6] * mShearCorrectors(index, 1);
        }
        if (mIsPlate) {
            displacement[0] += (total_strain[0] + x[2] * total_strain[3]) * x[0] + 0.5 * (total_strain[2] + x[2] * total_strain[5]) * x[1];
            displacement[1] += (total_strain[1] + x[2] * total_strain[4]) * x[1] + 0.5 * (total_strain[2] + x[2] * total_strain[5]) * x[0];
            displacement[2] -= 0.5 * (total_strain[3] * x[0] * x[0] + total_strain[4] * x[1] * x[1] + total_strain[5] * x[0] * x[1]);
        } else {
            const Matrix tensor = MathUtils<double>::StrainVectorToTensor(total_strain);
            for (IndexType i = 0; i < mDimension; ++i) for (IndexType j = 0; j < mDimension; ++j) displacement[i] += tensor(i, j) * x[j];
        }
        if (rNode.SolutionStepsDataHas(DISPLACEMENT)) rNode.FastGetSolutionStepValue(DISPLACEMENT) = displacement;
        else rNode.SetValue(DISPLACEMENT, displacement);
    });

    // The correctors of the shear already have the ones of the strains that make the cell free, but not the unit strains
    const Vector free_strain = total_strain - strain;
    noalias(subrange(factors, 0, number_of_strains)) = strain;
    Matrix stresses(mOffsets.back(), mStrainSize);
    IndexPartition<IndexType>(mElements.size()).for_each([&](const IndexType ElementIndex) {
        Matrix strains, unit;
        Vector average = ZeroVector(mStrainSize);
        double volume = 0.0;
        ForEachPoint(mDimension, ElementIndex, [&](const IndexType Point, const Vector& rFunctions, const Matrix& rB, const double Weight, const array_1d<double, 3>& rCoordinates) {
            CalculateTotalStrains(ElementIndex, rCoordinates, rB, strains);
            Vector point_strain = prod(strains, factors);
            if (mIsPlate) {
                CalculateUnitStrains(rCoordinates, unit);
                noalias(point_strain) += prod(unit, free_strain);
            }
            const Vector point_stress = prod(mPointStiffness[Point], point_strain);
            noalias(row(stresses, Point)) = point_stress;
            noalias(average) += Weight * point_stress;
            volume += Weight;
        });
        const_cast<Element*>(mElements[ElementIndex])->SetValue(CAUCHY_STRESS_VECTOR, Vector(average / volume));
    });
    return stresses;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

Matrix PeriodicCellHomogenizationUtility::GetIntegrationPoints() const
{
    Matrix points(mOffsets.back(), 4);
    IndexPartition<IndexType>(mElements.size()).for_each([&](const IndexType ElementIndex) {
        ForEachPoint(1, ElementIndex, [&](const IndexType Point, const Vector& rFunctions, const Matrix& rB, const double Weight, const array_1d<double, 3>& rCoordinates) {
            for (IndexType i = 0; i < 3; ++i) points(Point, i) = rCoordinates[i];
            points(Point, 3) = Weight;
        });
    });
    return points;
}

} // namespace Kratos
