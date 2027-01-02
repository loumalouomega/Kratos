// KRATOS    ______            __             __  _____ __                  __                   __
//          / ____/___  ____  / /_____ ______/ /_/ ___// /________  _______/ /___  ___________ _/ /
//         / /   / __ \/ __ \/ __/ __ `/ ___/ __/\__ \/ __/ ___/ / / / ___/ __/ / / / ___/ __ `/ / 
//        / /___/ /_/ / / / / /_/ /_/ / /__/ /_ ___/ / /_/ /  / /_/ / /__/ /_/ /_/ / /  / /_/ / /  
//        \____/\____/_/ /_/\__/\__,_/\___/\__//____/\__/_/   \__,_/\___/\__/\__,_/_/   \__,_/_/  MECHANICS
//
//  License:         BSD License
//                   license: ContactStructuralMechanicsApplication/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//
// System includes
#include <unordered_map>

// External includes

// Project includes
#include "spatial_containers/spatial_containers.h"
#include "utilities/atomic_utilities.h"
#include "utilities/math_utils.h"
#include "utilities/variable_utils.h"

// Application includes
#include "custom_conditions/paired_condition.h"
#include "custom_utilities/contact_interface_utility.h"
#include "custom_utilities/contact_segment_integration.h"

namespace Kratos
{

namespace
{

/// Center of a face
class FacePoint : public Point
{
public:
    KRATOS_CLASS_POINTER_DEFINITION( FacePoint );

    FacePoint() = default;

    FacePoint(const Point& rPoint, const std::size_t Index) : Point(rPoint), mIndex(Index) {}

    std::size_t GetIndex() const { return mIndex; }

private:
    std::size_t mIndex = 0;
};

double CalculateRadius(const Geometry<Node>& rGeometry)
{
    const Point center = rGeometry.Center();
    double result = 0.0;
    for (const auto& r_node : rGeometry) result = std::max(result, norm_2(r_node.Coordinates() - center.Coordinates()));
    return result;
}

} // namespace

/***********************************************************************************/
/***********************************************************************************/

ContactInterfaceUtility::ContactInterfaceUtility(ModelPart& rSlaveModelPart, ModelPart& rMasterModelPart, const double SearchDistance)
    : mrSlaveModelPart(rSlaveModelPart),
      mrMasterModelPart(rMasterModelPart),
      mSearchDistance(SearchDistance)
{
}

/***********************************************************************************/
/***********************************************************************************/

void ContactInterfaceUtility::UpdatePairs()
{
    KRATOS_TRY

    const bool with_flags = &mrSlaveModelPart == &mrMasterModelPart;
    const auto get_conditions = [with_flags](ModelPart& rModelPart, const Flags& rFlag, std::vector<Condition::Pointer>& rConditions) {
        rConditions.clear();
        for (auto it = rModelPart.Conditions().ptr_begin(); it != rModelPart.Conditions().ptr_end(); ++it) {
            // The conditions of the pairs of the mechanical problem have both faces
            if ((!with_flags || (*it)->Is(rFlag)) && dynamic_cast<const PairedCondition*>(it->get()) == nullptr) rConditions.push_back(*it);
        }
        KRATOS_ERROR_IF(rConditions.empty()) << "The model part " << rModelPart.FullName() << " does not have conditions for a surface of contact." << std::endl;
    };
    get_conditions(mrSlaveModelPart, SLAVE, mSlaveConditions);
    get_conditions(mrMasterModelPart, MASTER, mMasterConditions);

    using PointVector = std::vector<FacePoint::Pointer>;
    using BucketType = Bucket<3, FacePoint, PointVector, FacePoint::Pointer, PointVector::iterator, std::vector<double>::iterator>;
    using KDTree = Tree<KDTreePartition<BucketType>>;
    PointVector points(mMasterConditions.size());
    std::vector<double> radii(mMasterConditions.size());
    IndexPartition<IndexType>(points.size()).for_each([&](const IndexType i) {
        const auto& r_geometry = mMasterConditions[i]->GetGeometry();
        points[i] = Kratos::make_shared<FacePoint>(r_geometry.Center(), i);
        radii[i] = CalculateRadius(r_geometry);
    });
    const double offset = ContactOffsetUtilities::CalculateMaximumOffset(mrSlaveModelPart) + ContactOffsetUtilities::CalculateMaximumOffset(mrMasterModelPart);
    const double common_radius = *std::max_element(radii.begin(), radii.end()) + mSearchDistance + offset;
    KDTree tree(points.begin(), points.end(), 4);

    std::vector<std::vector<IndexType>> neighbours(mSlaveConditions.size());
    struct Results { PointVector Points; };
    IndexPartition<IndexType>(mSlaveConditions.size()).for_each(Results(), [&](const IndexType i, Results& rResults) {
        const auto& r_geometry = mSlaveConditions[i]->GetGeometry();
        rResults.Points.resize(mMasterConditions.size());
        const double radius = CalculateRadius(r_geometry);
        const FacePoint center(r_geometry.Center(), 0);
        const IndexType number = tree.SearchInRadius(center, radius + common_radius, rResults.Points.begin(), rResults.Points.size());
        const auto normal = r_geometry.UnitNormal(0, GeometryData::IntegrationMethod::GI_GAUSS_1);
        for (IndexType j = 0; j < number; ++j) {
            const IndexType master = rResults.Points[j]->GetIndex();
            const auto& r_master = mMasterConditions[master]->GetGeometry();
            if (norm_2(r_master.Center().Coordinates() - center.Coordinates()) > radius + radii[master] + mSearchDistance + offset) continue;
            if (inner_prod(normal, r_master.UnitNormal(0, GeometryData::IntegrationMethod::GI_GAUSS_1)) > -1.0e-3) continue;
            neighbours[i].push_back(master);
        }
        std::sort(neighbours[i].begin(), neighbours[i].end());
    });
    mPairs.clear();
    for (IndexType i = 0; i < neighbours.size(); ++i) for (const IndexType j : neighbours[i]) mPairs.emplace_back(i, j);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

template<class TFunction>
void ContactInterfaceUtility::CallIntegration(const std::pair<IndexType, IndexType>& rPair, TFunction&& rFunction) const
{
    const auto& r_slave = mSlaveConditions[rPair.first]->GetGeometry();
    const auto& r_master = mMasterConditions[rPair.second]->GetGeometry();
    const IndexType slave_size = r_slave.size(), master_size = r_master.size();
    const auto function = [&](const auto& rPoint) { rFunction(r_slave, r_master, rPoint); };
    if (r_slave.LocalSpaceDimension() == 1 && slave_size == 2 && master_size == 2) ContactSegmentIntegration<2, 2>::ForEachPoint(r_slave, r_master, function);
    else if (slave_size == 3 && master_size == 3) ContactSegmentIntegration<3, 3>::ForEachPoint(r_slave, r_master, function);
    else if (slave_size == 4 && master_size == 4) ContactSegmentIntegration<3, 4>::ForEachPoint(r_slave, r_master, function);
    else if (slave_size == 3 && master_size == 4) ContactSegmentIntegration<3, 3, 4>::ForEachPoint(r_slave, r_master, function);
    else if (slave_size == 4 && master_size == 3) ContactSegmentIntegration<3, 4, 3>::ForEachPoint(r_slave, r_master, function);
    else KRATOS_ERROR << "The contact of faces with " << slave_size << " and " << master_size << " nodes is not available." << std::endl;
}

template<class TFunction>
void ContactInterfaceUtility::ForEachPoint(TFunction&& rFunction) const
{
    block_for_each(mPairs, [&](const std::pair<IndexType, IndexType>& rPair) { CallIntegration(rPair, rFunction); });
}

template<class TPointData>
array_1d<double, 3> ContactInterfaceUtility::CalculateSlip(const GeometryType& rSlave, const GeometryType& rMaster, const TPointData& rPoint)
{
    array_1d<double, 3> result = ZeroVector(3);
    for (IndexType i = 0; i < rSlave.size(); ++i) noalias(result) += rPoint.SlaveFunctions[i] * (rSlave[i].FastGetSolutionStepValue(DISPLACEMENT) - rSlave[i].FastGetSolutionStepValue(DISPLACEMENT, 1));
    for (IndexType i = 0; i < rMaster.size(); ++i) noalias(result) -= rPoint.MasterFunctions[i] * (rMaster[i].FastGetSolutionStepValue(DISPLACEMENT) - rMaster[i].FastGetSolutionStepValue(DISPLACEMENT, 1));
    const double normal_component = inner_prod(result, rPoint.Normal);
    noalias(result) -= normal_component * rPoint.Normal;
    return result;
}

std::unordered_map<std::size_t, double> ContactInterfaceUtility::CalculateNodalAreas(const std::vector<Condition::Pointer>& rConditions)
{
    std::unordered_map<IndexType, double> result;
    for (const auto& rp_condition : rConditions) {
        const auto& r_geometry = rp_condition->GetGeometry();
        const auto method = GeometryData::IntegrationMethod::GI_GAUSS_2;
        const auto& r_points = r_geometry.IntegrationPoints(method);
        const Matrix& r_functions = r_geometry.ShapeFunctionsValues(method);
        for (IndexType g = 0; g < r_points.size(); ++g) {
            const double weight = r_points[g].Weight() * r_geometry.DeterminantOfJacobian(g, method);
            for (IndexType i = 0; i < r_geometry.size(); ++i) result[r_geometry[i].Id()] += weight * r_functions(g, i);
        }
    }
    return result;
}

/***********************************************************************************/
/***********************************************************************************/

void ContactInterfaceUtility::UpdatePressure() const
{
    KRATOS_TRY

    const auto& r_process_info = mrSlaveModelPart.GetProcessInfo();
    const auto& r_first_node = mSlaveConditions.front()->GetGeometry()[0];
    std::unordered_map<IndexType, std::array<double, 2>> values; // Area, and force, of each node
    for (const auto& rp_condition : mSlaveConditions) for (const auto& r_node : rp_condition->GetGeometry()) values[r_node.Id()] = {0.0, 0.0};

    const bool has_multipliers = r_first_node.SolutionStepsDataHas(LAGRANGE_MULTIPLIER_CONTACT_PRESSURE) || r_first_node.SolutionStepsDataHas(VECTOR_LAGRANGE_MULTIPLIER);
    if (!has_multipliers) {
        KRATOS_ERROR_IF_NOT(r_process_info.Has(INITIAL_PENALTY)) << "The pressure is only available for the contact with Lagrange multipliers or with penalty." << std::endl;
        const double common_penalty = r_process_info[INITIAL_PENALTY];
        block_for_each(mPairs, [&](const std::pair<IndexType, IndexType>& rPair) {
            const auto& r_slave = mSlaveConditions[rPair.first]->GetGeometry();
            const IndexType size = r_slave.size();
            Vector areas = ZeroVector(size), integrals = ZeroVector(size), gaps(size);
            Matrix matrix = ZeroMatrix(size, size);
            CallIntegration(rPair, [&](const GeometryType&, const GeometryType&, const auto& rPoint) {
                noalias(areas) += rPoint.Weight * rPoint.SlaveFunctions;
                noalias(integrals) += rPoint.Weight * rPoint.Gap * rPoint.SlaveFunctions;
                noalias(matrix) += rPoint.Weight * outer_prod(rPoint.SlaveFunctions, rPoint.SlaveFunctions);
            });
            if (!(sum(areas) > 0.0)) return;
            // The functions of the multipliers in the conditions are dual: each one gives the value of the gap in its node. In a very small common area the mean is enough
            double determinant;
            Matrix inverse;
            const double scale = sum(areas) / size;
            const Matrix scaled = matrix / scale;
            if (MathUtils<double>::Det(scaled) > 1.0e-10) {
                MathUtils<double>::InvertMatrix(scaled, inverse, determinant);
                noalias(gaps) = prod(inverse, integrals) / scale;
            } else {
                for (IndexType i = 0; i < size; ++i) gaps[i] = sum(integrals) / sum(areas);
            }
            for (IndexType i = 0; i < size; ++i) {
                const auto& r_node = r_slave[i];
                if (r_node.IsNot(ACTIVE)) continue;
                const double penalty = r_node.Has(INITIAL_PENALTY) ? r_node.GetValue(INITIAL_PENALTY) : common_penalty;
                auto& r_values = values.at(r_node.Id());
                AtomicAdd(r_values[0], areas[i]);
                // The traction is the integral of the gap in the pair, without dividing it by the area
                AtomicAdd(r_values[1], -penalty * areas[i] * areas[i] * gaps[i]);
            }
        });
    }

    for (const auto& rp_condition : mSlaveConditions) {
        for (auto& r_node : rp_condition->GetGeometry()) {
            double pressure = 0.0;
            if (r_node.Is(ACTIVE)) {
                const auto& r_values = values.at(r_node.Id());
                if (has_multipliers) pressure = r_node.Has(AUGMENTED_NORMAL_CONTACT_PRESSURE) ? -r_node.GetValue(AUGMENTED_NORMAL_CONTACT_PRESSURE) : 0.0;
                else if (r_values[0] > 0.0) pressure = r_values[1] / r_values[0];
            }
            r_node.SetValue(CONTACT_PRESSURE, std::max(pressure, 0.0));
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ContactInterfaceUtility::CreateThermalConditions(ModelPart& rModelPart, Properties::Pointer pProperties) const
{
    KRATOS_TRY

    auto& r_root_model_part = rModelPart.GetRootModelPart();
    VariableUtils().SetFlag(TO_ERASE, true, rModelPart.Conditions());
    rModelPart.RemoveConditionsFromAllLevels(TO_ERASE);
    IndexType id = block_for_each<MaxReduction<IndexType>>(r_root_model_part.Conditions(), [](const Condition& rCondition) { return rCondition.Id(); });
    if (r_root_model_part.NumberOfConditions() == 0) id = 0;

    for (const auto& [slave, master] : mPairs) {
        auto p_slave = mSlaveConditions[slave]->pGetGeometry();
        auto p_master = mMasterConditions[master]->pGetGeometry();
        const IndexType slave_size = p_slave->size(), master_size = p_master->size();
        std::string name = "ThermalContactCondition" + std::to_string(p_slave->LocalSpaceDimension() + 1) + "D" + std::to_string(slave_size) + "N";
        if (slave_size != master_size) name += std::to_string(master_size) + "N";
        const auto& r_reference = dynamic_cast<const PairedCondition&>(KratosComponents<Condition>::Get(name));
        auto p_condition = r_reference.Create(++id, p_slave, pProperties, p_master);
        p_condition->Initialize(r_root_model_part.GetProcessInfo());
        rModelPart.AddCondition(p_condition);
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

std::array<double, 3> ContactInterfaceUtility::AddWear(const double SlaveCoefficient, const double MasterCoefficient, const std::vector<std::pair<double, double>>& rFactors, const double Cycles, const double MaximumIncrement)
{
    KRATOS_TRY

    KRATOS_ERROR_IF(SlaveCoefficient < 0.0 || MasterCoefficient < 0.0) << "The coefficients of wear are negative." << std::endl;
    KRATOS_ERROR_IF_NOT(Cycles > 0.0) << "The number of cycles of the wear is not positive." << std::endl;
    UpdatePressure();
    const auto get_factor = [&rFactors](const double Wear) {
        if (rFactors.empty() || Wear <= rFactors.front().first) return rFactors.empty() ? 1.0 : rFactors.front().second;
        for (IndexType i = 1; i < rFactors.size(); ++i) {
            if (Wear < rFactors[i].first) return rFactors[i - 1].second + (rFactors[i].second - rFactors[i - 1].second) * (Wear - rFactors[i - 1].first) / (rFactors[i].first - rFactors[i - 1].first);
        }
        return rFactors.back().second;
    };

    const std::array<std::unordered_map<IndexType, double>, 2> areas{CalculateNodalAreas(mSlaveConditions), CalculateNodalAreas(mMasterConditions)};
    std::array<std::unordered_map<IndexType, double>, 2> volumes; // Lost volume of each node in one cycle
    std::array<std::unordered_map<IndexType, Node*>, 2> nodes;
    for (IndexType side = 0; side < 2; ++side) {
        for (const auto& rp_condition : side == 0 ? mSlaveConditions : mMasterConditions) {
            for (auto& r_node : rp_condition->GetGeometry()) {
                volumes[side][r_node.Id()] = 0.0;
                nodes[side][r_node.Id()] = &r_node;
            }
        }
    }

    ForEachPoint([&](const GeometryType& rSlave, const GeometryType& rMaster, const auto& rPoint) {
        double pressure = 0.0;
        for (IndexType i = 0; i < rSlave.size(); ++i) {
            pressure += rPoint.SlaveFunctions[i] * rSlave[i].GetValue(CONTACT_PRESSURE);
        }
        if (pressure == 0.0) return;
        const double work = pressure * norm_2(CalculateSlip(rSlave, rMaster, rPoint)) * rPoint.Weight;
        for (IndexType side = 0; side < 2; ++side) {
            const auto& r_geometry = side == 0 ? rSlave : rMaster;
            const auto& r_functions = side == 0 ? rPoint.SlaveFunctions : rPoint.MasterFunctions;
            for (IndexType i = 0; i < r_geometry.size(); ++i) AtomicAdd(volumes[side].at(r_geometry[i].Id()), r_functions[i] * work);
        }
    });

    double largest = 0.0;
    for (IndexType side = 0; side < 2; ++side) {
        for (auto& [id, volume] : volumes[side]) {
            const Node& r_node = *nodes[side][id];
            volume *= (side == 0 ? SlaveCoefficient : MasterCoefficient) * get_factor(r_node.Has(CONTACT_WEAR) ? r_node.GetValue(CONTACT_WEAR) : 0.0);
            largest = std::max(largest, volume / areas[side].at(id));
        }
    }
    const double cycles = MaximumIncrement > 0.0 && largest * Cycles > MaximumIncrement ? MaximumIncrement / largest : Cycles;
    std::array<double, 3> result{cycles, 0.0, 0.0};
    for (IndexType side = 0; side < 2; ++side) {
        for (const auto& [id, volume] : volumes[side]) {
            nodes[side][id]->GetValue(CONTACT_WEAR) += cycles * volume / areas[side].at(id);
            result[1 + side] += cycles * volume;
        }
    }
    return result;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ContactInterfaceUtility::MoveNodesByWear()
{
    KRATOS_TRY

    std::unordered_map<IndexType, std::pair<Node*, array_1d<double, 3>>> normals;
    for (const auto* p_conditions : {&mSlaveConditions, &mMasterConditions}) {
        for (const auto& rp_condition : *p_conditions) {
            auto& r_geometry = rp_condition->GetGeometry();
            const array_1d<double, 3> area_normal = r_geometry.DomainSize() * r_geometry.UnitNormal(0, GeometryData::IntegrationMethod::GI_GAUSS_1);
            for (auto& r_node : r_geometry) {
                auto [it, is_new] = normals.try_emplace(r_node.Id(), &r_node, ZeroVector(3));
                noalias(it->second.second) += area_normal;
            }
        }
    }
    for (auto& [id, r_data] : normals) {
        auto& r_node = *r_data.first;
        if (!r_node.Has(CONTACT_WEAR)) continue;
        const array_1d<double, 3> movement = (-r_node.GetValue(CONTACT_WEAR) / norm_2(r_data.second)) * r_data.second;
        noalias(r_node.Coordinates()) += movement;
        noalias(r_node.GetInitialPosition().Coordinates()) += movement;
        r_node.SetValue(CONTACT_WEAR, 0.0);
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

double ContactInterfaceUtility::CalculateFrictionHeat()
{
    KRATOS_TRY

    const double delta_time = mrSlaveModelPart.GetProcessInfo()[DELTA_TIME];
    KRATOS_ERROR_IF_NOT(delta_time > 0.0) << "The heat of the friction needs DELTA_TIME." << std::endl;
    std::unordered_map<IndexType, std::array<double, 2>> values; // Area in contact, and heat, of each node
    for (const auto& rp_condition : mSlaveConditions) for (const auto& r_node : rp_condition->GetGeometry()) values[r_node.Id()] = {0.0, 0.0};

    ForEachPoint([&](const GeometryType& rSlave, const GeometryType& rMaster, const auto& rPoint) {
        array_1d<double, 3> traction = ZeroVector(3);
        for (IndexType i = 0; i < rSlave.size(); ++i) {
            if (rSlave[i].Is(ACTIVE) && rSlave[i].Has(AUGMENTED_TANGENT_CONTACT_PRESSURE)) noalias(traction) += rPoint.SlaveFunctions[i] * rSlave[i].GetValue(AUGMENTED_TANGENT_CONTACT_PRESSURE);
        }
        const double heat = std::abs(inner_prod(traction, CalculateSlip(rSlave, rMaster, rPoint))) / delta_time;
        for (IndexType i = 0; i < rSlave.size(); ++i) {
            auto& r_values = values.at(rSlave[i].Id());
            AtomicAdd(r_values[0], rPoint.SlaveFunctions[i] * rPoint.Weight);
            AtomicAdd(r_values[1], rPoint.SlaveFunctions[i] * rPoint.Weight * heat);
        }
    });

    double result = 0.0;
    for (const auto& rp_condition : mSlaveConditions) {
        for (auto& r_node : rp_condition->GetGeometry()) {
            const auto& r_values = values.at(r_node.Id());
            r_node.SetValue(FRICTION_HEAT_FLUX, r_values[0] > 0.0 ? r_values[1] / r_values[0] : 0.0);
        }
    }
    for (const auto& r_item : values) result += r_item.second[1];
    return result;

    KRATOS_CATCH("")
}

} // namespace Kratos
