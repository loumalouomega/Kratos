// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Kratos StructuralMechanicsApplication Team
//

// System includes
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <map>
#include <mutex>
#include <sstream>
#include <tuple>
#include <unordered_map>

// External includes

// Project includes
#include "geometries/quadrilateral_2d_4.h"
#include "geometries/quadrilateral_2d_8.h"
#include "geometries/quadrilateral_2d_9.h"
#include "geometries/triangle_2d_3.h"
#include "geometries/triangle_2d_6.h"
#include "includes/variables.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_utilities/beam_cross_section.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

namespace
{
using CacheKey = std::tuple<const Properties*, std::string, int, bool>;

std::mutex g_section_mesh_cache_mutex;
std::map<CacheKey, std::shared_ptr<const BeamCrossSection::SectionMeshData>> g_section_mesh_cache;

// 3D Voigt order in Kratos: [xx(0), yy(1), zz(2), xy(3), yz(4), xz(5)]
constexpr std::array<std::size_t, 3> g_active_indices = {0, 3, 5};
constexpr std::array<std::size_t, 3> g_lateral_indices = {1, 2, 4};

std::string EnsureMdpaExtension(const std::string& rFileName)
{
    const std::string ext = ".mdpa";
    if (rFileName.size() >= ext.size() &&
        rFileName.compare(rFileName.size() - ext.size(), ext.size(), ext) == 0) {
        return rFileName;
    }
    return rFileName + ext;
}

std::string TrimLine(const std::string& rLine)
{
    // Strip // comments
    const auto comment_pos = rLine.find("//");
    std::string s = (comment_pos != std::string::npos) ? rLine.substr(0, comment_pos) : rLine;
    const auto first = s.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return "";
    const auto last = s.find_last_not_of(" \t\r\n");
    return s.substr(first, last - first + 1);
}

struct RawMdpaEntity
{
    std::size_t Id = 0;
    std::size_t PropId = 0;
    std::vector<std::size_t> NodeIds;
};

Geometry<Node>::Pointer Create2DGeometryFromNodes(const std::vector<Node::Pointer>& rNodes)
{
    switch (rNodes.size()) {
        case 3:
            return Kratos::make_shared<Triangle2D3<Node>>(rNodes[0], rNodes[1], rNodes[2]);
        case 4:
            return Kratos::make_shared<Quadrilateral2D4<Node>>(rNodes[0], rNodes[1], rNodes[2], rNodes[3]);
        case 6:
            return Kratos::make_shared<Triangle2D6<Node>>(rNodes[0], rNodes[1], rNodes[2], rNodes[3], rNodes[4], rNodes[5]);
        case 8:
            return Kratos::make_shared<Quadrilateral2D8<Node>>(rNodes[0], rNodes[1], rNodes[2], rNodes[3], rNodes[4], rNodes[5], rNodes[6], rNodes[7]);
        case 9:
            return Kratos::make_shared<Quadrilateral2D9<Node>>(rNodes[0], rNodes[1], rNodes[2], rNodes[3], rNodes[4], rNodes[5], rNodes[6], rNodes[7], rNodes[8]);
        default:
            KRATOS_ERROR << "BeamCrossSection: Unsupported 2D section geometry with "
                         << rNodes.size() << " nodes. Supported: 3, 4, 6, 8, 9." << std::endl;
    }
}

double ComputeVonMises3D(const array_1d<double, 6>& rStress)
{
    const double sxx = rStress[0];
    const double syy = rStress[1];
    const double szz = rStress[2];
    const double sxy = rStress[3];
    const double syz = rStress[4];
    const double sxz = rStress[5];
    const double d1 = sxx - syy;
    const double d2 = syy - szz;
    const double d3 = szz - sxx;
    return std::sqrt(0.5 * (d1 * d1 + d2 * d2 + d3 * d3) + 3.0 * (sxy * sxy + syz * syz + sxz * sxz));
}
} // anonymous namespace

/***********************************************************************************/
/***********************************************************************************/

BeamCrossSection::BeamCrossSection(const BeamCrossSection& rOther)
    : mpMeshData(rOther.mpMeshData),
      mLateralStrains(rOther.mLateralStrains),
      mCommittedLateralStrains(rOther.mCommittedLateralStrains),
      mFiberStresses(rOther.mFiberStresses),
      mFiberStrains(rOther.mFiberStrains),
      mLastGeneralizedStress(rOther.mLastGeneralizedStress),
      mLastGeneralizedStrain(rOther.mLastGeneralizedStrain),
      mInitialElasticStiffness(rOther.mInitialElasticStiffness),
      mTorsionCorrectionFactor(rOther.mTorsionCorrectionFactor),
      mShearCorrectionFactorY(rOther.mShearCorrectionFactorY),
      mShearCorrectionFactorZ(rOther.mShearCorrectionFactorZ),
      mMeshFileName(rOther.mMeshFileName),
      mIntegrationOrder(rOther.mIntegrationOrder),
      mCenterAtCentroid(rOther.mCenterAtCentroid)
{
    mConstitutiveLaws.resize(rOther.mConstitutiveLaws.size());
    for (IndexType i = 0; i < rOther.mConstitutiveLaws.size(); ++i) {
        if (rOther.mConstitutiveLaws[i] != nullptr) {
            mConstitutiveLaws[i] = rOther.mConstitutiveLaws[i]->Clone();
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

BeamCrossSection& BeamCrossSection::operator=(const BeamCrossSection& rOther)
{
    if (this != &rOther) {
        mpMeshData = rOther.mpMeshData;
        mLateralStrains = rOther.mLateralStrains;
        mCommittedLateralStrains = rOther.mCommittedLateralStrains;
        mFiberStresses = rOther.mFiberStresses;
        mFiberStrains = rOther.mFiberStrains;
        mInitialElasticStiffness = rOther.mInitialElasticStiffness;
        mTorsionCorrectionFactor = rOther.mTorsionCorrectionFactor;
        mShearCorrectionFactorY = rOther.mShearCorrectionFactorY;
        mShearCorrectionFactorZ = rOther.mShearCorrectionFactorZ;
        mMeshFileName = rOther.mMeshFileName;
        mIntegrationOrder = rOther.mIntegrationOrder;
        mCenterAtCentroid = rOther.mCenterAtCentroid;

        mConstitutiveLaws.resize(rOther.mConstitutiveLaws.size());
        for (IndexType i = 0; i < rOther.mConstitutiveLaws.size(); ++i) {
            if (rOther.mConstitutiveLaws[i] != nullptr) {
                mConstitutiveLaws[i] = rOther.mConstitutiveLaws[i]->Clone();
            }
        }
    }
    return *this;
}

/***********************************************************************************/
/***********************************************************************************/

BeamCrossSection::Pointer BeamCrossSection::Clone() const
{
    return Kratos::make_shared<BeamCrossSection>(*this);
}

/***********************************************************************************/
/***********************************************************************************/

GeometryData::IntegrationMethod BeamCrossSection::IntegrationMethodFromOrder(const int Order)
{
    switch (Order) {
        case 1: return GeometryData::IntegrationMethod::GI_GAUSS_1;
        case 2: return GeometryData::IntegrationMethod::GI_GAUSS_2;
        case 3: return GeometryData::IntegrationMethod::GI_GAUSS_3;
        case 4: return GeometryData::IntegrationMethod::GI_GAUSS_4;
        case 5: return GeometryData::IntegrationMethod::GI_GAUSS_5;
        default:
            KRATOS_ERROR << "Unsupported BEAM_SECTION_INTEGRATION_ORDER: " << Order
                         << ". Supported values are 1 to 5." << std::endl;
    }
}

/***********************************************************************************/
/***********************************************************************************/

std::shared_ptr<const BeamCrossSection::SectionMeshData> BeamCrossSection::GetOrCreateMeshData(
    const Properties& rProperties,
    const std::string& rMeshFileName,
    const int IntegrationOrder,
    const bool CenterAtCentroid
)
{
    const CacheKey key(&rProperties, rMeshFileName, IntegrationOrder, CenterAtCentroid);
    std::lock_guard<std::mutex> lock(g_section_mesh_cache_mutex);
    auto it = g_section_mesh_cache.find(key);
    if (it != g_section_mesh_cache.end()) {
        return it->second;
    }

    auto p_data = BuildMeshData(rProperties, rMeshFileName, IntegrationOrder, CenterAtCentroid);
    g_section_mesh_cache.emplace(key, p_data);
    return p_data;
}

/***********************************************************************************/
/***********************************************************************************/

std::shared_ptr<const BeamCrossSection::SectionMeshData> BeamCrossSection::BuildMeshData(
    const Properties& rProperties,
    const std::string& rMeshFileName,
    const int IntegrationOrder,
    const bool CenterAtCentroid
)
{
    KRATOS_TRY

    auto p_data = std::make_shared<SectionMeshData>();
    p_data->mMeshFileName = rMeshFileName;
    p_data->mIntegrationOrder = IntegrationOrder;
    p_data->mCenterAtCentroid = CenterAtCentroid;

    // 1. Open and parse the 2D section .mdpa file directly (OpenMP-safe inside Element::Initialize)
    const std::string file_path = EnsureMdpaExtension(rMeshFileName);
    std::ifstream in(file_path);
    KRATOS_ERROR_IF_NOT(in.is_open())
        << "BeamCrossSection: Could not open section mesh file '" << file_path << "'." << std::endl;

    std::unordered_map<IndexType, IndexType> node_id_to_index;
    std::vector<Node::Pointer> kratos_nodes;
    std::vector<RawMdpaEntity> elements;
    std::vector<RawMdpaEntity> conditions;
    std::vector<RawMdpaEntity> geometries;
    std::unordered_map<IndexType, std::string> elem_id_to_smp;
    std::unordered_map<IndexType, std::string> cond_id_to_smp;
    std::unordered_map<IndexType, std::string> geom_id_to_smp;

    std::string raw_line;
    std::string current_smp;
    enum class BlockState { None, Nodes, Elements, Conditions, Geometries, SmpElements, SmpConditions, SmpGeometries };
    BlockState state = BlockState::None;

    while (std::getline(in, raw_line)) {
        const std::string line = TrimLine(raw_line);
        if (line.empty()) continue;

        if (line.rfind("Begin Nodes", 0) == 0) {
            state = BlockState::Nodes;
            continue;
        } else if (line.rfind("End Nodes", 0) == 0) {
            state = BlockState::None;
            continue;
        } else if (line.rfind("Begin Elements", 0) == 0) {
            state = BlockState::Elements;
            continue;
        } else if (line.rfind("End Elements", 0) == 0) {
            state = BlockState::None;
            continue;
        } else if (line.rfind("Begin Conditions", 0) == 0) {
            state = BlockState::Conditions;
            continue;
        } else if (line.rfind("End Conditions", 0) == 0) {
            state = BlockState::None;
            continue;
        } else if (line.rfind("Begin Geometries", 0) == 0) {
            state = BlockState::Geometries;
            continue;
        } else if (line.rfind("End Geometries", 0) == 0) {
            state = BlockState::None;
            continue;
        } else if (line.rfind("Begin SubModelPart ", 0) == 0) {
            std::istringstream iss(line);
            std::string kw1, kw2, smp_name;
            iss >> kw1 >> kw2 >> smp_name;
            current_smp = smp_name;
            if (!smp_name.empty() &&
                std::find(p_data->mSubModelPartNames.begin(), p_data->mSubModelPartNames.end(), smp_name) == p_data->mSubModelPartNames.end()) {
                p_data->mSubModelPartNames.push_back(smp_name);
            }
            continue;
        } else if (line.rfind("End SubModelPart", 0) == 0 && line == "End SubModelPart") {
            current_smp.clear();
            state = BlockState::None;
            continue;
        } else if (line.rfind("Begin SubModelPartElements", 0) == 0) {
            state = BlockState::SmpElements;
            continue;
        } else if (line.rfind("End SubModelPartElements", 0) == 0) {
            state = BlockState::None;
            continue;
        } else if (line.rfind("Begin SubModelPartConditions", 0) == 0) {
            state = BlockState::SmpConditions;
            continue;
        } else if (line.rfind("End SubModelPartConditions", 0) == 0) {
            state = BlockState::None;
            continue;
        } else if (line.rfind("Begin SubModelPartGeometries", 0) == 0) {
            state = BlockState::SmpGeometries;
            continue;
        } else if (line.rfind("End SubModelPartGeometries", 0) == 0) {
            state = BlockState::None;
            continue;
        } else if (line.rfind("Begin ", 0) == 0 || line.rfind("End ", 0) == 0) {
            state = BlockState::None;
            continue;
        }

        std::istringstream iss(line);
        if (state == BlockState::Nodes) {
            IndexType id = 0;
            double x = 0.0, y = 0.0, z = 0.0;
            if (iss >> id >> x >> y >> z) {
                const IndexType idx = p_data->mNodes.size();
                node_id_to_index[id] = idx;
                SectionNode sec_node;
                sec_node.Id = id;
                sec_node.Y = x; // XY plane -> beam local (y, z)
                sec_node.Z = y;
                p_data->mNodes.push_back(sec_node);
                kratos_nodes.push_back(Kratos::make_intrusive<Node>(id, x, y, 0.0));
            }
        } else if (state == BlockState::Elements || state == BlockState::Conditions) {
            RawMdpaEntity ent;
            if (iss >> ent.Id >> ent.PropId) {
                IndexType nid = 0;
                while (iss >> nid) {
                    ent.NodeIds.push_back(nid);
                }
                if (!ent.NodeIds.empty()) {
                    if (state == BlockState::Elements) {
                        elements.push_back(std::move(ent));
                    } else {
                        conditions.push_back(std::move(ent));
                    }
                }
            }
        } else if (state == BlockState::Geometries) {
            RawMdpaEntity ent;
            if (iss >> ent.Id) {
                IndexType nid = 0;
                while (iss >> nid) {
                    ent.NodeIds.push_back(nid);
                }
                if (!ent.NodeIds.empty()) {
                    geometries.push_back(std::move(ent));
                }
            }
        } else if (state == BlockState::SmpElements && !current_smp.empty()) {
            IndexType id = 0;
            if (iss >> id) elem_id_to_smp[id] = current_smp;
        } else if (state == BlockState::SmpConditions && !current_smp.empty()) {
            IndexType id = 0;
            if (iss >> id) cond_id_to_smp[id] = current_smp;
        } else if (state == BlockState::SmpGeometries && !current_smp.empty()) {
            IndexType id = 0;
            if (iss >> id) geom_id_to_smp[id] = current_smp;
        }
    }

    KRATOS_ERROR_IF(p_data->mNodes.empty())
        << "BeamCrossSection: Section mesh '" << rMeshFileName << "' contains no nodes." << std::endl;

    // 2. Build sub-properties lookup maps (by IDENTIFIER / SubModelPart name and by Properties ID)
    std::unordered_map<std::string, IndexType> name_to_prop_idx;
    std::unordered_map<IndexType, IndexType> id_to_prop_idx;
    const auto& r_sub_props = rProperties.GetSubProperties();
    for (auto it = r_sub_props.ptr_begin(); it != r_sub_props.ptr_end(); ++it) {
        const Properties::Pointer p_sub = *it;
        const IndexType prop_idx = p_data->mFiberPropertiesList.size();
        p_data->mFiberPropertiesList.push_back(p_sub);
        id_to_prop_idx[p_sub->Id()] = prop_idx;
        if (p_sub->Has(IDENTIFIER)) {
            const std::string& r_ident = p_sub->GetValue(IDENTIFIER);
            if (!r_ident.empty()) {
                name_to_prop_idx[r_ident] = prop_idx;
            }
        }
    }

    auto get_or_add_parent_fallback = [&]() -> IndexType {
        for (IndexType i = 0; i < p_data->mFiberPropertiesList.size(); ++i) {
            if (p_data->mFiberPropertiesList[i]->Id() == rProperties.Id()) {
                return i;
            }
        }
        const IndexType idx = p_data->mFiberPropertiesList.size();
        p_data->mFiberPropertiesList.push_back(Kratos::make_shared<Properties>(rProperties));
        return idx;
    };

    const auto int_method = IntegrationMethodFromOrder(IntegrationOrder);

    const auto& r_entities = !elements.empty() ? elements
                           : (!conditions.empty() ? conditions : geometries);
    const auto& r_smp_lookup = !elements.empty() ? elem_id_to_smp
                             : (!conditions.empty() ? cond_id_to_smp : geom_id_to_smp);

    KRATOS_ERROR_IF(r_entities.empty())
        << "BeamCrossSection: Section mesh '" << rMeshFileName
        << "' contains no elements, conditions, or geometries." << std::endl;

    for (const auto& r_ent : r_entities) {
        const auto it_smp = r_smp_lookup.find(r_ent.Id);
        const std::string smp_name = (it_smp != r_smp_lookup.end()) ? it_smp->second : "";

        // Resolve property index: first by SubModelPart name (IDENTIFIER), then by Properties ID, then fallback
        IndexType prop_idx = 0;
        bool found_prop = false;
        if (!smp_name.empty()) {
            auto it_name = name_to_prop_idx.find(smp_name);
            if (it_name != name_to_prop_idx.end()) {
                prop_idx = it_name->second;
                found_prop = true;
            }
        }
        if (!found_prop) {
            auto it_id = id_to_prop_idx.find(r_ent.PropId);
            if (it_id != id_to_prop_idx.end()) {
                prop_idx = it_id->second;
                found_prop = true;
            }
        }
        if (!found_prop) {
            if (p_data->mFiberPropertiesList.size() == 1) {
                prop_idx = 0;
            } else {
                KRATOS_ERROR_IF(!r_sub_props.empty())
                    << "BeamCrossSection: Could not match section entity ID " << r_ent.Id
                    << " (SubModelPart: '" << smp_name << "', Properties ID: " << r_ent.PropId
                    << ") to any SubProperties entry. Assign IDENTIFIER matching the SubModelPart name "
                    << "or match the Properties ID." << std::endl;
                prop_idx = get_or_add_parent_fallback();
            }
        }

        const IndexType sec_elem_idx = p_data->mElements.size();
        SectionElement sec_elem;
        sec_elem.Id = r_ent.Id;
        sec_elem.PropertyIndex = prop_idx;
        sec_elem.SubModelPartName = smp_name;
        sec_elem.NodeIndices.reserve(r_ent.NodeIds.size());

        std::vector<Node::Pointer> geom_nodes;
        geom_nodes.reserve(r_ent.NodeIds.size());
        for (const IndexType nid : r_ent.NodeIds) {
            const auto it_n = node_id_to_index.find(nid);
            KRATOS_ERROR_IF(it_n == node_id_to_index.end())
                << "BeamCrossSection: Section entity ID " << r_ent.Id
                << " references unknown node ID " << nid << "." << std::endl;
            sec_elem.NodeIndices.push_back(it_n->second);
            geom_nodes.push_back(kratos_nodes[it_n->second]);
        }
        p_data->mElements.push_back(sec_elem);

        auto p_geom = Create2DGeometryFromNodes(geom_nodes);
        const auto& r_ips = p_geom->IntegrationPoints(int_method);
        const Matrix& r_N_container = p_geom->ShapeFunctionsValues(int_method);
        Vector det_J;
        p_geom->DeterminantOfJacobian(det_J, int_method);

        for (IndexType ip = 0; ip < r_ips.size(); ++ip) {
            const double area_weight = r_ips[ip].Weight() * std::abs(det_J[ip]);
            double y_gp = 0.0;
            double z_gp = 0.0;
            for (IndexType n = 0; n < p_geom->size(); ++n) {
                const double N_val = r_N_container(ip, n);
                y_gp += N_val * (*p_geom)[n].X0();
                z_gp += N_val * (*p_geom)[n].Y0();
            }

            FiberPoint fp;
            fp.Y = y_gp;
            fp.Z = z_gp;
            fp.AreaWeight = area_weight;
            fp.PropertyIndex = prop_idx;
            fp.SectionElementIndex = sec_elem_idx;
            p_data->mFibers.push_back(fp);
        }
    }

    KRATOS_ERROR_IF(p_data->mFibers.empty())
        << "BeamCrossSection: No integration points generated from section mesh '" << rMeshFileName << "'." << std::endl;

    // 3. Compute total area and geometric centroid
    double total_area = 0.0;
    double sum_y = 0.0;
    double sum_z = 0.0;
    for (const auto& r_fp : p_data->mFibers) {
        total_area += r_fp.AreaWeight;
        sum_y += r_fp.Y * r_fp.AreaWeight;
        sum_z += r_fp.Z * r_fp.AreaWeight;
    }
    KRATOS_ERROR_IF(total_area <= 0.0)
        << "BeamCrossSection: Computed cross-section area is non-positive (" << total_area << ")." << std::endl;

    p_data->mTotalArea = total_area;
    p_data->mCentroidY = sum_y / total_area;
    p_data->mCentroidZ = sum_z / total_area;

    // Optionally shift nodes and fibers to the geometric centroid
    if (CenterAtCentroid) {
        for (auto& r_node : p_data->mNodes) {
            r_node.Y -= p_data->mCentroidY;
            r_node.Z -= p_data->mCentroidZ;
        }
        for (auto& r_fp : p_data->mFibers) {
            r_fp.Y -= p_data->mCentroidY;
            r_fp.Z -= p_data->mCentroidZ;
        }
        p_data->mCentroidY = 0.0;
        p_data->mCentroidZ = 0.0;
    }

    // 4. Compute moments of inertia and mass/rotary inertia per unit length
    double Iy = 0.0;
    double Iz = 0.0;
    double Iyz = 0.0;
    double mass_per_len = 0.0;
    double rot_Iy = 0.0;
    double rot_Iz = 0.0;

    for (const auto& r_fp : p_data->mFibers) {
        const double w = r_fp.AreaWeight;
        const double y = r_fp.Y;
        const double z = r_fp.Z;
        Iy += z * z * w;
        Iz += y * y * w;
        Iyz += y * z * w;

        const auto& r_fprops = *(p_data->mFiberPropertiesList[r_fp.PropertyIndex]);
        const double rho = r_fprops.Has(DENSITY) ? r_fprops[DENSITY]
                         : (rProperties.Has(DENSITY) ? rProperties[DENSITY] : 0.0);
        mass_per_len += rho * w;
        rot_Iy += rho * z * z * w;
        rot_Iz += rho * y * y * w;
    }

    p_data->mIy = Iy;
    p_data->mIz = Iz;
    p_data->mIyz = Iyz;
    p_data->mMassPerUnitLength = mass_per_len;
    p_data->mRotaryInertiaY = rot_Iy;
    p_data->mRotaryInertiaZ = rot_Iz;

    return p_data;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void BeamCrossSection::Initialize(
    const Properties& rProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues
)
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(rProperties.Has(BEAM_SECTION_MESH_FILE))
        << "BeamCrossSection: Properties ID " << rProperties.Id()
        << " does not define BEAM_SECTION_MESH_FILE." << std::endl;

    mMeshFileName = rProperties[BEAM_SECTION_MESH_FILE];
    mIntegrationOrder = rProperties.Has(BEAM_SECTION_INTEGRATION_ORDER)
                        ? rProperties[BEAM_SECTION_INTEGRATION_ORDER] : 2;
    mCenterAtCentroid = rProperties.Has(BEAM_SECTION_CENTER_AT_CENTROID)
                        ? rProperties[BEAM_SECTION_CENTER_AT_CENTROID] : false;
    mTorsionCorrectionFactor = rProperties.Has(BEAM_SECTION_TORSION_CORRECTION_FACTOR)
                        ? rProperties[BEAM_SECTION_TORSION_CORRECTION_FACTOR] : 1.0;
    mShearCorrectionFactorY = rProperties.Has(BEAM_SECTION_SHEAR_CORRECTION_FACTOR_Y)
                        ? rProperties[BEAM_SECTION_SHEAR_CORRECTION_FACTOR_Y] : 1.0;
    mShearCorrectionFactorZ = rProperties.Has(BEAM_SECTION_SHEAR_CORRECTION_FACTOR_Z)
                        ? rProperties[BEAM_SECTION_SHEAR_CORRECTION_FACTOR_Z] : 1.0;

    mpMeshData = GetOrCreateMeshData(rProperties, mMeshFileName, mIntegrationOrder, mCenterAtCentroid);

    const SizeType num_fibers = mpMeshData->mFibers.size();
    mConstitutiveLaws.resize(num_fibers);
    mLateralStrains.assign(num_fibers, ZeroVector(3));
    mCommittedLateralStrains.assign(num_fibers, ZeroVector(3));
    mFiberStresses.assign(num_fibers, ZeroVector(6));
    mFiberStrains.assign(num_fibers, ZeroVector(6));

    for (IndexType i = 0; i < num_fibers; ++i) {
        const auto& r_fp = mpMeshData->mFibers[i];
        const auto& r_fprops = *(mpMeshData->mFiberPropertiesList[r_fp.PropertyIndex]);
        KRATOS_ERROR_IF_NOT(r_fprops.Has(CONSTITUTIVE_LAW) && r_fprops[CONSTITUTIVE_LAW] != nullptr)
            << "BeamCrossSection: Fiber Properties ID " << r_fprops.Id()
            << " does not define a 3D CONSTITUTIVE_LAW." << std::endl;

        KRATOS_ERROR_IF(r_fprops.Id() == rProperties.Id() && rProperties.GetSubProperties().empty())
            << "BeamCrossSection: Properties ID " << rProperties.Id()
            << " has no 'sub_properties' defined for the 3D fiber constitutive laws. "
            << "Ensure 'sub_properties' is a sibling of 'Material' in materials.json." << std::endl;

        mConstitutiveLaws[i] = r_fprops[CONSTITUTIVE_LAW]->Clone();
        KRATOS_ERROR_IF(mConstitutiveLaws[i]->GetStrainSize() != 6)
            << "BeamCrossSection: Fiber Properties ID " << r_fprops.Id()
            << " must specify a 3D constitutive law (strain size 6), got "
            << mConstitutiveLaws[i]->GetStrainSize() << "." << std::endl;

        mConstitutiveLaws[i]->InitializeMaterial(r_fprops, rElementGeometry, rShapeFunctionsValues);
    }

    ComputeInitialElasticStiffness(rElementGeometry);

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void BeamCrossSection::BuildKinematicMatrix(
    const double Y,
    const double Z,
    BoundedMatrix<double, 3, 6>& rH
)
{
    // Generalized strain vector: [eps_x(0), kappa_x(1), kappa_y(2), kappa_z(3), gamma_xy(4), gamma_xz(5)]
    // Active 3D fiber strain:    [eps_xx(0), gamma_xy(1), gamma_xz(2)]
    // Kratos Timoshenko beam convention (kappa_y = +w'', kappa_z = +v'' concave toward +z, +y):
    //   eps_xx(y, z)   = eps_x - z * kappa_y - y * kappa_z
    //   gamma_xy(y, z) = gamma_xy - z * kappa_x
    //   gamma_xz(y, z) = gamma_xz + y * kappa_x
    rH.clear();
    rH(0, 0) =  1.0;
    rH(0, 2) = -Z;
    rH(0, 3) = -Y;

    rH(1, 1) = -Z;
    rH(1, 4) =  1.0;

    rH(2, 1) =  Y;
    rH(2, 5) =  1.0;
}

/***********************************************************************************/
/***********************************************************************************/

void BeamCrossSection::CondenseFiber3D(
    const IndexType FiberIndex,
    const array_1d<double, 3>& rActiveStrain,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rProcessInfo,
    const bool ComputeTangent,
    array_1d<double, 3>& rActiveStress,
    BoundedMatrix<double, 3, 3>& rCondensedTangent
)
{
    const auto& r_fp = mpMeshData->mFibers[FiberIndex];
    const auto& r_fprops = *(mpMeshData->mFiberPropertiesList[r_fp.PropertyIndex]);
    auto& r_cl = *(mConstitutiveLaws[FiberIndex]);

    // Start Newton-Raphson from the last converged/trial lateral strains
    array_1d<double, 3> eps_b = mLateralStrains[FiberIndex];

    Vector strain_3d(6, 0.0);
    Vector stress_3d(6, 0.0);
    Matrix C_3d(6, 6, 0.0);
    Matrix F_3d = IdentityMatrix(3);

    ConstitutiveLaw::Parameters cl_params(rElementGeometry, r_fprops, rProcessInfo);
    cl_params.GetOptions().Set(ConstitutiveLaw::USE_ELEMENT_PROVIDED_STRAIN, true);
    cl_params.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
    cl_params.GetOptions().Set(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR, true);
    cl_params.SetStrainVector(strain_3d);
    cl_params.SetStressVector(stress_3d);
    cl_params.SetConstitutiveMatrix(C_3d);
    cl_params.SetDeformationGradientF(F_3d);
    cl_params.SetDeterminantF(1.0);

    BoundedMatrix<double, 3, 3> C_bb, C_bb_inv;
    array_1d<double, 3> sigma_b, delta_eps_b;

    constexpr IndexType max_iterations = 25;
    constexpr double rel_tol = 1.0e-10;
    constexpr double abs_tol = 1.0e-12;

    for (IndexType iter = 0; iter < max_iterations; ++iter) {
        for (IndexType k = 0; k < 3; ++k) {
            strain_3d[g_active_indices[k]] = rActiveStrain[k];
            strain_3d[g_lateral_indices[k]] = eps_b[k];
        }

        r_cl.CalculateMaterialResponseCauchy(cl_params);

        double norm_a = 0.0;
        double norm_b = 0.0;
        for (IndexType k = 0; k < 3; ++k) {
            rActiveStress[k] = stress_3d[g_active_indices[k]];
            sigma_b[k] = stress_3d[g_lateral_indices[k]];
            norm_a += rActiveStress[k] * rActiveStress[k];
            norm_b += sigma_b[k] * sigma_b[k];
        }
        norm_a = std::sqrt(norm_a);
        norm_b = std::sqrt(norm_b);

        for (IndexType i = 0; i < 3; ++i) {
            for (IndexType j = 0; j < 3; ++j) {
                C_bb(i, j) = C_3d(g_lateral_indices[i], g_lateral_indices[j]);
            }
        }

        double det = 0.0;
        MathUtils<double>::InvertMatrix3(C_bb, C_bb_inv, det);
        KRATOS_ERROR_IF(std::abs(det) < 1.0e-30)
            << "BeamCrossSection: Singular lateral constitutive submatrix C_bb at fiber "
            << FiberIndex << " (det = " << det << ")." << std::endl;

        if (norm_b <= std::max(abs_tol, rel_tol * norm_a)) {
            break;
        }

        noalias(delta_eps_b) = prod(C_bb_inv, sigma_b);
        noalias(eps_b) -= delta_eps_b;

        if (iter == max_iterations - 1) {
            KRATOS_WARNING("BeamCrossSection")
                << "Local lateral-stress condensation did not converge within "
                << max_iterations << " iterations at fiber " << FiberIndex
                << " (residual = " << norm_b << ")." << std::endl;
        }
    }

    // Store updated trial lateral strains and full 3D stress/strain for post-processing
    mLateralStrains[FiberIndex] = eps_b;
    for (IndexType k = 0; k < 6; ++k) {
        mFiberStrains[FiberIndex][k] = strain_3d[k];
        mFiberStresses[FiberIndex][k] = stress_3d[k];
    }

    if (ComputeTangent) {
        BoundedMatrix<double, 3, 3> C_aa, C_ab, C_ba, temp;
        for (IndexType i = 0; i < 3; ++i) {
            for (IndexType j = 0; j < 3; ++j) {
                C_aa(i, j) = C_3d(g_active_indices[i], g_active_indices[j]);
                C_ab(i, j) = C_3d(g_active_indices[i], g_lateral_indices[j]);
                C_ba(i, j) = C_3d(g_lateral_indices[i], g_active_indices[j]);
            }
        }
        noalias(temp) = prod(C_ab, C_bb_inv);
        noalias(rCondensedTangent) = C_aa - prod(temp, C_ba);
    }
}

/***********************************************************************************/
/***********************************************************************************/

void BeamCrossSection::ComputeInitialElasticStiffness(const GeometryType& rElementGeometry)
{
    ProcessInfo dummy_process_info;
    BoundedMatrix<double, 6, 6> C_init = ZeroMatrix(6, 6);
    BoundedMatrix<double, 3, 6> H;
    BoundedMatrix<double, 3, 3> C_red;
    BoundedMatrix<double, 6, 3> HtCred;
    array_1d<double, 3> zero_strain = ZeroVector(3);
    array_1d<double, 3> stress_a = ZeroVector(3);

    const SizeType num_fibers = mpMeshData->mFibers.size();
    for (IndexType i = 0; i < num_fibers; ++i) {
        const auto& r_fp = mpMeshData->mFibers[i];
        CondenseFiber3D(i, zero_strain, rElementGeometry, dummy_process_info, true, stress_a, C_red);
        BuildKinematicMatrix(r_fp.Y, r_fp.Z, H);
        noalias(HtCred) = prod(trans(H), C_red);
        noalias(C_init) += r_fp.AreaWeight * prod(HtCred, H);
    }

    // Apply torsion and shear correction factors to initial stiffness
    const std::array<double, 6> factors = {
        1.0,
        std::sqrt(mTorsionCorrectionFactor),
        1.0,
        1.0,
        std::sqrt(mShearCorrectionFactorY),
        std::sqrt(mShearCorrectionFactorZ)
    };
    for (IndexType i = 0; i < 6; ++i) {
        for (IndexType j = 0; j < 6; ++j) {
            C_init(i, j) *= factors[i] * factors[j];
        }
    }

    mInitialElasticStiffness = C_init;

    // Reset trial lateral strains back to zero after initial elastic probe
    std::fill(mLateralStrains.begin(), mLateralStrains.end(), ZeroVector(3));
    std::fill(mFiberStresses.begin(), mFiberStresses.end(), ZeroVector(6));
    std::fill(mFiberStrains.begin(), mFiberStrains.end(), ZeroVector(6));
}

/***********************************************************************************/
/***********************************************************************************/

void BeamCrossSection::CalculateSectionResponse(
    ConstitutiveLaw::Parameters& rValues,
    const bool Is2D
)
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(IsInitialized())
        << "BeamCrossSection::CalculateSectionResponse called before Initialize()." << std::endl;

    const auto& r_options = rValues.GetOptions();
    const bool compute_stress = r_options.Is(ConstitutiveLaw::COMPUTE_STRESS);
    const bool compute_tangent = r_options.Is(ConstitutiveLaw::COMPUTE_CONSTITUTIVE_TENSOR);

    const Vector& r_input_strain = rValues.GetStrainVector();
    array_1d<double, 6> gen_strain = ZeroVector(6);

    if (Is2D) {
        KRATOS_ERROR_IF(r_input_strain.size() != 3)
            << "BeamCrossSection (2D): Expected strain vector of size 3, got " << r_input_strain.size() << std::endl;
        // 2D Timoshenko generalized strain: [eps_x(0), kappa_z(1), gamma_xy(2)]
        gen_strain[0] = r_input_strain[0];
        gen_strain[3] = r_input_strain[1];
        gen_strain[4] = r_input_strain[2];
    } else {
        KRATOS_ERROR_IF(r_input_strain.size() != 6)
            << "BeamCrossSection (3D): Expected strain vector of size 6, got " << r_input_strain.size() << std::endl;
        for (IndexType i = 0; i < 6; ++i) {
            gen_strain[i] = r_input_strain[i];
        }
    }

    // Store unscaled generalized strain for post-processing
    mLastGeneralizedStrain = gen_strain;

    // Apply sqrt of correction factors symmetrically to strains/stresses/tangent
    const std::array<double, 6> factors = {
        1.0,
        std::sqrt(mTorsionCorrectionFactor),
        1.0,
        1.0,
        std::sqrt(mShearCorrectionFactorY),
        std::sqrt(mShearCorrectionFactorZ)
    };
    for (IndexType i = 0; i < 6; ++i) {
        gen_strain[i] *= factors[i];
    }

    array_1d<double, 6> gen_stress = ZeroVector(6);
    BoundedMatrix<double, 6, 6> gen_tangent = ZeroMatrix(6, 6);

    BoundedMatrix<double, 3, 6> H;
    BoundedMatrix<double, 3, 3> C_red;
    BoundedMatrix<double, 6, 3> HtCred;
    array_1d<double, 3> active_strain;
    array_1d<double, 3> active_stress;

    const auto& r_element_geometry = rValues.GetElementGeometry();
    const auto& r_process_info = rValues.GetProcessInfo();
    const SizeType num_fibers = mpMeshData->mFibers.size();

    for (IndexType i = 0; i < num_fibers; ++i) {
        const auto& r_fp = mpMeshData->mFibers[i];
        BuildKinematicMatrix(r_fp.Y, r_fp.Z, H);
        noalias(active_strain) = prod(H, gen_strain);

        CondenseFiber3D(i, active_strain, r_element_geometry, r_process_info, compute_tangent, active_stress, C_red);

        noalias(gen_stress) += r_fp.AreaWeight * prod(trans(H), active_stress);
        if (compute_tangent) {
            noalias(HtCred) = prod(trans(H), C_red);
            noalias(gen_tangent) += r_fp.AreaWeight * prod(HtCred, H);
        }
    }

    // Apply correction factors to generalized stress and tangent
    for (IndexType i = 0; i < 6; ++i) {
        gen_stress[i] *= factors[i];
    }
    mLastGeneralizedStress = gen_stress;

    if (compute_tangent) {
        for (IndexType i = 0; i < 6; ++i) {
            for (IndexType j = 0; j < 6; ++j) {
                gen_tangent(i, j) *= factors[i] * factors[j];
            }
        }
    }

    if (Is2D) {
        constexpr std::array<IndexType, 3> map_2d = {0, 3, 4};
        if (compute_stress) {
            auto& r_out_stress = rValues.GetStressVector();
            if (r_out_stress.size() != 3) {
                r_out_stress.resize(3, false);
            }
            for (IndexType i = 0; i < 3; ++i) {
                r_out_stress[i] = gen_stress[map_2d[i]];
            }
        }
        if (compute_tangent) {
            auto& r_out_C = rValues.GetConstitutiveMatrix();
            if (r_out_C.size1() != 3 || r_out_C.size2() != 3) {
                r_out_C.resize(3, 3, false);
            }
            for (IndexType i = 0; i < 3; ++i) {
                for (IndexType j = 0; j < 3; ++j) {
                    r_out_C(i, j) = gen_tangent(map_2d[i], map_2d[j]);
                }
            }
        }
    } else {
        if (compute_stress) {
            auto& r_out_stress = rValues.GetStressVector();
            if (r_out_stress.size() != 6) {
                r_out_stress.resize(6, false);
            }
            noalias(r_out_stress) = gen_stress;
        }
        if (compute_tangent) {
            auto& r_out_C = rValues.GetConstitutiveMatrix();
            if (r_out_C.size1() != 6 || r_out_C.size2() != 6) {
                r_out_C.resize(6, 6, false);
            }
            noalias(r_out_C) = gen_tangent;
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void BeamCrossSection::InitializeSolutionStep(
    const Properties& rProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues,
    const ProcessInfo& rCurrentProcessInfo
)
{
    KRATOS_TRY

    if (!IsInitialized()) {
        return;
    }

    mLateralStrains = mCommittedLateralStrains;

    Vector strain_3d(6, 0.0);
    Vector stress_3d(6, 0.0);
    Matrix C_3d(6, 6, 0.0);

    for (IndexType i = 0; i < mConstitutiveLaws.size(); ++i) {
        if (mConstitutiveLaws[i]->RequiresInitializeMaterialResponse()) {
            const auto& r_fp = mpMeshData->mFibers[i];
            const auto& r_fprops = *(mpMeshData->mFiberPropertiesList[r_fp.PropertyIndex]);
            ConstitutiveLaw::Parameters cl_params(rElementGeometry, r_fprops, rCurrentProcessInfo);
            cl_params.SetStrainVector(strain_3d);
            cl_params.SetStressVector(stress_3d);
            cl_params.SetConstitutiveMatrix(C_3d);
            mConstitutiveLaws[i]->InitializeMaterialResponseCauchy(cl_params);
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void BeamCrossSection::FinalizeSolutionStep(
    const Properties& rProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues,
    const ProcessInfo& rCurrentProcessInfo
)
{
    KRATOS_TRY

    if (!IsInitialized()) {
        return;
    }

    mCommittedLateralStrains = mLateralStrains;

    Vector strain_3d(6, 0.0);
    Vector stress_3d(6, 0.0);
    Matrix C_3d(6, 6, 0.0);

    for (IndexType i = 0; i < mConstitutiveLaws.size(); ++i) {
        if (mConstitutiveLaws[i]->RequiresFinalizeMaterialResponse()) {
            const auto& r_fp = mpMeshData->mFibers[i];
            const auto& r_fprops = *(mpMeshData->mFiberPropertiesList[r_fp.PropertyIndex]);
            for (IndexType k = 0; k < 6; ++k) {
                strain_3d[k] = mFiberStrains[i][k];
                stress_3d[k] = mFiberStresses[i][k];
            }
            ConstitutiveLaw::Parameters cl_params(rElementGeometry, r_fprops, rCurrentProcessInfo);
            cl_params.GetOptions().Set(ConstitutiveLaw::COMPUTE_STRESS, true);
            cl_params.SetStrainVector(strain_3d);
            cl_params.SetStressVector(stress_3d);
            cl_params.SetConstitutiveMatrix(C_3d);
            mConstitutiveLaws[i]->FinalizeMaterialResponseCauchy(cl_params);
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void BeamCrossSection::ResetMaterial(
    const Properties& rProperties,
    const GeometryType& rElementGeometry,
    const Vector& rShapeFunctionsValues
)
{
    KRATOS_TRY

    if (!IsInitialized()) {
        return;
    }

    std::fill(mLateralStrains.begin(), mLateralStrains.end(), ZeroVector(3));
    std::fill(mCommittedLateralStrains.begin(), mCommittedLateralStrains.end(), ZeroVector(3));
    std::fill(mFiberStresses.begin(), mFiberStresses.end(), ZeroVector(6));
    std::fill(mFiberStrains.begin(), mFiberStrains.end(), ZeroVector(6));

    for (IndexType i = 0; i < mConstitutiveLaws.size(); ++i) {
        const auto& r_fp = mpMeshData->mFibers[i];
        const auto& r_fprops = *(mpMeshData->mFiberPropertiesList[r_fp.PropertyIndex]);
        mConstitutiveLaws[i]->ResetMaterial(r_fprops, rElementGeometry, rShapeFunctionsValues);
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

int BeamCrossSection::Check(
    const Properties& rProperties,
    const GeometryType& rElementGeometry,
    const ProcessInfo& rCurrentProcessInfo
) const
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(rProperties.Has(BEAM_SECTION_MESH_FILE))
        << "BeamCrossSection::Check: Properties ID " << rProperties.Id()
        << " must define BEAM_SECTION_MESH_FILE." << std::endl;
    KRATOS_ERROR_IF(rProperties[BEAM_SECTION_MESH_FILE].empty())
        << "BeamCrossSection::Check: BEAM_SECTION_MESH_FILE is empty." << std::endl;

    if (rProperties.Has(BEAM_SECTION_TORSION_CORRECTION_FACTOR)) {
        KRATOS_ERROR_IF_NOT(rProperties[BEAM_SECTION_TORSION_CORRECTION_FACTOR] > 0.0)
            << "BeamCrossSection::Check: BEAM_SECTION_TORSION_CORRECTION_FACTOR must be positive." << std::endl;
    }
    if (rProperties.Has(BEAM_SECTION_SHEAR_CORRECTION_FACTOR_Y)) {
        KRATOS_ERROR_IF_NOT(rProperties[BEAM_SECTION_SHEAR_CORRECTION_FACTOR_Y] > 0.0)
            << "BeamCrossSection::Check: BEAM_SECTION_SHEAR_CORRECTION_FACTOR_Y must be positive." << std::endl;
    }
    if (rProperties.Has(BEAM_SECTION_SHEAR_CORRECTION_FACTOR_Z)) {
        KRATOS_ERROR_IF_NOT(rProperties[BEAM_SECTION_SHEAR_CORRECTION_FACTOR_Z] > 0.0)
            << "BeamCrossSection::Check: BEAM_SECTION_SHEAR_CORRECTION_FACTOR_Z must be positive." << std::endl;
    }

    if (IsInitialized()) {
        for (IndexType p = 0; p < mpMeshData->mFiberPropertiesList.size(); ++p) {
            const auto& r_fprops = *(mpMeshData->mFiberPropertiesList[p]);
            KRATOS_ERROR_IF_NOT(r_fprops.Has(CONSTITUTIVE_LAW) && r_fprops[CONSTITUTIVE_LAW] != nullptr)
                << "BeamCrossSection::Check: SubProperties ID " << r_fprops.Id()
                << " is missing a 3D CONSTITUTIVE_LAW." << std::endl;
            r_fprops[CONSTITUTIVE_LAW]->Check(r_fprops, rElementGeometry, rCurrentProcessInfo);
        }
    }

    return 0;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

bool BeamCrossSection::RequiresInitializeMaterialResponse() const
{
    for (const auto& p_cl : mConstitutiveLaws) {
        if (p_cl != nullptr && p_cl->RequiresInitializeMaterialResponse()) {
            return true;
        }
    }
    return false;
}

/***********************************************************************************/
/***********************************************************************************/

bool BeamCrossSection::RequiresFinalizeMaterialResponse() const
{
    for (const auto& p_cl : mConstitutiveLaws) {
        if (p_cl != nullptr && p_cl->RequiresFinalizeMaterialResponse()) {
            return true;
        }
    }
    return false;
}

/***********************************************************************************/
/***********************************************************************************/

void BeamCrossSection::CalculateElementStresses(std::vector<array_1d<double, 6>>& rElementStresses) const
{
    const auto& r_data = GetMeshData();
    const SizeType num_elems = r_data.mElements.size();
    rElementStresses.assign(num_elems, ZeroVector(6));
    std::vector<double> elem_areas(num_elems, 0.0);

    for (IndexType i = 0; i < r_data.mFibers.size(); ++i) {
        const auto& r_fp = r_data.mFibers[i];
        const IndexType e = r_fp.SectionElementIndex;
        noalias(rElementStresses[e]) += r_fp.AreaWeight * mFiberStresses[i];
        elem_areas[e] += r_fp.AreaWeight;
    }

    for (IndexType e = 0; e < num_elems; ++e) {
        if (elem_areas[e] > 0.0) {
            rElementStresses[e] /= elem_areas[e];
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

void BeamCrossSection::CalculateElementStrains(std::vector<array_1d<double, 6>>& rElementStrains) const
{
    const auto& r_data = GetMeshData();
    const SizeType num_elems = r_data.mElements.size();
    rElementStrains.assign(num_elems, ZeroVector(6));
    std::vector<double> elem_areas(num_elems, 0.0);

    for (IndexType i = 0; i < r_data.mFibers.size(); ++i) {
        const auto& r_fp = r_data.mFibers[i];
        const IndexType e = r_fp.SectionElementIndex;
        noalias(rElementStrains[e]) += r_fp.AreaWeight * mFiberStrains[i];
        elem_areas[e] += r_fp.AreaWeight;
    }

    for (IndexType e = 0; e < num_elems; ++e) {
        if (elem_areas[e] > 0.0) {
            rElementStrains[e] /= elem_areas[e];
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

void BeamCrossSection::CalculateElementScalarVariable(
    const Variable<double>& rVariable,
    std::vector<double>& rElementValues
) const
{
    const auto& r_data = GetMeshData();
    const SizeType num_elems = r_data.mElements.size();
    rElementValues.assign(num_elems, 0.0);
    std::vector<double> elem_areas(num_elems, 0.0);

    for (IndexType i = 0; i < r_data.mFibers.size(); ++i) {
        const auto& r_fp = r_data.mFibers[i];
        const IndexType e = r_fp.SectionElementIndex;
        double val = 0.0;
        if (rVariable == VON_MISES_STRESS) {
            val = ComputeVonMises3D(mFiberStresses[i]);
        } else if (mConstitutiveLaws[i] != nullptr && mConstitutiveLaws[i]->Has(rVariable)) {
            mConstitutiveLaws[i]->GetValue(rVariable, val);
        }
        rElementValues[e] += r_fp.AreaWeight * val;
        elem_areas[e] += r_fp.AreaWeight;
    }

    for (IndexType e = 0; e < num_elems; ++e) {
        if (elem_areas[e] > 0.0) {
            rElementValues[e] /= elem_areas[e];
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

void BeamCrossSection::CalculateElementVectorVariable(
    const Variable<Vector>& rVariable,
    std::vector<Vector>& rElementValues
) const
{
    const auto& r_data = GetMeshData();
    const SizeType num_elems = r_data.mElements.size();
    rElementValues.assign(num_elems, Vector());
    std::vector<double> elem_areas(num_elems, 0.0);

    for (IndexType i = 0; i < r_data.mFibers.size(); ++i) {
        const auto& r_fp = r_data.mFibers[i];
        const IndexType e = r_fp.SectionElementIndex;
        Vector val;
        if (mConstitutiveLaws[i] != nullptr && mConstitutiveLaws[i]->Has(rVariable)) {
            mConstitutiveLaws[i]->GetValue(rVariable, val);
        }
        if (val.size() > 0) {
            if (rElementValues[e].size() != val.size()) {
                rElementValues[e] = ZeroVector(val.size());
            }
            noalias(rElementValues[e]) += r_fp.AreaWeight * val;
            elem_areas[e] += r_fp.AreaWeight;
        }
    }

    for (IndexType e = 0; e < num_elems; ++e) {
        if (elem_areas[e] > 0.0 && rElementValues[e].size() > 0) {
            rElementValues[e] /= elem_areas[e];
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

void BeamCrossSection::ClearCache()
{
    std::lock_guard<std::mutex> lock(g_section_mesh_cache_mutex);
    g_section_mesh_cache.clear();
}

/***********************************************************************************/
/***********************************************************************************/

void BeamCrossSection::PrintData(std::ostream& rOStream) const
{
    rOStream << "BeamCrossSection [mesh: " << mMeshFileName;
    if (mpMeshData) {
        rOStream << ", area: " << mpMeshData->mTotalArea
                 << ", fibers: " << mpMeshData->mFibers.size()
                 << ", elements: " << mpMeshData->mElements.size();
    }
    rOStream << "]";
}

/***********************************************************************************/
/***********************************************************************************/

void BeamCrossSection::save(Serializer& rSerializer) const
{
    rSerializer.save("MeshFileName", mMeshFileName);
    rSerializer.save("IntegrationOrder", mIntegrationOrder);
    rSerializer.save("CenterAtCentroid", mCenterAtCentroid);
    rSerializer.save("TorsionCorrectionFactor", mTorsionCorrectionFactor);
    rSerializer.save("ShearCorrectionFactorY", mShearCorrectionFactorY);
    rSerializer.save("ShearCorrectionFactorZ", mShearCorrectionFactorZ);
    rSerializer.save("InitialElasticStiffness", mInitialElasticStiffness);
    rSerializer.save("ConstitutiveLaws", mConstitutiveLaws);
    rSerializer.save("LateralStrains", mLateralStrains);
    rSerializer.save("CommittedLateralStrains", mCommittedLateralStrains);
    rSerializer.save("FiberStresses", mFiberStresses);
    rSerializer.save("FiberStrains", mFiberStrains);

    const bool has_mesh = (mpMeshData != nullptr);
    rSerializer.save("HasMeshData", has_mesh);
    if (has_mesh) {
        const auto& r_d = *mpMeshData;
        rSerializer.save("TotalArea", r_d.mTotalArea);
        rSerializer.save("CentroidY", r_d.mCentroidY);
        rSerializer.save("CentroidZ", r_d.mCentroidZ);
        rSerializer.save("Iy", r_d.mIy);
        rSerializer.save("Iz", r_d.mIz);
        rSerializer.save("Iyz", r_d.mIyz);
        rSerializer.save("MassPerUnitLength", r_d.mMassPerUnitLength);
        rSerializer.save("RotaryInertiaY", r_d.mRotaryInertiaY);
        rSerializer.save("RotaryInertiaZ", r_d.mRotaryInertiaZ);
        rSerializer.save("SubModelPartNames", r_d.mSubModelPartNames);
        rSerializer.save("FiberPropertiesList", r_d.mFiberPropertiesList);

        const SizeType num_nodes = r_d.mNodes.size();
        rSerializer.save("NumNodes", num_nodes);
        for (const auto& r_n : r_d.mNodes) {
            rSerializer.save("NodeId", r_n.Id);
            rSerializer.save("NodeY", r_n.Y);
            rSerializer.save("NodeZ", r_n.Z);
        }

        const SizeType num_elems = r_d.mElements.size();
        rSerializer.save("NumElements", num_elems);
        for (const auto& r_e : r_d.mElements) {
            rSerializer.save("ElemId", r_e.Id);
            rSerializer.save("ElemNodes", r_e.NodeIndices);
            rSerializer.save("ElemPropIdx", r_e.PropertyIndex);
            rSerializer.save("ElemSmp", r_e.SubModelPartName);
        }

        const SizeType num_fibers = r_d.mFibers.size();
        rSerializer.save("NumFibers", num_fibers);
        for (const auto& r_f : r_d.mFibers) {
            rSerializer.save("FiberY", r_f.Y);
            rSerializer.save("FiberZ", r_f.Z);
            rSerializer.save("FiberW", r_f.AreaWeight);
            rSerializer.save("FiberPropIdx", r_f.PropertyIndex);
            rSerializer.save("FiberElemIdx", r_f.SectionElementIndex);
        }
    }
}

/***********************************************************************************/
/***********************************************************************************/

void BeamCrossSection::load(Serializer& rSerializer)
{
    rSerializer.load("MeshFileName", mMeshFileName);
    rSerializer.load("IntegrationOrder", mIntegrationOrder);
    rSerializer.load("CenterAtCentroid", mCenterAtCentroid);
    rSerializer.load("TorsionCorrectionFactor", mTorsionCorrectionFactor);
    rSerializer.load("ShearCorrectionFactorY", mShearCorrectionFactorY);
    rSerializer.load("ShearCorrectionFactorZ", mShearCorrectionFactorZ);
    rSerializer.load("InitialElasticStiffness", mInitialElasticStiffness);
    rSerializer.load("ConstitutiveLaws", mConstitutiveLaws);
    rSerializer.load("LateralStrains", mLateralStrains);
    rSerializer.load("CommittedLateralStrains", mCommittedLateralStrains);
    rSerializer.load("FiberStresses", mFiberStresses);
    rSerializer.load("FiberStrains", mFiberStrains);

    bool has_mesh = false;
    rSerializer.load("HasMeshData", has_mesh);
    if (has_mesh) {
        auto p_d = std::make_shared<SectionMeshData>();
        p_d->mMeshFileName = mMeshFileName;
        p_d->mIntegrationOrder = mIntegrationOrder;
        p_d->mCenterAtCentroid = mCenterAtCentroid;

        rSerializer.load("TotalArea", p_d->mTotalArea);
        rSerializer.load("CentroidY", p_d->mCentroidY);
        rSerializer.load("CentroidZ", p_d->mCentroidZ);
        rSerializer.load("Iy", p_d->mIy);
        rSerializer.load("Iz", p_d->mIz);
        rSerializer.load("Iyz", p_d->mIyz);
        rSerializer.load("MassPerUnitLength", p_d->mMassPerUnitLength);
        rSerializer.load("RotaryInertiaY", p_d->mRotaryInertiaY);
        rSerializer.load("RotaryInertiaZ", p_d->mRotaryInertiaZ);
        rSerializer.load("SubModelPartNames", p_d->mSubModelPartNames);
        rSerializer.load("FiberPropertiesList", p_d->mFiberPropertiesList);

        SizeType num_nodes = 0;
        rSerializer.load("NumNodes", num_nodes);
        p_d->mNodes.resize(num_nodes);
        for (auto& r_n : p_d->mNodes) {
            rSerializer.load("NodeId", r_n.Id);
            rSerializer.load("NodeY", r_n.Y);
            rSerializer.load("NodeZ", r_n.Z);
        }

        SizeType num_elems = 0;
        rSerializer.load("NumElements", num_elems);
        p_d->mElements.resize(num_elems);
        for (auto& r_e : p_d->mElements) {
            rSerializer.load("ElemId", r_e.Id);
            rSerializer.load("ElemNodes", r_e.NodeIndices);
            rSerializer.load("ElemPropIdx", r_e.PropertyIndex);
            rSerializer.load("ElemSmp", r_e.SubModelPartName);
        }

        SizeType num_fibers = 0;
        rSerializer.load("NumFibers", num_fibers);
        p_d->mFibers.resize(num_fibers);
        for (auto& r_f : p_d->mFibers) {
            rSerializer.load("FiberY", r_f.Y);
            rSerializer.load("FiberZ", r_f.Z);
            rSerializer.load("FiberW", r_f.AreaWeight);
            rSerializer.load("FiberPropIdx", r_f.PropertyIndex);
            rSerializer.load("FiberElemIdx", r_f.SectionElementIndex);
        }

        mpMeshData = p_d;
    } else {
        mpMeshData = nullptr;
    }
}

} // namespace Kratos
