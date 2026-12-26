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
#include <cmath>
#include <limits>
#include <unordered_map>

// External includes

// Project includes
#include "includes/variables.h"
#include "utilities/math_utils.h"

// Application includes
#include "custom_constitutive/integrated_beam_constitutive_law.h"
#include "custom_processes/extrude_beam_section_process.h"
#include "custom_utilities/structural_mechanics_element_utilities.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

/***********************************************************************************/
/***********************************************************************************/

ExtrudeBeamSectionProcess::ExtrudeBeamSectionProcess(
    Model& rModel,
    Parameters ThisParameters
)
    : mrModel(rModel),
      mParameters(ThisParameters)
{
    KRATOS_TRY

    mParameters.ValidateAndAssignDefaults(GetDefaultParameters());
    mBeamModelPartName = mParameters["beam_model_part_name"].GetString();
    mExtrudedModelPartName = mParameters["extruded_model_part_name"].GetString();
    mSubdivisionsPerElement = static_cast<IndexType>(mParameters["subdivisions_per_element"].GetInt());

    KRATOS_ERROR_IF(mSubdivisionsPerElement == 0)
        << "ExtrudeBeamSectionProcess: subdivisions_per_element must be >= 1." << std::endl;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

const Parameters ExtrudeBeamSectionProcess::GetDefaultParameters() const
{
    return Parameters(R"({
        "beam_model_part_name"     : "",
        "extruded_model_part_name" : "ExtrudedBeamModelPart",
        "subdivisions_per_element" : 1
    })");
}

/***********************************************************************************/
/***********************************************************************************/

void ExtrudeBeamSectionProcess::Execute()
{
    KRATOS_TRY

    if (!mIsExtruded) {
        BuildExtrudedMesh();
    }
    UpdateExtrudedResults();

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ExtrudeBeamSectionProcess::ExecuteInitialize()
{
    KRATOS_TRY

    // Ensure the extruded ModelPart exists early so output processes (VTK/GiD) can bind to it
    if (!mrModel.HasModelPart(mExtrudedModelPartName)) {
        ModelPart& r_extruded = mrModel.CreateModelPart(mExtrudedModelPartName);
        r_extruded.AddNodalSolutionStepVariable(DISPLACEMENT);
    } else {
        ModelPart& r_extruded = mrModel.GetModelPart(mExtrudedModelPartName);
        if (!r_extruded.HasNodalSolutionStepVariable(DISPLACEMENT)) {
            r_extruded.AddNodalSolutionStepVariable(DISPLACEMENT);
        }
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ExtrudeBeamSectionProcess::ExecuteBeforeSolutionLoop()
{
    KRATOS_TRY

    if (!mIsExtruded) {
        BuildExtrudedMesh();
    }

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ExtrudeBeamSectionProcess::ExecuteFinalizeSolutionStep()
{
    KRATOS_TRY

    if (!mIsExtruded) {
        BuildExtrudedMesh();
    }
    UpdateExtrudedResults();

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ExtrudeBeamSectionProcess::ExecuteBeforeOutputStep()
{
    KRATOS_TRY

    if (!mIsExtruded) {
        BuildExtrudedMesh();
    }
    UpdateExtrudedResults();

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

BoundedMatrix<double, 3, 3> ExtrudeBeamSectionProcess::ComputeBeamFrameAtXi(
    const Element::GeometryType& rGeometry,
    const double Xi
)
{
    // Straight 2-node beam: use standard Kratos Frenet-Serret matrix (rows = [e_x; e_y; e_z])
    if (rGeometry.size() == 2) {
        return StructuralMechanicsElementUtilities::GetFrenetSerretMatrix3D(rGeometry, false);
    }

    // General / curved beam (e.g. 3-node): compute tangent from dN/dxi at Xi
    Geometry<Node>::CoordinatesArrayType local_coords(3, 0.0);
    local_coords[0] = Xi;
    Matrix DN_De;
    rGeometry.ShapeFunctionsLocalGradients(DN_De, local_coords);

    array_1d<double, 3> t = ZeroVector(3);
    for (IndexType i = 0; i < rGeometry.size(); ++i) {
        t[0] += DN_De(i, 0) * rGeometry[i].X0();
        t[1] += DN_De(i, 0) * rGeometry[i].Y0();
        t[2] += DN_De(i, 0) * rGeometry[i].Z0();
    }
    const double t_norm = norm_2(t);
    KRATOS_ERROR_IF(t_norm < 1.0e-15) << "ExtrudeBeamSectionProcess: Degenerate beam tangent." << std::endl;
    t /= t_norm;

    // Pick a reference up-vector not parallel to t
    array_1d<double, 3> ref_vec = ZeroVector(3);
    if (std::abs(t[2]) < 0.99) {
        ref_vec[2] = 1.0;
    } else {
        ref_vec[1] = 1.0;
    }

    array_1d<double, 3> e_y = ZeroVector(3);
    MathUtils<double>::CrossProduct(ref_vec, t, e_y);
    e_y /= norm_2(e_y);

    array_1d<double, 3> e_z = ZeroVector(3);
    MathUtils<double>::CrossProduct(t, e_y, e_z);
    e_z /= norm_2(e_z);

    BoundedMatrix<double, 3, 3> T;
    noalias(row(T, 0)) = t;
    noalias(row(T, 1)) = e_y;
    noalias(row(T, 2)) = e_z;
    return T;
}

/***********************************************************************************/
/***********************************************************************************/

BoundedMatrix<double, 3, 3> ExtrudeBeamSectionProcess::RodriguesRotationMatrix(
    const array_1d<double, 3>& rRotationVector
)
{
    const double theta = norm_2(rRotationVector);
    BoundedMatrix<double, 3, 3> R = IdentityMatrix(3);
    if (theta < 1.0e-14) {
        // First-order exact linearization: I + [theta]_x
        R(0, 1) = -rRotationVector[2];
        R(0, 2) =  rRotationVector[1];
        R(1, 0) =  rRotationVector[2];
        R(1, 2) = -rRotationVector[0];
        R(2, 0) = -rRotationVector[1];
        R(2, 1) =  rRotationVector[0];
        return R;
    }

    const double c1 = std::sin(theta) / theta;
    const double c2 = (1.0 - std::cos(theta)) / (theta * theta);

    BoundedMatrix<double, 3, 3> K = ZeroMatrix(3, 3);
    K(0, 1) = -rRotationVector[2];
    K(0, 2) =  rRotationVector[1];
    K(1, 0) =  rRotationVector[2];
    K(1, 2) = -rRotationVector[0];
    K(2, 0) = -rRotationVector[1];
    K(2, 1) =  rRotationVector[0];

    BoundedMatrix<double, 3, 3> K2;
    noalias(K2) = prod(K, K);
    noalias(R) += c1 * K + c2 * K2;
    return R;
}

/***********************************************************************************/
/***********************************************************************************/

void ExtrudeBeamSectionProcess::BuildExtrudedMesh()
{
    KRATOS_TRY

    KRATOS_ERROR_IF_NOT(mrModel.HasModelPart(mBeamModelPartName))
        << "ExtrudeBeamSectionProcess: Beam ModelPart '" << mBeamModelPartName << "' not found." << std::endl;

    ModelPart& r_beam_mp = mrModel.GetModelPart(mBeamModelPartName);
    if (!mrModel.HasModelPart(mExtrudedModelPartName)) {
        mrModel.CreateModelPart(mExtrudedModelPartName);
    }
    ModelPart& r_extruded_mp = mrModel.GetModelPart(mExtrudedModelPartName);
    if (!r_extruded_mp.HasNodalSolutionStepVariable(DISPLACEMENT)) {
        r_extruded_mp.AddNodalSolutionStepVariable(DISPLACEMENT);
    }
    r_extruded_mp.SetBufferSize(std::max<SizeType>(r_extruded_mp.GetBufferSize(), 2));
    r_extruded_mp.GetProcessInfo()[DOMAIN_SIZE] = 3;

    mRecords.clear();

    IndexType next_node_id = 1;
    IndexType next_elem_id = 1;
    for (const auto& r_n : r_extruded_mp.Nodes()) {
        next_node_id = std::max(next_node_id, r_n.Id() + 1);
    }
    for (const auto& r_e : r_extruded_mp.Elements()) {
        next_elem_id = std::max(next_elem_id, r_e.Id() + 1);
    }

    const auto& r_process_info = r_beam_mp.GetProcessInfo();

    for (auto& r_beam_elem : r_beam_mp.Elements()) {
        std::vector<ConstitutiveLaw::Pointer> cls;
        r_beam_elem.CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, cls, r_process_info);
        if (cls.empty() || cls[0] == nullptr) {
            continue;
        }

        auto p_integrated_cl = std::dynamic_pointer_cast<Integrated3DBeamConstitutiveLaw>(cls[0]);
        if (p_integrated_cl == nullptr || p_integrated_cl->pGetCrossSection() == nullptr ||
            !p_integrated_cl->pGetCrossSection()->IsInitialized()) {
            continue;
        }

        const auto p_mesh_data = p_integrated_cl->pGetCrossSection()->pGetMeshData();
        const auto& r_geom = r_beam_elem.GetGeometry();
        const auto& r_beam_ips = r_geom.IntegrationPoints(r_beam_elem.GetIntegrationMethod());

        // Ensure properties exist on extruded model part
        std::vector<Properties::Pointer> ext_props(p_mesh_data->mFiberPropertiesList.size());
        for (IndexType p = 0; p < p_mesh_data->mFiberPropertiesList.size(); ++p) {
            const auto p_src = p_mesh_data->mFiberPropertiesList[p];
            if (r_extruded_mp.HasProperties(p_src->Id())) {
                ext_props[p] = r_extruded_mp.pGetProperties(p_src->Id());
            } else {
                ext_props[p] = p_src;
                r_extruded_mp.AddProperties(p_src);
            }
        }

        // Ensure SubModelParts exist on extruded model part
        std::unordered_map<std::string, ModelPart*> smp_map;
        for (const auto& r_smp_name : p_mesh_data->mSubModelPartNames) {
            if (!r_smp_name.empty()) {
                if (!r_extruded_mp.HasSubModelPart(r_smp_name)) {
                    r_extruded_mp.CreateSubModelPart(r_smp_name);
                }
                smp_map[r_smp_name] = &(r_extruded_mp.GetSubModelPart(r_smp_name));
            }
        }

        ExtrudedBeamRecord record;
        record.BeamElementId = r_beam_elem.Id();
        record.pMeshData = p_mesh_data;

        const SizeType num_slices = mSubdivisionsPerElement + 1;
        record.SliceXi.resize(num_slices);
        record.SliceFrames.resize(num_slices);
        record.SliceNodeIds.resize(num_slices);

        // 1. Create extruded nodes along each slice
        for (IndexType s = 0; s < num_slices; ++s) {
            const double xi = -1.0 + 2.0 * static_cast<double>(s) / static_cast<double>(mSubdivisionsPerElement);
            record.SliceXi[s] = xi;

            Geometry<Node>::CoordinatesArrayType local_coords(3, 0.0);
            local_coords[0] = xi;
            Vector N;
            r_geom.ShapeFunctionsValues(N, local_coords);

            array_1d<double, 3> axis_pos = ZeroVector(3);
            for (IndexType n = 0; n < r_geom.size(); ++n) {
                axis_pos[0] += N[n] * r_geom[n].X0();
                axis_pos[1] += N[n] * r_geom[n].Y0();
                axis_pos[2] += N[n] * r_geom[n].Z0();
            }

            const BoundedMatrix<double, 3, 3> frame = ComputeBeamFrameAtXi(r_geom, xi);
            record.SliceFrames[s] = frame;

            const array_1d<double, 3> e_y = row(frame, 1);
            const array_1d<double, 3> e_z = row(frame, 2);

            record.SliceNodeIds[s].resize(p_mesh_data->mNodes.size());
            for (IndexType k = 0; k < p_mesh_data->mNodes.size(); ++k) {
                const auto& r_sn = p_mesh_data->mNodes[k];
                const array_1d<double, 3> pos = axis_pos + r_sn.Y * e_y + r_sn.Z * e_z;
                auto p_node = r_extruded_mp.CreateNewNode(next_node_id++, pos[0], pos[1], pos[2]);
                record.SliceNodeIds[s][k] = p_node->Id();
            }
        }

        // 2. Extrude 2D section elements between consecutive slices into 3D Prisms / Hexahedra
        record.Segments.resize(mSubdivisionsPerElement);
        for (IndexType seg = 0; seg < mSubdivisionsPerElement; ++seg) {
            auto& r_seg = record.Segments[seg];
            r_seg.XiMid = 0.5 * (record.SliceXi[seg] + record.SliceXi[seg + 1]);

            // Find nearest beam integration point to XiMid
            IndexType best_ip = 0;
            double best_dist = std::numeric_limits<double>::max();
            for (IndexType ip = 0; ip < r_beam_ips.size(); ++ip) {
                const double dist = std::abs(r_beam_ips[ip].X() - r_seg.XiMid);
                if (dist < best_dist) {
                    best_dist = dist;
                    best_ip = ip;
                }
            }
            r_seg.NearestBeamIP = best_ip;
            r_seg.ElementIds.resize(p_mesh_data->mElements.size());

            const auto& r_slice_0 = record.SliceNodeIds[seg];
            const auto& r_slice_1 = record.SliceNodeIds[seg + 1];

            for (IndexType e = 0; e < p_mesh_data->mElements.size(); ++e) {
                const auto& r_sec_elem = p_mesh_data->mElements[e];
                const SizeType n_sec_nodes = r_sec_elem.NodeIndices.size();

                std::string elem_type_name;
                std::vector<IndexType> conn;
                if (n_sec_nodes == 3 || n_sec_nodes == 6) {
                    // Triangle2D3 / Triangle2D6 -> Prism3D6 (Element3D6N)
                    elem_type_name = "Element3D6N";
                    conn = {
                        r_slice_0[r_sec_elem.NodeIndices[0]],
                        r_slice_0[r_sec_elem.NodeIndices[1]],
                        r_slice_0[r_sec_elem.NodeIndices[2]],
                        r_slice_1[r_sec_elem.NodeIndices[0]],
                        r_slice_1[r_sec_elem.NodeIndices[1]],
                        r_slice_1[r_sec_elem.NodeIndices[2]]
                    };
                } else if (n_sec_nodes == 4 || n_sec_nodes == 8 || n_sec_nodes == 9) {
                    // Quadrilateral2D4 / 8 / 9 -> Hexahedra3D8 (Element3D8N)
                    elem_type_name = "Element3D8N";
                    conn = {
                        r_slice_0[r_sec_elem.NodeIndices[0]],
                        r_slice_0[r_sec_elem.NodeIndices[1]],
                        r_slice_0[r_sec_elem.NodeIndices[2]],
                        r_slice_0[r_sec_elem.NodeIndices[3]],
                        r_slice_1[r_sec_elem.NodeIndices[0]],
                        r_slice_1[r_sec_elem.NodeIndices[1]],
                        r_slice_1[r_sec_elem.NodeIndices[2]],
                        r_slice_1[r_sec_elem.NodeIndices[3]]
                    };
                } else {
                    KRATOS_ERROR << "ExtrudeBeamSectionProcess: Unsupported 2D section element with "
                                 << n_sec_nodes << " nodes." << std::endl;
                }

                const IndexType new_elem_id = next_elem_id++;
                auto p_new_elem = r_extruded_mp.CreateNewElement(
                    elem_type_name,
                    new_elem_id,
                    conn,
                    ext_props[r_sec_elem.PropertyIndex]
                );
                r_seg.ElementIds[e] = p_new_elem->Id();

                if (!r_sec_elem.SubModelPartName.empty()) {
                    auto it_smp = smp_map.find(r_sec_elem.SubModelPartName);
                    if (it_smp != smp_map.end()) {
                        it_smp->second->AddElement(p_new_elem);
                        for (const IndexType nid : conn) {
                            it_smp->second->AddNode(r_extruded_mp.pGetNode(nid));
                        }
                    }
                }
            }
        }

        mRecords.push_back(std::move(record));
    }

    mIsExtruded = true;

    KRATOS_CATCH("")
}

/***********************************************************************************/
/***********************************************************************************/

void ExtrudeBeamSectionProcess::UpdateExtrudedResults()
{
    KRATOS_TRY

    ModelPart& r_beam_mp = mrModel.GetModelPart(mBeamModelPartName);
    ModelPart& r_extruded_mp = mrModel.GetModelPart(mExtrudedModelPartName);
    const auto& r_process_info = r_beam_mp.GetProcessInfo();

    // Sync time / step metadata for VtkOutputProcess / GidOutputProcess
    r_extruded_mp.GetProcessInfo()[TIME] = r_process_info[TIME];
    r_extruded_mp.GetProcessInfo()[STEP] = r_process_info[STEP];

    for (const auto& r_rec : mRecords) {
        auto& r_beam_elem = r_beam_mp.GetElement(r_rec.BeamElementId);
        const auto& r_geom = r_beam_elem.GetGeometry();

        // 1. Update 3D nodal DISPLACEMENT on each slice from beam axis displacement & rotation
        for (IndexType s = 0; s < r_rec.SliceXi.size(); ++s) {
            Geometry<Node>::CoordinatesArrayType local_coords(3, 0.0);
            local_coords[0] = r_rec.SliceXi[s];
            Vector N;
            r_geom.ShapeFunctionsValues(N, local_coords);

            array_1d<double, 3> u_axis = ZeroVector(3);
            array_1d<double, 3> rot_axis = ZeroVector(3);
            for (IndexType n = 0; n < r_geom.size(); ++n) {
                noalias(u_axis) += N[n] * r_geom[n].FastGetSolutionStepValue(DISPLACEMENT);
                if (r_geom[n].SolutionStepsDataHas(ROTATION)) {
                    noalias(rot_axis) += N[n] * r_geom[n].FastGetSolutionStepValue(ROTATION);
                }
            }

            const BoundedMatrix<double, 3, 3> R = RodriguesRotationMatrix(rot_axis);
            const BoundedMatrix<double, 3, 3> R_minus_I = R - IdentityMatrix(3);
            const array_1d<double, 3> e_y = row(r_rec.SliceFrames[s], 1);
            const array_1d<double, 3> e_z = row(r_rec.SliceFrames[s], 2);

            for (IndexType k = 0; k < r_rec.pMeshData->mNodes.size(); ++k) {
                const auto& r_sn = r_rec.pMeshData->mNodes[k];
                const array_1d<double, 3> r_sec = r_sn.Y * e_y + r_sn.Z * e_z;
                const array_1d<double, 3> u_3d = u_axis + prod(R_minus_I, r_sec);
                auto& r_ext_node = r_extruded_mp.GetNode(r_rec.SliceNodeIds[s][k]);
                noalias(r_ext_node.FastGetSolutionStepValue(DISPLACEMENT)) = u_3d;
            }
        }

        // 2. Transfer 3D stresses, strains, and von Mises stress from BeamCrossSection to extruded 3D elements
        std::vector<ConstitutiveLaw::Pointer> cls;
        r_beam_elem.CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, cls, r_process_info);

        std::vector<array_1d<double, 6>> sec_stresses;
        std::vector<array_1d<double, 6>> sec_strains;
        std::vector<double> sec_vm;

        for (const auto& r_seg : r_rec.Segments) {
            if (r_seg.NearestBeamIP >= cls.size() || cls[r_seg.NearestBeamIP] == nullptr) {
                continue;
            }
            auto p_integrated_cl = std::dynamic_pointer_cast<Integrated3DBeamConstitutiveLaw>(cls[r_seg.NearestBeamIP]);
            if (p_integrated_cl == nullptr || p_integrated_cl->pGetCrossSection() == nullptr) {
                continue;
            }

            const auto& r_section = *(p_integrated_cl->pGetCrossSection());
            r_section.CalculateElementStresses(sec_stresses);
            r_section.CalculateElementStrains(sec_strains);
            r_section.CalculateElementScalarVariable(VON_MISES_STRESS, sec_vm);

            for (IndexType e = 0; e < r_seg.ElementIds.size(); ++e) {
                auto& r_ext_elem = r_extruded_mp.GetElement(r_seg.ElementIds[e]);
                Vector stress_vec(6);
                Vector strain_vec(6);
                for (IndexType c = 0; c < 6; ++c) {
                    stress_vec[c] = sec_stresses[e][c];
                    strain_vec[c] = sec_strains[e][c];
                }
                r_ext_elem.SetValue(CAUCHY_STRESS_VECTOR, stress_vec);
                r_ext_elem.SetValue(GREEN_LAGRANGE_STRAIN_VECTOR, strain_vec);
                r_ext_elem.SetValue(VON_MISES_STRESS, sec_vm[e]);
            }
        }
    }

    KRATOS_CATCH("")
}

} // namespace Kratos
