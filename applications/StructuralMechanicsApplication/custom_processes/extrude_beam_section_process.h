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

#pragma once

// System includes
#include <string>
#include <vector>

// External includes

// Project includes
#include "containers/model.h"
#include "includes/kratos_parameters.h"
#include "includes/model_part.h"
#include "processes/process.h"

// Application includes
#include "custom_utilities/beam_cross_section.h"

namespace Kratos
{

/**
 * @class ExtrudeBeamSectionProcess
 * @ingroup StructuralMechanicsApplication
 * @brief Extrudes 1D Timoshenko beam elements with Integrated*BeamConstitutiveLaw along their
 *        beam axis into a full 3D ModelPart (Prism3D6 / Hexahedra3D8) preserving section SubModelParts,
 *        and transfers complete 3D beam post-processing fields:
 *        - Nodal DISPLACEMENT (Rodrigues kinematics) and ROTATION
 *        - Elemental & nodal-averaged 3D CAUCHY_STRESS_VECTOR, PK2_STRESS_VECTOR,
 *          GREEN_LAGRANGE_STRAIN_VECTOR (in global or local frame), PRINCIPAL_CAUCHY_STRESS_VECTOR,
 *          and VON_MISES_STRESS
 *        - Elemental generalized beam forces (AXIAL_FORCE, BENDING_MOMENT_X/Y/Z, SHEAR_FORCE_Y/Z),
 *          generalized strains (AXIAL_STRAIN, BENDING_STRAIN_X/Y/Z, SHEAR_STRAIN_Y/Z), and LOCAL_AXIS_1/2
 *        - Configurable additional 3D constitutive scalar and vector variables (e.g. damage, plastic strain)
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) ExtrudeBeamSectionProcess
    : public Process
{
public:
    ///@name Type Definitions
    ///@{

    KRATOS_CLASS_POINTER_DEFINITION(ExtrudeBeamSectionProcess);

    using SizeType = std::size_t;
    using IndexType = std::size_t;

    ///@}
    ///@name Life Cycle
    ///@{

    ExtrudeBeamSectionProcess(
        Model& rModel,
        Parameters ThisParameters = Parameters(R"({})")
    );

    ~ExtrudeBeamSectionProcess() override = default;

    ///@}
    ///@name Operators
    ///@{

    void operator()()
    {
        Execute();
    }

    ///@}
    ///@name Operations
    ///@{

    void Execute() override;

    void ExecuteInitialize() override;

    void ExecuteBeforeSolutionLoop() override;

    void ExecuteFinalizeSolutionStep() override;

    void ExecuteBeforeOutputStep() override;

    const Parameters GetDefaultParameters() const override;

    ///@}
    ///@name Input and output
    ///@{

    std::string Info() const override
    {
        return "ExtrudeBeamSectionProcess";
    }

    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info();
    }

    ///@}

private:
    ///@name Internal Structures
    ///@{

    struct ExtrudedSegmentRecord
    {
        double XiMid = 0.0;
        IndexType NearestBeamIP = 0;
        BoundedMatrix<double, 3, 3> MidFrame = IdentityMatrix(3);
        // Extruded 3D element IDs corresponding 1-to-1 with SectionMeshData::mElements
        std::vector<IndexType> ElementIds;
    };

    struct ExtrudedBeamRecord
    {
        IndexType BeamElementId = 0;
        std::shared_ptr<const BeamCrossSection::SectionMeshData> pMeshData;
        // Slice coordinates in natural beam coordinate xi in [-1, 1]
        std::vector<double> SliceXi;
        // Local triad [e_x; e_y; e_z] (rows) at each slice
        std::vector<BoundedMatrix<double, 3, 3>> SliceFrames;
        // Extruded node IDs: SliceNodeIds[slice_idx][section_node_idx]
        std::vector<std::vector<IndexType>> SliceNodeIds;
        // Extruded segments between consecutive slices
        std::vector<ExtrudedSegmentRecord> Segments;
    };

    ///@}
    ///@name Member Variables
    ///@{

    Model& mrModel;
    Parameters mParameters;
    std::string mBeamModelPartName;
    std::string mExtrudedModelPartName;
    IndexType mSubdivisionsPerElement = 1;
    bool mRotateToGlobalFrame = true;
    bool mProjectToNodes = true;
    bool mExportGeneralizedForces = true;
    bool mExportLocalAxes = true;
    std::vector<std::string> mAdditionalScalarVariableNames;
    std::vector<std::string> mAdditionalVectorVariableNames;
    bool mIsExtruded = false;
    std::vector<ExtrudedBeamRecord> mRecords;

    ///@}
    ///@name Private Operations
    ///@{

    void BuildExtrudedMesh();

    void UpdateExtrudedResults();

    void ProjectElementalResultsToNodes(ModelPart& rExtrudedModelPart) const;

    static BoundedMatrix<double, 3, 3> ComputeBeamFrameAtXi(
        const Element::GeometryType& rGeometry,
        const double Xi
    );

    static BoundedMatrix<double, 3, 3> RodriguesRotationMatrix(
        const array_1d<double, 3>& rRotationVector
    );

    static Vector RotateVoigtTensorToGlobal(
        const array_1d<double, 6>& rLocalVoigt,
        const BoundedMatrix<double, 3, 3>& rLocalToGlobalT,
        const bool IsStrain
    );

    static Vector ComputePrincipalStresses3D(const array_1d<double, 6>& rVoigtStress);

    ///@}
};

} // namespace Kratos
