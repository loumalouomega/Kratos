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
#include <memory>
#include <string>
#include <vector>

// External includes

// Project includes
#include "includes/constitutive_law.h"
#include "includes/define.h"
#include "includes/properties.h"
#include "includes/serializer.h"

namespace Kratos
{

///@name Kratos Classes
///@{

/**
 * @class BeamCrossSection
 * @ingroup StructuralMechanicsApplication
 * @brief Auxiliary class that integrates arbitrary 3D constitutive laws over a 2D cross-section mesh (.mdpa).
 * @details Reads a 2D section mesh in the XY plane (mapped to beam local y, z coordinates),
 * assigns material properties and 3D constitutive laws per SubModelPart via Properties::SubProperties
 * (matched by IDENTIFIER or Properties ID), enforces zero lateral stresses (sigma_yy = sigma_zz = tau_yz = 0)
 * via local Newton-Raphson condensation at every section Gauss point, and integrates the resulting
 * generalized stresses and full coupled tangent constitutive matrix (6x6 in 3D, 3x3 in 2D).
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) BeamCrossSection
{
public:
    ///@name Type Definitions
    ///@{

    KRATOS_CLASS_POINTER_DEFINITION(BeamCrossSection);

    using SizeType = std::size_t;
    using IndexType = std::size_t;
    using GeometryType = Geometry<Node>;

    /// Node of the 2D cross-section mesh in beam local (y, z) coordinates
    struct SectionNode
    {
        IndexType Id = 0;
        double Y = 0.0;
        double Z = 0.0;
    };

    /// 2D element of the cross-section mesh (used for quadrature and 3D extrusion)
    struct SectionElement
    {
        IndexType Id = 0;
        std::vector<IndexType> NodeIndices; // 0-based indices into mNodes
        IndexType PropertyIndex = 0;        // 0-based index into mFiberPropertiesList
        std::string SubModelPartName;
    };

    /// Single 2D integration point (fiber) of the cross-section
    struct FiberPoint
    {
        double Y = 0.0;
        double Z = 0.0;
        double AreaWeight = 0.0;
        IndexType PropertyIndex = 0;
        IndexType SectionElementIndex = 0;
    };

    /// Shared immutable template data cached per (mesh file, properties id, integration order, centroid shift)
    struct SectionMeshData
    {
        std::string mMeshFileName;
        int mIntegrationOrder = 2;
        bool mCenterAtCentroid = false;

        std::vector<SectionNode> mNodes;
        std::vector<SectionElement> mElements;
        std::vector<std::string> mSubModelPartNames;
        std::vector<Properties::Pointer> mFiberPropertiesList;
        std::vector<FiberPoint> mFibers;

        double mTotalArea = 0.0;
        double mCentroidY = 0.0;
        double mCentroidZ = 0.0;
        double mIy = 0.0;
        double mIz = 0.0;
        double mIyz = 0.0;
        double mMassPerUnitLength = 0.0;
        double mRotaryInertiaY = 0.0;
        double mRotaryInertiaZ = 0.0;
    };

    ///@}
    ///@name Life Cycle
    ///@{

    /// Default constructor
    BeamCrossSection() = default;

    /// Copy constructor (deep-clones per-fiber constitutive laws, shares immutable mesh data)
    BeamCrossSection(const BeamCrossSection& rOther);

    /// Assignment operator
    BeamCrossSection& operator=(const BeamCrossSection& rOther);

    /// Destructor
    virtual ~BeamCrossSection() = default;

    /// Clone method
    BeamCrossSection::Pointer Clone() const;

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief Initializes the cross-section from parent Properties (reads/caches .mdpa mesh and clones 3D CLs).
     */
    void Initialize(
        const Properties& rProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues
    );

    /**
     * @brief Integrates the 3D constitutive laws over the cross-section to compute generalized stresses and tangent.
     * @param rValues ConstitutiveLaw::Parameters containing generalized strain, stress, and constitutive matrix.
     * @param Is2D If true, expects size-3 generalized strain [eps_x, kappa_z, gamma_xy] and outputs size-3 stress & 3x3 tangent.
     *             If false, expects size-6 generalized strain [eps_x, kappa_x, kappa_y, kappa_z, gamma_xy, gamma_xz] and outputs size-6 stress & 6x6 tangent.
     */
    void CalculateSectionResponse(
        ConstitutiveLaw::Parameters& rValues,
        const bool Is2D = false
    );

    /**
     * @brief Initializes material response at the start of a solution step.
     */
    void InitializeSolutionStep(
        const Properties& rProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues,
        const ProcessInfo& rCurrentProcessInfo
    );

    /**
     * @brief Finalizes material response and commits lateral strains at the end of a solution step.
     */
    void FinalizeSolutionStep(
        const Properties& rProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues,
        const ProcessInfo& rCurrentProcessInfo
    );

    /**
     * @brief Resets all fiber constitutive laws and internal lateral strains.
     */
    void ResetMaterial(
        const Properties& rProperties,
        const GeometryType& rElementGeometry,
        const Vector& rShapeFunctionsValues
    );

    /**
     * @brief Checks completeness and validity of the section mesh and all sub-property 3D constitutive laws.
     */
    int Check(
        const Properties& rProperties,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rCurrentProcessInfo
    ) const;

    ///@}
    ///@name Access & Post-Processing Queries
    ///@{

    bool IsInitialized() const
    {
        return mpMeshData != nullptr && !mConstitutiveLaws.empty();
    }

    const std::shared_ptr<const SectionMeshData>& pGetMeshData() const
    {
        return mpMeshData;
    }

    const SectionMeshData& GetMeshData() const
    {
        KRATOS_ERROR_IF_NOT(mpMeshData) << "BeamCrossSection has not been initialized." << std::endl;
        return *mpMeshData;
    }

    SizeType NumberOfFibers() const
    {
        return mConstitutiveLaws.size();
    }

    double GetCrossArea() const
    {
        return GetMeshData().mTotalArea;
    }

    double GetMassPerUnitLength() const
    {
        return GetMeshData().mMassPerUnitLength;
    }

    double GetEffectiveDensity() const
    {
        const auto& r_data = GetMeshData();
        return (r_data.mTotalArea > 0.0) ? (r_data.mMassPerUnitLength / r_data.mTotalArea) : 0.0;
    }

    double GetIy() const
    {
        return GetMeshData().mIy;
    }

    double GetIz() const
    {
        return GetMeshData().mIz;
    }

    double GetIyz() const
    {
        return GetMeshData().mIyz;
    }

    double GetRotaryInertiaY() const
    {
        return GetMeshData().mRotaryInertiaY;
    }

    double GetRotaryInertiaZ() const
    {
        return GetMeshData().mRotaryInertiaZ;
    }

    const BoundedMatrix<double, 6, 6>& GetInitialElasticStiffness() const
    {
        return mInitialElasticStiffness;
    }

    const std::vector<array_1d<double, 6>>& GetFiberStresses() const
    {
        return mFiberStresses;
    }

    const std::vector<array_1d<double, 6>>& GetFiberStrains() const
    {
        return mFiberStrains;
    }

    const array_1d<double, 6>& GetLastGeneralizedStress() const
    {
        return mLastGeneralizedStress;
    }

    const array_1d<double, 6>& GetLastGeneralizedStrain() const
    {
        return mLastGeneralizedStrain;
    }

    bool RequiresInitializeMaterialResponse() const;
    bool RequiresFinalizeMaterialResponse() const;

    /**
     * @brief Computes area-weighted average 3D Cauchy stress vector per 2D section element.
     */
    void CalculateElementStresses(std::vector<array_1d<double, 6>>& rElementStresses) const;

    /**
     * @brief Computes area-weighted average 3D strain vector per 2D section element.
     */
    void CalculateElementStrains(std::vector<array_1d<double, 6>>& rElementStrains) const;

    /**
     * @brief Computes area-weighted average scalar variable (e.g. VON_MISES_STRESS, DAMAGE) per 2D section element.
     */
    void CalculateElementScalarVariable(
        const Variable<double>& rVariable,
        std::vector<double>& rElementValues
    ) const;

    /**
     * @brief Computes area-weighted average vector variable (e.g. PLASTIC_STRAIN_VECTOR) per 2D section element.
     */
    void CalculateElementVectorVariable(
        const Variable<Vector>& rVariable,
        std::vector<Vector>& rElementValues
    ) const;

    /**
     * @brief Clears the static section mesh cache.
     */
    static void ClearCache();

    ///@}
    ///@name Input and output
    ///@{

    std::string Info() const
    {
        return "BeamCrossSection";
    }

    void PrintInfo(std::ostream& rOStream) const
    {
        rOStream << Info();
    }

    void PrintData(std::ostream& rOStream) const;

    ///@}

private:
    ///@name Member Variables
    ///@{

    std::shared_ptr<const SectionMeshData> mpMeshData = nullptr;
    std::vector<ConstitutiveLaw::Pointer> mConstitutiveLaws;
    std::vector<array_1d<double, 3>> mLateralStrains;
    std::vector<array_1d<double, 3>> mCommittedLateralStrains;
    std::vector<array_1d<double, 6>> mFiberStresses;
    std::vector<array_1d<double, 6>> mFiberStrains;
    array_1d<double, 6> mLastGeneralizedStress = ZeroVector(6);
    array_1d<double, 6> mLastGeneralizedStrain = ZeroVector(6);

    BoundedMatrix<double, 6, 6> mInitialElasticStiffness = ZeroMatrix(6, 6);

    double mTorsionCorrectionFactor = 1.0;
    double mShearCorrectionFactorY = 1.0;
    double mShearCorrectionFactorZ = 1.0;

    // Stored for serialization reconstruction
    std::string mMeshFileName;
    int mIntegrationOrder = 2;
    bool mCenterAtCentroid = false;

    ///@}
    ///@name Private Operations
    ///@{

    static std::shared_ptr<const SectionMeshData> GetOrCreateMeshData(
        const Properties& rProperties,
        const std::string& rMeshFileName,
        const int IntegrationOrder,
        const bool CenterAtCentroid
    );

    static std::shared_ptr<const SectionMeshData> BuildMeshData(
        const Properties& rProperties,
        const std::string& rMeshFileName,
        const int IntegrationOrder,
        const bool CenterAtCentroid
    );

    static GeometryData::IntegrationMethod IntegrationMethodFromOrder(const int Order);

    static void BuildKinematicMatrix(
        const double Y,
        const double Z,
        BoundedMatrix<double, 3, 6>& rH
    );

    void CondenseFiber3D(
        const IndexType FiberIndex,
        const array_1d<double, 3>& rActiveStrain,
        const GeometryType& rElementGeometry,
        const ProcessInfo& rProcessInfo,
        const bool ComputeTangent,
        array_1d<double, 3>& rActiveStress,
        BoundedMatrix<double, 3, 3>& rCondensedTangent
    );

    void ComputeInitialElasticStiffness(const GeometryType& rElementGeometry);

    ///@}
    ///@name Serialization
    ///@{

    friend class Serializer;

    void save(Serializer& rSerializer) const;
    void load(Serializer& rSerializer);

    ///@}
};

///@}

} // namespace Kratos
