//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//

#pragma once


// System includes
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <vector>

// Project includes
#include "includes/kratos_parameters.h"
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @class CrackInsertionUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Inserts a crack, given by its own mesh, in a mesh of triangles or tetrahedra
 * @details The crack is a polyline in 2D or a surface of triangles in 3D, and its fronts are some of its borders. It is given by two functions: phi, the distance to the surface with sign, and psi, the
 * distance to the front, negative in the crack. Out of the front both come from the plane that is tangent to the crack there. The other borders of the crack must be out of the body. The steps are:
 *
 * 1. The mesh is refined near the front, with the bisection of the longest edges (M.C. Rivara, Int. J. Numer. Meth. Eng. 40, 1997).
 * 2. The nodes that are near the surface are moved to it along an edge, if they do not leave the boundaries of the body and of the materials. The other edges that cross the surface are bisected there.
 * 3. The same is done in the edges of the surface that cross the front, so that the front is made of edges.
 * 4. The nodes of the crack are duplicated, except the ones of the front. The conditions follow the element that has them.
 * 5. Optionally, the mesh becomes quadratic.
 *
 * The elements that change keep the type, the properties and the sub model parts of the old ones. A node in an edge is in the sub model parts of its entities, and in the ones that have both ends of the edge, if it is
 * in the boundary. The historical values of the nodes are interpolated. It must be called after the mesh is read, before the degrees of freedom are added.
 *
 * The results are the sub model parts "front_part"_1, "front_part"_2..., one for each continuous front in the mesh, and "lips_part", with the nodes of both lips (and with conditions, if "lips_condition" has its
 * name). They can be used by CrackFrontUtility.
 *
 * Settings:
 * - "front_size": size of the elements near the front. If it is zero the mesh is not refined.
 * - "refinement_radius": distance to the front with that size
 * - "growth": increase of the size of the elements with the distance after that
 * - "snapping_ratio": the nodes are moved if the distance is less than this part of the edge
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) CrackInsertionUtility
{
public:
    using Array3 = array_1d<double, 3>;
    using IndexType = std::size_t;
    using ConnectivitiesType = std::vector<std::vector<IndexType>>;

    /// Position with respect to the crack
    struct Location
    {
        double Phi = 0.0;
        double Psi = 0.0;
        IndexType Front = 0;    /// The nearest one
    };

    /**
     * @param rModelPart The root model part
     * @param rPoints One row for each point of the crack
     * @param rCells Segments in 2D, or triangles in 3D, of the crack. They must have the same orientation
     * @param rFronts Points of each front in order. In the closed ones the last point is the first one. In 2D they have only one
     */
    CrackInsertionUtility(
        ModelPart& rModelPart,
        const Matrix& rPoints,
        const ConnectivitiesType& rCells,
        const ConnectivitiesType& rFronts,
        Parameters ThisParameters);

    static Parameters GetDefaultParameters();

    Location Locate(const Array3& rPoint) const;

    /// Returns the front of the crack that each front of the mesh comes from. It is empty if the crack divides the body, or if it is out of it
    std::vector<IndexType> Insert();

    /// Smallest quality of the elements after the insertion: 1 in the regular ones, and 0 in the ones without volume
    double GetMinimumQuality() const;

private:
    struct Entity
    {
        std::vector<int> Nodes;
        int Origin = -1;            /// Position in the original container
        bool IsModified = false;
    };

    /// The elements, the conditions, the elements of a lower dimension and the boundaries
    enum EntityType {BODY = 0, CONDITION = 1, LOWER = 2, SKIN = 3, NUMBER_OF_TYPES = 4};

    using EdgeType = std::pair<int, int>;

    ModelPart& mrModelPart;
    int mDimension;

    // Crack
    std::vector<Array3> mPoints, mCellNormals, mPointNormals, mPointDirections;
    ConnectivitiesType mCells, mFronts;
    std::vector<double> mCellRadii;
    std::vector<Array3> mCellCenters;
    std::map<std::pair<IndexType, IndexType>, std::pair<Array3, int>> mCellEdges;   /// Normal and number of cells. The number is -1-i in the front i
    std::vector<int> mPointFronts;                                                  /// -1 if it is not in a front
    std::vector<bool> mIsBorder;

    // Settings
    double mFrontSize, mRefinementRadius, mGrowth, mSnappingRatio;
    bool mIsQuadratic;
    std::string mFrontPart, mLipsPart, mLipsCondition;

    // Mesh
    std::vector<Array3> mNodes;
    std::vector<Node*> mOldNodes;
    std::vector<std::vector<std::pair<int, double>>> mNodeWeights;      /// The old nodes that give the values of the new ones
    std::vector<std::vector<int>> mFreeParts;                           /// The sub model parts of a node that do not come from its entities
    std::vector<double> mPhi, mPsi;
    std::vector<Entity> mEntities[NUMBER_OF_TYPES];
    std::vector<std::vector<int>> mNodeEntities[NUMBER_OF_TYPES];
    std::vector<Array3> mSkinNormals;
    std::vector<ModelPart*> mParts;
    std::vector<std::vector<int>> mEntityParts[NUMBER_OF_TYPES];        /// Of each original entity
    std::vector<Element*> mOldElements, mOldLowerElements;
    std::vector<Condition*> mOldConditions;
    std::vector<Properties::Pointer> mLipProperties;                    /// Of the new conditions, which do not have an old one
    std::vector<std::vector<int>> mLipFaces;
    double mMinimumQuality = 0.0;

    void ReadMesh();

    void Refine();

    void Cut();

    void CutFront();

    std::vector<IndexType> Separate();

    void MakeQuadratic(
        std::vector<std::vector<int>>& rFronts,
        std::unordered_set<int>& rLips);

    void WriteMesh(
        const std::vector<std::vector<int>>& rFronts,
        const std::unordered_set<int>& rLips,
        const std::vector<int>& rOldCrackNodes);

    double CalculateFrontDistance(const Array3& rPoint) const;

    double CalculateLength(const int First, const int Second) const { return norm_2(mNodes[First] - mNodes[Second]); }

    double CalculateQuality(const Entity& rEntity) const;

    std::vector<int> GetEntities(const EntityType Type, const int First, const int Second) const;

    std::vector<EdgeType> GetEdges(const std::vector<int>& rNodes) const;

    bool HasPart(const int NodeIndex, const int Part) const;

    /// Adds a node in an edge, without changes in the entities
    int AddNode(const int First, const int Second, const double Ratio);

    /// Adds a node in an edge and divides its entities
    int Bisect(const int First, const int Second, const double Ratio);

    /// Moves a node along an edge if it is possible
    bool Move(const int Moved, const int Other, const double Ratio);

    /// Moves or divides the edges in some points. The crossings are the edge and the relative position
    std::vector<int> ApplyCrossings(std::vector<std::pair<EdgeType, double>>& rCrossings);

    template<class TFunction>
    static bool FindRoot(TFunction&& rFunction, const double FirstValue, const double SecondValue, const double Tolerance, double& rRatio);
};

} // namespace Kratos
