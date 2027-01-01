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
#include <functional>
#include <string>
#include <utility>
#include <vector>

// Project includes
#include "includes/model_part.h"

namespace Kratos
{

/**
 * @class SimplexMeshEditor
 * @ingroup StructuralMechanicsApplication
 * @brief Refines a mesh of linear triangles or tetrahedra with the bisection of the longest edges (M.C. Rivara, Int. J. Numer. Meth. Eng. 40, 1997), which keeps the quality of the elements
 * @details The mesh is copied, changed and written again. The elements and the conditions that change keep the type, the properties, the data and the sub model parts of the old ones. A node in an edge is in the
 * sub model parts of its entities, and in the ones that have both ends of the edge, if it is in the boundary. The historical values of the nodes are interpolated, and it has the degrees of freedom of the old
 * ones, fixed if they are fixed in all of them.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) SimplexMeshEditor
{
public:
    using Array3 = array_1d<double, 3>;
    using IndexType = std::size_t;

    /// The root model part
    explicit SimplexMeshEditor(ModelPart& rModelPart) : mrModelPart(rModelPart) {}

    virtual ~SimplexMeshEditor() = default;

    /**
     * @brief Divides the elements until their longest edge is near the size that is asked for, which is the mean of the ones of their nodes
     * @details The new elements are initialized, and they have the INTERNAL_VARIABLES of the nearest integration point of the old one. So it can be done between two steps, if the state of the laws is there.
     * @param rNodalSizes In the order of the nodes
     * @return The number of new nodes
     */
    IndexType RefineMesh(const std::vector<double>& rNodalSizes);

    /// Smallest quality of the elements after the changes: 1 in the regular ones, and 0 in the ones without volume
    double GetMinimumQuality() const { return mMinimumQuality; }

protected:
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
    int mDimension = 0;
    bool mIsQuadratic = false;                                          /// All the entities are written with the quadratic version of their type
    double mMinimumQuality = 0.0;

    // Mesh
    std::vector<Array3> mNodes;
    std::vector<Node*> mOldNodes;
    std::vector<std::vector<std::pair<int, double>>> mNodeWeights;      /// The old nodes that give the values of the new ones
    std::vector<std::vector<int>> mFreeParts;                           /// The sub model parts of a node that do not come from its entities
    std::vector<Entity> mEntities[NUMBER_OF_TYPES];
    std::vector<std::vector<int>> mNodeEntities[NUMBER_OF_TYPES];
    std::vector<Array3> mSkinNormals;
    std::vector<ModelPart*> mParts;
    std::vector<std::vector<int>> mEntityParts[NUMBER_OF_TYPES];        /// Of each original entity
    std::vector<Element*> mOldElements, mOldLowerElements;
    std::vector<Condition*> mOldConditions;
    std::string mNewConditionName;                                      /// Of the conditions that do not have an old one
    std::vector<Properties::Pointer> mNewConditionProperties;

    void ReadMesh();

    /// Bisects the elements while rIsLarge(element, length of the longest edge)
    void Refine(const std::function<bool(const int, const double)>& rIsLarge);

    /// Returns the nodes in the order of mNodes
    std::vector<Node::Pointer> WriteMesh(const bool TransferState = false);

    void TransferElementState(
        Element& rOld,
        Element& rNew) const;

    double CalculateLength(const int First, const int Second) const { return norm_2(mNodes[First] - mNodes[Second]); }

    double CalculateQuality(const Entity& rEntity) const;

    std::vector<int> GetEntities(const EntityType Type, const int First, const int Second) const;

    std::vector<EdgeType> GetEdges(const std::vector<int>& rNodes) const;

    bool HasPart(const int NodeIndex, const int Part) const;

    /// Adds a node in an edge, without changes in the entities
    int AddNode(const int First, const int Second, const double Ratio);

    /// Adds a node in an edge and divides its entities
    int Bisect(const int First, const int Second, const double Ratio);

    static std::vector<std::vector<int>> GetFaces(const std::vector<int>& rNodes);

    static std::vector<int> GetSorted(std::vector<int> Nodes);

    static bool Contains(
        const std::vector<int>& rNodes,
        const int NodeIndex);

    static std::string GetQuadraticName(
        const std::string& rName,
        const int LocalDimension);
};

} // namespace Kratos
