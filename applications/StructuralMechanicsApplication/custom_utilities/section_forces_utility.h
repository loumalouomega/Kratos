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
#include <unordered_map>
#include <vector>

// Project includes
#include "includes/model_part.h"
#include "custom_utilities/modal_basis_utility.h"

namespace Kratos
{

/**
 * @class SectionForcesUtility
 * @ingroup StructuralMechanicsApplication
 * @brief Force and moment that cross a cut of a structure, from the forces of the elements in the nodes of the cut
 * @details The elements of one side of the cut and the nodes of the cut define it. The sum of the forces of those elements in those nodes is the force that the rest of the structure (or the
 * support) makes on that side, in exact equilibrium with its loads, for any mesh and with solids, shells and beams together. The integral of the stresses is less accurate.
 *
 * The body forces, the inertia and the damping of the elements of the side are in the balance, also their part that goes to the nodes of the cut, and the same for the conditions of the side. So the
 * force is the opposite of all the loads of the side. A force in a node of the cut with a condition that is not in the side is a load of the other side.
 *
 * The axes of the cut are X, its normal, and Y and Z. If X points out of the side, the first force is positive in tension.
 */
class KRATOS_API(STRUCTURAL_MECHANICS_APPLICATION) SectionForcesUtility
{
public:
    KRATOS_CLASS_POINTER_DEFINITION(SectionForcesUtility);

    /// Force and moment in the axes of the cut
    using ResultantType = array_1d<double, 6>;

    /**
     * @brief Constructor with the elements and the conditions of a side, and the nodes of the cut
     * @param rSideModelPart Only the elements with nodes in the cut are used, so it can have more
     */
    SectionForcesUtility(
        ModelPart& rSideModelPart,
        ModelPart& rNodesModelPart,
        Parameters ThisParameters);

    /**
     * @brief Constructor with a plane
     * @details The side has the elements of the model part with their center behind the plane, and the cut has the nodes that they share with the rest of the elements of the model part. If the mesh does
     * not follow the plane, the cut goes along the sides of the elements, and it is also in equilibrium
     */
    SectionForcesUtility(
        ModelPart& rModelPart,
        Parameters ThisParameters);

    static Parameters GetDefaultParameters();

    /// The current state
    ResultantType Calculate() const;

    /**
     * @brief Resultants of the modes of EIGENVECTOR_MATRIX in the nodes. Each row is a mode
     * @details They have the sign of the mode, so the combinations of modes must use them, and not combine the forces of the nodes. The inertia of the side is in the balance
     * @param rEigenvalues Squares of the angular frequencies
     */
    Matrix CalculateModes(const Vector& rEigenvalues) const;

    /**
     * @brief Resultants of other fields, like the static correction of the modes that are not computed
     * @param rBasis It has the order of the degrees of freedom in the columns of the matrices
     * @param rDisplacements Each row is a field
     * @param rAccelerations Accelerations of each field, with the ones of the ground. The forces are K u + M a
     */
    Matrix CalculateFields(
        const ModalBasisUtility& rBasis,
        const Matrix& rDisplacements,
        const Matrix& rAccelerations) const;

    std::size_t NumberOfElements() const { return mElements.size(); }
    std::size_t NumberOfNodes() const { return mNodes.size(); }

    /// Nodes that do not have elements of another side or a support, so no force can cross there. It is often an error in the definition of the cut
    std::vector<std::size_t> GetFreeNodeIds() const { return mFreeNodeIds; }

    /// Nodes that have elements of both sides and also a support, so its reaction is in the force of the section
    std::vector<std::size_t> GetSharedSupportNodeIds() const { return mSharedSupportNodeIds; }

    const array_1d<double, 3>& GetPoint() const { return mPoint; }

private:
    ModelPart* mpModelPart;
    std::vector<Element::Pointer> mElements;
    std::vector<Condition::Pointer> mConditions;
    std::unordered_map<std::size_t, Node::Pointer> mNodes;
    std::vector<std::size_t> mFreeNodeIds, mSharedSupportNodeIds;
    array_1d<double, 3> mPoint;
    BoundedMatrix<double, 3, 3> mAxes;      /// In the rows
    bool mUseDeformedPosition;
    bool mIsDynamic;

    void Initialize(
        ModelPart& rModelPart,
        Parameters ThisParameters);

    Matrix CalculateFields(
        const std::size_t NumberOfFields,
        const std::function<void(const Element&, const Dof<double>&, Vector&, Vector&)>& rGetValues) const;

    /// Adds a force or a moment in the global axes
    void Add(
        const Node& rNode,
        const int Component,
        const double Value,
        ResultantType& rResultant) const;

    ResultantType Rotate(const ResultantType& rResultant) const;
};

} // namespace Kratos
