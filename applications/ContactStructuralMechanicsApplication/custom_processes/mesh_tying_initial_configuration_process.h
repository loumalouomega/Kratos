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

#pragma once

// System includes

// External includes

// Project includes
#include "processes/process.h"
#include "includes/model_part.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class MeshTyingInitialConfigurationProcess
 * @ingroup ContactStructuralMechanicsApplication
 * @brief This process moves the slave nodes on the initial configuration until the tying constraint is fulfilled by the initial coordinates
 * @details The angular momentum is only conserved, and the rotations are only stress free, if D X_S - M X_M = 0, eq. (3.49) of:
 * Popp, Alexander: Mortar Methods for Computational Contact Mechanics and General Interface Problems, Technische Universität München, jul 2012
 * On flat interfaces it is already fulfilled. On curved interfaces the slave nodes are slightly moved, as proposed there: X_S = D^-1 M X_M.
 * With tri6 and quad8 only the corners have equations. The edge nodes are moved with them as in the transformed shape functions of the corners.
 * The operators are the ones of the conditions, that are not integrated again on the new position. The condition is on the matrices that are used
 * in the solution. With a new integration it could not be fulfilled in general, because the residual hardly depends on the tangential movements.
 * It must be executed after the search and before the first solution. The nodes must not have displacements, and the elements must not store
 * magnitudes computed with the previous coordinates.
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) MeshTyingInitialConfigurationProcess
    : public Process
{
public:
    ///@name Type Definitions
    ///@{

    /// Pointer definition of MeshTyingInitialConfigurationProcess
    KRATOS_CLASS_POINTER_DEFINITION(MeshTyingInitialConfigurationProcess);

    /// The index type
    using IndexType = std::size_t;

    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Constructor
     * @param rConditionsModelPart The model part with the mesh tying conditions
     * @param ThisParameters The parameters of the process
     */
    MeshTyingInitialConfigurationProcess(
        ModelPart& rConditionsModelPart,
        Parameters ThisParameters = Parameters(R"({})")
        );

    /// Destructor.
    ~MeshTyingInitialConfigurationProcess() override = default;

    ///@}
    ///@name Operations
    ///@{

    /// Moves the slave nodes
    void Execute() override;

    /// The default parameters
    const Parameters GetDefaultParameters() const override;

    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const override
    {
        return "MeshTyingInitialConfigurationProcess";
    }

    ///@}
private:
    ///@name Member Variables
    ///@{

    ModelPart& mrConditionsModelPart; /// The model part with the mesh tying conditions

    double mRelativeTolerance;        /// The tolerance for the movement of the nodes, relative to the length of a side

    IndexType mMaxIterations;         /// The maximum number of iterations

    ///@}
}; // Class MeshTyingInitialConfigurationProcess

///@}

} // namespace Kratos
