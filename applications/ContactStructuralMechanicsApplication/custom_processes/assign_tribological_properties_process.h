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
#include <array>
#include <map>

// External includes

// Project includes
#include "processes/process.h"
#include "includes/model_part.h"
#include "includes/kratos_parameters.h"
#include "custom_frictional_laws/frictional_law.h"
#include "custom_utilities/tribological_value.h"

namespace Kratos
{
///@name Kratos Classes
///@{

/**
 * @class AssignTribologicalPropertiesProcess
 * @ingroup ContactStructuralMechanicsApplication
 * @brief This process assigns to the slave nodes the frictional law and the parameters defined between the materials in contact
 * @details The conditions, the active set and the convergence criteria look for the law and its parameters first in the nodes, so it is enough to assign them there:
 * - ExecuteInitialize looks for the material (IDENTIFIER of the properties of the parent element) and the state of each surface of the "Contact" model part, and assigns an initial law to its nodes
 * - Execute and ExecuteInitializeSolutionStep update the slave nodes of the paired conditions of the "ComputingContact" model part, so they must be called after the search
 * The values are constant while the step is solved. The ones which are not constant are evaluated by TribologicalValue
 * If a slave node is paired with several pairs of surfaces, the parameters are averaged with the overlap between its conditions and each of them. The law cannot be averaged, so only the pairs with the law of the biggest overlap are considered
 */
class KRATOS_API(CONTACT_STRUCTURAL_MECHANICS_APPLICATION) AssignTribologicalPropertiesProcess
    : public Process
{
public:
    ///@name Type Definitions
    ///@{

    /// Pointer definition of AssignTribologicalPropertiesProcess
    KRATOS_CLASS_POINTER_DEFINITION(AssignTribologicalPropertiesProcess);

    /// Index type definition
    using IndexType = std::size_t;

    /// Geometry type definition
    using GeometryType = Geometry<Node>;

    ///@}
    ///@name Life Cycle
    ///@{

    /**
     * @brief Constructor
     * @param rModelPart The model part which contains the "Contact" and "ComputingContact" ones
     * @param ThisParameters The tribological pairs, the surface states and the materials (the "properties" of the materials file)
     */
    AssignTribologicalPropertiesProcess(
        ModelPart& rModelPart,
        Parameters ThisParameters
        );

    /// Destructor.
    ~AssignTribologicalPropertiesProcess() override = default;

    /// Assignment operator.
    AssignTribologicalPropertiesProcess& operator=(AssignTribologicalPropertiesProcess const& rOther) = delete;

    ///@}
    ///@name Operations
    ///@{

    /**
     * @brief This method updates the law and the parameters of the slave nodes of the paired conditions
     */
    void Execute() override;

    /**
     * @brief This method identifies the surfaces, and assigns an initial law to all their nodes
     */
    void ExecuteInitialize() override;

    /**
     * @brief This method calls Execute
     */
    void ExecuteInitializeSolutionStep() override;

    /**
     * @brief This method provides the defaults parameters to avoid conflicts between the different constructors
     */
    const Parameters GetDefaultParameters() const override;

    /**
     * @brief This method tells if there cannot be friction between any of the materials
     */
    bool IsFrictionless() const;

    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const override
    {
        return "AssignTribologicalPropertiesProcess";
    }

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info();
    }

    ///@}

private:
    ///@name Type Definitions
    ///@{

    /// A material with a given state of its surface
    using Surface = TribologicalValue::Surface;

    /// A point of a surface
    using Location = TribologicalValue::Location;

    /// The law between two surfaces
    struct TribologicalPair
    {
        std::array<Surface, 2> Surfaces;                                                     /// The surfaces. An empty state is valid for any state
        bool IsDefault = false;                                                              /// If it is the one considered for the materials without definition
        FrictionalLaw::Pointer pLaw;                                                         /// The frictional law
        std::vector<std::pair<const Variable<double>*, TribologicalValue>> ParameterValues;  /// The parameters of the law

        /// If all the parameters are constant
        bool IsConstant() const;

        /// If any parameter needs the point of the master surface
        bool IsAttached() const;
    };

    /// The pair considered between a slave and a master surface
    struct SurfaceMatch
    {
        IndexType PairIndex = 0;
        IndexType SlaveSurface = 0;
        IndexType MasterSurface = 0;
    };

    /// The paired conditions of a slave node, and the match (the index in mMatches) of each one
    struct NodalPairings
    {
        Node* pNode = nullptr;
        std::vector<std::pair<IndexType, const Condition*>> Pairings;
    };

    ///@}
    ///@name Member Variables
    ///@{

    ModelPart& mrModelPart;                                                 /// The model part which contains the contact ones
    Parameters mParameters;                                                 /// The settings
    std::vector<TribologicalPair> mPairs;                                   /// The pairs defined
    std::vector<const Variable<double>*> mParameterVariables;               /// The parameters of all the laws
    std::vector<Surface> mSurfaces;                                         /// The surfaces. TRIBOLOGICAL_SURFACE is the position in this vector plus one
    std::vector<SurfaceMatch> mMatches;                                     /// The matches already found
    std::map<std::pair<IndexType, IndexType>, IndexType> mMatchesIndexes;   /// The position in mMatches of each slave and master surfaces

    ///@}
    ///@name Private Operations
    ///@{

    /**
     * @brief This method reads one pair
     * @param rSettings The settings of the pair
     * @param IsDefault If it is the default pair
     */
    void AddPair(
        Parameters Settings,
        const bool IsDefault
        );

    /**
     * @brief This method assigns the names of the materials to their properties (IDENTIFIER), if they do not have one
     */
    void AssignMaterialNames() const;

    /**
     * @brief This method assigns TRIBOLOGICAL_SURFACE to the geometries of the conditions of the contact model part
     */
    void IdentifySurfaces();

    /**
     * @brief This method returns the most specific pair defined for two surfaces
     * @param rSurface1 One surface
     * @param rSurface2 The other surface
     * @return The position in mPairs, the one of the default pair if there is not any defined, the size of mPairs if there is not a default one either
     */
    IndexType FindPair(
        const Surface& rSurface1,
        const Surface& rSurface2
        ) const;

    /**
     * @brief This method returns the position in mMatches of two surfaces. There is an error if there is not a pair for them
     * @param SlaveSurface The slave surface
     * @param MasterSurface The master surface
     */
    IndexType GetMatchIndex(
        const IndexType SlaveSurface,
        const IndexType MasterSurface
        );

    /**
     * @brief This method assigns a law and the values of its parameters to a node
     * @param rNode The node
     * @param rPair The pair with the law
     * @param rValues The values of mParameterVariables
     */
    void AssignToNode(
        Node& rNode,
        const TribologicalPair& rPair,
        const Vector& rValues
        ) const;

    /**
     * @brief This method evaluates the parameters of a pair
     * @param rPair The pair. It must not be shared between threads
     * @param rSlave The slave node
     * @param rMaster The point of the master surface. Without surface if the node is not paired yet
     * @return The values of mParameterVariables, zero in the ones which are not defined
     */
    Vector EvaluateParameters(
        const TribologicalPair& rPair,
        const Location& rSlave,
        const Location& rMaster
        ) const;

    ///@}
}; // Class AssignTribologicalPropertiesProcess

///@}

}  // namespace Kratos.
