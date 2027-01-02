//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    SandboxApplication contributors
//

#pragma once

// System includes


// External includes


// Project includes
#include "includes/kratos_application.h"
#include "custom_conditions/sandbox_condition.h"
#include "custom_elements/sandbox_element.h"


namespace Kratos {

///@name Kratos Globals
///@{

///@}
///@name Type Definitions
///@{

///@}
///@name  Enum's
///@{

///@}
///@name  Functions
///@{

///@}
///@name Kratos Classes
///@{

/// Short class definition.
/** Detail class definition.
*/
class KRATOS_API(SANDBOX_APPLICATION) KratosSandboxApplication : public KratosApplication {
public:
    ///@name Type Definitions
    ///@{

    /// Pointer definition of KratosSandboxApplication
    KRATOS_CLASS_POINTER_DEFINITION(KratosSandboxApplication);

    ///@}
    ///@name Life Cycle
    ///@{

    /// Default constructor.
    KratosSandboxApplication();

    /// Copy constructor.
    KratosSandboxApplication(KratosSandboxApplication const& rOther) = delete;

    ///@}
    ///@name Operators
    ///@{

    /// Assignment operator.
    KratosSandboxApplication& operator=(KratosSandboxApplication const& rOther) = delete;

    ///@}
    ///@name Operations
    ///@{

    void Register() override;

    ///@}
    ///@name Access
    ///@{


    ///@}
    ///@name Inquiry
    ///@{


    ///@}
    ///@name Input and output
    ///@{

    /// Turn back information as a string.
    std::string Info() const override
    {
        return "KratosSandboxApplication";
    }

    /// Print information about this object.
    void PrintInfo(std::ostream& rOStream) const override
    {
        rOStream << Info();
        PrintData(rOStream);
    }

    ///// Print object's data.
    void PrintData(std::ostream& rOStream) const override
    {
        rOStream << "Variables:" << std::endl;
        KratosComponents<VariableData>().PrintData(rOStream);
        rOStream << std::endl;
        rOStream << "Elements:" << std::endl;
        KratosComponents<Element>().PrintData(rOStream);
        rOStream << std::endl;
        rOStream << "Conditions:" << std::endl;
        KratosComponents<Condition>().PrintData(rOStream);
    }

    ///@}
    ///@name Friends
    ///@{


    ///@}

protected:
    ///@name Protected static Member Variables
    ///@{


    ///@}
    ///@name Protected member Variables
    ///@{


    ///@}
    ///@name Protected Operators
    ///@{


    ///@}
    ///@name Protected Operations
    ///@{


    ///@}
    ///@name Protected  Access
    ///@{


    ///@}
    ///@name Protected Inquiry
    ///@{


    ///@}
    ///@name Protected LifeCycle
    ///@{


    ///@}

private:
    ///@name Static Member Variables
    ///@{

    // static const ApplicationCondition  msApplicationCondition;

    ///@}
    ///@name Member Variables
    ///@{

    // Cell elements (8 core + 12 extended + 7 higher-order P3/P4 & serendipity = 27 geometries)
    const SandboxElement mSandboxElement2D3N;
    const SandboxElement mSandboxElement2D6N;
    const SandboxElement mSandboxElement2D10N;
    const SandboxElement mSandboxElement2D15N;
    const SandboxElement mSandboxElement3D4N;
    const SandboxElement mSandboxElement3D10N;
    const SandboxElement mSandboxElement2D4N;
    const SandboxElement mSandboxElement2D8N;
    const SandboxElement mSandboxElement2D9N;
    const SandboxElement mSandboxElement3D8N;
    const SandboxElement mSandboxElement3D20N;
    const SandboxElement mSandboxElement3D27N;
    const SandboxElement mSandboxElementLine2D2N;
    const SandboxElement mSandboxElementLine2D3N;
    const SandboxElement mSandboxElementLine2D4N;
    const SandboxElement mSandboxElementLine2D5N;
    const SandboxElement mSandboxElementLine3D2N;
    const SandboxElement mSandboxElementLine3D3N;
    const SandboxElement mSandboxElementPrism3D6N;
    const SandboxElement mSandboxElementPrism3D15N;
    const SandboxElement mSandboxElementPyramid3D5N;
    const SandboxElement mSandboxElementPyramid3D13N;
    const SandboxElement mSandboxElementTriangle3D3N;
    const SandboxElement mSandboxElementTriangle3D6N;
    const SandboxElement mSandboxElementQuad3D4N;
    const SandboxElement mSandboxElementQuad3D8N;
    const SandboxElement mSandboxElementQuad3D9N;

    // Boundary conditions (13 supported facet geometries)
    const SandboxCondition mSandboxConditionPoint2D1N;
    const SandboxCondition mSandboxConditionPoint3D1N;
    const SandboxCondition mSandboxCondition2D2N;
    const SandboxCondition mSandboxCondition2D3N;
    const SandboxCondition mSandboxCondition2D4N;
    const SandboxCondition mSandboxCondition2D5N;
    const SandboxCondition mSandboxConditionLine3D2N;
    const SandboxCondition mSandboxConditionLine3D3N;
    const SandboxCondition mSandboxCondition3D3N;
    const SandboxCondition mSandboxCondition3D6N;
    const SandboxCondition mSandboxCondition3D4N;
    const SandboxCondition mSandboxCondition3D8N;
    const SandboxCondition mSandboxCondition3D9N;

    ///@}
    ///@name Private Operators
    ///@{


    ///@}
    ///@name Private Operations
    ///@{


    ///@}
    ///@name Private  Access
    ///@{


    ///@}
    ///@name Private Inquiry
    ///@{


    ///@}

}; // Class KratosSandboxApplication

///@}

///@name Type Definitions
///@{

///@}
///@name Input and output
///@{

///@}

}  // namespace Kratos.
