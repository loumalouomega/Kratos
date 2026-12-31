// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//   Project Name:        $StructuralMechanicsApplication $
//   Last modified by:    $Author: michael.andre@tum.de   $
//   Date:                $Date:         September 2016   $
//   Revision:            $Revision:                0.0   $

#pragma once


// System includes
#include <cmath>

// External includes

// Project includes
#include "includes/element.h"
#include "includes/condition.h"
#include "includes/process_info.h"
#include "includes/default_interface.h"
#include "solving_strategies/schemes/scheme.h"

// Application includes
#include "custom_utilities/structural_mechanics_element_utilities.h"
#include "structural_mechanics_application_variables.h"

namespace Kratos
{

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

/// An adapter scheme for obtaining mass and stiffness matrices for dynamic eigenvalue problems.
template<class TSparseSpace,
         class TDenseSpace
         >
class EigensolverDynamicScheme : public Scheme<TSparseSpace,TDenseSpace>
{
public:
    ///@name Type Definitions
    ///@{

    KRATOS_CLASS_POINTER_DEFINITION( EigensolverDynamicScheme );

    typedef Scheme<TSparseSpace,TDenseSpace> BaseType;

    typedef typename BaseType::LocalSystemVectorType LocalSystemVectorType;

    typedef typename BaseType::LocalSystemMatrixType LocalSystemMatrixType;

    ///@}
    ///@name Life Cycle
    ///@{

    /// Constructor.
    EigensolverDynamicScheme() : Scheme<TSparseSpace,TDenseSpace>() {}

    /// Destructor.
    ~EigensolverDynamicScheme() override {}

    ///@}
    ///@name Operators
    ///@{

    ///@}
    ///@name Operations
    ///@{

    void CalculateSystemContributions(
        Element& rCurrentElement,
        LocalSystemMatrixType& LHS_Contribution,
        LocalSystemVectorType& RHS_Contribution,
        Element::EquationIdVectorType& EquationId,
        const ProcessInfo& CurrentProcessInfo
    ) override
    {
        KRATOS_TRY

        if (CurrentProcessInfo[BUILD_LEVEL] == 1)
        { // mass matrix
            rCurrentElement.CalculateMassMatrix(LHS_Contribution,CurrentProcessInfo);
            std::size_t LocalSize = LHS_Contribution.size1();
            if (RHS_Contribution.size() != LocalSize)
                RHS_Contribution.resize(LocalSize,false);
            noalias(RHS_Contribution) = ZeroVector(LocalSize);
        }
        else if (CurrentProcessInfo[BUILD_LEVEL] == 2) // stiffness matrix
        {
            rCurrentElement.CalculateLocalSystem(LHS_Contribution,RHS_Contribution,CurrentProcessInfo);
        }
        else if (CurrentProcessInfo[BUILD_LEVEL] == 3) // damping matrix
        {
            rCurrentElement.CalculateDampingMatrix(LHS_Contribution,CurrentProcessInfo);
            if (LHS_Contribution.size1() == 0) {
                AddRayleighDamping(rCurrentElement, LHS_Contribution, CurrentProcessInfo);
            }
            const std::size_t local_size = LHS_Contribution.size1();
            if (RHS_Contribution.size() != local_size) {
                RHS_Contribution.resize(local_size, false);
            }
            noalias(RHS_Contribution) = ZeroVector(local_size);
        }
        else
        {
            KRATOS_ERROR <<"Invalid BUILD_LEVEL" << std::endl;
        }

        rCurrentElement.EquationIdVector(EquationId,CurrentProcessInfo);

        KRATOS_CATCH("")
    }

    void CalculateLHSContribution(
        Element& rCurrentElement,
        LocalSystemMatrixType& LHS_Contribution,
        Element::EquationIdVectorType& EquationId,
        const ProcessInfo& CurrentProcessInfo) override
    {
        KRATOS_TRY

        LocalSystemVectorType RHS_Contribution;
        RHS_Contribution.resize(LHS_Contribution.size1(), false);
        CalculateSystemContributions(
                rCurrentElement,
                LHS_Contribution,
                RHS_Contribution,
                EquationId,
                CurrentProcessInfo);

        KRATOS_CATCH("")
    }

    void CalculateRHSContribution(
        Element& rCurrentElement,
        LocalSystemVectorType& RHS_Contribution,
        Element::EquationIdVectorType& EquationId,
        const ProcessInfo& CurrentProcessInfo) override
    {
        KRATOS_TRY

        rCurrentElement.CalculateRightHandSide(RHS_Contribution,CurrentProcessInfo);

        rCurrentElement.EquationIdVector(EquationId,CurrentProcessInfo);

        KRATOS_CATCH("")
    }

    void CalculateSystemContributions(
        Condition& rCurrentCondition,
        LocalSystemMatrixType& LHS_Contribution,
        LocalSystemVectorType& RHS_Contribution,
        Condition::EquationIdVectorType& EquationId,
        const ProcessInfo& CurrentProcessInfo) override
    {
        KRATOS_TRY

        if (CurrentProcessInfo[BUILD_LEVEL] == 1)
        { // mass matrix
            rCurrentCondition.CalculateMassMatrix(LHS_Contribution,CurrentProcessInfo);
            std::size_t LocalSize = LHS_Contribution.size1();
            if (RHS_Contribution.size() != LocalSize)
            {
                RHS_Contribution.resize(LocalSize,false);
            }
            noalias(RHS_Contribution) = ZeroVector(LocalSize);
        }
        else if (CurrentProcessInfo[BUILD_LEVEL] == 2) // stiffness matrix
        {
            rCurrentCondition.CalculateLocalSystem(LHS_Contribution,RHS_Contribution,CurrentProcessInfo);
        }
        else if (CurrentProcessInfo[BUILD_LEVEL] == 3) // damping matrix
        {
            rCurrentCondition.CalculateDampingMatrix(LHS_Contribution,CurrentProcessInfo);
            const std::size_t local_size = LHS_Contribution.size1();
            if (RHS_Contribution.size() != local_size) {
                RHS_Contribution.resize(local_size, false);
            }
            noalias(RHS_Contribution) = ZeroVector(local_size);
        }
        else
        {
            KRATOS_ERROR <<"Invalid BUILD_LEVEL" << std::endl;
        }

        rCurrentCondition.EquationIdVector(EquationId,CurrentProcessInfo);

        KRATOS_CATCH("")
    }

    void CalculateLHSContribution(
        Condition& rCurrentCondition,
        LocalSystemMatrixType& LHS_Contribution,
        Condition::EquationIdVectorType& EquationId,
        const ProcessInfo& CurrentProcessInfo) override
    {
        KRATOS_TRY

        LocalSystemVectorType RHS_Contribution;
        RHS_Contribution.resize(LHS_Contribution.size1(), false);
        CalculateSystemContributions(
                rCurrentCondition,
                LHS_Contribution,
                RHS_Contribution,
                EquationId,
                CurrentProcessInfo);

        KRATOS_CATCH("")
    }

    void CalculateRHSContribution(
        Condition& rCurrentCondition,
        LocalSystemVectorType& RHS_Contribution,
        Element::EquationIdVectorType& EquationId,
        const ProcessInfo& CurrentProcessInfo) override
    {
        KRATOS_TRY

        rCurrentCondition.CalculateRightHandSide(RHS_Contribution,CurrentProcessInfo);

        rCurrentCondition.EquationIdVector(EquationId,CurrentProcessInfo);

        KRATOS_CATCH("")
    }

    ///@}

private:
    ///@name Private Operations
    ///@{

    /**
     * @brief Rayleigh damping of the elements that do not have a damping matrix of their own
     * @param rElement The element
     * @param rDampingMatrix The damping matrix. It is not changed if there is no Rayleigh damping
     * @param rCurrentProcessInfo The current process info
     */
    static void AddRayleighDamping(
        Element& rElement,
        LocalSystemMatrixType& rDampingMatrix,
        const ProcessInfo& rCurrentProcessInfo)
    {
        const double alpha = StructuralMechanicsElementUtilities::GetRayleighAlpha(rElement.GetProperties(), rCurrentProcessInfo);
        const double beta = StructuralMechanicsElementUtilities::GetRayleighBeta(rElement.GetProperties(), rCurrentProcessInfo);

        const auto add_matrix = [&rDampingMatrix](const LocalSystemMatrixType& rMatrix, const double Factor) {
            if (rDampingMatrix.size1() == 0) {
                rDampingMatrix.resize(rMatrix.size1(), rMatrix.size2(), false);
                noalias(rDampingMatrix) = ZeroMatrix(rMatrix.size1(), rMatrix.size2());
            }
            noalias(rDampingMatrix) += Factor * rMatrix;
        };

        LocalSystemMatrixType matrix;
        if (std::abs(alpha) > 0.0) {
            rElement.CalculateMassMatrix(matrix, rCurrentProcessInfo);
            if (matrix.size1() != 0) add_matrix(matrix, alpha);
        }
        if (std::abs(beta) > 0.0) {
            rElement.CalculateLeftHandSide(matrix, rCurrentProcessInfo);
            if (matrix.size1() != 0) add_matrix(matrix, beta);
        }
    }

    ///@}

}; /* Class Scheme */

///@}

///@name Type Definitions
///@{

///@}

}  /* namespace Kratos.*/

