//  KRATOS  _____     _ _ _
//         |_   _| __(_) (_)_ __   ___  ___
//           | || '__| | | | '_ \ / _ \/ __|
//           | || |  | | | | | | | (_) \__
//           |_||_|  |_|_|_|_| |_|\___/|___/ APPLICATION
//
//  License:        BSD License
//                  Kratos default license: kratos/license.txt
//
//  Main authors:   Vicente Mataix Ferrandiz
//                  Philipp Bucher
//

#pragma once

// System includes

// External includes

// Project includes
#include "spaces/default_spaces.h"
#include "trilinos_space.h"
#ifdef HAVE_TPETRA
#include "trilinos_space_experimental.h"
#endif
#include "factories/linear_solver_factory.h"
#include "custom_utilities/trilinos_legacy_solver_settings.h"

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

/**
 * @class TrilinosLinearSolverFactory
 * @ingroup KratosCore
 * @brief Here we add the functions needed for the registration of linear solvers
 * @details Defines the standard linear solver factory
 * @author Vicente Mataix Ferrandiz
 * @tparam TSparseSpace The sparse space definition
 * @tparam TLocalSpace The dense space definition
 * @tparam TLinearSolverType The linear solver type
 */
template <typename TSparseSpace, typename TLocalSpace, typename TLinearSolverType>
class KRATOS_API(TRILINOS_APPLICATION) TrilinosLinearSolverFactory
    : public LinearSolverFactory<TSparseSpace,TLocalSpace>
{
    ///@name Type Definitions
    ///@{

    /// The definition of the preconditioner
    using LinearSolverType = LinearSolver<TSparseSpace,TLocalSpace>;

    ///@}
protected:
    ///@name Protected Operators
    ///@{

    /**
     * @brief This method is an auxiliar method to create a new solver
     * @return The pointer to the solver of interest
     */
    typename LinearSolverType::Pointer CreateSolver(Kratos::Parameters settings) const override
    {
        if constexpr (TSparseSpace::LinearAlgebraLibrary() == TrilinosLinearAlgebraLibrary::TPETRA) {
            // The settings may be the ones of a solver that only works with Epetra
            settings = TrilinosLegacySolverSettings::Translate(settings);
        }
        return typename LinearSolverType::Pointer(new TLinearSolverType(settings));
    }
    ///@}
};

///@}

///@name Type Definitions
///@{

///@}
///@name Input and output
///@{

/// output stream function
template <typename TSparseSpace, typename TLocalSpace, typename TLinearSolverType>
inline std::ostream& operator << (std::ostream& rOStream,
                                  const TrilinosLinearSolverFactory<TSparseSpace,TLocalSpace,TLinearSolverType>& rThis)
{
    rOStream << "TrilinosLinearSolverFactory" << std::endl;
    return rOStream;
}

///@}
///@name Input and output

///@}

void RegisterTrilinosLinearSolvers();

#ifdef HAVE_EPETRA
using TrilinosSparseSpaceType = TrilinosSpace<Epetra_FECrsMatrix, Epetra_FEVector>;
#endif
#ifdef HAVE_TPETRA
using TrilinosExperimentalSparseSpaceType = TrilinosSpaceExperimental<Tpetra::FECrsMatrix<>, Tpetra::FEMultiVector<>>;
#endif
using TrilinosLocalSpaceType = TDefaultDenseSpace<double>;

#ifdef HAVE_EPETRA
using TrilinosLinearSolverFactoryType = LinearSolverFactory<TrilinosSparseSpaceType,  TrilinosLocalSpaceType>;
#endif
#ifdef HAVE_TPETRA
using TrilinosExperimentalLinearSolverFactoryType = LinearSolverFactory<TrilinosExperimentalSparseSpaceType, TrilinosLocalSpaceType>;
#endif

#ifdef HAVE_EPETRA
#ifdef KRATOS_REGISTER_TRILINOS_LINEAR_SOLVER
#undef KRATOS_REGISTER_TRILINOS_LINEAR_SOLVER
#endif
#define KRATOS_REGISTER_TRILINOS_LINEAR_SOLVER(name, reference) ; \
    KratosComponents<TrilinosLinearSolverFactoryType>::Add(name, reference);
#endif

#ifdef HAVE_TPETRA
#ifdef KRATOS_REGISTER_TRILINOS_EXPERIMENTAL_LINEAR_SOLVER
#undef KRATOS_REGISTER_TRILINOS_EXPERIMENTAL_LINEAR_SOLVER
#endif
#define KRATOS_REGISTER_TRILINOS_EXPERIMENTAL_LINEAR_SOLVER(name, reference) ; \
    KratosComponents<TrilinosExperimentalLinearSolverFactoryType>::Add(name, reference);
#endif

#ifdef HAVE_EPETRA
KRATOS_API_EXTERN template class KRATOS_API(TRILINOS_APPLICATION) KratosComponents<TrilinosLinearSolverFactoryType>;
#endif
#ifdef HAVE_TPETRA
KRATOS_API_EXTERN template class KRATOS_API(TRILINOS_APPLICATION) KratosComponents<TrilinosExperimentalLinearSolverFactoryType>;
#endif

}  // namespace Kratos.
