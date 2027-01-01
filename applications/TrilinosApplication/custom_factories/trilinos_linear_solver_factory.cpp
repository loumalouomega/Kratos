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

// Project includes

// Linear solvers
#include "trilinos_linear_solver_factory.h"
#include "spaces/default_spaces.h"
#include "linear_solvers/fallback_linear_solver.h"

#ifndef TRILINOS_EXCLUDE_AZTEC_SOLVER
#include "external_includes/aztec_solver.h"
#endif

#ifndef TRILINOS_EXCLUDE_AMESOS_SOLVER
#include "external_includes/amesos_solver.h"
#endif

#ifndef TRILINOS_EXCLUDE_AMESOS2_SOLVER
#include "external_includes/amesos2_solver.h"
#endif

#ifndef TRILINOS_EXCLUDE_ML_SOLVER
#include "external_includes/ml_solver.h"
#endif

#include "external_includes/amgcl_mpi_solver.h"
#include "external_includes/amgcl_mpi_schur_complement_solver.h"
#include "external_includes/trilinos_monotonicity_preserving_solver.h"

#if defined(HAVE_TPETRA) && defined(HAVE_BELOS)
#include "external_includes/belos_solver.h"
#endif

#if defined(HAVE_TPETRA) && defined(HAVE_BELOS) && defined(HAVE_MUELU)
#include "external_includes/muelu_solver.h"
#endif

namespace Kratos {

namespace {
    /// Registers a linear solver, under all the given names, in the components of the corresponding sparse space
    template<class TSparseSpace, class TSolverType>
    void RegisterSolver(const std::initializer_list<std::string>& rNames)
    {
        using TrilinosLocalSpaceType = TDefaultDenseSpace<double>;
        static const auto solver_factory = TrilinosLinearSolverFactory<TSparseSpace, TrilinosLocalSpaceType, TSolverType>();
        for (const auto& r_name : rNames) {
            KratosComponents<LinearSolverFactory<TSparseSpace, TrilinosLocalSpaceType>>::Add(r_name, solver_factory);
        }
    }

    template<class TSparseSpace>
    void RegisterSolvers()
    {
        using TrilinosLocalSpaceType = TDefaultDenseSpace<double>;

        RegisterSolver<TSparseSpace, FallbackLinearSolver<TSparseSpace, TrilinosLocalSpaceType>>({"fallback_linear_solver"});
        RegisterSolver<TSparseSpace, AmgclMPISolver<TSparseSpace, TrilinosLocalSpaceType>>({"amgcl"});
        RegisterSolver<TSparseSpace, AmgclMPISchurComplementSolver<TSparseSpace, TrilinosLocalSpaceType>>({"amgcl_schur_complement"});
        RegisterSolver<TSparseSpace, TrilinosMonotonicityPreservingSolver<TSparseSpace, TrilinosLocalSpaceType>>({"monotonicity_preserving"});

#ifndef TRILINOS_EXCLUDE_AMESOS2_SOLVER
        RegisterSolver<TSparseSpace, Amesos2Solver<TSparseSpace, TrilinosLocalSpaceType>>({"amesos2", "klu2", "mumps2", "super_lu_dist2", "basker"});
#endif

        if constexpr (TSparseSpace::LinearAlgebraLibrary() == TrilinosLinearAlgebraLibrary::EPETRA) {
#ifndef TRILINOS_EXCLUDE_AZTEC_SOLVER
            RegisterSolver<TSparseSpace, AztecSolver<TSparseSpace, TrilinosLocalSpaceType>>({"aztec", "cg", "bicgstab", "gmres"});
#endif
#ifndef TRILINOS_EXCLUDE_AMESOS_SOLVER
            RegisterSolver<TSparseSpace, AmesosSolver<TSparseSpace, TrilinosLocalSpaceType>>({"amesos", "klu", "super_lu_dist", "mumps"});
#endif
#ifndef TRILINOS_EXCLUDE_ML_SOLVER
            RegisterSolver<TSparseSpace, MultiLevelSolver<TSparseSpace, TrilinosLocalSpaceType>>({"multi_level"});
#endif
        } else {
            // The Tpetra replacements of the Epetra packages are also registered with the names of the solvers they replace,
            // the settings of which are translated by the factory (see trilinos_legacy_solver_settings.h)
#if defined(HAVE_TPETRA) && defined(HAVE_BELOS)
            RegisterSolver<TSparseSpace, BelosSolver<TSparseSpace, TrilinosLocalSpaceType>>({"belos", "cg", "bicgstab", "gmres", "aztec"});
#endif
#if defined(HAVE_TPETRA) && !defined(TRILINOS_EXCLUDE_AMESOS2_SOLVER)
            RegisterSolver<TSparseSpace, Amesos2Solver<TSparseSpace, TrilinosLocalSpaceType>>({"amesos", "klu", "super_lu_dist", "mumps"});
#endif
#if defined(HAVE_TPETRA) && defined(HAVE_BELOS) && defined(HAVE_MUELU)
            RegisterSolver<TSparseSpace, MueLuSolver<TSparseSpace, TrilinosLocalSpaceType>>({"muelu", "multi_level"});
#endif
        }
    }
}

void RegisterTrilinosLinearSolvers()
{
#ifdef HAVE_EPETRA
    RegisterSolvers<TrilinosSparseSpaceType>();
#endif
#ifdef HAVE_TPETRA
    RegisterSolvers<TrilinosExperimentalSparseSpaceType>();
#endif
}

#ifdef HAVE_EPETRA
template class KratosComponents<TrilinosLinearSolverFactoryType>;
#endif
#ifdef HAVE_TPETRA
template class KratosComponents<TrilinosExperimentalLinearSolverFactoryType>;
#endif
}
