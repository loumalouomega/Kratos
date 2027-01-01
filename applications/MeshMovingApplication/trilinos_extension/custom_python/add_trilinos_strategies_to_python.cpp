//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:		 BSD License
//					 Kratos default license: kratos/license.txt
//
//  Main authors:    Andreas Winterstein (a.winterstein@tum.de)
//

// System includes

#if defined(KRATOS_PYTHON)
// External includes

// Project includes
#include "includes/define_python.h"
#include "add_trilinos_strategies_to_python.h"

// Project includes
#include "custom_utilities/trilinos_backend.h"
#include "spaces/default_spaces.h"

#include "solving_strategies/strategies/solving_strategy.h"
#include "linear_solvers/linear_solver.h"

// Strategies
#include "custom_strategies/trilinos_laplacian_meshmoving_strategy.h"
#include "custom_strategies/trilinos_structural_meshmoving_strategy.h"


namespace Kratos {
namespace Python {

namespace {

template<class TSparseSpace>
void RegisterMeshMovingStrategies(pybind11::module& m, const std::string& Prefix)
{
    namespace py = pybind11;
    typedef TDefaultDenseSpace<double> TrilinosLocalSpaceType;
    typedef LinearSolver<TSparseSpace, TrilinosLocalSpaceType > TrilinosLinearSolverType;
    typedef typename TSparseSpace::CommunicatorType TrilinosCommunicatorType;

    typedef ImplicitSolvingStrategy< TSparseSpace, TrilinosLocalSpaceType, TrilinosLinearSolverType > TrilinosImplicitSolvingStrategyType;

    using TrilinosLaplacianMeshMovingStrategyType = TrilinosLaplacianMeshMovingStrategy< TSparseSpace, TrilinosLocalSpaceType, TrilinosLinearSolverType>;
    py::class_<TrilinosLaplacianMeshMovingStrategyType, typename TrilinosLaplacianMeshMovingStrategyType::Pointer, TrilinosImplicitSolvingStrategyType>
    (m, (Prefix + "LaplacianMeshMovingStrategy").c_str()).def(py::init<TrilinosCommunicatorType&, ModelPart&, typename TrilinosLinearSolverType::Pointer, int, bool, bool, bool, int>());

    using TrilinosStructuralMeshMovingStrategyType = TrilinosStructuralMeshMovingStrategy< TSparseSpace, TrilinosLocalSpaceType, TrilinosLinearSolverType>;
    py::class_<TrilinosStructuralMeshMovingStrategyType, typename TrilinosStructuralMeshMovingStrategyType::Pointer, TrilinosImplicitSolvingStrategyType>
    (m, (Prefix + "StructuralMeshMovingStrategy").c_str()).def(py::init<TrilinosCommunicatorType&, ModelPart&, typename TrilinosLinearSolverType::Pointer, int, bool, bool, bool, int>());
}

} // anonymous namespace

void AddMeshMovingStrategies(pybind11::module& m)
{
    TrilinosBackend::CallWithActiveSpace([&m]<class TSparseSpace>() {
        RegisterMeshMovingStrategies<TSparseSpace>(m, "Trilinos");
    });
}

} // namespace Python.
} // namespace Kratos.

#endif // KRATOS_PYTHON defined
