//  KRATOS  _____     _ _ _
//         |_   _| __(_) (_)_ __   ___  ___
//           | || '__| | | | '_ \ / _ \/ __|
//           | || |  | | | | | | | (_) \__
//           |_||_|  |_|_|_|_| |_|\___/|___/ APPLICATION
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Riccardo Rossi
//                   Vicente Mataix Ferrandiz
//

#if defined(KRATOS_PYTHON)

// System includes

// External includes

// Project includes
#include "includes/define_python.h"
#include "spaces/default_spaces.h"
#include "includes/model_part.h"

// Linear solvers
#include "custom_utilities/linear_solver_trilinos.h"
#include "custom_utilities/trilinos_backend.h"
#include "linear_solvers/fallback_linear_solver.h"
#include "custom_factories/trilinos_linear_solver_factory.h"

//teuchos parameter list
#include "Teuchos_ParameterList.hpp"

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

#if defined(HAVE_TPETRA) && defined(HAVE_BELOS)
#include "external_includes/belos_solver.h"
#endif

#if defined(HAVE_TPETRA) && defined(HAVE_BELOS) && defined(HAVE_MUELU)
#include "external_includes/muelu_solver.h"
#endif

namespace Kratos::Python
{

namespace py = pybind11;

namespace
{

using TrilinosLocalSpaceType = TDefaultDenseSpace<double>;

/// Registers a linear solver that has the interface that is common to all of them
template<class TSolverType, class TSparseSpace>
auto RegisterLinearSolver(pybind11::module& m, const std::string& rName)
{
    return py::class_<TSolverType, typename TSolverType::Pointer, LinearSolver<TSparseSpace, TrilinosLocalSpaceType>>(m, rName.c_str())
        .def(py::init<Parameters>())
        .def("__str__", PrintObject<TSolverType>)
        ;
}

/// Registers the linear solvers that are available for all the linear algebra libraries
template<class TSparseSpace>
void RegisterCommonLinearSolvers(pybind11::module& m)
{
    using TrilinosLinearSolverType = LinearSolver<TSparseSpace, TrilinosLocalSpaceType>;
    py::class_<TrilinosLinearSolverType, typename TrilinosLinearSolverType::Pointer > (m,"TrilinosLinearSolver")
        .def(py::init<>())
        .def("Solve", [](TrilinosLinearSolverType& rSolver, typename TSparseSpace::MatrixType& rA, typename TSparseSpace::VectorType& rX, typename TSparseSpace::VectorType& rB) {
            rSolver.Solve(rA, rX, rB);
        })
        ;

    using TrilinosFallbackLinearSolverType = FallbackLinearSolver<TSparseSpace, TrilinosLocalSpaceType>;
    py::class_<TrilinosFallbackLinearSolverType, typename TrilinosFallbackLinearSolverType::Pointer, TrilinosLinearSolverType>(m, "TrilinosFallbackLinearSolver")
        .def(py::init<Parameters>())
        .def(py::init<const std::vector<typename TrilinosLinearSolverType::Pointer>&, Parameters>())
        // .def("AddSolver", [](TrilinosFallbackLinearSolverType& rSelf, TrilinosLinearSolverType::Pointer pSolver) {
        //     rSelf.AddSolver(pSolver);
        // })
        // .def("AddSolver", [](TrilinosFallbackLinearSolverType& rSelf, const Parameters ThisParameters) {
        //     rSelf.AddSolver(ThisParameters);
        // })
        .def("GetSolvers", &TrilinosFallbackLinearSolverType::GetSolvers)
        // .def("SetSolvers", &TrilinosFallbackLinearSolverType::SetSolvers)
        .def("GetResetSolverEachTry", &TrilinosFallbackLinearSolverType::GetResetSolverEachTry)
        // .def("SetResetSolverIndexEachTry", &TrilinosFallbackLinearSolverType::SetResetSolverIndexEachTry)
        .def("GetParameters", &TrilinosFallbackLinearSolverType::GetParameters)
        .def("GetCurrentSolverIndex", &TrilinosFallbackLinearSolverType::GetCurrentSolverIndex)
        .def("ClearCurrentSolverIndex", &TrilinosFallbackLinearSolverType::ClearCurrentSolverIndex)
        ;

#ifndef TRILINOS_EXCLUDE_AMESOS2_SOLVER
    using Amesos2SolverType = Amesos2Solver<TSparseSpace, TrilinosLocalSpaceType>;
    RegisterLinearSolver<Amesos2SolverType, TSparseSpace>(m, "Amesos2Solver")
        .def(py::init<const std::string&, Teuchos::ParameterList&>())
        .def_static("HasSolver", &Amesos2SolverType::HasSolver)
        ;
#endif

    RegisterLinearSolver<AmgclMPISolver<TSparseSpace, TrilinosLocalSpaceType>, TSparseSpace>(m, "AmgclMPISolver");
    RegisterLinearSolver<AmgclMPISchurComplementSolver<TSparseSpace, TrilinosLocalSpaceType>, TSparseSpace>(m, "AmgclMPISchurComplementSolver");

    using TrilinosLinearSolverFactoryType = LinearSolverFactory<TSparseSpace, TrilinosLocalSpaceType>;
    py::class_<TrilinosLinearSolverFactoryType, typename TrilinosLinearSolverFactoryType::Pointer>(m, "TrilinosLinearSolverFactory")
        .def( py::init< >() )
        .def("Create",&TrilinosLinearSolverFactoryType::Create)
        .def("Has",&TrilinosLinearSolverFactoryType::Has)
        ;
}

#ifdef HAVE_EPETRA
/// Registers the linear solvers of the packages that only work with Epetra
void RegisterEpetraLinearSolvers(pybind11::module& m)
{
    using TrilinosSparseSpaceType = TrilinosBackend::EpetraSparseSpaceType;
    using TrilinosLinearSolverType = LinearSolver<TrilinosSparseSpaceType, TrilinosLocalSpaceType>;

#ifndef TRILINOS_EXCLUDE_AZTEC_SOLVER
    using AztecSolverType = AztecSolver<TrilinosSparseSpaceType, TrilinosLocalSpaceType >;
    py::class_<AztecSolverType, typename AztecSolverType::Pointer, TrilinosLinearSolverType >
    (m,"AztecSolver")
        .def(py::init< Teuchos::ParameterList&, std::string, Teuchos::ParameterList&, double, int, int >())
        .def(py::init<Parameters>())
        .def("SetScalingType", &AztecSolverType::SetScalingType)
        .def("__str__", PrintObject<AztecSolverType>)
        ;

    py::enum_<AztecScalingType>(m,"AztecScalingType")
        .value("NoScaling", NoScaling)
        .value("LeftScaling", LeftScaling)
        .value("SymmetricScaling", SymmetricScaling)
        ;
#endif

#ifndef TRILINOS_EXCLUDE_AMESOS_SOLVER
    using AmesosSolverType = AmesosSolver<TrilinosSparseSpaceType, TrilinosLocalSpaceType >;
    py::class_<AmesosSolverType, typename AmesosSolverType::Pointer, TrilinosLinearSolverType >
    (m,"AmesosSolver").def( py::init<const std::string&, Teuchos::ParameterList& >())
        .def(py::init<Parameters>())
        .def_static("HasSolver", &AmesosSolverType::HasSolver)
        .def("__str__", PrintObject<AmesosSolverType>)
        ;
#endif

#ifndef TRILINOS_EXCLUDE_ML_SOLVER
    using MLSolverType = MultiLevelSolver<TrilinosSparseSpaceType, TrilinosLocalSpaceType >;
    py::class_<MLSolverType, typename MLSolverType::Pointer, TrilinosLinearSolverType >
    (m,"MultiLevelSolver").def( py::init<Teuchos::ParameterList&, Teuchos::ParameterList&, double, int >())
        .def(py::init<Parameters>())
        .def("SetScalingType", &MLSolverType::SetScalingType)
        .def("SetReformPrecAtEachStep", &MLSolverType::SetReformPrecAtEachStep)
        .def("__str__", PrintObject<MLSolverType>)
        .def_static("SetDefaults", &MLSolverType::SetDefaults)
        ;

    py::enum_<MLSolverType::ScalingType>(m,"MLSolverScalingType")
        .value("NoScaling", MLSolverType::NoScaling)
        .value("LeftScaling", MLSolverType::LeftScaling)
        ;
#endif
}
#endif

#ifdef HAVE_TPETRA
/// Registers the linear solvers of the packages that only work with Tpetra
void RegisterTpetraLinearSolvers(pybind11::module& m)
{
    using TrilinosSparseSpaceType = TrilinosBackend::TpetraSparseSpaceType;

#ifdef HAVE_BELOS
    RegisterLinearSolver<BelosSolver<TrilinosSparseSpaceType, TrilinosLocalSpaceType>, TrilinosSparseSpaceType>(m, "BelosSolver");
#ifdef HAVE_MUELU
    RegisterLinearSolver<MueLuSolver<TrilinosSparseSpaceType, TrilinosLocalSpaceType>, TrilinosSparseSpaceType>(m, "MueLuSolver");
#endif
#endif
}
#endif

} // anonymous namespace

void  AddLinearSolvers(pybind11::module& m)
{
    TrilinosBackend::CallWithActiveSpace([&m]<class TSparseSpace>() {
        RegisterCommonLinearSolvers<TSparseSpace>(m);
    });

#ifdef HAVE_EPETRA
    if (TrilinosBackend::GetActive() == TrilinosLinearAlgebraLibrary::EPETRA) {
        RegisterEpetraLinearSolvers(m);
    }
#endif
#ifdef HAVE_TPETRA
    if (TrilinosBackend::GetActive() == TrilinosLinearAlgebraLibrary::TPETRA) {
        RegisterTpetraLinearSolvers(m);
    }
#endif
}

#ifdef HAVE_EPETRA
// Dummy solver definition to mark LinearSolver as an imported class
// (MSVC linker workaround)
class KRATOS_API(LINEARSOLVERS_APPLICATION) DummyDistributedLinearSolver
    : public LinearSolver<TrilinosBackend::EpetraSparseSpaceType, TrilinosLocalSpaceType>
{};
#endif

} // namespace Python:: Kratos.

#endif // KRATOS_PYTHON defined
