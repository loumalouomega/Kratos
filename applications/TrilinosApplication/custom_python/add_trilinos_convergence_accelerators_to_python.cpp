//  KRATOS  _____     _ _ _
//         |_   _| __(_) (_)_ __   ___  ___
//           | || '__| | | | '_ \ / _ \/ __|
//           | || |  | | | | | | | (_) \__
//           |_||_|  |_|_|_|_| |_|\___/|___/ APPLICATION
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Ruben Zorrilla
//                   Philipp Bucher
//
//

// System includes

// External includes

// Project includes
#include "solving_strategies/convergence_accelerators/convergence_accelerator.h"
#include "spaces/default_spaces.h"

// Application includes
#include "trilinos_pointer_wrapper.h"
#include "add_trilinos_convergence_accelerators_to_python.h"
#include "custom_utilities/trilinos_backend.h"
#include "custom_utilities/trilinos_mvqn_recursive_convergence_accelerator.hpp"
#include "../FSIApplication/custom_utilities/aitken_convergence_accelerator.hpp" // To be removed

namespace Kratos::Python {

namespace {

template<class TSparseSpace>
void RegisterConvergenceAccelerators(pybind11::module& m)
{
    namespace py = pybind11;

    using TrilinosLocalSpaceType  = TDefaultDenseSpace<double>;
    using VectorWrapperType = AuxiliaryVectorWrapper<TSparseSpace>;

    // Convergence accelerator base class
    using TrilinosBaseConvergenceAcceleratorType = ConvergenceAccelerator<TSparseSpace, TrilinosLocalSpaceType>;

    py::class_<TrilinosBaseConvergenceAcceleratorType, typename TrilinosBaseConvergenceAcceleratorType::Pointer>(m, "TrilinosConvergenceAccelerator")
        .def(py::init<>())
        .def(py::init<Parameters>())
        .def("Initialize",                   &TrilinosBaseConvergenceAcceleratorType::Initialize)
        .def("InitializeSolutionStep",       &TrilinosBaseConvergenceAcceleratorType::InitializeSolutionStep)
        .def("InitializeNonLinearIteration", &TrilinosBaseConvergenceAcceleratorType::InitializeNonLinearIteration)
        .def("UpdateSolution",               [](TrilinosBaseConvergenceAcceleratorType& rSelf, VectorWrapperType& rResidualVector, VectorWrapperType& rIterationGuess) {
            rSelf.UpdateSolution(rResidualVector.GetReference(), rIterationGuess.GetReference());})
        .def("FinalizeNonLinearIteration",   &TrilinosBaseConvergenceAcceleratorType::FinalizeNonLinearIteration)
        .def("FinalizeSolutionStep",         &TrilinosBaseConvergenceAcceleratorType::FinalizeSolutionStep)
        .def("Finalize",                     &TrilinosBaseConvergenceAcceleratorType::Finalize)
        .def("GetEchoLevel",                 &TrilinosBaseConvergenceAcceleratorType::GetEchoLevel)
        .def("SetEchoLevel",                 &TrilinosBaseConvergenceAcceleratorType::SetEchoLevel)
        .def("IsBlockNewton",                &TrilinosBaseConvergenceAcceleratorType::IsBlockNewton)
    ;

    // Convergence accelerators (from FSIApplication)
    typedef AitkenConvergenceAccelerator<TSparseSpace, TrilinosLocalSpaceType> TrilinosAitkenAccelerator;
    typedef typename TrilinosAitkenAccelerator::Pointer TrilinosAitkenAcceleratorPointer;
    py::class_<TrilinosAitkenAccelerator, TrilinosAitkenAcceleratorPointer, TrilinosBaseConvergenceAcceleratorType>(m,"TrilinosAitkenConvergenceAccelerator")
        .def(py::init<double>())
        .def(py::init< Parameters>())
        ;

    typedef TrilinosMVQNRecursiveJacobianConvergenceAccelerator<TSparseSpace, TrilinosLocalSpaceType> TrilinosMVQNRecursiveAccelerator;
    typedef typename TrilinosMVQNRecursiveAccelerator::Pointer TrilinosMVQNRecursiveAcceleratorPointer;
    py::class_< TrilinosMVQNRecursiveAccelerator, TrilinosMVQNRecursiveAcceleratorPointer, TrilinosBaseConvergenceAcceleratorType>(m,"TrilinosMVQNRecursiveJacobianConvergenceAccelerator")
        .def(py::init< ModelPart&, const typename TSparseSpace::CommunicatorType&, Parameters >())
        .def(py::init< ModelPart&, const typename TSparseSpace::CommunicatorType&, double, unsigned int >())
        ;
}

} // anonymous namespace

void AddTrilinosConvergenceAcceleratorsToPython(pybind11::module &m)
{
    TrilinosBackend::CallWithActiveSpace([&m]<class TSparseSpace>() {
        RegisterConvergenceAccelerators<TSparseSpace>(m);
    });
}

} // namespace Kratos::Python.
