// KRATOS  ___|  |                   |                   |
//       \___ \  __|  __| |   |  __| __| |   |  __| _` | |
//             | |   |    |   | (    |   |   | |   (   | |
//       _____/ \__|_|   \__,_|\___|\__|\__,_|_|  \__,_|_| MECHANICS
//
//  License:         BSD License
//                   license: StructuralMechanicsApplication/license.txt
//
//  Main authors:    Riccardo Rossi
//

// System includes

// External includes

// Project includes
#include "custom_python/add_custom_utilities_to_python.h"
#include "spaces/default_spaces.h"

//Utilities
#include "custom_utilities/element_results_utilities.h"
#include "custom_utilities/local_approach_fracture_utility.h"
#include "custom_utilities/modal_basis_utility.h"
#include "custom_utilities/notch_energy_utility.h"
#include "custom_utilities/rayleigh_damping_coefficients_utilities.h"
#include "custom_utilities/explicit_integration_utilities.h"
#include "custom_utilities/project_vector_on_surface_utility.h"
#include "custom_utilities/perturb_geometry_sparse_utility.h"
#include "custom_utilities/perturb_geometry_subgrid_utility.h"

namespace Kratos::Python {

void AddCustomUtilitiesToPython(pybind11::module& m)
{
    namespace py = pybind11;

    // The real system space follows the configure-time selected linear-algebra backend
    typedef TDefaultSparseSpace<double> SparseSpaceType;
    typedef TDefaultDenseSpace<double> LocalSpaceType;

    // Base types
    typedef LinearSolver<SparseSpaceType, LocalSpaceType > LinearSolverTypeSparse;
    typedef LinearSolverTypeSparse::Pointer LinearSolverPointerTypeSparse;

    typedef LinearSolver<LocalSpaceType, LocalSpaceType > LinearSolverTypeDense;
    typedef LinearSolverTypeDense::Pointer LinearSolverPointerTypeDense;

    // RayleighDampingCoefficientsUtilities
    m.def("ComputeDampingCoefficients",&RayleighDampingCoefficientsUtilities::ComputeDampingCoefficients);

    // ExplicitIntegrationUtilities
    m.def("CalculateDeltaTime",&ExplicitIntegrationUtilities::CalculateDeltaTime);

    // ElementResultsUtilities
    auto element_results_utilities = m.def_submodule("ElementResultsUtilities", "Integrals of the results of the elements");
    element_results_utilities.def("CalculateIntegral", &ElementResultsUtilities::CalculateIntegral);
    element_results_utilities.def("CalculateWeights", &ElementResultsUtilities::CalculateWeights);

    // Local approach to fracture
    py::class_<LocalApproachFractureUtility, LocalApproachFractureUtility::Pointer>(m, "LocalApproachFractureUtility")
        .def(py::init<ModelPart&, Parameters>())
        .def_static("GetDefaultParameters", &LocalApproachFractureUtility::GetDefaultParameters)
        .def("Update", &LocalApproachFractureUtility::Update)
        .def("CalculateWeibullStress", py::overload_cast<>(&LocalApproachFractureUtility::CalculateWeibullStress, py::const_))
        .def("CalculateWeibullStress", py::overload_cast<const double>(&LocalApproachFractureUtility::CalculateWeibullStress, py::const_))
        .def("CalculateWeibullProbability", &LocalApproachFractureUtility::CalculateWeibullProbability)
        .def("CalculateBordetStress", &LocalApproachFractureUtility::CalculateBordetStress)
        .def("CalculateBordetProbability", &LocalApproachFractureUtility::CalculateBordetProbability)
        .def("CalculateMeanVoidGrowthRatio", &LocalApproachFractureUtility::CalculateMeanVoidGrowthRatio)
        .def("CalculateMaximumVoidGrowthRatio", &LocalApproachFractureUtility::CalculateMaximumVoidGrowthRatio)
        .def("CalculateVolume", &LocalApproachFractureUtility::CalculateVolume)
        ;

    m.def("CalculateNotchEnergy", &NotchEnergyUtility::CalculateNotchEnergy);

    py::class_<ProjectVectorOnSurfaceUtility>(m,"ProjectVectorOnSurfaceUtility")
        .def_static("Execute",&ProjectVectorOnSurfaceUtility::Execute);

    py::class_<PerturbGeometrySparseUtility, PerturbGeometrySparseUtility::Pointer>(m,"PerturbGeometrySparseUtility")
        .def(py::init<ModelPart&,LinearSolverPointerTypeSparse, Parameters>())
        .def("CreateRandomFieldVectors", &PerturbGeometrySparseUtility::CreateRandomFieldVectors)
        .def("ApplyRandomFieldVectorsToGeometry", &PerturbGeometrySparseUtility::ApplyRandomFieldVectorsToGeometry)
        ;

    py::class_<PerturbGeometrySubgridUtility, PerturbGeometrySubgridUtility::Pointer>(m,"PerturbGeometrySubgridUtility")
        .def(py::init<ModelPart&, LinearSolverPointerTypeDense, Parameters>())
        .def("CreateRandomFieldVectors", &PerturbGeometrySubgridUtility::CreateRandomFieldVectors)
        .def("ApplyRandomFieldVectorsToGeometry", &PerturbGeometrySubgridUtility::ApplyRandomFieldVectorsToGeometry)
        ;

    py::class_<ModalBasisUtility, ModalBasisUtility::Pointer>(m,"ModalBasisUtility")
        .def(py::init<ModelPart&>())
        .def(py::init<ModelPart&, LinearSolverPointerTypeSparse>())
        .def("GetModes", &ModalBasisUtility::GetModes)
        .def("MultiplyMass", &ModalBasisUtility::MultiplyMass)
        .def("MultiplyStiffness", &ModalBasisUtility::MultiplyStiffness)
        .def("SolveStatic", &ModalBasisUtility::SolveStatic)
        .def("SolveSupportMotion", &ModalBasisUtility::SolveSupportMotion)
        .def("SolveMass", &ModalBasisUtility::SolveMass)
        .def("CalculateRigidBodyMotion", &ModalBasisUtility::CalculateRigidBodyMotion)
        .def("CountEigenvaluesBelow", &ModalBasisUtility::CountEigenvaluesBelow)
        .def("AssignToNodes", &ModalBasisUtility::AssignToNodes)
        .def("GetNumberOfDofs", &ModalBasisUtility::GetNumberOfDofs)
        .def("GetDofIndex", &ModalBasisUtility::GetDofIndex)
        .def("GetDofNodeIds", &ModalBasisUtility::GetDofNodeIds)
        .def("GetDofVariableNames", &ModalBasisUtility::GetDofVariableNames)
        .def("GetFixedDofs", &ModalBasisUtility::GetFixedDofs)
        ;
}

}  // namespace Kratos::Python.

