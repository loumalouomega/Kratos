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
#include "custom_utilities/fatigue_analysis_utility.h"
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

    // Fatigue
    const auto get_residue = [](const std::string& rResidue) {
        KRATOS_ERROR_IF(rResidue != "half_cycles" && rResidue != "repeat") << "The residue is \"half_cycles\" or \"repeat\", not \"" << rResidue << "\"." << std::endl;
        return rResidue == "repeat" ? RainflowCounter::Residue::Repeat : RainflowCounter::Residue::HalfCycles;
    };
    m.def("CountRainflowCycles", [get_residue](const std::vector<double>& rHistory, const std::string& rResidue, const double MinimumRange) {
        std::vector<std::tuple<double, double, double>> cycles;
        const auto add_cycle = [&cycles](const RainflowCounter::Cycle& rCycle) { cycles.emplace_back(rCycle.Minimum, rCycle.Maximum, rCycle.Count); };
        RainflowCounter counter(MinimumRange);
        for (const double value : rHistory) counter.AddValue(value, add_cycle);
        counter.CountResidue(get_residue(rResidue), add_cycle);
        return cycles;
    }, py::arg("history"), py::arg("residue") = "half_cycles", py::arg("minimum_range") = 0.0, "Returns the minimum, the maximum and the count (1 or 0.5) of each cycle");

    py::class_<FatigueDamageModel, FatigueDamageModel::Pointer>(m, "FatigueDamageModel")
        .def(py::init<Parameters>())
        .def_static("GetDefaultParameters", &FatigueDamageModel::GetDefaultParameters)
        .def("CalculateCyclesToFailure", &FatigueDamageModel::CalculateCyclesToFailure, py::arg("minimum"), py::arg("maximum"))
        .def("CalculateDamage", [](const FatigueDamageModel& rModel, const std::vector<std::tuple<double, double, double>>& rCycles) {
            double state = 0.0;
            for (const auto& [minimum, maximum, count] : rCycles) rModel.AddCycle(RainflowCounter::Cycle{minimum, maximum, count}, state);
            return rModel.CalculateDamage(state);
        }, py::arg("cycles"), "Damage of a list of cycles (minimum, maximum, count), in order")
        ;

    py::class_<FatigueAnalysisUtility, FatigueAnalysisUtility::Pointer>(m, "FatigueAnalysisUtility")
        .def(py::init<ModelPart&, Parameters>())
        .def_static("GetDefaultParameters", &FatigueAnalysisUtility::GetDefaultParameters)
        .def("Update", &FatigueAnalysisUtility::Update)
        .def("StoreUnitCase", &FatigueAnalysisUtility::StoreUnitCase)
        .def("AddCombinations", &FatigueAnalysisUtility::AddCombinations)
        .def("CalculateDamage", &FatigueAnalysisUtility::CalculateDamage)
        .def("CalculateSafeVibrationAmplitude", &FatigueAnalysisUtility::CalculateSafeVibrationAmplitude, py::arg("modal_ratios"), py::arg("fatigue_limit"), py::arg("ultimate_stress"), py::arg("rule") = "goodman")
        .def("NumberOfPoints", &FatigueAnalysisUtility::NumberOfPoints)
        .def("GetResidue", [](const FatigueAnalysisUtility& rUtility, const std::size_t Index) { return rUtility.GetCounter(Index).GetResidue(); })
        ;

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

