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
#include "custom_utilities/rayleigh_damping_coefficients_utilities.h"
#include "custom_utilities/explicit_integration_utilities.h"
#include "custom_utilities/project_vector_on_surface_utility.h"
#include "custom_utilities/perturb_geometry_sparse_utility.h"
#include "custom_utilities/perturb_geometry_subgrid_utility.h"
#include "custom_utilities/beam_cross_section.h"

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

    py::class_<BeamCrossSection, BeamCrossSection::Pointer>(m, "BeamCrossSection")
        .def(py::init<>())
        .def("IsInitialized", &BeamCrossSection::IsInitialized)
        .def("NumberOfFibers", &BeamCrossSection::NumberOfFibers)
        .def("GetCrossArea", &BeamCrossSection::GetCrossArea)
        .def("GetMassPerUnitLength", &BeamCrossSection::GetMassPerUnitLength)
        .def("GetEffectiveDensity", &BeamCrossSection::GetEffectiveDensity)
        .def("GetIy", &BeamCrossSection::GetIy)
        .def("GetIz", &BeamCrossSection::GetIz)
        .def("GetIyz", &BeamCrossSection::GetIyz)
        .def("GetRotaryInertiaY", &BeamCrossSection::GetRotaryInertiaY)
        .def("GetRotaryInertiaZ", &BeamCrossSection::GetRotaryInertiaZ)
        .def("GetInitialElasticStiffness", &BeamCrossSection::GetInitialElasticStiffness)
        .def_static("ClearCache", &BeamCrossSection::ClearCache)
        ;
}

}  // namespace Kratos::Python.

