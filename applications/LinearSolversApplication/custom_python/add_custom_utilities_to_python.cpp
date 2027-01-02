//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    Vicente Mataix Ferrandiz
//

// System includes

// External includes
#include <pybind11/complex.h>
#include <pybind11/eigen.h>
#include <pybind11/stl.h>

// Project includes
#include "includes/define_python.h"

// Application includes
#include "custom_python/add_custom_utilities_to_python.h"
#include "custom_solvers/quadratic_eigenvalue_solver.h"
#include "custom_utilities/complex_matrix_combination.h"
#include "custom_utilities/symmetric_matrix_inertia.h"
#if defined(USE_EIGEN_MKL)
#include "custom_utilities/mkl_utilities.h"
#endif

namespace Kratos::Python {

void AddCustomUtilitiesToPython(pybind11::module& m)
{
    namespace py = pybind11;

    m.def("CalculateSymmetricMatrixInertia", &CalculateSymmetricMatrixInertia, py::arg("matrix"), py::arg("zero_tolerance") = 1.0e-14);

    py::class_<ComplexMatrixCombination, ComplexMatrixCombination::Pointer>(m, "ComplexMatrixCombination")
        .def(py::init<const std::vector<const CompressedMatrix*>&, const bool>(), py::arg("matrices"), py::arg("transpose") = false)
        .def("Factorize", &ComplexMatrixCombination::Factorize, py::arg("coefficients"), "Returns false if the matrix is singular")
        .def("Solve", &ComplexMatrixCombination::Solve, py::arg("vector"))
        .def("Multiply", &ComplexMatrixCombination::Multiply, py::arg("index"), py::arg("vector"), "Product of one of the matrices and a vector")
        .def("Size", &ComplexMatrixCombination::Size)
        ;

    py::class_<QuadraticEigenvalueSolver>(m, "QuadraticEigenvalueSolver")
        .def(py::init<Parameters>())
        .def_static("GetDefaultParameters", &QuadraticEigenvalueSolver::GetDefaultParameters)
        .def("Solve", [](QuadraticEigenvalueSolver& rSolver, const CompressedMatrix& rStiffness, const CompressedMatrix& rDamping, const CompressedMatrix& rMass, const bool Transpose) {
            auto result = rSolver.Solve(rStiffness, rDamping, rMass, Transpose);
            return std::make_tuple(result.Eigenvalues, result.Eigenvectors, result.Residuals);
        }, py::arg("stiffness"), py::arg("damping"), py::arg("mass"), py::arg("transpose") = false, "Returns the eigenvalues, the vectors (in the columns) and the residuals")
        ;

#if defined(USE_EIGEN_MKL)
    // Expose enum MKLThreadSetting
    py::enum_<MKLUtilities::MKLThreadSetting>(m, "MKLThreadSetting")
        .value("Minimal", MKLUtilities::MKLThreadSetting::Minimal)
        .value("Consistent", MKLUtilities::MKLThreadSetting::Consistent)
        .value("Do_nothing", MKLUtilities::MKLThreadSetting::Do_nothing)
        .value("Manual", MKLUtilities::MKLThreadSetting::Manual)
        .export_values();

    // Expose class MKLUtilities
    py::class_<MKLUtilities>(m, "MKLUtilities")
        .def_static("GetNumThreads", &MKLUtilities::GetNumThreads)
        .def_static("SetNumThreads", &MKLUtilities::SetNumThreads, py::arg("NumThreads"))
        .def_static("CheckThreadNumber", &MKLUtilities::CheckThreadNumber, py::arg("NumberOfMKLThreads"))
        .def_static("CheckThreadNumber", [](const MKLUtilities::MKLThreadSetting Setting) {
            return MKLUtilities::CheckThreadNumber(static_cast<int>(Setting));
        }, py::arg("ThreadSetting"))
        .def_static("ComputeMKLThreadCount", [](Kratos::Parameters Settings) {
            return MKLUtilities::ComputeMKLThreadCount(Settings);
        }, py::arg("Settings"))
        .def_static("ComputeMKLThreadCount", [](const int NumberOfMKLThreads) {
            return MKLUtilities::ComputeMKLThreadCount(NumberOfMKLThreads);
        }, py::arg("NumberOfMKLThreads"))
        .def_static("ComputeMKLThreadCount", [](const MKLUtilities::MKLThreadSetting Setting) {
            return MKLUtilities::ComputeMKLThreadCount(static_cast<int>(Setting));
        }, py::arg("ThreadSetting"))
        ;
#endif

}

} // namespace Kratos::Python
