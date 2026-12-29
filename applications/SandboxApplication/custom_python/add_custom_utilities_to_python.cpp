//    |  /           |
//    ' /   __| _` | __|  _ \   __|
//    . \  |   (   | |   (   |\__ `
//   _|\_\_|  \__,_|\__|\___/ ____/
//                   Multi-Physics
//
//  License:         BSD License
//                   Kratos default license: kratos/license.txt
//
//  Main authors:    SandboxApplication contributors
//

// System includes
#include <cmath>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

// External includes
#include <pybind11/stl.h>

// Project includes
#include "includes/condition.h"
#include "includes/define.h"
#include "includes/element.h"
#include "custom_python/add_custom_utilities_to_python.h"

// Application includes
#include "custom_conditions/sandbox_condition.h"
#include "custom_utilities/batch_evaluator.h"
#include "custom_utilities/kernel_abi.h"
#include "custom_utilities/kernel_bundle.h"
#include "custom_utilities/kernel_registry.h"

namespace Kratos::Python {

namespace {

// Built-in hand-written C P1 Poisson 2D3N kernels for FEniCS-free verification tests.
// Form: F(u; v) = \int k * grad(u).grad(v) dx - \int f * v dx
// w[0..2] = u, c[0] = k (conductivity), c[1] = f (source).
void BuiltinPoisson2D3NResidual(
    double* A,
    const double* w,
    const double* c,
    const double* coords,
    const int* /*entity_local_index*/,
    const std::uint8_t* /*quadrature_permutation*/,
    void* /*custom_data*/)
{
    const double x0 = coords[0], y0 = coords[1];
    const double x1 = coords[3], y1 = coords[4];
    const double x2 = coords[6], y2 = coords[7];

    const double detJ = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0);
    const double area = 0.5 * std::abs(detJ);
    const double inv_detJ = 1.0 / detJ;

    const double dNdx[3] = {
        (y1 - y2) * inv_detJ,
        (y2 - y0) * inv_detJ,
        (y0 - y1) * inv_detJ
    };
    const double dNdy[3] = {
        (x2 - x1) * inv_detJ,
        (x0 - x2) * inv_detJ,
        (x1 - x0) * inv_detJ
    };

    const double k = c[0];
    const double f = c[1];

    const double dudx = w[0] * dNdx[0] + w[1] * dNdx[1] + w[2] * dNdx[2];
    const double dudy = w[0] * dNdy[0] + w[1] * dNdy[1] + w[2] * dNdy[2];

    for (int i = 0; i < 3; ++i) {
        A[i] += area * (k * (dudx * dNdx[i] + dudy * dNdy[i]) - f / 3.0);
    }
}

void BuiltinPoisson2D3NJacobian(
    double* A,
    const double* /*w*/,
    const double* c,
    const double* coords,
    const int* /*entity_local_index*/,
    const std::uint8_t* /*quadrature_permutation*/,
    void* /*custom_data*/)
{
    const double x0 = coords[0], y0 = coords[1];
    const double x1 = coords[3], y1 = coords[4];
    const double x2 = coords[6], y2 = coords[7];

    const double detJ = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0);
    const double area = 0.5 * std::abs(detJ);
    const double inv_detJ = 1.0 / detJ;

    const double dNdx[3] = {
        (y1 - y2) * inv_detJ,
        (y2 - y0) * inv_detJ,
        (y0 - y1) * inv_detJ
    };
    const double dNdy[3] = {
        (x2 - x1) * inv_detJ,
        (x0 - x2) * inv_detJ,
        (x1 - x0) * inv_detJ
    };

    const double k = c[0];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            A[3 * i + j] += area * k * (dNdx[i] * dNdx[j] + dNdy[i] * dNdy[j]);
        }
    }
}

} // anonymous namespace

void AddCustomUtilitiesToPython(pybind11::module& m)
{
    namespace py = pybind11;

    m.attr("SANDBOX_KERNEL_ABI_VERSION") = SANDBOX_KERNEL_ABI_VERSION;

    py::enum_<SandboxCoeffSource>(m, "SandboxCoeffSource",
        "Source container for nodal coefficient values.")
        .value("NodalHistorical", SandboxCoeffSource::NodalHistorical)
        .value("NodalNonHistorical", SandboxCoeffSource::NodalNonHistorical);

    py::enum_<SandboxConstSource>(m, "SandboxConstSource",
        "Source container for form constant values.")
        .value("Properties", SandboxConstSource::Properties)
        .value("ProcessInfo", SandboxConstSource::ProcessInfo)
        .value("Literal", SandboxConstSource::Literal);

    py::enum_<SandboxConstValueType>(m, "SandboxConstValueType",
        "Value type of a Kratos variable bound to a form constant.")
        .value("Double", SandboxConstValueType::Double)
        .value("Array3", SandboxConstValueType::Array3)
        .value("Vector", SandboxConstValueType::Vector);

    py::class_<SandboxDynamicLibrary, std::shared_ptr<SandboxDynamicLibrary>>(
        m, "SandboxDynamicLibrary",
        "RAII owner for a dynamically loaded compiled kernel shared library.")
        .def(py::init<const std::string&>(), py::arg("path"),
             "Load a compiled kernel shared library from disk.")
        .def("get_kernel_ptr",
             [](const SandboxDynamicLibrary& rSelf, const std::string& rSymbol) {
                 return reinterpret_cast<std::uintptr_t>(rSelf.GetKernelSymbol(rSymbol));
             },
             py::arg("symbol_name"),
             "Resolve a float64 tabulate_tensor kernel symbol as an integer address.")
        .def_property_readonly("path", &SandboxDynamicLibrary::Path,
             "Path to the loaded shared library.");

    py::class_<SandboxCoeffBlock>(m, "SandboxCoeffBlock",
        "Contiguous sub-element block within a nodal coefficient.")
        .def(py::init<>())
        .def_readwrite("basix_to_kratos", &SandboxCoeffBlock::basix_to_kratos)
        .def("add_variable",
             [](SandboxCoeffBlock& rSelf, const Variable<double>& rVar) {
                 rSelf.scalar_vars.push_back(&rVar);
             },
             py::arg("variable"),
             "Append a Kratos scalar double variable component to this block.");

    py::class_<SandboxCoeffBinding>(m, "SandboxCoeffBinding",
        "Binding of a UFCx coefficient into the packed w[] buffer.")
        .def(py::init<>())
        .def_readwrite("source", &SandboxCoeffBinding::source)
        .def_readwrite("buffer_step", &SandboxCoeffBinding::buffer_step)
        .def_readwrite("w_offset", &SandboxCoeffBinding::w_offset)
        .def_readwrite("blocks", &SandboxCoeffBinding::blocks)
        .def("add_block",
             [](SandboxCoeffBinding& rSelf, const SandboxCoeffBlock& rBlock) {
                 rSelf.blocks.push_back(rBlock);
             },
             py::arg("block"),
             "Append a SandboxCoeffBlock to this coefficient binding.");

    py::class_<SandboxConstBinding>(m, "SandboxConstBinding",
        "Binding of a UFCx constant into the packed c[] buffer.")
        .def(py::init<>())
        .def_readwrite("source", &SandboxConstBinding::source)
        .def_readwrite("value_type", &SandboxConstBinding::value_type)
        .def_readwrite("var_name", &SandboxConstBinding::var_name)
        .def_readwrite("c_offset", &SandboxConstBinding::c_offset)
        .def_readwrite("size", &SandboxConstBinding::size)
        .def_readwrite("literal_values", &SandboxConstBinding::literal_values)
        .def("set_double_variable",
             [](SandboxConstBinding& rSelf, const Variable<double>& rVar) {
                 rSelf.p_double_var = &rVar;
                 rSelf.value_type = SandboxConstValueType::Double;
                 rSelf.var_name = rVar.Name();
                 rSelf.size = 1;
             },
             py::arg("variable"),
             "Bind a Kratos Variable<double>.")
        .def("set_array3_variable",
             [](SandboxConstBinding& rSelf, const Variable<array_1d<double, 3>>& rVar, std::size_t Size) {
                 rSelf.p_array3_var = &rVar;
                 rSelf.value_type = SandboxConstValueType::Array3;
                 rSelf.var_name = rVar.Name();
                 rSelf.size = Size;
             },
             py::arg("variable"), py::arg("size") = 3,
             "Bind a Kratos Variable<array_1d<double, 3>> (taking the first `size` components).")
        .def("set_vector_variable",
             [](SandboxConstBinding& rSelf, const Variable<Vector>& rVar, std::size_t Size) {
                 rSelf.p_vector_var = &rVar;
                 rSelf.value_type = SandboxConstValueType::Vector;
                 rSelf.var_name = rVar.Name();
                 rSelf.size = Size;
             },
             py::arg("variable"), py::arg("size"),
             "Bind a Kratos Variable<Vector>.");

    py::class_<SandboxKernelInputSpec>(m, "SandboxKernelInputSpec",
        "Coefficient and constant packing specification for a single kernel.")
        .def(py::init<>())
        .def_readwrite("num_w", &SandboxKernelInputSpec::num_w)
        .def_readwrite("num_c", &SandboxKernelInputSpec::num_c)
        .def("add_coeff",
             [](SandboxKernelInputSpec& rSelf, const SandboxCoeffBinding& rBinding) {
                 rSelf.coeffs.push_back(rBinding);
             },
             py::arg("binding"),
             "Append a coefficient binding.")
        .def("add_const",
             [](SandboxKernelInputSpec& rSelf, const SandboxConstBinding& rBinding) {
                 rSelf.constants.push_back(rBinding);
             },
             py::arg("binding"),
             "Append a constant binding.");

    py::class_<SandboxFacetKernelPair>(m, "SandboxFacetKernelPair",
        "Residual and Jacobian exterior-facet kernels for a subdomain tag.")
        .def(py::init<>())
        .def_readwrite("subdomain_id", &SandboxFacetKernelPair::subdomain_id)
        .def_readwrite("residual_inputs", &SandboxFacetKernelPair::residual_inputs)
        .def_readwrite("jacobian_inputs", &SandboxFacetKernelPair::jacobian_inputs)
        .def("set_residual_ptr",
             [](SandboxFacetKernelPair& rSelf, std::uintptr_t Addr) {
                 rSelf.residual_fn = reinterpret_cast<SandboxTabulateTensorFloat64>(Addr);
             },
             py::arg("address"),
             "Set the exterior-facet residual kernel function pointer.")
        .def("set_jacobian_ptr",
             [](SandboxFacetKernelPair& rSelf, std::uintptr_t Addr) {
                 rSelf.jacobian_fn = reinterpret_cast<SandboxTabulateTensorFloat64>(Addr);
             },
             py::arg("address"),
             "Set the exterior-facet Jacobian kernel function pointer.");

    py::class_<SandboxKernelBundle, std::shared_ptr<SandboxKernelBundle>>(
        m, "SandboxKernelBundle",
        "Immutable kernel bundle holding compiled C kernel pointers and DOF/input tables.")
        .def(py::init<>())
        .def_readonly("id", &SandboxKernelBundle::id)
        .def_readwrite("key", &SandboxKernelBundle::key)
        .def_readwrite("geometry_name", &SandboxKernelBundle::geometry_name)
        .def_readwrite("num_nodes", &SandboxKernelBundle::num_nodes)
        .def_readwrite("num_dofs", &SandboxKernelBundle::num_dofs)
        .def_readwrite("use_current_coordinates", &SandboxKernelBundle::use_current_coordinates)
        .def_readwrite("geom_basix_to_kratos", &SandboxKernelBundle::geom_basix_to_kratos)
        .def_readwrite("ufc_to_kratos_dof", &SandboxKernelBundle::ufc_to_kratos_dof)
        .def_readwrite("cell_residual_inputs", &SandboxKernelBundle::cell_residual_inputs)
        .def_readwrite("cell_jacobian_inputs", &SandboxKernelBundle::cell_jacobian_inputs)
        .def("add_dof_variable",
             [](SandboxKernelBundle& rSelf, const Variable<double>& rVar) {
                 rSelf.dof_vars.push_back(&rVar);
             },
             py::arg("variable"),
             "Append a per-node scalar DOF variable in Kratos nodal order.")
        .def("set_cell_residual_ptr",
             [](SandboxKernelBundle& rSelf, std::uintptr_t Addr) {
                 rSelf.cell_residual_fn = reinterpret_cast<SandboxTabulateTensorFloat64>(Addr);
             },
             py::arg("address"),
             "Set the cell residual kernel function pointer.")
        .def("set_cell_jacobian_ptr",
             [](SandboxKernelBundle& rSelf, std::uintptr_t Addr) {
                 rSelf.cell_jacobian_fn = reinterpret_cast<SandboxTabulateTensorFloat64>(Addr);
             },
             py::arg("address"),
             "Set the cell Jacobian kernel function pointer.")
        .def("add_facet_kernel",
             [](SandboxKernelBundle& rSelf, const SandboxFacetKernelPair& rPair) {
                 rSelf.facet_kernels[rPair.subdomain_id] = rPair;
             },
             py::arg("facet_pair"),
             "Register an exterior-facet kernel pair for its subdomain_id.")
        .def("set_library",
             [](SandboxKernelBundle& rSelf, std::shared_ptr<SandboxDynamicLibrary> pLib) {
                 rSelf.p_library = std::move(pLib);
             },
             py::arg("library"),
             "Attach an RAII SandboxDynamicLibrary handle to keep kernel symbols alive.");

    py::class_<KernelRegistry, std::unique_ptr<KernelRegistry, py::nodelete>>(m, "KernelRegistry",
        "Thread-safe process-wide registry of compiled SandboxKernelBundle objects.")
        .def_static("register",
             [](std::shared_ptr<SandboxKernelBundle> pBundle) {
                 return KernelRegistry::Instance().Register(std::move(pBundle));
             },
             py::arg("bundle"),
             "Register a SandboxKernelBundle and return its integer kernel ID.")
        .def_static("has",
             [](int KernelId) { return KernelRegistry::Instance().Has(KernelId); },
             py::arg("kernel_id"),
             "Check if a kernel ID is registered.")
        .def_static("has_key",
             [](const std::string& rKey) { return KernelRegistry::Instance().HasKey(rKey); },
             py::arg("key"),
             "Check if a kernel key is registered.")
        .def_static("find_id_by_key",
             [](const std::string& rKey) { return KernelRegistry::Instance().FindIdByKey(rKey); },
             py::arg("key"),
             "Look up a kernel ID by key, or -1 if not found.")
        .def_static("unregister",
             [](int KernelId) { KernelRegistry::Instance().Unregister(KernelId); },
             py::arg("kernel_id"),
             "Unregister a kernel bundle by ID.")
        .def_static("clear",
             []() { KernelRegistry::Instance().Clear(); },
             "Clear all registered kernel bundles.")
        .def_static("register_element_alias",
             [](const std::string& rName, const std::string& rGeomName) {
                 KernelRegistry::Instance().RegisterElementAlias(rName, rGeomName);
             },
             py::arg("element_name"), py::arg("geometry_name"),
             "Register a custom element name alias backed by SandboxElement for a geometry.")
        .def_static("register_condition_alias",
             [](const std::string& rName, const std::string& rGeomName) {
                 KernelRegistry::Instance().RegisterConditionAlias(rName, rGeomName);
             },
             py::arg("condition_name"), py::arg("geometry_name"),
             "Register a custom condition name alias backed by SandboxCondition for a geometry.");

    m.def("set_condition_parent_element",
          [](Condition::Pointer pCond, Element::Pointer pElem, int LocalFacetIndex, int SubdomainId) {
              auto p_sc = Kratos::dynamic_pointer_cast<SandboxCondition>(pCond);
              KRATOS_ERROR_IF(p_sc == nullptr)
                  << "Condition #" << pCond->Id() << " is not a SandboxCondition." << std::endl;
              p_sc->SetParentElement(pElem, LocalFacetIndex, SubdomainId);
          },
          py::arg("condition"), py::arg("parent_element"),
          py::arg("local_facet_index"), py::arg("subdomain_id") = -1,
          "Link a SandboxCondition to its parent cell Element, Basix facet index, and subdomain tag.");

    m.def("evaluate_cell_batch",
          [](const ModelPart& rModelPart, const SandboxKernelBundle& rBundle, std::size_t ChunkSize) {
              std::vector<double> lhs_batch;
              std::vector<double> rhs_batch;
              const std::size_t count = SandboxBatchEvaluator::EvaluateCellBatch(
                  rModelPart, rBundle, lhs_batch, rhs_batch, ChunkSize);
              return py::make_tuple(count, std::move(lhs_batch), std::move(rhs_batch));
          },
          py::arg("model_part"), py::arg("bundle"), py::arg("chunk_size") = 64,
          "Evaluate elemental LHS and RHS tensors in OpenMP-parallel contiguous chunks.");

    // Built-in FEniCS-free C P1 Poisson 2D3N kernel pointers for unit testing.
    m.def("_builtin_poisson_2d3n_residual_ptr",
          []() { return reinterpret_cast<std::uintptr_t>(&BuiltinPoisson2D3NResidual); },
          "Return function pointer to built-in C P1 Poisson 2D3N residual kernel (tests only).");
    m.def("_builtin_poisson_2d3n_jacobian_ptr",
          []() { return reinterpret_cast<std::uintptr_t>(&BuiltinPoisson2D3NJacobian); },
          "Return function pointer to built-in C P1 Poisson 2D3N Jacobian kernel (tests only).");
}

} // namespace Kratos::Python
