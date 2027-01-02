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
#include "includes/constitutive_law.h"
#include "includes/define.h"
#include "includes/element.h"
#include "includes/variables.h"
#include "linear_solvers/linear_solver.h"
#include "spaces/ublas_space.h"
#include "custom_python/add_custom_utilities_to_python.h"

// Application includes
#include "custom_conditions/sandbox_condition.h"
#include "custom_elements/sandbox_element.h"
#include "custom_strategies/sandbox_block_builder_and_solver.h"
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

// Built-in stateful P1 2D3N kernel demonstrating Gauss-point history via SandboxElementState.
// Tracks irreversible scalar damage d = max(d_old, min(0.8, 0.25 * |grad(u)|)) at each GP.
void BuiltinStateful2D3NResidual(
    double* A,
    const double* w,
    const double* c,
    const double* coords,
    const int* /*entity_local_index*/,
    const std::uint8_t* /*quadrature_permutation*/,
    void* custom_data)
{
    const double x0 = coords[0], y0 = coords[1];
    const double x1 = coords[3], y1 = coords[4];
    const double x2 = coords[6], y2 = coords[7];
    const double detJ = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0);
    const double area = 0.5 * std::abs(detJ);
    const double inv_detJ = 1.0 / detJ;
    const double dNdx[3] = {(y1 - y2) * inv_detJ, (y2 - y0) * inv_detJ, (y0 - y1) * inv_detJ};
    const double dNdy[3] = {(x2 - x1) * inv_detJ, (x0 - x2) * inv_detJ, (x1 - x0) * inv_detJ};

    const double dudx = w[0] * dNdx[0] + w[1] * dNdx[1] + w[2] * dNdx[2];
    const double dudy = w[0] * dNdy[0] + w[1] * dNdy[1] + w[2] * dNdy[2];
    const double gnorm = std::sqrt(dudx * dudx + dudy * dudy);

    double d_eff = 0.0;
    if (custom_data != nullptr) {
        auto* p_st = static_cast<SandboxElementState*>(custom_data);
        if (p_st->trial_state != nullptr && p_st->committed_state != nullptr &&
            p_st->num_gauss_points > 0 && p_st->state_stride > 0) {
            const double d_old = p_st->committed_state[0];
            d_eff = std::max(d_old, std::min(0.8, 0.25 * gnorm));
            for (std::size_t gp = 0; gp < p_st->num_gauss_points; ++gp) {
                p_st->trial_state[gp * p_st->state_stride] = d_eff;
            }
        }
    }

    const double k_eff = (1.0 - d_eff) * c[0];
    const double f = c[1];
    for (int i = 0; i < 3; ++i) {
        A[i] += area * (k_eff * (dudx * dNdx[i] + dudy * dNdy[i]) - f / 3.0);
    }
}

void BuiltinStateful2D3NJacobian(
    double* A,
    const double* /*w*/,
    const double* c,
    const double* coords,
    const int* /*entity_local_index*/,
    const std::uint8_t* /*quadrature_permutation*/,
    void* custom_data)
{
    const double x0 = coords[0], y0 = coords[1];
    const double x1 = coords[3], y1 = coords[4];
    const double x2 = coords[6], y2 = coords[7];
    const double detJ = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0);
    const double area = 0.5 * std::abs(detJ);
    const double inv_detJ = 1.0 / detJ;
    const double dNdx[3] = {(y1 - y2) * inv_detJ, (y2 - y0) * inv_detJ, (y0 - y1) * inv_detJ};
    const double dNdy[3] = {(x2 - x1) * inv_detJ, (x0 - x2) * inv_detJ, (x1 - x0) * inv_detJ};

    double d_eff = 0.0;
    if (custom_data != nullptr) {
        auto* p_st = static_cast<SandboxElementState*>(custom_data);
        if (p_st->trial_state != nullptr && p_st->num_gauss_points > 0 && p_st->state_stride > 0) {
            d_eff = p_st->trial_state[0];
        }
    }
    const double k_eff = (1.0 - d_eff) * c[0];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            A[3 * i + j] += area * k_eff * (dNdx[i] * dNdx[j] + dNdy[i] * dNdy[j]);
        }
    }
}

// Test-only stateful nonlinear 2D plane-strain isotropic damage ConstitutiveLaw with exact
// algorithmic tangent and history-variable commit in FinalizeMaterialResponseCauchy.
class SandboxTestIsotropicDamage2DLaw : public ConstitutiveLaw {
public:
    KRATOS_CLASS_POINTER_DEFINITION(SandboxTestIsotropicDamage2DLaw);

    SandboxTestIsotropicDamage2DLaw() = default;
    SandboxTestIsotropicDamage2DLaw(const SandboxTestIsotropicDamage2DLaw& rOther)
        : ConstitutiveLaw(rOther),
          mCommittedKappa(rOther.mCommittedKappa),
          mCommittedDamage(rOther.mCommittedDamage),
          mTrialKappa(rOther.mTrialKappa),
          mTrialDamage(rOther.mTrialDamage)
    {}

    ConstitutiveLaw::Pointer Clone() const override {
        return Kratos::make_shared<SandboxTestIsotropicDamage2DLaw>(*this);
    }

    SizeType WorkingSpaceDimension() override { return 2; }
    SizeType GetStrainSize() const override { return 3; }

    bool RequiresInitializeMaterialResponse() override { return false; }
    bool RequiresFinalizeMaterialResponse() override { return true; }

    bool Has(const Variable<double>& rThisVariable) override {
        return (rThisVariable == ERROR_RATIO);
    }

    bool Has(const Variable<Vector>& rThisVariable) override {
        return (rThisVariable == INTERNAL_VARIABLES);
    }

    double& GetValue(const Variable<double>& rThisVariable, double& rValue) override {
        if (rThisVariable == ERROR_RATIO) {
            rValue = mCommittedDamage;
        }
        return rValue;
    }

    Vector& GetValue(const Variable<Vector>& rThisVariable, Vector& rValue) override {
        if (rThisVariable == INTERNAL_VARIABLES) {
            rValue.resize(2, false);
            rValue[0] = mCommittedKappa;
            rValue[1] = mCommittedDamage;
        }
        return rValue;
    }

    void InitializeMaterial(
        const Properties& /*rMaterialProperties*/,
        const GeometryType& /*rElementGeometry*/,
        const Vector& /*rShapeFunctionsValues*/) override
    {
        mCommittedKappa = 0.0;
        mCommittedDamage = 0.0;
        mTrialKappa = 0.0;
        mTrialDamage = 0.0;
    }

    void CalculateMaterialResponseCauchy(Parameters& rValues) override {
        EvaluateDamageResponse(rValues, false);
    }

    void CalculateMaterialResponsePK2(Parameters& rValues) override {
        EvaluateDamageResponse(rValues, false);
    }

    void FinalizeMaterialResponseCauchy(Parameters& rValues) override {
        EvaluateDamageResponse(rValues, true);
    }

    void FinalizeMaterialResponsePK2(Parameters& rValues) override {
        EvaluateDamageResponse(rValues, true);
    }

private:
    double mCommittedKappa = 0.0;
    double mCommittedDamage = 0.0;
    double mTrialKappa = 0.0;
    double mTrialDamage = 0.0;

    void EvaluateDamageResponse(Parameters& rValues, bool Commit) {
        const auto& r_props = rValues.GetMaterialProperties();
        const double E = r_props[YOUNG_MODULUS];
        const double nu = r_props[POISSON_RATIO];
        const double kappa0 = r_props.Has(YIELD_STRESS) ? (r_props[YIELD_STRESS] / E) : 0.002;
        const double beta = 150.0;
        const double d_max = 0.85;

        const double c_fac = E / ((1.0 + nu) * (1.0 - 2.0 * nu));
        Matrix C0(3, 3, 0.0);
        C0(0, 0) = c_fac * (1.0 - nu);
        C0(0, 1) = c_fac * nu;
        C0(1, 0) = c_fac * nu;
        C0(1, 1) = c_fac * (1.0 - nu);
        C0(2, 2) = c_fac * 0.5 * (1.0 - 2.0 * nu);

        const auto& r_eps = rValues.GetStrainVector();
        Vector sig0 = prod(C0, r_eps);
        const double energy_e = std::max(0.0, inner_prod(r_eps, sig0));
        const double eps_eq = std::sqrt(energy_e / E);

        const double threshold = std::max(mCommittedKappa, kappa0);
        double d_val = mCommittedDamage;
        double dd_deps = 0.0;
        double k_trial = mCommittedKappa;

        if (eps_eq > threshold) {
            k_trial = eps_eq;
            const double ex = std::exp(-beta * (eps_eq - kappa0));
            d_val = d_max * (1.0 - ex);
            dd_deps = d_max * beta * ex;
        }

        mTrialKappa = k_trial;
        mTrialDamage = d_val;
        if (Commit) {
            mCommittedKappa = k_trial;
            mCommittedDamage = d_val;
        }

        const auto& r_opts = rValues.GetOptions();
        if (r_opts.Is(COMPUTE_STRESS)) {
            auto& r_sig = rValues.GetStressVector();
            if (r_sig.size() != 3) {
                r_sig.resize(3, false);
            }
            noalias(r_sig) = (1.0 - d_val) * sig0;
        }
        if (r_opts.Is(COMPUTE_CONSTITUTIVE_TENSOR)) {
            auto& r_C = rValues.GetConstitutiveMatrix();
            if (r_C.size1() != 3 || r_C.size2() != 3) {
                r_C.resize(3, 3, false);
            }
            noalias(r_C) = (1.0 - d_val) * C0;
            if (dd_deps > 0.0 && eps_eq > 1e-15) {
                const double scale = dd_deps / (E * eps_eq);
                for (std::size_t a = 0; a < 3; ++a) {
                    for (std::size_t b = 0; b < 3; ++b) {
                        r_C(a, b) -= scale * sig0[a] * sig0[b];
                    }
                }
            }
        }
    }
};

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
        .def_readwrite("apply_dof_transform", &SandboxCoeffBinding::apply_dof_transform)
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
        "Residual, Jacobian, mass, and damping facet (ds or dS) kernels for a subdomain tag.")
        .def(py::init<>())
        .def_readwrite("subdomain_id", &SandboxFacetKernelPair::subdomain_id)
        .def_readwrite("residual_inputs", &SandboxFacetKernelPair::residual_inputs)
        .def_readwrite("jacobian_inputs", &SandboxFacetKernelPair::jacobian_inputs)
        .def_readwrite("mass_inputs", &SandboxFacetKernelPair::mass_inputs)
        .def_readwrite("damping_inputs", &SandboxFacetKernelPair::damping_inputs)
        .def("set_residual_ptr",
             [](SandboxFacetKernelPair& rSelf, std::uintptr_t Addr) {
                 rSelf.residual_fn = reinterpret_cast<SandboxTabulateTensorFloat64>(Addr);
             },
             py::arg("address"),
             "Set the facet residual float64 kernel function pointer.")
        .def("set_jacobian_ptr",
             [](SandboxFacetKernelPair& rSelf, std::uintptr_t Addr) {
                 rSelf.jacobian_fn = reinterpret_cast<SandboxTabulateTensorFloat64>(Addr);
             },
             py::arg("address"),
             "Set the facet Jacobian float64 kernel function pointer.")
        .def("set_mass_ptr",
             [](SandboxFacetKernelPair& rSelf, std::uintptr_t Addr) {
                 rSelf.mass_fn = reinterpret_cast<SandboxTabulateTensorFloat64>(Addr);
             },
             py::arg("address"),
             "Set the facet mass matrix float64 kernel function pointer.")
        .def("set_damping_ptr",
             [](SandboxFacetKernelPair& rSelf, std::uintptr_t Addr) {
                 rSelf.damping_fn = reinterpret_cast<SandboxTabulateTensorFloat64>(Addr);
             },
             py::arg("address"),
             "Set the facet damping matrix float64 kernel function pointer.")
        .def("set_residual_complex_ptr",
             [](SandboxFacetKernelPair& rSelf, std::uintptr_t Addr) {
                 rSelf.residual_complex_fn = reinterpret_cast<SandboxTabulateTensorComplex128>(Addr);
             },
             py::arg("address"),
             "Set the facet residual complex128 kernel function pointer.")
        .def("set_jacobian_complex_ptr",
             [](SandboxFacetKernelPair& rSelf, std::uintptr_t Addr) {
                 rSelf.jacobian_complex_fn = reinterpret_cast<SandboxTabulateTensorComplex128>(Addr);
             },
             py::arg("address"),
             "Set the facet Jacobian complex128 kernel function pointer.");

    py::enum_<SandboxPostprocessKind>(m, "SandboxPostprocessKind",
        "Whether a post-processing kernel outputs per-Gauss-point values or an elemental integral.")
        .value("GaussPoints", SandboxPostprocessKind::GaussPoints)
        .value("ElementalIntegral", SandboxPostprocessKind::ElementalIntegral);

    py::class_<SandboxPostprocessEntry>(m, "SandboxPostprocessEntry",
        "Compiled C kernel specification for CalculateOnIntegrationPoints / Calculate.")
        .def(py::init<>())
        .def_readwrite("variable_name", &SandboxPostprocessEntry::variable_name)
        .def_readwrite("kind", &SandboxPostprocessEntry::kind)
        .def_readwrite("num_points", &SandboxPostprocessEntry::num_points)
        .def_readwrite("rows", &SandboxPostprocessEntry::rows)
        .def_readwrite("cols", &SandboxPostprocessEntry::cols)
        .def_readwrite("inputs", &SandboxPostprocessEntry::inputs)
        .def("set_fn_ptr",
             [](SandboxPostprocessEntry& rSelf, std::uintptr_t Addr) {
                 rSelf.fn = reinterpret_cast<SandboxTabulateTensorFloat64>(Addr);
             },
             py::arg("address"),
             "Set the post-processing float64 kernel function pointer.");

    py::class_<SandboxSensitivityEntry>(m, "SandboxSensitivityEntry",
        "Compiled C kernel specification for residual sensitivity matrices (CalculateSensitivityMatrix).")
        .def(py::init<>())
        .def_readwrite("design_variable_name", &SandboxSensitivityEntry::design_variable_name)
        .def_readwrite("num_rows", &SandboxSensitivityEntry::num_rows)
        .def_readwrite("num_cols", &SandboxSensitivityEntry::num_cols)
        .def_readwrite("inputs", &SandboxSensitivityEntry::inputs)
        .def("set_fn_ptr",
             [](SandboxSensitivityEntry& rSelf, std::uintptr_t Addr) {
                 rSelf.fn = reinterpret_cast<SandboxTabulateTensorFloat64>(Addr);
             },
             py::arg("address"),
             "Set the sensitivity float64 kernel function pointer.");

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
        .def_readwrite("is_complex", &SandboxKernelBundle::is_complex)
        .def_readwrite("needs_facet_permutations", &SandboxKernelBundle::needs_facet_permutations)
        .def_readwrite("assemble_transposed_lhs", &SandboxKernelBundle::assemble_transposed_lhs)
        .def_readwrite("integration_method", &SandboxKernelBundle::integration_method)
        .def_readwrite("num_gauss_points", &SandboxKernelBundle::num_gauss_points)
        .def_readwrite("state_stride", &SandboxKernelBundle::state_stride)
        .def_readwrite("use_constitutive_law", &SandboxKernelBundle::use_constitutive_law)
        .def_readwrite("geom_basix_to_kratos", &SandboxKernelBundle::geom_basix_to_kratos)
        .def_readwrite("ufc_to_kratos_dof", &SandboxKernelBundle::ufc_to_kratos_dof)
        .def_readwrite("cell_residual_inputs", &SandboxKernelBundle::cell_residual_inputs)
        .def_readwrite("cell_jacobian_inputs", &SandboxKernelBundle::cell_jacobian_inputs)
        .def_readwrite("cell_mass_inputs", &SandboxKernelBundle::cell_mass_inputs)
        .def_readwrite("cell_damping_inputs", &SandboxKernelBundle::cell_damping_inputs)
        .def("add_dof_variable",
             [](SandboxKernelBundle& rSelf, const Variable<double>& rVar) {
                 rSelf.dof_vars.push_back(&rVar);
             },
             py::arg("variable"),
             "Append a per-node scalar DOF variable in Kratos nodal order.")
        .def("add_dof_first_derivative_variable",
             [](SandboxKernelBundle& rSelf, py::object VarObj) {
                 if (VarObj.is_none()) {
                     rSelf.dof_first_deriv_vars.push_back(nullptr);
                 } else {
                     rSelf.dof_first_deriv_vars.push_back(&VarObj.cast<const Variable<double>&>());
                 }
             },
             py::arg("variable"),
             "Append a per-node first time-derivative variable (or None) parallel to dof_vars.")
        .def("add_dof_second_derivative_variable",
             [](SandboxKernelBundle& rSelf, py::object VarObj) {
                 if (VarObj.is_none()) {
                     rSelf.dof_second_deriv_vars.push_back(nullptr);
                 } else {
                     rSelf.dof_second_deriv_vars.push_back(&VarObj.cast<const Variable<double>&>());
                 }
             },
             py::arg("variable"),
             "Append a per-node second time-derivative variable (or None) parallel to dof_vars.")
        .def("add_dof_entry",
             [](SandboxKernelBundle& rSelf, std::size_t KratosNode, const Variable<double>& rVar,
                py::object FirstDerivObj, py::object SecondDerivObj) {
                 const Variable<double>* p_d1 = FirstDerivObj.is_none()
                     ? nullptr : &FirstDerivObj.cast<const Variable<double>&>();
                 const Variable<double>* p_d2 = SecondDerivObj.is_none()
                     ? nullptr : &SecondDerivObj.cast<const Variable<double>&>();
                 rSelf.dof_entries.push_back(SandboxDofEntry{KratosNode, &rVar, p_d1, p_d2});
             },
             py::arg("kratos_node"), py::arg("variable"),
             py::arg("first_derivative") = py::none(),
             py::arg("second_derivative") = py::none(),
             "Append an explicit (kratos_node, variable, optional derivatives) DOF entry.")
        .def("set_cell_residual_ptr",
             [](SandboxKernelBundle& rSelf, std::uintptr_t Addr) {
                 rSelf.cell_residual_fn = reinterpret_cast<SandboxTabulateTensorFloat64>(Addr);
             },
             py::arg("address"),
             "Set the cell residual float64 kernel function pointer.")
        .def("set_cell_jacobian_ptr",
             [](SandboxKernelBundle& rSelf, std::uintptr_t Addr) {
                 rSelf.cell_jacobian_fn = reinterpret_cast<SandboxTabulateTensorFloat64>(Addr);
             },
             py::arg("address"),
             "Set the cell Jacobian float64 kernel function pointer.")
        .def("set_cell_mass_ptr",
             [](SandboxKernelBundle& rSelf, std::uintptr_t Addr) {
                 rSelf.cell_mass_fn = reinterpret_cast<SandboxTabulateTensorFloat64>(Addr);
             },
             py::arg("address"),
             "Set the cell mass matrix float64 kernel function pointer.")
        .def("set_cell_damping_ptr",
             [](SandboxKernelBundle& rSelf, std::uintptr_t Addr) {
                 rSelf.cell_damping_fn = reinterpret_cast<SandboxTabulateTensorFloat64>(Addr);
             },
             py::arg("address"),
             "Set the cell damping matrix float64 kernel function pointer.")
        .def("set_cell_residual_complex_ptr",
             [](SandboxKernelBundle& rSelf, std::uintptr_t Addr) {
                 rSelf.cell_residual_complex_fn = reinterpret_cast<SandboxTabulateTensorComplex128>(Addr);
             },
             py::arg("address"),
             "Set the cell residual complex128 kernel function pointer.")
        .def("set_cell_jacobian_complex_ptr",
             [](SandboxKernelBundle& rSelf, std::uintptr_t Addr) {
                 rSelf.cell_jacobian_complex_fn = reinterpret_cast<SandboxTabulateTensorComplex128>(Addr);
             },
             py::arg("address"),
             "Set the cell Jacobian complex128 kernel function pointer.")
        .def("set_cell_batch_residual_ptr",
             [](SandboxKernelBundle& rSelf, std::uintptr_t Addr) {
                 rSelf.cell_batch_residual_fn = reinterpret_cast<SandboxBatchTabulateTensorFloat64>(Addr);
             },
             py::arg("address"),
             "Set the SIMD-batched cell residual float64 kernel function pointer.")
        .def("set_cell_batch_jacobian_ptr",
             [](SandboxKernelBundle& rSelf, std::uintptr_t Addr) {
                 rSelf.cell_batch_jacobian_fn = reinterpret_cast<SandboxBatchTabulateTensorFloat64>(Addr);
             },
             py::arg("address"),
             "Set the SIMD-batched cell Jacobian float64 kernel function pointer.")
        .def("add_facet_kernel",
             [](SandboxKernelBundle& rSelf, const SandboxFacetKernelPair& rPair) {
                 rSelf.facet_kernels[rPair.subdomain_id] = rPair;
             },
             py::arg("facet_pair"),
             "Register an exterior-facet (ds) kernel pair for its subdomain_id.")
        .def("add_interior_facet_kernel",
             [](SandboxKernelBundle& rSelf, const SandboxFacetKernelPair& rPair) {
                 rSelf.interior_facet_kernels[rPair.subdomain_id] = rPair;
             },
             py::arg("facet_pair"),
             "Register an interior-facet (dS) kernel pair for its subdomain_id.")
        .def("add_postprocess_kernel",
             [](SandboxKernelBundle& rSelf, const SandboxPostprocessEntry& rEntry) {
                 rSelf.postprocess_kernels[rEntry.variable_name] = rEntry;
             },
             py::arg("entry"),
             "Register a post-processing kernel entry keyed by Kratos variable name.")
        .def("add_sensitivity_kernel",
             [](SandboxKernelBundle& rSelf, const SandboxSensitivityEntry& rEntry) {
                 rSelf.sensitivity_kernels[rEntry.design_variable_name] = rEntry;
             },
             py::arg("entry"),
             "Register a residual sensitivity kernel entry keyed by design variable name.")
        .def("set_library",
             [](SandboxKernelBundle& rSelf, std::shared_ptr<SandboxDynamicLibrary> pLib) {
                 rSelf.p_library = std::move(pLib);
             },
             py::arg("library"),
             "Attach an RAII SandboxDynamicLibrary handle to keep kernel symbols alive.");

    m.def("get_geometry_integration_points",
          &KernelRegistry::GetGeometryIntegrationPoints,
          py::arg("geometry_name"), py::arg("integration_method") = -1,
          "Return Kratos reference integration points [(xi, eta, zeta, weight), ...] for a geometry.");
    m.def("get_default_integration_method",
          &KernelRegistry::GetDefaultIntegrationMethod,
          py::arg("geometry_name"),
          "Return Kratos's default GeometryData::IntegrationMethod index for a geometry.");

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

    m.def("set_condition_interior_parents",
          [](Condition::Pointer pCond,
             Element::Pointer pElemPlus, int LocalFacetPlus,
             Element::Pointer pElemMinus, int LocalFacetMinus,
             int QuadPermPlus, int QuadPermMinus, int SubdomainId) {
              auto p_sc = Kratos::dynamic_pointer_cast<SandboxCondition>(pCond);
              KRATOS_ERROR_IF(p_sc == nullptr)
                  << "Condition #" << pCond->Id() << " is not a SandboxCondition." << std::endl;
              p_sc->SetInteriorFacetParents(
                  pElemPlus, LocalFacetPlus, pElemMinus, LocalFacetMinus,
                  static_cast<std::uint8_t>(QuadPermPlus),
                  static_cast<std::uint8_t>(QuadPermMinus),
                  SubdomainId);
          },
          py::arg("condition"),
          py::arg("parent_plus"), py::arg("local_facet_plus"),
          py::arg("parent_minus"), py::arg("local_facet_minus"),
          py::arg("quad_perm_plus") = 0, py::arg("quad_perm_minus") = 0,
          py::arg("subdomain_id") = -1,
          "Link a SandboxCondition as an interior facet (dS) pairing cell+ and cell-.");

    m.def("set_element_dof_transform",
          [](Element::Pointer pElem,
             const std::vector<double>& rDofSigns,
             const std::vector<std::size_t>& rDofPerm,
             int CellPermutation) {
              auto p_se = Kratos::dynamic_pointer_cast<SandboxElement>(pElem);
              KRATOS_ERROR_IF(p_se == nullptr)
                  << "Element #" << pElem->Id() << " is not a SandboxElement." << std::endl;
              p_se->SetDofTransform(rDofSigns, rDofPerm, static_cast<std::uint8_t>(CellPermutation));
          },
          py::arg("element"), py::arg("dof_signs"),
          py::arg("dof_perm") = std::vector<std::size_t>{},
          py::arg("cell_permutation") = 0,
          "Set per-element DOF orientation signs / local permutation for H(div), H(curl), and p>=3 spaces.");

    m.def("get_element_committed_state",
          [](Element::Pointer pElem) {
              auto p_se = Kratos::dynamic_pointer_cast<SandboxElement>(pElem);
              KRATOS_ERROR_IF(p_se == nullptr)
                  << "Element #" << pElem->Id() << " is not a SandboxElement." << std::endl;
              return p_se->GetCommittedState();
          },
          py::arg("element"),
          "Return a copy of the element's committed Gauss-point state buffer.");

    m.def("get_element_trial_state",
          [](Element::Pointer pElem) {
              auto p_se = Kratos::dynamic_pointer_cast<SandboxElement>(pElem);
              KRATOS_ERROR_IF(p_se == nullptr)
                  << "Element #" << pElem->Id() << " is not a SandboxElement." << std::endl;
              return p_se->GetTrialState();
          },
          py::arg("element"),
          "Return a copy of the element's trial Gauss-point state buffer.");

    m.def("set_element_committed_state",
          [](Element::Pointer pElem, const std::vector<double>& rState) {
              auto p_se = Kratos::dynamic_pointer_cast<SandboxElement>(pElem);
              KRATOS_ERROR_IF(p_se == nullptr)
                  << "Element #" << pElem->Id() << " is not a SandboxElement." << std::endl;
              p_se->SetCommittedState(rState);
          },
          py::arg("element"), py::arg("state"),
          "Overwrite the element's committed and trial Gauss-point state buffers.");

    m.def("get_element_num_constitutive_laws",
          [](Element::Pointer pElem) {
              auto p_se = Kratos::dynamic_pointer_cast<SandboxElement>(pElem);
              KRATOS_ERROR_IF(p_se == nullptr)
                  << "Element #" << pElem->Id() << " is not a SandboxElement." << std::endl;
              return p_se->GetNumberOfConstitutiveLaws();
          },
          py::arg("element"),
          "Return the number of cloned Kratos ConstitutiveLaw instances attached to the element.");

    m.def("set_element_custom_quadrature",
          [](Element::Pointer pElem, const std::vector<double>& rQpts3D, const std::vector<double>& rQwts) {
              auto p_se = Kratos::dynamic_pointer_cast<SandboxElement>(pElem);
              KRATOS_ERROR_IF(p_se == nullptr)
                  << "Element #" << pElem->Id() << " is not a SandboxElement." << std::endl;
              p_se->SetCustomQuadrature(rQpts3D, rQwts);
          },
          py::arg("element"), py::arg("qpts_3d"), py::arg("qwts"),
          "Override a SandboxElement's reference quadrature rule (e.g. Cut-FEM sub-cell integration).");

    m.def("clear_element_custom_quadrature",
          [](Element::Pointer pElem) {
              auto p_se = Kratos::dynamic_pointer_cast<SandboxElement>(pElem);
              KRATOS_ERROR_IF(p_se == nullptr)
                  << "Element #" << pElem->Id() << " is not a SandboxElement." << std::endl;
              p_se->ClearCustomQuadrature();
          },
          py::arg("element"),
          "Clear a SandboxElement's custom quadrature override.");

    m.def("set_condition_immersed_quadrature",
          [](Condition::Pointer pCond, Element::Pointer pParent,
             const std::vector<double>& rQptsRef3D, const std::vector<double>& rPhysQwts,
             const std::vector<double>& rNormals3D, int SubdomainId) {
              auto p_sc = Kratos::dynamic_pointer_cast<SandboxCondition>(pCond);
              KRATOS_ERROR_IF(p_sc == nullptr)
                  << "Condition #" << pCond->Id() << " is not a SandboxCondition." << std::endl;
              p_sc->SetImmersedBoundaryQuadrature(pParent, rQptsRef3D, rPhysQwts, rNormals3D, SubdomainId);
          },
          py::arg("condition"), py::arg("parent_element"),
          py::arg("qpts_ref_3d"), py::arg("phys_qwts"), py::arg("normals_3d"),
          py::arg("subdomain_id") = -1,
          "Link a SandboxCondition as an immersed (Cut-FEM) boundary segment inside a cut element.");

    m.def("set_condition_non_matching_parents",
          [](Condition::Pointer pCond, Element::Pointer pParentPlus, Element::Pointer pParentMinus,
             const std::vector<double>& rQptsPlus3D, const std::vector<double>& rQptsMinus3D,
             const std::vector<double>& rPhysQwts, const std::vector<double>& rNormals3D,
             int SubdomainId) {
              auto p_sc = Kratos::dynamic_pointer_cast<SandboxCondition>(pCond);
              KRATOS_ERROR_IF(p_sc == nullptr)
                  << "Condition #" << pCond->Id() << " is not a SandboxCondition." << std::endl;
              p_sc->SetNonMatchingInterfaceParents(
                  pParentPlus, pParentMinus, rQptsPlus3D, rQptsMinus3D, rPhysQwts, rNormals3D, SubdomainId);
          },
          py::arg("condition"), py::arg("parent_plus"), py::arg("parent_minus"),
          py::arg("qpts_plus_3d"), py::arg("qpts_minus_3d"),
          py::arg("phys_qwts"), py::arg("normals_3d"), py::arg("subdomain_id") = -1,
          "Link a SandboxCondition as a non-matching Mortar/Nitsche interface pairing two arbitrary parent cells.");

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

    m.def("calculate_element_first_derivatives_lhs",
          [](Element::Pointer pElem, const ProcessInfo& rProcessInfo) {
              Matrix lhs;
              pElem->CalculateFirstDerivativesLHS(lhs, rProcessInfo);
              return lhs;
          },
          py::arg("element"), py::arg("process_info"),
          "Invoke Element::CalculateFirstDerivativesLHS (returns dr/du^T = -K^T).");

    m.def("calculate_element_sensitivity_matrix_double",
          [](Element::Pointer pElem, const Variable<double>& rDesignVar, const ProcessInfo& rProcessInfo) {
              Matrix out;
              pElem->CalculateSensitivityMatrix(rDesignVar, out, rProcessInfo);
              return out;
          },
          py::arg("element"), py::arg("design_variable"), py::arg("process_info"),
          "Invoke Element::CalculateSensitivityMatrix for a scalar Variable<double> design parameter.");

    m.def("calculate_element_sensitivity_matrix_array3",
          [](Element::Pointer pElem, const Variable<array_1d<double, 3>>& rDesignVar, const ProcessInfo& rProcessInfo) {
              Matrix out;
              pElem->CalculateSensitivityMatrix(rDesignVar, out, rProcessInfo);
              return out;
          },
          py::arg("element"), py::arg("design_variable"), py::arg("process_info"),
          "Invoke Element::CalculateSensitivityMatrix for a vector Variable<array_1d<double, 3>> (e.g. SHAPE_SENSITIVITY).");

    {
        using SparseSpaceType = UblasSpace<double, CompressedMatrix, Vector>;
        using LocalSpaceType = UblasSpace<double, Matrix, Vector>;
        using LinearSolverType = LinearSolver<SparseSpaceType, LocalSpaceType>;
        using BaseBlockBuilderType = ResidualBasedBlockBuilderAndSolver<SparseSpaceType, LocalSpaceType, LinearSolverType>;
        using SandboxBlockBuilderType = SandboxBlockBuilderAndSolver<SparseSpaceType, LocalSpaceType, LinearSolverType>;

        py::class_<SandboxBlockBuilderType, SandboxBlockBuilderType::Pointer, BaseBlockBuilderType>(
            m, "SandboxBlockBuilderAndSolver",
            "SIMD-batched block builder-and-solver for homogeneous SandboxElement meshes.")
            .def(py::init<LinearSolverType::Pointer, std::size_t>(),
                 py::arg("linear_solver"), py::arg("chunk_size") = 64)
            .def(py::init<LinearSolverType::Pointer, Parameters>(),
                 py::arg("linear_solver"), py::arg("parameters"))
            .def("GetChunkSize", &SandboxBlockBuilderType::GetChunkSize)
            .def("SetChunkSize", &SandboxBlockBuilderType::SetChunkSize, py::arg("chunk_size"))
            .def("GetLastBatchedElementsCount", &SandboxBlockBuilderType::GetLastBatchedElementsCount);
    }

    // Built-in FEniCS-free C P1 Poisson 2D3N kernel pointers for unit testing.
    m.def("_builtin_poisson_2d3n_residual_ptr",
          []() { return reinterpret_cast<std::uintptr_t>(&BuiltinPoisson2D3NResidual); },
          "Return function pointer to built-in C P1 Poisson 2D3N residual kernel (tests only).");
    m.def("_builtin_poisson_2d3n_jacobian_ptr",
          []() { return reinterpret_cast<std::uintptr_t>(&BuiltinPoisson2D3NJacobian); },
          "Return function pointer to built-in C P1 Poisson 2D3N Jacobian kernel (tests only).");
    m.def("_builtin_stateful_2d3n_residual_ptr",
          []() { return reinterpret_cast<std::uintptr_t>(&BuiltinStateful2D3NResidual); },
          "Return function pointer to built-in C stateful 2D3N residual kernel (tests only).");
    m.def("_builtin_stateful_2d3n_jacobian_ptr",
          []() { return reinterpret_cast<std::uintptr_t>(&BuiltinStateful2D3NJacobian); },
          "Return function pointer to built-in C stateful 2D3N Jacobian kernel (tests only).");
    m.def("_create_test_isotropic_damage_2d_law",
          []() -> ConstitutiveLaw::Pointer {
              return Kratos::make_shared<SandboxTestIsotropicDamage2DLaw>();
          },
          "Create a built-in stateful 2D isotropic damage Kratos ConstitutiveLaw (tests only).");
}

} // namespace Kratos::Python
