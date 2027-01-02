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
#include <vector>

// Project includes
#include "containers/model.h"
#include "includes/stream_serializer.h"
#include "includes/variables.h"
#include "linear_solvers/skyline_lu_factorization_solver.h"
#include "solving_strategies/schemes/residualbased_incrementalupdate_static_scheme.h"
#include "spaces/ublas_space.h"
#include "utilities/parallel_utilities.h"

// Application includes
#include "custom_conditions/sandbox_condition.h"
#include "custom_elements/sandbox_element.h"
#include "custom_strategies/sandbox_block_builder_and_solver.h"
#include "custom_utilities/batch_evaluator.h"
#include "custom_utilities/kernel_abi.h"
#include "custom_utilities/kernel_bundle.h"
#include "custom_utilities/kernel_registry.h"
#include "sandbox_application_variables.h"
#include "sandbox_fast_suite.h"

namespace Kratos::Testing {

namespace {

// Hand-written C P1 Poisson kernel for 2D Triangle (w[0..2]=u, c[0]=k, c[1]=f).
extern "C" void TestPoisson2D3NResidual(
    double* A, const double* w, const double* c, const double* coords,
    const int* /*entity_local_index*/, const std::uint8_t* /*perm*/, void* /*custom*/)
{
    const double x0 = coords[0], y0 = coords[1];
    const double x1 = coords[3], y1 = coords[4];
    const double x2 = coords[6], y2 = coords[7];
    const double detJ = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0);
    const double area = 0.5 * std::abs(detJ);
    const double inv = 1.0 / detJ;
    const double dNdx[3] = {(y1 - y2) * inv, (y2 - y0) * inv, (y0 - y1) * inv};
    const double dNdy[3] = {(x2 - x1) * inv, (x0 - x2) * inv, (x1 - x0) * inv};
    const double k = c[0], f = c[1];
    const double dudx = w[0] * dNdx[0] + w[1] * dNdx[1] + w[2] * dNdx[2];
    const double dudy = w[0] * dNdy[0] + w[1] * dNdy[1] + w[2] * dNdy[2];
    for (int i = 0; i < 3; ++i) {
        A[i] += area * (k * (dudx * dNdx[i] + dudy * dNdy[i]) - f / 3.0);
    }
}

extern "C" void TestPoisson2D3NJacobian(
    double* A, const double* /*w*/, const double* c, const double* coords,
    const int* /*entity_local_index*/, const std::uint8_t* /*perm*/, void* /*custom*/)
{
    const double x0 = coords[0], y0 = coords[1];
    const double x1 = coords[3], y1 = coords[4];
    const double x2 = coords[6], y2 = coords[7];
    const double detJ = (x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0);
    const double area = 0.5 * std::abs(detJ);
    const double inv = 1.0 / detJ;
    const double dNdx[3] = {(y1 - y2) * inv, (y2 - y0) * inv, (y0 - y1) * inv};
    const double dNdy[3] = {(x2 - x1) * inv, (x0 - x2) * inv, (x1 - x0) * inv};
    const double k = c[0];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            A[3 * i + j] += area * k * (dNdx[i] * dNdx[j] + dNdy[i] * dNdy[j]);
        }
    }
}

// Hand-written C P1 Neumann facet kernel for 2D Triangle: F_ds = -\int g * v ds
// Basix triangle facets: 0:[1,2], 1:[0,2], 2:[0,1]. c[0] = g.
extern "C" void TestNeumann2D3NResidual(
    double* A, const double* /*w*/, const double* c, const double* coords,
    const int* entity_local_index, const std::uint8_t* /*perm*/, void* /*custom*/)
{
    static constexpr int kFacetVerts[3][2] = {{1, 2}, {0, 2}, {0, 1}};
    const int fidx = entity_local_index[0];
    const int v0 = kFacetVerts[fidx][0];
    const int v1 = kFacetVerts[fidx][1];
    const double dx = coords[3 * v1 + 0] - coords[3 * v0 + 0];
    const double dy = coords[3 * v1 + 1] - coords[3 * v0 + 1];
    const double len = std::sqrt(dx * dx + dy * dy);
    const double g = c[0];
    A[v0] += -0.5 * g * len;
    A[v1] += -0.5 * g * len;
}

// Hand-written C P1 Poisson Jacobian kernel for 3D Tetrahedron (c[0] = k).
extern "C" void TestPoisson3D4NJacobian(
    double* A, const double* /*w*/, const double* c, const double* coords,
    const int* /*entity_local_index*/, const std::uint8_t* /*perm*/, void* /*custom*/)
{
    // Reference gradients: dN0=(-1,-1,-1), dN1=(1,0,0), dN2=(0,1,0), dN3=(0,0,1)
    double J[3][3];
    for (int col = 0; col < 3; ++col) {
        J[0][col] = coords[3 * (col + 1) + 0] - coords[0];
        J[1][col] = coords[3 * (col + 1) + 1] - coords[1];
        J[2][col] = coords[3 * (col + 1) + 2] - coords[2];
    }
    const double detJ =
        J[0][0] * (J[1][1] * J[2][2] - J[1][2] * J[2][1]) -
        J[0][1] * (J[1][0] * J[2][2] - J[1][2] * J[2][0]) +
        J[0][2] * (J[1][0] * J[2][1] - J[1][1] * J[2][0]);
    const double vol = std::abs(detJ) / 6.0;
    const double inv = 1.0 / detJ;

    // invJ^T columns give physical gradients of N1, N2, N3
    double invJT[3][3];
    invJT[0][0] =  (J[1][1] * J[2][2] - J[1][2] * J[2][1]) * inv;
    invJT[1][0] = -(J[1][0] * J[2][2] - J[1][2] * J[2][0]) * inv;
    invJT[2][0] =  (J[1][0] * J[2][1] - J[1][1] * J[2][0]) * inv;
    invJT[0][1] = -(J[0][1] * J[2][2] - J[0][2] * J[2][1]) * inv;
    invJT[1][1] =  (J[0][0] * J[2][2] - J[0][2] * J[2][0]) * inv;
    invJT[2][1] = -(J[0][0] * J[2][1] - J[0][1] * J[2][0]) * inv;
    invJT[0][2] =  (J[0][1] * J[1][2] - J[0][2] * J[1][1]) * inv;
    invJT[1][2] = -(J[0][0] * J[1][2] - J[0][2] * J[1][0]) * inv;
    invJT[2][2] =  (J[0][0] * J[1][1] - J[0][1] * J[1][0]) * inv;

    double dN[4][3];
    for (int d = 0; d < 3; ++d) {
        dN[1][d] = invJT[d][0];
        dN[2][d] = invJT[d][1];
        dN[3][d] = invJT[d][2];
        dN[0][d] = -(dN[1][d] + dN[2][d] + dN[3][d]);
    }
    const double k = c[0];
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            const double dot = dN[i][0] * dN[j][0] + dN[i][1] * dN[j][1] + dN[i][2] * dN[j][2];
            A[4 * i + j] += vol * k * dot;
        }
    }
}

std::shared_ptr<SandboxKernelBundle> MakePoisson2D3NBundle(const std::string& rKey)
{
    auto p_bundle = std::make_shared<SandboxKernelBundle>();
    p_bundle->key = rKey;
    p_bundle->geometry_name = "Triangle2D3";
    p_bundle->num_nodes = 3;
    p_bundle->num_dofs = 3;
    p_bundle->dof_vars = {&TEMPERATURE};
    p_bundle->geom_basix_to_kratos = {0, 1, 2};
    p_bundle->ufc_to_kratos_dof = {0, 1, 2};
    p_bundle->cell_residual_fn = &TestPoisson2D3NResidual;
    p_bundle->cell_jacobian_fn = &TestPoisson2D3NJacobian;

    // Residual inputs: w = [u0, u1, u2], c = [CONDUCTIVITY, HEAT_FLUX]
    SandboxCoeffBlock u_block;
    u_block.scalar_vars = {&TEMPERATURE};
    u_block.basix_to_kratos = {0, 1, 2};
    SandboxCoeffBinding u_bind;
    u_bind.source = SandboxCoeffSource::NodalHistorical;
    u_bind.buffer_step = 0;
    u_bind.w_offset = 0;
    u_bind.blocks = {u_block};

    SandboxConstBinding k_bind;
    k_bind.source = SandboxConstSource::Properties;
    k_bind.value_type = SandboxConstValueType::Double;
    k_bind.p_double_var = &CONDUCTIVITY;
    k_bind.var_name = "CONDUCTIVITY";
    k_bind.c_offset = 0;
    k_bind.size = 1;

    SandboxConstBinding f_bind;
    f_bind.source = SandboxConstSource::Properties;
    f_bind.value_type = SandboxConstValueType::Double;
    f_bind.p_double_var = &HEAT_FLUX;
    f_bind.var_name = "HEAT_FLUX";
    f_bind.c_offset = 1;
    f_bind.size = 1;

    p_bundle->cell_residual_inputs.num_w = 3;
    p_bundle->cell_residual_inputs.num_c = 2;
    p_bundle->cell_residual_inputs.coeffs = {u_bind};
    p_bundle->cell_residual_inputs.constants = {k_bind, f_bind};

    // Jacobian inputs: only c[0] = CONDUCTIVITY
    p_bundle->cell_jacobian_inputs.num_w = 0;
    p_bundle->cell_jacobian_inputs.num_c = 1;
    p_bundle->cell_jacobian_inputs.constants = {k_bind};

    // Facet Neumann kernel: c[0] = FACE_HEAT_FLUX
    SandboxFacetKernelPair facet;
    facet.subdomain_id = -1;
    facet.residual_fn = &TestNeumann2D3NResidual;
    facet.jacobian_fn = nullptr;
    SandboxConstBinding g_bind;
    g_bind.source = SandboxConstSource::Properties;
    g_bind.value_type = SandboxConstValueType::Double;
    g_bind.p_double_var = &FACE_HEAT_FLUX;
    g_bind.var_name = "FACE_HEAT_FLUX";
    g_bind.c_offset = 0;
    g_bind.size = 1;
    facet.residual_inputs.num_c = 1;
    facet.residual_inputs.constants = {g_bind};
    p_bundle->facet_kernels[-1] = facet;

    return p_bundle;
}

} // anonymous namespace

KRATOS_TEST_CASE_IN_SUITE(SandboxElement_Poisson2D3NAnalyticStiffnessAndResidual, KratosSandboxFastSuite)
{
    Model model;
    auto& r_mp = model.CreateModelPart("Test2D", 2);
    r_mp.AddNodalSolutionStepVariable(TEMPERATURE);

    auto p_n1 = r_mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto p_n2 = r_mp.CreateNewNode(2, 1.0, 0.0, 0.0);
    auto p_n3 = r_mp.CreateNewNode(3, 0.0, 1.0, 0.0);
    for (auto& r_node : r_mp.Nodes()) {
        r_node.AddDof(TEMPERATURE);
    }
    p_n1->FastGetSolutionStepValue(TEMPERATURE) = 1.0;
    p_n2->FastGetSolutionStepValue(TEMPERATURE) = 2.0;
    p_n3->FastGetSolutionStepValue(TEMPERATURE) = 4.0;

    auto p_props = r_mp.CreateNewProperties(1);
    const double k = 2.0;
    const double f = 6.0;
    p_props->SetValue(CONDUCTIVITY, k);
    p_props->SetValue(HEAT_FLUX, f);
    p_props->SetValue(FACE_HEAT_FLUX, 3.0);

    const int kid = KernelRegistry::Instance().Register(MakePoisson2D3NBundle("cpp_test_poisson_2d3n"));
    p_props->SetValue(SANDBOX_KERNEL_ID, kid);
    p_props->SetValue(SANDBOX_KERNEL_KEY, std::string("cpp_test_poisson_2d3n"));

    auto p_elem = r_mp.CreateNewElement("SandboxElement2D3N", 1, {1, 2, 3}, p_props);
    p_elem->Initialize(r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(p_elem->Check(r_mp.GetProcessInfo()), 0);

    Matrix lhs;
    Vector rhs;
    p_elem->CalculateLocalSystem(lhs, rhs, r_mp.GetProcessInfo());

    // Analytic P1 stiffness on unit right triangle with k = 2.0:
    // K = 2 * [[1, -0.5, -0.5], [-0.5, 0.5, 0], [-0.5, 0, 0.5]]
    Matrix expected_lhs(3, 3, 0.0);
    expected_lhs(0, 0) =  2.0; expected_lhs(0, 1) = -1.0; expected_lhs(0, 2) = -1.0;
    expected_lhs(1, 0) = -1.0; expected_lhs(1, 1) =  1.0; expected_lhs(1, 2) =  0.0;
    expected_lhs(2, 0) = -1.0; expected_lhs(2, 1) =  0.0; expected_lhs(2, 2) =  1.0;
    KRATOS_EXPECT_MATRIX_NEAR(lhs, expected_lhs, 1e-12);

    // Analytic RHS = f_ext - K * u, where area = 0.5, f = 6 => f_ext = [1, 1, 1]
    // u = [1, 2, 4] => K*u = [-4, 1, 3] => RHS = [5, 0, -2]
    Vector expected_rhs(3);
    expected_rhs[0] = 5.0;
    expected_rhs[1] = 0.0;
    expected_rhs[2] = -2.0;
    KRATOS_EXPECT_VECTOR_NEAR(rhs, expected_rhs, 1e-12);

    // Check EquationIdVector and GetDofList sizes
    Element::EquationIdVectorType eq_ids;
    Element::DofsVectorType dofs;
    p_elem->EquationIdVector(eq_ids, r_mp.GetProcessInfo());
    p_elem->GetDofList(dofs, r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(eq_ids.size(), 3u);
    KRATOS_EXPECT_EQ(dofs.size(), 3u);

    // Check SandboxCondition Neumann on hypotenuse facet 0 (vertices 1, 2 -> nodes 2, 3, len = sqrt(2))
    auto p_cond = r_mp.CreateNewCondition("SandboxCondition2D2N", 1, std::vector<ModelPart::IndexType>{2, 3}, p_props);
    auto p_sc = Kratos::dynamic_pointer_cast<SandboxCondition>(p_cond);
    KRATOS_EXPECT_NE(p_sc, nullptr);
    p_sc->SetParentElement(p_elem, 0, -1);
    p_sc->Initialize(r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(p_sc->Check(r_mp.GetProcessInfo()), 0);

    Matrix cond_lhs;
    Vector cond_rhs;
    p_sc->CalculateLocalSystem(cond_lhs, cond_rhs, r_mp.GetProcessInfo());
    const double expected_flux = 0.5 * 3.0 * std::sqrt(2.0);
    KRATOS_EXPECT_NEAR(cond_rhs[0], 0.0, 1e-12);
    KRATOS_EXPECT_NEAR(cond_rhs[1], expected_flux, 1e-12);
    KRATOS_EXPECT_NEAR(cond_rhs[2], expected_flux, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(SandboxElement_Poisson3D4NAnalyticStiffness, KratosSandboxFastSuite)
{
    Model model;
    auto& r_mp = model.CreateModelPart("Test3D", 2);
    r_mp.AddNodalSolutionStepVariable(TEMPERATURE);

    r_mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    r_mp.CreateNewNode(2, 1.0, 0.0, 0.0);
    r_mp.CreateNewNode(3, 0.0, 1.0, 0.0);
    r_mp.CreateNewNode(4, 0.0, 0.0, 1.0);
    for (auto& r_node : r_mp.Nodes()) {
        r_node.AddDof(TEMPERATURE);
    }

    auto p_bundle = std::make_shared<SandboxKernelBundle>();
    p_bundle->key = "cpp_test_poisson_3d4n";
    p_bundle->geometry_name = "Tetrahedra3D4";
    p_bundle->num_nodes = 4;
    p_bundle->num_dofs = 4;
    p_bundle->dof_vars = {&TEMPERATURE};
    p_bundle->geom_basix_to_kratos = {0, 1, 2, 3};
    p_bundle->ufc_to_kratos_dof = {0, 1, 2, 3};
    p_bundle->cell_jacobian_fn = &TestPoisson3D4NJacobian;

    SandboxConstBinding k_bind;
    k_bind.source = SandboxConstSource::Properties;
    k_bind.value_type = SandboxConstValueType::Double;
    k_bind.p_double_var = &CONDUCTIVITY;
    k_bind.var_name = "CONDUCTIVITY";
    k_bind.c_offset = 0;
    k_bind.size = 1;
    p_bundle->cell_jacobian_inputs.num_c = 1;
    p_bundle->cell_jacobian_inputs.constants = {k_bind};

    const int kid = KernelRegistry::Instance().Register(p_bundle);
    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(CONDUCTIVITY, 6.0);
    p_props->SetValue(SANDBOX_KERNEL_ID, kid);

    auto p_elem = r_mp.CreateNewElement("SandboxElement3D4N", 1, {1, 2, 3, 4}, p_props);
    p_elem->Initialize(r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(p_elem->Check(r_mp.GetProcessInfo()), 0);

    Matrix lhs;
    p_elem->CalculateLeftHandSide(lhs, r_mp.GetProcessInfo());

    // vol = 1/6, k = 6 => vol * k = 1.0
    // dN = [(-1,-1,-1), (1,0,0), (0,1,0), (0,0,1)]
    Matrix expected(4, 4, 0.0);
    expected(0, 0) =  3.0; expected(0, 1) = -1.0; expected(0, 2) = -1.0; expected(0, 3) = -1.0;
    expected(1, 0) = -1.0; expected(1, 1) =  1.0;
    expected(2, 0) = -1.0; expected(2, 2) =  1.0;
    expected(3, 0) = -1.0; expected(3, 3) =  1.0;
    KRATOS_EXPECT_MATRIX_NEAR(lhs, expected, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(SandboxElement_OpenMPThreadSafety, KratosSandboxFastSuite)
{
    Model model;
    auto& r_mp = model.CreateModelPart("ParallelTest", 2);
    r_mp.AddNodalSolutionStepVariable(TEMPERATURE);

    constexpr std::size_t n_elems = 200;
    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(CONDUCTIVITY, 1.5);
    p_props->SetValue(HEAT_FLUX, 3.0);

    const int kid = KernelRegistry::Instance().Register(MakePoisson2D3NBundle("cpp_test_parallel_2d3n"));
    p_props->SetValue(SANDBOX_KERNEL_ID, kid);

    for (std::size_t e = 0; e < n_elems; ++e) {
        const std::size_t base = 3 * e + 1;
        auto p1 = r_mp.CreateNewNode(base + 0, 0.0, 0.0, 0.0);
        auto p2 = r_mp.CreateNewNode(base + 1, 1.0, 0.0, 0.0);
        auto p3 = r_mp.CreateNewNode(base + 2, 0.0, 1.0, 0.0);
        p1->AddDof(TEMPERATURE);
        p2->AddDof(TEMPERATURE);
        p3->AddDof(TEMPERATURE);
        p1->FastGetSolutionStepValue(TEMPERATURE) = static_cast<double>(e);
        p2->FastGetSolutionStepValue(TEMPERATURE) = static_cast<double>(e + 1);
        p3->FastGetSolutionStepValue(TEMPERATURE) = static_cast<double>(e + 2);
        r_mp.CreateNewElement("SandboxElement2D3N", e + 1, {base, base + 1, base + 2}, p_props);
    }

    const auto& r_pi = r_mp.GetProcessInfo();
    std::vector<double> diag_sums(n_elems, 0.0);
    std::vector<double> rhs_sums(n_elems, 0.0);

    IndexPartition<std::size_t>(n_elems).for_each([&](std::size_t i) {
        auto it = r_mp.ElementsBegin() + i;
        Matrix lhs;
        Vector rhs;
        it->CalculateLocalSystem(lhs, rhs, r_pi);
        diag_sums[i] = lhs(0, 0) + lhs(1, 1) + lhs(2, 2);
        rhs_sums[i] = rhs[0] + rhs[1] + rhs[2];
    });

    // For every element: trace(K) = 1.5 * (1 + 0.5 + 0.5) = 3.0; sum(RHS) = area * f = 0.5 * 3.0 = 1.5
    for (std::size_t i = 0; i < n_elems; ++i) {
        KRATOS_EXPECT_NEAR(diag_sums[i], 3.0, 1e-12);
        KRATOS_EXPECT_NEAR(rhs_sums[i], 1.5, 1e-12);
    }
}

KRATOS_TEST_CASE_IN_SUITE(SandboxElement_SerializerRoundTrip, KratosSandboxFastSuite)
{
    Model model;
    auto& r_mp = model.CreateModelPart("SavePart", 2);
    r_mp.AddNodalSolutionStepVariable(TEMPERATURE);
    r_mp.CreateNewNode(1, 0.0, 0.0, 0.0)->AddDof(TEMPERATURE);
    r_mp.CreateNewNode(2, 1.0, 0.0, 0.0)->AddDof(TEMPERATURE);
    r_mp.CreateNewNode(3, 0.0, 1.0, 0.0)->AddDof(TEMPERATURE);

    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(CONDUCTIVITY, 2.0);
    p_props->SetValue(HEAT_FLUX, 6.0);
    const int kid = KernelRegistry::Instance().Register(MakePoisson2D3NBundle("cpp_test_serial_2d3n"));
    p_props->SetValue(SANDBOX_KERNEL_ID, kid);
    p_props->SetValue(SANDBOX_KERNEL_KEY, std::string("cpp_test_serial_2d3n"));

    auto p_elem = r_mp.CreateNewElement("SandboxElement2D3N", 1, {1, 2, 3}, p_props);
    p_elem->Initialize(r_mp.GetProcessInfo());

    StreamSerializer serializer;
    serializer.save("ModelPart", r_mp);

    Model loaded_model;
    auto& r_loaded = loaded_model.CreateModelPart("SavePart", 2);
    serializer.load("ModelPart", r_loaded);

    KRATOS_EXPECT_EQ(r_loaded.NumberOfElements(), 1u);
    Matrix lhs;
    Vector rhs;
    r_loaded.Elements().begin()->CalculateLocalSystem(lhs, rhs, r_loaded.GetProcessInfo());
    KRATOS_EXPECT_NEAR(lhs(0, 0), 2.0, 1e-12);
    KRATOS_EXPECT_NEAR(rhs[0], 1.0, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(SandboxBatchEvaluator_MatchesSingleElement, KratosSandboxFastSuite)
{
    Model model;
    auto& r_mp = model.CreateModelPart("BatchPart", 2);
    r_mp.AddNodalSolutionStepVariable(TEMPERATURE);

    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(CONDUCTIVITY, 2.5);
    p_props->SetValue(HEAT_FLUX, 4.0);
    auto p_bundle = MakePoisson2D3NBundle("cpp_test_batch_2d3n");
    const int kid = KernelRegistry::Instance().Register(p_bundle);
    p_props->SetValue(SANDBOX_KERNEL_ID, kid);
    p_props->SetValue(SANDBOX_KERNEL_KEY, std::string("cpp_test_batch_2d3n"));

    constexpr std::size_t n_elems = 150;
    for (std::size_t e = 0; e < n_elems; ++e) {
        const double ox = static_cast<double>(e) * 0.1;
        const auto base = static_cast<ModelPart::IndexType>(3 * e + 1);
        auto n1 = r_mp.CreateNewNode(base, ox, 0.0, 0.0);
        auto n2 = r_mp.CreateNewNode(base + 1, ox + 1.0, 0.0, 0.0);
        auto n3 = r_mp.CreateNewNode(base + 2, ox, 1.0, 0.0);
        n1->AddDof(TEMPERATURE);
        n2->AddDof(TEMPERATURE);
        n3->AddDof(TEMPERATURE);
        n1->FastGetSolutionStepValue(TEMPERATURE) = 0.2 * static_cast<double>(e % 7);
        n2->FastGetSolutionStepValue(TEMPERATURE) = 0.5 * static_cast<double>((e + 1) % 5);
        n3->FastGetSolutionStepValue(TEMPERATURE) = -0.3 * static_cast<double>((e + 2) % 3);
        auto p_elem = r_mp.CreateNewElement("SandboxElement2D3N", static_cast<ModelPart::IndexType>(e + 1), {base, base + 1, base + 2}, p_props);
        p_elem->Initialize(r_mp.GetProcessInfo());
    }

    std::vector<double> lhs_batch;
    std::vector<double> rhs_batch;
    const std::size_t evaluated = SandboxBatchEvaluator::EvaluateCellBatch(
        r_mp, *p_bundle, lhs_batch, rhs_batch, 32);
    KRATOS_EXPECT_EQ(evaluated, n_elems);
    KRATOS_EXPECT_EQ(lhs_batch.size(), n_elems * 9);
    KRATOS_EXPECT_EQ(rhs_batch.size(), n_elems * 3);

    std::size_t idx = 0;
    for (auto it = r_mp.ElementsBegin(); it != r_mp.ElementsEnd(); ++it, ++idx) {
        Matrix lhs_ref;
        Vector rhs_ref;
        it->CalculateLocalSystem(lhs_ref, rhs_ref, r_mp.GetProcessInfo());
        for (std::size_t i = 0; i < 3; ++i) {
            KRATOS_EXPECT_NEAR(rhs_batch[idx * 3 + i], rhs_ref[i], 1e-13);
            for (std::size_t j = 0; j < 3; ++j) {
                KRATOS_EXPECT_NEAR(lhs_batch[idx * 9 + i * 3 + j], lhs_ref(i, j), 1e-13);
            }
        }
    }
}

namespace {

extern "C" void TestStateful2D3NResidual(
    double* A, const double* w, const double* c, const double* coords,
    const int* /*entity_local_index*/, const std::uint8_t* /*perm*/, void* custom_data)
{
    auto* p_st = static_cast<SandboxElementState*>(custom_data);
    double d_eff = 0.0;
    if (p_st != nullptr && p_st->trial_state != nullptr && p_st->committed_state != nullptr) {
        const double d_old = p_st->committed_state[0];
        const double drive = std::min(0.8, 0.1 * std::abs(w[1] - w[0]));
        d_eff = std::max(d_old, drive);
        for (std::size_t gp = 0; gp < p_st->num_gauss_points; ++gp) {
            p_st->trial_state[gp * p_st->state_stride] = d_eff;
        }
    }
    const double c_eff[2] = {(1.0 - d_eff) * c[0], c[1]};
    TestPoisson2D3NResidual(A, w, c_eff, coords, nullptr, nullptr, nullptr);
}

extern "C" void TestStateful2D3NJacobian(
    double* A, const double* /*w*/, const double* c, const double* coords,
    const int* /*entity_local_index*/, const std::uint8_t* /*perm*/, void* custom_data)
{
    auto* p_st = static_cast<SandboxElementState*>(custom_data);
    const double d_eff = (p_st != nullptr && p_st->trial_state != nullptr) ? p_st->trial_state[0] : 0.0;
    const double c_eff[1] = {(1.0 - d_eff) * c[0]};
    TestPoisson2D3NJacobian(A, nullptr, c_eff, coords, nullptr, nullptr, nullptr);
}

} // anonymous namespace

KRATOS_TEST_CASE_IN_SUITE(SandboxElement_GaussPointStateLifecycleAndSerialization, KratosSandboxFastSuite)
{
    Model model;
    auto& r_mp = model.CreateModelPart("StatePart", 2);
    r_mp.AddNodalSolutionStepVariable(TEMPERATURE);
    auto n1 = r_mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto n2 = r_mp.CreateNewNode(2, 1.0, 0.0, 0.0);
    auto n3 = r_mp.CreateNewNode(3, 0.0, 1.0, 0.0);
    n1->AddDof(TEMPERATURE);
    n2->AddDof(TEMPERATURE);
    n3->AddDof(TEMPERATURE);

    auto p_bundle = MakePoisson2D3NBundle("cpp_test_stateful_2d3n");
    p_bundle->num_gauss_points = 3;
    p_bundle->state_stride = 2;
    p_bundle->cell_residual_fn = &TestStateful2D3NResidual;
    p_bundle->cell_jacobian_fn = &TestStateful2D3NJacobian;

    const int kid = KernelRegistry::Instance().Register(p_bundle);
    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(CONDUCTIVITY, 4.0);
    p_props->SetValue(HEAT_FLUX, 0.0);
    p_props->SetValue(SANDBOX_KERNEL_ID, kid);
    p_props->SetValue(SANDBOX_KERNEL_KEY, std::string("cpp_test_stateful_2d3n"));

    auto p_elem = r_mp.CreateNewElement("SandboxElement2D3N", 1, {1, 2, 3}, p_props);
    auto p_se = Kratos::dynamic_pointer_cast<SandboxElement>(p_elem);
    KRATOS_EXPECT_NE(p_se, nullptr);

    p_se->Initialize(r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(p_se->GetCommittedState().size(), 6u);
    KRATOS_EXPECT_NEAR(p_se->GetCommittedState()[0], 0.0, 1e-15);

    // Step 1: |u1 - u0| = 5.0 -> trial damage d = 0.5
    n1->FastGetSolutionStepValue(TEMPERATURE) = 0.0;
    n2->FastGetSolutionStepValue(TEMPERATURE) = 5.0;
    p_se->InitializeSolutionStep(r_mp.GetProcessInfo());
    Matrix lhs;
    Vector rhs;
    p_se->CalculateLocalSystem(lhs, rhs, r_mp.GetProcessInfo());
    KRATOS_EXPECT_NEAR(p_se->GetTrialState()[0], 0.5, 1e-12);
    KRATOS_EXPECT_NEAR(p_se->GetCommittedState()[0], 0.0, 1e-12);
    // Effective k = (1 - 0.5) * 4.0 = 2.0 => lhs(0,0) = 2.0
    KRATOS_EXPECT_NEAR(lhs(0, 0), 2.0, 1e-12);

    // Commit step 1
    p_se->FinalizeSolutionStep(r_mp.GetProcessInfo());
    KRATOS_EXPECT_NEAR(p_se->GetCommittedState()[0], 0.5, 1e-12);

    // Step 2: unload u1 -> 1.0 (drive = 0.1 < committed 0.5), damage must stay 0.5
    n2->FastGetSolutionStepValue(TEMPERATURE) = 1.0;
    p_se->InitializeSolutionStep(r_mp.GetProcessInfo());
    p_se->CalculateLocalSystem(lhs, rhs, r_mp.GetProcessInfo());
    KRATOS_EXPECT_NEAR(p_se->GetTrialState()[0], 0.5, 1e-12);
    KRATOS_EXPECT_NEAR(lhs(0, 0), 2.0, 1e-12);

    // Serialize and reload: committed state 0.5 must survive restart
    StreamSerializer serializer;
    serializer.save("ModelPart", r_mp);
    Model loaded_model;
    auto& r_loaded = loaded_model.CreateModelPart("StatePart", 2);
    serializer.load("ModelPart", r_loaded);
    auto p_loaded_se = Kratos::dynamic_pointer_cast<SandboxElement>(r_loaded.pGetElement(1));
    KRATOS_EXPECT_NE(p_loaded_se, nullptr);
    KRATOS_EXPECT_EQ(p_loaded_se->GetCommittedState().size(), 6u);
    KRATOS_EXPECT_NEAR(p_loaded_se->GetCommittedState()[0], 0.5, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(SandboxElement_DofTransformSignAndPerm, KratosSandboxFastSuite)
{
    Model model;
    auto& r_mp = model.CreateModelPart("DofTransformPart", 2);
    r_mp.AddNodalSolutionStepVariable(TEMPERATURE);
    auto n1 = r_mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto n2 = r_mp.CreateNewNode(2, 1.0, 0.0, 0.0);
    auto n3 = r_mp.CreateNewNode(3, 0.0, 1.0, 0.0);
    n1->AddDof(TEMPERATURE);
    n2->AddDof(TEMPERATURE);
    n3->AddDof(TEMPERATURE);
    n1->FastGetSolutionStepValue(TEMPERATURE) = 1.0;
    n2->FastGetSolutionStepValue(TEMPERATURE) = 2.0;
    n3->FastGetSolutionStepValue(TEMPERATURE) = 4.0;

    auto p_bundle = MakePoisson2D3NBundle("cpp_test_dof_transform_2d3n");
    p_bundle->cell_residual_inputs.coeffs[0].apply_dof_transform = true;
    const int kid = KernelRegistry::Instance().Register(p_bundle);
    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(CONDUCTIVITY, 2.0);
    p_props->SetValue(HEAT_FLUX, 0.0);
    p_props->SetValue(SANDBOX_KERNEL_ID, kid);
    p_props->SetValue(SANDBOX_KERNEL_KEY, std::string("cpp_test_dof_transform_2d3n"));

    auto p_elem = r_mp.CreateNewElement("SandboxElement2D3N", 1, {1, 2, 3}, p_props);
    auto p_se = Kratos::dynamic_pointer_cast<SandboxElement>(p_elem);
    KRATOS_EXPECT_NE(p_se, nullptr);

    // Reference untransformed K_0
    Matrix lhs0;
    Vector rhs0;
    p_se->CalculateLocalSystem(lhs0, rhs0, r_mp.GetProcessInfo());

    // Apply sign flip on local DOF 1 and swap local DOFs (1 <-> 2):
    // u_local[i] = signs[i] * u_global[perm[i]], so T(i, perm[i]) = signs[i]
    const std::vector<double> signs = {1.0, -1.0, 1.0};
    const std::vector<std::size_t> perm = {0, 2, 1};
    p_se->SetDofTransform(signs, perm, 1);

    Matrix lhs_t;
    Vector rhs_t;
    p_se->CalculateLocalSystem(lhs_t, rhs_t, r_mp.GetProcessInfo());

    // Expected: K_t = T^T K_0 T and RHS_t = -K_t u_global
    Matrix T(3, 3, 0.0);
    for (std::size_t i = 0; i < 3; ++i) {
        T(i, perm[i]) = signs[i];
    }
    Matrix expected_K = prod(trans(T), Matrix(prod(lhs0, T)));
    Vector u_g(3);
    u_g[0] = 1.0; u_g[1] = 2.0; u_g[2] = 4.0;
    Vector expected_rhs = -prod(expected_K, u_g);

    KRATOS_EXPECT_MATRIX_NEAR(lhs_t, expected_K, 1e-12);
    KRATOS_EXPECT_VECTOR_NEAR(rhs_t, expected_rhs, 1e-12);

    // Serialization preserves DofSigns, DofPerm, CellPermutation
    StreamSerializer serializer;
    serializer.save("ModelPart", r_mp);
    Model loaded_model;
    auto& r_loaded = loaded_model.CreateModelPart("DofTransformPart", 2);
    serializer.load("ModelPart", r_loaded);
    auto p_loaded = Kratos::dynamic_pointer_cast<SandboxElement>(r_loaded.pGetElement(1));
    KRATOS_EXPECT_NE(p_loaded, nullptr);
    KRATOS_EXPECT_EQ(p_loaded->GetCellPermutation(), 1u);
    Matrix lhs_reloaded;
    Vector rhs_reloaded;
    p_loaded->CalculateLocalSystem(lhs_reloaded, rhs_reloaded, r_loaded.GetProcessInfo());
    KRATOS_EXPECT_MATRIX_NEAR(lhs_reloaded, expected_K, 1e-12);
    KRATOS_EXPECT_VECTOR_NEAR(rhs_reloaded, expected_rhs, 1e-12);
}

namespace {

void TestP1ConsistentMass2D3N(
    double* A, const double* /*w*/, const double* c,
    const double* coordinate_dofs, const int* /*entity_local_index*/,
    const std::uint8_t* /*quadrature_permutation*/, void* /*custom_data*/)
{
    const double x0 = coordinate_dofs[0], y0 = coordinate_dofs[1];
    const double x1 = coordinate_dofs[3], y1 = coordinate_dofs[4];
    const double x2 = coordinate_dofs[6], y2 = coordinate_dofs[7];
    const double area = 0.5 * std::abs((x1 - x0) * (y2 - y0) - (x2 - x0) * (y1 - y0));
    const double rho = c[0];
    const double factor = rho * area / 12.0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            A[i * 3 + j] += factor * (i == j ? 2.0 : 1.0);
        }
    }
}

void TestP1EdgeDamper2D3N(
    double* A, const double* /*w*/, const double* c,
    const double* coordinate_dofs, const int* entity_local_index,
    const std::uint8_t* /*quadrature_permutation*/, void* /*custom_data*/)
{
    static constexpr int edge_verts[3][2] = {{1, 2}, {0, 2}, {0, 1}};
    const int f = entity_local_index[0];
    const int a = edge_verts[f][0];
    const int b = edge_verts[f][1];
    const double dx = coordinate_dofs[3 * b + 0] - coordinate_dofs[3 * a + 0];
    const double dy = coordinate_dofs[3 * b + 1] - coordinate_dofs[3 * a + 1];
    const double len = std::sqrt(dx * dx + dy * dy);
    const double damp = c[0];
    A[a * 3 + a] += damp * len / 3.0;
    A[a * 3 + b] += damp * len / 6.0;
    A[b * 3 + a] += damp * len / 6.0;
    A[b * 3 + b] += damp * len / 3.0;
}

} // anonymous namespace

KRATOS_TEST_CASE_IN_SUITE(SandboxElement_MassDampingLumpedAndDerivatives, KratosSandboxFastSuite)
{
    Model model;
    auto& r_mp = model.CreateModelPart("DynamicPart", 2);
    r_mp.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_mp.AddNodalSolutionStepVariable(VELOCITY);
    r_mp.AddNodalSolutionStepVariable(ACCELERATION);

    auto n1 = r_mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto n2 = r_mp.CreateNewNode(2, 2.0, 0.0, 0.0);
    auto n3 = r_mp.CreateNewNode(3, 0.0, 1.0, 0.0); // area = 1.0
    for (auto p_n : {n1, n2, n3}) {
        p_n->AddDof(DISPLACEMENT_X);
    }
    n1->FastGetSolutionStepValue(DISPLACEMENT_X) = 0.1;
    n2->FastGetSolutionStepValue(DISPLACEMENT_X) = 0.2;
    n3->FastGetSolutionStepValue(DISPLACEMENT_X) = 0.3;
    n1->FastGetSolutionStepValue(VELOCITY_X) = 1.0;
    n2->FastGetSolutionStepValue(VELOCITY_X) = 2.0;
    n3->FastGetSolutionStepValue(VELOCITY_X) = 3.0;
    n1->FastGetSolutionStepValue(ACCELERATION_X) = -1.5;
    n2->FastGetSolutionStepValue(ACCELERATION_X) = 0.5;
    n3->FastGetSolutionStepValue(ACCELERATION_X) = 2.5;

    auto p_bundle = std::make_shared<SandboxKernelBundle>();
    p_bundle->key = "cpp_test_mass_damping_2d3n";
    p_bundle->geometry_name = "Triangle2D3";
    p_bundle->num_nodes = 3;
    p_bundle->num_dofs = 3;
    p_bundle->dof_vars = {&DISPLACEMENT_X};
    p_bundle->dof_first_deriv_vars = {&VELOCITY_X};
    p_bundle->dof_second_deriv_vars = {&ACCELERATION_X};
    p_bundle->geom_basix_to_kratos = {0, 1, 2};
    p_bundle->ufc_to_kratos_dof = {0, 1, 2};

    SandboxConstBinding rho_c;
    rho_c.source = SandboxConstSource::Properties;
    rho_c.value_type = SandboxConstValueType::Double;
    rho_c.p_double_var = &DENSITY;
    rho_c.var_name = "DENSITY";
    rho_c.c_offset = 0;
    rho_c.size = 1;

    p_bundle->cell_mass_fn = &TestP1ConsistentMass2D3N;
    p_bundle->cell_mass_inputs.num_c = 1;
    p_bundle->cell_mass_inputs.constants.push_back(rho_c);

    p_bundle->cell_damping_fn = &TestP1ConsistentMass2D3N;
    p_bundle->cell_damping_inputs.num_c = 1;
    p_bundle->cell_damping_inputs.constants.push_back(rho_c);

    SandboxFacetKernelPair fpair;
    fpair.subdomain_id = 1;
    fpair.damping_fn = &TestP1EdgeDamper2D3N;
    fpair.damping_inputs.num_c = 1;
    fpair.damping_inputs.constants.push_back(rho_c);
    p_bundle->facet_kernels[1] = fpair;

    const int kid = KernelRegistry::Instance().Register(p_bundle);
    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(DENSITY, 6.0);
    p_props->SetValue(SANDBOX_KERNEL_ID, kid);
    p_props->SetValue(SANDBOX_KERNEL_KEY, p_bundle->key);

    auto p_elem = r_mp.CreateNewElement("SandboxElement2D3N", 1, {1, 2, 3}, p_props);
    p_elem->Initialize(r_mp.GetProcessInfo());

    Matrix M, D;
    Vector M_lumped, v_vec, a_vec;
    p_elem->CalculateMassMatrix(M, r_mp.GetProcessInfo());
    p_elem->CalculateDampingMatrix(D, r_mp.GetProcessInfo());
    p_elem->CalculateLumpedMassVector(M_lumped, r_mp.GetProcessInfo());
    p_elem->GetFirstDerivativesVector(v_vec, 0);
    p_elem->GetSecondDerivativesVector(a_vec, 0);

    // rho=6, area=1 => rho*area/12 = 0.5 => diag=1.0, off-diag=0.5, lumped row-sum=2.0
    KRATOS_EXPECT_EQ(M.size1(), 3u);
    KRATOS_EXPECT_NEAR(M(0, 0), 1.0, 1e-12);
    KRATOS_EXPECT_NEAR(M(0, 1), 0.5, 1e-12);
    KRATOS_EXPECT_MATRIX_NEAR(M, D, 1e-12);
    for (std::size_t i = 0; i < 3; ++i) {
        KRATOS_EXPECT_NEAR(M_lumped[i], 2.0, 1e-12);
    }
    KRATOS_EXPECT_NEAR(v_vec[0], 1.0, 1e-12);
    KRATOS_EXPECT_NEAR(v_vec[1], 2.0, 1e-12);
    KRATOS_EXPECT_NEAR(v_vec[2], 3.0, 1e-12);
    KRATOS_EXPECT_NEAR(a_vec[0], -1.5, 1e-12);
    KRATOS_EXPECT_NEAR(a_vec[1], 0.5, 1e-12);
    KRATOS_EXPECT_NEAR(a_vec[2], 2.5, 1e-12);

    // Condition boundary damper on edge (n1, n2) -> local facet index 2, length = 2.0
    auto p_cond = r_mp.CreateNewCondition(
        "SandboxCondition2D2N", 1, std::vector<ModelPart::IndexType>{1, 2}, p_props);
    auto p_sc = Kratos::dynamic_pointer_cast<SandboxCondition>(p_cond);
    KRATOS_EXPECT_NE(p_sc, nullptr);
    p_sc->SetParentElement(p_elem, 2, 1);

    Matrix Mc, Dc;
    Vector vc, ac, uc;
    p_sc->CalculateMassMatrix(Mc, r_mp.GetProcessInfo());
    p_sc->CalculateDampingMatrix(Dc, r_mp.GetProcessInfo());
    p_sc->GetValuesVector(uc, 0);
    p_sc->GetFirstDerivativesVector(vc, 0);
    p_sc->GetSecondDerivativesVector(ac, 0);
    KRATOS_EXPECT_EQ(Mc.size1(), 0u); // No facet mass kernel -> (0, 0)
    KRATOS_EXPECT_EQ(Dc.size1(), 3u);
    KRATOS_EXPECT_NEAR(Dc(0, 0), 6.0 * 2.0 / 3.0, 1e-12);
    KRATOS_EXPECT_NEAR(Dc(0, 1), 6.0 * 2.0 / 6.0, 1e-12);
    KRATOS_EXPECT_NEAR(Dc(2, 2), 0.0, 1e-12);
    KRATOS_EXPECT_VECTOR_NEAR(vc, v_vec, 1e-12);
    KRATOS_EXPECT_VECTOR_NEAR(ac, a_vec, 1e-12);
    KRATOS_EXPECT_NEAR(uc[2], 0.3, 1e-12);
}

KRATOS_TEST_CASE_IN_SUITE(SandboxElement_PostprocessOnIntegrationPointsAndCalculate, KratosSandboxFastSuite)
{
    // Hand-written C kernels for 3 Gauss points (Triangle2D3 with GI_GAUSS_2):
    // - scalar pressure p(q) = 10.0 + q + w[0]
    // - 2D flux vector (2 comps -> zero-padded into array_1d<double, 3>): [1.0 + q, 2.0 + q]
    // - 3-comp Voigt vector: [100 + q, 200 + q, 50 + q]
    // - 2x2 tensor: [[1+q, 2+q], [3+q, 4+q]]
    // - elemental integral energy: 42.5 + 2.0 * w[0]
    auto pp_scalar_fn = [](double* A, const double* w, const double*, const double*,
                           const int*, const std::uint8_t*, void*) {
        for (int q = 0; q < 3; ++q) {
            A[q] = 10.0 + static_cast<double>(q) + w[0];
        }
    };
    auto pp_flux2d_fn = [](double* A, const double*, const double*, const double*,
                           const int*, const std::uint8_t*, void*) {
        for (int q = 0; q < 3; ++q) {
            A[2 * q + 0] = 1.0 + static_cast<double>(q);
            A[2 * q + 1] = 2.0 + static_cast<double>(q);
        }
    };
    auto pp_voigt_fn = [](double* A, const double*, const double*, const double*,
                          const int*, const std::uint8_t*, void*) {
        for (int q = 0; q < 3; ++q) {
            A[3 * q + 0] = 100.0 + static_cast<double>(q);
            A[3 * q + 1] = 200.0 + static_cast<double>(q);
            A[3 * q + 2] = 50.0 + static_cast<double>(q);
        }
    };
    auto pp_tensor_fn = [](double* A, const double*, const double*, const double*,
                           const int*, const std::uint8_t*, void*) {
        for (int q = 0; q < 3; ++q) {
            A[4 * q + 0] = 1.0 + q;
            A[4 * q + 1] = 2.0 + q;
            A[4 * q + 2] = 3.0 + q;
            A[4 * q + 3] = 4.0 + q;
        }
    };
    auto pp_integral_fn = [](double* A, const double* w, const double*, const double*,
                             const int*, const std::uint8_t*, void*) {
        A[0] = 42.5 + 2.0 * w[0];
    };

    auto p_bundle = std::make_shared<SandboxKernelBundle>();
    p_bundle->key = "cpp_test_postprocess_2d3n_g2";
    p_bundle->geometry_name = "Triangle2D3";
    p_bundle->num_nodes = 3;
    p_bundle->num_dofs = 3;
    p_bundle->integration_method = static_cast<int>(GeometryData::IntegrationMethod::GI_GAUSS_2);
    p_bundle->dof_vars = {&TEMPERATURE};
    p_bundle->geom_basix_to_kratos = {0, 1, 2};
    p_bundle->ufc_to_kratos_dof = {0, 1, 2};

    SandboxKernelInputSpec in_spec;
    in_spec.num_w = 3;
    SandboxCoeffBinding cb;
    cb.source = SandboxCoeffSource::NodalHistorical;
    cb.buffer_step = 0;
    cb.w_offset = 0;
    SandboxCoeffBlock blk;
    blk.scalar_vars = {&TEMPERATURE};
    blk.basix_to_kratos = {0, 1, 2};
    cb.blocks.push_back(blk);
    in_spec.coeffs.push_back(cb);

    SandboxPostprocessEntry e_p;
    e_p.variable_name = PRESSURE.Name();
    e_p.kind = SandboxPostprocessKind::GaussPoints;
    e_p.num_points = 3;
    e_p.rows = 1;
    e_p.cols = 1;
    e_p.fn = +pp_scalar_fn;
    e_p.inputs = in_spec;
    p_bundle->postprocess_kernels[e_p.variable_name] = e_p;

    SandboxPostprocessEntry e_flux;
    e_flux.variable_name = VOLUME_ACCELERATION.Name();
    e_flux.kind = SandboxPostprocessKind::GaussPoints;
    e_flux.num_points = 3;
    e_flux.rows = 2;
    e_flux.cols = 1;
    e_flux.fn = +pp_flux2d_fn;
    e_flux.inputs = in_spec;
    p_bundle->postprocess_kernels[e_flux.variable_name] = e_flux;

    SandboxPostprocessEntry e_voigt;
    e_voigt.variable_name = CAUCHY_STRESS_VECTOR.Name();
    e_voigt.kind = SandboxPostprocessKind::GaussPoints;
    e_voigt.num_points = 3;
    e_voigt.rows = 3;
    e_voigt.cols = 1;
    e_voigt.fn = +pp_voigt_fn;
    e_voigt.inputs = in_spec;
    p_bundle->postprocess_kernels[e_voigt.variable_name] = e_voigt;

    SandboxPostprocessEntry e_tens;
    e_tens.variable_name = CAUCHY_STRESS_TENSOR.Name();
    e_tens.kind = SandboxPostprocessKind::GaussPoints;
    e_tens.num_points = 3;
    e_tens.rows = 2;
    e_tens.cols = 2;
    e_tens.fn = +pp_tensor_fn;
    e_tens.inputs = in_spec;
    p_bundle->postprocess_kernels[e_tens.variable_name] = e_tens;

    SandboxPostprocessEntry e_int;
    e_int.variable_name = ERROR_RATIO.Name();
    e_int.kind = SandboxPostprocessKind::ElementalIntegral;
    e_int.num_points = 1;
    e_int.rows = 1;
    e_int.cols = 1;
    e_int.fn = +pp_integral_fn;
    e_int.inputs = in_spec;
    p_bundle->postprocess_kernels[e_int.variable_name] = e_int;

    const int kid = KernelRegistry::Instance().Register(p_bundle);

    Model model;
    ModelPart& r_mp = model.CreateModelPart("PostprocessCppTest");
    r_mp.AddNodalSolutionStepVariable(TEMPERATURE);
    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(SANDBOX_KERNEL_ID, kid);
    p_props->SetValue(SANDBOX_KERNEL_KEY, p_bundle->key);

    auto p_n1 = r_mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto p_n2 = r_mp.CreateNewNode(2, 2.0, 0.0, 0.0);
    auto p_n3 = r_mp.CreateNewNode(3, 0.0, 3.0, 0.0);
    p_n1->FastGetSolutionStepValue(TEMPERATURE) = 5.0;
    p_n2->FastGetSolutionStepValue(TEMPERATURE) = 0.0;
    p_n3->FastGetSolutionStepValue(TEMPERATURE) = 0.0;

    auto p_elem = r_mp.CreateNewElement(
        "SandboxElement2D3N", 1, std::vector<ModelPart::IndexType>{1, 2, 3}, p_props);
    p_elem->Initialize(r_mp.GetProcessInfo());

    KRATOS_EXPECT_EQ(p_elem->GetIntegrationMethod(), GeometryData::IntegrationMethod::GI_GAUSS_2);

    std::vector<double> p_gp, w_gp;
    p_elem->CalculateOnIntegrationPoints(PRESSURE, p_gp, r_mp.GetProcessInfo());
    p_elem->CalculateOnIntegrationPoints(INTEGRATION_WEIGHT, w_gp, r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(p_gp.size(), 3u);
    KRATOS_EXPECT_NEAR(p_gp[0], 15.0, 1e-12);
    KRATOS_EXPECT_NEAR(p_gp[1], 16.0, 1e-12);
    KRATOS_EXPECT_NEAR(p_gp[2], 17.0, 1e-12);
    KRATOS_EXPECT_EQ(w_gp.size(), 3u);
    KRATOS_EXPECT_NEAR(w_gp[0] + w_gp[1] + w_gp[2], 3.0, 1e-12); // area = 0.5 * 2 * 3 = 3

    std::vector<array_1d<double, 3>> f_gp;
    p_elem->CalculateOnIntegrationPoints(VOLUME_ACCELERATION, f_gp, r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(f_gp.size(), 3u);
    KRATOS_EXPECT_NEAR(f_gp[2][0], 3.0, 1e-12);
    KRATOS_EXPECT_NEAR(f_gp[2][1], 4.0, 1e-12);
    KRATOS_EXPECT_NEAR(f_gp[2][2], 0.0, 1e-12); // zero-padded z

    std::vector<Vector> v_gp;
    p_elem->CalculateOnIntegrationPoints(CAUCHY_STRESS_VECTOR, v_gp, r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(v_gp.size(), 3u);
    KRATOS_EXPECT_EQ(v_gp[1].size(), 3u);
    KRATOS_EXPECT_NEAR(v_gp[1][0], 101.0, 1e-12);
    KRATOS_EXPECT_NEAR(v_gp[1][1], 201.0, 1e-12);
    KRATOS_EXPECT_NEAR(v_gp[1][2], 51.0, 1e-12);

    std::vector<Matrix> m_gp;
    p_elem->CalculateOnIntegrationPoints(CAUCHY_STRESS_TENSOR, m_gp, r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(m_gp.size(), 3u);
    KRATOS_EXPECT_NEAR(m_gp[2](0, 0), 3.0, 1e-12);
    KRATOS_EXPECT_NEAR(m_gp[2](0, 1), 4.0, 1e-12);
    KRATOS_EXPECT_NEAR(m_gp[2](1, 0), 5.0, 1e-12);
    KRATOS_EXPECT_NEAR(m_gp[2](1, 1), 6.0, 1e-12);

    // Unregistered variable returns empty output gracefully
    std::vector<double> empty_out;
    p_elem->CalculateOnIntegrationPoints(TEMPERATURE, empty_out, r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(empty_out.size(), 0u);

    // ElementalIntegral via Calculate() and GP-average fallback via Calculate()
    double err_int = 0.0;
    double p_avg = 0.0;
    p_elem->Calculate(ERROR_RATIO, err_int, r_mp.GetProcessInfo());
    p_elem->Calculate(PRESSURE, p_avg, r_mp.GetProcessInfo());
    KRATOS_EXPECT_NEAR(err_int, 52.5, 1e-12);
    KRATOS_EXPECT_NEAR(p_avg, 16.0, 1e-12);

    // GetSpecifications lists registered postprocess outputs
    const Parameters specs = p_elem->GetSpecifications();
    KRATOS_EXPECT_EQ(specs["output"]["gauss_point"].size(), 4u);
    KRATOS_EXPECT_EQ(specs["output"]["entity"].size(), 1u);
}

namespace {

class CppTestStatefulClLaw : public ConstitutiveLaw {
public:
    KRATOS_CLASS_POINTER_DEFINITION(CppTestStatefulClLaw);

    CppTestStatefulClLaw() = default;
    CppTestStatefulClLaw(const CppTestStatefulClLaw& rOther)
        : ConstitutiveLaw(rOther),
          mCommittedPeak(rOther.mCommittedPeak),
          mInitStepCount(rOther.mInitStepCount)
    {}

    ConstitutiveLaw::Pointer Clone() const override {
        return Kratos::make_shared<CppTestStatefulClLaw>(*this);
    }

    SizeType WorkingSpaceDimension() override { return 2; }
    SizeType GetStrainSize() const override { return 3; }

    bool RequiresInitializeMaterialResponse() override { return true; }
    bool RequiresFinalizeMaterialResponse() override { return true; }

    bool Has(const Variable<double>& rVar) override {
        return (rVar == ERROR_RATIO);
    }

    double& GetValue(const Variable<double>& rVar, double& rVal) override {
        if (rVar == ERROR_RATIO) {
            rVal = mCommittedPeak;
        }
        return rVal;
    }

    void InitializeMaterial(
        const Properties& /*rProps*/,
        const GeometryType& /*rGeom*/,
        const Vector& /*rN*/) override
    {
        mCommittedPeak = 0.0;
        mInitStepCount = 0;
    }

    void InitializeMaterialResponseCauchy(Parameters& /*rValues*/) override {
        ++mInitStepCount;
    }

    void CalculateMaterialResponseCauchy(Parameters& rValues) override {
        const auto& r_eps = rValues.GetStrainVector();
        const double eq = std::abs(r_eps[0]);
        const double peak = std::max(mCommittedPeak, eq);
        const double E_eff = 100.0 / (1.0 + peak);
        const auto& r_opts = rValues.GetOptions();
        if (r_opts.Is(COMPUTE_STRESS)) {
            auto& r_sig = rValues.GetStressVector();
            r_sig.resize(3, false);
            r_sig[0] = E_eff * r_eps[0];
            r_sig[1] = 0.0;
            r_sig[2] = 0.0;
        }
        if (r_opts.Is(COMPUTE_CONSTITUTIVE_TENSOR)) {
            auto& r_C = rValues.GetConstitutiveMatrix();
            r_C.resize(3, 3, false);
            noalias(r_C) = ZeroMatrix(3, 3);
            r_C(0, 0) = (eq > mCommittedPeak)
                            ? (100.0 / ((1.0 + peak) * (1.0 + peak)))
                            : E_eff;
        }
    }

    void FinalizeMaterialResponseCauchy(Parameters& rValues) override {
        const auto& r_eps = rValues.GetStrainVector();
        mCommittedPeak = std::max(mCommittedPeak, std::abs(r_eps[0]));
    }

    int GetInitStepCount() const { return mInitStepCount; }

private:
    double mCommittedPeak = 0.0;
    int mInitStepCount = 0;
};

extern "C" void TestClCallback2D3NResidual(
    double* A, const double* w, const double* /*c*/, const double* /*coords*/,
    const int* /*entity_local_index*/, const std::uint8_t* /*perm*/, void* custom_data)
{
    const auto* p_st = static_cast<const SandboxElementState*>(custom_data);
    if (!p_st || !p_st->eval_constitutive_law) {
        return;
    }
    const double eps[3] = {w[1] - w[0], 0.0, 0.0};
    double sig[3] = {0.0, 0.0, 0.0};
    p_st->eval_constitutive_law(
        p_st->constitutive_law_context, 0, 0, 3, eps, nullptr, 2, 1.0, 0, sig, nullptr);
    A[0] -= sig[0];
    A[1] += sig[0];
}

extern "C" void TestClCallback2D3NJacobian(
    double* A, const double* w, const double* /*c*/, const double* /*coords*/,
    const int* /*entity_local_index*/, const std::uint8_t* /*perm*/, void* custom_data)
{
    const auto* p_st = static_cast<const SandboxElementState*>(custom_data);
    if (!p_st || !p_st->eval_constitutive_law) {
        return;
    }
    const double eps[3] = {w[1] - w[0], 0.0, 0.0};
    double sig[3] = {0.0, 0.0, 0.0};
    double C[9] = {0.0};
    p_st->eval_constitutive_law(
        p_st->constitutive_law_context, 0, 0, 3, eps, nullptr, 2, 1.0, 1, sig, C);
    A[0 * 3 + 0] += C[0];
    A[0 * 3 + 1] -= C[0];
    A[1 * 3 + 0] -= C[0];
    A[1 * 3 + 1] += C[0];
}

} // anonymous namespace

KRATOS_TEST_CASE_IN_SUITE(SandboxElement_ConstitutiveLawCallbackAndHistoryCommit, KratosSandboxFastSuite)
{
    auto p_bundle = MakePoisson2D3NBundle("cpp_test_cl_callback_2d3n");
    p_bundle->num_gauss_points = 1;
    p_bundle->use_constitutive_law = true;
    p_bundle->cell_residual_fn = &TestClCallback2D3NResidual;
    p_bundle->cell_jacobian_fn = &TestClCallback2D3NJacobian;
    p_bundle->cell_residual_inputs.constants.clear();
    p_bundle->cell_residual_inputs.num_c = 0;
    p_bundle->cell_jacobian_inputs = p_bundle->cell_residual_inputs;
    const int kid = KernelRegistry::Instance().Register(p_bundle);

    Model model;
    auto& r_mp = model.CreateModelPart("ClCallbackTest", 2);
    r_mp.AddNodalSolutionStepVariable(TEMPERATURE);
    auto n1 = r_mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto n2 = r_mp.CreateNewNode(2, 1.0, 0.0, 0.0);
    auto n3 = r_mp.CreateNewNode(3, 0.0, 1.0, 0.0);
    n1->AddDof(TEMPERATURE);
    n2->AddDof(TEMPERATURE);
    n3->AddDof(TEMPERATURE);

    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(SANDBOX_KERNEL_ID, kid);
    p_props->SetValue(SANDBOX_KERNEL_KEY, p_bundle->key);
    auto p_elem = r_mp.CreateNewElement("SandboxElement2D3N", 1, {1, 2, 3}, p_props);

    // Missing CONSTITUTIVE_LAW must fail Check()
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(p_elem->Check(r_mp.GetProcessInfo()), "CONSTITUTIVE_LAW");

    // Attach stateful ConstitutiveLaw and verify Check() + Initialize()
    p_props->SetValue(CONSTITUTIVE_LAW, Kratos::make_shared<CppTestStatefulClLaw>());
    KRATOS_EXPECT_EQ(p_elem->Check(r_mp.GetProcessInfo()), 0);
    p_elem->Initialize(r_mp.GetProcessInfo());

    // Step 1: strain = 1.0 -> E_eff = 100/(1+1) = 50, tangent = 100/4 = 25
    n1->FastGetSolutionStepValue(TEMPERATURE) = 0.0;
    n2->FastGetSolutionStepValue(TEMPERATURE) = 1.0;
    p_elem->InitializeSolutionStep(r_mp.GetProcessInfo());
    Matrix lhs;
    Vector rhs;
    p_elem->CalculateLocalSystem(lhs, rhs, r_mp.GetProcessInfo());
    KRATOS_EXPECT_NEAR(rhs[1], -50.0, 1e-12);
    KRATOS_EXPECT_NEAR(lhs(1, 1), 25.0, 1e-12);

    // Not yet committed -> ERROR_RATIO still 0.0
    std::vector<double> peaks;
    p_elem->CalculateOnIntegrationPoints(ERROR_RATIO, peaks, r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(peaks.size(), 1u);
    KRATOS_EXPECT_NEAR(peaks[0], 0.0, 1e-12);

    // FinalizeSolutionStep commits peak = 1.0
    p_elem->FinalizeSolutionStep(r_mp.GetProcessInfo());
    p_elem->CalculateOnIntegrationPoints(ERROR_RATIO, peaks, r_mp.GetProcessInfo());
    KRATOS_EXPECT_NEAR(peaks[0], 1.0, 1e-12);

    // Step 2: unload to strain = 0.5 (< committed peak 1.0) -> secant E_eff = 50, tangent = 50
    n2->FastGetSolutionStepValue(TEMPERATURE) = 0.5;
    p_elem->InitializeSolutionStep(r_mp.GetProcessInfo());
    p_elem->CalculateLocalSystem(lhs, rhs, r_mp.GetProcessInfo());
    KRATOS_EXPECT_NEAR(rhs[1], -25.0, 1e-12);
    KRATOS_EXPECT_NEAR(lhs(1, 1), 50.0, 1e-12);
    p_elem->FinalizeSolutionStep(r_mp.GetProcessInfo());
    p_elem->CalculateOnIntegrationPoints(ERROR_RATIO, peaks, r_mp.GetProcessInfo());
    KRATOS_EXPECT_NEAR(peaks[0], 1.0, 1e-12);

    std::vector<ConstitutiveLaw::Pointer> cls;
    p_elem->CalculateOnIntegrationPoints(CONSTITUTIVE_LAW, cls, r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(cls.size(), 1u);
    auto p_cl = std::dynamic_pointer_cast<CppTestStatefulClLaw>(cls[0]);
    KRATOS_EXPECT_NE(p_cl, nullptr);
    KRATOS_EXPECT_EQ(p_cl->GetInitStepCount(), 2);
}

namespace {

void TestAsymJacobian2D3N(
    double* A, const double* /*w*/, const double* /*c*/, const double* /*coords*/,
    const int*, const std::uint8_t*, void*)
{
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            A[3 * i + j] += static_cast<double>(i + 1) + 3.0 * static_cast<double>(j + 1);
        }
    }
}

void TestScalarParamSens2D3N(
    double* A, const double* w, const double* /*c*/, const double* /*coords*/,
    const int*, const std::uint8_t*, void*)
{
    // dF/dk = [2*w0, 3*w1, 4*w2]
    A[0] += 2.0 * w[0];
    A[1] += 3.0 * w[1];
    A[2] += 4.0 * w[2];
}

void TestShapeSens2D3N(
    double* A, const double* /*w*/, const double* /*c*/, const double* /*coords*/,
    const int*, const std::uint8_t*, void*)
{
    // 6 rows (node_a * 2 + d), 3 cols (dof j): A[r * 3 + j] = (r + 1) * 0.5 + j
    for (int r = 0; r < 6; ++r) {
        for (int j = 0; j < 3; ++j) {
            A[r * 3 + j] += 0.5 * static_cast<double>(r + 1) + static_cast<double>(j);
        }
    }
}

} // anonymous namespace

KRATOS_TEST_CASE_IN_SUITE(SandboxElement_AdjointTransposeAndSensitivityMatrix, KratosSandboxFastSuite)
{
    auto p_bundle = MakePoisson2D3NBundle("cpp_test_adjoint_sens_2d3n");
    p_bundle->cell_jacobian_fn = &TestAsymJacobian2D3N;
    p_bundle->cell_jacobian_inputs.constants.clear();
    p_bundle->cell_jacobian_inputs.num_c = 0;
    // Use non-trivial geom_basix_to_kratos = {0, 2, 1} to verify shape row permutation.
    p_bundle->geom_basix_to_kratos = {0, 2, 1};

    SandboxSensitivityEntry k_sens;
    k_sens.design_variable_name = CONDUCTIVITY.Name();
    k_sens.num_rows = 1;
    k_sens.num_cols = 3;
    k_sens.fn = &TestScalarParamSens2D3N;
    k_sens.inputs = p_bundle->cell_residual_inputs;
    k_sens.inputs.constants.clear();
    k_sens.inputs.num_c = 0;
    p_bundle->sensitivity_kernels[k_sens.design_variable_name] = k_sens;

    SandboxSensitivityEntry x_sens;
    x_sens.design_variable_name = SHAPE_SENSITIVITY.Name();
    x_sens.num_rows = 6;
    x_sens.num_cols = 3;
    x_sens.fn = &TestShapeSens2D3N;
    p_bundle->sensitivity_kernels[x_sens.design_variable_name] = x_sens;

    const int kid = KernelRegistry::Instance().Register(p_bundle);

    Model model;
    auto& r_mp = model.CreateModelPart("AdjointSensTest", 2);
    r_mp.AddNodalSolutionStepVariable(TEMPERATURE);
    auto n1 = r_mp.CreateNewNode(1, 0.0, 0.0, 0.0);
    auto n2 = r_mp.CreateNewNode(2, 1.0, 0.0, 0.0);
    auto n3 = r_mp.CreateNewNode(3, 0.0, 1.0, 0.0);
    n1->AddDof(TEMPERATURE);
    n2->AddDof(TEMPERATURE);
    n3->AddDof(TEMPERATURE);
    n1->FastGetSolutionStepValue(TEMPERATURE) = 1.0;
    n2->FastGetSolutionStepValue(TEMPERATURE) = 2.0;
    n3->FastGetSolutionStepValue(TEMPERATURE) = 3.0;

    auto p_props = r_mp.CreateNewProperties(1);
    p_props->SetValue(SANDBOX_KERNEL_ID, kid);
    p_props->SetValue(SANDBOX_KERNEL_KEY, p_bundle->key);
    p_props->SetValue(CONDUCTIVITY, 1.0);
    p_props->SetValue(HEAT_FLUX, 0.0);
    auto p_elem = r_mp.CreateNewElement("SandboxElement2D3N", 1, {1, 2, 3}, p_props);

    KRATOS_EXPECT_EQ(p_elem->Check(r_mp.GetProcessInfo()), 0);

    Matrix K, dLHS;
    p_elem->CalculateLeftHandSide(K, r_mp.GetProcessInfo());
    p_elem->CalculateFirstDerivativesLHS(dLHS, r_mp.GetProcessInfo());
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            KRATOS_EXPECT_NEAR(K(i, j), static_cast<double>(i + 1) + 3.0 * static_cast<double>(j + 1), 1e-12);
            KRATOS_EXPECT_NEAR(dLHS(i, j), -K(j, i), 1e-12);
        }
    }

    // Verify assemble_transposed_lhs flag flips CalculateLeftHandSide while preserving CalculateFirstDerivativesLHS.
    p_bundle->assemble_transposed_lhs = true;
    Matrix K_tr, dLHS_tr;
    p_elem->CalculateLeftHandSide(K_tr, r_mp.GetProcessInfo());
    p_elem->CalculateFirstDerivativesLHS(dLHS_tr, r_mp.GetProcessInfo());
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            KRATOS_EXPECT_NEAR(K_tr(i, j), K(j, i), 1e-12);
            KRATOS_EXPECT_NEAR(dLHS_tr(i, j), -K(j, i), 1e-12);
        }
    }
    p_bundle->assemble_transposed_lhs = false;

    // Scalar parameter sensitivity: -(dF/dk)^T
    Matrix S_k;
    p_elem->CalculateSensitivityMatrix(CONDUCTIVITY, S_k, r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(S_k.size1(), 1u);
    KRATOS_EXPECT_EQ(S_k.size2(), 3u);
    KRATOS_EXPECT_NEAR(S_k(0, 0), -2.0 * 1.0, 1e-12);
    KRATOS_EXPECT_NEAR(S_k(0, 1), -3.0 * 2.0, 1e-12);
    KRATOS_EXPECT_NEAR(S_k(0, 2), -4.0 * 3.0, 1e-12);

    // Shape sensitivity: verify row permutation via geom_basix_to_kratos = {0, 2, 1}
    Matrix S_x;
    p_elem->CalculateSensitivityMatrix(SHAPE_SENSITIVITY, S_x, r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(S_x.size1(), 6u);
    KRATOS_EXPECT_EQ(S_x.size2(), 3u);
    const std::size_t perm[3] = {0, 2, 1};
    for (std::size_t a_g = 0; a_g < 3; ++a_g) {
        for (std::size_t d = 0; d < 2; ++d) {
            const std::size_t u_row = a_g * 2 + d;
            const std::size_t k_row = perm[a_g] * 2 + d;
            for (std::size_t j = 0; j < 3; ++j) {
                const double expected = -(0.5 * static_cast<double>(u_row + 1) + static_cast<double>(j));
                KRATOS_EXPECT_NEAR(S_x(k_row, j), expected, 1e-12);
            }
        }
    }

    // Unregistered design variable returns empty matrix cleanly.
    Matrix S_missing;
    p_elem->CalculateSensitivityMatrix(YOUNG_MODULUS, S_missing, r_mp.GetProcessInfo());
    KRATOS_EXPECT_EQ(S_missing.size1(), 0u);
    KRATOS_EXPECT_EQ(S_missing.size2(), 0u);
}

namespace {

extern "C" void TestPoisson2D3NBatchResidual(
    std::size_t num_cells, double* A_batch, const double* w_batch,
    const double* c_batch, const double* coords_batch, void* custom_data)
{
    for (std::size_t e = 0; e < num_cells; ++e) {
        TestPoisson2D3NResidual(
            A_batch + e * 3,
            w_batch + e * 3,
            c_batch + e * 2,
            coords_batch + e * 9,
            nullptr, nullptr, custom_data);
    }
}

extern "C" void TestPoisson2D3NBatchJacobian(
    std::size_t num_cells, double* A_batch, const double* /*w_batch*/,
    const double* c_batch, const double* coords_batch, void* custom_data)
{
    for (std::size_t e = 0; e < num_cells; ++e) {
        TestPoisson2D3NJacobian(
            A_batch + e * 9,
            nullptr,
            c_batch + e * 1,
            coords_batch + e * 9,
            nullptr, nullptr, custom_data);
    }
}

} // anonymous namespace

KRATOS_TEST_CASE_IN_SUITE(SandboxBlockBuilderAndSolver_MatchesStandardBuilder, KratosSandboxFastSuite)
{
    using SparseSpaceType = UblasSpace<double, CompressedMatrix, Vector>;
    using LocalSpaceType = UblasSpace<double, Matrix, Vector>;
    using LinearSolverType = LinearSolver<SparseSpaceType, LocalSpaceType>;
    using SolverType = SkylineLUFactorizationSolver<SparseSpaceType, LocalSpaceType>;
    using SchemeType = ResidualBasedIncrementalUpdateStaticScheme<SparseSpaceType, LocalSpaceType>;
    using StdBuilderType = ResidualBasedBlockBuilderAndSolver<SparseSpaceType, LocalSpaceType, LinearSolverType>;
    using BatchBuilderType = SandboxBlockBuilderAndSolver<SparseSpaceType, LocalSpaceType, LinearSolverType>;

    auto p_bundle = MakePoisson2D3NBundle("cpp_test_batched_builder_2d3n");
    p_bundle->cell_batch_residual_fn = &TestPoisson2D3NBatchResidual;
    p_bundle->cell_batch_jacobian_fn = &TestPoisson2D3NBatchJacobian;
    const int kid = KernelRegistry::Instance().Register(p_bundle);

    auto build_grid = [&](Model& rModel, const std::string& rName) -> ModelPart& {
        auto& r_mp = rModel.CreateModelPart(rName, 2);
        r_mp.AddNodalSolutionStepVariable(TEMPERATURE);
        auto p_props = r_mp.CreateNewProperties(1);
        p_props->SetValue(SANDBOX_KERNEL_ID, kid);
        p_props->SetValue(SANDBOX_KERNEL_KEY, p_bundle->key);
        p_props->SetValue(CONDUCTIVITY, 1.5);
        p_props->SetValue(HEAT_FLUX, 4.0);

        const int nx = 4, ny = 4;
        std::vector<std::size_t> nids((nx + 1) * (ny + 1));
        std::size_t nid = 1;
        for (int iy = 0; iy <= ny; ++iy) {
            for (int ix = 0; ix <= nx; ++ix) {
                auto p_n = r_mp.CreateNewNode(nid, static_cast<double>(ix) / nx, static_cast<double>(iy) / ny, 0.0);
                p_n->AddDof(TEMPERATURE);
                p_n->FastGetSolutionStepValue(TEMPERATURE) = 0.0;
                if (ix == 0 || ix == nx || iy == 0 || iy == ny) {
                    p_n->Fix(TEMPERATURE);
                }
                nids[iy * (nx + 1) + ix] = nid++;
            }
        }
        std::size_t eid = 1;
        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                const auto n00 = nids[iy * (nx + 1) + ix];
                const auto n10 = nids[iy * (nx + 1) + (ix + 1)];
                const auto n11 = nids[(iy + 1) * (nx + 1) + (ix + 1)];
                const auto n01 = nids[(iy + 1) * (nx + 1) + ix];
                r_mp.CreateNewElement("SandboxElement2D3N", eid++, {n00, n10, n11}, p_props);
                r_mp.CreateNewElement("SandboxElement2D3N", eid++, {n00, n11, n01}, p_props);
            }
        }
        return r_mp;
    };

    Model m_std, m_batch;
    auto& r_mp_std = build_grid(m_std, "StdDomain");
    auto& r_mp_batch = build_grid(m_batch, "BatchDomain");

    auto p_scheme = Kratos::make_shared<SchemeType>();
    auto p_solver1 = Kratos::make_shared<SolverType>();
    auto p_solver2 = Kratos::make_shared<SolverType>();
    StdBuilderType std_builder(p_solver1);
    BatchBuilderType batch_builder(p_solver2, /*ChunkSize=*/8);

    std_builder.SetUpDofSet(p_scheme, r_mp_std);
    std_builder.SetUpSystem(r_mp_std);
    auto pA1 = Kratos::make_shared<CompressedMatrix>();
    auto pDx1 = Kratos::make_shared<Vector>();
    auto pb1 = Kratos::make_shared<Vector>();
    std_builder.ResizeAndInitializeVectors(p_scheme, pA1, pDx1, pb1, r_mp_std);
    std_builder.BuildAndSolve(p_scheme, r_mp_std, *pA1, *pDx1, *pb1);

    batch_builder.SetUpDofSet(p_scheme, r_mp_batch);
    batch_builder.SetUpSystem(r_mp_batch);
    auto pA2 = Kratos::make_shared<CompressedMatrix>();
    auto pDx2 = Kratos::make_shared<Vector>();
    auto pb2 = Kratos::make_shared<Vector>();
    batch_builder.ResizeAndInitializeVectors(p_scheme, pA2, pDx2, pb2, r_mp_batch);
    batch_builder.BuildAndSolve(p_scheme, r_mp_batch, *pA2, *pDx2, *pb2);

    KRATOS_EXPECT_EQ(batch_builder.GetLastBatchedElementsCount(), r_mp_batch.NumberOfElements());
    KRATOS_EXPECT_EQ(pDx1->size(), pDx2->size());
    for (std::size_t i = 0; i < pDx1->size(); ++i) {
        KRATOS_EXPECT_NEAR((*pDx1)[i], (*pDx2)[i], 1e-12);
    }
}

} // namespace Kratos::Testing
