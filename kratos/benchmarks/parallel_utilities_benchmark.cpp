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
#include <utility>
#include <numeric>
#include <iostream>
#include <unordered_map>

// External includes
#include <benchmark/benchmark.h>

// Project includes
#include "containers/model.h"
#include "geometries/quadrilateral_2d_4.h"
#include "includes/kratos_application.h"
#include "includes/ublas_interface.h"
#include "processes/structured_mesh_generator_process.h"
#include "utilities/atomic_utilities.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

namespace Kratos
{
// Template class for testing
template<std::size_t TSize>
class RHSElement {
public:
    explicit RHSElement(const double Val) : mRHSVal(Val) {}
    void CalculateRHS(std::vector<double>& rVector) {
        if (rVector.size() != TSize) { rVector.resize(TSize); }
        std::fill(rVector.begin(), rVector.end(), mRHSVal);
    }
    double GetAccumRHSValue() { return mAccumRHSValue; }
    void SetAccumRHSValue(double Value) { mAccumRHSValue = Value; }

private:
    double mRHSVal;
    double mAccumRHSValue = 0.0;
};

// Benchmark for power operation on a vector
static void BM_VectorPower(benchmark::State& state) {
    int nsize = state.range(0);
    std::vector<double> data_vector(nsize, 5.0);

    for (auto _ : state) {
        block_for_each(data_vector, [](double& item) {
            item = std::pow(item, 0.1);
        });
    }
}

// Benchmark for reduction
static void BM_VectorReduction(benchmark::State& state) {
    int nsize = state.range(0);
    std::vector<double> data_vector(nsize, 5.0);

    for (auto _ : state) {
        auto final_sum = BlockPartition<std::vector<double>::iterator>(
            data_vector.begin(), data_vector.end()
        ).for_each<SumReduction<double>>([](double& item) {
            return item;
        });

        benchmark::DoNotOptimize(final_sum); // <-- Fixes [[nodiscard]] warning
    }
}

// Benchmark for element-wise operations with thread-local storage
static void BM_ThreadLocalStorage(benchmark::State& state) {
    constexpr std::size_t vec_size = 6;
    std::size_t n_elems = state.range(0);

    using RHSElementType = RHSElement<vec_size>;

    std::vector<double> rhs_vals(n_elems);
    for (std::size_t i = 0; i < n_elems; ++i) {
        rhs_vals[i] = (i % 12) * 1.889;
    }

    std::vector<RHSElementType> elements;
    for (std::size_t i = 0; i < rhs_vals.size(); ++i) {
        elements.push_back(RHSElementType(rhs_vals[i]));
    }

    auto tls_lambda_manual_reduction = [](RHSElementType& rElem, std::vector<double>& rTLS)
    {
        rElem.CalculateRHS(rTLS);
        double rhs_sum = std::accumulate(rTLS.begin(), rTLS.end(), 0.0);
        rElem.SetAccumRHSValue(rhs_sum);
    };

    for (auto _ : state) {
        BlockPartition<std::vector<RHSElementType>::iterator>(
            elements.begin(), elements.end()
        ).for_each(std::vector<double>(), tls_lambda_manual_reduction);

        const double sum_elem_rhs_vals = std::accumulate(
            elements.begin(), elements.end(), 0.0,
            [](double acc, RHSElementType& rElem) {
                return acc + rElem.GetAccumRHSValue();
            }
        );

        benchmark::DoNotOptimize(sum_elem_rhs_vals);
    }
}

// The benchmarks below take the number of threads as last argument, and measure wall clock time.

// Set the number of threads of the benchmark, restoring the original value on destruction
class ScopedNumThreads
{
public:
    explicit ScopedNumThreads(const int NumThreads) : mOriginalNumThreads(ParallelUtilities::GetNumThreads())
    {
        ParallelUtilities::SetNumThreads(NumThreads);
    }

    ~ScopedNumThreads()
    {
        ParallelUtilities::SetNumThreads(mOriginalNumThreads);
    }

    ScopedNumThreads(const ScopedNumThreads&) = delete;
    ScopedNumThreads& operator=(const ScopedNumThreads&) = delete;

private:
    const int mOriginalNumThreads;
};

// Trivial body, dominated by the overhead of the parallel region for small sizes and by memory bandwidth for large ones
static void BM_BlockForEachTrivial(benchmark::State& state) {
    const ScopedNumThreads num_threads(state.range(1));
    std::vector<double> data_vector(state.range(0), 5.0);

    for (auto _ : state) {
        block_for_each(data_vector, [](double& rItem) {
            rItem += 1.0;
        });
        benchmark::ClobberMemory();
    }
    state.SetItemsProcessed(state.iterations() * state.range(0));
}

static void BM_SumReduction(benchmark::State& state) {
    const ScopedNumThreads num_threads(state.range(1));
    const std::vector<double> data_vector(state.range(0), 5.0);

    for (auto _ : state) {
        const double sum = block_for_each<SumReduction<double>>(data_vector, [](const double Item) {
            return Item;
        });
        benchmark::DoNotOptimize(sum);
    }
    state.SetItemsProcessed(state.iterations() * state.range(0));
}

static void BM_CombinedReduction(benchmark::State& state) {
    using ReductionType = CombinedReduction<SumReduction<double>, MinReduction<double>, MaxReduction<double>>;

    const ScopedNumThreads num_threads(state.range(1));
    const std::vector<double> data_vector(state.range(0), 5.0);

    for (auto _ : state) {
        const auto result = block_for_each<ReductionType>(data_vector, [](const double Item) {
            return std::make_tuple(Item, Item, Item);
        });
        benchmark::DoNotOptimize(result);
    }
    state.SetItemsProcessed(state.iterations() * state.range(0));
}

// Thread local storage of the size of a small elemental matrix
static void BM_MatrixThreadLocalStorage(benchmark::State& state) {
    constexpr std::size_t matrix_size = 6;

    const ScopedNumThreads num_threads(state.range(1));
    std::vector<double> data_vector(state.range(0), 5.0);

    for (auto _ : state) {
        block_for_each(data_vector, Matrix(matrix_size, matrix_size), [](double& rItem, Matrix& rTLS) {
            for (std::size_t i = 0; i < matrix_size; ++i) {
                for (std::size_t j = 0; j < matrix_size; ++j) {
                    rTLS(i, j) = rItem * (i + j);
                }
            }
            rItem = rTLS(1, 0);
        });
        benchmark::ClobberMemory();
    }
    state.SetItemsProcessed(state.iterations() * state.range(0));
}

// Every thread updates the same few entries, as in the assembly of shared degrees of freedom
static void BM_AtomicAddContention(benchmark::State& state) {
    constexpr std::size_t number_of_targets = 8;

    const ScopedNumThreads num_threads(state.range(1));
    std::vector<double> targets(number_of_targets, 0.0);

    for (auto _ : state) {
        IndexPartition<std::size_t>(state.range(0)).for_each([&targets](const std::size_t Index) {
            AtomicAdd(targets[Index % number_of_targets], 1.0);
        });
        benchmark::ClobberMemory();
    }
    state.SetItemsProcessed(state.iterations() * state.range(0));
}

static void BM_NestedLoop(benchmark::State& state) {
    constexpr std::size_t outer_size = 64;
    const std::size_t inner_size = state.range(0) / outer_size;

    const ScopedNumThreads num_threads(state.range(1));
    std::vector<double> data_vector(outer_size * inner_size, 5.0);

    for (auto _ : state) {
        IndexPartition<std::size_t>(outer_size).for_each([&data_vector, inner_size](const std::size_t Outer) {
            IndexPartition<std::size_t>(inner_size).for_each([&data_vector, inner_size, Outer](const std::size_t Inner) {
                data_vector[Outer * inner_size + Inner] += 1.0;
            });
        });
        benchmark::ClobberMemory();
    }
    state.SetItemsProcessed(state.iterations() * outer_size * inner_size);
}

// Update of the nodes of a structured mesh, as done by the time integration schemes
static void BM_NodalUpdate(benchmark::State& state) {
    KratosApplication application("KratosApplication");
    application.Register();

    const ScopedNumThreads num_threads(state.range(1));

    Model model;
    auto& r_model_part = model.CreateModelPart("Main", 2);
    r_model_part.AddNodalSolutionStepVariable(DISPLACEMENT);
    r_model_part.AddNodalSolutionStepVariable(VELOCITY);

    Quadrilateral2D4<Node> domain_geometry(
        Kratos::make_intrusive<Node>(1, 0.0, 0.0, 0.0),
        Kratos::make_intrusive<Node>(2, 0.0, 1.0, 0.0),
        Kratos::make_intrusive<Node>(3, 1.0, 1.0, 0.0),
        Kratos::make_intrusive<Node>(4, 1.0, 0.0, 0.0));
    Parameters mesher_parameters(R"({
        "element_name": "Element2D3N",
        "condition_name": "LineCondition",
        "create_skin_sub_model_part": false
    })");
    mesher_parameters.AddInt("number_of_divisions", state.range(0));
    StructuredMeshGeneratorProcess(domain_geometry, r_model_part, mesher_parameters).Execute();

    for (auto _ : state) {
        block_for_each(r_model_part.Nodes(), [](Node& rNode) {
            auto& r_displacement = rNode.FastGetSolutionStepValue(DISPLACEMENT);
            noalias(r_displacement) += 0.1 * rNode.FastGetSolutionStepValue(VELOCITY);
            noalias(rNode.Coordinates()) = rNode.GetInitialPosition().Coordinates() + r_displacement;
        });
        benchmark::ClobberMemory();
    }
    state.SetItemsProcessed(state.iterations() * r_model_part.NumberOfNodes());
}

// Run with 1, 2, 4 and all available threads
static std::vector<std::int64_t> ThreadCounts() {
    std::vector<std::int64_t> thread_counts{1, 2, 4};
    const int num_procs = ParallelUtilities::GetNumProcs();
    if (num_procs > 4) { thread_counts.push_back(num_procs); }
    return thread_counts;
}

// Register benchmarks and provide input size as a command-line option
BENCHMARK(BM_VectorPower)->Arg(1e3)->Arg(1e5)->Arg(1e6);
BENCHMARK(BM_VectorReduction)->Arg(1e3)->Arg(1e5)->Arg(1e6);
BENCHMARK(BM_ThreadLocalStorage)->Arg(1e3)->Arg(1e5)->Arg(1e6);

BENCHMARK(BM_BlockForEachTrivial)->ArgsProduct({{1000, 100000, 10000000}, ThreadCounts()})->ArgNames({"size", "threads"})->UseRealTime();
BENCHMARK(BM_SumReduction)->ArgsProduct({{1000, 100000, 10000000}, ThreadCounts()})->ArgNames({"size", "threads"})->UseRealTime();
BENCHMARK(BM_CombinedReduction)->ArgsProduct({{1000, 100000, 10000000}, ThreadCounts()})->ArgNames({"size", "threads"})->UseRealTime();
BENCHMARK(BM_MatrixThreadLocalStorage)->ArgsProduct({{1000, 100000}, ThreadCounts()})->ArgNames({"size", "threads"})->UseRealTime();
BENCHMARK(BM_AtomicAddContention)->ArgsProduct({{100000}, ThreadCounts()})->ArgNames({"size", "threads"})->UseRealTime();
BENCHMARK(BM_NestedLoop)->ArgsProduct({{100000}, ThreadCounts()})->ArgNames({"size", "threads"})->UseRealTime();
BENCHMARK(BM_NodalUpdate)->ArgsProduct({{300}, ThreadCounts()})->ArgNames({"divisions", "threads"})->UseRealTime();

}  // namespace Kratos

BENCHMARK_MAIN();