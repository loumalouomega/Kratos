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
#include <algorithm>
#include <atomic>
#include <chrono>
#include <map>
#include <mutex>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

// External includes

// Project includes
#include "testing/testing.h"
#include "includes/lock_object.h"
#include "includes/ublas_interface.h"
#include "utilities/atomic_utilities.h"
#include "utilities/openmp_utils.h"
#include "utilities/parallel_utilities.h"
#include "utilities/reduction_utilities.h"

/* These tests define the behaviour that every shared memory parallelization backend has to satisfy,
 * see "utilities/parallel_backends/parallel_backend.h".
 * The order in which the items of different chunks are visited is deliberately not specified.
 */

namespace Kratos::Testing {

namespace {

/// Number of threads used in the tests, deliberately including more threads than items and an odd number
const std::vector<int> ThreadsToTest {1, 2, 4, 7};

/// Sets the number of threads and restores the original value afterwards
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

/// Thread local storage that checks how it is created and used. It can only be copy constructed
class CheckedStorage
{
public:
    struct Counters
    {
        std::atomic<int> Copies{0};
        std::atomic<int> Alive{0};
        std::atomic<int> Errors{0};
    };

    explicit CheckedStorage(Counters& rCounters) : mrCounters(rCounters) {}

    CheckedStorage(const CheckedStorage& rOther) : mrCounters(rOther.mrCounters), mIsPrototype(false)
    {
        // only the prototype can be copied
        if (!rOther.mIsPrototype) ++mrCounters.Errors;
        ++mrCounters.Copies;
        ++mrCounters.Alive;
    }

    CheckedStorage& operator=(const CheckedStorage&) = delete;

    ~CheckedStorage()
    {
        if (!mIsPrototype) --mrCounters.Alive;
    }

    void Use()
    {
        // never the prototype, never two threads at the same time, and always the same thread
        if (mIsPrototype || mInUse.exchange(true)) ++mrCounters.Errors;
        if (mNumUses++ == 0) mThreadId = std::this_thread::get_id();
        if (mThreadId != std::this_thread::get_id()) ++mrCounters.Errors;
        mInUse = false;
    }

private:
    Counters& mrCounters;
    bool mIsPrototype = true;
    std::atomic<bool> mInUse{false};
    std::size_t mNumUses = 0;
    std::thread::id mThreadId;
};

/// Stores the [begin, end) ranges that were reduced together
class RangesReduction
{
public:
    using value_type = std::size_t;
    using return_type = std::map<std::size_t, std::size_t>;

    return_type GetValue() const
    {
        return mRanges;
    }

    void LocalReduce(const std::size_t Index)
    {
        if (mRanges.empty()) {
            mRanges[Index] = Index + 1;
        } else if (mRanges.rbegin()->second == Index) {
            mRanges.rbegin()->second = Index + 1;
        } else {
            KRATOS_ERROR << "Items are not visited contiguously within a chunk" << std::endl;
        }
    }

    void ThreadSafeReduce(const RangesReduction& rOther)
    {
        KRATOS_CRITICAL_SECTION
        mRanges.insert(rOther.mRanges.begin(), rOther.mRanges.end());
    }

private:
    return_type mRanges;
};

/// Minimal user defined reducer, synchronized as many of the existing ones
class CountAndSumReduction
{
public:
    using return_type = std::pair<std::size_t, std::size_t>;

    return_type GetValue() const
    {
        return mValue;
    }

    void LocalReduce(const std::size_t Value)
    {
        ++mValue.first;
        mValue.second += Value;
    }

    void ThreadSafeReduce(CountAndSumReduction& rOther)
    {
        #pragma omp critical
        {
            mValue.first += rOther.mValue.first;
            mValue.second += rOther.mValue.second;
        }
    }

private:
    return_type mValue{0, 0};
};

int CountSubstring(const std::string& rString, const std::string& rSubString)
{
    int count = 0;
    for (auto pos = rString.find(rSubString); pos != std::string::npos; pos = rString.find(rSubString, pos + rSubString.size())) {
        ++count;
    }
    return count;
}

/// Returns the message of the Kratos::Exception thrown by the function
template<class TFunction>
std::string GetExceptionMessage(TFunction&& rFunction)
{
    try {
        rFunction();
    } catch (Exception& e) {
        return e.what();
    }
    return "No Kratos::Exception was thrown";
}

} // anonymous namespace

/***********************************************************************************/
/* Visiting of the items */
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(ParallelBackendEveryItemIsVisitedOnce, KratosCoreFastSuite)
{
    for (const int num_threads : ThreadsToTest) {
        const ScopedNumThreads scoped_num_threads(num_threads);

        for (const std::size_t size : {0, 1, 2, 3, 6, 7, 8, 1000}) {
            std::vector<int> visits(size, 0);
            const auto visit = [](int& rItem) {return ++rItem;};
            const auto visit_tls = [](int& rItem, int& rTLS) {return ++rItem;};
            const auto visit_index = [&visits](const std::size_t Index) {return ++visits[Index];};
            const auto visit_index_tls = [&visits](const std::size_t Index, int& rTLS) {return ++visits[Index];};

            block_for_each(visits, visit);
            KRATOS_EXPECT_EQ(static_cast<std::size_t>(std::count(visits.begin(), visits.end(), 1)), size);

            block_for_each(visits, 0, visit_tls);
            KRATOS_EXPECT_EQ(static_cast<std::size_t>(std::count(visits.begin(), visits.end(), 2)), size);

            KRATOS_EXPECT_EQ(block_for_each<SumReduction<std::size_t>>(visits, visit), 3 * size);
            KRATOS_EXPECT_EQ(block_for_each<SumReduction<std::size_t>>(visits, 0, visit_tls), 4 * size);

            IndexPartition<std::size_t>(size).for_each(visit_index);
            KRATOS_EXPECT_EQ(static_cast<std::size_t>(std::count(visits.begin(), visits.end(), 5)), size);

            IndexPartition<std::size_t>(size).for_each(0, visit_index_tls);
            KRATOS_EXPECT_EQ(static_cast<std::size_t>(std::count(visits.begin(), visits.end(), 6)), size);

            KRATOS_EXPECT_EQ(IndexPartition<std::size_t>(size).for_each<SumReduction<std::size_t>>(visit_index), 7 * size);
            KRATOS_EXPECT_EQ(IndexPartition<std::size_t>(size).for_each<SumReduction<std::size_t>>(0, visit_index_tls), 8 * size);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(ParallelBackendChunks, KratosCoreFastSuite)
{
    for (const int num_threads : ThreadsToTest) {
        const ScopedNumThreads scoped_num_threads(num_threads);

        for (const std::size_t size : {1, 3, 10, 1000}) {
            for (const int num_chunks : {1, 2, 5, 16}) {
                const auto ranges = IndexPartition<std::size_t>(size, num_chunks).for_each<RangesReduction>([](const std::size_t Index) {return Index;});

                // contiguous chunks, as many as requested, and covering all the items
                KRATOS_EXPECT_EQ(ranges.size(), std::min(size, static_cast<std::size_t>(num_chunks)));
                std::size_t begin = 0;
                for (const auto& r_range : ranges) {
                    KRATOS_EXPECT_EQ(r_range.first, begin);
                    begin = r_range.second;
                }
                KRATOS_EXPECT_EQ(begin, size);
            }

            // by default there are as many chunks as threads
            const auto default_ranges = IndexPartition<std::size_t>(size).for_each<RangesReduction>([](const std::size_t Index) {return Index;});
            KRATOS_EXPECT_EQ(default_ranges.size(), std::min(size, static_cast<std::size_t>(ParallelUtilities::GetNumThreads())));
        }
    }
}

/***********************************************************************************/
/* Reductions */
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(ParallelBackendReductions, KratosCoreFastSuite)
{
    const int size = 1000;
    std::vector<int> data(size);
    std::iota(data.begin(), data.end(), -400); // values from -400 to 599

    // the results with integers do not depend on the backend nor on the number of threads
    for (const int num_threads : ThreadsToTest) {
        const ScopedNumThreads scoped_num_threads(num_threads);
        const auto value = [](const int Item) {return Item;};

        KRATOS_EXPECT_EQ(block_for_each<SumReduction<int>>(data, value), 99500);
        KRATOS_EXPECT_EQ(block_for_each<SubReduction<int>>(data, value), -99500);
        KRATOS_EXPECT_EQ(block_for_each<MaxReduction<int>>(data, value), 599);
        KRATOS_EXPECT_EQ(block_for_each<MinReduction<int>>(data, value), -400);
        KRATOS_EXPECT_EQ(block_for_each<AbsMaxReduction<int>>(data, value), 599);
        KRATOS_EXPECT_EQ(block_for_each<AbsMinReduction<int>>(data, value), 0);

        auto accumulated = block_for_each<AccumReduction<int>>(data, value);
        std::sort(accumulated.begin(), accumulated.end());
        KRATOS_EXPECT_TRUE(accumulated == data);

        const auto filtered = block_for_each<FilteredAccumReduction<int>>(data, [](const int Item) {
            return std::make_pair(Item < 0, Item);
        });
        KRATOS_EXPECT_EQ(filtered.size(), 400u);

        using MapType = std::map<int, int>;
        const auto map = block_for_each<MapReduction<MapType>>(data, [](const int Item) {
            return MapType::value_type(Item, 2 * Item);
        });
        KRATOS_EXPECT_EQ(map.size(), static_cast<std::size_t>(size));
        KRATOS_EXPECT_EQ(map.at(-7), -14);

        const auto [sum, min, max] = block_for_each<CombinedReduction<SumReduction<int>, MinReduction<int>, MaxReduction<int>>>(data, [](const int Item) {
            return std::make_tuple(Item, Item, Item);
        });
        KRATOS_EXPECT_EQ(sum, 99500);
        KRATOS_EXPECT_EQ(min, -400);
        KRATOS_EXPECT_EQ(max, 599);

        // repeated, as a missing synchronization only fails sometimes
        for (int i = 0; i < 100; ++i) {
            const auto [count, user_sum] = IndexPartition<std::size_t>(size).for_each<CountAndSumReduction>([](const std::size_t Index) {return Index;});
            KRATOS_EXPECT_EQ(count, static_cast<std::size_t>(size));
            KRATOS_EXPECT_EQ(user_sum, 499500u);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(ParallelBackendReductionsEmptyRange, KratosCoreFastSuite)
{
    const ScopedNumThreads scoped_num_threads(4);
    const std::vector<int> empty;
    const auto fail = [](const int Item) {KRATOS_ERROR << "There are no items" << std::endl; return Item;};

    block_for_each(empty, [&fail](const int Item) {fail(Item);});
    KRATOS_EXPECT_EQ(block_for_each<SumReduction<int>>(empty, fail), 0);
    KRATOS_EXPECT_EQ(block_for_each<MaxReduction<int>>(empty, fail), std::numeric_limits<int>::lowest());
    KRATOS_EXPECT_TRUE(block_for_each<AccumReduction<int>>(empty, fail).empty());
}

KRATOS_TEST_CASE_IN_SUITE(ParallelBackendReductionsAreReproducible, KratosCoreFastSuite)
{
    const int size = 10000;
    std::vector<double> data(size);
    for (int i = 0; i < size; ++i) {
        data[i] = 1.0 / (i + 1.0);
    }
    const auto sum = [&data]() {
        return block_for_each<SumReduction<double>>(data, [](const double Item) {return Item;});
    };

    const double reference = std::accumulate(data.begin(), data.end(), 0.0);
    for (const int num_threads : ThreadsToTest) {
        const ScopedNumThreads scoped_num_threads(num_threads);

        const double first_sum = sum();
        KRATOS_EXPECT_RELATIVE_NEAR(first_sum, reference, 1e-12);
        for (int i = 0; i < 50; ++i) {
#ifdef KRATOS_SMP_OPENMP
            // the order in which the chunks are combined depends on the scheduling of the threads
            KRATOS_EXPECT_RELATIVE_NEAR(sum(), first_sum, 1e-12);
#else
            // the chunks are always combined in the same order
            KRATOS_EXPECT_EQ(sum(), first_sum);
#endif
        }
    }
}

/***********************************************************************************/
/* Thread local storage */
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(ParallelBackendThreadLocalStorage, KratosCoreFastSuite)
{
    for (const int num_threads : ThreadsToTest) {
        const ScopedNumThreads scoped_num_threads(num_threads);

        for (const std::size_t size : {1, 3, 1000}) {
            for (const int num_chunks : {1, 4, 16}) {
                CheckedStorage::Counters counters;
                const CheckedStorage prototype(counters);

                IndexPartition<std::size_t>(size, num_chunks).for_each(prototype, [](const std::size_t Index, CheckedStorage& rTLS) {
                    rTLS.Use();
                });
                const std::size_t sum = IndexPartition<std::size_t>(size, num_chunks).for_each<SumReduction<std::size_t>>(prototype, [](const std::size_t Index, CheckedStorage& rTLS) {
                    rTLS.Use();
                    return 1;
                });
                KRATOS_EXPECT_EQ(sum, size);

                // the storage is created at most once per thread and loop, and already destroyed
                KRATOS_EXPECT_GE(counters.Copies, 2);
                KRATOS_EXPECT_LE(counters.Copies, 2 * ParallelUtilities::GetNumThreads());
                KRATOS_EXPECT_EQ(counters.Alive, 0);
                KRATOS_EXPECT_EQ(counters.Errors, 0);
            }
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(ParallelBackendThreadLocalStorageWithMemory, KratosCoreFastSuite)
{
    const ScopedNumThreads scoped_num_threads(4);
    const std::size_t size = 1000;

    Matrix prototype_matrix(6, 6, 0.0);
    std::vector<double> results(size, 0.0);
    IndexPartition<std::size_t>(size).for_each(prototype_matrix, [&results](const std::size_t Index, Matrix& rTLS) {
        for (std::size_t i = 0; i < 6; ++i) {
            for (std::size_t j = 0; j < 6; ++j) {
                rTLS(i, j) = Index;
            }
        }
        results[Index] = sum(prod(rTLS, ScalarVector(6, 1.0)));
    });

    std::vector<double> prototype_vector(6, 0.0);
    const double total = IndexPartition<std::size_t>(size).for_each<SumReduction<double>>(prototype_vector, [](const std::size_t Index, std::vector<double>& rTLS) {
        std::fill(rTLS.begin(), rTLS.end(), Index);
        return std::accumulate(rTLS.begin(), rTLS.end(), 0.0);
    });

    for (std::size_t i = 0; i < size; ++i) {
        KRATOS_EXPECT_DOUBLE_EQ(results[i], 36.0 * i);
    }
    KRATOS_EXPECT_DOUBLE_EQ(total, 6.0 * 499500.0);

    // the prototypes are not modified
    KRATOS_EXPECT_DOUBLE_EQ(norm_frobenius(prototype_matrix), 0.0);
    KRATOS_EXPECT_DOUBLE_EQ(std::accumulate(prototype_vector.begin(), prototype_vector.end(), 0.0), 0.0);
}

/***********************************************************************************/
/* Exceptions */
/***********************************************************************************/

#ifndef KRATOS_NO_TRY_CATCH
KRATOS_TEST_CASE_IN_SUITE(ParallelBackendExceptions, KratosCoreFastSuite)
{
    for (const int num_threads : ThreadsToTest) {
        const ScopedNumThreads scoped_num_threads(num_threads);
        const int num_chunks = 4;
        const std::size_t size = 100;

        // a single item throws
        const std::string single_message = GetExceptionMessage([&]() {
            IndexPartition<std::size_t>(size, num_chunks).for_each([](const std::size_t Index) {
                KRATOS_ERROR_IF(Index == 60) << "item " << Index << std::endl;
            });
        });
        KRATOS_EXPECT_HAS_SUBSTRING(single_message, std::string("The following errors occured in a parallel region!\nThread #2 caught exception: Error: item 60"));
        KRATOS_EXPECT_EQ(CountSubstring(single_message, "Thread #"), 1);

        // all the chunks throw, the messages of all of them are collected
        const auto throw_error = [](const std::size_t Index) -> int {KRATOS_ERROR << "item " << Index << std::endl;};
        const auto throw_error_tls = [](const std::size_t Index, int& rTLS) -> int {KRATOS_ERROR << "item " << Index << std::endl;};
        const std::vector<std::string> messages {
            GetExceptionMessage([&]() {IndexPartition<std::size_t>(size, num_chunks).for_each(throw_error);}),
            GetExceptionMessage([&]() {IndexPartition<std::size_t>(size, num_chunks).for_each(0, throw_error_tls);}),
            GetExceptionMessage([&]() {std::ignore = IndexPartition<std::size_t>(size, num_chunks).for_each<SumReduction<int>>(throw_error);}),
            GetExceptionMessage([&]() {std::ignore = IndexPartition<std::size_t>(size, num_chunks).for_each<SumReduction<int>>(0, throw_error_tls);})
        };
        for (const auto& r_message : messages) {
            KRATOS_EXPECT_EQ(CountSubstring(r_message, "The following errors occured in a parallel region!"), 1);
            for (int i = 0; i < num_chunks; ++i) {
                const std::string expected_message = "Thread #" + std::to_string(i) + " caught exception: Error: item " + std::to_string(25 * i) + "\n";
                KRATOS_EXPECT_EQ(CountSubstring(r_message, expected_message), 1);
            }
        }

        // other exceptions are also translated to Kratos exceptions
        const std::string std_message = GetExceptionMessage([&]() {
            IndexPartition<std::size_t>(size, num_chunks).for_each([](const std::size_t Index) {
                throw std::runtime_error("standard error");
            });
        });
        KRATOS_EXPECT_EQ(CountSubstring(std_message, "caught exception: standard error"), 4);

        const std::string unknown_message = GetExceptionMessage([&]() {
            IndexPartition<std::size_t>(size, num_chunks).for_each([](const std::size_t Index) {
                throw 42;
            });
        });
        KRATOS_EXPECT_EQ(CountSubstring(unknown_message, "caught unknown exception:"), 4);

        // the exceptions of nested loops are propagated through both loops
        const std::string nested_message = GetExceptionMessage([&]() {
            IndexPartition<std::size_t>(size, num_chunks).for_each([&](const std::size_t Outer) {
                IndexPartition<std::size_t>(size, num_chunks).for_each([&](const std::size_t Inner) {
                    KRATOS_ERROR_IF(Outer == 99 && Inner == 0) << "nested error" << std::endl;
                });
            });
        });
        KRATOS_EXPECT_EQ(CountSubstring(nested_message, "nested error"), 1);
        KRATOS_EXPECT_EQ(CountSubstring(nested_message, "The following errors occured in a parallel region!"), 2);

        // everything works as usual after an exception
        KRATOS_EXPECT_EQ(IndexPartition<std::size_t>(size).for_each<SumReduction<std::size_t>>([](const std::size_t Index) {return Index;}), 4950u);
    }
}
#endif // KRATOS_NO_TRY_CATCH

/***********************************************************************************/
/* Number of threads */
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(ParallelBackendNumThreads, KratosCoreFastSuite)
{
    const int original_num_threads = ParallelUtilities::GetNumThreads();

    for (const int num_threads : ThreadsToTest) {
        const ScopedNumThreads scoped_num_threads(num_threads);
#if defined(KRATOS_SMP_NONE)
        KRATOS_EXPECT_EQ(ParallelUtilities::GetNumThreads(), 1);
#elif defined(KRATOS_SMP_KOKKOS)
        // cannot be larger than in the first parallel loop
        KRATOS_EXPECT_GE(ParallelUtilities::GetNumThreads(), 1);
        KRATOS_EXPECT_LE(ParallelUtilities::GetNumThreads(), num_threads);
#else
        KRATOS_EXPECT_EQ(ParallelUtilities::GetNumThreads(), num_threads);
#endif

        // also with more chunks than threads
        for (const int num_chunks : {num_threads, 50}) {
            std::mutex mutex;
            std::set<std::thread::id> thread_ids;
            IndexPartition<std::size_t>(1000, num_chunks).for_each([&](const std::size_t Index) {
                const std::lock_guard<std::mutex> scope_lock(mutex);
                thread_ids.insert(std::this_thread::get_id());
            });
            KRATOS_EXPECT_GE(thread_ids.size(), 1u);
            KRATOS_EXPECT_LE(thread_ids.size(), static_cast<std::size_t>(ParallelUtilities::GetNumThreads()));
        }
    }

    KRATOS_EXPECT_EXCEPTION_IS_THROWN(ParallelUtilities::SetNumThreads(0), "Attempting to set NumThreads to <= 0. This is not allowed");
    KRATOS_EXPECT_EXCEPTION_IS_THROWN(ParallelUtilities::SetNumThreads(-1), "Attempting to set NumThreads to <= 0. This is not allowed");
    KRATOS_EXPECT_EQ(ParallelUtilities::GetNumThreads(), original_num_threads);
}

#ifndef KRATOS_SMP_NONE
KRATOS_TEST_CASE_IN_SUITE(ParallelBackendChunksRunConcurrently, KratosCoreFastSuite)
{
    // decreasing and increasing the number of threads
    for (const int num_threads : {2, 3, 4, 3, 2, 3}) {
        if (num_threads > ParallelUtilities::GetNumProcs()) continue;

        const ScopedNumThreads scoped_num_threads(num_threads);
        const int num_chunks = ParallelUtilities::GetNumThreads();

        // Each chunk waits until all the other ones have also started. This is only possible if each one runs in a different thread
        std::atomic<int> num_started{0};
        std::atomic<int> num_timeouts{0};
        IndexPartition<int>(num_chunks).for_each([&](const int Index) {
            ++num_started;
            const auto start = std::chrono::steady_clock::now();
            while (num_started < num_chunks) {
                if (std::chrono::steady_clock::now() - start > std::chrono::seconds(10)) {
                    ++num_timeouts;
                    break;
                }
                std::this_thread::yield();
            }
        });
        KRATOS_EXPECT_EQ(num_timeouts, 0);
    }
}
#endif // KRATOS_SMP_NONE

/***********************************************************************************/
/* Nested loops */
/***********************************************************************************/

KRATOS_TEST_CASE_IN_SUITE(ParallelBackendNestedLoops, KratosCoreFastSuite)
{
    for (const int num_threads : ThreadsToTest) {
        const ScopedNumThreads scoped_num_threads(num_threads);
        const std::size_t size = 12;

        // two levels, with thread local storage in both of them
        std::vector<int> visits(size * size, 0);
        IndexPartition<std::size_t>(size).for_each(std::vector<int>(1), [&](const std::size_t i, std::vector<int>& rOuterTLS) {
            rOuterTLS[0] = i;
            const std::size_t sum = IndexPartition<std::size_t>(size).for_each<SumReduction<std::size_t>>(std::vector<int>(1), [&](const std::size_t j, std::vector<int>& rInnerTLS) {
                rInnerTLS[0] = j;
                ++visits[i * size + j];
                return rInnerTLS[0];
            });
            KRATOS_ERROR_IF_NOT(sum == 66) << "Wrong sum in the nested loop: " << sum << std::endl;
            KRATOS_ERROR_IF_NOT(static_cast<std::size_t>(rOuterTLS[0]) == i) << "The thread local storage of the outer loop was modified" << std::endl;
        });
        KRATOS_EXPECT_EQ(static_cast<std::size_t>(std::count(visits.begin(), visits.end(), 1)), visits.size());

        // three levels
        const std::size_t total = IndexPartition<std::size_t>(size).for_each<SumReduction<std::size_t>>([&](const std::size_t i) {
            return IndexPartition<std::size_t>(size).for_each<SumReduction<std::size_t>>([&](const std::size_t j) {
                return IndexPartition<std::size_t>(size).for_each<SumReduction<std::size_t>>([&](const std::size_t k) {
                    return i * j * k;
                });
            });
        });
        KRATOS_EXPECT_EQ(total, 66u * 66u * 66u);
    }
}

KRATOS_TEST_CASE_IN_SUITE(ParallelBackendLoopsFromUnrelatedThreads, KratosCoreFastSuite)
{
    const ScopedNumThreads scoped_num_threads(4);
    constexpr std::size_t size = 1000;

    // the threads are not created by the parallel utilities
    std::vector<std::size_t> num_correct(3, 0);
    std::vector<std::thread> threads;
    for (std::size_t i = 0; i < num_correct.size(); ++i) {
        threads.emplace_back([&num_correct, i]() {
            for (int j = 0; j < 200; ++j) {
                const std::size_t sum = IndexPartition<std::size_t>(size).for_each<SumReduction<std::size_t>>([](const std::size_t Index) {return Index;});
                if (sum == 499500) ++num_correct[i];
            }
        });
    }
    for (auto& r_thread : threads) {
        r_thread.join();
    }
    for (const std::size_t correct : num_correct) {
        KRATOS_EXPECT_EQ(correct, 200u);
    }
}

/***********************************************************************************/
/* Synchronization */
/***********************************************************************************/

// The legacy code that divides the work manually must not lose part of it if the backend is not OpenMP
KRATOS_TEST_CASE_IN_SUITE(ParallelBackendLegacyOpenMPRegions, KratosCoreFastSuite)
{
    for (const int num_threads : ThreadsToTest) {
        const ScopedNumThreads scoped_num_threads(num_threads);
        for (const int size : {0, 3, 100}) {
            OpenMPUtils::PartitionVector partition;
            OpenMPUtils::DivideInPartitions(size, ParallelUtilities::GetNumThreads(), partition);
            DenseVector<unsigned int> dense_partition;
            OpenMPUtils::CreatePartition(ParallelUtilities::GetNumThreads(), size, dense_partition);

            std::vector<int> visits(size, 0);
            #pragma omp parallel
            {
                const int k = OpenMPUtils::ThisThread();
                for (int i = partition[k]; i < partition[k+1]; ++i) ++visits[i];
                for (unsigned int i = dense_partition[k]; i < dense_partition[k+1]; ++i) ++visits[i];
            }
            KRATOS_EXPECT_EQ(std::count(visits.begin(), visits.end(), 2), size);

            #pragma omp parallel for
            for (int k = 0; k < ParallelUtilities::GetNumThreads(); ++k) {
                for (int i = partition[k]; i < partition[k+1]; ++i) ++visits[i];
            }
            KRATOS_EXPECT_EQ(std::count(visits.begin(), visits.end(), 3), size);
        }
    }
}

KRATOS_TEST_CASE_IN_SUITE(ParallelBackendLocks, KratosCoreFastSuite)
{
    const ScopedNumThreads scoped_num_threads(4);
    const std::size_t size = 20000;

    LockObject lock;
    std::size_t locked_sum = 0;
    std::size_t try_locked_sum = 0;
    std::size_t global_sum = 0;
    IndexPartition<std::size_t>(size).for_each([&](const std::size_t Index) {
        {
            const std::lock_guard<LockObject> scope_lock(lock);
            locked_sum += 1;
        }
        {
            while (!lock.try_lock()) {std::this_thread::yield();}
            try_locked_sum += 1;
            lock.unlock();
        }
        {
            KRATOS_CRITICAL_SECTION
            global_sum += 1;
        }
    });
    KRATOS_EXPECT_EQ(locked_sum, size);
    KRATOS_EXPECT_EQ(try_locked_sum, size);
    KRATOS_EXPECT_EQ(global_sum, size);
}

KRATOS_TEST_CASE_IN_SUITE(ParallelBackendAtomics, KratosCoreFastSuite)
{
    const ScopedNumThreads scoped_num_threads(4);
    const std::size_t size = 20000;

    int int_sum = 0;
    double double_sum = 0.0;
    double double_sub = 0.0;
    double double_product = 1.0;
    array_1d<double, 3> array_sum = ZeroVector(3);
    Vector vector_sum = ZeroVector(4);
    Matrix matrix_sum = ZeroMatrix(2, 2);

    const array_1d<double, 3> array_ones(3, 1.0);
    const Vector vector_ones = ScalarVector(4, 1.0);
    const Matrix matrix_ones = ScalarMatrix(2, 2, 1.0);

    IndexPartition<std::size_t>(size).for_each([&](const std::size_t Index) {
        AtomicAdd(int_sum, 1);
        AtomicAdd(double_sum, 1.0);
        AtomicSub(double_sub, 1.0);
        AtomicMult(double_product, Index % 2 == 0 ? 2.0 : 0.5);
        AtomicAdd(array_sum, array_ones);
        AtomicAddVector(vector_sum, vector_ones);
        AtomicAddMatrix(matrix_sum, matrix_ones);
    });

    KRATOS_EXPECT_EQ(int_sum, static_cast<int>(size));
    KRATOS_EXPECT_EQ(double_sum, static_cast<double>(size));
    KRATOS_EXPECT_EQ(double_sub, -static_cast<double>(size));
    KRATOS_EXPECT_EQ(double_product, 1.0);
    KRATOS_EXPECT_VECTOR_EQ(array_sum, (size * array_ones));
    KRATOS_EXPECT_VECTOR_EQ(vector_sum, (size * vector_ones));
    KRATOS_EXPECT_MATRIX_EQ(matrix_sum, (size * matrix_ones));
}

} // namespace Kratos::Testing
