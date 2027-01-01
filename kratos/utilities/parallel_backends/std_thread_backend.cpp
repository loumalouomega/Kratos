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

#ifdef KRATOS_SMP_CXX11

// System includes
#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>

// External includes

// Project includes
#include "utilities/parallel_backends/threaded_backend.h"

/// Shared memory parallelization with the threads of the standard library
namespace Kratos::Internals::ParallelBackend
{

namespace
{

/** Persistent pool with GetMaxThreads()-1 threads. The calling thread is the participant 0, worker i is the participant i+1.
 * The workers wait actively for a short time before sleeping, otherwise waking them up dominates the time of small loops.
 */
class ThreadPool
{
public:
    static ThreadPool& GetInstance()
    {
        static ThreadPool instance;
        return instance;
    }

    ~ThreadPool()
    {
        Resize(0);
    }

    ThreadPool(const ThreadPool&) = delete;
    ThreadPool& operator=(const ThreadPool&) = delete;

    void Run(
        const int NumParticipants,
        const ParticipantFunction Function)
    {
        const std::size_t num_workers = std::max(GetMaxThreads(), NumParticipants) - 1;
        if (mWorkers.size() != num_workers) {
            Resize(num_workers);
        }

        mpFunction = &Function;
        mNumPending.store(NumParticipants - 1, std::memory_order_relaxed);
        for (int i=0; i<NumParticipants-1; ++i) {
            mWorkers[i]->Signal.Notify();
        }

        Function(0);

        mFinished.Wait(mSpinCount);
    }

private:
    /// Event that can be waited by a single thread
    class Event
    {
    public:
        void Notify()
        {
            {
                const std::lock_guard<std::mutex> scope_lock(mMutex);
                mIsSet.store(true, std::memory_order_release);
            }
            mCondition.notify_one();
        }

        void Wait(const std::atomic<int>& rSpinCount)
        {
            for (int i=0; i<rSpinCount.load(std::memory_order_relaxed) && !mIsSet.load(std::memory_order_acquire); ++i) {
                std::this_thread::yield();
            }
            std::unique_lock<std::mutex> lock(mMutex);
            mCondition.wait(lock, [this]() {return mIsSet.load(std::memory_order_relaxed);});
            mIsSet.store(false, std::memory_order_relaxed);
        }

    private:
        std::mutex mMutex;
        std::condition_variable mCondition;
        std::atomic<bool> mIsSet{false};
    };

    /// Aligned to avoid false sharing between the workers
    struct alignas(64) Worker
    {
        Event Signal;
        bool Stop = false;
        std::thread Thread;
    };

    std::vector<std::unique_ptr<Worker>> mWorkers;
    const ParticipantFunction* mpFunction = nullptr;
    std::atomic<int> mNumPending{0};
    Event mFinished;
    std::atomic<int> mSpinCount{0};

    ThreadPool() = default;

    void Resize(const std::size_t NumWorkers)
    {
        for (std::size_t i=NumWorkers; i<mWorkers.size(); ++i) {
            mWorkers[i]->Stop = true;
            mWorkers[i]->Signal.Notify();
            mWorkers[i]->Thread.join();
        }
        if (NumWorkers < mWorkers.size()) {
            mWorkers.resize(NumWorkers);
        }

        // waiting actively is counterproductive if there are more threads than processors
        mSpinCount = NumWorkers < std::thread::hardware_concurrency() ? 2000 : 0;

        while (mWorkers.size() < NumWorkers) {
            auto p_worker = std::make_unique<Worker>();
            p_worker->Thread = std::thread(&ThreadPool::WorkerLoop, this, std::ref(*p_worker), static_cast<int>(mWorkers.size()) + 1);
            mWorkers.push_back(std::move(p_worker));
        }
    }

    void WorkerLoop(
        Worker& rWorker,
        const int Participant)
    {
        while (true) {
            rWorker.Signal.Wait(mSpinCount);
            if (rWorker.Stop) {
                return;
            }

            (*mpFunction)(Participant);

            if (mNumPending.fetch_sub(1, std::memory_order_acq_rel) == 1) {
                mFinished.Notify();
            }
        }
    }
};

} // anonymous namespace

int SetMaxThreads(const int NumThreads)
{
    // the pool is resized in the next loop
    return NumThreads;
}

void RunParticipants(
    const int NumParticipants,
    const ParticipantFunction Function)
{
    ThreadPool::GetInstance().Run(NumParticipants, Function);
}

} // namespace Kratos::Internals::ParallelBackend

#endif // KRATOS_SMP_CXX11
