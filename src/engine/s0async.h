#ifndef S0ASYNC_H
#define S0ASYNC_H

// S0 off the main thread (#4176), slice 1: the step runner. ONE background job on the shared pool (no thread of its
// own, decisions.md) owns a simulation; the main thread hands it the next step and reads finished snapshots. Templated on
// the simulation, so the window and the spot plug in later.
//
// Sim provides
//   Command                             what the main thread asks for (copyable or movable)
//   Snapshot                            what it reads (default constructible)
//   void apply(const Command&)          before the tick the command is stamped with
//   void tick(JobSystem&)               one step; may use ParallelParts
//   void snapshot(Snapshot&)            fills EVERY field: the buffer is reused and holds an older step's contents
//
// Threading contract
// - Every method of StepRunner is called from one thread (the main thread): the one that made it (debug assert).
// - The runner owns the Sim. While a step is in flight only that step touches it; withIdleSim() lends it in between, for
//   one call: do not keep the reference, and do not submit() inside it (debug assert).
// - latest() and previous() are never written while the caller can see them. They stay valid and unchanged until the
//   next poll() that returns true or the next wait() that ends a step: only those two swap buffers.
// - The Sim owns by shared_ptr all it reads: destroying the runner does not wait for the step in flight, which stops
//   after its current tick. The Sim is destroyed by whoever lets go last (the main thread, a worker, or
//   JobSystem::clearQueued under its lock), so its destructor must not touch raylib/GL or the job pool.
// - The JobSystem outlives the runner.
// - Sim code must not throw and must not call back into its runner.
//
// The job pool. The step is a background job of priority 0: it keeps no loading screen waiting and goes ahead of queued
// ring builds, but cannot start before a worker is free. A tick that fans out with ParallelParts from inside it cannot
// deadlock (the caller runs every part nobody else picks up) and its helpers are background too. wait() runs a step no
// worker has started on the calling thread (marked background for that scope), so it ends even with every worker busy or
// the job dropped by clearQueued; poll() submits a dropped step again. At most one job of a runner waits in the queue: a
// job not yet started picks up whatever step is queued when it does.
//
// Determinism: the result depends on the sequence of (tick, command) only, never on the pool's size or timing, as long
// as Sim::tick itself does not. Commands for one tick apply in the order submitted.

#include "jobsystem.h"

#include <algorithm>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <iterator>
#include <memory>
#include <thread>
#include <utility>
#include <vector>

namespace s0async {

template <class Sim> class StepRunner {
public:
    using Command = typename Sim::Command;
    using Snapshot = typename Sim::Snapshot;
    struct Stamped {
        uint64_t tick; // applies before this tick; one already submitted: before the next one submitted
        Command cmd;
    };

    StepRunner(JobSystem& js, std::unique_ptr<Sim> sim) : st(std::make_shared<State>()) {
        st->js = &js;
        st->sim = std::move(sim);
    }
    ~StepRunner() { st->abandoned.store(true); }
    StepRunner(const StepRunner&) = delete;
    StepRunner& operator=(const StepRunner&) = delete;

    bool busy() const { // a step not yet collected
        assertOwner();
        return st->phase.load(std::memory_order_acquire) != Idle;
    }
    uint64_t behind() const { // submit() calls refused because the step before was not collected
        assertOwner();
        return refusals;
    }

    // Starts a step of `ticks` ticks (0 or more), then a snapshot. Commands for later ticks are kept for later steps.
    // False while busy(): nothing is taken, cmds stays as it was.
    bool submit(int ticks, std::vector<Stamped>&& cmds = {}) {
        assert(!lent && "submit() inside withIdleSim()");
        if (busy()) {
            ++refusals;
            return false;
        }
        for (Stamped& c : cmds) c.tick = std::max(c.tick, next);
        std::vector<Stamped>& q = st->pending;
        q.insert(q.end(), std::make_move_iterator(cmds.begin()), std::make_move_iterator(cmds.end()));
        cmds.clear();
        std::stable_sort(q.begin(), q.end(), [](const Stamped& a, const Stamped& b) { return a.tick < b.tick; });
        st->ticks = std::max(ticks, 0);
        st->back = back;
        next += (uint64_t)st->ticks;
        st->phase.store(Queued); // seq_cst, as are jobQueued and the job's claim: enqueue() reads jobQueued after it
        enqueue();
        return true;
    }

    // Collects a finished step without blocking. True: latest() is new.
    bool poll() {
        assertOwner();
        const int p = st->phase.load(std::memory_order_acquire);
        if (p == Queued && job.expired()) enqueue(); // clearQueued dropped it unrun
        if (p != Done) return false;
        const int old = prev;
        prev = front;
        front = back;
        back = old;
        ++published;
        st->phase.store(Idle, std::memory_order_relaxed);
        return true;
    }

    // Blocks until the step in flight, if any, is collected (a save, a test in lockstep).
    void wait() {
        if (!busy()) return;
        {
            JobSystem::BackgroundScope background; // as on a worker: foregroundIdle() is not held by the step's helpers
            run(*st);                              // no-op unless no worker has started it
        }
        SpinWaitBackoff([this] { return st->phase.load(std::memory_order_acquire) == Done; });
        poll();
    }

    const Snapshot* latest() const {
        assertOwner();
        return published >= 1 ? &st->buf[front] : nullptr;
    }
    const Snapshot* previous() const {
        assertOwner();
        return published >= 2 ? &st->buf[prev] : nullptr;
    }
    uint64_t latestTick() const { // ticks done when latest() was taken
        assertOwner();
        return published >= 1 ? st->bufTick[front] : 0;
    }
    uint64_t nextTick() const { // the first tick the next submit runs
        assertOwner();
        return next;
    }
    // Calls fn(Sim&) if no step is in flight or uncollected (wait() first). False: not called.
    template <class Fn> bool withIdleSim(Fn&& fn) {
        if (busy()) return false;
        ++lent;
        fn(*st->sim);
        --lent;
        return true;
    }

private:
    enum Phase : int { Idle, Queued, Running, Done };
    // All the job reads or writes, shared with it so that it outlives the runner.
    struct State {
        JobSystem* js = nullptr;
        std::unique_ptr<Sim> sim;
        std::atomic<int> phase{ Idle };
        std::atomic<bool> abandoned{ false };
        std::atomic<bool> jobQueued{ false }; // a submitted job has not started (if it is also not dropped)
        // the main thread's while Idle, the step's from Queued to Done
        std::vector<Stamped> pending; // sorted by tick
        Snapshot buf[3];
        uint64_t bufTick[3] = { 0, 0, 0 };
        uint64_t tick = 0; // ticks done
        int ticks = 0, back = 2;
    };

    static void run(State& s) {
        int expected = Queued; // one caller wins: the job, a job submitted again, or wait()
        if (!s.phase.compare_exchange_strong(expected, Running)) return;
        for (int i = 0; i < s.ticks && !s.abandoned.load(); ++i, ++s.tick) {
            size_t n = 0;
            while (n < s.pending.size() && s.pending[n].tick <= s.tick) s.sim->apply(s.pending[n++].cmd);
            s.pending.erase(s.pending.begin(), s.pending.begin() + (std::ptrdiff_t)n);
            s.sim->tick(*s.js);
        }
        if (!s.abandoned.load()) {
            s.sim->snapshot(s.buf[s.back]);
            s.bufTick[s.back] = s.tick;
        }
        s.phase.store(Done, std::memory_order_release);
    }

    void assertOwner() const { assert(std::this_thread::get_id() == owner && "StepRunner is one thread's"); }

    void enqueue() {
        if (st->jobQueued.load() && !job.expired()) return; // the job still waiting runs this step
        st->jobQueued.store(true);
        auto token = std::make_shared<char>(); // lives as long as the queued or running job
        job = token;
        st->js->submit(0.0f, [s = st, token] {
            s->jobQueued.store(false); // before the claim: a later submit() queues its own
            run(*s);
        }, true, JobTag::Fluid);
    }

    std::shared_ptr<State> st;
    std::weak_ptr<char> job;
    uint64_t next = 0, published = 0, refusals = 0;
    const std::thread::id owner = std::this_thread::get_id();
    int lent = 0; // inside withIdleSim()
    int front = 0, prev = 1, back = 2;
};

} // namespace s0async

#endif
