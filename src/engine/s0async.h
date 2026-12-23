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
// - Every method of StepRunner is called from one thread (the main thread).
// - The runner owns the Sim. While a step is in flight only that step touches it; idleSim() lends it in between.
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
// worker has started on the calling thread, so it ends even with every worker busy or the job dropped by clearQueued;
// poll() submits a dropped step again.
//
// Determinism: the result depends on the sequence of (tick, command) only, never on the pool's size or timing, as long
// as Sim::tick itself does not. Commands for one tick apply in the order submitted.

#include "jobsystem.h"

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <iterator>
#include <memory>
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

    bool busy() const { return st->phase.load(std::memory_order_acquire) != Idle; } // a step not yet collected

    // Starts a step of `ticks` ticks (0 or more), then a snapshot. Commands for later ticks are kept for later steps.
    // False while busy(): nothing is taken, cmds stays as it was.
    bool submit(int ticks, std::vector<Stamped>&& cmds = {}) {
        if (busy()) return false;
        for (Stamped& c : cmds) c.tick = std::max(c.tick, next);
        std::vector<Stamped>& q = st->pending;
        q.insert(q.end(), std::make_move_iterator(cmds.begin()), std::make_move_iterator(cmds.end()));
        cmds.clear();
        std::stable_sort(q.begin(), q.end(), [](const Stamped& a, const Stamped& b) { return a.tick < b.tick; });
        st->ticks = std::max(ticks, 0);
        st->back = back;
        next += (uint64_t)st->ticks;
        st->phase.store(Queued, std::memory_order_release);
        enqueue();
        return true;
    }

    // Collects a finished step without blocking. True: latest() is new.
    bool poll() {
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
        run(*st); // no-op unless no worker has started it
        SpinWaitBackoff([this] { return st->phase.load(std::memory_order_acquire) == Done; });
        poll();
    }

    const Snapshot* latest() const { return published >= 1 ? &st->buf[front] : nullptr; }
    const Snapshot* previous() const { return published >= 2 ? &st->buf[prev] : nullptr; }
    uint64_t latestTick() const { return published >= 1 ? st->bufTick[front] : 0; } // ticks done when latest() was taken
    uint64_t nextTick() const { return next; } // the first tick the next submit runs
    Sim* idleSim() { return busy() ? nullptr : st->sim.get(); } // wait() first

private:
    enum Phase : int { Idle, Queued, Running, Done };
    // All the job reads or writes, shared with it so that it outlives the runner.
    struct State {
        JobSystem* js = nullptr;
        std::unique_ptr<Sim> sim;
        std::atomic<int> phase{ Idle };
        std::atomic<bool> abandoned{ false };
        // the main thread's while Idle, the step's from Queued to Done
        std::vector<Stamped> pending; // sorted by tick
        Snapshot buf[3];
        uint64_t bufTick[3] = { 0, 0, 0 };
        uint64_t tick = 0; // ticks done
        int ticks = 0, back = 2;
    };

    static void run(State& s) {
        int expected = Queued; // one caller wins: the job, a job submitted again, or wait()
        if (!s.phase.compare_exchange_strong(expected, Running, std::memory_order_acq_rel)) return;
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

    void enqueue() {
        auto token = std::make_shared<char>(); // lives as long as the queued or running job
        job = token;
        st->js->submit(0.0f, [s = st, token] { run(*s); }, true, JobTag::Fluid);
    }

    std::shared_ptr<State> st;
    std::weak_ptr<char> job;
    uint64_t next = 0, published = 0;
    int front = 0, prev = 1, back = 2;
};

} // namespace s0async

#endif
