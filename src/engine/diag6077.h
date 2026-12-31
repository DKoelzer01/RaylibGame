// Temporary (#6077, diag branch only): where one S0 water tick's time goes. Thread-local: the tick thread's figures are
// its own, whatever a window build does on other threads meanwhile.
#pragma once
#include <atomic>
#include <chrono>
#include <ctime>
#ifdef __linux__
#include <sys/resource.h>
#endif

namespace d6077 {

struct Tick {
    // Site::update
    double reqMs = 0, trySwapMs = 0, carryMs = 0, swapEvalMs = 0;
    // Hybrid::tick
    double gridMs = 0, headsMs = 0, boxMs = 0, evalMs = 0, probeMs = 0, rebuildMs = 0, ledgerMs = 0, joinMs = 0, lagMs = 0;
    double boxI[8] = {}; // per box, over the substeps (a ninth and on: into the last)
    int substeps = 0, boxes = 0, built = 0, kept = 0, carried = 0, carriedWhole = 0;
    long long cells = 0;
    // boxes made (by a rebuild or a carry)
    double boxCellsMs = 0, adoptMs = 0, addBoxMs = 0;
    long long newCells = 0;
    // Site::tick
    double srcMs = 0, hybridMs = 0, storeMs = 0, encloseMs = 0, tailMs = 0;
};
inline thread_local Tick tick;
inline std::atomic<int> builds{ 0 }, pulls{ 0 }; // window builds, and their sampling threads, running now

inline double Now() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
// adds the scope's wall ms
struct Add {
    double& to;
    double from = Now();
    explicit Add(double& t) : to(t) {}
    ~Add() { to += Now() - from; }
};
struct Count {
    std::atomic<int>& n;
    explicit Count(std::atomic<int>& a) : n(a) { ++n; }
    ~Count() { --n; }
};
// this thread's CPU ms, minor page faults, involuntary context switches
struct Use { double cpu = 0; long faults = 0, preempted = 0; };
inline Use ThreadUse() {
    Use u;
#ifdef __linux__
    timespec t{};
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t);
    u.cpu = (double)t.tv_sec * 1e3 + (double)t.tv_nsec * 1e-6;
    rusage r{};
    getrusage(RUSAGE_THREAD, &r);
    u.faults = r.ru_minflt;
    u.preempted = r.ru_nivcsw;
#endif
    return u;
}

} // namespace d6077
