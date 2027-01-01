#pragma once
// (#6504 time3, DIAG, never merged) CPU time of one water tick over all threads, and the 3D cells its passes walk.
// While the tick runs its thread has inWater set; every Fluid job submitted from such a thread (ParallelParts' helpers,
// the coarse solver's team) runs with it set too and adds its own thread CPU time to helperNs.
#include <atomic>
#include <cstdint>
#include <ctime>

namespace d6504h {
inline thread_local bool inWater = false;
inline std::atomic<long long> helperNs{ 0 };
inline std::atomic<long long> walked{ 0 }; // cell entries a substep's passes walk, summed over box substeps
inline long long threadCpuNs() {
#ifdef __linux__
    timespec t{}; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t); return t.tv_sec * 1000000000ll + t.tv_nsec;
#else
    return 0;
#endif
}

// (#6504 time4, print only) the tick's CPU by phase: the tick thread's by exclusive sections, a helper job's by the phase it was sent in
enum { kRest, kIn, kSnap, kCsys, kBox, kLimit, kGuard, kOutW, kPhases };
inline std::atomic<int> phase{ 0 };
inline std::atomic<long long> helperBy[kPhases]{}, setupNs{ 0 }, solveNs{ 0 };
inline long long ownBy[kPhases]{}, mark = 0; // the tick thread's alone
inline thread_local bool isTick = false;
inline void charge() { const long long now = threadCpuNs(); ownBy[phase.load()] += now - mark; mark = now; }
struct Ph {
    int prev = 0; bool on = isTick;
    explicit Ph(int p) { if (on) { charge(); prev = phase.exchange(p); } }
    void to(int p) { if (on) { charge(); phase = p; } }
    ~Ph() { if (on) { charge(); phase = prev; } }
};
}
