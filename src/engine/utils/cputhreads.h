#ifndef CPU_THREADS_H
#define CPU_THREADS_H
#include <algorithm>
#include <cstdlib>
#include <thread>
// (#4052) One cap for every thread pool: RAYLIBGAME_CPU_THREADS=N treats the machine as N
// hardware threads (a low-core bench on any machine); unset = hardware_concurrency().
// Per-pool env vars (RAYLIBGAME_JOB_THREADS, RAYLIBGAME_FACTORY_WORKERS, RAYLIBGAME_BAKE_THREADS)
// override at their own sites. Read per call: setenv before use takes effect.
inline int CpuThreads() {
    const int hw = std::max(1, (int)std::thread::hardware_concurrency());
    if (const char* e = getenv("RAYLIBGAME_CPU_THREADS")) return std::max(1, std::min(hw, atoi(e)));
    return hw;
}

// (#4089) The play loading budgets (the 20 s and 90 s loading timeouts in src/space/main.cpp) scale
// with the CPU cap: unchanged at 8 threads or more, doubled at 4, never below 1. A pure function of
// the thread count so the unit test can pin it.
inline double LoadBudgetScale(int threads) {
    return std::max(1.0, 8.0 / (double)std::max(1, threads));
}

// (#4089) The play loading budget in seconds, counted from the screen's start: 90 s while it prepares the
// spawn ring, 20 s otherwise, times LoadBudgetScale. `sawRing` = this screen has prepared a ring: it keeps
// the 90 s after the ring completes, so a ring that took longer than 20 s does not time out on its last frame.
inline double PlayLoadBudgetS(bool preparing, bool sawRing, int threads) {
    return (preparing || sawRing ? 90.0 : 20.0) * LoadBudgetScale(threads);
}
#endif
