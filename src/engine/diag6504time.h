#pragma once
// (#6504, DIAG, never merged) Where the time of one S0 window tick goes. Accumulated on the tick's own thread, one line a tick.
// wall: elapsed; cpu: this thread on a core; runq: this thread ready but waiting for a core (a full machine). What is left is
// sleeping (waiting for pool helpers or I/O). RAYLIBGAME_6504_DIAG=0 turns the gate run's own diagnostics off.
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <ctime>

namespace d6504 {

inline bool diagOn() { static const bool on = [] { const char* e = std::getenv("RAYLIBGAME_6504_DIAG"); return !(e && e[0] == '0'); }(); return on; }

#define D6504_SLOTS(X) X(tick) X(update) X(spring) X(site) X(src) X(htick) X(limits) X(grid2d) X(box) X(cin) X(cstep) X(seefilms) \
    X(psub) X(each) X(solvefix) X(fill) X(solve) X(decide) X(advect) X(cout) X(check) X(eval) X(probe) X(capregion) X(rebuild) \
    X(settle) X(exits) X(capscan) X(edge) \
    X(pKeep) X(pIn) X(pPortsSet) X(pVmax) X(pBelow) X(pSup) X(pClamp) X(pKap) X(pList) X(pInit) X(pLevel) X(pFace) X(pOpened) X(pCopy) X(pTrans) X(pHeads) \
    X(pLimit) X(pAcc) X(pNewF) X(pCarry) X(pPieces) X(pOver) X(pNet) X(pOut) X(pRows)
enum Slot {
#define D6504_E(n) n,
    D6504_SLOTS(D6504_E)
#undef D6504_E
    kSlots
};
struct Sum { double wall = 0, cpu = 0; long long calls = 0; };
inline thread_local Sum sums[kSlots];

inline double wallMs() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
inline double clockMs(clockid_t c) { timespec t{}; clock_gettime(c, &t); return t.tv_sec * 1e3 + t.tv_nsec * 1e-6; }
inline double threadCpuMs() {
#ifdef __linux__
    return clockMs(CLOCK_THREAD_CPUTIME_ID);
#else
    return 0;
#endif
}
inline double processCpuMs() {
#ifdef __linux__
    return clockMs(CLOCK_PROCESS_CPUTIME_ID);
#else
    return 0;
#endif
}
inline double runqMs() {
    long long cpu = 0, wait = 0;
    if (FILE* f = std::fopen("/proc/thread-self/schedstat", "r")) { if (std::fscanf(f, "%lld %lld", &cpu, &wait) != 2) wait = 0; std::fclose(f); }
    return wait * 1e-6;
}

struct Time {
    Slot s; double w, c;
    explicit Time(Slot s_) : s(s_), w(wallMs()), c(threadCpuMs()) {}
    ~Time() { sums[s].wall += wallMs() - w; sums[s].cpu += threadCpuMs() - c; ++sums[s].calls; }
};

struct Tick { // round the whole tick
    double w, c, q, p;
    Tick() { for (Sum& x : sums) x = {}; q = runqMs(); p = processCpuMs(); c = threadCpuMs(); w = wallMs(); }
    void print(long long tickNo) const {
        const double wall = wallMs() - w, cpu = threadCpuMs() - c, proc = processCpuMs() - p, rq = runqMs() - q;
        static const char* const names[] = {
#define D6504_N(n) #n,
            D6504_SLOTS(D6504_N)
#undef D6504_N
        };
        std::printf("D6504X tick %lld wall %.2f cpu %.2f runq %.2f proccpu %.2f |", tickNo, wall, cpu, rq, proc);
        for (int i = 1; i < kSlots; ++i)
            if (sums[i].calls) std::printf(" %s %.2f/%.2f/%lld", names[i], sums[i].wall, sums[i].cpu, sums[i].calls);
        std::printf("\n");
    }
};

}
#define D6504_CAT2(a, b) a##b
#define D6504_CAT(a, b) D6504_CAT2(a, b)
#define D6504T_(slot) d6504::Time D6504_CAT(t6504_, __LINE__)(d6504::slot)
