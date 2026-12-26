#ifndef CPU_THREADS_H
#define CPU_THREADS_H
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <climits>
#include <thread>
#include <vector>
// (#2824) The CPUs a cgroup v2 cpu.max line ("<quota> <period>") allows, rounded up; 0 = no limit.
inline int CpuQuotaCpus(const char* cpuMax) {
    long long quota = 0, period = 0;
    if (sscanf(cpuMax, "%lld %lld", &quota, &period) != 2 || quota <= 0 || period <= 0) return 0;
    return (int)((quota + period - 1) / period);
}

// (#2824) The container's CPU quota (docker --cpus, a game panel's CPU limit); 0 = none, or not Linux.
// hardware_concurrency() does not see it: a pool per core of the host then uses up the quota, and the
// kernel stops every thread, the main one too, until the next 100 ms period.
inline int ContainerCpus() {
    static const int cpus = [] {
        char line[64] = "";
        if (FILE* f = fopen("/sys/fs/cgroup/cpu.max", "r")) {
            if (!fgets(line, sizeof(line), f)) line[0] = 0;
            fclose(f);
        }
        return CpuQuotaCpus(line);
    }();
    return cpus;
}

// (#4052) One cap for every thread pool: RAYLIBGAME_CPU_THREADS=N treats the machine as N
// hardware threads (a low-core bench on any machine); unset = hardware_concurrency(), or the
// container's CPU quota when that is lower (#2824).
// Per-pool env vars (RAYLIBGAME_JOB_THREADS, RAYLIBGAME_FACTORY_WORKERS, RAYLIBGAME_BAKE_THREADS)
// override at their own sites. Read per call: setenv before use takes effect.
inline int CpuThreads() {
    const int hw = std::max(1, (int)std::thread::hardware_concurrency());
    if (const char* e = getenv("RAYLIBGAME_CPU_THREADS")) return std::max(1, std::min(hw, atoi(e)));
    const int quota = ContainerCpus();
    return quota > 0 ? std::min(hw, quota) : hw;
}

// (#3123) Parse a RAYLIBGAME_CPU_AFFINITY list ("0-3,5,7-9") into CPU ids, in input order, no sort or
// dedup. On any bad input return false and leave *out untouched, so a caller keeps its previous list.
inline bool ParseCpuList(const char* text, std::vector<int>* out) {
    if (!text || !text[0] || !out) return false;
    std::vector<int> parsed;
    const char* item = text;
    while (true) {
        const char* comma = item;
        while (*comma && *comma != ',') ++comma;
        if (comma == item) return false; // empty item: leading, doubled, or trailing comma
        const char* dash = item;
        while (dash < comma && *dash != '-') ++dash;
        auto parseNumber = [&](const char* begin, const char* end, int* value) {
            if (begin == end) return false; // a '-' with no digits on one side
            long long n = 0;
            for (const char* p = begin; p < end; ++p) {
                if (*p < '0' || *p > '9') return false;
                n = n * 10 + (*p - '0');
                if (n > INT_MAX) return false;
            }
            *value = (int)n;
            return true;
        };
        int lo = 0, hi = 0;
        if (dash < comma) { // range: exactly one '-', so the hi part must not contain another
            const char* hiBegin = dash + 1;
            for (const char* p = hiBegin; p < comma; ++p) if (*p == '-') return false;
            if (!parseNumber(item, dash, &lo) || !parseNumber(hiBegin, comma, &hi) || lo > hi) return false;
        } else if (!parseNumber(item, comma, &lo)) {
            return false;
        } else {
            hi = lo;
        }
        if (hi >= 1024) return false; // CPU_SETSIZE: ids >= 1024 are dropped by CPU_SET, and a huge range would fill gigabytes
        for (int cpu = lo; cpu <= hi; ++cpu) parsed.push_back(cpu);
        if (!*comma) break;
        item = comma + 1;
    }
    *out = parsed;
    return true;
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
