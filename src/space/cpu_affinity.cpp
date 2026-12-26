#include "cpu_affinity.h"
#include "utils/cputhreads.h"
#include <cstdio>
#include <cstdlib>
#include <vector>
#if defined(_WIN32)
extern "C" __declspec(dllimport) void* __stdcall GetCurrentProcess();
extern "C" __declspec(dllimport) int __stdcall SetProcessAffinityMask(void* hProcess, unsigned __int64 mask);
#else
#include <cerrno>
#include <cstring>
#include <sched.h>
#endif

bool CpuAffinity_ApplyFromEnv() {
    const char* value = getenv("RAYLIBGAME_CPU_AFFINITY");
    if (!value || !value[0]) return true; // unset or empty: no pinning, no output
    std::vector<int> cpus;
    if (!ParseCpuList(value, &cpus)) {
        fprintf(stderr, "[cpu-affinity] bad RAYLIBGAME_CPU_AFFINITY '%s': expected e.g. 0-3 or 0,2,4,6\n", value);
        return false;
    }
#if defined(_WIN32)
    unsigned __int64 mask = 0;
    for (int cpu : cpus) {
        if (cpu >= 64) { // a DWORD_PTR mask has one bit per CPU, 64 at most
            fprintf(stderr, "[cpu-affinity] bad RAYLIBGAME_CPU_AFFINITY '%s': expected e.g. 0-3 or 0,2,4,6\n", value);
            return false;
        }
        mask |= (unsigned __int64)1 << cpu;
    }
    if (!SetProcessAffinityMask(GetCurrentProcess(), mask)) {
        fprintf(stderr, "[cpu-affinity] SetProcessAffinityMask(%s) failed\n", value);
        return false;
    }
    fprintf(stderr, "[cpu-affinity] pinned process to mask 0x%llx (CPUs %s)\n", (unsigned long long)mask, value);
#else
    cpu_set_t mask;
    CPU_ZERO(&mask);
    for (int cpu : cpus) CPU_SET(cpu, &mask);
    if (sched_setaffinity(0, sizeof(mask), &mask) != 0) {
        fprintf(stderr, "[cpu-affinity] sched_setaffinity(%s) failed: %s\n", value, strerror(errno));
        return false;
    }
    fprintf(stderr, "[cpu-affinity] pinned process to CPUs %s\n", value);
#endif
    return true;
}
