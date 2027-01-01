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
}
