#pragma once
#include "external/glad.h"
#include <chrono>
#include <cstdio>
// Temporary probe (#4058): time since the last probe, then glFinish.
inline void ProbeGl(const char* stage, bool quiet = false) {
    using C = std::chrono::steady_clock;
    static const C::time_point start = C::now();
    static C::time_point last = start;
    static int quietCalls = 0;
    static double quietSum = 0.0;
    const C::time_point a = C::now();
    if (glFinish) glFinish();
    const C::time_point b = C::now();
    const double gap = std::chrono::duration<double>(a - last).count();
    const double fin = std::chrono::duration<double>(b - a).count();
    last = b;
    if (quiet && gap + fin < 0.5) { ++quietCalls; quietSum += gap + fin; return; }
    if (quietCalls) printf("probe: (quiet calls %d, sum %.2f s)\n", quietCalls, quietSum);
    quietCalls = 0; quietSum = 0.0;
    printf("probe: %s: gap %.2f s finish %.2f s at %.2f s\n", stage, gap, fin, std::chrono::duration<double>(b - start).count());
    fflush(stdout);
}
