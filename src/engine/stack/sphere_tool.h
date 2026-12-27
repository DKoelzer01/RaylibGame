#ifndef STACK_SPHERE_TOOL_H
#define STACK_SPHERE_TOOL_H

// (#2516 planet gate 1) stacksim --sphere: the skeleton on a cube-sphere.
//   [--radius 10000] [--cells 80]  m, and cells along a face's edge (moon: 80 = 196 m; Terra: 60000 and 480)
//   [--seed 42] [--seeds 1]        the first seed and how many; statistics over all of them
//   [--threads 8] [--order]        --order: the bytes for 1, 4, 8 threads and 3 orders of the faces, every seed
//   [--out dir]                    pictures of the first seed: over edges, over corners, the whole planet from two sides
//   [--jitter 400] [--steps 12] [--facet 1]    SphereSettings
//   [--window]                     instead: what a window over a corner costs (sphere_window.h), on 10 m nodes
#include <cstring>
#include "sphere_report.h"
#include "sphere_window.h"

namespace stack {

inline double PeakMB() {
    double mb = 0; char line[128];
    if (FILE* f = fopen("/proc/self/status", "r")) { while (fgets(line, sizeof line, f)) if (!strncmp(line, "VmHWM:", 6)) mb = atof(line + 6) / 1024; fclose(f); }
    return mb;
}

inline int SphereMain(int argc, char** argv) {
    int64_t radius = 10000; int cells = 80, seeds = 1; bool window = false, order = false; std::string dir; SphereSettings set; set.threads = 8;
    for (int k = 0; k < argc; ++k) {
        const std::string a = argv[k];
        auto next = [&] { return k + 1 < argc ? argv[++k] : (char*)""; };
        if (a == "--radius") radius = atoll(next());
        else if (a == "--cells") cells = atoi(next());
        else if (a == "--seed") set.seed = (uint64_t)atoll(next());
        else if (a == "--seeds") seeds = atoi(next());
        else if (a == "--threads") set.threads = atoi(next());
        else if (a == "--jitter") set.jitter = atoi(next());
        else if (a == "--facet") set.facet = atoi(next());
        else if (a == "--steps") set.steps = atoi(next());
        else if (a == "--out") dir = next();
        else if (a == "--order") order = true;
        else if (a == "--window") window = true;
        else { printf("stacksim --sphere: unknown argument %s\n", a.c_str()); return 2; }
    }
    if (cells < 32 || cells % 2 || radius < 1000) { printf("stacksim --sphere: cells must be even and 32 or more, radius 1000 m or more\n"); return 2; }
    if (window) return WindowCost(radius, (int)std::lround(1.5707963 * radius / 20) * 2, 560, 12, 7) ? 0 : 1;
    const auto now = [] { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); };
    const CubeSphere s(cells, radius);
    double t = now(); const SphereGraph g(s); const SphereTable table(s); const double made = now() - t;
    SphereStats stats; double solve = 0, best = 1e9; bool ok = true; const uint64_t first = set.seed;
    for (int k = 0; k < seeds; ++k) {
        set.seed = first + (uint64_t)k;
        t = now(); const SphereRivers r = SolveSphere(g, table, set); const double took = now() - t; solve += took; best = std::min(best, took);
        stats.add(g, table, r);
        if (order) { const std::string diff = SphereOrderDiff(s, set); printf("T1 seed %llu: %s\n", (unsigned long long)set.seed, diff.empty() ? "the same bytes" : diff.c_str()); ok = ok && diff.empty(); }
        if (k) continue;
        printf("sphere: seed %llu", (unsigned long long)set.seed); for (const auto& [n, h] : SphereHashes(g, r)) printf(" %s %016llx", n.c_str(), (unsigned long long)h);
        printf("\n");
        if (dir.empty()) continue;
        const double half = std::min(4000.0, radius * 0.5);
        const std::pair<const char*, Vec> views[] = { { "edge-1", { 1, 1, 0 } }, { "edge-2", { 0, 1, -1 } }, { "edge-3", { -1, 0, 1 } }, { "corner-1", { 1, 1, 1 } }, { "corner-2", { -1, 1, 1 } }, { "corner-3", { 1, -1, -1 } }, { "middle", { 0, 0, 1 } } };
        for (const auto& [name, at] : views) SpherePicture(g, r, at, half, 900, dir + "/" + name + ".png");
        SpherePicture(g, r, { 1, 0.8, 0.6 }, radius * 1.02, 1000, dir + "/globe-1.png"); SpherePicture(g, r, { -1, -0.8, -0.6 }, radius * 1.02, 1000, dir + "/globe-2.png");
    }
    printf("sphere: radius %lld m, %d cells (%d m), %zu nodes, %d seeds, %d threads: graph and table %.3f s, ground and rivers %.3f s a seed (best %.3f), peak %.0f MB\n", (long long)radius, cells, s.cell, g.count, seeds, set.threads, made, solve / seeds, best, PeakMB());
    if (!stats.print()) ok = false;
    printf("sphere: %s\n", ok ? "all marks met" : "NOT all marks met");
    return ok ? 0 : 1;
}

} // namespace stack

#endif // STACK_SPHERE_TOOL_H
