// perf/micro-mesh (G1): the micro mesh's pure CPU cost, no render. Sandbox by day; two local plots (as the PlotMicro
// unit tests): case A a 600-cell field, case B a 5000-cell field. Every cell takes a board, a rod and (every third
// cell) a corbel-like pair. Per section: 20 timed snapshot + mesh iterations, p50 / p95 / max ms, triangles, bytes.
// Reported only (timing is meaningful on a quiet -O3 build); the p95 gates are guessed bounds.
#include "scenario.h"
#include "plots.h"
#include "micromesh.h"
#include <algorithm>
#include <chrono>
#include <vector>

namespace {
// One cell's micro, in plot bits (the micro mesh works in bits, 1/16 cell): a board, a rod, and every third cell a
// corbel-like pair. (cx, cy, cz) are plot cells.
void fill(Plot& p, int cells) {
    for (int i = 0; i < cells; ++i) {
        const int cx = i % 24, cy = (i / 24) % 24, cz = i / 576;
        const int x = cx * 16, y = cy * 16, z = cz * 16; // bits: the cell's origin
        const MicroResult board = p.microApply(MicroEdit{ { x, y, z }, { x + 16, y + 16, z + 2 }, 3 });
        const MicroResult rod = p.microApply(MicroEdit{ { x + 7, y, z + 6 }, { x + 9, y + 16, z + 8 }, 2 });
        const MicroResult corbelA = i % 3 == 0 ? p.microApply(MicroEdit{ { x, y + 8, z }, { x + 8, y + 10, z + 8 }, 5 }) : MicroResult{};
        const MicroResult corbelB = i % 3 == 0 ? p.microApply(MicroEdit{ { x, y + 10, z }, { x + 4, y + 16, z + 4 }, 5 }) : MicroResult{};
        if (!board.ok || !rod.ok || !corbelA.ok || !corbelB.ok) return; // every box must take
    }
}
} // namespace

SCENARIO("perf/micro-mesh") {
    s.tags = { "perf", "micro" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 120.0;
    s.needsRender = false;
    s.step("mesh case A and case B", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        Plot pa, pb; // local plots, as the PlotMicro unit tests: no world placement needed
        fill(pa, 600);
        fill(pb, 5000);
        struct Case {
            const char* name;
            Plot& p;
            std::vector<double> ms; // every timed iteration's ms, all sections together
            long triangles = 0;
            long long bytes = 0;
            int sections = 0;
        };
        Case cases[2] = { { "case A", pa, {}, 0, 0, 0 }, { "case B", pb, {}, 0, 0, 0 } };
        for (Case& k : cases) {
            std::vector<Int3> keys; // the sections holding micro cells (cells are non-negative: plain floor div by 16)
            for (const auto& kv : k.p.micro) {
                const Int3 key{ kv.first.x / 16, kv.first.y / 16, kv.first.z / 16 };
                if (std::find(keys.begin(), keys.end(), key) == keys.end()) keys.push_back(key);
            }
            k.sections = (int)keys.size();
            for (const Int3& key : keys) {
                for (int it = 0; it < 20; ++it) {
                    MicroSectionInput in;
                    MicroSectionMesh out;
                    const auto t0 = std::chrono::steady_clock::now(); // wall-clock: a CPU timing
                    const bool snap = k.p.microSnapshot(key, nullptr, in);
                    MicroSection_Mesh(in, out);
                    const auto t1 = std::chrono::steady_clock::now(); // wall-clock: a CPU timing
                    if (!snap) continue; // nothing of the section holds bits: no mesh to time
                    k.ms.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());
                    if (it == 19) { // the section's last mesh, counted once
                        k.triangles += out.triangles();
                        k.bytes += (long long)(out.pos.size() + out.nrm.size() + out.sky.size()) * 4 + (long long)out.col.size();
                    }
                }
            }
        }
        double p95A = 0.0, p95B = 0.0;
        for (int i = 0; i < 2; ++i) {
            Case& k = cases[i];
            std::sort(k.ms.begin(), k.ms.end());
            const double p50 = k.ms.empty() ? 0.0 : k.ms[(size_t)(0.5 * (k.ms.size() - 1))];
            const double p95 = k.ms.empty() ? 0.0 : k.ms[(size_t)(0.95 * (k.ms.size() - 1))];
            const double maxMs = k.ms.empty() ? 0.0 : k.ms.back();
            if (i == 0) p95A = p95; else p95B = p95;
            c.metric(std::string(k.name) + " section rebuild p50 ms", p50, "ms");
            c.metric(std::string(k.name) + " section rebuild p95 ms", p95, "ms");
            c.metric(std::string(k.name) + " section rebuild max ms", maxMs, "ms");
            c.metric(std::string(k.name) + " triangles total", (double)k.triangles);
            c.metric(std::string(k.name) + " mesh bytes", (double)k.bytes, "B");
            c.metric(std::string(k.name) + " sections", (double)k.sections);
            c.metric(std::string(k.name) + " micro cells", (double)k.p.micro.size());
        }
        c.timingLt("case A section rebuild p95 ms", p95A, 2.0);
        c.timingLt("case B section rebuild p95 ms", p95B, 4.0); // guessed bound
        c.note("case A: p50 " + std::to_string(cases[0].ms.empty() ? 0.0 : cases[0].ms[(size_t)(0.5 * (cases[0].ms.size() - 1))]) +
               " ms, p95 " + std::to_string(p95A) + " ms, max " + std::to_string(cases[0].ms.empty() ? 0.0 : cases[0].ms.back()) +
               " ms, " + std::to_string(cases[0].triangles) + " triangles, " + std::to_string(cases[0].bytes) +
               " B, " + std::to_string(cases[0].sections) + " sections, " + std::to_string(cases[0].p.micro.size()) +
               " cells; case B: p50 " + std::to_string(cases[1].ms.empty() ? 0.0 : cases[1].ms[(size_t)(0.5 * (cases[1].ms.size() - 1))]) +
               " ms, p95 " + std::to_string(p95B) + " ms, max " + std::to_string(cases[1].ms.empty() ? 0.0 : cases[1].ms.back()) +
               " ms, " + std::to_string(cases[1].triangles) + " triangles, " + std::to_string(cases[1].bytes) +
               " B, " + std::to_string(cases[1].sections) + " sections, " + std::to_string(cases[1].p.micro.size()) + " cells");
        return true;
    });
}
