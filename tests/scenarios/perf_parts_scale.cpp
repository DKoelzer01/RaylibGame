// perf/parts-scale (#3564): N parts as a town of 500-part buildings on a 24 m grid (one plot each) or as one mega plot.
// Env: RAYLIBGAME_PARTS_SCALE_N (default 10000), RAYLIBGAME_PARTS_SCALE_LAYOUT (town | mega), RAYLIBGAME_PARTS_SCALE_SEED (42).
#include "scenario.h"
#include "gpumem.h"
#include "plots.h"
#include "profiler.h"
#include "scene.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace {
using Clock = std::chrono::steady_clock;
double MsSince(Clock::time_point t0) { return std::chrono::duration<double, std::milli>(Clock::now() - t0).count(); } // wall-clock: a timing metric
constexpr int kPerBuilding = 500, kPitchCells = 48; // a building every 24 m
struct St {
    int n = 10000; bool mega = false; unsigned seed = 42;
    Vector3 dir{}, east{}, north{}; float ground = 0.0f, half = 0.0f; // half: half the build's width (m)
    int buildings = 0, side = 0, mid = 0;
    std::vector<Plot*> plots; // per building (mega: the same plot for all)
    int next = 0, placed = 0, skipped = 0, frames = 0, stable = 0;
    long lastBuilds = 0;
    bool placing = true;
    Clock::time_point t0, last;
    double placeMs = 0.0, worstMs = 0.0, rss0 = 0.0, commit0 = 0.0;
} S;
unsigned Hash(unsigned a, unsigned b) { unsigned h = a * 2654435761u ^ (b + 0x9e3779b9u); h ^= h >> 15; h *= 2246822519u; h ^= h >> 13; return h; }
// Cell i (0..499) of a hollow 10x10x10-cell shell: floor, 8 wall rings, roof, then 12 cells inside on the floor.
Int3 ShellCell(int i) {
    if (i < 100) return { i % 10, 0, i / 10 };
    if (i < 388) {
        const int k = i - 100, y = 1 + k / 36, j = k % 36;
        if (j < 10) return { j, y, 0 };
        if (j < 18) return { 9, y, j - 9 };
        if (j < 28) return { 27 - j, y, 9 };
        return { 0, y, 36 - j };
    }
    if (i < 488) return { (i - 388) % 10, 9, (i - 388) / 10 };
    return { 2 + (i - 488) % 6, 1, 2 + ((i - 488) / 6) * 3 };
}
Int3 BuildingBase(int b) { return S.mega ? Int3{ (b % S.side) * kPitchCells, 0, (b / S.side) * kPitchCells } : Int3{ 0, 0, 0 }; }
Vector3 BuildingPos(const ScenarioCtx& c, int b) { // body-local ground point of building b's origin corner
    const float x = ((b % S.side) - S.side / 2) * 24.0f, z = ((b / S.side) - S.side / 2) * 24.0f;
    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(S.dir, S.ground), Vector3Add(Vector3Scale(S.east, x), Vector3Scale(S.north, z))));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + 0.05f);
}
Vector3 Centre() { return Vector3Scale(S.dir, S.ground); }
void Overview(ScenarioCtx& c) {
    c.camera(Vector3Add(Centre(), Vector3Add(Vector3Scale(S.east, -(S.half + 30.0f)), Vector3Scale(S.dir, 20.0f))), Vector3Add(Centre(), Vector3Scale(S.dir, 3.0f)), S.dir);
}
}

SCENARIO("perf/parts-scale") {
    s.tags = { "perf", "build" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 840.0;
    s.record = false;
    s.args = { "--vram" };
    s.step("the plots", 60.0, [](ScenarioCtx& c) {
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (const char* e = getenv("RAYLIBGAME_PARTS_SCALE_N")) S.n = std::max(100, atoi(e));
        if (const char* e = getenv("RAYLIBGAME_PARTS_SCALE_LAYOUT")) S.mega = std::string(e) == "mega";
        if (const char* e = getenv("RAYLIBGAME_PARTS_SCALE_SEED")) S.seed = (unsigned)atoi(e);
        S.buildings = (S.n + kPerBuilding - 1) / kPerBuilding;
        S.side = (int)ceil(sqrt((double)S.buildings));
        S.mid = std::min(S.buildings - 1, (S.side / 2) * S.side + S.side / 2);
        S.half = S.side * 12.0f;
        S.dir = c.spawnDirLocal();
        S.east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, S.dir));
        S.north = Vector3CrossProduct(S.dir, S.east);
        S.ground = c.field->radius + c.field->elevation(S.dir);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* one = nullptr;
        for (int b = 0; b < S.buildings; ++b) {
            if (!S.mega || !one) one = c.body->plots->plotFor(BuildingPos(c, b), 0.0f, true);
            S.plots.push_back(one);
        }
        c.eq("plots made", (double)c.body->plots->plots.size(), S.mega ? 1.0 : (double)S.buildings);
        c.note(TextFormat("parts-scale: N %d, layout %s, %d buildings", S.n, S.mega ? "mega" : "town", S.buildings));
        Overview(c);
        S.rss0 = Profiler_RssMB(); S.commit0 = Profiler_CommitMB();
        Plot_Stats() = PlotStats{};
        S.t0 = S.last = Clock::now(); // wall-clock: a timing metric
        return true;
    });
}
