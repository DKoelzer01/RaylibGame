// terrain/touched-table: edit-arrival timing measurement. Per edit kind and place, how long
// from the call until the last touched node arrives, and the spread first-to-last arrival.
// No assertion on a value: the table is the metrics; only completeness and touched>=1 are checked.
#include "explosives.h"
#include "scenario.h"
#include "world.h"
#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <fstream>
#include <raymath.h>
#include <string>
#include <thread>
#include <vector>

namespace {
struct ArrivalSample {
    bool complete = false;
    int members = 0;
    double spreadMs = 0.0, spreadFrames = 0.0; // (a) last - first
    double callMs = 0.0, callFrames = 0.0;     // (b) last - call
};
double MedianOf(std::vector<double> v) {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    const size_t n = v.size();
    return (n % 2) ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}
double WorstOf(const std::vector<double>& v) { return v.empty() ? 0.0 : *std::max_element(v.begin(), v.end()); }
double Load1() { // first field of /proc/loadavg; 0 if unreadable
    std::ifstream f("/proc/loadavg");
    double v = 0.0;
    return (f >> v) ? v : 0.0;
}
} // namespace

SCENARIO("terrain/touched-table") {
    s.tags = { "world", "local" }; // local: measurement run by hand, not a CI tier
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 900.0;
    s.step("measure edit arrival per edit kind", 600.0, [](ScenarioCtx& c) {
        static const char* kKinds[6] = { "dig stroke", "dig run x5", "block placed",
                                         "block removed", "explosion", "wall gap" };
        static const int kPlaces = 3;
        static int reps = -1; // RAYLIBGAME_ARRIVAL_REPS, default 20
        static int kind = 0, place = 0, rep = 0;
        static int phase = 0; // 0 Idle, 1 Setup, 2 Timed, 3 WaitArrive, 4 Done
        static bool ready = false;
        static double t0Ms = 0.0;
        static uint64_t frame0 = 0;
        static std::chrono::steady_clock::time_point waitStart; // wall-clock: 30 s give-up is real time
        static Vector3 d{}, ground{}, side{}, across{};
        static const PlanetField* field = nullptr;
        static std::vector<std::vector<ArrivalSample>> samples[6]; // per kind, per place
        if (reps < 0) {
            const char* e = getenv("RAYLIBGAME_ARRIVAL_REPS");
            reps = (e && atoi(e) > 0) ? atoi(e) : 20;
            for (int k = 0; k < 6; ++k) samples[k].assign(kPlaces, {});
        }
        auto at = [&](float s, float up = 0.0f) {
            return Vector3Add(Vector3Add(ground, Vector3Scale(side, s)), Vector3Scale(d, up));
        };
        auto dig = [&](const Vector3& ctr, float r) {
            TerrainEdit e{}; e.center = ctr; e.radius = r; e.carve = true; return e;
        };
        auto fill = [&](const Vector3& ctr, float r) {
            TerrainEdit e{}; e.center = ctr; e.radius = r; e.fill = true; return e;
        };
        if (!ready) {
            c.waitingFor("an idle world");
            if (c.T < 1.0 || !WorldIdle() || !c.body || !c.field) return false;
            if (!c.check("the world has existing nodes", !c.body->nodes.empty())) return true;
            d = Vector3Normalize(c.spawnDirLocal());
            ground = Vector3Scale(d, c.field->radius + c.field->elevation(d));
            side = Vector3Normalize(Vector3CrossProduct(d, { 0, 1, 0 }));
            across = Vector3CrossProduct(d, side);
            field = c.field;
            ready = true;
        }
        Planetoid& p = *c.body;
        const float spot = (float)(place * 50 + rep * 2.0); // m along `side`
        auto wallDir = [&](float along, float x) { // wall shifted by place*60 m along
            return Vector3Normalize(Vector3Add(ground, Vector3Add(
                Vector3Scale(side, along + (float)(place * 60)), Vector3Scale(across, 10.0f + x))));
        };
        auto groundR = [&](const Vector3& dir) { return field->radius + field->elevation(dir); };
        auto buildWall = [&]() { // 51 fills r=2.5
            std::vector<TerrainEdit> wall;
            for (int j = -16; j <= 16; j += 2)
                for (float up = 0.0f; up <= 4.0f; up += 2.0f) {
                    const Vector3 dir = wallDir((float)j, 0.0f);
                    wall.push_back(fill(Vector3Scale(dir, groundR(dir) + up), 2.5f));
                }
            return wall;
        };
        auto buildGap = [&]() { // 81 carves r=3
            const float midR = groundR(wallDir(0.0f, 0.0f));
            std::vector<TerrainEdit> gap;
            for (int j = -4; j <= 4; ++j)
                for (float x = -1.5f; x <= 1.5f; x += 1.5f)
                    for (float up = 3.0f; up <= 7.0f; up += 2.0f)
                        gap.push_back(dig(Vector3Scale(wallDir((float)j, x), midR + up), 3.0f));
            return gap;
        };
        auto advance = [&]() {
            if (++rep >= reps) { rep = 0; if (++place >= kPlaces) { place = 0; ++kind; } }
            phase = 0;
        };
        if (phase == 4) return true;
        if (kind >= 6) { // all kinds done: report the table
            phase = 4;
#if defined(_DEBUG)
            const char* buildType = "Debug";
#elif defined(NDEBUG)
            const char* buildType = "Release";
#else
            const char* buildType = "unknown";
#endif
            c.metric("arrival: build type", 0.0, buildType);
            c.metric("arrival: threads", (double)std::thread::hardware_concurrency(), "");
            c.metric("arrival: load1", Load1(), "");
            c.metric("arrival: world seed", (double)p.seed, "");
            c.metric("arrival: reps", (double)reps, "");
            c.metric("arrival: places", (double)kPlaces, "");
            bool allComplete = true;
            for (int k = 0; k < 6; ++k)
                for (int pl = 0; pl < kPlaces; ++pl) {
                    std::vector<double> spreadMs, spreadFrames, callMs, callFrames;
                    for (const ArrivalSample& s : samples[k][pl]) {
                        if (!s.complete || s.members < 1) allComplete = false;
                        spreadMs.push_back(s.spreadMs); spreadFrames.push_back(s.spreadFrames);
                        callMs.push_back(s.callMs); callFrames.push_back(s.callFrames);
                    }
                    const std::string pre = std::string("arrival ") + kKinds[k] + " place " + std::to_string(pl) + ": ";
                    c.metric(pre + "spread (a) median ms", MedianOf(spreadMs), "ms");
                    c.metric(pre + "spread (a) worst ms", WorstOf(spreadMs), "ms");
                    c.metric(pre + "spread (a) median frames", MedianOf(spreadFrames), "frames");
                    c.metric(pre + "spread (a) worst frames", WorstOf(spreadFrames), "frames");
                    c.metric(pre + "call-to-last (b) median ms", MedianOf(callMs), "ms");
                    c.metric(pre + "call-to-last (b) worst ms", WorstOf(callMs), "ms");
                    c.metric(pre + "call-to-last (b) median frames", MedianOf(callFrames), "frames");
                    c.metric(pre + "call-to-last (b) worst frames", WorstOf(callFrames), "frames");
                }
            c.check("every arrival sample complete with members>=1", allComplete);
            return true;
        }
        if (phase == 0) { // Idle: one edit in flight; wait for WorldIdle between edits
            c.waitingFor("an idle world");
            if (!WorldIdle()) return false;
            phase = 1;
            return false;
        }
        if (phase == 1) { // Setup: untimed setup edit, then wait idle
            if (kind == 3) { // block removed: setup fill r=1.5 at spot
                const TerrainEdit e = fill(at(spot), 1.5f);
                ApplyTerrainEdits(p, &e, 1, EditCause::Player);
            } else if (kind == 5) { // wall gap: rebuild the wall before every repeat
                const std::vector<TerrainEdit> wall = buildWall();
                ApplyTerrainEdits(p, wall.data(), wall.size(), EditCause::Player);
            }
            phase = 2;
            return false;
        }
        if (phase == 2) { // Timed: record t0/frame0 BEFORE the edit, WatchLastEdit right after
            if (!WorldIdle()) return false;
            t0Ms = World_ArrivalNowMs(); frame0 = World_ArrivalFrame();
            if (kind == 0) { // dig stroke: one dig r=1.5 at spot
                const TerrainEdit e = dig(at(spot), 1.5f);
                ApplyTerrainEdits(p, &e, 1, EditCause::Player);
            } else if (kind == 1) { // dig run x5: 5 digs r=1.5, one batch, at spot+i
                std::vector<TerrainEdit> run;
                for (int i = 0; i < 5; ++i) run.push_back(dig(at(spot + (float)i), 1.5f));
                ApplyTerrainEdits(p, run.data(), run.size(), EditCause::Player);
            } else if (kind == 2) { // block placed: one fill r=1.5 at spot
                const TerrainEdit e = fill(at(spot), 1.5f);
                ApplyTerrainEdits(p, &e, 1, EditCause::Player);
            } else if (kind == 3) { // block removed: timed dig r=1.5 at spot
                const TerrainEdit e = dig(at(spot), 1.5f);
                ApplyTerrainEdits(p, &e, 1, EditCause::Player);
            } else if (kind == 4) { // explosion: crater r=3.5, EditCause::Crater
                ApplyTerrainEdit(p, Explosives_CraterEdit(at(spot), 3.5f), EditCause::Crater);
            } else { // wall gap: 81 carves r=3
                const std::vector<TerrainEdit> gap = buildGap();
                ApplyTerrainEdits(p, gap.data(), gap.size(), EditCause::Player);
            }
            World_WatchLastEdit();
            c.check(std::string("timed edit touches at least one node"), World_LastEditTouchedNodes() >= 1);
            waitStart = std::chrono::steady_clock::now(); // wall-clock: 30 s give-up is real time
            phase = 3;
            return false;
        }
        // WaitArrive: poll until complete; give up after 30 s wall time, record incomplete
        c.waitingForWall("edit arrival");
        EditArrivalStats st = World_EditArrivalStats();
        if (st.complete) {
            ArrivalSample s; s.complete = true; s.members = st.members;
            s.spreadMs = st.lastMs - st.firstMs; s.spreadFrames = (double)(st.lastFrame - st.firstFrame);
            s.callMs = st.lastMs - t0Ms; s.callFrames = (double)(st.lastFrame - frame0);
            samples[kind][place].push_back(s);
            advance();
            return false;
        }
        if (std::chrono::duration<double>(std::chrono::steady_clock::now() - waitStart).count() > 30.0) { // wall-clock: 30 s give-up on a lost arrival
            ArrivalSample s; s.complete = false; s.members = st.members;
            samples[kind][place].push_back(s);
            advance();
            return false;
        }
        return false;
    });
}
