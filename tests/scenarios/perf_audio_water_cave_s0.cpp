// perf/audio-water-cave-s0 (#5854): perf/audio-water-cave on S0's water. Under "S0 only" the old Fluid::WaterAt and
// AnyWaterNear answer 0 where the window stands, so this times and checks what the update reads there: s0sound::Around, 16 m
// round the listener and 5 m in the seven flow slots. The listener stands on the river's bank (not at the mouth, up to
// 150 m off), so water is expected within reach. A point S0 does not hold fails: its 0 would not be a dry 0.
// No old-against-new comparison: there is no old answer under S0 to compare with.
#include "perf_budget.h"
#include "audio.h"
#include "profiler.h"
#include "rivers.h"
#include "s0_settle.h"
#include "s0sound.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <string>
#include <vector>

namespace {
struct St {
    BudgetFrames frames;
    bool found = false;
    Vector3 dir{};  // the listener's spot, on the bank
    Vector3 mid{};  // body-local: the river's middle, at its generated level
    float halfWidth = 0.0f;
    double aroundMax = 0.0; // s0sound::Around(16 m) per frame, ms
    int unheld = 0;         // timed frames with the spot not held by S0
};
St S;

constexpr int kSlots = 7; // as watercaves.cpp's flow slots

double Ms(std::chrono::steady_clock::time_point a) { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - a).count(); } // wall-clock: a timing metric

Vector3 Eye(ScenarioCtx& c) {
    return Vector3Scale(S.dir, c.field->radius + std::max(0.0f, c.field->elevation(S.dir)) + 1.7f);
}

void Stand(ScenarioCtx& c) {
    const Vector3 eye = Eye(c);
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(S.dir, fabsf(S.dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    c.camera(eye, Vector3Add(eye, Vector3Scale(side, 20.0f)), S.dir);
}

// s0sound::Around at a point S0 holds, timed; an unheld point fails.
s0world::Water Timed(ScenarioCtx& c, Vector3 at, float radiusM, const std::string& what, double& ms) {
    c.check(what + ": S0 holds the point", s0sound::Holds(*c.body, *c.field, at));
    const auto t0 = std::chrono::steady_clock::now(); // wall-clock: a timing metric
    const s0world::Water w = s0sound::Around(*c.body, *c.field, at, radiusM);
    ms = Ms(t0);
    return w;
}
}

SCENARIO("perf/audio-water-cave-s0") {
    s.tags = { "perf", "planet", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "RAYLIBGAME_AUDIO_V2", "1" } };
    s.record = false;
    s.timeout = 900.0;

    s.step("settle", 60.0, [](ScenarioCtx& c) {
        Audio_DebugForceQueries(true); // no device on this build: run the queries anyway, so their zones are timed
        c.waitingFor("2 s of play and an idle world (30 s at most)");
        if (c.T >= 30.0 && !WorldIdle()) { c.note("settle: the world was not idle after 30 s; going on"); return true; }
        return c.T >= 2.0 && WorldIdle();
    });
    s.step("find a river bank by a cave mouth", 5.0, [](ScenarioCtx& c) {
        S = St{};
        const float R = c.field->radius;
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        const RiverNetwork* net = c.field->rivers();
        std::vector<Vector3> mouths;
        Vector3 mouth{};
        float bestD = 1e30f;
        for (int kind : { 0, 2, 1 }) { // hillside mouths, resurgences, shafts
            c.field->caveMouthsList(home, 4000.0f, kind, mouths);
            for (const Vector3& m : mouths) {
                const Vector3 dir = Vector3Normalize(m);
                if (!net) break;
                const RiverNetwork::Hit h = net->nearest(dir, 150.0f);
                if (!h.found || h.piece < 0 || h.depth <= 0.05f) continue;
                const float d = Vector3Distance(Vector3Scale(dir, R), Vector3Scale(home, R));
                if (d < bestD) { bestD = d; mouth = dir; S.found = true; }
            }
        }
        if (!c.check("a river within 150 m of a cave mouth, 4 km round the start", S.found)) { c.fail("no water to measure"); return true; }
        // The centreline point, as watercaves.cpp's Rivers() finds it: across the river, on the side its distance shrinks.
        const RiverNetwork::Hit h = net->nearest(mouth, 150.0f);
        const Vector3 down = Vector3Normalize(Vector3Subtract(h.down, Vector3Scale(mouth, Vector3DotProduct(h.down, mouth))));
        const Vector3 across = Vector3CrossProduct(mouth, down);
        const RiverNetwork::Hit a = net->nearest(Vector3Normalize(Vector3Add(Vector3Scale(mouth, R), Vector3Scale(across, 3.0f))), 150.0f);
        const float side = a.found && a.dist < h.dist ? 1.0f : -1.0f;
        const Vector3 midDir = Vector3Normalize(Vector3Add(Vector3Scale(mouth, R), Vector3Scale(across, side * h.dist)));
        const RiverNetwork::Hit at = net->nearest(midDir, 150.0f);
        if (!c.check("the river's middle found", at.found && at.piece >= 0 && at.depth > 0.05f)) { c.fail("no river middle"); return true; }
        S.mid = Vector3Scale(midDir, R + at.level);
        S.halfWidth = at.halfWidth;
        S.dir = Vector3Normalize(Vector3Subtract(Vector3Scale(midDir, R), Vector3Scale(across, side * (at.halfWidth + 2.0f))));
        c.note(TextFormat("river half width %.1f m, depth %.2f m; %.0f m from the mouth", at.halfWidth, at.depth, h.dist));
        return true;
    });
    s.step("warm-up", kBudgetSettleCap + 5.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        Stand(c);
        c.waitingFor("the world to settle");
        static BudgetSettle settle;
        return settle.done(c);
    });
    s.step("the window is in", 200.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        Stand(c);
        c.waitingForWall("S0 holding the listener's spot and the river's middle");
        return s0sound::Holds(*c.body, *c.field, Eye(c)) && s0sound::Holds(*c.body, *c.field, S.mid);
    });
    s.step("still water", 450.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        Stand(c);
        static s0settle::Still still;
        return still(c, *c.body, S.mid);
    });
    s.step("S0's water, timed", 30.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        Stand(c);
        const Vector3 here = Eye(c);
        double ms = 0.0;
        const s0world::Water spot = Timed(c, here, 16.0f, "the listener, 16 m", ms);
        c.metric("Around(16 m) at the listener", ms, "ms", false);
        c.metric("water within 16 m (m^3)", spot.m3, "m^3", false);
        c.check("water within 16 m of the bank", spot.m3 > 0.0f, std::to_string(spot.m3) + " m^3");
        c.lt("Around(16 m) ms", ms, 2.0);

        const s0world::Water wide = Timed(c, S.mid, 16.0f, "the river's middle, 16 m", ms);
        c.check("water within 16 m of the river's middle", wide.m3 > 0.0f, std::to_string(wide.m3) + " m^3");
        c.lt("Around(16 m) at the river's middle ms", ms, 2.0);
        const s0world::Water near = Timed(c, S.mid, 5.0f, "the river's middle, 5 m", ms);
        c.check("water within 5 m of the river's middle", near.m3 > 0.0f, std::to_string(near.m3) + " m^3");
        c.check("the river flows at its middle", near.flowM3s > 0.0f, std::to_string(near.flowM3s) + " m^3/s");
        c.metric("flow at the river's middle (m^3/s)", near.flowM3s, "m^3/s", false);

        // The seven flow slots: the listener's 8 m cell and its six neighbours.
        const float cell = 8.0f;
        const Vector3 c0 = { (floorf(here.x / cell) + 0.5f) * cell, (floorf(here.y / cell) + 0.5f) * cell, (floorf(here.z / cell) + 0.5f) * cell };
        const Vector3 off[kSlots] = { { 0, 0, 0 }, { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
        double total = 0.0;
        int wet = 0;
        for (int k = 0; k < kSlots; ++k) {
            const s0world::Water w = Timed(c, Vector3Add(c0, Vector3Scale(off[k], cell)), 5.0f, "flow slot " + std::to_string(k), ms);
            total += ms;
            wet += w.m3 > 0.0f;
        }
        c.metric("seven 5 m flow slots", total, "ms", false);
        c.metric("flow slots with water", wet, "", false);
        return true;
    });
    // The dense case: every column of the 16 m cube full of water, on a hand-made snapshot, so it doesn't depend on the
    // world having such a place.
    s.step("16 m in water", 5.0, [](ScenarioCtx& c) {
        s0snap::Snapshot snap;
        snap.nx = snap.ny = snap.nz = 64;
        snap.cellM = 1.0f;
        s0snap::Column full;
        full.surfM = full.depthM = 40.0f;
        full.velX = 0.5f;
        snap.col.assign((size_t)snap.nx * snap.ny, full);
        const std::vector<uint8_t> loaded(snap.col.size(), 1);
        const auto t0 = std::chrono::steady_clock::now(); // wall-clock: a timing metric
        const s0world::Water w = s0world::WaterIn(snap, &loaded, 32.0f, 32.0f, 20.0f, 16.0f);
        const double ms = Ms(t0);
        c.check("in water: the block is seen", w.m3 > 1000.0f, std::to_string(w.m3) + " m^3");
        c.metric("in water: water within 16 m (m^3)", w.m3, "m^3", false);
        c.metric("in water: WaterIn(16 m)", ms, "ms", false);
        c.lt("in water: WaterIn(16 m) ms", ms, 2.0);
        return true;
    });
    s.step("measure", kBudgetMeasure + 10.0, [](ScenarioCtx& c) {
        if (!S.found) return true;
        if (c.t < 0.02) Profiler_Reset();
        Stand(c);
        S.frames.frame();
        const Vector3 here = Eye(c);
        S.unheld += !s0sound::Holds(*c.body, *c.field, here);
        const auto t0 = std::chrono::steady_clock::now(); // wall-clock: a timing metric
        s0sound::Around(*c.body, *c.field, here, 16.0f);
        S.aroundMax = std::max(S.aroundMax, Ms(t0));
        c.waitingFor("the timed window");
        if (c.t <= kBudgetMeasure) return false;
        S.frames.report(c);
        c.check("S0 held the spot every timed frame", S.unheld == 0, std::to_string(S.unheld) + " frames not held");
        Audio_DebugForceQueries(false);
        c.metric("Around(16 m) per-frame max", S.aroundMax, "ms");
        c.metric("audio:water and caves zone mean", std::max(0.0, Profiler_ZoneMeanMs("audio:water and caves")), "ms");
        c.metric("audio:flow zone mean", std::max(0.0, Profiler_ZoneMeanMs("audio:flow")), "ms", false);
        c.metric("audio:rivers zone mean", std::max(0.0, Profiler_ZoneMeanMs("audio:rivers")), "ms", false);
        c.metric("audio:caves zone mean", std::max(0.0, Profiler_ZoneMeanMs("audio:caves")), "ms", false);
        return true;
    });
}
