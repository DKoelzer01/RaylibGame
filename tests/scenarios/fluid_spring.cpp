// fluid/spring (#870, moved from --test-spring, Plan 5): the nearest water spring to the start (Fluid::AddSource, its head
// over the ground) runs off as a stream: after a while most of its water is well away from it. PASS as the flag: a source
// exists, the moving water exceeds max(0.5, 2 x cell size) m^3 (#1910), and under 60% of it is within 3 m of the spring.
// fluid/spring-s0 (#5854) asks the same of S0 with RAYLIBGAME_WATER_S0_ONLY=1. S0 has no moving-water total, so it is the
// water within 3 m now plus what the 3 to 60 m ring gained over the run (water that was there before does not count).
#include "scenario.h"
#include "ambience.h"
#include "fluid.h"
#include "player.h"
#include "s0world.h"
#include "waterfield.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cstdio>

namespace {
struct State { Vector3 spring{}; } S;
void SpringCamera(ScenarioCtx& c) {
    const Vector3 up = Vector3Normalize(S.spring);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, { 0, 1, 0 }));
    c.camera(Vector3Add(Vector3Add(S.spring, Vector3Scale(t1, 18.0f)), Vector3Scale(up, 26.0f)), S.spring, up); // well above it
}
// (#6146) Under "S0 only" the old sim refuses the spring (SourceCount stays 0): S0 runs it, so wait for water in its column.
bool SpringAdded(const ScenarioCtx& c) {
    if (!s0world::Owns(*c.body)) return Fluid::SourceCount() > 0;
    s0spot::Sample at; // asked above the ground: below the column's bed S0 has no answer; a dry column has a NaN surface
    return s0world::Query(*c.body, Vector3Add(S.spring, Vector3Scale(Vector3Normalize(S.spring), 4.0f)), at) && at.surfM > at.bedM;
}

// S0's water round the spring, m^3: within 3 m and from there to 60 m, on a 0.5 m grid (turned against S0's 1 m columns).
struct Water { double near = 0.0, ring = 0.0; int unanswered = 0; };
Water WaterRound(const ScenarioCtx& c) {
    Water w;
    const Vector3 up = Vector3Normalize(S.spring);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, { 0, 1, 0 }));
    const Vector3 t2 = Vector3CrossProduct(up, t1);
    constexpr float kStep = 0.5f;
    constexpr int kN = 120; // 60 m
    for (int i = -kN; i < kN; ++i)
        for (int j = -kN; j < kN; ++j) {
            const float x = (i + 0.5f) * kStep, y = (j + 0.5f) * kStep, r2 = x * x + y * y;
            if (r2 > 60.0f * 60.0f) continue;
            const Vector3 dir = Vector3Normalize(Vector3Add(S.spring, Vector3Add(Vector3Scale(t1, x), Vector3Scale(t2, y))));
            s0spot::Sample at; // 4 m over the ground, as SpringAdded asks
            if (!s0world::Query(*c.body, Vector3Scale(dir, c.field->radius + c.field->elevation(dir) + 4.0f), at)) { ++w.unanswered; continue; }
            if (!(at.surfM > at.bedM)) continue; // dry: surfM is NaN
            (r2 <= 3.0f * 3.0f ? w.near : w.ring) += (double)(at.surfM - at.bedM) * kStep * kStep;
        }
    return w;
}

// (#5854) The stream's current 1.5 to 8 m from the spring, S0's velocity read at half the water's depth: the mean speed
// outward from the spring, weighted by depth, and the fastest point. -1 wet points: S0 did not answer one.
struct Current { double out = 0.0, fastest = 0.0; int wet = 0; };
Current CurrentRound(const ScenarioCtx& c) {
    Current w;
    double weight = 0.0;
    const Vector3 up = Vector3Normalize(S.spring);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, { 0, 1, 0 }));
    const Vector3 t2 = Vector3CrossProduct(up, t1);
    auto giveUp = [&](float x, float y, const char* which, bool topOk, const s0spot::Sample& top, float midH, bool midOk, const s0spot::Sample& mid) -> Current {
        const Vector3 dir = Vector3Normalize(Vector3Add(S.spring, Vector3Add(Vector3Scale(t1, x), Vector3Scale(t2, y))));
        const float topDepth = topOk ? top.surfM - top.bedM : NAN;
        const float midDepth = midOk ? mid.surfM - mid.bedM : NAN;
        fprintf(stderr, "springdiag return=%s x=%.2f y=%.2f ground=%.3f topOk=%d topBedM=%.3f topSurfM=%.3f topDepth=%.3f topHeightM=%.3f topCellar=%d midH=%.3f midOk=%d midUnderwater=%d midBedM=%.3f midSurfM=%.3f midDepth=%.3f midHeightM=%.3f midCellar=%d noRoofFieldsInSample\n",
            which, (double)x, (double)y, (double)c.field->elevation(dir), (int)topOk, (double)(topOk ? top.bedM : NAN), (double)(topOk ? top.surfM : NAN), (double)topDepth, (double)(topOk ? top.heightM : NAN), (int)(topOk && top.cellar),
            (double)midH, (int)midOk, (int)(midOk && mid.underwater), (double)(midOk ? mid.bedM : NAN), (double)(midOk ? mid.surfM : NAN), (double)midDepth, (double)(midOk ? mid.heightM : NAN), (int)(midOk && mid.cellar));
        fflush(stderr); // diag only: the scenario is expected to fail, so the lines must survive the exit
        int columns = 0, wet = 0, good = 0;
        double fastest = 0.0, wsum = 0.0, outSum = 0.0;
        for (float px = -8.0f; px <= 8.0f; px += 0.5f)
            for (float py = -8.0f; py <= 8.0f; py += 0.5f) {
                const float r = sqrtf(px * px + py * py);
                if (r < 1.5f || r > 8.0f) continue;
                ++columns;
                const Vector3 d2 = Vector3Normalize(Vector3Add(S.spring, Vector3Add(Vector3Scale(t1, px), Vector3Scale(t2, py))));
                const float a2 = c.field->radius + c.field->elevation(d2) + 4.0f;
                s0spot::Sample t2s, m2;
                if (!s0world::Query(*c.body, Vector3Scale(d2, a2), t2s)) continue;
                const float dpt = t2s.surfM - t2s.bedM;
                if (!(dpt > 0.02f)) continue;
                ++wet;
                if (!s0world::Query(*c.body, Vector3Scale(d2, a2 - t2s.heightM + t2s.bedM + 0.5f * dpt), m2) || !m2.underwater) continue;
                ++good;
                const Vector3 away = Vector3Normalize(Vector3Add(Vector3Scale(t1, px), Vector3Scale(t2, py)));
                outSum += dpt * (double)Vector3DotProduct(m2.velocity, away);
                fastest = std::max(fastest, (double)Vector3Length(m2.velocity));
                wsum += dpt;
            }
        fprintf(stderr, "springdiag pass columns=%d wet=%d good=%d fastest=%.6f mean=%.6f\n", columns, wet, good, fastest, wsum > 0.0 ? outSum / wsum : 0.0);
        fflush(stderr);
        return { 0.0, 0.0, -1 };
    };
    for (float x = -8.0f; x <= 8.0f; x += 0.5f)
        for (float y = -8.0f; y <= 8.0f; y += 0.5f) {
            const float r = sqrtf(x * x + y * y);
            if (r < 1.5f || r > 8.0f) continue;
            const Vector3 dir = Vector3Normalize(Vector3Add(S.spring, Vector3Add(Vector3Scale(t1, x), Vector3Scale(t2, y))));
            const float alt = c.field->radius + c.field->elevation(dir) + 4.0f;
            s0spot::Sample top, mid;
            if (!s0world::Query(*c.body, Vector3Scale(dir, alt), top)) return giveUp(x, y, "top", false, top, NAN, false, mid);
            const float depth = top.surfM - top.bedM;
            if (!(depth > 0.02f)) continue; // dry: surfM is NaN
            const float midH = alt - top.heightM + top.bedM + 0.5f * depth;
            const bool midOk = s0world::Query(*c.body, Vector3Scale(dir, midH), mid);
            if (!midOk || !mid.underwater) return giveUp(x, y, "mid", true, top, midH, midOk, mid);
            const Vector3 away = Vector3Normalize(Vector3Add(Vector3Scale(t1, x), Vector3Scale(t2, y)));
            w.out += depth * (double)Vector3DotProduct(mid.velocity, away);
            w.fastest = std::max(w.fastest, (double)Vector3Length(mid.velocity));
            weight += depth;
            ++w.wet;
        }
    if (weight > 0.0) w.out /= weight;
    return w;
}

void Run(ScenarioDef& s, bool s0) {
    s.tags = { "fluid", "water", "planet" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 300.0; // wall s: the runner streams a planet slowly (#1910)
    if (s0) s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    else s.legacyFlag = "--seed 42 --test-spring";

    s.step("find", 90.0, [s0](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (!WorldIdle()) return false; // (the flag's branch starts on an idle frame)
        if (s0) c.check("the switch is on and S0 owns this planet", s0world::Only() && s0world::Owns(*c.body));
        const Vector3 home = Vector3Scale(c.field->findSpawnDir(c.body->seed), c.field->radius);
        std::vector<Vector3> found;
        float best = 1e30f;
        for (float range : { 3000.0f, 10000.0f }) {
            Ambience_SpringsNear(*c.body, home, range, found);
            for (const Vector3& sp : found) { const float d = Vector3Distance(sp, home); if (d < best) { best = d; S.spring = sp; } }
            if (best < 1e29f) break;
        }
        if (best > 1e29f) { c.fail("no spring within 10 km"); return false; }
        const Vector3 up = Vector3Normalize(S.spring);
        c.note("nearest spring " + std::to_string(best / 1000.0f) + " km from the start (" + BiomeName(c.field->biomeAt(up, c.field->elevation(up))) + ")");
        player.spawnOn(c.world, *c.body, up);
        player.flyMode = true;
        return true;
    });
    // (#1910) The timed run starts only once the spring is a source and its basin's terrain edit is built (an idle world):
    // on the runner's slow machine those came late, the 30 s run began before the spring flowed, and it failed 8 of 20
    // runs with too little moving water. The fluid is lockstep (sim time), so from here the run is the same everywhere.
    s.step("arrive", 60.0, [](ScenarioCtx& c) {
        SpringCamera(c);
        c.waitingFor("5 s at the spring, its source added and an idle world");
        return c.t > 5.0 && SpringAdded(c) && WorldIdle();
    });
    if (s0) {
        s.step("run", 40.0, [](ScenarioCtx& c) {
            static Water before;
            static int64_t tick0 = 0;
            static bool started = false;
            SpringCamera(c);
            const s0world::World* world = s0world::Active();
            if (!world || !world->view().now) { c.fail("no S0 window"); return true; }
            if (c.t < 0.05) started = false;
            if (!started) {
                s0world::SetSpeed(6);
                before = WaterRound(c);
                tick0 = world->view().now->tick;
                started = true;
            }
            c.waitingFor("30 s of six-fold water speed");
            if (c.t <= 30.0) return false;
            s0world::SetSpeed(1);
            const Current flow = CurrentRound(c);
            if (c.check("S0 answers the current near the spring", flow.wet >= 0)) {
                c.metric("wet points 1.5 to 8 m from the spring", flow.wet, "");
                c.metric("current away from the spring, mean", flow.out, "m/s");
                c.metric("current, fastest", flow.fastest, "m/s");
                c.gt("the stream's water moves, fastest point (m/s)", flow.fastest, 0.05);
                c.gt("and runs away from the spring, mean (m/s)", flow.out, 0.0);
            }
            const Water now = WaterRound(c);
            if (before.unanswered || now.unanswered) {
                c.fail("S0 did not answer within 60 m: " + std::to_string(before.unanswered) + " then " + std::to_string(now.unanswered) + " points");
                return true;
            }
            const double total = now.near + (now.ring - before.ring);
            const float want = std::max(0.5f, 2.0f * WaterField::CellSize()); // the old scenario's bound
            c.metric("moving water", total, "m^3", false);
            c.metric("within 3 m of the spring", now.near, "m^3");
            c.metric("within 3 m at the start", before.near, "m^3");
            c.metric("3 to 60 m at the start", before.ring, "m^3");
            c.metric("water time", (world->view().now->tick - tick0) * 0.025, "s");
            c.gt("sources", s0world::SourceCount(), 0.5);
            c.gt("moving water (m^3)", total, want);
            c.lt("share within 3 m of the spring", total > 0.0 ? now.near / total : 1.0, 0.6);
            return true;
        });
        return;
    }
    s.step("run", 40.0, [](ScenarioCtx& c) {
        SpringCamera(c);
        if (c.t < 0.05) Fluid::SetSpeed(6); // fast-forward, as the flag
        c.waitingFor("30 s of six-fold fluid speed");
        if (c.t <= 30.0) return false;
        Fluid::SetSpeed(1);
        const float total = (float)Fluid::GetStats().volume, nearSrc = Fluid::FluidAt(*c.body, S.spring, 3.0f, 0);
        // (#1910) Since #1825 the stream's thin films dry in sleeping bricks too (#454: "water clings to slopes"), so far less
        // of the spring's water lingers: 1.36-1.83 m^3 after the run on this PC (10.6 m^3 with RAYLIBGAME_FLUID_NOEVAP=1). The
        // old 3 m^3 counted the lingering films. 0.5 m^3 still fails a spring that doesn't flow.
        const float want = std::max(0.5f, 2.0f * WaterField::CellSize());
        c.metric("moving water", total, "m^3", false);
        c.metric("within 3 m of the spring", nearSrc, "m^3");
        c.gt("sources", Fluid::SourceCount(), 0.5);
        c.gt("moving water (m^3)", total, want);
        c.lt("share within 3 m of the spring", total > 0.0f ? nearSrc / total : 1.0, 0.6);
        return true;
    });
}
}

SCENARIO("fluid/spring") { Run(s, false); }
SCENARIO("fluid/spring-s0") { Run(s, true); }
