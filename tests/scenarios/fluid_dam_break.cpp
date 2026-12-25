// fluid/dam-break (#870, moved from --test-dam-break, #680): a physics reference. A channel 4 m wide and 2.5 m deep; its first
// 20 m hold water 2 m deep behind a 2 m wall of ground, which is cut away. Ritter's solution for a dam break on a dry,
// frictionless bed: the front runs at 2 sqrt(g h0), the depth at the dam is 4/9 h0 and the discharge (8/27) sqrt(g) h0^1.5
// per metre of width. Measured in the first 3 s (the wave reflected off the reservoir's back reaches the dam at ~4.5 s).
// PASS (as the flag): the reservoir filled over 1.5 m and the mean front speed to 10 m is 0.4-1.3 of theory.
// fluid/dam-break-cpu (#747): the twin on the CPU kernel (the only one since #4907), generous bounds (5 m within 1.0 s, 10 m within 2.5 s).
#include "scenario.h"
#include "s0_water_helper.h"
#include "fluid.h"
#include "waterfield.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>

namespace {
struct State {
    Vector3 home{}, ax{}, ay{};
    float r0 = 0.0f, h0 = 0.0f, floor = -2.5f, poured = 0.0f, depthDam = -1.0f, qDam = 0.0f, vol1 = -1.0f, vol2 = -1.0f;
    bool qAnswered = false, flowUnanswered = false;
    double front[3] = { -1.0, -1.0, -1.0 }, nextPour = 0.0;
    int k = 0;
    Vector3 pt(float x, float y, float h) const { // x along the channel, y across, h over the ground (m), body-local
        const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(home, r0), Vector3Add(Vector3Scale(ax, x), Vector3Scale(ay, y))));
        return Vector3Scale(d, r0 + h);
    }
    TerrainEdit box(float x0, float x1) const { // the channel's cut from x0 to x1, up through the air (#693)
        TerrainEdit e{};
        e.center = pt(0.5f * (x0 + x1), 0.0f, 0.25f);
        e.carve = true; e.box = true; e.half = { 0.5f * (x1 - x0), 2.0f, 2.75f };
        e.ax = ax; e.ay = ay; e.az = Vector3Normalize(e.center);
        e.radius = Vector3Length(e.half);
        return e;
    }
    float depthAt(const Planetoid& p, float x) const { const float s = Fluid::SurfaceAbove(p, pt(x, 0.0f, floor + 0.55f), 4.0f); return s > 0.0f ? s + 0.55f : 0.0f; }
    bool s0DepthAt(const Planetoid& p, float x, float& depth) const { // S0 only: depth over the bed (m), false if unanswered
        s0spot::Sample s;
        if (!s0world::Query(p, pt(x, 0.0f, floor + 0.55f), s)) return false;
        depth = std::isnan(s.surfM) ? 0.0f : s.surfM - s.bedM; // answered dry: 0 m
        return true;
    }
    bool s0WetAt(const Planetoid& p, float x, bool& wet) const { // S0 only: water over the bed at this x, false if unanswered
        s0spot::Sample s;
        if (!s0world::Query(p, pt(x, 0.0f, floor + 0.5f), s)) return false;
        wet = !std::isnan(s.surfM) && s.surfM > s.bedM;
        return true;
    }
    void camera(ScenarioCtx& c) const { c.camera(pt(-4.0f, -9.0f, 9.0f), pt(-4.0f, 0.0f, -2.0f), home); } // over the wall
} S;
}

static void Build(ScenarioDef& s, bool cpu) {
    s.tags = { "fluid", "water", "physics-reference" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 150.0;
    s.legacyFlag = "--sandbox --day --test-dam-break";

    // The legacy test starts at 2 s of play once the world has been idle (#814: thread timing must not pick the phase).
    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        return c.T >= 2.0 && WorldIdle();
    });
    s.step("dig", 1.0, [](ScenarioCtx& c) {
        S.home = c.field->findSpawnDir(c.body->seed);
        S.ax = Vector3Normalize(Vector3CrossProduct(S.home, { 0, 1, 0 })); S.ay = Vector3CrossProduct(S.ax, S.home);
        S.r0 = c.field->radius + c.field->elevation(S.home);
        std::vector<TerrainEdit> cut = { S.box(-20.0f, 0.0f), S.box(2.0f, 50.0f) }; // a 2 m wall (#691)
        ApplyTerrainEdits(*c.body, cut.data(), cut.size(), EditCause::Test);
        c.note("a 20 m reservoir behind a 2 m wall, a 50 m channel, 4 m wide, 2.5 m deep (cells " + std::to_string(WaterField::CellSize()) + " m)");
        S.camera(c);
        return true;
    });
    // Fill to 2 m: 0.25 m^3 every 0.1 s over the floor, kept 6.4 m from the wall (#691, #680); done at a 2 m mean depth or 200 m^3.
    s.step("fill", 90.0, [](ScenarioCtx& c) {
        S.camera(c);
        c.waitingFor("a 2 m mean depth (" + std::to_string((int)S.poured) + " m^3 poured)");
        if (c.t < 2.0) return false;
        if (c.t >= S.nextPour) {
            S.nextPour = c.t + 0.1;
            const float x = -19.0f + 1.4f * (float)(S.k % 10), y = (S.k / 10) % 2 ? 1.0f : -1.0f;
            ++S.k;
            if (s0world::Only()) { const float r = s0water::Pour(*c.body, S.pt(x, y, -2.3f), 0.25f); if (r >= 0.0f) S.poured += r; }
            else S.poured += Fluid::Pour(*c.body, S.pt(x, y, -2.3f), 0.25f);
        }
        if (s0world::Only()) { // mean depth from S0 probes (floor still -2.5f, so the probe is at -1.95f as legacy)
            float sum = 0.0f;
            for (float x : { -18.0f, -14.0f, -10.0f, -6.0f, -2.0f }) { float d = 0.0f; if (!S.s0DepthAt(*c.body, x, d)) { if (c.t > 85.0) c.fail("fill: S0 Query unanswered after pouring"); return false; } sum += d; }
            return sum / 5.0f >= 2.0f || S.poured >= 200.0f;
        }
        float sum = 0.0f;
        for (float x : { -18.0f, -14.0f, -10.0f, -6.0f, -2.0f }) { const float sf = Fluid::SurfaceAbove(*c.body, S.pt(x, 0.0f, -2.5f + 0.55f), 4.0f); sum += sf > 0.0f ? sf + 0.55f : 0.0f; }
        return sum / 5.0f >= 2.0f || S.poured >= 200.0f;
    });
    s.step("calm", 45.0, [](ScenarioCtx& c) {
        S.camera(c);
        c.waitingFor("the water asleep");
        if (s0world::Only()) { // S0: answered probes stand in for Asleep
            bool answered = true;
            for (float x : { -18.0f, -14.0f, -10.0f, -6.0f, -2.0f }) { float d = 0.0f; if (!S.s0DepthAt(*c.body, x, d)) answered = false; }
            return (c.t > 8.0 && answered) || c.t > 40.0;
        }
        return (c.t > 8.0 && Fluid::Asleep()) || c.t > 40.0;
    });
    s.step("break", s0world::Only() ? 10.0 : 1.0, [](ScenarioCtx& c) {
        S.camera(c);
        for (float h = -1.0f; h > -3.0f; h -= 0.02f) if (c.body->densityAt(S.pt(-10.0f, 0.0f, h)) >= ISO_LEVEL) { S.floor = h; break; }
        if (s0world::Only()) {
            float d = 0.0f; if (!S.s0DepthAt(*c.body, -10.0f, d)) return false;
            S.h0 = d;
            float beyondD = 0.0f; if (!S.s0DepthAt(*c.body, 10.0f, beyondD)) return false;
            const float beyond = beyondD; // m of depth past the wall (metric below keeps its name/unit)
            std::vector<TerrainEdit> cut = { S.box(-0.2f, 2.2f) }; // the wall goes
            ApplyTerrainEdits(*c.body, cut.data(), cut.size(), EditCause::Test);
            c.cue();
            c.metric("reservoir depth", S.h0, "m", false);
            c.metric("poured", S.poured, "m^3", false);
            c.metric("past the wall before the break", beyond, "m^3");
            return true;
        }
        S.h0 = S.depthAt(*c.body, -10.0f);
        const float beyond = Fluid::WaterAt(*c.body, S.pt(10.0f, 0.0f, S.floor + 0.5f), 4.0f);
        std::vector<TerrainEdit> cut = { S.box(-0.2f, 2.2f) }; // the wall goes
        ApplyTerrainEdits(*c.body, cut.data(), cut.size(), EditCause::Test);
        c.cue();
        c.metric("reservoir depth", S.h0, "m", false);
        c.metric("poured", S.poured, "m^3", false);
        c.metric("past the wall before the break", beyond, "m^3");
        return true;
    });
    s.step("flow", 10.0, [cpu](ScenarioCtx& c) {
        S.camera(c);
        const double t = c.t;
        const float dist[3] = { 5.0f, 10.0f, 20.0f };
        if (s0world::Only()) {
            for (int i = 0; i < 3; ++i) { bool wet = false; if (S.front[i] < 0.0 && S.s0WetAt(*c.body, 2.0f + dist[i], wet) && wet) S.front[i] = t; }
            if (t > 1.4 && S.depthDam < 0.0f) { float d = 0.0f; if (S.s0DepthAt(*c.body, 1.0f, d)) S.depthDam = d; }
            { // discharge at the dam: depth * along-channel velocity * 4 m channel width
                s0spot::Sample s;
                if (s0world::Query(*c.body, S.pt(2.5f, 0.0f, -1.8f), s)) {
                    if (s.underwater) { S.qAnswered = true; const float q = (s.surfM - s.bedM) * Vector3DotProduct(s.velocity, S.ax) * 4.0f; if (t > 1.0 && t < 2.0) S.qDam = std::max(S.qDam, q); }
                } else S.flowUnanswered = true;
            }
            auto downstream = [&]() -> float { float v = 0.0f; for (float x = 4.5f; x < 50.0f; x += 4.0f) { float d = 0.0f; if (!S.s0DepthAt(*c.body, x, d)) return -1.0f; v += d * 4.0f * 4.0f; } return v; };
            if (t > 1.0 && S.vol1 < 0.0f) { const float v = downstream(); if (v >= 0.0f) S.vol1 = v; }
            if (t > 2.0 && S.vol2 < 0.0f) { const float v = downstream(); if (v >= 0.0f) S.vol2 = v; }
        } else {
            for (int i = 0; i < 3; ++i)
                if (S.front[i] < 0.0 && Fluid::WaterAt(*c.body, S.pt(2.0f + dist[i], 0.0f, S.floor + 0.5f), 0.5f) > 0.02f) S.front[i] = t;
            if (t > 1.4 && S.depthDam < 0.0f) S.depthDam = S.depthAt(*c.body, 1.0f);
            const float qNow = Vector3DotProduct(Fluid::FlowAt(*c.body, S.pt(2.5f, 0.0f, -1.8f), 2.0f), S.ax);
            if (t > 1.0 && t < 2.0) S.qDam = std::max(S.qDam, qNow);
            auto downstream = [&]() { float v = 0.0f; for (float x = 4.5f; x < 50.0f; x += 4.0f) v += Fluid::WaterAt(*c.body, S.pt(x, 0.0f, S.floor + 2.0f), 2.0f); return v; };
            if (t > 1.0 && S.vol1 < 0.0f) S.vol1 = downstream();
            if (t > 2.0 && S.vol2 < 0.0f) S.vol2 = downstream();
        }
        c.waitingFor("3 s after the break");
        if (t <= 3.0) return false;
        if (s0world::Only() && (!S.qAnswered || S.vol1 < 0.0f || S.vol2 < 0.0f))
            c.fail("flow: S0 Query unanswered: qAnswered=" + std::string(S.qAnswered ? "true" : "false") + " vol1=" + std::to_string(S.vol1) + " vol2=" + std::to_string(S.vol2) + " flowUnanswered=" + std::string(S.flowUnanswered ? "true" : "false"));
        const float g = 9.81f, ct = 2.0f * sqrtf(g * std::max(S.h0, 0.01f));
        const float dTheory = 4.0f / 9.0f * S.h0, qTheory = 8.0f / 27.0f * sqrtf(g) * powf(S.h0, 1.5f) * 4.0f;
        const float speed = S.front[1] > 0.0 ? 10.0f / (float)S.front[1] : 0.0f;
        c.metric("front at 5 m", S.front[0], "s"); c.metric("front at 10 m", S.front[1], "s"); c.metric("front at 20 m", S.front[2], "s");
        c.metric("front speed / theory", speed / ct, "", false);
        c.metric("depth at the dam / theory", S.depthDam / std::max(dTheory, 0.01f), "", false);
        c.metric("discharge / theory", S.qDam / std::max(qTheory, 0.01f), "", false);
        c.metric("discharge by volume / theory", (S.vol2 - S.vol1) / std::max(qTheory, 0.01f), "", false);
        if (cpu) {
            // (#747) CPU twin: generous bounds - the front reaches 5 m within 1.0 s and 10 m within 2.5 s of sim
            // time (theory 2 sqrt(g h0): 0.56 / 1.13 s); a CPU speed regression fails here.
            c.check("front reached 5 m within 1.0 s", S.front[0] > 0.0 && S.front[0] <= 1.0, std::to_string(S.front[0]) + " s");
            c.check("front reached 10 m within 2.5 s", S.front[1] > 0.0 && S.front[1] <= 2.5, std::to_string(S.front[1]) + " s");
        } else {
            // The legacy verdict: h0 > 1.5, the front reached 10 m, its mean speed 0.4-1.3 of theory.
            c.gt("reservoir depth (m)", S.h0, 1.5);
            c.check("front reached 10 m", S.front[1] > 0.0, std::to_string(S.front[1]) + " s");
            c.between("front speed / theory", speed / ct, 0.4, 1.3);
        }
        return true;
    });
}

SCENARIO("fluid/dam-break") { Build(s, false); }
SCENARIO("fluid/dam-break-cpu") { Build(s, true); }
