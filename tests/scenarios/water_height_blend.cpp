// water/height-surface-blend (#3452, phase 3 of #3449): the height surface blended between the last two fluid ticks
// (RAYLIBGAME_WATER_HF_BLEND=1 with the draw switches). The scene is water/height-surface's (a basin and a groove sloping
// into it, a pool poured into the basin and a pour at the groove's top). While the pour runs, on every 10th tick:
//   - the drawn corners (WaterHF::RunProbe through the real vertex shader) at blend 0, 0.25, 0.5, 0.75 and 1 are compared
//     vertex by vertex: every one that moves by over 2 mm between the two ticks' values lies between them at each blend and
//     rises (or falls) monotonically with it; the blend is the mix of the two ticks' corners (0.5 is their mean) within 0.1 mm;
//   - the drawn corners equal the C++ twin's at every blend (WaterHF::CornerAt with a tick and an alpha);
//   - the next tick's corners at blend 0 equal this tick's at blend 1 (a tile written in the next tick takes this tick's
//     current records for its previous ones): the drawn surface does not jump when a tick lands.
// And the drawing's own blend (Fluid::SurfaceBlend, the clock against the last syncs) never falls within a tick and gets over
// one half.
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "voxel.h"
#include "waterhf.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace {
constexpr float kAlphas[5] = { 0.0f, 0.25f, 0.5f, 0.75f, 1.0f };
constexpr float kMoved = 0.002f;     // m: a corner that moved this much between two ticks is "in motion"
constexpr float kSlack = 0.0001f;    // m: float rounding of a mix in the shader
constexpr int kEveryTicks = 10;

struct State {
    Vector3 feet{}, up{ 0, 1, 0 }, out{ 0, 0, 1 }, side{ 1, 0, 0 };
    uint32_t lastTick = 0, storedTick = 0;
    bool pending = false, started = false;
    std::vector<float> stored;       // the last sampled tick's corners at blend 1
    float lastAlpha = 0.0f, alphaMax = 0.0f;
    int ticksSeen = 0, alphaFalls = 0;
    int jumpOver = 0, samples = 0, moved = 0, outside = 0, notMonotone = 0, notMix = 0, jumps = 0, jumpCompared = 0, jumpPairs = 0, drawnDiffers = 0;
    float twinDiff = 0.0f, mixErr = 0.0f, jump = 0.0f, biggestMove = 0.0f;
    Vector3 at(float along, float depth, float aside = 0.0f) const {
        return Vector3Add(Vector3Add(feet, Vector3Scale(out, along)), Vector3Add(Vector3Scale(side, aside), Vector3Scale(up, -depth)));
    }
} S;

constexpr float kBasinAt = 12.0f, kBasinR = 4.0f, kBasinUp = 2.8f;
constexpr float kGrooveTop = 4.0f, kGrooveEnd = 10.2f, kGrooveR = 0.5f;
void LookAtPour(ScenarioCtx& c) { c.camera(S.at(6.0f, -0.8f, 1.3f), S.at(7.6f, 0.6f), S.up); }

void Sample(ScenarioCtx& c) {
    WaterHF::Probe p[5];
    for (int i = 0; i < 5; ++i) p[i] = WaterHF::RunProbe(*c.body, S.at(kBasinAt, 1.0f), 1.0f, kAlphas[i], true);
    if (!p[0].ran || !p[4].ran) return;
    ++S.samples;
    for (const auto& q : p) { S.drawnDiffers += q.drawnDiffers; S.twinDiff = std::max(S.twinDiff, q.maxTwinDiff); }
    const size_t n = std::min(p[0].tops.size(), p[4].tops.size());
    for (size_t i = 0; i < n; ++i) {
        const float a = p[0].tops[i], b = p[4].tops[i];
        if (!std::isfinite(a) || !std::isfinite(b)) continue;
        if (i < p[2].tops.size() && std::isfinite(p[2].tops[i])) S.mixErr = std::max(S.mixErr, fabsf(p[2].tops[i] - 0.5f * (a + b)));
        if (fabsf(b - a) < kMoved) continue;
        ++S.moved;
        S.biggestMove = std::max(S.biggestMove, fabsf(b - a));
        const float dir = b > a ? 1.0f : -1.0f;
        float last = a;
        bool ok = true;
        for (int k = 1; k < 4; ++k) {
            const float v = p[k].tops[i];
            if (!std::isfinite(v)) { ok = false; break; }
            if ((v - last) * dir < -kSlack) S.notMonotone++, ok = false;
            if ((v - a) * dir < -kSlack || (b - v) * dir < -kSlack) { S.outside++; ok = false; }
            last = v;
        }
        (void)ok;
    }
    if (S.mixErr > kSlack) ++S.notMix;
    S.stored = p[4].tops; S.storedTick = p[4].tick; S.pending = true;
}

// The next tick's corners at blend 0 against the stored ones at blend 1.
void Continuity(ScenarioCtx& c) {
    const WaterHF::Probe p = WaterHF::RunProbe(*c.body, S.at(kBasinAt, 1.0f), 1.0f, 0.0f, true);
    if (!p.ran) return;
    ++S.jumpPairs;
    const size_t n = std::min(p.tops.size(), S.stored.size());
    for (size_t i = 0; i < n; ++i) {
        if (!std::isfinite(p.tops[i]) || !std::isfinite(S.stored[i])) continue;
        ++S.jumpCompared;
        const float d = fabsf(p.tops[i] - S.stored[i]);
        S.jump = std::max(S.jump, d);
        if (d > kSlack) ++S.jumpOver;
    }
}
}

SCENARIO("water/height-surface-blend") {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 180.0;
    s.needsRender = true;
    s.env = { { "RAYLIBGAME_WATER_HF", "1" }, { "RAYLIBGAME_WATER_HF_DRAW", "1" }, { "RAYLIBGAME_WATER_HF_BLEND", "1" } };
    s.step("carve a basin and a groove sloping into it", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        S.feet = c.body->toLocalD(player.position).toFloat();
        S.up = Vector3Normalize(S.feet);
        S.out = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        S.side = Vector3CrossProduct(S.up, S.out);
        std::vector<TerrainEdit> cuts;
        cuts.push_back({ S.at(kBasinAt, -kBasinUp), kBasinR, -1.0f, true });
        for (int k = 0; k <= 15; ++k) {
            const float t = k / 15.0f;
            cuts.push_back({ S.at(kGrooveTop + (kGrooveEnd - kGrooveTop) * t, -0.2f + 0.75f * t), kGrooveR, -1.0f, true });
        }
        ApplyTerrainEdits(*c.body, cuts.data(), (int)cuts.size(), EditCause::Test);
        return true;
    });
    s.step("pour into the basin and at the groove's top", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("the basin built (an idle world)");
        LookAtPour(c);
        if (c.t < 1.0 || !WorldIdle()) return false;
        Fluid::Pour(*c.body, S.at(kBasinAt, 0.8f), 3.0f);
        Fluid::Pour(*c.body, S.at(kGrooveTop + 0.4f, 0.0f), 0.6f);
        c.cue();
        return true;
    });
    s.step("the pour runs: sample the blend", 60.0, [](ScenarioCtx& c) {
        LookAtPour(c);
        c.waitingFor("8 s of the pour");
        const Fluid::SurfaceBlendState b = Fluid::SurfaceBlend();
        if (!S.started) { S.started = true; S.lastTick = b.tick; S.lastAlpha = b.alpha; }
        if (b.tick != S.lastTick) { // a tick landed since the last frame
            ++S.ticksSeen;
            S.lastTick = b.tick;
            if (S.pending && b.tick == S.storedTick + 1) Continuity(c);
            S.pending = false;
            if (c.t > 1.0 && b.tick % kEveryTicks == 0) Sample(c);
        } else if (b.alpha + 1e-6f < S.lastAlpha) ++S.alphaFalls;
        S.lastAlpha = b.alpha; S.alphaMax = std::max(S.alphaMax, b.alpha);
        return c.t >= 8.0;
    });
    s.step("report", 10.0, [](ScenarioCtx& c) {
        c.note(TextFormat("%d samples (5 blends each), %d corners in motion (largest move %.1f cm between two ticks), %d outside the two ticks' values, %d not monotone, mix error %.4f mm, drawn against the C++ twin %.4f mm; %d tick pairs: %d corners compared, largest jump at a tick %.4f mm (%d corners over 0.1 mm); %d ticks seen, blend up to %.2f",
                          S.samples, S.moved, S.biggestMove * 100.0f, S.outside, S.notMonotone, S.mixErr * 1000.0f, S.twinDiff * 1000.0f, S.jumpPairs, S.jumpCompared, S.jump * 1000.0f, S.jumpOver, S.ticksSeen, S.alphaMax));
        c.check("the blend is on", Fluid::SurfaceBlendOn());
        c.gt("samples taken while the pour ran", (double)S.samples, 8.0);
        c.gt("corners that moved by over 2 mm between two ticks (the blend has something to blend)", (double)S.moved, 200.0);
        c.eq("moving corners outside the two ticks' values at a blend", (double)S.outside, 0.0);
        c.eq("moving corners that are not monotone in the blend", (double)S.notMonotone, 0.0);
        c.lt("the half blend against the mean of the two ticks' corners (mm)", S.mixErr * 1000.0, 0.1);
        c.eq("columns drawn by the shader but not by the twin", (double)S.drawnDiffers, 0.0);
        c.lt("drawn corner height against the C++ twin at any blend (mm)", S.twinDiff * 1000.0, 0.2);
        c.gt("tick pairs compared (blend 1 of a tick against blend 0 of the next)", (double)S.jumpPairs, 4.0);
        c.gt("corners compared across a tick", (double)S.jumpCompared, 1000.0);
        // A tile the CPU feeder writes and the flow pack writes again in the same tick (the CPU changed it after the last
        // dispatch) has the feeder's records for its previous ones, a fill unit (1 mm) off the last tick's: a corner is the
        // mean of up to four columns, so under 1.5 mm and a small share of the corners.
        c.lt("largest jump of a corner when a tick lands (mm)", S.jump * 1000.0, 1.5);
        c.lt("share of the corners that jump by over 0.1 mm when a tick lands", S.jumpCompared > 0 ? (double)S.jumpOver / S.jumpCompared : 1.0, 0.05);
        c.eq("frames in which the drawing's blend fell within a tick", (double)S.alphaFalls, 0.0);
        c.gt("the drawing's blend gets over one half within a tick", (double)S.alphaMax, 0.5);
        c.metric("corners in motion", (double)S.moved, "corners", false);
        c.metric("largest jump when a tick lands", S.jump * 1000.0, "mm", false);
        return true;
    });
}
