// water/height-surface-drain (#3611, 3b of #3449): a pool draining through a trench, drawn by the height surface with the tick
// blend (RAYLIBGAME_WATER_HF=1, _DRAW=1, _BLEND=1). The scene is water/height-surface's basin (a bowl 1.2 m deep) with 0.8 m^3
// poured in, rested 10 s, then a trench cut from the bowl's far side running down and away; the pool drains in about 8 s to a
// thin film (the sim's own residue). Every second, while it drains:
// - the drawn corners at a blend of 0.5 are compared with the C++ twin (WaterHF::CornerAt): the surface drawn while draining
//   equals the rule;
// - the drawn surface's own height over the pool (the mean of the drawn corner heights round the pool, alpha 1) is read next to
//   the sim's volume there: the drawn surface has to FOLLOW the drain (it falls while the volume falls). A surface that froze at
//   the pour's level, or a blend that stopped following the records, fails that.
// Reported: the pool's volume at the cut and 20 s later, the drawn level at both. The recording starts at the cut (--record-on-cue;
// run with --scenario-keep for the capture). RAYLIBGAME_DRAIN_MARCHED=1 runs the same scene with the switches off (the marched
// mesh), for the A/B capture: only the volume checks apply then.
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "voxel.h"
#include "waterhf.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <vector>

namespace {
struct State {
    Vector3 feet{}, up{ 0, 1, 0 }, out{ 0, 0, 1 }, side{ 1, 0, 0 };
    double nextProbe = 1.0, atCut = 0.0;
    int probes = 0, ran = 0, drawnDiffers = 0, rises = 0;
    float twinDiff = 0.0f, firstMean = 0.0f, lastMean = 0.0f, maxRise = 0.0f;
    bool haveMean = false;
    Vector3 at(float along, float depth, float aside = 0.0f) const {
        return Vector3Add(Vector3Add(feet, Vector3Scale(out, along)), Vector3Add(Vector3Scale(side, aside), Vector3Scale(up, -depth)));
    }
} S;

constexpr float kBasinAt = 12.0f, kBasinR = 4.0f, kBasinUp = 2.8f;
constexpr float kFollowMin = 0.08f; // m: the drawn mean level falls at least this far while 0.8 m^3 drain (measured: 0.116 m)
constexpr float kRiseMax = 0.01f;   // m: it may not rise more than this between two probes (the film's ripple)
bool Marched() { static const bool on = getenv("RAYLIBGAME_DRAIN_MARCHED") && getenv("RAYLIBGAME_DRAIN_MARCHED")[0] == '1'; return on; }
// 1.5 m over the ground and clear of it (a camera 0.3 to 0.9 m over the bowl's near slope is flagged CLIPPED by the
// recorder: #3611 round 1's), 2.2 m beside the pool, looking down across it at the far shore where the waterline falls.
void LookAtPool(ScenarioCtx& c) { c.camera(S.at(kBasinAt - 0.8f, -1.5f, -2.2f), S.at(kBasinAt + 0.4f, 0.9f, 2.6f), S.up); }
}

SCENARIO("water/height-surface-drain") {
    s.tags = { "fluid", "water", "visual" }; // (visual: reads the GPU-drawn height surface, so not on the null-GL shards; the GPU runner runs it, #3611)
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day", "--no-hud", "--record-on-cue", "--record-every", "3", "--frames", "400" };
    s.timeout = 180.0;
    s.needsRender = true;
    s.env = { { "RAYLIBGAME_SPAWN_SCORE", "0" } }; // #5749: pinned to the old start; the scored start (#1883) moves the ground the basin is carved on
    if (!Marched()) s.env = { { "RAYLIBGAME_WATER_HF", "1" }, { "RAYLIBGAME_WATER_HF_DRAW", "1" }, { "RAYLIBGAME_WATER_HF_BLEND", "1" }, { "RAYLIBGAME_SPAWN_SCORE", "0" } };
    s.step("carve a basin", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        S.feet = c.body->toLocalD(player.position).toFloat();
        S.up = Vector3Normalize(S.feet);
        S.out = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        S.side = Vector3CrossProduct(S.up, S.out);
        const TerrainEdit cut{ S.at(kBasinAt, -kBasinUp), kBasinR, -1.0f, true };
        ApplyTerrainEdits(*c.body, &cut, 1, EditCause::Test);
        return true;
    });
    s.step("pour a pool and let it rest", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("the basin built, then 10 s of rest");
        LookAtPool(c);
        if (c.t < 1.0 || !WorldIdle()) return false;
        static bool poured = false;
        static double at = 0.0;
        if (!poured) { poured = true; at = c.t; Fluid::Pour(*c.body, S.at(kBasinAt, 0.9f), 0.8f); }
        return c.t - at >= 10.0;
    });
    s.step("cut the trench: the pool drains", 60.0, [](ScenarioCtx& c) {
        LookAtPool(c);
        static bool cut = false;
        static double at = 0.0;
        if (!cut) {
            cut = true; at = c.t;
            S.atCut = Fluid::FluidAt(*c.body, S.at(kBasinAt, 0.6f), 4.5f, 0);
            std::vector<TerrainEdit> edits;
            for (int k = 0; k <= 12; ++k) edits.push_back({ S.at(kBasinAt + 1.0f + 1.0f * k, 1.0f + 0.3f * k), 0.5f, -1.0f, true });
            ApplyTerrainEdits(*c.body, edits.data(), (int)edits.size(), EditCause::Test);
            c.cue();
        }
        c.waitingFor("20 s of draining");
        if (!Marched() && c.t - at >= S.nextProbe && S.nextProbe <= 20.0) {
            S.nextProbe += 1.0;
            const WaterHF::Probe p = WaterHF::RunProbe(*c.body, S.at(kBasinAt, 1.0f), 1.0f, 0.5f);
            ++S.probes;
            if (p.ran) { ++S.ran; S.drawnDiffers += p.drawnDiffers; S.twinDiff = std::max(S.twinDiff, p.maxTwinDiff); }
            // The drawn surface's height over the pool (the corners of the columns within 3 m of its centre, up over that
            // centre), next to the sim's volume there.
            const WaterHF::Probe w = WaterHF::RunProbe(*c.body, S.at(kBasinAt, 1.0f), 3.0f, 1.0f);
            if (w.ran && w.regionColumns > 0) {
                if (!S.haveMean) { S.haveMean = true; S.firstMean = w.regionMean; }
                else if (w.regionMean - S.lastMean > kRiseMax) { ++S.rises; S.maxRise = std::max(S.maxRise, w.regionMean - S.lastMean); }
                S.lastMean = w.regionMean;
                c.note(TextFormat("drain %2d s: sim volume %.3f m^3, drawn corners mean %.3f m max %.3f m over the probe centre, %d columns",
                                  S.probes, Fluid::FluidAt(*c.body, S.at(kBasinAt, 0.6f), 4.5f, 0), w.regionMean, w.regionMax, w.regionColumns));
            }
        }
        return c.t - at >= 21.0;
    });
    s.step("report", 10.0, [](ScenarioCtx& c) {
        const double left = Fluid::FluidAt(*c.body, S.at(kBasinAt, 0.6f), 4.5f, 0);
        c.note(TextFormat("pool %.3f m^3 at the cut, %.3f m^3 20 s later; drawn mean level %.3f -> %.3f m; %d probes (%d ran): drawn against the C++ twin %.4f mm, %d columns drawn by the shader but not the twin",
                          S.atCut, left, S.firstMean, S.lastMean, S.probes, S.ran, S.twinDiff * 1000.0f, S.drawnDiffers));
        c.gt("the pool held water at the cut (m^3)", S.atCut, 0.4);
        c.lt("the pool drained (m^3 left of the pool at the cut)", left, S.atCut * 0.5);
        if (Marched()) return true;
        c.check("the blend is on", Fluid::SurfaceBlendOn());
        c.gt("probes that ran while it drained", (double)S.ran, 10.0);
        c.eq("columns drawn by the shader but not by the twin", (double)S.drawnDiffers, 0.0);
        c.lt("drawn corner height against the C++ twin (mm)", S.twinDiff * 1000.0, 0.2);
        c.gt("the drawn level followed the drain (m fallen)", S.firstMean - S.lastMean, kFollowMin);
        c.eq("probes where the drawn level rose over 1 cm while the pool drained", (double)S.rises, 0.0);
        return true;
    });
}
