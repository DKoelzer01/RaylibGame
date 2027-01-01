// water/height-surface-handover (#3453, phase 4 of #3449): the marched mesh gives its top surface to the height surface
// (RAYLIBGAME_WATER_HF_HANDOVER, switched live here by Fluid::SetSurfaceHandOver). The scene is water/height-surface-blend's: a
// basin with a groove sloping into it, a pool poured into the basin and a pour at the groove's top (a churning stream with a drop
// into the pool). Four ways of drawing the same water, cycled while the pour runs, each read back from the screen:
//   0 marched only (the tiles limited to none, WaterHF::SetTileLimit(0)),
//   1 the height surface drawn first, the marched mesh round it (phases 2-3),
//   2 the hand-over (tiles among the chunks nearest first, the flagged top surface held back and drawn last for what is left),
//   3 the hand-over with room for three tiles only (a store that ran out: the rest of the flagged surface comes from the second
//     pass).
// The water's footprint on the screen (blue-dominant pixels over the sand and grass) must be the same in all four within a few
// per cent: no holes where a flagged triangle was held back and nothing drew its place, none where a tile is missing. And the
// meshes carry flags (they are built whenever the draw switches are on, whatever the hand-over says: live switching needs no
// remesh), the hand-over really held chunk water back and drew tiles among the chunks, and a column's hand-over bit changing
// (churning water: simple <-> complex) is counted and reported (the class flicker of the design's risk 11).
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "voxel.h"
#include "waterhf.h"
#include "world.h"
#include <raylib.h>
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace {
struct State {
    Vector3 feet{}, up{ 0, 1, 0 }, out{ 0, 0, 1 }, side{ 1, 0, 0 };
    int mode = 0, framesInMode = 0, rounds = 0;
    long long cov[4] = {}, covRounds[4] = {};
    long long flips0 = 0;
    double t0 = 0.0;
    WaterHF::HandOverCounts counts0;
    Vector3 at(float along, float depth, float aside = 0.0f) const {
        return Vector3Add(Vector3Add(feet, Vector3Scale(out, along)), Vector3Add(Vector3Scale(side, aside), Vector3Scale(up, -depth)));
    }
} S;

constexpr float kBasinAt = 12.0f, kBasinR = 4.0f, kBasinUp = 2.8f;
constexpr float kGrooveTop = 4.0f, kGrooveEnd = 10.2f, kGrooveR = 0.5f;
void LookAtPour(ScenarioCtx& c) { c.camera(S.at(6.0f, -4.5f, 0.6f), S.at(10.0f, 0.4f), S.up); } // from above and behind the groove's top, down the stream into the pool

// How a mode draws.
void SetMode(int m) {
    Fluid::SetSurfaceHandOver(m >= 2 ? 1 : 0);
    WaterHF::SetTileLimit(m == 0 ? 0 : m == 3 ? 3 : -1);
}

// The water's pixels: blue clearly over red (sand, grass, rock are not). The whole screen counts; the camera looks at nothing else blue.
long long WaterPixels() {
    Image im = LoadImageFromScreen();
    long long n = 0;
    if (im.data && im.format == PIXELFORMAT_UNCOMPRESSED_R8G8B8A8) {
        const unsigned char* p = (const unsigned char*)im.data;
        for (int i = 0; i < im.width * im.height; ++i, p += 4) if ((int)p[2] > (int)p[0] + 14 && (int)p[2] + 10 >= (int)p[1]) ++n;
    }
    UnloadImage(im);
    return n;
}

long long FlaggedVerts(ScenarioCtx& c) {
    long long n = 0;
    for (auto& kv : c.body->nodes) n += kv.second->waterHandVerts;
    return n;
}
}

SCENARIO("water/height-surface-handover") {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 240.0;
    s.needsRender = true;
    s.env = { { "RAYLIBGAME_WATER_HF", "1" }, { "RAYLIBGAME_WATER_HF_DRAW", "1" }, { "RAYLIBGAME_WATER_HF_BLEND", "1" }, { "RAYLIBGAME_SPAWN_SCORE", "0" } }; // #5749: pinned to the old start; the scored start (#1883) moves the ground the basin and groove are carved on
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
        S.flips0 = Fluid::GetTileStats().handFlips;
        S.t0 = c.T;
        return true;
    });
    s.step("the pour runs: cycle the four ways of drawing", 90.0, [](ScenarioCtx& c) {
        LookAtPour(c);
        c.waitingFor("10 s of the pour, then 6 rounds of the four draws");
        if (c.t < 10.0) return false;
        if (S.rounds == 0 && S.mode == 0 && S.framesInMode == 0) { S.counts0 = WaterHF::GetHandOverCounts(); SetMode(0); }
        ++S.framesInMode;
        if (S.framesInMode == 3) { // two frames drawn in this mode, then read it
            S.cov[S.mode] += WaterPixels(); ++S.covRounds[S.mode];
            S.framesInMode = 0;
            S.mode = (S.mode + 1) % 4;
            if (S.mode == 0) ++S.rounds;
            SetMode(S.mode);
        }
        return S.rounds >= 6;
    });
    s.step("report", 10.0, [](ScenarioCtx& c) {
        SetMode(1); // back: the hand-over off, every tile
        WaterHF::SetTileLimit(-1);
        double cov[4];
        for (int m = 0; m < 4; ++m) cov[m] = S.covRounds[m] ? (double)S.cov[m] / S.covRounds[m] : 0.0;
        const WaterHF::HandOverCounts d = WaterHF::GetHandOverCounts();
        const Fluid::TileStats ts = Fluid::GetTileStats();
        const double flipsPerS = (double)(ts.handFlips - S.flips0) / std::max(1.0, c.T - S.t0);
        c.note(TextFormat("water pixels (mean of %d reads): marched only %.0f, grid first %.0f, hand-over %.0f, hand-over with 3 tiles %.0f; flagged vertices in the meshes %lld; hand-over frames %lld, chunk draws held back %lld, tiles drawn among the chunks %lld; %lld columns changed hand-over in %.0f s (%d tiles)",
                          S.covRounds[0], cov[0], cov[1], cov[2], cov[3], FlaggedVerts(c), d.frames - S.counts0.frames, d.held - S.counts0.held, d.tiles - S.counts0.tiles, ts.handFlips - S.flips0, c.T - S.t0, ts.tiles));
        c.gt("the pour has water on the screen (pixels)", cov[0], 2000.0);
        for (int m = 1; m < 4; ++m)
            c.between(TextFormat("water pixels %s against the marched mesh alone", m == 1 ? "(grid first)" : m == 2 ? "(hand-over)" : "(hand-over, 3 tiles)"),
                      cov[0] > 0.0 ? cov[m] / cov[0] : 0.0, 0.93, 1.07);
        c.between("water pixels of the hand-over against the grid drawn first", cov[1] > 0.0 ? cov[2] / cov[1] : 0.0, 0.97, 1.03);
        c.gt("vertices flagged as a handed-over top surface (meshes carry the flag with the switch off too)", (double)FlaggedVerts(c), 100.0);
        c.gt("hand-over frames", (double)(d.frames - S.counts0.frames), 10.0);
        c.gt("chunk draws that held their flagged surface back", (double)(d.held - S.counts0.held), 10.0);
        c.gt("tiles drawn among the chunks", (double)(d.tiles - S.counts0.tiles), 10.0);
        c.metric("columns changing hand-over a second", flipsPerS, "columns/s", false);
        return true;
    });
}

// ---------------------------------------------------------------------------------------------------------------------------
// water/height-surface-handover-look (evidence, not a check): the same scene recorded for the hand-over off and on (the shell's
// RAYLIBGAME_WATER_HF_HANDOVER; the recording is kept). Three views: a calm pool (the basin, 20 s after the pour), the stream
// down the groove into it (churning), and the drop where the stream meets the pool seen from beside it.
// ---------------------------------------------------------------------------------------------------------------------------
namespace {
bool gPoured = false;
void LookPool(ScenarioCtx& c) { c.camera(S.at(7.0f, -1.9f, 3.4f), S.at(11.5f, 0.7f), S.up); }
void LookStream(ScenarioCtx& c) { c.camera(S.at(1.5f, -2.4f, 0.6f), S.at(7.5f, 0.3f), S.up); }
void LookDrop(ScenarioCtx& c) { c.camera(S.at(7.0f, -1.7f, 2.8f), S.at(10.0f, 0.5f), S.up); }
}

SCENARIO("water/height-surface-handover-look") {
    s.tags = { "fluid", "water", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 240.0;
    s.needsRender = true;
    s.env = { { "RAYLIBGAME_WATER_HF", "1" }, { "RAYLIBGAME_WATER_HF_DRAW", "1" }, { "RAYLIBGAME_WATER_HF_BLEND", "1" }, { "RAYLIBGAME_SPAWN_SCORE", "0" } }; // #5749: pinned to the old start, as water/height-surface-handover
    s.step("carve a basin and a groove sloping into it", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        gPoured = false;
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
    s.step("pour into the basin and let it settle", 60.0, [](ScenarioCtx& c) {
        LookPool(c);
        c.waitingFor("the basin built (an idle world), then 20 s");
        if (!gPoured) {
            if (c.t < 1.0 || !WorldIdle()) return false;
            Fluid::Pour(*c.body, S.at(kBasinAt, 0.8f), 3.0f);
            gPoured = true;
            c.cue();
            S.t0 = c.t;
        }
        return c.t - S.t0 >= 20.0;
    });
    // c.grab saves a full-size frame into the folder RAYLIBGAME_SLIDE_SHOTS names (nothing without it): the A/B's still frames.
    s.step("a calm pool", 10.0, [](ScenarioCtx& c) { LookPool(c); c.waitingFor("3 s"); if (c.t < 3.0) return false; c.grab("pool"); return true; });
    s.step("the stream runs down the groove", 30.0, [](ScenarioCtx& c) {
        LookStream(c);
        c.waitingFor("6 s");
        if (S.mode == 0) { Fluid::Pour(*c.body, S.at(kGrooveTop + 0.4f, 0.0f), 0.6f); S.mode = 1; }
        if (c.t < 6.0) return false;
        c.grab("stream");
        return true;
    });
    s.step("the drop into the pool", 30.0, [](ScenarioCtx& c) {
        LookDrop(c);
        c.waitingFor("5 s");
        if (c.t < 5.0) return false;
        c.grab("drop");
        c.gt("the pool is on the screen (water pixels)", (double)WaterPixels(), 1000.0);
        c.keepCapture("the hand-over's look (#3453): pool, stream, drop");
        return true;
    });
}

// ---------------------------------------------------------------------------------------------------------------------------
// water/height-surface-handover-shore (evidence + a coverage check): the seam to generated water. water/shore-dig's scene (three
// pits dug in the beach 0.5, 3 and 6 m inland of the sea, which fill from it: simulated water beside the generated sea) with the
// height surface on; the hand-over is the shell's RAYLIBGAME_WATER_HF_HANDOVER (recorded and kept, for the A/B). The water's
// footprint with the hand-over on against off is read in this run too: the hand-over live-switched back and forth, six reads each.
// ---------------------------------------------------------------------------------------------------------------------------
namespace {
struct Shore { bool found = false; Vector3 up{}, out{}, along{}; int rounds = 0, framesIn = 0, mode = 0; long long cov[2] = {}, n[2] = {}; } SH;
Vector3 ShoreAt(ScenarioCtx& c, Vector3 dir, float h) { return Vector3Scale(dir, c.field->radius + h); }
Vector3 Beach(ScenarioCtx& c, float u, float v) {
    return Vector3Normalize(Vector3Add(Vector3Scale(SH.up, c.field->radius), Vector3Add(Vector3Scale(SH.out, -u), Vector3Scale(SH.along, v))));
}
void ShoreView(ScenarioCtx& c) {
    const Vector3 eyeDir = Beach(c, 8.0f, -5.0f), target = Beach(c, 1.5f, 0.0f);
    c.camera(ShoreAt(c, eyeDir, std::max(0.0f, c.field->elevation(eyeDir)) + 3.5f), ShoreAt(c, target, 0.0f), SH.up);
}
}

SCENARIO("water/height-surface-handover-shore") {
    s.tags = { "fluid", "water", "visual" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 300.0;
    s.needsRender = true;
    s.env = { { "RAYLIBGAME_WATER_HF", "1" }, { "RAYLIBGAME_WATER_HF_DRAW", "1" }, { "RAYLIBGAME_WATER_HF_BLEND", "1" }, { "RAYLIBGAME_SPAWN_SCORE", "0" } }; // #5749: pinned to the old start, as water/height-surface-handover
    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("find the nearest shore", 1.0, [](ScenarioCtx& c) {
        SH = Shore{};
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
        const float R = c.field->radius;
        float best = 1e30f;
        for (int k = 0; k < 16; ++k) {
            const float a = 6.2831853f * k / 16.0f;
            const Vector3 dirT = Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a)));
            Vector3 prev = home;
            for (float d = 2.0f; d < 4000.0f && d < best; d += 2.0f) {
                const Vector3 dd = Vector3Normalize(Vector3Add(Vector3Scale(home, R), Vector3Scale(dirT, d)));
                if (c.field->elevation(dd) < 0.0f) {
                    best = d; SH.found = true; SH.up = dd;
                    SH.out = Vector3Normalize(Vector3Subtract(Vector3Scale(dd, R), Vector3Scale(prev, R)));
                    SH.along = Vector3Normalize(Vector3CrossProduct(dd, SH.out));
                    break;
                }
                prev = dd;
            }
        }
        if (!c.check("a sea shore within 4 km of the start", SH.found)) { c.fail("no shore"); return true; }
        return true;
    });
    s.step("the shore before", 30.0, [](ScenarioCtx& c) { ShoreView(c); c.waitingFor("the shore built (an idle world), then 2 s"); return c.t > 2.0 && WorldIdle(); });
    s.step("dig three pits", 1.0, [](ScenarioCtx& c) {
        ShoreView(c);
        std::vector<TerrainEdit> cut;
        for (float u : { 0.5f, 3.0f, 6.0f }) {
            const Vector3 d = Beach(c, u, 0.0f);
            const float g = c.field->elevation(d);
            for (int k = 0; k < 3; ++k) cut.push_back({ ShoreAt(c, d, g - 0.6f - 0.6f * k), 1.2f, -1.0f, true });
        }
        ApplyTerrainEdits(*c.body, cut.data(), cut.size(), EditCause::Test);
        c.cue();
        return true;
    });
    s.step("watch the pits fill", 60.0, [](ScenarioCtx& c) { ShoreView(c); c.waitingFor("15 s of water"); return c.t >= 15.0; });
    s.step("the hand-over on and off, live", 60.0, [](ScenarioCtx& c) {
        ShoreView(c);
        c.waitingFor("6 rounds of both");
        ++SH.framesIn;
        if (SH.framesIn == 3) { // two frames drawn in the mode, then read it
            SH.cov[SH.mode] += WaterPixels(); ++SH.n[SH.mode];
            SH.framesIn = 0;
            SH.mode = 1 - SH.mode;
            if (SH.mode == 0) ++SH.rounds;
            Fluid::SetSurfaceHandOver(SH.mode);
        }
        return SH.rounds >= 6;
    });
    s.step("report", 10.0, [](ScenarioCtx& c) {
        Fluid::SetSurfaceHandOver(-1);
        const double off = SH.n[0] ? (double)SH.cov[0] / SH.n[0] : 0.0, on = SH.n[1] ? (double)SH.cov[1] / SH.n[1] : 0.0;
        c.note(TextFormat("water pixels (mean of %lld reads): hand-over off %.0f, on %.0f; flagged vertices %lld", SH.n[0], off, on, FlaggedVerts(c)));
        c.gt("the shore and its pits have water on the screen (pixels)", off, 2000.0);
        c.between("water pixels with the hand-over on against off", off > 0.0 ? on / off : 0.0, 0.97, 1.03);
        c.grab("shore");
        c.keepCapture("the seam between simulated and generated water with the hand-over (#3453)");
        return true;
    });
}
