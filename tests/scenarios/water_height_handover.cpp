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
