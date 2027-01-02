// water/height-surface (#3451, phase 2 of #3449): the height surface of near simulated water. With RAYLIBGAME_WATER_HF=1 and
// RAYLIBGAME_WATER_HF_DRAW=1 every tile (a fluid brick's 16 x 16 column records, #3450) is drawn as a grid whose corner
// heights are shared by the columns round each corner (resources/water_surface.vs, the miplands join rule), also across
// brick borders. In the sandbox a shallow basin is carved with a groove sloping into it; water is poured into the basin (a
// still pool) and at the groove's top (a pour on a slope). WaterHF::RunProbe then draws every tile through the real vertex
// shader into a transform feedback buffer, reads the vertices back and compares them with the rule's C++ twin over the
// downloaded tile buffer (WaterHF::CornerAt). Checked, while the pour runs and once the pool rests:
//   - the drawn corner heights equal the twin's (the surface matches the records; RAYLIBGAME_WATER_HF_CHECK=1 also holds the
//     tile buffer equal to the C++ column records, as fluid/column-records);
//   - corner continuity: two adjacent simple columns have the same height at the corners they share, within the same brick
//     and across brick borders: those that join by phase 2's test (the lower surface reaches the higher bed: a pool) and,
//     with the sheet rule (#3531), those it leaves apart (a slope, a shore, a pour: the bed steps by more than the water
//     is deep) and the two sides of a real drop (closed);
//   - the thin sheet on the groove's and the bowl's slopes lies on the terrain: its drawn corners against a ray cast down
//     onto the drawn ground (RAYLIBGAME_WATER_HF_JOIN=1 runs phase 2's rule for the A/B: its terraces are reported);
//   - the resting pool's corners lie within 3 cm of each other and of Fluid::SurfaceAbove's level.
// The camera stays low beside the groove while the pour runs, then low on the pool's edge: with --record-on-cue the
// recording starts at the pour. water/height-surface-marched is the same scene with both switches off (the marched mesh
// alone): the BEFORE of a before/after capture, and a check that nothing is drawn from the tiles then.
//
// "Up" is the direction from the body's centre (the sandbox player stands some 60 km from it), as a fluid site takes it
// (SiteFor); the scene is laid out in that frame, as fluid/column-records.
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
struct State {
    Vector3 feet{}, up{ 0, 1, 0 }, out{ 0, 0, 1 }, side{ 1, 0, 0 }; // up: from the body's centre; out, side: along the ground
    // The probes while the pour runs, folded: the worst of each number.
    int probes = 0, probesRan = 0, drawnDiffers = 0, outOfRange = 0, joinedPairs = 0, borderPairs = 0, openPairs = 0, openBorderPairs = 0, dropPairs = 0, columns = 0;
    float twinDiff = 0.0f, slopeDiff = 0.0f, joinedStep = 0.0f, openStep = 0.0f, dropStep = 0.0f, drop = 0.0f;
    // Drawn corners of the thin sheet on the groove's and the bowl's slopes against the terrain under them (m): how many
    // were held against it, how many found no ground, the lowest, highest and summed height over it.
    struct Gap { int n = 0, noGround = 0; float lo = 1e9f, hi = -1e9f; double sum = 0.0; } gap;
    double nextProbe = 1.0;
    WaterHF::Totals drawn0{};
    // A point `along` m out from the player on the ground and `depth` m under it.
    Vector3 at(float along, float depth, float aside = 0.0f) const {
        return Vector3Add(Vector3Add(feet, Vector3Scale(out, along)), Vector3Add(Vector3Scale(side, aside), Vector3Scale(up, -depth)));
    }
    void fold(const WaterHF::Probe& p) {
        ++probes;
        if (!p.ran) return;
        ++probesRan;
        drawnDiffers += p.drawnDiffers; outOfRange += p.outOfRange;
        joinedPairs += p.joinedPairs; borderPairs += p.joinedBorderPairs; openPairs += p.openPairs; openBorderPairs += p.openBorderPairs; dropPairs += p.dropPairs; columns += p.columns;
        twinDiff = std::max(twinDiff, p.maxTwinDiff); slopeDiff = std::max(slopeDiff, p.maxTwinSlopeDiff);
        joinedStep = std::max(joinedStep, p.maxJoinedStep); openStep = std::max(openStep, p.maxOpenStep);
        dropStep = std::max(dropStep, p.maxDropStep); drop = std::max(drop, p.maxDrop);
    }
} S;
// The probe's thin-sheet corners against the drawn terrain: a ray down the body's up from 0.6 m over each (at most 300 of
// them, evenly taken). A corner the ray finds no ground under within 1.6 m is counted, not measured.
void HoldAgainstTerrain(ScenarioCtx& c, const WaterHF::Probe& p, State::Gap& g) {
    const size_t stride = std::max<size_t>(1, (p.sheetCorners.size() + 299) / 300);
    for (size_t i = 0; i < p.sheetCorners.size(); i += stride) {
        const Vector3 at = p.sheetCorners[i];
        const Ray ray{ c.body->toWorld(Vector3Add(at, Vector3Scale(S.up, 0.6f))), Vector3Negate(c.body->dirToWorld(S.up)) };
        TerrainHit hit;
        if (!RaycastTerrain(c.world, ray, 1.6f, hit) || hit.planetoid != c.body) { ++g.noGround; continue; }
        const float over = Vector3DotProduct(Vector3Subtract(at, hit.local), S.up);
        ++g.n; g.lo = std::min(g.lo, over); g.hi = std::max(g.hi, over); g.sum += over;
    }
}
// The basin: a ball of 4 m centred 2.8 m over the ground, 12 m out: a bowl 1.2 m deep and 5.7 m across with a gentle shore.
constexpr float kBasinAt = 12.0f, kBasinR = 4.0f, kBasinUp = 2.8f;
// The groove: 0.5 m balls from 4 m out (its bed 0.3 m under the ground) down to the bowl's side (1.05 m under).
constexpr float kGrooveTop = 4.0f, kGrooveEnd = 10.2f, kGrooveR = 0.5f;
constexpr float kPoolProbeDepth = 1.0f; // the pool's level is asked over a point this far under the ground at the basin's centre (0.2 m over its bed)
// The sheet rule's checks (#3531): the least numbers of pairs and corners the scene must give for them to mean something
// (GUESS: about a third of what the run gave: 1792, 429, 232, 911), and how far a thin sheet's drawn corner may lie from
// the drawn terrain (cm, GUESS: the sheet is up to 8 cm deep and the fluid's bed is stepped, up to 12.5 cm high against
// the real ground; the run gave -1.8 to 19.0 cm with the sheet rule, -12.5 to 27.6 cm with the join rule's level squares).
constexpr double kOpenPairsPour = 600.0, kOpenBorderPairsPour = 140.0, kOpenPairsRest = 75.0, kSheetCornersPour = 300.0;
constexpr double kSheetUnderCm = 6.0, kSheetOverCm = 24.0;

void LookAtPour(ScenarioCtx& c) { c.camera(S.at(6.0f, -0.8f, 1.3f), S.at(7.6f, 0.6f), S.up); }      // low beside the groove, looking down it
void LookAtPoolEdge(ScenarioCtx& c) { c.camera(S.at(kBasinAt - 3.1f, -0.3f, 0.9f), S.at(kBasinAt - 1.9f, 0.65f, -0.3f), S.up); } // low on the bowl's rim, on the waterline

void Build(ScenarioDef& s, bool surface) {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 180.0;
    s.needsRender = true; // the grid has to be drawn for the draw counts (and for a capture)
    if (surface) s.env = { { "RAYLIBGAME_WATER_HF", "1" }, { "RAYLIBGAME_WATER_HF_DRAW", "1" }, { "RAYLIBGAME_WATER_HF_CHECK", "1" }, { "RAYLIBGAME_SPAWN_SCORE", "0" } }; // #5749: pinned to the old start; the scored start (#1883) moves the ground the basin and groove are carved on
    else s.env = { { "RAYLIBGAME_SPAWN_SCORE", "0" } }; // #5749: same pin for the marched variant
    // (#3537) the surface variant needs compute (the tile buffer): the GPU filter skips it elsewhere.
    if (surface) s.needsGpuFluid = true;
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
        c.note(TextFormat("player at %.1f %.1f %.1f (body-local): up %.2f %.2f %.2f, the groove runs along %.2f %.2f %.2f", S.feet.x, S.feet.y, S.feet.z, S.up.x, S.up.y, S.up.z, S.out.x, S.out.y, S.out.z));
        return true;
    });
    s.step("pour into the basin and at the groove's top", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("the basin built (an idle world)");
        LookAtPour(c);
        if (c.t < 1.0 || !WorldIdle()) return false;
        Fluid::Pour(*c.body, S.at(kBasinAt, 0.8f), 3.0f);          // the pool
        Fluid::Pour(*c.body, S.at(kGrooveTop + 0.4f, 0.0f), 0.6f); // the pour on the slope
        S.drawn0 = WaterHF::GetTotals();
        c.cue();
        return true;
    });
    s.step("the pour runs down the groove: probe the drawn surface", 30.0, [surface](ScenarioCtx& c) {
        LookAtPour(c);
        c.waitingFor("8 s of the pour");
        if (surface && c.t >= S.nextProbe) { // 1, 2, 3 ... 7 s after the pour
            S.nextProbe += 1.0;
            const WaterHF::Probe p = WaterHF::RunProbe(*c.body, S.at(kBasinAt, kPoolProbeDepth), 1.0f);
            S.fold(p);
            HoldAgainstTerrain(c, p, S.gap);
        }
        return c.t >= 8.0;
    });
    s.step("the pool comes to rest: probe it", 40.0, [surface](ScenarioCtx& c) {
        LookAtPoolEdge(c);
        c.waitingFor("14 s of the pool");
        if (c.t < 14.0) return false;
        const WaterHF::Totals drawn = WaterHF::GetTotals();
        const float inBasin = Fluid::FluidAt(*c.body, S.at(kBasinAt, 0.6f), 3.2f, 0);
        c.note(TextFormat("water after 22 s: %.2f m^3 in the basin of 3.6 poured, %.2f in all", inBasin, Fluid::GetStats().volume));
        c.gt("the pool is in the basin (m^3 of 3.6 poured, 3.0 of it into the basin)", inBasin, 2.9);
        if (!surface) {
            c.check("the switches are off", !Fluid::SurfaceDrawOn());
            c.eq("tiles drawn by the height surface with the switches off", (double)(drawn.tiles - S.drawn0.tiles), 0.0);
            c.eq("tiles held with the switches off", (double)Fluid::GetTileStats().tiles, 0.0);
            return true;
        }
        const Vector3 poolPoint = S.at(kBasinAt, kPoolProbeDepth);
        const WaterHF::Probe rest = WaterHF::RunProbe(*c.body, poolPoint, 1.0f);
        State::Gap restGap;
        HoldAgainstTerrain(c, rest, restGap);
        const bool sheet = !WaterHF::JoinRuleOn(); // RAYLIBGAME_WATER_HF_JOIN=1: phase 2's rule, for the A/B (its terraces are reported, not judged)
        const float level = Fluid::SurfaceAbove(*c.body, poolPoint, 2.0f);
        const Fluid::TileStats ts = Fluid::GetTileStats();
        const long long frames = drawn.frames - S.drawn0.frames;
        c.note(TextFormat("while the pour ran: %d probes, %d simple columns, %d joined pairs (%d across a brick border) with a largest step of %.2f mm, %d open pairs with a largest step of %.1f cm; drawn against the C++ twin: %.4f mm at most",
                          S.probesRan, S.columns, S.joinedPairs, S.borderPairs, S.joinedStep * 1000.0f, S.openPairs, S.openStep * 100.0f, S.twinDiff * 1000.0f));
        c.note(TextFormat("at rest: %d tiles, %d simple columns (%d vertices compared), %d joined pairs (%d across a brick border), largest step %.2f mm; %d open pairs; pool region: %d columns, corners %.1f to %.1f cm over the probe point (mean %.1f), Fluid::SurfaceAbove %.1f cm, largest normal tilt %.2f degrees",
                          rest.tiles, rest.columns, rest.vertices, rest.joinedPairs, rest.joinedBorderPairs, rest.maxJoinedStep * 1000.0f, rest.openPairs,
                          rest.regionColumns, rest.regionMin * 100.0f, rest.regionMax * 100.0f, rest.regionMean * 100.0f, level * 100.0f, rest.regionMaxTilt));
        c.note(TextFormat("corner rule: %s. Pairs the join test leaves open (a slope, a shore, a pour, a drop): %d while the pour ran (%d across a brick border), largest step %.2f mm; %d at rest (%d across a border), largest step %.2f mm. Real drops (the lower surface over a cell under the higher bed): %d pairs while the pour ran, the highest %.0f cm, largest step %.2f mm; %d at rest",
                          sheet ? "sheet (#3531)" : "join (phase 2, RAYLIBGAME_WATER_HF_JOIN=1)", S.openPairs, S.openBorderPairs, S.openStep * 1000.0f, rest.openPairs, rest.openBorderPairs, rest.maxOpenStep * 1000.0f,
                          S.dropPairs, S.drop * 100.0f, S.dropStep * 1000.0f, rest.dropPairs));
        c.note(TextFormat("thin sheet on a slope against the terrain under it: while the pour ran %d corners, %.1f to %.1f cm over it (mean %.1f), %d without ground under them; at rest %d corners, %.1f to %.1f cm (mean %.1f), %d without ground",
                          S.gap.n, S.gap.n ? S.gap.lo * 100.0f : 0.0f, S.gap.n ? S.gap.hi * 100.0f : 0.0f, S.gap.n ? (float)(S.gap.sum / S.gap.n) * 100.0f : 0.0f, S.gap.noGround,
                          restGap.n, restGap.n ? restGap.lo * 100.0f : 0.0f, restGap.n ? restGap.hi * 100.0f : 0.0f, restGap.n ? (float)(restGap.sum / restGap.n) * 100.0f : 0.0f, restGap.noGround));
        c.check("both switches are on", Fluid::SurfaceDrawOn());
        c.check("the tile buffer exists", ts.onGpu);
        c.eq("columns whose tile record and C++ record differ (the rule of fluid/column-records)", (double)ts.mismatches, 0.0);
        c.gt("frames the grid was drawn in", (double)frames, 600.0);
        // The surface matches the records: what the vertex shader drew is what the rule gives over the tile buffer.
        c.gt("probes that ran while the pour ran (one a second for 8 s)", (double)S.probesRan, 6.5);
        c.check("the probe at rest ran", rest.ran);
        c.gt("simple columns probed while the pour ran", (double)S.columns, 800.0);
        c.eq("columns drawn by the shader but not simple, or the reverse", (double)(S.drawnDiffers + rest.drawnDiffers), 0.0);
        c.lt("drawn corner height against the C++ twin, while the pour ran (mm)", S.twinDiff * 1000.0, 0.2);
        c.lt("drawn corner height against the C++ twin, at rest (mm)", rest.maxTwinDiff * 1000.0, 0.2);
        c.lt("drawn normal against the C++ twin (largest component difference)", std::max(S.slopeDiff, rest.maxTwinSlopeDiff), 0.002);
        c.eq("drawn corners outside the surfaces round them (the sheet rule: films count, and a dry column takes it down by the depth at most; the join rule: by a quarter of their range)", (double)(S.outOfRange + rest.outOfRange), 0.0);
        // Corner continuity: no step between adjacent quads whose columns join, within a brick and across its borders.
        c.gt("joined column pairs checked while the pour ran", (double)S.joinedPairs, 1500.0);
        c.gt("... of them across a brick border", (double)S.borderPairs, 50.0);
        c.lt("largest step at a corner two joined columns share, while the pour ran (mm)", S.joinedStep * 1000.0, 0.5);
        c.gt("joined column pairs checked at rest", (double)rest.joinedPairs, 300.0);
        c.gt("... of them across a brick border", (double)rest.joinedBorderPairs, 10.0);
        c.lt("largest step at a corner two joined columns share, at rest (mm)", rest.maxJoinedStep * 1000.0, 0.5);
        // The sheet rule (#3531): slopes, shores and pours. Columns the join test leaves apart (the bed steps by more than
        // the water is deep) share their corners too: no terraces, no gaps; a real drop is closed; and the thin sheet lies
        // on the ground, not in level squares over and under it.
        if (sheet) {
            c.gt("column pairs the join test leaves open, checked while the pour ran", (double)S.openPairs, kOpenPairsPour);
            c.gt("... of them across a brick border", (double)S.openBorderPairs, kOpenBorderPairsPour);
            c.lt("largest step at a corner two such columns share, while the pour ran (mm)", S.openStep * 1000.0, 0.5);
            c.gt("column pairs the join test leaves open, checked at rest (the shore)", (double)rest.openPairs, kOpenPairsRest);
            c.lt("largest step at a corner two such columns share, at rest (mm)", rest.maxOpenStep * 1000.0, 0.5);
            c.lt("largest step at a corner the two sides of a real drop share (mm; closed)", S.dropStep * 1000.0, 0.5);
            c.gt("thin-sheet corners on a slope held against the terrain, while the pour ran", (double)S.gap.n, kSheetCornersPour);
            c.lt("... the share of them with no ground within reach under them", S.gap.n + S.gap.noGround > 0 ? (double)S.gap.noGround / (S.gap.n + S.gap.noGround) : 1.0, 0.02);
            c.gt("... the lowest of them against the terrain (cm; under: hidden in the ground)", S.gap.lo * 100.0, -kSheetUnderCm);
            c.lt("... the highest of them over the terrain (cm; over: floating)", S.gap.hi * 100.0, kSheetOverCm);
            if (restGap.n > 0) {
                c.gt("thin-sheet corners at rest: the lowest against the terrain (cm)", restGap.lo * 100.0, -kSheetUnderCm);
                c.lt("thin-sheet corners at rest: the highest over the terrain (cm)", restGap.hi * 100.0, kSheetOverCm);
            }
        }
        c.metric("pairs the join test leaves open while the pour ran", (double)S.openPairs, "pairs", false);
        c.metric("real drops while the pour ran", (double)S.dropPairs, "pairs", false);
        c.metric("highest real drop while the pour ran", S.drop * 100.0, "cm", false);
        c.metric("thin sheet over the terrain while the pour ran, lowest", S.gap.n ? S.gap.lo * 100.0 : 0.0, "cm", false);
        c.metric("thin sheet over the terrain while the pour ran, highest", S.gap.n ? S.gap.hi * 100.0 : 0.0, "cm", false);
        // The still pool: level, and at the level the simulation reports.
        c.gt("pool columns in the probed region", (double)rest.regionColumns, 30.0);
        c.gt("Fluid::SurfaceAbove finds the pool's surface (m over the probe point)", level, 0.05);
        c.lt("the pool's corners, highest minus lowest (cm)", (rest.regionMax - rest.regionMin) * 100.0, 3.0);
        c.lt("the pool's mean corner height against Fluid::SurfaceAbove (cm)", fabs(rest.regionMean - level) * 100.0, 3.0);
        c.metric("largest normal tilt on the resting pool", rest.regionMaxTilt, "degrees");
        c.metric("largest step at an open (not joined) pair while the pour ran", S.openStep * 100.0, "cm", false);
        // The switch's cost on the drawing side (indicative): what is submitted a frame.
        c.metric("tiles drawn a frame", frames > 0 ? (double)(drawn.tiles - S.drawn0.tiles) / (double)frames : 0.0, "tiles", false);
        c.metric("vertices submitted a frame", frames > 0 ? (double)(drawn.vertices - S.drawn0.vertices) / (double)frames : 0.0, "vertices", false);
        c.metric("simple columns at rest", (double)rest.columns, "columns", false);
        c.metric("tiles held at rest", (double)ts.tiles, "tiles", false);
        return true;
    });
}
}

SCENARIO("water/height-surface") { Build(s, true); }
SCENARIO("water/height-surface-marched") { Build(s, false); }
