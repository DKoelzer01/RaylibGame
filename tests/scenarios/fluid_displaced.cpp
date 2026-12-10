// fluid/displaced (#3394): ground added into a pond pushes its water into the cells beside and above; it is not destroyed (user,
// 2026-12-09: "Displaced into neighboring cells"). In the sandbox, the closed 2 x 2 m pen of fluid/mass-ledger holds 1.9 m^3
// (about 0.47 m deep). Once it rests, a 1 x 1 x 0.5 m block of stone-brick cubes is built in the middle of the water (parts are
// ground for water, #391: the cells under it are reclassified and keep their fill). The block's footprint held ~0.47 m^3: the
// pool's volume must stay (the walls are 1 m high, so there is room), and the level must rise by that water over the rest of
// the pen (0.47 m^3 over 3 m^2 = 0.16 m). Before #3394 the 0.47 m^3 was destroyed and the level did not rise.
// Evaporation is off (RAYLIBGAME_FLUID_NOEVAP=1).
#include "scenario.h"
#include "fluid.h"
#include "plots.h"
#include "player.h"
#include "buildtool.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <memory>

namespace {
constexpr int kFloor = 8; // floor cells across (4 m)
constexpr int kPen = 5;   // the pen's walls at cells 0 and kPen (inside: 1..kPen-1, 2 m)
struct State {
    Plot* plot = nullptr;
    Int3 base{};
    double v0 = 0.0, v1 = 0.0, level0 = 0.0, level1 = 0.0;
    Fluid::Ledger l0{}, l1{};
    bool placed = false;
    int cubes = 0;
    Vector3 at(float x, float y, float z) const { return plot->toBody({ x, y, z }); } // plot metres -> body-local
    float floorTop() const { return (base.y + 1) * kCellSize; }
    float cell(int c, int b) const { return (b + c + 0.5f) * kCellSize; } // a pen cell's centre (plot metres)
    // The fastest current the mesher draws over the pen's four corner cells (#3417), m/s: the solver's own, published by CPU and
    // GPU alike; -1 when a cell has none (the mesher would then estimate it from the slope).
    float drawnCurrent(const Planetoid& body) const {
        float worst = 0.0f;
        for (int a = 0; a < 2; ++a)
            for (int b = 0; b < 2; ++b) {
                const int ca = a ? kPen - 1 : 1, cb = b ? kPen - 1 : 1;
                const float v = Fluid::DrawnCurrentAt(body, at(cell(ca, base.x), floorTop() + 0.1f, cell(cb, base.z)));
                if (v < 0.0f) return -1.0f;
                worst = std::max(worst, v);
            }
        return worst;
    }
    double slosh = 0.0; // the fastest drawn current over the pool while it sloshes after the block (first 3 s)
    // The water surface over the pen's corner cell (1, 1), away from the block: metres over the floor.
    double level(const Planetoid& body) const {
        const float h = Fluid::SurfaceAbove(body, at(cell(1, base.x), floorTop() + 0.1f, cell(1, base.z)), 1.5f);
        return h < 0.0f ? -1.0 : (double)h;
    }
    // E4 probe: the surface at the pen's two opposite corner cells every 0.5 s, and whether the fluid sleeps (tilt = a - b).
    void probe(ScenarioCtx& c, const char* phase) {
        if (c.t < nextProbe) return;
        nextProbe = c.t + 0.5;
        const Planetoid& body = *c.body;
        const float ha = Fluid::SurfaceAbove(body, at(cell(1, base.x), floorTop() + 0.1f, cell(1, base.z)), 1.5f);
        const float hb = Fluid::SurfaceAbove(body, at(cell(kPen - 1, base.x), floorTop() + 0.1f, cell(kPen - 1, base.z)), 1.5f);
        c.note(TextFormat("PROBE %s t=%.1f a=%.4f b=%.4f tilt_cm=%.2f asleep=%d", phase, c.t, ha, hb, (ha - hb) * 100.0f, (int)Fluid::Asleep()));
    }
    double nextProbe = 0.0;
} S;

void Build(ScenarioDef& s) {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 180.0;
    s.step("build the closed pen", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        S.plot = c.body->plots->plotFor(feet, 0.0f, true);
        S.base = S.plot->cellAt(S.plot->toPlot(feet));
        S.base.x += 4; S.base.y += 2; S.base.z -= kFloor / 2 + 3; // ahead of the player, 1 m up (clear of the ground)
        const uint8_t mat = (uint8_t)std::max(0, BuildMaterialForItem("stone_brick"));
        int placed = 0, want = 0;
        auto put = [&](int x, int y, int z) { ++want; placed += S.plot->place(Part{ PartType::Cube, { S.base.x + x, S.base.y + y, S.base.z + z }, 0, mat }) >= 0; };
        for (int x = 0; x < kFloor; ++x)
            for (int z = 0; z < kFloor; ++z) put(x, 0, z);
        for (int y = 1; y <= 2; ++y)
            for (int i = 0; i <= kPen; ++i) {
                put(i, y, 0); put(i, y, kPen);
                if (i > 0 && i < kPen) { put(0, y, i); put(kPen, y, i); }
            }
        c.eq("cubes placed", placed, want);
        const float mid = S.cell(kPen / 2, S.base.x) + 0.25f, midz = S.cell(kPen / 2, S.base.z) + 0.25f;
        c.camera(S.at(mid + 2.5f, S.floorTop() + 3.0f, midz + 2.5f), S.at(mid, S.floorTop(), midz), Vector3Normalize(Vector3Subtract(S.at(0, 1, 0), S.at(0, 0, 0))));
        return true;
    });
    s.step("pour 1.9 m^3 into a corner and let it rest", 60.0, [](ScenarioCtx& c) {
        static double nextPour = 0.0;
        if (c.t < 0.1) { nextPour = 0.0; S.nextProbe = 0.0; }
        if (c.t >= 4.0) S.probe(c, "rest");
        // The 1e-6 s: nextPour lands exactly on a frame (6 frames after the last pour) and `>=` on it is decided by rounding,
        // which made the pours come every 6 or 7 frames (#3427).
        if (c.t >= nextPour - 1e-6 && c.t < 4.0) { // gently: 0.05 m^3 every 0.1 s (2 m^3), so the pen is not sloshing when the block goes in
            nextPour = c.t + 0.1;
            Fluid::Pour(*c.body, S.at(S.cell(1, S.base.x), S.floorTop() + 0.6f, S.cell(1, S.base.z)), 0.05f);
        }
        return c.t > 24.0;
    });
    s.step("build the block in the water, let the level settle", 60.0, [](ScenarioCtx& c) {
        if (S.placed) S.probe(c, "block"); else S.nextProbe = 0.0;
        if (!S.placed) {
            S.placed = true;
            c.cue(); // --record-start finds the moment the block goes in
            S.v0 = Fluid::GetStats().volume; S.l0 = Fluid::GetLedger(); S.level0 = S.level(*c.body);
            const uint8_t mat = (uint8_t)std::max(0, BuildMaterialForItem("stone_brick"));
            for (int x = 2; x <= 3; ++x)
                for (int z = 2; z <= 3; ++z)
                    S.cubes += S.plot->place(Part{ PartType::Cube, { S.base.x + x, S.base.y + 1, S.base.z + z }, 0, mat }) >= 0;
        }
        if (c.t < 3.0) S.slosh = std::max(S.slosh, (double)S.drawnCurrent(*c.body));
        return c.t > 12.0;
    });
    s.step("report", 1.0, [](ScenarioCtx& c) {
        S.v1 = Fluid::GetStats().volume; S.l1 = Fluid::GetLedger(); S.level1 = S.level(*c.body);
        const double displaced = S.l1.displaced - S.l0.displaced;
        c.note(TextFormat("volume %.4f -> %.4f m^3, ledger displaced %.4f m^3, level %.3f -> %.3f m (%d cubes)", S.v0, S.v1, displaced, S.level0, S.level1, S.cubes));
        c.metric("volume before", S.v0, "m^3", false);
        c.metric("volume after", S.v1, "m^3", false);
        c.metric("level rise", S.level1 - S.level0, "m", false);
        c.eq("block cubes placed", S.cubes, 4);
        c.gt("water in the pen before", S.v0, 1.5);
        c.gt("positive control: the level was measured", S.level0, 0.2);
        c.lt("volume after + displaced equals the volume before (0.01 m^3)", std::fabs(S.v1 + displaced - S.v0), 0.01);
        c.lt("nothing was displaced out of the pen (room above)", displaced, 0.01);
        c.gt("the level rose over the block (m)", S.level1 - S.level0, 0.08);
        // The drawn current (#3417, #3418): the solver's, in CPU and GPU lockstep alike (a slope estimate drew a sloshing
        // pool as a ~2 m/s river with foam). It is real while the water sloshes and ~0 once it rests.
        const float rest = S.drawnCurrent(*c.body);
        c.metric("drawn current while sloshing (first 3 s)", S.slosh, "m/s", false);
        c.metric("drawn current at rest", rest, "m/s", false);
        c.gt("the solver's current is published over the pool (-1: none)", rest, -0.5);
        c.lt("a closed pool draws no river current once it rests (m/s, GUESS bound)", rest, 0.1);
        c.lt("and a sloshing one stays under water.fs's foam threshold (m/s; measured 0.66 GPU, 0.68 CPU)", S.slosh, 1.0);
        return true;
    });
}
}

SCENARIO("fluid/displaced") { s.env = { { "RAYLIBGAME_FLUID_NOEVAP", "1" } }; Build(s); }
