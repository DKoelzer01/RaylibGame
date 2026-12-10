// fluid/u-bend (#1168): communicating vessels. Two pits 4 m deep (4 x 2 m each) joined by a tunnel 1 m high and 2 m wide
// under 3 m of solid roof, 16 m long; 80 m^3 is poured into the near pit. Hydrostatic pressure must push the water through
// the tunnel and up the far pit until both stand at the same level: below the tunnel's top the pits and the tunnel hold
// 16 + 32 = 48 m^3, the other 32 m^3 stand 2 m deep over 16 m^2 of pits, so both levels would end 1 m below the ground.
// The carved space holds ~12 m^3 more than those boxes (measured, #1168: with the volume conserved, the levels settle at
// ~-1.75 m), so the gates are what holds whatever the carve's exact size: the two legs level, the tunnel full, no water lost
// or made; the level against the box arithmetic is reported. The playtest (2026-11-20, bfbec4c): "water cannot flow up a
// U-bend" - it stopped at the bottom or the near leg.
#include "scenario.h"
#include "fluid.h"
#include "waterfield.h"
#include "world.h"
#include "worldtypes.h"
#include "voxel.h"
#include <raymath.h>
#include <cmath>
#include <string>

namespace {
constexpr float kPour = 80.0f;      // m^3
constexpr float kFloor = -4.0f;     // m under the ground: the pits' and the tunnel's floor
constexpr float kTunnelTop = -3.0f; // the tunnel's roof underside
constexpr float kExpected = kTunnelTop + (kPour - 48.0f) / 16.0f; // -1 m: the common level
struct State {
    Vector3 home{}, ax{}, ay{};
    float r0 = 0.0f, poured = 0.0f;
    double vol0 = 0.0; // the simulated volume once the pour is done (m^3)
    double lastPour = 0.0; // when the pour last added water (s, step time)
    double nextTrace = 0.0; std::string trace; // the levels over time while it levels out (#1168)
    long long nextPourTick = 0; // the fluid tick (SimTime / 25 ms) of the next pour
    int k = 0;
    Vector3 pt(float x, float y, float h) const {
        const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(home, r0), Vector3Add(Vector3Scale(ax, x), Vector3Scale(ay, y))));
        return Vector3Scale(d, r0 + h);
    }
    TerrainEdit box(float x0, float x1, float y0, float y1, float h0b, float h1b) const {
        TerrainEdit e{};
        e.center = pt(0.5f * (x0 + x1), 0.5f * (y0 + y1), 0.5f * (h0b + h1b));
        e.carve = true; e.box = true; e.half = { 0.5f * (x1 - x0), 0.5f * (y1 - y0), 0.5f * (h1b - h0b) };
        e.ax = ax; e.ay = ay; e.az = Vector3Normalize(e.center);
        e.radius = Vector3Length(e.half);
        return e;
    }
    // The water level (m against the ground) in a pit at x, as the game reads it: Fluid::SurfaceAbove from 0.3 m over the
    // floor (the floor's own cell is part ground). #1376: it stopped at the first cell short of full, so in a column the
    // pressure pass lifts it read the level metres low, and the pour (gated on it) ran the pit over; this scenario fails
    // without that fix (the spill check).
    float level(const Planetoid& p, float x) const {
        const float s = Fluid::SurfaceAbove(p, pt(x, 0.0f, kFloor + 0.3f), 6.0f);
        return s > 0.0f ? kFloor + 0.3f + s : kFloor;
    }
    // The top of the highest wet cell (scanning down from over the rim): reported beside the level as a check on it.
    float topCell(const Planetoid& p, float x) const {
        const float cs = WaterField::CellSize();
        for (float h = 1.0f - 0.5f * cs; h > kFloor; h -= cs) {
            const float w = Fluid::WaterAt(p, pt(x, 0.0f, h), 0.0f) / WaterField::CellVolume();
            if (w > 0.02f) return h - 0.5f * cs + std::min(w, 1.0f) * cs;
        }
        return kFloor;
    }
    // Side on and high (~50 degrees down): the water in both pits and the line of the tunnel between them (from 5 m up the
    // rims hid the water, which settles ~0.75 m down).
    void camera(ScenarioCtx& c) const { c.camera(pt(0.0f, -12.0f, 14.0f), pt(0.0f, 0.0f, -1.0f), home); }
} S;
}

static void Build(ScenarioDef& s) {
    s.tags = { "fluid", "water", "physics-reference" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 300.0;

    s.step("settle", 30.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("dig", 1.0, [](ScenarioCtx& c) {
        S.home = c.field->findSpawnDir(c.body->seed);
        S.ax = Vector3Normalize(Vector3CrossProduct(S.home, { 0, 1, 0 })); S.ay = Vector3CrossProduct(S.ax, S.home);
        S.r0 = c.field->radius + c.field->elevation(S.home);
        std::vector<TerrainEdit> cut = {
            S.box(-12.0f, -8.0f, -1.0f, 1.0f, kFloor, 1.0f),       // the near pit (open to the sky)
            S.box(-8.0f, 8.0f, -1.0f, 1.0f, kFloor, kTunnelTop),   // the tunnel under 3 m of roof
            S.box(8.0f, 12.0f, -1.0f, 1.0f, kFloor, 1.0f),         // the far pit
        };
        ApplyTerrainEdits(*c.body, cut.data(), cut.size(), EditCause::Test);
        c.note("two pits joined under 3 m of roof (cells " + std::to_string(WaterField::CellSize()) + " m); expected common level " + std::to_string(kExpected) + " m");
        S.camera(c);
        return true;
    });
    s.step("pour into the near pit", 120.0, [](ScenarioCtx& c) {
        S.camera(c);
        c.waitingFor("80 m^3 poured");
        if (c.t <= 1.0) return false;
        // Only while the near pit stands 0.75 m or more under the rim (#1168): poured faster than the tunnel takes it (it was
        // ~2.5 m^3/s into 8 m^2), the pit ran over and water left over the ground, and every level measured a spill. Without
        // the U-bend levelling (the baseline) the pit never drains enough: after 20 s with no room the pour ends there.
        // On the fluid's own tick grid, every 4th tick (0.1 s): a pour keyed to the step's time landed in a different tick on the
        // CPU and GPU runs (the step starts at a different sim time on each, frames are 1/60 s), so one path got an extra
        // 0.25 m^3 before the traced tick 6 (#2362).
        const long long tick = (long long)std::floor(SimTime() / 0.025 + 1e-9);
        if (S.nextPourTick == 0) S.nextPourTick = (tick / 4 + 1) * 4;
        if (tick >= S.nextPourTick) {
            S.nextPourTick = (tick / 4 + 1) * 4;
            if (S.level(*c.body, -10.0f) < -0.75f) {
                const float x = -11.5f + 1.0f * (float)(S.k % 4), y = (S.k / 4) % 2 ? 0.5f : -0.5f;
                ++S.k;
                S.poured += Fluid::Pour(*c.body, S.pt(x, y, -0.5f), 0.25f);
                S.lastPour = c.t;
            } else if (c.t - S.lastPour > 20.0) {
                c.note("the near pit stayed full for 20 s: the pour ends at " + std::to_string(S.poured) + " m^3");
                S.vol0 = Fluid::GetStats().volume;
                return true;
            }
        }
        if (S.poured < kPour) return false;
        S.vol0 = Fluid::GetStats().volume; // the sandbox has no other water: the simulated volume is what was poured
        return true;
    });
    s.step("level out", 150.0, [](ScenarioCtx& c) {
        S.camera(c);
        c.waitingFor("the water asleep (or 120 s)");
        if (c.t >= S.nextTrace) { // (#1168) the levels over time, and how much of the water is still awake
            S.nextTrace = c.t + 5.0;
            const Fluid::Stats st = Fluid::GetStats();
            S.trace += TextFormat("%.0fs %.2f/%.2f a%d s%d; ", c.t, S.level(*c.body, -10.0f), S.level(*c.body, 10.0f), st.activeBricks, st.settled);
        }
        if (!((c.t > 10.0 && Fluid::Asleep()) || c.t > 120.0)) return false;
        c.note("levels over time (near/far m, awake bricks a, settled s): " + S.trace);
        const float nearL = S.level(*c.body, -10.0f), farL = S.level(*c.body, 10.0f);
        c.note(TextFormat("the levels as SurfaceAbove reads them, near %.3f / far %.3f m; the highest wet cells' tops %.3f / %.3f m", nearL, farL,
                          S.topCell(*c.body, -10.0f), S.topCell(*c.body, 10.0f)));
        const float tunnel = Fluid::WaterAt(*c.body, S.pt(0.0f, 0.0f, 0.5f * (kFloor + kTunnelTop)), 0.5f);
        const float lost = Fluid::PourDropped();
        const double vol1 = Fluid::GetStats().volume;
        // Where the water is (#1168): each leg by 0.25 m row from the floor up, and the tunnel every metre at mid-height, as a
        // digit per cell (0 dry .. 9 full: the one fluid cell at that point, WaterAt with radius 0). A gap inside a column shows.
        auto digit = [&](float x, float h) {
            const float w = Fluid::WaterAt(*c.body, S.pt(x, 0.0f, h), 0.0f);
            return (char)('0' + std::clamp((int)std::lround(9.0f * w / WaterField::CellVolume()), 0, 9));
        };
        std::string nearCol, farCol, tun;
        for (float h = kFloor + 0.125f; h < 0.0f; h += 0.25f) { nearCol += digit(-10.0f, h); farCol += digit(10.0f, h); }
        for (float x = -8.0f; x <= 8.0f; x += 1.0f) tun += digit(x, 0.5f * (kFloor + kTunnelTop));
        c.note("fill by row from the floor up: near " + nearCol + ", far " + farCol + "; tunnel (-8..8 m) " + tun);
        { // The pressure heads (CPU mode, the pass on; fill units over each cell's bottom, 255 a row): along the floor, near
          // pit to far pit, then up the far leg. A chain that formed reads ~(near surface rows) x 255 at the floor, falling by
          // 1 a cell along the tunnel and by 256 a row up the far leg.
            std::string floorH, farUp;
            for (float x = -10.0f; x <= 10.0f; x += 2.0f) floorH += std::to_string(Fluid::HeadAt(*c.body, S.pt(x, 0.0f, kFloor + 0.125f))) + " ";
            for (float h = kFloor + 0.125f; h < 0.0f; h += 0.5f) farUp += std::to_string(Fluid::HeadAt(*c.body, S.pt(10.0f, 0.0f, h))) + " ";
            c.note("heads along the floor (x -10..10 m): " + floorH + "| up the far leg (every 0.5 m): " + farUp);
        }
        { // Where the volume is, from the simulation's own bricks (Fluid::VolumeIn; the drawn snapshot missed ~12 m^3 of the
          // same water, #1168): each pit, the tunnel, its top row under the roof, and anything else within 40 m.
            auto box = [&](float x0, float x1, float y0, float y1, float h0, float h1) {
                const Vector3 centre = S.pt(0.5f * (x0 + x1), 0.5f * (y0 + y1), 0.5f * (h0 + h1));
                return Fluid::VolumeIn(*c.body, centre, S.ax, S.ay, Vector3Normalize(centre), { 0.5f * (x1 - x0), 0.5f * (y1 - y0), 0.5f * (h1 - h0) });
            };
            const double vNear = box(-12.5f, -7.75f, -1.5f, 1.5f, kFloor - 0.5f, 1.0f), vFar = box(7.75f, 12.5f, -1.5f, 1.5f, kFloor - 0.5f, 1.0f);
            const double vTunnel = box(-7.75f, 7.75f, -1.5f, 1.5f, kFloor - 0.5f, kTunnelTop - 0.25f);
            const double vRoof = box(-7.75f, 7.75f, -1.5f, 1.5f, kTunnelTop - 0.25f, kTunnelTop + 0.5f);
            const double vAll = box(-40.0f, 40.0f, -40.0f, 40.0f, kFloor - 3.0f, 4.0f);
            double snap = 0.0; // the same U-bend through the drawn snapshot (WaterAt), for comparison
            for (float x = -12.5f + 0.125f; x < 12.5f; x += 0.25f)
                for (float y = -1.5f + 0.125f; y < 1.5f; y += 0.25f)
                    for (float h = kFloor - 0.5f + 0.125f; h < 1.0f; h += 0.25f) snap += Fluid::WaterAt(*c.body, S.pt(x, y, h), 0.0f);
            c.note(TextFormat("volume from the bricks (m^3): near pit %.2f, far pit %.2f, tunnel %.2f, its top row %.2f; elsewhere within 40 m %.2f, "
                              "beyond %.2f (of %.2f); the U-bend through the drawn snapshot %.2f",
                              vNear, vFar, vTunnel, vRoof, vAll - (vNear + vFar + vTunnel + vRoof), vol1 - vAll, vol1, snap));
            // That "elsewhere", by place (bricks): over the pits and the ground (from 1 m up), beside the U-bend (|y| 1.5-6 m,
            // floor to 1 m up), past its ends (|x| 12.5-20 m), and under its floor.
            const double over = box(-40.0f, 40.0f, -40.0f, 40.0f, 1.0f, 4.0f);
            const double beside = box(-14.0f, 14.0f, 1.5f, 6.0f, kFloor - 0.5f, 1.0f) + box(-14.0f, 14.0f, -6.0f, -1.5f, kFloor - 0.5f, 1.0f);
            const double ends = box(-20.0f, -12.5f, -1.5f, 1.5f, kFloor - 0.5f, 1.0f) + box(12.5f, 20.0f, -1.5f, 1.5f, kFloor - 0.5f, 1.0f);
            const double under = box(-20.0f, 20.0f, -6.0f, 6.0f, kFloor - 3.0f, kFloor - 0.5f);
            const double gap = box(-7.75f, 7.75f, -1.5f, 1.5f, kTunnelTop + 0.5f, 1.0f); // over the tunnel's roof, under the ground
            c.note(TextFormat("elsewhere by place (m^3): from 1 m over the ground up %.2f, beside %.2f, past the ends %.2f, under the floor %.2f, "
                              "over the tunnel's roof %.2f", over, beside, ends, under, gap));
            // Nothing ran over the rim (the pour waits for room): water on the ground around the site, not over the pits.
            const double spill = box(-40.0f, 40.0f, -40.0f, 40.0f, -0.25f, 1.5f) - box(-12.5f, -7.75f, -1.5f, 1.5f, -0.25f, 1.5f) -
                                 box(7.75f, 12.5f, -1.5f, 1.5f, -0.25f, 1.5f);
            c.lt("no water ran over the rim onto the ground (m^3)", spill, 0.3);
        }
        c.note("simulated volume " + std::to_string(S.vol0) + " m^3 after the pour, " + std::to_string(vol1) + " m^3 at the end");
        c.metric("simulated volume after the pour", S.vol0, "m^3", false);
        c.metric("simulated volume at the end", vol1, "m^3", false);
        c.near("no water lost or made while it levels (m^3)", vol1, S.vol0, 0.5);
        c.note("near pit " + std::to_string(nearL) + " m, far pit " + std::to_string(farL) + " m (expected " + std::to_string(kExpected) +
               "), tunnel middle " + std::to_string(tunnel) + " m^3 in a 1 m box, poured " + std::to_string(S.poured) + " m^3 (dropped " + std::to_string(lost) + ")");
        c.metric("near pit level", nearL, "m", false);
        c.metric("far pit level", farL, "m", false);
        c.metric("level difference", std::fabs(nearL - farL), "m");
        c.gt("the tunnel is full of water (m^3 in its middle)", tunnel, 0.5);
        c.lt("the two pits stand level (m apart)", std::fabs(nearL - farL), 0.15);
        c.metric("far pit level against the box arithmetic's -1 m", farL - kExpected, "m", false);
        // The absolute guard (a uniform loss would leave the legs level but low): the level the poured volume reaches in the
        // fluid grid's own cells (Fluid::CapacityIn: open cells less their ground share; the terrain density sampled every
        // 0.125 m counted 0.3 m more room than the cells along the walls hold), stacked a cell's height at a time from the
        // floor. The layers' edges can sit up to half a cell off the grid's, hence a cell's tolerance (~3 m^3 of loss shows).
        const float cs = WaterField::CellSize();
        double filled = 0.0;
        float common = 1.0f;
        for (float h = kFloor - 0.5f; h < 1.0f && common > 0.5f; h += cs) {
            const Vector3 centre = S.pt(0.0f, 0.0f, h + 0.5f * cs);
            const double layer = Fluid::CapacityIn(*c.body, centre, S.ax, S.ay, Vector3Normalize(centre), { 13.0f, 2.0f, 0.5f * cs });
            if (layer > 0.0 && filled + layer >= S.poured) common = h + (float)((S.poured - filled) / layer) * cs;
            filled += layer;
        }
        c.note("the poured " + std::to_string(S.poured) + " m^3 stands at " + std::to_string(common) + " m in the fluid grid's cells");
        c.near("the legs' mean stands where the poured volume fills the cells (m)", 0.5f * (nearL + farL), common, 0.15f);
        return true;
    });
}

// The pressure pass (#1168) is on by default since #1898. The default (GPU) path; --scenario-parity fluid/u-bend runs it on
// both kernels and compares them cell by cell (it sets FLUID_CPU itself, so this variant leaves it alone).
SCENARIO("fluid/u-bend") { Build(s); }
// The CPU kernel (a headless server's path).
SCENARIO("fluid/u-bend-cpu") { s.env = { { "FLUID_CPU", "1" } }; Build(s); }
// The baselines (the pass off) fail by design, so they carry their own tag, not "fluid": the runner's fluid set ran ~6 min
// on two expected failures and its 45-min step ran out (runner 44920565503). --scenario tag:fluid-baseline runs them.
SCENARIO("fluid/u-bend-off") { s.env = { { "RAYLIBGAME_FLUID_PRESSURE", "0" } }; Build(s); s.tags = { "fluid-baseline", "water", "physics-reference" }; }
SCENARIO("fluid/u-bend-off-cpu") { s.env = { { "FLUID_CPU", "1" }, { "RAYLIBGAME_FLUID_PRESSURE", "0" } }; Build(s); s.tags = { "fluid-baseline", "water", "physics-reference" }; }
