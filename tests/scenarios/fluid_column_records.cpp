// fluid/column-records (#3450, phase 1 of #3449): the rule "GPU and C++ column records are equal". With RAYLIBGAME_WATER_HF=1
// every brick column gets a record (bed, surface, kind, class: FluidKernel::ColumnRecord) in its brick's tile, written on the
// GPU by the flow pack (resources/compute/fluid_flowpack.comp) for the bricks a dispatch lists and uploaded from the C++ rule
// for the rest. In the sandbox a pit is carved with a sloping groove running down into it; water is poured into the pit (a
// pool) and at the groove's top (a pour on a slope). RAYLIBGAME_WATER_HF_CHECK=1 then downloads the tile buffer on every
// tick of the run and compares every column of every tile with the C++ record of the same cells (lockstep: the CPU's cells
// are the GPU's). The scenario passes when ticks, tiles written by the GPU and simple columns were all compared and no
// column differed. The -cpu twin (FLUID_CPU=1) has every tile uploaded from the C++ rule: it checks the upload path.
// Nothing is drawn from the tiles yet.
//
// "Up" is the direction from the body's centre (the sandbox player stands some 60 km from it; body-local +y is not up), as a
// fluid site takes it (SiteFor). The scene is laid out in that frame.
#include "scenario.h"
#include "fluid.h"
#include "gpucompute.h"
#include "player.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <vector>

namespace {
struct State {
    Vector3 feet{}, up{ 0, 1, 0 }, out{ 0, 0, 1 }, side{ 1, 0, 0 }; // up: from the body's centre; out, side: along the ground
    Fluid::TileStats mid{}; bool midTaken = false;
    bool skip = false;
    // A point `along` m out from the player on the ground and `depth` m under it.
    Vector3 at(float along, float depth, float aside = 0.0f) const {
        return Vector3Add(Vector3Add(feet, Vector3Scale(out, along)), Vector3Add(Vector3Scale(side, aside), Vector3Scale(up, -depth)));
    }
    void look(ScenarioCtx& c) const { c.camera(at(7.0f, -8.0f, -7.0f), at(8.0f, 0.5f), up); }
} S;
constexpr float kPitAt = 12.0f, kPitDeep = 1.6f, kPitR = 2.2f; // the pit: a ball this far out, centred this deep (as fluid/pour-pit)
constexpr float kGrooveTop = 4.0f, kGrooveEnd = 10.0f;         // the groove: from 4 m out (0.3 m deep) to the pit's rim (1.1 m deep)

void Build(ScenarioDef& s, bool cpu) {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 180.0;
    s.env = { { "RAYLIBGAME_WATER_HF", "1" }, { "RAYLIBGAME_WATER_HF_CHECK", "1" } };
    if (cpu) s.env.push_back({ "FLUID_CPU", "1" });
    // (#3537) needs the GPU fluid step: the cpu job skips it, the GPU fluid step runs it.
    if (!cpu) s.needsGpuFluid = true;
    s.step("carve a pit and a groove sloping into it", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        if (!Compute_Available()) { // (#4041) a null-GL runner has no compute: no tile buffer exists, so the tile checks below cannot run (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: no compute (null GL): the tile-buffer checks do not run here", true);
            S.skip = true; return true;
        }
        S.feet = c.body->toLocalD(player.position).toFloat();
        S.up = Vector3Normalize(S.feet);
        S.out = Vector3Normalize(Vector3CrossProduct(S.up, fabsf(S.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        S.side = Vector3CrossProduct(S.up, S.out);
        std::vector<TerrainEdit> cuts;
        cuts.push_back({ S.at(kPitAt, kPitDeep), kPitR, -1.0f, true });
        for (int k = 0; k <= 15; ++k) { // 0.7 m balls every 0.4 m
            const float t = k / 15.0f;
            cuts.push_back({ S.at(kGrooveTop + (kGrooveEnd - kGrooveTop) * t, 0.3f + 0.8f * t), 0.7f, -1.0f, true });
        }
        ApplyTerrainEdits(*c.body, cuts.data(), (int)cuts.size(), EditCause::Test);
        c.note(TextFormat("player at %.1f %.1f %.1f (body-local): up %.2f %.2f %.2f, the groove runs along %.2f %.2f %.2f", S.feet.x, S.feet.y, S.feet.z, S.up.x, S.up.y, S.up.z, S.out.x, S.out.y, S.out.z));
        c.cue();
        return true;
    });
    s.step("pour into the pit and at the groove's top", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        c.waitingFor("the pit built (an idle world)");
        S.look(c);
        if (c.t < 1.0 || !WorldIdle()) return false;
        Fluid::Pour(*c.body, S.at(kPitAt, 1.2f), 2.0f);            // the pool
        Fluid::Pour(*c.body, S.at(kGrooveTop + 0.4f, 0.2f), 1.5f); // the pour on the slope
        return true;
    });
    s.step("compare every tile on every tick for 20 s", 40.0, [cpu](ScenarioCtx& c) {
        if (S.skip) return true;
        S.look(c);
        c.waitingFor("20 s of water");
        if (!S.midTaken && c.t >= 3.0) { S.mid = Fluid::GetTileStats(); S.midTaken = true; } // while the pour still runs down the groove
        if (c.t < 20.0) return false;
        const Fluid::TileStats st = Fluid::GetTileStats();
        const float inPit = Fluid::FluidAt(*c.body, S.at(kPitAt, kPitDeep), kPitR + 0.3f, 0);
        const float atTop = Fluid::FluidAt(*c.body, S.at(kGrooveTop + 0.4f, 0.5f), 1.5f, 0);
        c.note(TextFormat("%lld ticks compared: %lld tiles (%lld written by the GPU's flow pack), %lld columns (%lld simple, %lld complex), %lld differ; %d tiles held of %d; after 3 s: %lld ticks, %lld columns",
                          st.checks, st.checkedTiles, st.checkedGpuTiles, st.checkedColumns, st.checkedSimple, st.checkedComplex, st.mismatches, st.tiles, st.capacity, S.mid.checks, S.mid.checkedColumns));
        c.note(TextFormat("water after 20 s: %.2f m^3 in the pit, %.2f still at the groove's top, %.2f in all", inPit, atTop, Fluid::GetStats().volume));
        c.check("the step runs on the GPU (or on the CPU in the -cpu twin)", Fluid::GpuMode() == !cpu);
        c.check("the tile buffer exists", st.onGpu);
        c.gt("the pool and the pour that ran down the groove are in the pit (m^3 of 3.5)", inPit, 2.8);
        c.gt("ticks compared while the pour ran (first 3 s)", (double)S.mid.checks, 20.0);
        c.gt("ticks compared in all", (double)st.checks, 200.0);
        c.gt("tiles compared", (double)st.checkedTiles, 200.0);
        if (cpu) c.gt("tiles uploaded from the C++ rule", (double)st.uploadedTiles, 20.0);
        else c.gt("compared tiles the GPU's flow pack had written", (double)st.checkedGpuTiles, 100.0);
        c.gt("simple columns compared", (double)st.checkedSimple, 10000.0);
        c.eq("columns whose tile record and C++ record differ", (double)st.mismatches, 0.0);
        c.eq("tile requests refused", (double)st.refused, 0.0);
        // The switch's cost on the CPU side (indicative): what it uploads a tick.
        c.metric("tile uploads per synced tick", st.syncs > 0 ? (double)st.uploadBytes / (double)st.syncs : 0.0, "bytes", false);
        c.metric("tiles written by the GPU flow pack", (double)st.gpuTiles, "tiles", false);
        c.metric("tiles written by the CPU feeder", (double)st.uploadedTiles, "tiles", false);
        c.metric("complex columns compared", (double)st.checkedComplex, "columns", false);
        return true;
    });
}
}

SCENARIO("fluid/column-records") { Build(s, false); }
SCENARIO("fluid/column-records-cpu") { Build(s, true); }
