// fluid/column-records (#3450, phase 1 of #3449): the rule "GPU and C++ column records are equal". With RAYLIBGAME_WATER_HF=1
// every brick column gets a record (bed, surface, kind, class: FluidKernel::ColumnRecord) in its brick's tile, written on the
// GPU by the flow pack (resources/compute/fluid_flowpack.comp) for the bricks a dispatch lists and uploaded from the C++ rule
// for the rest. In the sandbox a pit is carved with a sloping groove running down into it; water is poured into the pit (a
// pool) and at the groove's top (a pour on a slope). RAYLIBGAME_WATER_HF_CHECK=1 then downloads the tile buffer on every
// tick of the run and compares every column of every tile with the C++ record of the same cells (lockstep: the CPU's cells
// are the GPU's). The scenario passes when ticks, tiles written by the GPU and simple columns were all compared and no
// column differed. The -cpu twin (FLUID_CPU=1) has every tile uploaded from the C++ rule: it checks the upload path.
// Nothing is drawn from the tiles yet.
#include "scenario.h"
#include "fluid.h"
#include "player.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <string>
#include <vector>

namespace {
struct State { Vector3 centre{}; Vector3 up{ 0, 1, 0 }; Fluid::TileStats mid{}; bool midTaken = false; } S;

void Build(ScenarioDef& s, bool cpu) {
    s.tags = { "fluid", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 180.0;
    s.env = { { "RAYLIBGAME_WATER_HF", "1" }, { "RAYLIBGAME_WATER_HF_CHECK", "1" } };
    if (cpu) s.env.push_back({ "FLUID_CPU", "1" });
    s.step("carve a pit and a groove sloping into it", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        S.centre = Vector3Add(feet, { 0.0f, 0.0f, 7.0f }); // 7 m ahead on the flat ground (body-local +y is up)
        std::vector<TerrainEdit> cuts;
        cuts.push_back({ Vector3Add(S.centre, { 0.0f, -1.6f, 0.0f }), 2.2f, -1.0f, true }); // the pit, as fluid/pour-pit
        // The groove: 0.7 m balls every 0.4 m from 8 m out (0.3 m deep) down to the pit's rim (1.1 m deep), a 1:6 slope.
        for (int k = 0; k <= 15; ++k) {
            const float t = k / 15.0f;
            cuts.push_back({ Vector3Add(S.centre, { 8.0f - 6.0f * t, 0.4f - 0.8f * t - 0.7f, 0.0f }), 0.7f, -1.0f, true });
        }
        ApplyTerrainEdits(*c.body, cuts.data(), (int)cuts.size(), EditCause::Test);
        c.cue();
        return true;
    });
    s.step("pour into the pit and at the groove's top", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("the pit built (an idle world)");
        c.camera(Vector3Add(S.centre, { 3.0f, 7.0f, -6.0f }), Vector3Add(S.centre, { 3.0f, -0.5f, 0.0f }), S.up);
        if (c.t < 1.0 || !WorldIdle()) return false;
        Fluid::Pour(*c.body, Vector3Add(S.centre, { 0.0f, -1.2f, 0.0f }), 2.0f);  // the pool
        Fluid::Pour(*c.body, Vector3Add(S.centre, { 7.6f, -0.2f, 0.0f }), 1.5f);  // the pour on the slope
        return true;
    });
    s.step("compare every tile on every tick for 20 s", 40.0, [cpu](ScenarioCtx& c) {
        c.camera(Vector3Add(S.centre, { 3.0f, 7.0f, -6.0f }), Vector3Add(S.centre, { 3.0f, -0.5f, 0.0f }), S.up);
        c.waitingFor("20 s of water");
        if (!S.midTaken && c.t >= 3.0) { S.mid = Fluid::GetTileStats(); S.midTaken = true; } // while the pour still runs down the groove
        if (c.t < 20.0) return false;
        const Fluid::TileStats st = Fluid::GetTileStats();
        const float inPit = Fluid::FluidAt(*c.body, Vector3Add(S.centre, { 0.0f, -3.0f, 0.0f }), 2.2f, 0);
        c.note(TextFormat("DIAG volume %.3f, within 5 m of the centre %.3f, pit lower %.3f, pit mid %.3f, groove top %.3f, dropped %.3f", Fluid::GetStats().volume,
                          Fluid::FluidAt(*c.body, S.centre, 5.0f, 0), inPit, Fluid::FluidAt(*c.body, Vector3Add(S.centre, { 0.0f, -2.0f, 0.0f }), 2.5f, 0),
                          Fluid::FluidAt(*c.body, Vector3Add(S.centre, { 7.0f, -0.5f, 0.0f }), 2.0f, 0), Fluid::PourDropped()));
        for (int x = -2; x <= 10; ++x) {
            std::string row = TextFormat("DIAG x=%d:", x);
            for (float y : { 0.6f, 0.2f, -0.2f, -0.6f, -1.0f, -1.6f, -2.4f, -3.2f }) row += TextFormat(" %.2f", Fluid::FluidAt(*c.body, Vector3Add(S.centre, { (float)x, y, 0.0f }), 0.5f, 0));
            row += TextFormat(" | z+2: %.2f z-2: %.2f", Fluid::FluidAt(*c.body, Vector3Add(S.centre, { (float)x, 0.1f, 2.0f }), 0.6f, 0), Fluid::FluidAt(*c.body, Vector3Add(S.centre, { (float)x, 0.1f, -2.0f }), 0.6f, 0));
            c.note(row);
        }
        c.note(TextFormat("%lld ticks compared: %lld tiles (%lld written by the GPU's flow pack), %lld columns (%lld simple, %lld complex), %lld differ; %d tiles held of %d; after 3 s: %lld ticks, %lld columns",
                          st.checks, st.checkedTiles, st.checkedGpuTiles, st.checkedColumns, st.checkedSimple, st.checkedComplex, st.mismatches, st.tiles, st.capacity, S.mid.checks, S.mid.checkedColumns));
        c.check("the step runs on the GPU (or on the CPU in the -cpu twin)", Fluid::GpuMode() == !cpu);
        c.check("the tile buffer exists", st.onGpu);
        c.gt("water pooled in the pit (m^3)", inPit, 1.5);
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
