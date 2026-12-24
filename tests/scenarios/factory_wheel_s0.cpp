// factory/wheel-s0 (#5989): where S0 water answers, a water wheel reads S0's flow, not the old water hidden under it.
// The wheel of factory/rotation-sources in its trench: the old stream runs one way (+x). A made-up S0 box (s0spot,
// which s0world::Query asks before the window) laid over the same trench has its river run the other way, so the
// wheel turns the other way. With the box's water under the wheel's bottom it stands, and without the box it turns with
// the old stream again. The window itself (s0world::World) is not exercised here.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "fluid.h"
#include "plots.h"
#include "rotationsources.h"
#include "rotationplot.h"
#include "s0world.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <memory>
#include <string>

namespace {
Plot* plot = nullptr;
uint64_t bodyId = 0;
int wheel = -1;
float oldRpm = 0;
s0spot::Spot* box = nullptr; // s0spot owns it; the scenario ticks it
Vector3 At(float x, float y, float z = 0.0f) { return plot->toBody({ x, y, z }); }
// the wheel's dip point (rotationsources.cpp: just inside its rim's bottom, under the hub cell {0, -3, 0})
Vector3 Dip() { return At(0.25f, -1.85f, 0.25f); }
RotationView View() { return Factory::RotationAt(bodyId, plot->id, wheel); }

// 32 x 32 x 8 round the wheel, east along the trench: a 3 m wide channel with its bed 2 m under the dip point and `depthM`
// of water, open at the west end, in ground 5 m over the floor.
void InstallBox(float depthM, bool still = false) {
    const Vector3 dip = Dip();
    s0spot::Inputs in;
    in.up = Vector3Normalize(dip);
    in.east = Vector3Normalize(Vector3Subtract(plot->east, Vector3Scale(in.up, Vector3DotProduct(plot->east, in.up))));
    in.north = Vector3Normalize(Vector3Subtract(plot->north, Vector3Scale(in.up, Vector3DotProduct(plot->north, in.up))));
    in.radius = Vector3Length(dip);
    in.floorRadius = in.radius - 3.0f;
    in.rock = swe::Terrain3(32, 32, 8);
    in.bedUm.assign(32 * 32, 5000000);
    in.lakeUm.assign(32 * 32, 0);
    in.sourceMm3s.assign(32 * 32, 0);
    for (int j = 0; j < 32; ++j)
        for (int i = 0; i < 32; ++i) {
            const size_t q = (size_t)j * 32 + i;
            if (j >= 15 && j <= 17) { in.bedUm[q] = 1000000; in.lakeUm[q] = (int32_t)(depthM * 1e6f); }
            for (int k = 0; k < (int)(in.bedUm[q] / 1000000); ++k) in.rock.set(i, j, k, true);
        }
    if (!still) { // the river runs out to the west; still: walled in
        in.edge[swe::West] = swe::Edge::ManningOutflow;
        in.edgeSlopeE6[swe::West] = 20000;
    }
    auto spot = std::make_unique<s0spot::Spot>(std::move(in));
    box = spot.get();
    s0spot::Install(std::move(spot), bodyId);
}

std::string Hint(ScenarioCtx& c) {
    const char* h = RotationSources_WheelHint(c.world, *c.body, *plot, wheel);
    return h ? h : "";
}

void NoteS0(ScenarioCtx& c) {
    s0spot::Sample s;
    const bool in = s0world::Query(*c.body, Dip(), s);
    c.note(TextFormat("S0 at the dip point: answers %d, underwater %d, surface %.2f m, point %.2f m, flow %.2f m/s along x; wheel %.0f RPM",
                      in, s.underwater, s.surfM, s.heightM, Vector3DotProduct(s.velocity, plot->east), View().rpm));
}
} // namespace

SCENARIO("factory/wheel-s0") {
    s.tags = { "factory", "machines", "water" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 180.0;
    s.step("a trench with a spring and a water wheel in it", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        terrainTool.creative = true;
        const Vector3 d = Vector3Normalize(c.spawnDirLocal());
        const Vector3 ground = Vector3Scale(d, c.field->radius + c.field->elevation(d) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        bodyId = c.body->id;
        std::vector<TerrainEdit> cut;
        for (float x = -10.0f; x <= 10.0f; x += 0.8f) { cut.push_back({ At(x, -1.0f), 1.4f, -1.0f, true }); cut.push_back({ At(x, 0.2f), 1.4f, -1.0f, true }); }
        for (int k = 0; k < 4; ++k) cut.push_back({ At(14.0f, -3.0f - 2.5f * k), 4.0f, -1.0f, true });
        ApplyTerrainEdits(*c.body, cut.data(), cut.size(), EditCause::Test);
        Fluid::AddSource(*c.body, At(-9.5f, -2.2f), 0, 1.0f, 1.5f);
        const bool ok = BuildTool_Place(*c.body, *plot, RotationPlot_PartAt(PartType::WaterWheel, { -1, -4, 0 }, 0), false);
        if (!c.check("the wheel placed", ok)) return true;
        wheel = plot->partAt({ 0, -3, 0 });
        return true;
    });
    s.step("the old stream turns it", 90.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        const RotationView w = View();
        c.waitingFor(TextFormat("wheel %.0f RPM", w.rpm));
        if (c.t < 40.0 || !w.valid || fabsf(w.rpm) < 1.0f) return false;
        oldRpm = w.rpm;
        c.note(TextFormat("old water: wheel %.0f RPM", w.rpm));
        InstallBox(3.0f);
        return true;
    });
    s.step("under S0 it turns with S0's river, the other way", 30.0, [](ScenarioCtx& c) {
        box->Tick();
        Factory::Sync(c.world);
        const RotationView w = View();
        c.waitingFor(TextFormat("wheel %.0f RPM", w.rpm));
        if (box->snapshot().tick < 60 || c.t < 1.5 || w.rpm * oldRpm >= 0) return false;
        NoteS0(c);
        c.check("the old sim still has its cell there, hidden", Fluid::Simulated(*c.body, Dip()));
        c.gt("it turns against the old stream (RPM)", -w.rpm * (oldRpm > 0 ? 1.0f : -1.0f), 0.5);
        InstallBox(1.0f); // the surface 1 m under the dip point
        return true;
    });
    s.step("S0's water under the wheel's bottom: it stands", 30.0, [](ScenarioCtx& c) {
        box->Tick();
        Factory::Sync(c.world);
        const RotationView w = View();
        c.waitingFor(TextFormat("wheel %.0f RPM", w.rpm));
        if (c.t < 1.5 || w.rpm != 0) return false;
        NoteS0(c);
        c.check("its panel says so (#6008)", Hint(c) == "Not in the water");
        InstallBox(3.0f, true);
        return true;
    });
    s.step("S0's water standing still round it: no current", 30.0, [](ScenarioCtx& c) {
        box->Tick();
        Factory::Sync(c.world);
        c.waitingFor(TextFormat("wheel %.0f RPM", View().rpm));
        if (c.t < 1.5 || View().rpm != 0) return false;
        NoteS0(c);
        c.check("its panel says so (#6008)", Hint(c) == "No current");
        s0spot::Reset();
        return true;
    });
    s.step("without S0 the old stream turns it again", 30.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        const RotationView w = View();
        c.waitingFor(TextFormat("wheel %.0f RPM", w.rpm));
        if (c.t < 1.5 || w.rpm * oldRpm <= 0) return false;
        c.note(TextFormat("old water again: wheel %.0f RPM", w.rpm));
        return true;
    });
}
