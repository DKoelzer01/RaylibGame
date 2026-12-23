// factory/pipe-one-tank-loop (#3682): a hand pump over a pit of water in the sandbox, seven outlets on its pipes pouring
// back into the pit. The closed loop must not drift: the fluid sim's own ledger counts as many fill units poured as taken,
// exactly, though a pass's water does not divide by seven.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "fluid.h"
#include "plots.h"
#include "terraintool.h"
#include "waterfield.h"
#include "waterworks.h"
#include "world.h"
#include <raymath.h>
#include <cmath>

namespace {
Plot* plot = nullptr;
uint64_t bodyId = 0;
int pump = -1;
Vector3 pit{}; // body-local: the pit's middle, under the pump
long long poured0 = 0, taken0 = 0;
long long ml0 = 0;

bool Place(ScenarioCtx& c, PartType t, Int3 at) { return BuildTool_Place(*c.body, *plot, { t, at, 0, 0 }, false); }
long long Units(double m3) { return llround(m3 * 255.0 / WaterField::CellVolume()); }
void LookAtPump(ScenarioCtx& c) { c.camera(plot->toBody({ 6.5f, 4.0f, -5.0f }), plot->toBody({ 3.0f, 0.0f, 0.8f }), plot->up); }
}

SCENARIO("factory/pipe-one-tank-loop") {
    s.tags = { "factory", "machines", "fluid" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 150.0;
    s.step("a hand pump over a pit, seven outlets on its pipes", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        terrainTool.creative = true;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 6.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        bodyId = c.body->id;
        pit = plot->toBody({ 1.5f, -1.6f, 0.5f }); // as factory/rotary-pump digs it
        ApplyTerrainEdit(*c.body, TerrainEdit{ pit, 2.2f, -1.0f, true }, EditCause::Test);
        bool ok = Place(c, PartType::HandPump, { 0, 0, 0 }); // x and z 0..1
        for (int x = 2; x <= 8; ++x) ok = ok && Place(c, PartType::Pipe, { x, 0, 0 }) && Place(c, PartType::Outlet, { x, 0, 1 });
        pump = plot->partAt({ 0, 0, 0 });
        if (!c.check("a hand pump, seven pipes and seven outlets placed", ok && pump >= 0)) return true;
        LookAtPump(c);
        Factory::Sync(c.world);
        return true;
    });
    s.step("pour 3 m^3 into the pit", 30.0, [](ScenarioCtx& c) {
        LookAtPump(c);
        c.waitingFor("the pit dug (an idle world)");
        if (c.t < 5.0 || !WorldIdle()) return false;
        Fluid::Pour(*c.body, plot->toBody({ 1.5f, -1.2f, -0.6f }), 3.0f);
        return true;
    });
    s.step("the water settles", 20.0, [](ScenarioCtx& c) {
        LookAtPump(c);
        if (c.t < 6.0) return false;
        const Fluid::Ledger l = Fluid::GetLedger();
        poured0 = Units(l.poured);
        taken0 = Units(l.taken) + Units(l.takenFree);
        ml0 = Waterworks_Stats().pumpedMl;
        c.gt("the pit holds water (m^3)", Fluid::WaterAt(*c.body, pit, 3.0f), 1.0);
        return true;
    });
    s.step("ten seconds of hand pumping round the loop", 20.0, [](ScenarioCtx& c) {
        LookAtPump(c);
        if (c.t >= 10.0) return true;
        Waterworks_HandPump(bodyId, plot->id, pump, 1.0f); // held: at most a pass's worth waits
        return false;
    });
    s.step("poured back exactly what was taken", 15.0, [](ScenarioCtx& c) {
        LookAtPump(c);
        if (c.t < 3.0) return false; // queued takes and pours reach the sim
        const Fluid::Ledger l = Fluid::GetLedger();
        const long long poured = Units(l.poured) - poured0, taken = Units(l.taken) + Units(l.takenFree) - taken0;
        const long long ml = Waterworks_Stats().pumpedMl - ml0;
        c.note(TextFormat("taken %lld units, poured %lld units, pumped %lld ml", taken, poured, ml));
        c.gt("several passes went round (units)", (double)taken, 2000.0);
        c.eq("fill units poured minus taken", (int)(poured - taken), 0);
        return true;
    });
}
