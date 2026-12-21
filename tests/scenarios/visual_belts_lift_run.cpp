// visual/belts-lift-run (#3997): a belt run that climbs the lift column and carries on to a chest above it: the items ride
// up the column (past its corner) and out into that chest. Captured later by the reviewer.
#include "scenario.h"
#include "beltmodels.h"
#include "buildtool.h"
#include "factory.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
uint64_t bodyId = 0;
int chestA = -1, chestB = -1;
int64_t cornerPos = 0; // corner, 1/64-cell units
bool sawTop = false;   // an item seen past the corner, on the column's way up

void Look(ScenarioCtx& c) { c.camera(plot->toBody({ 4.5f, 2.5f, 4.0f }), plot->toBody({ 2.0f, 0.8f, 0.3f }), plot->up); }

int Stone(int part) {
    static int last[2] = { -1, -1 }; // -1 until the factory has filled a view
    const MachineView v = Factory::View(bodyId, plot->id, part);
    int& l = last[part == chestA ? 0 : 1];
    if (v.valid) {
        l = 0;
        for (const auto& [item, n] : v.inSlots) if (item == "stone") l += n;
    }
    return l;
}
}

SCENARIO("visual/belts-lift-run") {
    s.tags = { "factory", "belts", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.step("a run that climbs the lift and carries on into a chest above", 30.0, [](ScenarioCtx& c) {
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
        if (!c.check("the chest placed", BuildTool_Place(*c.body, *plot, { PartType::Chest, { 0, 0, 0 }, 0 }, false))) return false;
        chestA = plot->partAt({ 0, 0, 0 });
        int xa = 0; while (plot->partAt({ xa + 1, 0, 0 }) == chestA) ++xa; // chest's last x cell
        // One cell up: its west item port sits at y = 8, the lift's top floor.
        c.check("the chest above placed", BuildTool_Place(*c.body, *plot, { PartType::Chest, { 4, 1, 0 }, 0 }, false));
        chestB = plot->partAt({ 4, 1, 0 });
        cornerPos = (24 - (xa * 8 + 6)) * 8; // 80
        // East, up the lift one cell, east on floor y = 8, ending on chest B's west port.
        ConduitRun run; run.material = "basic"; run.points = { { xa * 8 + 6, 0, 4 }, { 24, 0, 4 }, { 24, 8, 4 }, { 32, 8, 4 } };
        return c.check("the belt added to the plot", plot->addBelt(run) > 0) && chestA >= 0 && chestB >= 0;
    });
    s.step("the camera frames the column", 15.0, [](ScenarioCtx& c) {
        Look(c);
        Factory::Sync(c.world);
        c.waitingFor("a drawn frame");
        if (c.t < 1.0) return false;
        const BeltDrawStats& st = Belts_LastStats();
        c.eq("one run drawn", st.runs, 1);
        c.eq("three segments", st.segments, 3);
        c.eq("one lift column", st.lifts, 1);
        return true;
    });
    s.step("stone into the chest", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("the chest view");
        if (!Factory::View(bodyId, plot->id, chestA).valid) return false;
        Factory::Insert(bodyId, plot->id, chestA, "stone", 12);
        return true;
    });
    s.step("items ride up the column and out into the chest above", 30.0, [](ScenarioCtx& c) {
        Look(c);
        Factory::Sync(c.world);
        Factory::BeltPlotView v;
        if (!Factory::BeltItems(bodyId, plot->id, v)) return false;
        // pos is 1/64-cell units along the run; the vertical segment spans cornerPos .. cornerPos + 64; sawTop latches.
        for (const auto& l : v.lines) for (int64_t p : l.pos) if (p > cornerPos + 32 && p <= cornerPos + 64) sawTop = true;
        const int b = Stone(chestB);
        if ((!sawTop || b < 12) && c.t < 25.0) return false;
        c.metric("12 stone up the lift after", c.t, "s", false);
        c.check("an item was seen on the lift column", sawTop);
        c.gt("stone reached the chest at the top of the lift", b, 0);
        c.eq("all 12 stone reached the chest at the top", b, 12);
        return true;
    });
}
