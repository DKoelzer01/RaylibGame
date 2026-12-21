// visual/belts-lift (#3997): a chest feeds stone onto a belt run that climbs one cell, drawn as a lift column; the
// vertical end cannot dock (BeltEnd::None), so the items pack against the column top. Captured later by the reviewer.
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
int chestA = -1;
int64_t cornerPos = 0; // corner, 1/64-cell units
void Look(ScenarioCtx& c) { c.camera(plot->toBody({ 1.7f, 1.45f, 1.55f }), plot->toBody({ 0.8f, 0.3f, 0.3f }), plot->up); }
int OnColumn(Factory::BeltPlotView& v) { int n = 0; for (const auto& l : v.lines) for (int64_t p : l.pos) if (p > cornerPos) ++n; return n; }
}

SCENARIO("visual/belts-lift") {
    s.tags = { "factory", "belts", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.step("a run along x that climbs one cell", 30.0, [](ScenarioCtx& c) {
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
        cornerPos = (24 - (xa * 8 + 6)) * 8; // 80
        ConduitRun run; run.material = "basic"; run.points = { { xa * 8 + 6, 0, 4 }, { 24, 0, 4 }, { 24, 8, 4 } }; // along x, then one cell up (#3997)
        return c.check("the belt added to the plot", plot->addBelt(run) > 0);
    });
    s.step("the column is drawn", 15.0, [](ScenarioCtx& c) {
        Look(c);
        Factory::Sync(c.world);
        c.waitingFor("a drawn frame");
        if (c.t < 1.0) return false;
        const BeltDrawStats& st = Belts_LastStats();
        c.eq("one run drawn", st.runs, 1);
        c.eq("two segments", st.segments, 2);
        c.eq("one lift column", st.lifts, 1);
        return true;
    });
    s.step("stone into the chest", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("the chest view");
        if (!Factory::View(bodyId, plot->id, chestA).valid) return false;
        Factory::Insert(bodyId, plot->id, chestA, "stone", 12);
        return true;
    });
    s.step("items ride up the column", 30.0, [](ScenarioCtx& c) {
        Look(c);
        Factory::Sync(c.world);
        Factory::BeltPlotView v;
        if (!Factory::BeltItems(bodyId, plot->id, v)) return false;
        c.waitingFor("the run to pack against the column top");
        if (OnColumn(v) < 4) return false; // packed: 4 items above the corner
        const BeltDrawStats& st = Belts_LastStats();
        c.eq("one run drawn", st.runs, 1);
        c.eq("two segments", st.segments, 2);
        c.eq("one lift column", st.lifts, 1);
        c.gt("items drawn", st.items, 3);
        c.gt("items on the lift column", OnColumn(v), 3);
        return true;
    });
}
