// visual/belts-lift (#3997): a belt run that climbs one cell, drawn as a lift column. Laid in code (Plot::addBelt),
// the camera looks at the run from its open side. A capture of the column is taken later by the reviewer.
#include "scenario.h"
#include "beltmodels.h"
#include "factory.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
}

SCENARIO("visual/belts-lift") {
    s.tags = { "factory", "belts", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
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
        ConduitRun run; run.material = "basic"; run.points = { { 0, 0, 4 }, { 24, 0, 4 }, { 24, 8, 4 } }; // along x, then one cell up (#3997)
        return c.check("the belt added to the plot", plot->addBelt(run) > 0);
    });
    s.step("the column is drawn", 15.0, [](ScenarioCtx& c) {
        c.camera(plot->toBody({ 3.4f, 1.1f, 2.4f }), plot->toBody({ 2.5f, 0.0f, 1.2f }), plot->up);
        Factory::Sync(c.world);
        c.waitingFor("a drawn frame");
        if (c.t < 1.0) return false;
        const BeltDrawStats& st = Belts_LastStats();
        c.eq("one run drawn", st.runs, 1);
        c.eq("two segments", st.segments, 2);
        c.eq("one lift column", st.lifts, 1);
        return true;
    });
}
