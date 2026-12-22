// visual/decor-free (#3289): furniture drawn at its free transform. A floor, a wall behind it, then a row of tables and
// seats first on the grid and then nudged and turned. Checks: the plot mesh gains triangles once the items leave their grid
// cubes (no face is culled against or on a moved cube). Shots: decor_free_grid, decor_free_moved, decor_free_top.
#include "scenario.h"
#include "buildtool.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
int item[4] = {};
int gridTris = 0;
}

SCENARIO("visual/decor-free") {
    s.tags = { "visual", "build" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("furniture on the grid", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        bool built = true;
        for (int x = 0; x < 7; ++x) {
            for (int z = 0; z < 4; ++z) built &= BuildTool_Place(*c.body, *plot, { PartType::Cube, { x, 0, z }, 0, 0 }, false);
            built &= BuildTool_Place(*c.body, *plot, { PartType::Cube, { x, 1, 3 }, 0, 0 }, false);
        }
        c.check("floor and wall placed", built);
        for (int i = 0; i < 4; ++i) item[i] = plot->placeDecor(i & 1 ? PartType::Seat : PartType::Table, { 1 + i, 1, 2 }, 0, 0, 0);
        c.check("furniture placed", item[0] >= 0 && item[1] >= 0 && item[2] >= 0 && item[3] >= 0);
        c.camera(plot->toBody({ 1.6f, 2.2f, -1.2f }), plot->toBody({ 1.6f, 0.6f, 1.0f }), plot->up);
        return true;
    });
    s.step("nudged and turned", 10.0, [](ScenarioCtx& c) {
        if (c.t < 1.0) return false;
        gridTris = plot->meshTriangles();
        c.shot("decor_free_grid", 100.0);
        const FreeXform to[4] = { { 0, 0, 450 }, { 0, 0, 200 }, { 8, 0, 0 }, { 6, 4, 1200 } };
        bool moved = true;
        for (int i = 0; i < 4; ++i) moved &= plot->moveDecor(item[i], { 1 + i, 1, i == 1 ? 1 : 2 }, to[i]) >= 0;
        c.check("furniture moved", moved);
        return true;
    });
    s.step("the mesh follows", 10.0, [](ScenarioCtx& c) {
        if (c.t < 1.0) return false;
        c.gt("moved furniture keeps the faces the grid hid", plot->meshTriangles(), gridTris);
        c.shot("decor_free_moved", 100.0);
        c.camera(plot->toBody({ 1.6f, 3.6f, 0.7f }), plot->toBody({ 1.6f, 0.5f, 1.05f }), plot->up);
        return true;
    });
    s.step("from above", 5.0, [](ScenarioCtx& c) {
        if (c.t < 1.0) return false;
        c.shot("decor_free_top", 100.0);
        return true;
    });
}
