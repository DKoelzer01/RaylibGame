// visual/art-station (#2465): station parts drawn by their .glb (models.txt "part:station_core"...). In the sandbox by
// day: a station core on the ground, seen from the sun side (plot -x, -z). Checks: the part places, its model loads, the
// plot mesh leaves its cells out, the art pass draws it. Shot: art_station.
#include "scenario.h"
#include "artdraw.h"
#include "artregistry.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
const Part core{ PartType::StationCore, { 0, 0, 0 }, 0, 0 };
}

SCENARIO("visual/art-station") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("a station core", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        c.check("station core placed", plot->place(core) >= 0);
        c.camera(plot->toBody({ -1.6f, 1.6f, -1.6f }), plot->toBody({ 0.6f, 0.5f, 0.6f }), plot->up);
        return true;
    });
    s.step("the models load and swap in", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("part:station_core loaded and drawn");
        if (!art::ArtModelFor("part:station_core") || ArtDraw_LastCount() < 1 || c.t < 1.0) return false;
        c.check("the plot mesh skips the station core", gPartArtModel && gPartArtModel(PartType::StationCore));
        c.shot("art_station", 100.0);
        return true;
    });
}
