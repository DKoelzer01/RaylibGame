// visual/art-shaft-ports (#2749): a bearing (models.txt "port:shaft") where a shaft joins a rotation machine's port face.
// A press (axis x, cells 0-1) with a shaft against its +x face at floor level and one against its -x face one cell up and
// back; a saw (axis x, cells 4-5) with a hand crank against its +x face; a loose shaft at cell 10 that joins nothing; and
// a shaft beside the press's side (+z: across its axis) that must not get a bearing. Sandbox, day.
// Checks: exactly the three joins draw a bearing. Shot: art_shaft_ports (seen from the front, +z; plot +x on the left).
#include "scenario.h"
#include "artdraw.h"
#include "artregistry.h"
#include "buildtool.h"
#include "machinemodels.h"
#include "plots.h"
#include "rotationplot.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
}

SCENARIO("visual/art-shaft-ports") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("machines with shafts at their ports", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        const uint8_t alongX = (uint8_t)RotationPlot_OrientFor({ 1, 0, 0 }), alongZ = (uint8_t)RotationPlot_OrientFor({ 0, 0, 1 });
        c.check("a press placed", BuildTool_Place(*c.body, *plot, { PartType::Press, { 0, 0, 0 }, 0, 0 }, false));
        c.check("a shaft at the press's +x face", BuildTool_Place(*c.body, *plot, { PartType::Shaft, { 2, 0, 0 }, alongX, 0 }, false));
        c.check("a shaft at the press's -x face, up and back", BuildTool_Place(*c.body, *plot, { PartType::Shaft, { -1, 1, 1 }, alongX, 0 }, false));
        c.check("a shaft across the press's side", BuildTool_Place(*c.body, *plot, { PartType::Shaft, { 1, 0, 2 }, alongZ, 0 }, false));
        c.check("a saw placed", BuildTool_Place(*c.body, *plot, { PartType::Saw, { 4, 0, 0 }, 0, 0 }, false));
        c.check("a hand crank at the saw's +x face", BuildTool_Place(*c.body, *plot, { PartType::HandCrank, { 6, 0, 0 }, alongX, 0 }, false));
        c.check("a loose shaft", BuildTool_Place(*c.body, *plot, { PartType::Shaft, { 10, 0, 0 }, alongX, 0 }, false));
        c.camera(plot->toBody({ 4.6f, 1.5f, 2.6f }), plot->toBody({ 2.0f, 0.4f, 0.4f }), plot->up); // from +x, +z: the +x faces
        return true;
    });
    s.step("a bearing at each join", 20.0, [](ScenarioCtx& c) {
        if (!art::ArtModelFor("port:shaft")) { c.waitingFor("port:shaft to load"); return false; }
        c.waitingFor("the bearings drawn (" + std::to_string(Machines_ShaftPortsDrawn()) + ")");
        if (Machines_ShaftPortsDrawn() < 3 || c.t < 1.0) return false;
        c.near("bearings drawn (the three joins only)", Machines_ShaftPortsDrawn(), 3.0, 0.1);
        c.shot("art_shaft_ports", 100.0);
        c.camera(plot->toBody({ -1.6f, 1.6f, 2.6f }), plot->toBody({ -0.2f, 0.6f, 0.6f }), plot->up); // the press's -x side
        return true;
    });
    s.step("the press's far side", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("0.5 s at the press's -x side");
        if (c.t < 0.5) return false;
        c.shot("art_shaft_ports2", 100.0);
        return true;
    });
}
