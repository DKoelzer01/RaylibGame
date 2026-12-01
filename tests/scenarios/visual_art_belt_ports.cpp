// visual/art-belt-ports (#2559): a conduit mini-port (models.txt "port:belt") drawn where a belt joins a machine face.
// In the sandbox by day: two chests 3 m apart and two belts side by side from chest A's east face to chest B's west
// face, both off the face centre (the sim's joints, BeltTool_Joints). Checks: the chute model loads and one is drawn at
// each of the four ends (Machines_PortsDrawn). Shots: art_belt_ports (all ends from above and south),
// art_belt_port_close (chest B's two chutes, each centred on its belt).
#include "scenario.h"
#include "artregistry.h"
#include "belttool.h"
#include "buildtool.h"
#include "machinemodels.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
int xa = 0, xb = 6;
}

SCENARIO("visual/art-belt-ports") {
    s.tags = { "visual", "art", "belts" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("two chests and a belt between them", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 6.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        const bool ok = BuildTool_Place(*c.body, *plot, { PartType::Chest, { 0, 0, 0 }, 0 }, false)
                     && BuildTool_Place(*c.body, *plot, { PartType::Chest, { 6, 0, 0 }, 0 }, false);
        const int chestA = plot->partAt({ 0, 0, 0 }), chestB = plot->partAt({ 6, 0, 0 });
        if (!c.check("two chests placed", ok && chestA >= 0 && chestB >= 0)) return true;
        while (plot->partAt({ xa + 1, 0, 0 }) == chestA) ++xa;
        while (xb > 0 && plot->partAt({ xb - 1, 0, 0 }) == chestB) --xb;
        // Two belts side by side, A's east face to B's west face (the run factory/belt-tool lays), each off the face
        // centre: across slots 2 and 6 (a belt spans [c - 2, c + 1], so both fit in the cell; Conduit_BeltEndAtPort).
        for (int across : { 2, 6 }) {
            ConduitRun run;
            run.kind = ConduitKind::Belt;
            run.material = "conveyor";
            run.size = kBeltWidth;
            run.points = { { xa * 8 + 6, 0, across }, { xb * 8, 0, across } };
            std::string why;
            c.check(across == 2 ? "belt at slot 2 placed" : "belt at slot 6 placed", BeltTool_Place(*c.body, *plot, run, false, &why));
            c.note(why.c_str());
        }
        c.camera(plot->toBody({ 1.8f, 2.4f, -2.2f }), plot->toBody({ 1.8f, 0.2f, 0.4f }), plot->up);
        return true;
    });
    s.step("a chute at each end", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("port:belt loaded and drawn");
        if (!art::ArtModelFor("port:belt") || Machines_PortsDrawn() < 1 || c.t < 1.0) return false;
        c.eq("a chute drawn at each belt end", Machines_PortsDrawn(), 4);
        c.eq("the sim lists the same joints", (int)BeltTool_Joints(*plot).size(), 4);
        c.shot("art_belt_ports", 100.0);
        c.camera(plot->toBody({ (xb * 0.5f) - 1.1f, 0.9f, -0.9f }), plot->toBody({ xb * 0.5f, 0.15f, 0.25f }), plot->up);
        return true;
    });
    s.step("chest B's chute", 5.0, [](ScenarioCtx& c) {
        if (c.t < 1.0) return false;
        c.shot("art_belt_port_close", 100.0);
        return true;
    });
}
