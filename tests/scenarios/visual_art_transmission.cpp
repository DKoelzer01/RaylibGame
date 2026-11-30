// visual/art-transmission (#2465): the gearbox and the stress gauge drawn by their .glb models (resources/data/models.txt
// "part:gearbox", "part:stress_gauge"). They are no machines: they get a spot only while a model draws them, and the model
// takes the part's whole orientation (Machines_SubmitArt). In the sandbox by day: a stress gauge in a shaft line along x
// (its collars meet the shafts), a gearbox as placed (axis z) and one with its axis upright (its blank faces up and down).
// Checks: both models load, the plot mesh leaves their cells out, the art pass drew all three, the plot mesh lost the
// boxes. Shots: art_transmission_front, art_transmission_above.
#include "scenario.h"
#include "artdraw.h"
#include "artregistry.h"
#include "buildtool.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>
#include <vector>

namespace {
Plot* plot = nullptr;
int trisBefore = 0;

// Place a one-cell part so that it fills `cell` whatever its orientation (a turn moves the cell about the origin corner).
bool PlaceAt(ScenarioCtx& c, PartType t, Int3 cell, int orient) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint({ t, { 0, 0, 0 }, (uint8_t)orient, 0 }, fp);
    if (fp.size() != 1) return false;
    const Int3 o = { cell.x - fp[0].first.x, cell.y - fp[0].first.y, cell.z - fp[0].first.z };
    if (!BuildTool_Place(*c.body, *plot, { t, o, (uint8_t)orient, 0 }, false)) return false;
    const int at = plot->partAt(cell);
    return at >= 0 && plot->parts[at].type == t;
}
}

SCENARIO("visual/art-transmission") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 90.0;
    s.needsRender = true;
    s.step("a gauge in a shaft line and two gearboxes", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        const int alongX = RotateOrientation(0, 1), upright = RotateOrientation(0, 0);
        c.check("shaft west placed", PlaceAt(c, PartType::Shaft, { 1, 0, 0 }, alongX));
        c.check("stress gauge placed", PlaceAt(c, PartType::StressGauge, { 2, 0, 0 }, alongX));
        c.check("shaft east placed", PlaceAt(c, PartType::Shaft, { 3, 0, 0 }, alongX));
        c.check("gearbox placed", PlaceAt(c, PartType::Gearbox, { 1, 0, 2 }, 0));
        c.check("upright gearbox placed", PlaceAt(c, PartType::Gearbox, { 3, 0, 2 }, upright));
        c.camera(plot->toBody({ 1.25f, 1.0f, 3.6f }), plot->toBody({ 1.25f, 0.25f, 0.75f }), plot->up);
        return true;
    });
    s.step("the models load and swap in", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("part:gearbox and part:stress_gauge loaded and drawn");
        if (!art::ArtModelFor("part:gearbox") || !art::ArtModelFor("part:stress_gauge") || ArtDraw_LastCount() < 3) {
            trisBefore = std::max(trisBefore, plot->meshTriangles()); // still the boxes, before the swap's re-mesh
            return false;
        }
        if (c.t < 1.0) return false;
        c.check("the plot mesh skips the gearbox", gPartArtModel && gPartArtModel(PartType::Gearbox));
        c.check("the plot mesh skips the stress gauge", gPartArtModel && gPartArtModel(PartType::StressGauge));
        c.gt("art instances drawn (2 gearboxes, 1 gauge)", ArtDraw_LastCount(), 2.5);
        c.metric("plot mesh triangles, boxes", trisBefore, "", false);
        c.metric("plot mesh triangles, models", plot->meshTriangles(), "", false);
        c.lt("the boxes left the plot mesh", plot->meshTriangles(), trisBefore);
        c.shot("art_transmission_front", 100.0);
        c.camera(plot->toBody({ 1.25f, 2.6f, 2.4f }), plot->toBody({ 1.25f, 0.25f, 0.9f }), plot->up); // from above
        return true;
    });
    s.step("from above", 5.0, [](ScenarioCtx& c) {
        if (c.t < 1.0) return false;
        c.shot("art_transmission_above", 100.0);
        return true;
    });
}
