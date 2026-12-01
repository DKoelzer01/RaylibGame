// visual/art-rotation-parts (#2672 batch C): the rotation machines drawn by their .glb models (models.txt "part:<item>") in
// place of their code boxes: saw, press, lathe, wiremill, trip hammer, mixer, rotary sieve, rotary pump, steam engine, dynamo
// and electric motor, in a row 1.5 m apart (cells 0, 3, ... along x), facing +z, and a press turned 90 degrees past the row.
// What turns (blade, flywheel, camshaft, paddles, trommel, wheel, drum) is drawn by rotationmodels.cpp along the part's
// local x on the model's bearing stands: on the turned press the flywheel must still sit between its stands. Sandbox, day.
// Checks: each model loads, the plot mesh leaves their cells out, the art pass draws each view's three (culled).
// Shots: art_rotation_parts, art_rotation_parts2 .. 4 (three machines each, in kPieces order), art_rotation_turned.
#include "scenario.h"
#include "artdraw.h"
#include "artregistry.h"
#include "buildtool.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <algorithm>
#include <raymath.h>

namespace {
Plot* plot = nullptr;
struct Piece { PartType type; const char* id; };
const Piece kPieces[] = { { PartType::Saw, "part:mechanical_saw" }, { PartType::Press, "part:mechanical_press" },
                          { PartType::Lathe, "part:lathe" }, { PartType::Wiremill, "part:wiremill" },
                          { PartType::TripHammer, "part:trip_hammer" }, { PartType::Mixer, "part:mixer" },
                          { PartType::RotarySieve, "part:rotary_sieve" }, { PartType::RotaryPump, "part:rotary_pump" },
                          { PartType::SteamEngine, "part:steam_engine" }, { PartType::Dynamo, "part:dynamo" },
                          { PartType::Motor, "part:electric_motor" } };
constexpr int kPieceCount = (int)(sizeof(kPieces) / sizeof(kPieces[0]));
constexpr int kViews = (kPieceCount + 2) / 3;
constexpr float kTurnedCell = 3.0f * kPieceCount + 1.0f; // the turned press's cell x, past the row
// The camera on view v: in front of the middle of its three machines (plot +x shows on the left).
void ViewCamera(ScenarioCtx& c, int v) {
    const float x = 2.0f + 4.5f * v;
    c.camera(plot->toBody({ x, 2.8f, 5.0f }), plot->toBody({ x, 1.0f, 0.5f }), plot->up);
}
int view = 0;
double viewAt = 0.0; // the step time the camera moved to the current view
}

SCENARIO("visual/art-rotation-parts") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("the rotation machines in a row", 15.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0) return false;
        terrainTool.creative = false;
        const Vector3 dir = c.spawnDirLocal();
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, dir));
        const Vector3 p = Vector3Normalize(Vector3Add(Vector3Scale(dir, c.field->radius), Vector3Scale(east, 2.0f)));
        const Vector3 ground = Vector3Scale(p, c.field->radius + c.field->elevation(p) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        plot = c.body->plots->plotFor(ground, 0.0f, true);
        int x = 0;
        for (const Piece& pc : kPieces) {
            c.check(std::string(pc.id) + " placed", BuildTool_Place(*c.body, *plot, { pc.type, { x, 0, 0 }, 0, 0 }, false));
            x += 3;
        }
        c.check("a turned press placed", BuildTool_Place(*c.body, *plot, { PartType::Press, { (int)kTurnedCell, 0, 0 }, (uint8_t)RotateOrientation(0, 1), 0 }, false));
        view = 0;
        viewAt = 0.0;
        ViewCamera(c, 0);
        return true;
    });
    s.step("the models load and swap in", 20.0, [](ScenarioCtx& c) {
        for (const Piece& pc : kPieces)
            if (!art::ArtModelFor(pc.id)) { c.waitingFor(std::string(pc.id) + " to load"); return false; }
        c.waitingFor("the first three drawn (art instances in view " + std::to_string(ArtDraw_LastCount()) + ")");
        if (ArtDraw_LastCount() < 3 || c.t < 1.0) return false;
        for (const Piece& pc : kPieces)
            c.check(std::string("the plot mesh skips ") + pc.id, gPartArtModel && gPartArtModel(pc.type));
        return true;
    });
    s.step("each view of three", 15.0, [](ScenarioCtx& c) {
        const int want = std::min(3, kPieceCount - 3 * view);
        c.waitingFor("view " + std::to_string(view + 1) + " drawn (art instances in view " + std::to_string(ArtDraw_LastCount()) + ")");
        if (ArtDraw_LastCount() < want || c.t < viewAt + 0.5) return false;
        c.gt("art instances in view " + std::to_string(view + 1), ArtDraw_LastCount(), want - 0.5);
        c.shot(view == 0 ? std::string("art_rotation_parts") : "art_rotation_parts" + std::to_string(view + 1), 100.0);
        if (++view < kViews) { ViewCamera(c, view); viewAt = c.t; return false; }
        const float x = kTurnedCell * kCellSize + 0.5f; // the turned press, from its front-left
        c.camera(plot->toBody({ x - 2.0f, 2.6f, 3.5f }), plot->toBody({ x, 1.0f, 0.5f }), plot->up);
        return true;
    });
    s.step("the turned press", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("0.5 s at the turned press");
        if (c.t < 0.5) return false;
        c.shot("art_rotation_turned", 100.0);
        return true;
    });
}
