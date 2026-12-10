// visual/art-electric-parts (#2672 batch E): the electric tiers' machines drawn by their .glb models (models.txt "part:<item>")
// in place of their code boxes: the LV, MV and HV generators, macerator, battery, ore washer, centrifuge, water pump,
// electrolyzer, chemical reactor, arc furnace, refinery, miner, precision assembler, LV/MV/HV labs, fusion reactor, mass
// driver and the two borehole rigs, in a row 1.5 m apart (cells 0, 3, ... along x), facing +z, and an MV generator turned
// 90 degrees past the row (its fan and coil glow are code-drawn over the model: they must turn with it). Sandbox, day.
// Checks: each model loads, the plot mesh leaves their cells out, the art pass draws each view's three (culled).
// Shots: art_electric_parts, art_electric_parts2 .. 7 (three machines each, in kPieces order), art_electric_turned (the
// turned generator beside the last rig).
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
const Piece kPieces[] = { { PartType::Generator, "part:generator" }, { PartType::MvGenerator, "part:mv_generator" },
                          { PartType::HvGenerator, "part:hv_generator" }, { PartType::Macerator, "part:macerator" },
                          { PartType::Battery, "part:battery" }, { PartType::OreWasher, "part:ore_washer" },
                          { PartType::Centrifuge, "part:centrifuge" }, { PartType::WaterPump, "part:water_pump" },
                          { PartType::Electrolyzer, "part:electrolyzer" }, { PartType::ChemicalReactor, "part:chemical_reactor" },
                          { PartType::ArcFurnace, "part:arc_furnace" }, { PartType::Refinery, "part:refinery" },
                          { PartType::Miner, "part:miner" }, { PartType::PrecisionAssembler, "part:precision_assembler" },
                          { PartType::LvLab, "part:lv_lab" }, { PartType::MvLab, "part:mv_lab" }, { PartType::HvLab, "part:hv_lab" },
                          { PartType::FusionReactor, "part:fusion_reactor" }, { PartType::MassDriver, "part:mass_driver" },
                          { PartType::BoreholeRig, "part:borehole_rig" }, { PartType::LvBoreholeRig, "part:lv_borehole_rig" } };
constexpr int kPieceCount = (int)(sizeof(kPieces) / sizeof(kPieces[0]));
constexpr int kViews = (kPieceCount + 2) / 3;
constexpr float kTurnedCell = 3.0f * kPieceCount + 1.0f; // the turned generator's cell x, past the row
// The camera on view v: in front of the middle of its three machines (plot +x shows on the left).
void ViewCamera(ScenarioCtx& c, int v) {
    const float x = 2.0f + 4.5f * v;
    c.camera(plot->toBody({ x, 3.0f, 6.0f }), plot->toBody({ x, 1.1f, 0.5f }), plot->up); // the refinery stands 2.9 m
}
int view = 0;
double viewAt = 0.0; // the step time the camera moved to the current view
}

SCENARIO("visual/art-electric-parts") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 75.0;
    s.needsRender = true;
    s.step("the electric tiers in a row", 15.0, [](ScenarioCtx& c) {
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
        c.check("a turned MV generator placed", BuildTool_Place(*c.body, *plot, { PartType::MvGenerator, { (int)kTurnedCell, 0, 0 }, (uint8_t)RotateOrientation(0, 1), 0 }, false));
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
    s.step("each view of three", 20.0, [](ScenarioCtx& c) {
        const int want = std::min(3, kPieceCount - 3 * view);
        c.waitingFor("view " + std::to_string(view + 1) + " drawn (art instances in view " + std::to_string(ArtDraw_LastCount()) + ")");
        if (ArtDraw_LastCount() < want || c.t < viewAt + 0.5) return false;
        c.gt("art instances in view " + std::to_string(view + 1), ArtDraw_LastCount(), want - 0.5);
        c.shot(view == 0 ? std::string("art_electric_parts") : "art_electric_parts" + std::to_string(view + 1), 100.0);
        if (++view < kViews) { ViewCamera(c, view); viewAt = c.t; return false; }
        const float x = kTurnedCell * kCellSize - 0.5f; // between the last rig and the turned generator
        c.camera(plot->toBody({ x, 2.6f, 4.5f }), plot->toBody({ x, 0.8f, 0.5f }), plot->up);
        return true;
    });
    s.step("the turned MV generator", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("0.5 s at the turned generator");
        if (c.t < 0.5) return false;
        c.shot("art_electric_turned", 100.0);
        return true;
    });
}
