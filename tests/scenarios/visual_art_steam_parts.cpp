// visual/art-steam-parts (#2672 batch D): the steam tier's machines drawn by their .glb models (models.txt "part:<item>") in
// place of their code boxes: the coke oven, boiler, forge hammer, alloy smelter, steam macerator and steam lab, in a row
// 1.5 m apart (cells 0, 3, ... 15 along x), facing +z, and a second steam lab turned 90 degrees at cell 19 (its dish and
// screen are code-drawn over the model: they must turn with it). Sandbox, day.
// Checks: each model loads, the plot mesh leaves their cells out, the art pass draws each view's (culled: 3, 3).
// Shots: art_steam_parts (coke oven, boiler, forge hammer), art_steam_parts2 (alloy smelter, steam macerator, steam lab),
// art_steam_lab_turned (the turned lab beside the straight one).
#include "scenario.h"
#include "artdraw.h"
#include "artregistry.h"
#include "buildtool.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
Plot* plot = nullptr;
struct Piece { PartType type; const char* id; };
const Piece kPieces[] = { { PartType::CokeOven, "part:coke_oven" }, { PartType::Boiler, "part:boiler" },
                          { PartType::ForgeHammer, "part:forge_hammer" }, { PartType::AlloySmelter, "part:alloy_smelter" },
                          { PartType::SteamMacerator, "part:steam_macerator" }, { PartType::SteamLab, "part:steam_lab" } };
}

SCENARIO("visual/art-steam-parts") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("the steam tier in a row", 15.0, [](ScenarioCtx& c) {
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
        c.check("a turned steam lab placed", BuildTool_Place(*c.body, *plot, { PartType::SteamLab, { 19, 0, 0 }, (uint8_t)RotateOrientation(0, 1), 0 }, false));
        c.camera(plot->toBody({ 2.0f, 2.8f, 5.5f }), plot->toBody({ 2.0f, 0.7f, 0.5f }), plot->up); // (plot +x shows on the left)
        return true;
    });
    s.step("the models load and swap in", 20.0, [](ScenarioCtx& c) {
        for (const Piece& pc : kPieces)
            if (!art::ArtModelFor(pc.id)) { c.waitingFor(std::string(pc.id) + " to load"); return false; }
        c.waitingFor("the first three drawn (art instances in view " + std::to_string(ArtDraw_LastCount()) + ")");
        if (ArtDraw_LastCount() < 3 || c.t < 1.0) return false;
        for (const Piece& pc : kPieces)
            c.check(std::string("the plot mesh skips ") + pc.id, gPartArtModel && gPartArtModel(pc.type));
        c.gt("art instances in the first view", ArtDraw_LastCount(), 2.5);
        c.shot("art_steam_parts", 100.0);
        c.camera(plot->toBody({ 6.5f, 2.6f, 5.5f }), plot->toBody({ 6.5f, 0.7f, 0.5f }), plot->up);
        return true;
    });
    s.step("the alloy smelter, steam macerator and steam lab", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("the second three drawn (art instances in view " + std::to_string(ArtDraw_LastCount()) + ")");
        if (ArtDraw_LastCount() < 3 || c.t < 0.5) return false;
        c.gt("art instances in the second view", ArtDraw_LastCount(), 2.5);
        c.shot("art_steam_parts2", 100.0);
        c.camera(plot->toBody({ 8.6f, 2.4f, 3.6f }), plot->toBody({ 8.6f, 0.6f, 0.5f }), plot->up);
        return true;
    });
    s.step("the turned steam lab", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("0.5 s at the two labs");
        if (c.t < 0.5) return false;
        c.shot("art_steam_lab_turned", 100.0);
        c.camera(plot->toBody({ 6.8f, 1.6f, 1.9f }), plot->toBody({ 6.5f, 1.1f, 0.5f }), plot->up); // the steam macerator's front, close
        return true;
    });
    s.step("the steam macerator's grinder close", 5.0, [](ScenarioCtx& c) {
        c.waitingFor("0.5 s at the macerator");
        if (c.t < 0.5) return false;
        c.shot("art_steam_macerator", 100.0);
        return true;
    });
}
