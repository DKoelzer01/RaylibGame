// visual/colour-cues (#1017): the shape cues that back up each colour signal, one shot each, in whatever colour vision mode
// the run has: RAYLIBGAME_COLOR_VISION=0 (Normal), 1 (Red-green) or 2 (Blue-yellow) overrides the setting. Each shot's name
// ends in that number, so the three runs keep their own pictures (reported against a baseline, never failed).
//   hud:       the vitals bars with the shadowed labels; the minimap with a thornback (triangle), a plains runner (diamond)
//              and a woolback (dot).
//   rarity:    five bronze swords, Uncommon to Ancient, and a plain one in the bag: 1..5 pips, none on the plain one.
//   blueprint: a team blueprint of one cube a cell below its origin, aimed at a floor: nothing can go there, crossed.
//   orbit:     the flight map just after a launch: the part of the path that ends in the ground is dashed.
#include "scenario.h"
#include "animals.h"
#include "blueprint.h"
#include "buildtool.h"
#include "composed.h"
#include "gameui.h"
#include "gear.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "plots.h"
#include "rocket.h"
#include "survival.h"
#include "terraintool.h"
#include "uipalette.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
Plot* plot = nullptr;
Int3 base{};
Vector3 feet0{};
bool done = false;
double launchT = 0.0;

std::string Shot(const char* what) { return TextFormat("%s_%d", what, (int)UiPalette_Mode()); }
Vector3 At(float x, float y, float z) { return plot->toBody({ x * kCellSize, y * kCellSize, z * kCellSize }); }
}

SCENARIO("visual/colour-cues") {
    s.tags = { "visual", "ui" };
    s.world = ScenarioWorld::Sandbox; // (the flat plane: no planet to stream)
    s.args = { "--day" };
    s.timeout = 240.0;
    s.needsRender = true;
    s.step("settle on the ground", 90.0, [](ScenarioCtx& c) {
        player.flyMode = false;
        c.waitingFor("grounded and an idle world");
        done = false;
        return c.T >= 1.0 && player.grounded && WorldIdle();
    });
    s.step("the vitals bars and the minimap's marks", 10.0, [](ScenarioCtx& c) {
        if (!done) {
            done = true;
            Animals_SetNaturalSpawns(false);
            Animals_SetThreats(false);
            Animals_Reset();
            inventory.add("map", 1);
            feet0 = c.body->toLocalD(player.position).toFloat();
            const Vector3 up = Vector3Normalize(feet0);
            const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up)), north = Vector3CrossProduct(up, east);
            const char* kinds[3] = { "thornback", "plains_runner", "woolback" };
            const Vector3 off[3] = { Vector3Scale(east, 45.0f), Vector3Scale(north, 60.0f), Vector3Scale(east, -45.0f) }; // (1.5 m a minimap pixel: clear of the arrow)
            for (int i = 0; i < 3; ++i) {
                const Vector3 d = Vector3Normalize(Vector3Add(feet0, off[i]));
                c.check(TextFormat("a %s spawned", kinds[i]), Animals_Spawn(c.world, *c.body, kinds[i], Vector3Scale(d, c.field->radius + c.field->elevation(d)), 1, false, 0.01f) > 0);
            }
        }
        survival.oxygen = 70.0f; // under full, so the O2 bar shows in breathable air
        if (c.t < 1.0) return false;
        c.shot(Shot("cues_hud"), 100.0);
        Animals_Reset();
        done = false;
        return true;
    });
    s.step("rarity pips", 10.0, [](ScenarioCtx& c) {
        if (!done) {
            done = true;
            for (int r = 1; r <= 5; ++r) {
                const std::string data = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), r, 7);
                c.eq(TextFormat("sword %d has its rarity", r), Gear_RarityOf(data), r);
                inventory.addInstance("weapon_sword", data);
            }
            inventory.addInstance("weapon_sword", Composed_MakeData("bronze"));
            GameUI_ShowScreen(GameScreen::Inventory);
        }
        if (c.t < 1.0) return false;
        c.check("the window is open", GameUI_InventoryOpen());
        c.shot(Shot("cues_rarity"), 100.0);
        if (GameUI_InventoryOpen()) GameUI_ToggleInventory();
        done = false;
        return true;
    });
    s.step("a blueprint that can't go there", 20.0, [](ScenarioCtx& c) {
        if (!done) {
            done = true;
            if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
            const Vector3 feet = c.body->toLocalD(player.position).toFloat();
            plot = c.body->plots->plotFor(feet, 0.0f, true);
            base = plot->cellAt(plot->toPlot(feet));
            base.x += 2; // (the floor on the ground's own row, its top below the eye)
            const int mat = std::max(0, BuildMaterialForItem("stone_brick"));
            int placed = 0;
            for (int x = 0; x < 5; ++x)
                for (int z = -2; z <= 2; ++z) placed += plot->place({ PartType::Cube, { base.x + x, base.y, base.z + z }, 0, (uint8_t)mat }) >= 0;
            c.eq("floor cells placed", placed, 25);
            terrainTool.creative = true;
            Blueprint_ApplyTeamText(1, "blueprint\nname below\nparts 1\nCube 0 -1 0 0 0\nblueprint_end\n");
            Blueprint_SetActive(0);
            c.check("the team blueprint is the active one", Blueprint_Active() && Blueprint_Active()->name == "below");
        }
        // On foot (c.camera flies, and the game's own update turns the build tool off for a flying player before the frame
        // draws, so the preview would not be in the shot), as visual/translucent-glass does it.
        const Vector3 feet = At(base.x - 1.5f, base.y, base.z + 0.5f), at = At(base.x + 1.5f, base.y + 1.0f, base.z + 0.5f);
        static bool stood = false;
        if (c.t < 0.05) stood = false;
        if (!stood) {
            stood = true;
            player.flyMode = false;
            player.position = c.world.renderOrigin + DVec3(c.body->toWorld(feet));
            player.velocity = c.body->surfaceVelocity(c.body->toWorld(feet));
            player.nearest = c.body;
        }
        player.applyToCamera(c.world);
        player.forward = Vector3Normalize(Vector3Subtract(c.body->toWorld(at), c.world.camera.position));
        player.applyToCamera(c.world);
        buildTool.active = true;
        BuildTool_Update(c.world, PlayerInput::None(), true);
        if (c.t < 1.0) return false;
        Vector3 no{}; Int3 o{};
        const Plot* ap = BuildTool_AimPlacement(&no, &o);
        c.check("aimed at the floor", ap == plot);
        c.check("build mode is on", buildTool.active);
        c.check("nothing of the blueprint fits there", ap && Blueprint_Active() && !Blueprint_Fits(*ap, *Blueprint_Active(), o));
        c.shot(Shot("cues_blueprint"), 100.0);
        buildTool.active = false;
        Blueprint_ResetTeams();
        done = false;
        return true;
    });
    s.step("build, board and launch", 30.0, [](ScenarioCtx& c) {
        if (!done) {
            done = true;
            Planetoid& p = *c.body;
            const Vector3 home = c.spawnDirLocal();
            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 }));
            const Vector3 pad = Vector3Normalize(Vector3Add(home, Vector3Scale(t1, 40.0f / c.field->radius)));
            if (!p.plots) p.plots = std::make_unique<PlotSet>();
            Plot* rocket = p.plots->plotFor(Vector3Scale(pad, c.field->radius + c.field->elevation(pad)), 0.0f, true);
            bool ok = BuildTool_Place(p, *rocket, { PartType::RocketEngine, { 0, 0, 0 }, 0 }, false);
            const Int3 legs[4] = { { -1, 0, -1 }, { 2, 0, -1 }, { -1, 0, 2 }, { 2, 0, 2 } };
            for (const Int3& l : legs) ok &= BuildTool_Place(p, *rocket, { PartType::LandingLeg, l, 0 }, false);
            ok &= BuildTool_Place(p, *rocket, { PartType::FuelTank, { 0, 2, 0 }, 0 }, false);
            ok &= BuildTool_Place(p, *rocket, { PartType::Guidance, { 0, 4, 0 }, 0 }, false);
            ok &= BuildTool_Place(p, *rocket, { PartType::Cockpit, { 0, 5, 0 }, 0 }, false);
            inventory.add("rocket_fuel", 30);
            Rocket_LoadFuel(*rocket, 30);
            inventory.add("oxygen_canister", 1);
            Rocket_LoadAir(*rocket, 1);
            c.check("the rocket is built and boarded", ok && Rocket_Board(c.world, p, *rocket));
            Rocket_SetWarp(0);
            Rocket_SetAutopilot(RocketAutopilot::Ascent, 45000.0);
            return false;
        }
        DVec3 com; Vector3 vel;
        c.waitingFor("the rocket flying");
        if (c.t < 1.0 || !Rocket_TestState(com, vel)) return false;
        launchT = c.T;
        return true;
    });
    s.step("the flight map's impact path, dashed", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("4 s of climb");
        if (c.T - launchT < 4.0) return false;
        Rocket_SetMapView(true);
        if (c.T - launchT < 5.0) return false;
        c.check("the flight map is up", Rocket_MapView());
        c.shot(Shot("cues_orbit"), 100.0);
        Rocket_SetMapView(false);
        return true;
    });
}
