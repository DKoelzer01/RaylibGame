// visual/art-pickaxe (#2452): the first-person pickaxe drawn by its .glb (models.txt "item:pickaxe", viewmodel.cpp), its
// "head" material tinted by the tool's head colour. A composed iron pickaxe selected on the hotbar as a player would
// (key 4), standing: the model loaded and has a "head" material, the pickaxe is in hand; a shot (visual/held-items shows a
// bronze one: the head colour differs, the handle keeps its wood).
#include "artmodel.h"
#include "artregistry.h"
#include "composed.h"
#include "hotbar.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "scenario.h"
#include "terraintool.h"
#include "world.h"
#include <string>

SCENARIO("visual/art-pickaxe") {
    s.tags = { "visual", "art" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 60.0;
    s.needsRender = true;
    s.step("stand; the pickaxe model loads", 30.0, [](ScenarioCtx& c) {
        if (c.t < 0.05) { player.flyMode = false; player.spawnOn(c.world, *c.body, c.spawnDirWorld()); terrainTool.creative = false; }
        c.waitingFor("an idle world and the pickaxe model");
        return c.t > 1.0 && WorldIdle() && art::ArtModelFor("item:pickaxe");
    });
    s.step("give and select (key 4)", 1.0, [](ScenarioCtx&) {
        inventory.addInstance("tool_pickaxe", Composed_MakeData("iron"));
        Hotbar_Bind(3, "tool_pickaxe");
        gScenarioInput = true;
        gFakeSlot = 3;
        return true;
    });
    s.step("the iron pickaxe in hand: the model draws it", 5.0, [](ScenarioCtx& c) {
        player.flyMode = false;
        if (c.t < 1.5) return false; // selected and raised
        c.check("the model has a head material", art::ArtModelFor("item:pickaxe")->materialIndex("head") >= 0);
        c.check("the iron pickaxe in hand", terrainTool.heldTool == "tool_pickaxe", "held '" + terrainTool.heldTool + "'");
        c.shot("art_pickaxe_iron", 100.0);
        gScenarioInput = false;
        return true;
    });
}
