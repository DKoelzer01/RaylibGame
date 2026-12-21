// gear/socket-ui (#3354): the Crafting tab's Gear bench Socket line on a plain iron sword. An anvil 2.5 m east of the
// player's feet puts the distance inside the range, so the section shows the Socket line. Socketing the sword adds one
// socket at the Common cap (it costs 2 Uncommon shards); a second click is refused and greyed.
#include "scenario.h"
#include "composed.h"
#include "gameui.h"
#include "gear.h"
#include "gearbenchplay.h"
#include "inventory.h"
#include "itemdata.h"
#include "plots.h"
#include "player.h"
#include "world.h"
#include <raymath.h>
#include <memory>
#include <string>

namespace {
Plot* gPlot = nullptr;
int gIdx = -1;
int gCell = -1;

void PlaceAnvil(ScenarioCtx& c, float metresEast) {
    Player::NetState feet;
    if (!player.netState(c.world, feet)) {
        c.fail("the player has no body");
        return;
    }
    const Vector3 me = feet.local.toFloat();
    const Vector3 e = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, Vector3Normalize(me)));
    const Vector3 g = Vector3Add(me, Vector3Scale(e, metresEast));
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    gPlot = c.body->plots->plotFor(g, 0.0f, true);
    gIdx = gPlot->place(Part{ PartType::Anvil, { 0, 0, 0 }, 0, 0 });
    c.check("anvil placed", gIdx >= 0);
}
}

SCENARIO("gear/socket-ui") {
    s.tags = { "gear", "visual" }; // (visual: local-only, for the capture)
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.args = { "--day", "--record-hud", "1" }; // (the recorder grabs after the UI: the Crafting tab is what this scenario shows)

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("stage", 10.0, [](ScenarioCtx& c) {
        PlaceAnvil(c, 2.5f);
        inventory.clear();
        gCell = inventory.addInstance("weapon_sword", Composed_MakeData("iron"));
        inventory.add("shard_uncommon", 4);
        return true;
    });
    s.step("open", 10.0, [](ScenarioCtx& c) {
        static bool opened = false;
        if (!opened) { opened = true; GameUI_ShowScreen(GameScreen::Crafting); }
        if (c.t < 0.5) return false; // the anvil's distance settles once the player has stood still
        c.check("the window is open", GameUI_InventoryOpen());
        c.between("the anvil is within the bench range", GearBenchPlay_AnvilDistance(c.world), 0.0, kGearBenchRange);
        if (c.t < 2.0) return false;
        c.keepCapture("Crafting tab: Gear bench section with the Socket line on the plain iron sword (#3354)");
        return true;
    });
    s.step("socket click", 10.0, [](ScenarioCtx& c) {
        GearBenchPlay_Do(c.world, 6, "weapon_sword", inventory.grid()[gCell].data, "");
        if (c.t < 1.0) return false;
        c.keepCapture("after one socket: the Socket line is greyed at the Common cap (#3354)");
        c.check("one socket added at the bench", ItemData::GetInt(inventory.grid()[gCell].data, "k", 0) == 1);
        c.check("2 Uncommon shards spent", inventory.count("shard_uncommon") == 2);
        return true;
    });
    s.step("second click refused", 10.0, [](ScenarioCtx& c) {
        GearBenchPlay_Do(c.world, 6, "weapon_sword", inventory.grid()[gCell].data, "");
        c.check("still one socket and 2 shards", ItemData::GetInt(inventory.grid()[gCell].data, "k", 0) == 1 &&
            inventory.count("shard_uncommon") == 2);
        return true;
    });
    s.step("cleanup", 10.0, [](ScenarioCtx& c) {
        if (GameUI_InventoryOpen()) GameUI_ToggleInventory();
        inventory.clear();
        if (gPlot) gPlot->remove(gIdx);
        return true;
    });
}
