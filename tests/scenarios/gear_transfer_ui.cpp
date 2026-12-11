// gear/transfer-ui (#3354): the Crafting tab's Gear bench Transfer line: pick a Rare source, then a plain target of the same or a higher tier.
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
Plot* gXferPlot = nullptr;
int gXferIdx = -1;
bool gPickDone = false;
bool gTransferDone = false;

void PlaceXferAnvil(ScenarioCtx& c, float metresEast) {
    Player::NetState feet;
    if (!player.netState(c.world, feet)) {
        c.fail("the player has no body");
        return;
    }
    const Vector3 me = feet.local.toFloat();
    const Vector3 e = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, Vector3Normalize(me)));
    const Vector3 g = Vector3Add(me, Vector3Scale(e, metresEast));
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    gXferPlot = c.body->plots->plotFor(g, 0.0f, true);
    gXferIdx = gXferPlot->place(Part{ PartType::Anvil, { 0, 0, 0 }, 0, 0 });
    c.check("anvil placed", gXferIdx >= 0);
}
}

SCENARIO("gear/transfer-ui") {
    s.tags = { "gear", "visual" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 60.0;
    s.args = { "--day", "--record-hud", "1" };

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("stage", 10.0, [](ScenarioCtx& c) {
        PlaceXferAnvil(c, 2.5f);
        inventory.clear();
        const std::string src = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 2, 7); // the Rare source
        const std::string target = Composed_MakeData("iron"); // a plain copy one tier above: it may take the affixes
        const std::string lowTarget = Composed_MakeData("bronze"); // a plain copy of the same tier: it may take them too (user 2026-12-10)
        inventory.addInstance("weapon_sword", src);
        inventory.addInstance("weapon_sword", target);
        inventory.addInstance("weapon_sword", lowTarget);
        inventory.add("shard_rare", 5);
        gPickDone = false;
        gTransferDone = false;
        return true;
    });
    s.step("open", 10.0, [](ScenarioCtx& c) {
        static bool opened = false;
        if (!opened) { opened = true; GameUI_ShowScreen(GameScreen::Crafting); }
        if (c.t < 0.5) return false;
        c.check("the window is open", GameUI_InventoryOpen());
        c.between("the anvil is within the bench range", GearBenchPlay_AnvilDistance(c.world), 0.0, kGearBenchRange);
        if (c.t < 2.0) return false;
        c.keepCapture("Crafting tab: the Rare sword offers a Transfer line (3 Rare shards) (#3354)");
        return true;
    });
    s.step("pick", 10.0, [](ScenarioCtx& c) {
        if (!gPickDone) {
            gPickDone = true;
            const std::string src = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 2, 7); // the same Rare copy again
            GearBenchPlay_SelectTransferSource("weapon_sword", src);
        }
        if (c.t < 1.5) return false;
        c.keepCapture("source picked: both plain swords offer Transfer here, the iron one and the bronze one (same tier) (#3354)");
        return true;
    });
    s.step("transfer", 10.0, [](ScenarioCtx& c) {
        if (!gTransferDone) {
            gTransferDone = true;
            const std::string src = Gear_RollForTest("weapon_sword", Composed_MakeData("bronze"), 2, 7); // the same Rare copy again
            GearBenchPlay_Do(c.world, 5, "weapon_sword", src, "", "weapon_sword", Composed_MakeData("iron")); // the plain iron copy, one tier above
            c.check("3 Rare shards spent", inventory.count("shard_rare") == 2);
            c.check("the source copy is gone", inventory.findInstance("weapon_sword", src) == -1);
            bool rareWithAffixes = false;
            for (const InvSlot& slot : inventory.grid()) {
                if (!slot.empty() && Gear_RarityOf(slot.data) == 2) { rareWithAffixes = !Gear_AffixesOf(slot.data).empty(); break; }
            }
            c.check("the iron sword is Rare with affixes", rareWithAffixes);
        }
        if (c.t < 1.0) return false;
        c.keepCapture("after the transfer: the iron sword carries the Rare affixes, the bronze sword is used up (#3354)");
        return true;
    });
    s.step("cleanup", 10.0, [](ScenarioCtx& c) {
        if (GameUI_InventoryOpen()) GameUI_ToggleInventory();
        inventory.clear();
        if (gXferPlot) gXferPlot->remove(gXferIdx);
        return true;
    });
}
