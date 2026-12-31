// ui/pickup-filter (#5637): the pickup rules pop-up of the game window. Stone is kept up to 200, dirt is left, and fibre
// is left while the tracked task asks for fibre: the pop-up shows fibre's rule, the list of all three and the hint.
// Esc closes the pop-up before the window.
#include "scenario.h"
#include "gameui.h"
#include "inventory.h"
#include "pickupui.h"
#include "survival.h"
#include "world.h"

SCENARIO("ui/pickup-filter") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.needsRender = true;
    s.step("settle, the rules set and the game window open", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        inventory.add("stone", 30);
        inventory.pickup.keep("stone", 200);
        inventory.pickup.leave("dirt");
        inventory.pickup.leave("fibre");
        QuestBook_ClearPins();
        c.check("tier 0's fibre task pinned", QuestBook_Pin(0, 1, true));
        c.check("the pinned task needs the fibre being left", !QuestBook_PinnedNeed("fibre", 0.0).empty());
        c.check("no pinned task needs dirt", QuestBook_PinnedNeed("dirt", 0.0).empty());
        GameUI_ShowScreen(GameScreen::Inventory);
        return true;
    });
    s.step("open fibre's rule", 6.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        PickupUI_Open("fibre");
        return true;
    });
    s.step("the pop-up is up; shot; Esc closes it and not the window", 6.0, [](ScenarioCtx& c) {
        if (c.t < 1.0) return false;
        c.check("the pop-up is open", PickupUI_IsOpen());
        c.shot("pickup-menu");
        c.keepCapture("the pickup rules pop-up (#5637)");
        c.check("Esc is taken by the pop-up", GameUI_ClosePopout());
        return true;
    });
    s.step("the window stays", 6.0, [](ScenarioCtx& c) {
        if (c.t < 0.3) return false;
        c.check("the pop-up closed", !PickupUI_IsOpen());
        c.check("the game window is still open", GameUI_InventoryOpen());
        QuestBook_ClearPins();
        inventory.pickup.clear();
        GameUI_ToggleInventory();
        return true;
    });
}
