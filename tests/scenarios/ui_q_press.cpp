// ui/q-press: Q is both Deposit and DropItem in the game window. With the mouse over an item beside a chest, one press
// drops from that slot and nothing else; with no item under the mouse it deposits.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "gameui.h"
#include "hotbar.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "playersession.h"
#include "plots.h"
#include "terraintool.h"
#include "world.h"
#include <raymath.h>

namespace {
int stoneCell = -1, dirtCell = -1, frame0 = 0;
constexpr uint64_t Bit(Act a) { return 1ull << (int)a; }
int CellOf(const char* id) {
    for (int i = 0; i < Inventory::kGrid; ++i)
        if (inventory.grid()[i].id == id) return i;
    return -1;
}
// A real Q press is both actions at once.
void PressQ(ScenarioCtx& c) { gFakePressed |= Bit(Act::Deposit) | Bit(Act::DropItem); frame0 = c.frame; }
} // namespace

SCENARIO("ui/q-press") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.needsRender = true; // the game window reads the keys as it draws
    s.args = { "--day" };
    s.timeout = 90.0;

    s.step("a chest holding stone, stone and dirt carried", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        terrainTool.creative = false;
        buildTool.active = false;
        LocalSession().player.flyMode = false;
        const Vector3 dir = c.spawnDirLocal();
        const float ground = c.field->radius + c.field->elevation(dir);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(Vector3Scale(dir, ground + 0.05f), 0.0f, true);
        if (!c.check("chest placed", BuildTool_Place(*c.body, *plot, { PartType::Chest, { 0, 0, 0 }, 0 }, false))) return true;
        const int chest = plot->partAt({ 0, 0, 0 });
        Factory::Sync(c.world);
        Factory::WaitTicks(3);
        Factory::Insert(c.body->id, plot->id, chest, "stone", 1);
        Factory::WaitTicks(2);
        inventory.add("stone", 10);
        inventory.add("dirt", 10);
        stoneCell = CellOf("stone");
        dirtCell = CellOf("dirt");
        c.check("both are in the grid", stoneCell >= 0 && dirtCell >= 0);
        GameUI_ShowScreen(GameScreen::Inventory);
        GameUI_TestHover(dirtCell);
        frame0 = c.frame;
        return true;
    });

    s.step("Q over the dirt", 10.0, [](ScenarioCtx& c) {
        if (c.frame - frame0 < 5) return false;
        PressQ(c);
        return true;
    });

    s.step("it drops one dirt and deposits nothing", 10.0, [](ScenarioCtx& c) {
        if (c.frame - frame0 < 3) return false;
        c.eq("dirt left after one drop", inventory.count("dirt"), 9);
        c.eq("stone stays with the player", inventory.count("stone"), 10);
        GameUI_TestHover(-1);
        frame0 = c.frame;
        return true;
    });

    s.step("Q over no item", 10.0, [](ScenarioCtx& c) {
        if (c.frame - frame0 < 3) return false;
        PressQ(c);
        return true;
    });

    s.step("it deposits", 10.0, [](ScenarioCtx& c) {
        if (c.frame - frame0 < 3) return false;
        c.eq("stone went into the chest", inventory.count("stone"), 0);
        c.eq("no further dirt dropped", inventory.count("dirt"), 9);
        GameUI_ToggleInventory();
        return true;
    });
}
