// ui/tab-loading (#2369): the game window's keys do nothing behind a loading screen. The 2026-11-29 playtest opened the
// inventory with Tab while a world loaded: the window keys (Tab, E, C, K) and the map (M) were gated on being in the world,
// not on the loading screen being down. Here the player is put down 300 m off (a spawn: the loading screen comes up) and
// every frame of that screen presses Inventory and Map through the real key handling (gFakePressed): neither opens. Once
// the screen is down, one press of Inventory opens the game window.
#include "scenario.h"
#include "gameui.h"
#include "navigation.h"
#include "player.h"
#include "playerinput.h"
#include "playersession.h"
#include "world.h"
#include <raymath.h>

namespace {
struct State {
    bool armed = false;
    int loadingFrames = 0; // loading-screen frames that pressed the keys
    int openedWhileLoading = 0; // of them, frames that found the inventory or the map open
} S;
constexpr uint64_t Bit(Act a) { return 1ull << (int)a; }
}

SCENARIO("ui/tab-loading") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 90.0;
    s.loading = [] {
        if (!S.armed) return;
        if (GameUI_InventoryOpen() || Nav_MapOpen()) ++S.openedWhileLoading; // a press on an earlier loading frame got through
        ++S.loadingFrames;
        gFakePressed |= Bit(Act::Inventory) | Bit(Act::Map); // seen by this frame's key handling, which runs after this hook
    };
    s.step("settle", 30.0, [](ScenarioCtx& c) { c.waitingFor("2 s of play and an idle world"); return c.T >= 2.0 && WorldIdle(); });
    s.step("put the player down 300 m off: a loading screen", 2.0, [](ScenarioCtx& c) {
        c.check("the game window starts closed", !GameUI_InventoryOpen() && !Nav_MapOpen());
        const Vector3 home = c.field->findSpawnDir(c.body->seed);
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 }));
        const Vector3 at = Vector3Normalize(Vector3Add(home, Vector3Scale(side, 300.0f / c.field->radius)));
        const Vector3 feet = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 1.0f);
        Player& p = LocalSession().player;
        p.flyMode = false;
        gScenarioInput = true; // the window keys take scripted presses as the player's
        S.armed = true;
        p.placeAt(c.world, *c.body, c.body->toWorld(feet));
        return true;
    });
    // Steps don't run while a loading screen is up: the first frame here comes when it has closed.
    s.step("nothing opened behind the loading screen; then Inventory once", 2.0, [](ScenarioCtx& c) {
        S.armed = false;
        c.gt("loading-screen frames that pressed Inventory and Map", S.loadingFrames, 0);
        c.eq("loading-screen frames with the inventory or the map open", S.openedWhileLoading, 0);
        c.check("the game window and the map are closed after the load", !GameUI_InventoryOpen() && !Nav_MapOpen());
        gFakePressed |= Bit(Act::Inventory);
        return true;
    });
    s.step("in the world, Inventory opens the game window", 2.0, [](ScenarioCtx& c) {
        c.check("the game window opened", GameUI_InventoryOpen());
        if (GameUI_InventoryOpen()) GameUI_ToggleInventory();
        gScenarioInput = false;
        return true;
    });
}
