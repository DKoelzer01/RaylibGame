// (#2279) The first erosion bake is cancellable: the bake screen's Cancel (the LoadCancel dialog) confirms, the run
// returns to the title screen with no world, and the abort flag is reset. Then a New Game on the shared seed (its
// bake cache exists) opens a world normally. Headless note: deweyserver never draws the bake screen (gWorldGenWait
// returns early with no window), so the cancel itself only happens in a window run.
#include "scenario.h"
#include "loadcancel.h"
#include "menus.h"
#include "world.h"
#include "erosion.h"
#include "newworld.h"
#include <string>

namespace {
struct State {
    int opened0 = 0, confirmed0 = 0;
    bool confirmSeen = false;
    double confirmAt = 0.0; // c.wall when the confirm was first seen
    bool secondQueued = false;
};
State S;
int Opened() { int o = 0, c = 0; LoadCancel_Counts(o, c); return o; }
int Confirmed() { int o = 0, c = 0; LoadCancel_Counts(o, c); return c; }
}

SCENARIO("ui/cancel-bake") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.realTime = true; // the bake and the second world's load are wall time
    s.needsWorld = false; // steps 2-3 run at the title screen, between worlds
    s.timeout = 240.0;

    s.step("in the sandbox world: queue the bake screen's cancel, request a cold New Game", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (!c.body || !WorldIdle()) return false;
        LoadCancel_Counts(S.opened0, S.confirmed0);
        for (int i = 0; i < 8; ++i) LoadCancel_Inject(LoadCancelInput::None);
        LoadCancel_Inject(LoadCancelInput::ClickCancel);
        for (int i = 0; i < 10; ++i) LoadCancel_Inject(LoadCancelInput::None);
        LoadCancel_Inject(LoadCancelInput::Enter);
        gMenuRequest = MenuResult{};
        gMenuRequest.action = MenuAction::NewGame;
        NewWorld_TestCreate(227901u); // a seed no cache matches: a cold bake
        return true;
    });

    s.step("the cancel: back at the title screen with no world", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("the bake to be cancelled");
        if (Confirmed() - S.confirmed0 < 1) return false;
        if (!S.confirmSeen) { S.confirmSeen = true; S.confirmAt = c.wall; return false; } // wall-clock: realTime run, the settle below is wall time
        if (c.wall - S.confirmAt < 2.0) return false; // wall-clock: let the title screen settle after the confirm (realTime run)
        c.check("the bake screen's dialog opened", Opened() - S.opened0 >= 1);
        c.eq("one cancel confirmed", Confirmed() - S.confirmed0, 1);
        c.check("the abort flag was reset for the next bake", !PlanetErosion_Aborted());
        c.check("the cancel left no world", c.body == nullptr, "world.objects.size() = " + std::to_string(c.world.objects.size()));
        if (!S.secondQueued) { // the next step's New Game: the shared seed, whose bake cache exists
            S.secondQueued = true;
            gMenuRequest = MenuResult{};
            gMenuRequest.action = MenuAction::NewGame;
            NewWorld_TestCreate(42u);
        }
        return true;
    });

    s.step("a second New Game on the cached seed opens a world", 90.0, [](ScenarioCtx& c) {
        c.waitingFor("the second world to stream in");
        if (!c.body || !c.field || !WorldIdle()) return false;
        c.check("the second new world opens", c.body != nullptr && c.field != nullptr);
        return true;
    });
}
