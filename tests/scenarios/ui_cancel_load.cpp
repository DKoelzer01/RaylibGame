// ui/cancel-load (#2249): a world load and a server join can be cancelled from their waiting screens, and the game is fine
// after. The user asked for it in the 2026-11-28 playtest: a slow load or a join to a server that didn't answer could only
// be waited out. The loading screen and the join's screen have a Cancel button (and Esc) that opens "Stop loading?" /
// "Stop joining?"; Enter or "Yes, stop" goes back to the menu, Esc or "Keep waiting" goes on waiting.
//
// Here: the save loads again with the dialog's answers queued (Cancel, Keep waiting, Esc, Enter): back at the main menu,
// the world unloaded and the save not written. Then a join to a port where nothing listens is cancelled (a build without
// GameNetworkingSockets has no join: noted), and a second load of the save opens the world.
#include "scenario.h"
#include "loadcancel.h"
#include "menus.h"
#include "net.h"
#include "world.h"
#include <filesystem>
#include <string>

namespace {
struct State {
    std::string save;
    std::filesystem::file_time_type saved{};
    int opened0 = 0, confirmed0 = 0;
    bool joinTried = false;
} S;
int Opened() { int o = 0, c = 0; LoadCancel_Counts(o, c); return o; }
int Confirmed() { int o = 0, c = 0; LoadCancel_Counts(o, c); return c; }
}

SCENARIO("ui/cancel-load") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.lod = 1.5;
    s.realTime = true; // the loading screen's minimum (0.5 s) and the join's connect wait are wall time
    s.needsWorld = false; // the middle steps run at the main menu
    s.timeout = 150.0;
    // What the player sees, as screenshots in the run's folder: the loading screen with its Cancel button (before the
    // click), then the dialog. This hook runs before the frame draws, so the screen holds an earlier frame: each shot
    // waits until a few frames have drawn what it shows.
    s.loading = [] {
        static int openFrames = 0;
        static bool buttonShot = false, dialogShot = false;
        auto grab = [](const char* name) {
            const std::string path = Scenario_RunDir() + "/" + name;
            Image im = LoadImageFromScreen();
            ExportImage(im, path.c_str());
            UnloadImage(im);
            printf("scenario: screenshot: %s\n", path.c_str());
        };
        openFrames = LoadCancel_DialogOpen() ? openFrames + 1 : 0;
        if (!buttonShot && !LoadCancel_DialogOpen() && LoadCancel_FramesShown() >= 4) { buttonShot = true; grab("cancel-button.png"); }
        if (!dialogShot && openFrames >= 4) { dialogShot = true; grab("cancel-dialog.png"); }
    };
    s.step("save, then load it again with the dialog's answers queued", 20.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (!c.body || !WorldIdle()) return false;
        c.check("the world saves", SaveWorld(c.world));
        S.save = WorldSavePath();
        std::error_code ec;
        S.saved = std::filesystem::last_write_time(S.save, ec);
        LoadCancel_Counts(S.opened0, S.confirmed0);
        // The first frames of a load restart its screen (the load's spawn): wait those out, then the player's clicks.
        // The dialog stays open 10 frames after Cancel (the loading hook's screenshot of it).
        for (int i = 0; i < 8; ++i) LoadCancel_Inject(LoadCancelInput::None);
        LoadCancel_Inject(LoadCancelInput::ClickCancel);
        for (int i = 0; i < 10; ++i) LoadCancel_Inject(LoadCancelInput::None);
        for (LoadCancelInput in : { LoadCancelInput::ClickKeep, LoadCancelInput::Esc, LoadCancelInput::Enter }) LoadCancel_Inject(in);
        gMenuRequest.action = MenuAction::LoadGame; gMenuRequest.path = S.save;
        return true;
    });
    s.step("back at the main menu: the world unloaded, nothing saved", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("the cancel to take the world down");
        if (c.body) return false;
        c.eq("the dialog opened twice (Cancel, then Esc)", Opened() - S.opened0, 2);
        c.eq("one cancel confirmed (Enter; Keep waiting kept the load)", Confirmed() - S.confirmed0, 1);
        std::error_code ec;
        c.check("the save was not written by the cancel", std::filesystem::last_write_time(S.save, ec) == S.saved);
        // A join to a port where nothing listens: its screen waits for an answer; cancel it there.
        if (Net_Available()) {
            LoadCancel_Inject(LoadCancelInput::ClickCancel); LoadCancel_Inject(LoadCancelInput::ClickYes);
            gMenuRequest = MenuResult{}; gMenuRequest.action = MenuAction::JoinGame; gMenuRequest.address = "127.0.0.1:27969"; gMenuRequest.name = "canceller";
            S.joinTried = true;
        } else c.note("SKIP the join's cancel: a build without GameNetworkingSockets has no join");
        return true;
    });
    s.step("the join was cancelled; load the save again", 30.0, [](ScenarioCtx& c) {
        if (S.joinTried) {
            c.waitingFor("the join's screen to be cancelled");
            if (Confirmed() - S.confirmed0 < 2) return false;
            c.check("back offline after the join's cancel", gNetRole == NetRole::Offline);
            c.lt("the join ended at the cancel, not its connect timeout (wall s)", c.wall, 5.0); // wall-clock: the join's connect timeout is wall time
            c.check("still no world (the join never made one)", c.body == nullptr);
        }
        gMenuRequest = MenuResult{}; gMenuRequest.action = MenuAction::LoadGame; gMenuRequest.path = S.save;
        return true;
    });
    s.step("the second load opens the world", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("the world, loaded and idle");
        if (!c.body || !c.field || !WorldIdle()) return false;
        c.check("the planet is back, with its terrain", c.body && c.field);
        return true;
    });
}
