// ui/rec-stop-indicator (#1626, the user: the REC indicator kept flashing after stopping a recording): regression check.
// After a recording is stopped, the recorder must refuse frames at once (Recorder_WantsFrame false on both passes), so
// nothing reads or draws the REC box any more. Headless runs cannot press F10 (rcore_headless clears the key queue), so
// the recording is driven through the command-line path: --record starts it, --frames 6 ends it (End() runs on the 6th
// frame), --record-continue keeps the main loop alive until the steps finish (main.cpp:3390 breaks on Recorder_Finished).
// State is asserted, not pixels: a headless scenario cannot see the indicator.
#include "recorder.h"
#include "scenario.h"

SCENARIO("ui/rec-stop-indicator") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--record", "rec-stop-indicator", "--frames", "6", "--record-continue" };
    s.step("the recording starts", 60.0, [](ScenarioCtx& c) {
        if (Recorder_Active()) return true;
        c.waitingFor("the recorder to start (--record)");
        return false;
    });
    s.step("after the stop the recorder refuses frames at once", 120.0, [](ScenarioCtx& c) {
        if (!Recorder_Active()) { // the 6th frame's End() ran: the recording is stopped
            c.check("stopped: the HUD pass is refused", !Recorder_WantsFrame(true));
            c.check("stopped: the non-HUD pass is refused", !Recorder_WantsFrame(false));
            return true;
        }
        c.waitingFor("the 6th frame to finish (End() at --frames 6)");
        return false;
    });
}