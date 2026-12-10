// ui/trace-log (#2245): with --log-level trace, log.txt says what the game is doing. The user set the trace level on the
// laptop to see why the title screen froze (#2238) and the log showed nothing more: nothing logged at trace or debug in
// the menus or the shader loading, and raylib's own lines were held at warnings. Here the game runs at trace and the log
// must carry raylib's lines, the shader loads, a once-a-second frame line and the menu's text-field keys, and none of
// that at the info level.
#include "scenario.h"
#include "menus.h"
#include "utils/logger.h"
#include <string>
#include <vector>

namespace {
MenuTextKeys SelectAll() { MenuTextKeys k; k.selectAll = true; return k; }
MenuTextKeys Back() { MenuTextKeys k; k.backspace = true; return k; }
MenuTextKeys Paste(const std::string& clip) { MenuTextKeys k; k.paste = true; k.clipboard = clip; return k; }
}

SCENARIO("ui/trace-log") {
    s.tags = { "world", "ui" };
    s.world = ScenarioWorld::Sandbox;
    s.lod = 1.5;
    s.args = { "--log-level", "trace" };
    s.realTime = true; // (#2273) the Frame line is once a second of wall time; headless, 10 s of sim passed in 0.7 s
    s.step("the startup lines: raylib's and the shader loads", 5.0, [](ScenarioCtx& c) {
        c.eq("the level is trace", (int)Log_Level(), (int)LogLevel::Trace);
        c.check("raylib's own lines (GL, window) are in the log", Log_LinesIn("raylib") > 0, std::to_string(Log_LinesIn("raylib")) + " lines");
        const int shaders = Log_LinesIn("Shader") + Log_LinesIn("Compute");
        c.check("each shader load has a line", shaders > 0, std::to_string(shaders) + " lines");
        return true;
    });
    s.step("a frame line once a second", 10.0, [](ScenarioCtx& c) {
        if (Log_LinesIn("Frame") < 2) { c.waitingFor("two Frame lines"); return false; }
        c.check("two Frame lines within the deadline", true, std::to_string(Log_LinesIn("Frame")) + " lines");
        return true;
    });
    s.step("the text field's keys, and nothing at info", 5.0, [](ScenarioCtx& c) {
        const int before = Log_LinesIn("Menu");
        Menu_TestJoinAddress("192.168.1.20:27950", { SelectAll(), Back(), Paste("10.0.0.7:27950") });
        c.eq("a Menu line for each key frame", Log_LinesIn("Menu") - before, 3);
        Log_SetLevel(LogLevel::Info);
        const int atInfo = Log_LinesIn("Menu");
        Menu_TestJoinAddress("192.168.1.20:27950", { SelectAll(), Back() });
        c.eq("no Menu lines at info", Log_LinesIn("Menu") - atInfo, 0);
        Log_SetLevel(LogLevel::Trace);
        return true;
    });
}
