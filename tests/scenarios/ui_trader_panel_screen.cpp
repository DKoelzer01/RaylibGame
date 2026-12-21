// trader/panel-screen: the trader talk panel (#3212) end to end on the scripted LLM: /trade opens it, one sent line
// settles into the display lines and the deal status ("sold/bought x2 for 240 copper"). Modelled on trader/talk-seam.
#include "scenario.h"
#include "traderpanel.h"
#include "commandline.h"
#include "ptllm.h"
#include <string>
#include <cstdlib>  // getenv, _putenv_s (Windows)
#ifdef _WIN32
// nothing: std::filesystem replaces <direct.h>/<windows.h>, which clash with raylib's headers
#else
#include <unistd.h>  // POSIX setenv/unsetenv
#endif

SCENARIO("trader/panel-screen") {
    s.tags = { "trader", "trader-llm" }; // trader-llm: the runner lane of the part-2 list (.github/workflows/selfhosted.yml)
    s.needsWorld = false;
    s.realTime = true;
    // static: the SCENARIO build function returns before the steps run, so shared state must outlive it.
    static int guard = 0;

    s.step("setup", 30.0, [&](ScenarioCtx& c) {
        const bool ok = PtLlm_WriteFile("trader_panel_scripted.txt", "offer warm\nTwo eggs for you.\nsell egg 2 120\n");
        c.check("scripted file written", ok);
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_TRADER_LLM", "1");
        _putenv_s("RAYLIBGAME_LLM_SCRIPTED_FILE", "trader_panel_scripted.txt");
        _putenv_s("RAYLIBGAME_LLM_DEV_BACKEND", "");
        _putenv_s("RAYLIBGAME_PLAYTEST_LLM_CMD", "");
#else
        setenv("RAYLIBGAME_TRADER_LLM", "1", 1);
        setenv("RAYLIBGAME_LLM_SCRIPTED_FILE", "trader_panel_scripted.txt", 1);
        unsetenv("RAYLIBGAME_LLM_DEV_BACKEND");
        unsetenv("RAYLIBGAME_PLAYTEST_LLM_CMD");
#endif
        return true;
    });

    s.step("open via /trade", 30.0, [&](ScenarioCtx& c) {
        CommandLine_Submit("/trade"); // (/trade opens the panel on the stock file's trader)
        c.check("panel open", TraderPanel_IsOpen());
        c.check("history empty on open", TraderPanel_TestLineCount() == 0);
        return true;
    });

    s.step("send a line", 30.0, [&](ScenarioCtx& c) {
        TraderPanel_TestSend("I'll take two eggs");
        c.check("player line shows", TraderPanel_TestLineCount() == 1);
        return true;
    });

    s.step("pump to settled", 60.0, [&](ScenarioCtx& c) {
        c.waitingForWall("scripted llm pump");
        TraderPanel_TestUpdate();
        if (++guard > 400) c.fail("talk never settled");
        return TraderPanel_TestLineCount() >= 2; // no partials: the settle shows as the 2nd line
    });
    s.step("deal checks", 30.0, [&](ScenarioCtx& c) {
        c.check("trader line landed", TraderPanel_TestLineCount() == 2);
        c.check("no partials", TraderPanel_TestStreaming() == "");
        // egg 120 copper, band 60..180, stock 32 (resources/data/trader_stock.txt): "sell egg 2 120" succeeds. The
        // panel passes copper/items as nullptr, so the status is the deal's own numbers (traderpanel.cpp:71).
        // The item name is missing from the status: a known gap, not fixed here.
        c.check("deal updated the status line", TraderPanel_TestStatus().find("x2 for 240 copper") != std::string::npos, TraderPanel_TestStatus());
        return true;
    });

    s.step("capture", 30.0, [&](ScenarioCtx& c) {
        c.grab("trader-panel"); // a no-op without RAYLIBGAME_SLIDE_SHOTS or rendering
        return true;
    });

    s.step("close and restore", 30.0, [&](ScenarioCtx& c) {
        TraderPanel_Close();
        c.check("panel closed", !TraderPanel_IsOpen());
        c.check("state reset", TraderPanel_TestLineCount() == 0 && TraderPanel_TestStatus().empty());
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_TRADER_LLM", "");
        _putenv_s("RAYLIBGAME_LLM_SCRIPTED_FILE", "");
#else
        unsetenv("RAYLIBGAME_TRADER_LLM");
        unsetenv("RAYLIBGAME_LLM_SCRIPTED_FILE");
#endif
        return true; // (the reset runs last: the panel's statics leak across tests)
    });
}
