// trader/panel-screen: the trader talk panel (#3212) end to end on the dev-backend LLM (a fixture reply): /trade opens it, one sent line
// settles into the display lines and the deal status, and the goods, the wallet and the purse move (#5643). Modelled on
// trader/talk-seam.
#include "scenario.h"
#include "traderpanel.h"
#include "commandline.h"
#include "inventory.h"
#include "survival.h"
#include "trader_purse.h"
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
        // The scripted file backend answers one line per call, which can never be a valid 3-line trade reply (it
        // would settle as the fallback, "the trader is busy"). So the dev-backend command replays a fixture instead.
        const bool ok = PtLlm_WriteFile("trader_panel_fixture.json",
            "{\"choices\":[{\"index\":0,\"message\":{\"role\":\"assistant\",\"content\":"
            "\"warm\\nTwo eggs for two silver.|Fresh this morning.\\n\"},\"finish_reason\":\"stop\"}]}");
        c.check("fixture written", ok);
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_TRADER_LLM", "1");
        _putenv_s("RAYLIBGAME_LLM_SCRIPTED_FILE", "");
        _putenv_s("RAYLIBGAME_LLM_DEV_BACKEND", "http://127.0.0.1:1/v1/chat/completions");
        _putenv_s("RAYLIBGAME_PLAYTEST_LLM_CMD", "type \"trader_panel_fixture.json\"");
#else
        setenv("RAYLIBGAME_TRADER_LLM", "1", 1);
        unsetenv("RAYLIBGAME_LLM_SCRIPTED_FILE");
        setenv("RAYLIBGAME_LLM_DEV_BACKEND", "http://127.0.0.1:1/v1/chat/completions", 1);
        setenv("RAYLIBGAME_PLAYTEST_LLM_CMD", "cat \"trader_panel_fixture.json\"", 1);
#endif
        return true;
    });

    s.step("open via /trade", 30.0, [&](ScenarioCtx& c) {
        inventory.remove("egg", inventory.count("egg"));
        survival.copper = 1000;
        TradePurse_Reset();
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
        c.waitingForWall("llm pump");
        TraderPanel_TestUpdate();
        if (++guard > 20000) c.fail("talk never settled");
        return TraderPanel_TestLineCount() >= 2; // no partials: the settle shows as the 2nd line
    });
    s.step("deal checks", 30.0, [&](ScenarioCtx& c) {
        c.check("trader line landed", TraderPanel_TestLineCount() == 2);
        c.check("no partials", TraderPanel_TestStreaming() == "");
        // egg 120 copper, stock 32 (resources/data/trader_stock.txt): a neutral player pays 150 a piece. (#3087) Code read
        // the offer from the player's line; the model's money clause is dropped and code writes the price.
        // (#5643) an offer moves nothing until the player agrees
        c.check("the offer waits", TraderPanel_TestStatus() == "not agreed yet: Buy 2 eggs for 3 silver?", TraderPanel_TestStatus());
        c.check("nothing moved yet", inventory.count("egg") == 0 && survival.copper == 1000, std::to_string(survival.copper));
        TraderPanel_Agree();
        c.check("sold at the rule price", TraderPanel_TestStatus() == "sold 2 eggs for 3 silver (1 silver 50 copper each)", TraderPanel_TestStatus());
        c.check("the eggs arrived", inventory.count("egg") == 2, std::to_string(inventory.count("egg")));
        c.check("the copper left the wallet", survival.copper == 700, std::to_string(survival.copper));
        return true;
    });

    s.step("a line with its price settles", 60.0, [&](ScenarioCtx& c) {
        if (TraderPanel_TestLineCount() == 4) TraderPanel_TestSend("I'll take one egg at 1 silver 50 copper each");
        c.waitingForWall("llm pump");
        TraderPanel_TestUpdate();
        if (++guard > 40000) c.fail("talk never settled");
        if (TraderPanel_TestLineCount() < 7) return false;
        c.check("accepted and settled", TraderPanel_TestStatus() == "sold 1 egg for 1 silver 50 copper (1 silver 50 copper each)", TraderPanel_TestStatus());
        c.check("the egg arrived", inventory.count("egg") == 3, std::to_string(inventory.count("egg")));
        c.check("the copper left", survival.copper == 550, std::to_string(survival.copper));
        return true;
    });

    s.step("chat moves nothing", 60.0, [&](ScenarioCtx& c) {
        if (TraderPanel_TestLineCount() == 7) TraderPanel_TestSend("cold dawn, eh");
        c.waitingForWall("llm pump");
        TraderPanel_TestUpdate();
        if (++guard > 60000) c.fail("talk never settled");
        if (TraderPanel_TestLineCount() < 9) return false;
        c.check("no status for talk", TraderPanel_TestStatus().empty(), TraderPanel_TestStatus());
        c.check("nothing moved", inventory.count("egg") == 3 && survival.copper == 550);
        return true;
    });

    s.step("two goods, no intent: buttons appear", 60.0, [&](ScenarioCtx& c) {
        if (TraderPanel_TestLineCount() == 9) TraderPanel_TestSend("eggs and bread");
        c.waitingForWall("llm pump");
        TraderPanel_TestUpdate();
        if (++guard > 60000) c.fail("talk never settled");
        if (TraderPanel_TestLineCount() < 11) return false;
        c.check("no status for talk", TraderPanel_TestStatus().empty(), TraderPanel_TestStatus());
        c.check("nothing moved", inventory.count("egg") == 3 && survival.copper == 550);
        return true;
    });

    s.step("capture", 30.0, [&](ScenarioCtx& c) {
        // TraderPanel_Draw measures its footer and applies it on the next frame, so let 5 frames be
        // drawn after the last talk settled before grabbing: return false (Scenario_Frame runs once
        // per main-loop iteration, before TraderPanel_Draw) until the counter passes 5.
        static int drawn = 0;
        if (++drawn <= 5) {
            c.waitingForWall("panel layout");
            return false;
        }
        c.grab("trader-panel"); // a no-op without RAYLIBGAME_SLIDE_SHOTS or rendering
        drawn = 0; // reset for a second run in this process: it must wait 5 frames again
        return true;
    });

    s.step("close and restore", 30.0, [&](ScenarioCtx& c) {
        TraderPanel_Close();
        inventory.remove("egg", inventory.count("egg"));
        survival.copper = 0;
        TradePurse_Reset();
        c.check("panel closed", !TraderPanel_IsOpen());
        c.check("state reset", TraderPanel_TestLineCount() == 0 && TraderPanel_TestStatus().empty());
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_TRADER_LLM", "");
        _putenv_s("RAYLIBGAME_LLM_DEV_BACKEND", "");
        _putenv_s("RAYLIBGAME_PLAYTEST_LLM_CMD", "");
#else
        unsetenv("RAYLIBGAME_TRADER_LLM");
        unsetenv("RAYLIBGAME_LLM_DEV_BACKEND");
        unsetenv("RAYLIBGAME_PLAYTEST_LLM_CMD");
#endif
        return true; // (the reset runs last: the panel's statics leak across tests)
    });
}
