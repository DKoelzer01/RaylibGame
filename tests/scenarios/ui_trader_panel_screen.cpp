// trader/panel-screen: the trader talk panel (#3212) end to end on the dev-backend LLM (a fixture reply): /trade opens it, one sent line
// settles into the display lines and the deal status (the sell is refused: the panel has no wallet, #5503). Modelled on trader/talk-seam.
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
        // The scripted file backend answers one line per call, which can never be a valid 3-line trade reply (it
        // would settle as the fallback, "the trader is busy"). So the dev-backend command replays a fixture instead.
        const bool ok = PtLlm_WriteFile("trader_panel_fixture.json",
            "{\"choices\":[{\"index\":0,\"message\":{\"role\":\"assistant\",\"content\":"
            "\"offer warm\\nTwo eggs for two silver.\\nsell egg 2 100\\n\"},\"finish_reason\":\"stop\"}]}");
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
        // egg 120 copper, band 60..180, stock 32 (resources/data/trader_stock.txt): "sell egg 2 120" is a valid deal,
        // but the panel passes copper/items as nullptr, so it is refused and nothing moves (#5503).
        // The fixture's model price (100) disagrees with the rule price, so the shown trader line is the template
        // "For egg, one silver sixty-two each." (neutral opening price; trader_price.h; the capture shows it).
        c.check("sell refused without a wallet", TraderPanel_TestStatus() == "player copper unknown", TraderPanel_TestStatus());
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
