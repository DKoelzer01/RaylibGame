// trader/talk-seam: the async Trader_TalkBegin/Pump/Cancel seam (#3104) under the scripted LLM backend.
// Partial-text growth (Trader_TalkSpeech via onPartial) is engine-backend only; the scripted and dev backends
// emit no partials, so the scenario only checks Trader_TalkSpeech is "" while waiting. Do not fake partials.
#include "scenario.h"
#include "trader.h"
#include "ptllm.h"
#include <string>
#include <map>
#include <cstdint>
#ifndef _WIN32
#include <unistd.h>
#endif

SCENARIO("trader/talk-seam") {
    s.tags = { "trader" };
    s.needsWorld = false;
    s.realTime = true;

    static TraderRecord rec = [] {
        TraderRecord r;
        r.name = "Otto";
        r.stock = { {"egg", 120, 32}, {"shears", 180, 4} };
        return r;
    }();
    static int64_t copper = 5000;
    static std::map<std::string, int64_t> items = { {"egg", 2} };
    static const std::string F = "deflect flat\nNot today, friend.\n-\n";

    s.step("model off falls back at begin", 30.0, [](ScenarioCtx& c) {
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_TRADER_LLM", "");
#else
        unsetenv("RAYLIBGAME_TRADER_LLM");
#endif
        static TraderTalk t;
        Trader_TalkBegin(t, rec, "Hello", nullptr, &copper, &items);
        c.check("state done", (int)t.state == (int)TraderTalkState::Done);
        c.check("not busy", !Trader_TalkBusy(t));
        c.check("used fallback", t.reply.usedFallback);
        c.check("fallback text", t.reply.text == F);
        c.check("trade not ok", !t.trade.ok);
        c.check("trade reason", t.trade.reason == "trader refused");
        c.check("copper unchanged", copper == 5000);
        c.check("items unchanged", items["egg"] == 2);
        c.check("stock unchanged", rec.Find("egg") && rec.Find("egg")->stock == 32);
        return true;
    });

    static TraderTalk t2;
    static Trader_Conversation conv2;
    s.step("scripted setup", 30.0, [](ScenarioCtx& c) {
        PtLlm_WriteFile("trader_talk_scripted.txt", "just one line\n");
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_TRADER_LLM", "1");
        _putenv_s("RAYLIBGAME_LLM_SCRIPTED_FILE", "trader_talk_scripted.txt");
        _putenv_s("RAYLIBGAME_LLM_DEV_BACKEND", "");
        _putenv_s("RAYLIBGAME_PLAYTEST_LLM_CMD", "");
#else
        setenv("RAYLIBGAME_TRADER_LLM", "1", 1);
        setenv("RAYLIBGAME_LLM_SCRIPTED_FILE", "trader_talk_scripted.txt", 1);
        unsetenv("RAYLIBGAME_LLM_DEV_BACKEND");
        unsetenv("RAYLIBGAME_PLAYTEST_LLM_CMD");
#endif
        Trader_TalkBegin(t2, rec, "Hello", &conv2, &copper, &items);
        c.check("state waiting", (int)t2.state == (int)TraderTalkState::Waiting);
        c.check("busy", Trader_TalkBusy(t2));
        c.check("speech empty", Trader_TalkSpeech(t2) == "");
        c.check("deadline positive", t2.deadlineSec > 0.0);
        return true;
    });

    s.step("pump to settled", 30.0, [](ScenarioCtx& c) {
        static int guard = 0;
        c.waitingForWall("scripted llm pump");
        Trader_TalkPump(t2);
        if (++guard > 200) { c.fail("talk never settled"); return true; }
        return !Trader_TalkBusy(t2);
    });

    s.step("failed checks", 30.0, [](ScenarioCtx& c) {
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_TRADER_LLM", "");
        _putenv_s("RAYLIBGAME_LLM_SCRIPTED_FILE", "");
#else
        unsetenv("RAYLIBGAME_TRADER_LLM");
        unsetenv("RAYLIBGAME_LLM_SCRIPTED_FILE");
#endif
        c.check("state failed", (int)t2.state == (int)TraderTalkState::Failed);
        c.check("not busy", !Trader_TalkBusy(t2));
        c.check("used fallback", t2.reply.usedFallback);
        c.check("fallback text", t2.reply.text == F);
        c.check("reason not empty", !t2.reply.reason.empty());
        c.check("trade not ok", !t2.trade.ok);
        c.check("trade reason", t2.trade.reason == "trader refused");
        c.check("copper unchanged", copper == 5000);
        c.check("items unchanged", items["egg"] == 2);
        c.check("stock unchanged", rec.Find("egg") && rec.Find("egg")->stock == 32);
        c.check("history empty", conv2.history.empty());
        c.check("round zero", conv2.round == 0);
        return true;
    });

    s.step("cancel resets to idle", 30.0, [](ScenarioCtx& c) {
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_TRADER_LLM", "1");
        _putenv_s("RAYLIBGAME_LLM_SCRIPTED_FILE", "trader_talk_scripted.txt");
#else
        setenv("RAYLIBGAME_TRADER_LLM", "1", 1);
        setenv("RAYLIBGAME_LLM_SCRIPTED_FILE", "trader_talk_scripted.txt", 1);
#endif
        static TraderTalk t3;
        Trader_TalkBegin(t3, rec, "Hello", nullptr, &copper, &items);
        c.check("busy after begin", Trader_TalkBusy(t3));
        Trader_TalkCancel(t3);
        c.check("not busy after cancel", !Trader_TalkBusy(t3));
        c.check("state idle", (int)t3.state == (int)TraderTalkState::Idle);
        c.check("id zero", t3.id == 0u);
        Trader_TalkPump(t3);
        c.check("state still idle", (int)t3.state == (int)TraderTalkState::Idle);
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_TRADER_LLM", "");
        _putenv_s("RAYLIBGAME_LLM_SCRIPTED_FILE", "");
#else
        unsetenv("RAYLIBGAME_TRADER_LLM");
        unsetenv("RAYLIBGAME_LLM_SCRIPTED_FILE");
#endif
        return true;
    });
}
