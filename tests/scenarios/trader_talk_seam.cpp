// trader/talk-seam (#3104): the async talk seam. Partial-text growth (Trader_TalkSpeech via onPartial) is engine-backend
// only; the scripted and dev backends emit no partials, so this scenario only checks Trader_TalkSpeech is "" while waiting.
// Do not fake partials.
#include "scenario.h"
#include "trader.h"
#include "ptllm.h"
#include <string>
#include <map>
#include <cstdint>
#include <unistd.h>  // POSIX setenv/unsetenv

SCENARIO("trader/talk-seam") {
    s.tags = { "trader", "trader-llm" }; // trader-llm: the trader-LLM runner lane, added to the part-2 list of .github/workflows/selfhosted.yml (#3104); trader: area tag, in no runner list.
    s.needsWorld = false;
    s.realTime = true;

    // Values from the SellTrade unit test and its MakeRecord (src/space/trader.cpp:524-586).
    // static: the SCENARIO build function returns before the steps run, so shared state must outlive it.
    static TraderRecord rec;
    rec.name = "Otto";
    rec.stock = { { "egg", 120, 32 }, { "shears", 180, 4 } };
    static int64_t copper = 5000;
    static std::map<std::string, int64_t> items = { { "egg", 2 } };
    const static std::string F = "deflect flat\nNot today, friend.\n-\n"; // trader.cpp:195

    // t2/conv2 span steps 2-4 (setup -> pump -> failed checks); static so the pump step reaches them.
    static TraderTalk t2;
    static Trader_Conversation conv2;

    s.step("model off falls back at begin", 30.0, [&](ScenarioCtx& c) {
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_TRADER_LLM", "");
#else
        unsetenv("RAYLIBGAME_TRADER_LLM");
#endif
        TraderTalk t;
        Trader_TalkBegin(t, rec, "Hello", nullptr, &copper, &items);
        c.check("flag off -> Done", (int)t.state == (int)TraderTalkState::Done);
        c.check("flag off -> not busy", !Trader_TalkBusy(t));
        c.check("used fallback", t.reply.usedFallback);
        c.check("fallback text", t.reply.text == F);
        c.check("no trade", !t.trade.ok);
        c.check("trade refused", t.trade.reason == "trader refused");
        c.check("copper unchanged", copper == 5000);
        c.check("items unchanged", items["egg"] == 2);
        c.check("stock unchanged", rec.Find("egg")->stock == 32);
        return true;
    });

    s.step("scripted setup", 30.0, [&](ScenarioCtx& c) {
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
        c.check("scripted -> Waiting", (int)t2.state == (int)TraderTalkState::Waiting);
        c.check("scripted -> busy", Trader_TalkBusy(t2));
        c.check("scripted -> no speech yet", Trader_TalkSpeech(t2) == "");
        c.check("deadline set", t2.deadlineSec > 0.0);
        return true;
    });

    s.step("pump to settled", 30.0, [&](ScenarioCtx& c) {
        static int guard = 0;
        c.waitingForWall("scripted llm pump");
        Trader_TalkPump(t2);
        if (++guard > 200) c.fail("talk never settled");
        return !Trader_TalkBusy(t2);
    });

    s.step("failed checks", 30.0, [&](ScenarioCtx& c) {
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_TRADER_LLM", "");
        _putenv_s("RAYLIBGAME_LLM_SCRIPTED_FILE", "");
#else
        unsetenv("RAYLIBGAME_TRADER_LLM");
        unsetenv("RAYLIBGAME_LLM_SCRIPTED_FILE");
#endif
        // (#3087) "just one line" is no talk reply: the talk ends Done with code's neutral line.
        c.check("scripted -> Done", (int)t2.state == (int)TraderTalkState::Done);
        c.check("failed -> not busy", !Trader_TalkBusy(t2));
        c.check("failed neutral line", t2.reply.text == "chat flat\nHm. Ask me about my goods, friend.\n-\n", t2.reply.text);
        c.check("failed has reason", !t2.reply.reason.empty());
        c.check("failed no trade", !t2.trade.ok);
        c.check("failed copper unchanged", copper == 5000);
        c.check("failed items unchanged", items["egg"] == 2);
        c.check("failed stock unchanged", rec.Find("egg")->stock == 32);
        c.check("failed no history", conv2.history.empty());
        c.check("failed round 0", conv2.round == 0);
        return true;
    });

    s.step("cancel resets to idle", 30.0, [&](ScenarioCtx& c) {
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_TRADER_LLM", "1");
        _putenv_s("RAYLIBGAME_LLM_SCRIPTED_FILE", "trader_talk_scripted.txt");
#else
        setenv("RAYLIBGAME_TRADER_LLM", "1", 1);
        setenv("RAYLIBGAME_LLM_SCRIPTED_FILE", "trader_talk_scripted.txt", 1);
#endif
        TraderTalk t3;
        Trader_TalkBegin(t3, rec, "Hello", nullptr, &copper, &items);
        c.check("cancel: busy before", Trader_TalkBusy(t3));
        Trader_TalkCancel(t3);
        c.check("cancel: not busy", !Trader_TalkBusy(t3));
        c.check("cancel: idle", (int)t3.state == (int)TraderTalkState::Idle);
        c.check("cancel: id 0", t3.id == 0u);
        Trader_TalkPump(t3);
        c.check("pump on idle stays idle", (int)t3.state == (int)TraderTalkState::Idle);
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

SCENARIO("trader/talk-dev-fixture") {
    s.tags = { "trader", "local" }; // PC-only, like llm/api-fake: the runner skips it.
    s.needsWorld = false;
    s.realTime = true;

    // Values from the SellTrade unit test (src/space/trader.cpp:524-586).
    // static: the SCENARIO build function returns before the steps run, so shared state must outlive it.
    static TraderRecord rec;
    rec.name = "Otto";
    rec.stock = { { "egg", 120, 32 }, { "shears", 180, 4 } };
    static int64_t copper = 5000;
    static std::map<std::string, int64_t> items = { { "egg", 2 } };

    static TraderTalk t;
    static Trader_Conversation conv;

    s.step("dev backend settles the trade", 60.0, [&](ScenarioCtx& c) {
        static int phase = 0;

        if (phase == 0) {
            // Step 1-2: write fixture, set env.
            PtLlm_WriteFile("trader_talk_dev_fixture.json", "{\"content\":\"warm\\nTwo eggs for you.\\n\"}");
#ifdef _WIN32
            _putenv_s("RAYLIBGAME_TRADER_LLM", "1");
            _putenv_s("RAYLIBGAME_LLM_DEV_BACKEND", "http://127.0.0.1:1/v1/chat/completions");
            _putenv_s("RAYLIBGAME_PLAYTEST_LLM_CMD", "type \"trader_talk_dev_fixture.json\"");
            _putenv_s("RAYLIBGAME_LLM_SCRIPTED_FILE", "");
#else
            setenv("RAYLIBGAME_TRADER_LLM", "1", 1);
            setenv("RAYLIBGAME_LLM_DEV_BACKEND", "http://127.0.0.1:1/v1/chat/completions", 1);
            setenv("RAYLIBGAME_PLAYTEST_LLM_CMD", "cat \"trader_talk_dev_fixture.json\"", 1);
            unsetenv("RAYLIBGAME_LLM_SCRIPTED_FILE");
#endif
            // Step 3: begin the talk, verify it started.
            Trader_TalkSetDeadlineForTests(60.0); // slow frames outlive 4.0 s; step limit 60 s
            Trader_TalkBegin(t, rec, "I'll take two eggs at 1 silver 50 copper each", &conv, &copper, &items);
            c.check("dev backend -> Waiting", (int)t.state == (int)TraderTalkState::Waiting);
            c.check("dev backend -> busy", Trader_TalkBusy(t));
            phase = 1;
            return false;
        }

        // Step 4: pump until settled.
        static int guard = 0;
        c.waitingForWall("dev backend reply");
        Trader_TalkPump(t);
        if (++guard > 500) c.fail("dev backend never settled");
        if (Trader_TalkBusy(t)) return false;

        // Step 5: settled — clean up env and verify trade results.
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_TRADER_LLM", "");
        _putenv_s("RAYLIBGAME_LLM_DEV_BACKEND", "");
        _putenv_s("RAYLIBGAME_PLAYTEST_LLM_CMD", "");
#else
        unsetenv("RAYLIBGAME_TRADER_LLM");
        unsetenv("RAYLIBGAME_LLM_DEV_BACKEND");
        unsetenv("RAYLIBGAME_PLAYTEST_LLM_CMD");
#endif
        c.check("dev backend -> Done", (int)t.state == (int)TraderTalkState::Done);
        c.check("dev backend -> not fallback", !t.reply.usedFallback);
        c.check("dev backend -> no reason", t.reply.reason.empty());
        c.check("dev backend -> trade ok", t.trade.ok, t.trade.reason);
        c.check("dev backend -> copper 4700", copper == 4700); // neutral rule price 150
        c.check("dev backend -> egg 4", items["egg"] == 4);
        c.check("dev backend -> egg stock 30", rec.Find("egg")->stock == 30);
        c.check("dev backend -> history 1", conv.history.size() == 1u);
        c.check("dev backend -> round 1", conv.round == 1);
        return true;
    });
}
