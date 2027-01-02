// net/trader-panel: the trader talk panel end to end for a joined client (#5643): the dev-backend LLM fixture
// offers a deal, agreeing sends it to the host, which settles it against the player's copper and the trader's
// purse, and a second offer the player cannot pay is refused. Modelled on net/trade-host and trader/panel-screen.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "traderpanel.h"
#include "trader_purse.h"
#include "ptllm.h"
#include "world.h"
#include <cstdlib>  // getenv, _putenv_s (Windows)
#include <string>
#include <thread>
#include <chrono>
#ifdef _WIN32
// nothing: std::filesystem replaces <direct.h>/<windows.h>, which clash with raylib's headers
#else
#include <unistd.h>  // POSIX setenv/unsetenv
#endif

namespace {
// A frame at most every 1/60 s of wall time (as net/late-join-lag: a client polled thousands of times a second floods).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client, not a deadline
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
void TraderSwitch(bool on) {
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_TRADER_LLM", on ? "1" : "");
#else
    if (on) setenv("RAYLIBGAME_TRADER_LLM", "1", 1); else unsetenv("RAYLIBGAME_TRADER_LLM");
#endif
}
constexpr uint16_t kPort = 27974;
struct State {
    NetClient bob;
    double t0 = 0.0;
    bool skip = false;
    bool fundSent = false;
    double fundT0 = 0.0;
    bool rejoined = false; // the rejoin's disconnect+connect goes out once, not on every poll
    int guard = 0;
    NetRole savedRole = NetRole::Offline;
    NetClient* savedClient = nullptr;
    bool clientSet = false;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
int Have(const char* item) { return Host_ItemCount(S.bob.welcome.session, item); }
// TraderPanel's JoinedClient() (traderpanel.cpp:114) needs the globals pointing at bob: point them, and restore on close.
void PointAtBob() {
    if (!S.clientSet) { S.savedRole = gNetRole; S.savedClient = gNetClient; S.clientSet = true; }
    gNetRole = NetRole::Client; gNetClient = &S.bob;
}
void RestoreClient() {
    if (S.clientSet) { gNetRole = S.savedRole; gNetClient = S.savedClient; S.clientSet = false; }
}
void Holds(ScenarioCtx& c, const char* what, int eggs, int64_t copper, int64_t purse) {
    c.eq(TextFormat("%s: bob's eggs", what), Have("egg"), eggs);
    c.check(TextFormat("%s: bob has %lld copper", what, (long long)copper), S.bob.wallet.copper == copper, std::to_string(S.bob.wallet.copper));
    c.check(TextFormat("%s: the trader has %lld", what, (long long)purse), S.bob.wallet.traderPurse == purse, std::to_string(S.bob.wallet.traderPurse));
}
}

SCENARIO("net/trader-panel") {
    s.tags = { "multiplayer", "net", "trader-llm" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-trader-panel.sav", "--port", std::to_string(kPort) };
    s.timeout = 180.0;
    s.realTime = true;
    s.step("bob joins; the host gives him 5 eggs", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) {
            Scenario_NotListening(c);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            const std::string addr = TextFormat("127.0.0.1:%d", kPort);
            S.bob.wallets = 0;
            NetClient_Connect(S.bob, addr.c_str(), "bob");
            S.t0 = c.clock;
        }
        RealTime();
        if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob);
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (!Joined(S.bob) || S.bob.wallets <= 0) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined, or no wallet, after 30 s");
            return false;
        }
        TraderSwitch(true);
        TradePurse_Reset();
        // (a record left by an earlier run may hold eggs)
        if (Have("egg") > 0) Host_TestGive(S.bob.welcome.session, "egg", -Have("egg"));
        c.check("the host gives bob 5 eggs", Host_TestGive(S.bob.welcome.session, "egg", 5));
        return true;
    });
    s.step("funding: bob sells 4 eggs", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!S.fundSent) {
            S.fundSent = true; S.fundT0 = c.clock;
            NetClient_Trade(S.bob, 1, 1, "egg", 4, 84);
        }
        RealTime();
        NetClient_Update(S.bob);
        c.waitingForWall("trade answer 1");
        if (!S.bob.trades.empty() && S.bob.trades.back().reqId == 1) {
            const MsgTradeResult& r = S.bob.trades.back();
            c.check("the funding sale applied", r.applied, r.reason);
            c.eq("the funding sale filled 4", r.filled, 4);
            Holds(c, "after the funding sale", 1, 336, 1164);
            return true;
        }
        if (c.clock - S.fundT0 > 5.0) c.fail("no trade answer to reqId 1 within 5 s");
        return false;
    });
    s.step("rejoin: the host counts trade requests from 1 again", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        // The panel's first deal is its own reqId 1; the host counts per session, so the funding sale's 1 would make it a replay.
        if (!S.rejoined) {
            S.rejoined = true;
            if (S.bob.state != NetClient::State::Idle) NetClient_Disconnect(S.bob);
            S.bob = NetClient{};
            const std::string addr = TextFormat("127.0.0.1:%d", kPort);
            S.bob.wallets = 0;
            NetClient_Connect(S.bob, addr.c_str(), "bob");
            S.t0 = c.clock;
        }
        RealTime();
        if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob);
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (!Joined(S.bob) || S.bob.wallets <= 0) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not rejoined, or no wallet, after 30 s");
            return false;
        }
        Holds(c, "after the rejoin", 1, 336, 1164);
        return true;
    });
    s.step("fixture: the dev-backend LLM replays a trade reply", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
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
    s.step("open the panel", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        PointAtBob();
        TraderPanel_Open("Otto");
        c.check("panel open", TraderPanel_IsOpen());
        c.check("history empty on open", TraderPanel_TestLineCount() == 0);
        return true;
    });
    s.step("ask for two eggs", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (TraderPanel_TestLineCount() == 0) TraderPanel_TestSend("I'll take two eggs");
        return true;
    });
    s.step("pump to the offer", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        PointAtBob();
        RealTime();
        NetClient_Update(S.bob);
        TraderPanel_TestUpdate();
        c.waitingForWall("llm pump");
        if (++S.guard > 20000) c.fail("talk never settled");
        return TraderPanel_TestLineCount() >= 2;
    });
    s.step("the offer waits; nothing moved", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        c.check("the offer waits", TraderPanel_TestStatus() == "not agreed yet: Buy 2 eggs for 3 silver?", TraderPanel_TestStatus());
        Holds(c, "before agreeing", 1, 336, 1164);
        return true;
    });
    s.step("agree; the host settles it", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        PointAtBob();
        TraderPanel_Agree();
        c.check("waiting for the trader", TraderPanel_TestStatus() == "waiting for the trader", TraderPanel_TestStatus());
        return true;
    });
    s.step("pump to sold", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        PointAtBob();
        RealTime();
        NetClient_Update(S.bob);
        TraderPanel_TestUpdate();
        c.waitingForWall("llm pump");
        if (++S.guard > 20000) c.fail("sale never settled");
        return TraderPanel_TestStatus() == "sold 2 eggs for 3 silver (1 silver 50 copper each)";
    });
    s.step("the sale landed", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Holds(c, "after the sale", 3, 36, 1464);
        return true;
    });
    s.step("ask for two eggs again", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (TraderPanel_TestLineCount() == 4) TraderPanel_TestSend("I'll take two eggs");
        return true;
    });
    s.step("pump to the second offer", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        PointAtBob();
        RealTime();
        NetClient_Update(S.bob);
        TraderPanel_TestUpdate();
        c.waitingForWall("llm pump");
        if (++S.guard > 20000) c.fail("second talk never settled");
        return TraderPanel_TestLineCount() >= 6 && TraderPanel_TestStatus() == "not agreed yet: Buy 2 eggs for 3 silver?";
    });
    s.step("agree with too little copper", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        PointAtBob();
        TraderPanel_Agree();
        return true;
    });
    s.step("pump to the refusal", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        PointAtBob();
        RealTime();
        NetClient_Update(S.bob);
        TraderPanel_TestUpdate();
        c.waitingForWall("llm pump");
        if (++S.guard > 20000) c.fail("refusal never settled");
        return TraderPanel_TestStatus() == "not enough copper";
    });
    s.step("the refusal moved nothing", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Holds(c, "after the refusal", 3, 36, 1464);
        return true;
    });
    s.step("close and restore", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        TraderPanel_Close();
        RestoreClient();
        NetClient_Disconnect(S.bob);
        TraderSwitch(false);
        TradePurse_Reset();
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_TRADER_LLM", "");
        _putenv_s("RAYLIBGAME_LLM_DEV_BACKEND", "");
        _putenv_s("RAYLIBGAME_PLAYTEST_LLM_CMD", "");
#else
        unsetenv("RAYLIBGAME_TRADER_LLM");
        unsetenv("RAYLIBGAME_LLM_DEV_BACKEND");
        unsetenv("RAYLIBGAME_PLAYTEST_LLM_CMD");
#endif
        c.check("panel closed", !TraderPanel_IsOpen());
        c.check("state reset", TraderPanel_TestLineCount() == 0 && TraderPanel_TestStatus().empty());
        return true;
    });
}
