// net/trade-host: a joined player's trade commands reach the host, which validates and settles each one against the
// stand-in trader (#5643): goods, the player's copper and the trader's purse move together or not at all. Refusals (too
// little copper, a price a modified client made up, a replay, the trader switched off) move nothing, a short purse takes
// part of a sale, carol joins and gets only what the shared purse has left, and a rejoin (and a host save and reload)
// keeps the copper without refilling the purse.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "trader_purse.h"
#include "trader_rel.h"
#include "world.h"
#include <raymath.h>
#include <cstdlib>
#include <string>
#include <thread>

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
    _putenv_s("RAYLIBGAME_TRADER_LLM", on ? "1" : "0"); // "0", not "": an unset/empty env falls back to the stored llmMode
#else
    setenv("RAYLIBGAME_TRADER_LLM", on ? "1" : "0", 1); // "0", not unset: an unset/empty env falls back to the stored llmMode
#endif
}
constexpr uint16_t kPort = 27973;
struct State {
    NetClient bob;
    NetClient carol;
    double t0 = 0.0, sentAt = 0.0;
    bool skip = false;
    bool pending = false; // a command is out: it goes out once (a per-frame resend flood trips the TradeRequest guard {burst 2, 6/s} and gets bob kicked)
    size_t n0 = 0; // the answers held when it went out
    uint32_t lastReq = 0; // the reqId of the newest answer held then (0: none; a capped deque's newest entry just changes)
    bool reloaded = false; // the save/reload step has done its save and reload once (a retry only rejoins)
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); for (NetClient* n : { &S.bob, &S.carol }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
int Have(uint32_t session, const char* item) { return Host_ItemCount(session, item); }
// Sends the command once (0.25 s after the last: the guard), then returns its NEW answer, or null while waiting: the
// step must then return false. 5 s without one fails. New means the deque grew (the replay reuses its reqId) or, once
// the deque is full at 8, its newest entry changed to this reqId.
const MsgTradeResult* Answer(ScenarioCtx& c, NetClient& n, uint32_t reqId, uint8_t side, int64_t qty, int64_t price) {
    if (!S.pending) {
        if (c.clock - S.sentAt < 0.25) return nullptr;
        S.pending = true; S.t0 = S.sentAt = c.clock; S.n0 = n.trades.size();
        S.lastReq = n.trades.empty() ? 0 : n.trades.back().reqId;
        NetClient_Trade(n, reqId, side, "egg", qty, price);
    }
    c.waitingForWall(TextFormat("trade answer %u", reqId));
    if (!n.trades.empty() && n.trades.back().reqId == reqId && (n.trades.size() > S.n0 || n.trades.back().reqId != S.lastReq)) { S.pending = false; return &n.trades.back(); }
    if (c.clock - S.t0 > 5.0) c.fail(TextFormat("no trade answer to reqId %u within 5 s", reqId));
    return nullptr;
}
// Eggs on the host, the client's copper and the trader's purse as the client was told (MsgWallet comes before the answer).
void HoldsFor(ScenarioCtx& c, NetClient& n, const char* what, int eggs, int64_t copper, int64_t purse) {
    c.eq(TextFormat("%s: eggs", what), Have(n.welcome.session, "egg"), eggs);
    c.check(TextFormat("%s: has %lld copper", what, (long long)copper), n.wallet.copper == copper, std::to_string(n.wallet.copper));
    c.check(TextFormat("%s: the trader has %lld", what, (long long)purse), n.wallet.traderPurse == purse, std::to_string(n.wallet.traderPurse));
}
void Holds(ScenarioCtx& c, const char* what, int eggs, int64_t copper, int64_t purse) { HoldsFor(c, S.bob, what, eggs, copper, purse); }
void Refused(ScenarioCtx& c, const char* what, const std::string& reason, const MsgTradeResult& r) {
    c.check(TextFormat("%s was refused", what), !r.applied);
    c.check(TextFormat("%s: reason '%s'", what, reason.c_str()), r.reason == reason, r.reason);
}
// Connects n as name and waits for the join and its wallet.
bool Join(ScenarioCtx& c, NetClient& n, const char* name) {
    if (n.state == NetClient::State::Idle) {
        const std::string addr = TextFormat("127.0.0.1:%d", kPort);
        n.wallets = 0;
        NetClient_Connect(n, addr.c_str(), name);
        S.t0 = c.clock;
    }
    UpdateAll();
    c.waitingFor(TextFormat("%s %s", name, NetClient_StateName(n.state)));
    if (Joined(n) && n.wallets > 0) return true;
    if (c.clock - S.t0 > 30.0) c.fail(TextFormat("%s not joined, or no wallet, after 30 s", name));
    return false;
}
}

SCENARIO("net/trade-host") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-trade-host.sav", "--port", std::to_string(kPort) };
    s.timeout = 120.0;
    s.realTime = true;
    s.step("bob joins; the host gives him 5 eggs", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) {
            Scenario_NotListening(c);
            S.skip = true; return true;
        }
        if (!Join(c, S.bob, "bob")) return false;
        TraderSwitch(true);
        TradePurse_Reset();
        // (a record left by an earlier run may hold eggs)
        if (Have(S.bob.welcome.session, "egg") > 0) Host_TestGive(S.bob.welcome.session, "egg", -Have(S.bob.welcome.session, "egg"));
        c.check("the host gives bob 5 eggs", Host_TestGive(S.bob.welcome.session, "egg", 5));
        return true;
    });
    // (args: reqId, side 0 = the trader sells / 1 = the trader buys, qty, price; the stock is 32 eggs at 120:
    // a neutral player pays at least 150 and receives at most 84)
    s.step("no copper, no goods", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, S.bob, 1, 0, 1, 150);
        if (!r) return false;
        Refused(c, "buying with no copper", "not enough copper", *r);
        Holds(c, "after it", 5, 0, 1500);
        return true;
    });
    s.step("bob sells 4 eggs", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, S.bob, 2, 1, 4, 84);
        if (!r) return false;
        c.check("the sale applied", r->applied && r->filled == 4 && r->purse == 1164, r->reason);
        Holds(c, "after the sale", 1, 336, 1164);
        return true;
    });
    s.step("a replay pays once", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, S.bob, 2, 1, 1, 84);
        if (!r) return false;
        Refused(c, "the replay", "replay", *r);
        Holds(c, "after it", 1, 336, 1164);
        return true;
    });
    s.step("bob buys 2 eggs", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, S.bob, 3, 0, 2, 150);
        if (!r) return false;
        c.check("the buy applied", r->applied && r->filled == 2, r->reason);
        Holds(c, "after the buy", 3, 36, 1464);
        return true;
    });
    s.step("a made-up buying price is refused", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, S.bob, 4, 0, 1, 1);
        if (!r) return false;
        Refused(c, "buying at 1", "price outside band", *r);
        Holds(c, "after it", 3, 36, 1464);
        return true;
    });
    s.step("a made-up selling price is refused", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, S.bob, 5, 1, 1, 200);
        if (!r) return false;
        Refused(c, "selling at 200", "price outside band", *r);
        Holds(c, "after it", 3, 36, 1464);
        TradePurse_Get("Otto", TradeRel_Day(WorldTime())).left = 100; // the trader is short from here on
        return true;
    });
    s.step("a short purse takes part of a sale", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, S.bob, 6, 1, 3, 84);
        if (!r) return false;
        c.check("one of three", r->applied && r->filled == 1 && r->purse == 16, r->reason);
        Holds(c, "after the part sale", 2, 120, 16);
        return true;
    });
    s.step("carol joins; the host gives her 3 eggs", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        TradePurse_Get("Otto", TradeRel_Day(WorldTime())).left = 100; // before joining, so her join wallet shows 100
        if (!Join(c, S.carol, "carol")) return false;
        c.check("the host gives carol 3 eggs", Host_TestGive(S.carol.welcome.session, "egg", 3));
        HoldsFor(c, S.carol, "after carol's give", 3, 0, 100);
        return true;
    });
    s.step("bob sells one egg against the shared purse", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, S.bob, 8, 1, 1, 84);
        if (!r) return false;
        c.check("the sale applied", r->applied && r->filled == 1 && r->purse == 16, r->reason);
        Holds(c, "after bob's sale", 1, 204, 16);
        return true;
    });
    s.step("carol gets only what is left: nothing", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, S.carol, 1, 1, 3, 84);
        if (!r) return false;
        c.check("carol's sale was refused", !r->applied);
        c.check("carol's reason", r->reason == "trader has only 16 copper left", r->reason);
        HoldsFor(c, S.carol, "after carol's refusal", 3, 0, 16);
        return true;
    });
    s.step("bob and carol send at once; only what the purse holds is paid", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        // Deterministic order: carol's trade goes out first and bob's only after carol's answer is in, so the host
        // has settled carol's sale before bob's arrives. Sending both before polling raced the two sockets.
        static bool sentCarol = false, sentBob = false;
        static double sentAt = 0.0;
        if (!sentCarol) {
            TradePurse_Get("Otto", TradeRel_Day(WorldTime())).left = 100;
            c.check("the host gives bob 2 eggs", Host_TestGive(S.bob.welcome.session, "egg", 2)); // bob has 1, carol already has 3: both hold 3
            NetClient_Trade(S.carol, 2, 1, "egg", 3, 84);
            sentCarol = true; sentAt = c.clock;
        }
        const MsgTradeResult* carolR = nullptr;
        for (const MsgTradeResult& r : S.carol.trades) if (r.reqId == 2) carolR = &r;
        if (!carolR) {
            RealTime();
            if (S.carol.state != NetClient::State::Idle) NetClient_Update(S.carol);
            c.waitingFor("carol's trade answer");
            if (c.clock - sentAt > 15.0) c.fail("no trade answer to carol's reqId within 15 s");
            return false;
        }
        if (!sentBob) {
            NetClient_Trade(S.bob, 10, 1, "egg", 3, 84);
            sentBob = true; sentAt = c.clock;
        }
        const MsgTradeResult* bobR = nullptr;
        for (const MsgTradeResult& r : S.bob.trades) if (r.reqId == 10) bobR = &r;
        if (!bobR) {
            UpdateAll();
            c.waitingFor("bob's trade answer");
            if (c.clock - sentAt > 15.0) c.fail("no trade answer to bob's reqId within 15 s");
            return false;
        }
        // carol was sent first, so she takes the partial sale; bob then finds only 16 copper left
        c.check("carol's sale applied", carolR->applied && carolR->filled == 1 && carolR->purse == 16, carolR->reason);
        Refused(c, "bob's sale", "trader has only 16 copper left", *bobR);
        c.check("carol's purse is not negative", carolR->purse >= 0);
        c.check("bob's purse is not negative", bobR->purse >= 0);
        HoldsFor(c, S.carol, "after carol's part sale", 2, 84, 16);
        Holds(c, "after bob's refusal", 3, 204, 16);
        c.check("undoing bob's two given eggs", Host_TestGive(S.bob.welcome.session, "egg", -2));
        Holds(c, "restored", 1, 204, 16);
        return true;
    });
    s.step("the trader switched off", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!S.pending) TraderSwitch(false);
        const MsgTradeResult* r = Answer(c, S.bob, 11, 0, 1, 150);
        if (!r) return false;
        TraderSwitch(true);
        Refused(c, "with no trader", "no trader here", *r);
        NetClient_Disconnect(S.bob);
        S.bob = NetClient{};
        NetClient_Disconnect(S.carol);
        S.carol = NetClient{};
        return true;
    });
    s.step("a rejoin keeps the copper and refills nothing", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!Join(c, S.bob, "bob")) return false;
        Holds(c, "after the rejoin", 1, 204, 16);
        return true;
    });
    s.step("a host save and reload refills nothing", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        // One save/reload only: a retry after a failed join must not re-save over it.
        if (!S.reloaded) {
            NetClient_Disconnect(S.bob);
            S.bob = NetClient{};
            if (!c.check("save the world", SaveWorld(c.world))) return true;
            if (!c.check("reload the save", LoadWorldSave(c.world), LastLoadError())) return true;
            S.reloaded = true;
        }
        if (!c.check("the host is listening", Host_Listening())) return true;
        if (!Join(c, S.bob, "bob")) return false;
        Holds(c, "after the save and reload", 1, 204, 16);
        return true;
    });
    s.step("no send failures", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        TraderSwitch(false);
        TradePurse_Reset();
        return true;
    });
}
