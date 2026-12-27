// net/trade-host: a joined player's trade commands reach the host, which validates and settles each one against the
// stand-in trader (#5643): goods, the player's copper and the trader's purse move together or not at all. Refusals (too
// little copper, a price a modified client made up, a replay, the trader switched off) move nothing, a short purse takes
// part of a sale, and a rejoin keeps the copper without refilling the purse.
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
    double t0 = 0.0, sentAt = 0.0;
    bool skip = false;
    bool pending = false; // a command is out: it goes out once (a per-frame resend flood trips the TradeRequest guard {burst 2, 6/s} and gets bob kicked)
    size_t n0 = 0; // the answers held when it went out
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); for (NetClient* n : { &S.bob }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
int Have(const char* item) { return Host_ItemCount(S.bob.welcome.session, item); }
// Sends the command once (0.25 s after the last: the guard), then returns its NEW answer (the deque grew since and its
// newest entry is that reqId), or null while waiting: the step must then return false. 5 s without one fails.
const MsgTradeResult* Answer(ScenarioCtx& c, uint32_t reqId, uint8_t side, int64_t qty, int64_t price) {
    if (!S.pending) {
        if (c.clock - S.sentAt < 0.25) return nullptr;
        S.pending = true; S.t0 = S.sentAt = c.clock; S.n0 = S.bob.trades.size();
        NetClient_Trade(S.bob, reqId, side, "egg", qty, price);
    }
    c.waitingForWall(TextFormat("trade answer %u", reqId));
    if (S.bob.trades.size() > S.n0 && S.bob.trades.back().reqId == reqId) { S.pending = false; return &S.bob.trades.back(); }
    if (c.clock - S.t0 > 5.0) c.fail(TextFormat("no trade answer to reqId %u within 5 s", reqId));
    return nullptr;
}
// Eggs on the host, bob's copper and the trader's purse as bob was told (MsgWallet comes before the answer).
void Holds(ScenarioCtx& c, const char* what, int eggs, int64_t copper, int64_t purse) {
    c.eq(TextFormat("%s: bob's eggs", what), Have("egg"), eggs);
    c.check(TextFormat("%s: bob has %lld copper", what, (long long)copper), S.bob.wallet.copper == copper, std::to_string(S.bob.wallet.copper));
    c.check(TextFormat("%s: the trader has %lld", what, (long long)purse), S.bob.wallet.traderPurse == purse, std::to_string(S.bob.wallet.traderPurse));
}
void Refused(ScenarioCtx& c, const char* what, const std::string& reason, const MsgTradeResult& r) {
    c.check(TextFormat("%s was refused", what), !r.applied);
    c.check(TextFormat("%s: reason '%s'", what, reason.c_str()), r.reason == reason, r.reason);
}
// Connects bob and waits for the join and his wallet.
bool Join(ScenarioCtx& c) {
    if (S.bob.state == NetClient::State::Idle) {
        const std::string addr = TextFormat("127.0.0.1:%d", kPort);
        S.bob.wallets = 0;
        NetClient_Connect(S.bob, addr.c_str(), "bob");
        S.t0 = c.clock;
    }
    UpdateAll();
    c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
    if (Joined(S.bob) && S.bob.wallets > 0) return true;
    if (c.clock - S.t0 > 30.0) c.fail("bob not joined, or no wallet, after 30 s");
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
        if (!Join(c)) return false;
        TraderSwitch(true);
        TradePurse_Reset();
        // (a record left by an earlier run may hold eggs)
        if (Have("egg") > 0) Host_TestGive(S.bob.welcome.session, "egg", -Have("egg"));
        c.check("the host gives bob 5 eggs", Host_TestGive(S.bob.welcome.session, "egg", 5));
        return true;
    });
    // (args: reqId, side 0 = the trader sells / 1 = the trader buys, qty, price; the stock is 32 eggs at 120:
    // a neutral player pays at least 150 and receives at most 84)
    s.step("no copper, no goods", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, 1, 0, 1, 150);
        if (!r) return false;
        Refused(c, "buying with no copper", "not enough copper", *r);
        Holds(c, "after it", 5, 0, 1500);
        return true;
    });
    s.step("bob sells 4 eggs", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, 2, 1, 4, 84);
        if (!r) return false;
        c.check("the sale applied", r->applied && r->filled == 4 && r->purse == 1164, r->reason);
        Holds(c, "after the sale", 1, 336, 1164);
        return true;
    });
    s.step("a replay pays once", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, 2, 1, 1, 84);
        if (!r) return false;
        Refused(c, "the replay", "replay", *r);
        Holds(c, "after it", 1, 336, 1164);
        return true;
    });
    s.step("bob buys 2 eggs", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, 3, 0, 2, 150);
        if (!r) return false;
        c.check("the buy applied", r->applied && r->filled == 2, r->reason);
        Holds(c, "after the buy", 3, 36, 1464);
        return true;
    });
    s.step("a made-up buying price is refused", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, 4, 0, 1, 1);
        if (!r) return false;
        Refused(c, "buying at 1", "price outside band", *r);
        Holds(c, "after it", 3, 36, 1464);
        return true;
    });
    s.step("a made-up selling price is refused", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, 5, 1, 1, 200);
        if (!r) return false;
        Refused(c, "selling at 200", "price outside band", *r);
        Holds(c, "after it", 3, 36, 1464);
        TradePurse_Get("Otto", TradeRel_Day(WorldTime())).left = 100; // the trader is short from here on
        return true;
    });
    s.step("a short purse takes part of a sale", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, 6, 1, 3, 84);
        if (!r) return false;
        c.check("one of three", r->applied && r->filled == 1 && r->purse == 16, r->reason);
        Holds(c, "after the part sale", 2, 120, 16);
        return true;
    });
    s.step("the trader switched off", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!S.pending) TraderSwitch(false);
        const MsgTradeResult* r = Answer(c, 7, 0, 1, 150);
        if (!r) return false;
        TraderSwitch(true);
        Refused(c, "with no trader", "no trader here", *r);
        NetClient_Disconnect(S.bob);
        S.bob = NetClient{};
        return true;
    });
    s.step("a rejoin keeps the copper and refills nothing", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!Join(c)) return false;
        Holds(c, "after the rejoin", 2, 120, 16);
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
