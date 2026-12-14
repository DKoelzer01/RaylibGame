// net/trade-host: a joined player's trade commands reach the host, which re-validates each one against the stand-in
// trader stock, applies it to his inventory and answers with a trade result (no toast, no chat line).
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "world.h"
#include <raymath.h>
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
constexpr uint16_t kPort = 27973;
struct State {
    NetClient bob;
    double t0 = 0.0;
    bool skip = false;
    uint32_t sentReq = 0; // (the reqId sent last: each command goes out once; a per-frame resend flood trips the TradeRequest guard {burst 2, 6/s} and gets bob kicked)
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); for (NetClient* n : { &S.bob }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
int Have(const char* item) { return Host_ItemCount(S.bob.welcome.session, item); }
// Waits for the NEW answer (the deque grew past n0, its size when the command went out, and its newest entry is that
// reqId); on the timeout it returns false after c.fail, so the caller must return before touching trades.
bool Await(ScenarioCtx& c, uint32_t reqId, size_t n0) {
    c.waitingFor(TextFormat("trade answer %u", reqId));
    if (S.bob.trades.size() > n0 && S.bob.trades.back().reqId == reqId) return true;
    if (c.t - S.t0 > 5.0) c.fail(TextFormat("no trade answer to reqId %u within 5 s", reqId));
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
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            const std::string addr = TextFormat("127.0.0.1:%d", kPort);
            NetClient_Connect(S.bob, addr.c_str(), "bob");
            S.t0 = c.clock;
        }
        UpdateAll();
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (!(Joined(S.bob))) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        c.check("the host gives bob 5 eggs", Host_TestGive(S.bob.welcome.session, "egg", 5));
        S.t0 = 0.0;
        return true;
    });
    s.step("the host accepts his trades, on both sides", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (S.sentReq != 1) {
            S.sentReq = 1; S.t0 = c.t;
            const size_t n0 = S.bob.trades.size();
            NetClient_Trade(S.bob, 1, 0, "egg", 30, 120);
            if (!Await(c, 1, n0)) return true;
            const MsgTradeResult sell = S.bob.trades.back(); // sell
            if (!c.check("selling 30 eggs was applied", sell.applied) || !c.check("and its reason is empty", sell.reason.empty())) return true;
            c.eq("bob has 35 eggs", Have("egg"), 35);
        }
        if (S.sentReq != 2) {
            S.sentReq = 2; S.t0 = c.t;
            const size_t n0 = S.bob.trades.size();
            NetClient_Trade(S.bob, 2, 1, "egg", 2, 120); // (side 1: the trader buys)
            if (!Await(c, 2, n0)) return true;
            const MsgTradeResult buy = S.bob.trades.back(); // buy
            if (!c.check("buying 2 eggs was applied", buy.applied) || !c.check("and its reason is empty", buy.reason.empty())) return true;
            c.eq("bob has 33 eggs", Have("egg"), 33);
        }
        return true;
    });
    s.step("the host refuses a replay, gone stock, and a price outside the band", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (S.sentReq != 1) {
            S.sentReq = 1; S.t0 = c.t;
            const size_t n0 = S.bob.trades.size();
            NetClient_Trade(S.bob, 1, 0, "egg", 30, 120); // (a reqId the host has already answered: wait for the NEW answer; the older one is not this step's)
            if (!Await(c, 1, n0)) return true;
            const MsgTradeResult replay = S.bob.trades.back();
            if (!c.check("the replay was refused", !replay.applied) || !c.check("as a replay", replay.reason == "replay")) return true;
            c.eq("the replay changed nothing", Have("egg"), 33);
        }
        if (S.sentReq != 3) {
            S.sentReq = 3; S.t0 = c.t;
            const size_t n0 = S.bob.trades.size();
            NetClient_Trade(S.bob, 3, 0, "egg", 5, 120); // (the trader's stock is 4 by now)
            if (!Await(c, 3, n0)) return true;
            const MsgTradeResult dry = S.bob.trades.back();
            if (!c.check("selling 5 eggs was refused", !dry.applied) || !c.check("as gone stock", dry.reason == "not enough stock")) return true;
        }
        if (S.sentReq != 4) {
            S.sentReq = 4; S.t0 = c.t;
            const size_t n0 = S.bob.trades.size();
            NetClient_Trade(S.bob, 4, 0, "egg", 1, 300); // (300 is over the band's hi: 180)
            if (!Await(c, 4, n0)) return true;
            const MsgTradeResult wide = S.bob.trades.back();
            if (!c.check("selling at 300 was refused", !wide.applied) || !c.check("as out of the band", wide.reason == "price outside band")) return true;
            c.eq("nothing but the accepted trades changed his eggs", Have("egg"), 33);
        }
        return true;
    });
    s.step("no send failures", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
