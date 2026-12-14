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
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); for (NetClient* n : { &S.bob }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
int Have(const char* item) { return Host_ItemCount(S.bob.welcome.session, item); }
// The host's answer to `reqId`, once it is on the wire.
void Await(ScenarioCtx& c, uint32_t reqId) {
    c.waitingFor(TextFormat("trade answer %u", reqId));
    for (const MsgTradeResult& t : S.bob.trades) if (t.reqId == reqId) return;
    if (c.t - S.t0 > 5.0) c.fail(TextFormat("no trade answer to reqId %u within 5 s", reqId));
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
        if (Have("egg") != 5 || !S.bob.trades.empty()) { // (nothing answered yet: send the first command)
            S.t0 = c.t;
            NetClient_Trade(S.bob, 1, 0, "egg", 30, 120);
        }
        Await(c, 1);
        const MsgTradeResult sell = S.bob.trades.front();
        if (!c.check("selling 30 eggs was applied", sell.applied) || !c.check("and its reason is empty", sell.reason.empty())) return true;
        c.eq("bob has 35 eggs", Have("egg"), 35);
        S.t0 = c.t;
        NetClient_Trade(S.bob, 2, 1, "egg", 2, 120); // (side 1: the trader buys)
        Await(c, 2);
        const MsgTradeResult buy = S.bob.trades.back();
        if (!c.check("buying 2 eggs was applied", buy.applied) || !c.check("and its reason is empty", buy.reason.empty())) return true;
        c.eq("bob has 33 eggs", Have("egg"), 33);
        S.t0 = 0.0;
        return true;
    });
    s.step("the host refuses a replay, gone stock, and a price outside the band", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        S.t0 = c.t;
        NetClient_Trade(S.bob, 1, 0, "egg", 30, 120); // (a reqId the host has already answered)
        Await(c, 1);
        const MsgTradeResult replay = S.bob.trades.back();
        if (!c.check("the replay was refused", !replay.applied) || !c.check("as a replay", replay.reason == "replay")) return true;
        c.eq("the replay changed nothing", Have("egg"), 33);
        S.t0 = c.t;
        NetClient_Trade(S.bob, 3, 0, "egg", 5, 120); // (the trader's stock is 4 by now)
        Await(c, 3);
        const MsgTradeResult dry = S.bob.trades.back();
        if (!c.check("selling 5 eggs was refused", !dry.applied) || !c.check("as gone stock", dry.reason == "not enough stock")) return true;
        S.t0 = c.t;
        NetClient_Trade(S.bob, 4, 0, "egg", 1, 300); // (300 is over the band's hi: 180)
        Await(c, 4);
        const MsgTradeResult wide = S.bob.trades.back();
        if (!c.check("selling at 300 was refused", !wide.applied) || !c.check("as out of the band", wide.reason == "price outside band")) return true;
        c.eq("nothing but the accepted trades changed his eggs", Have("egg"), 33);
        S.t0 = 0.0;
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
