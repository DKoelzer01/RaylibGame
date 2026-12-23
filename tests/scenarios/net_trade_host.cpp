// net/trade-host: a joined player's trade commands reach the host, which re-validates each one against the stand-in
// trader stock and answers with a trade result (no toast, no chat line). The host keeps no copper for him, so it
// refuses every deal, sell and buy, and nothing moves (#5632).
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
    bool pending = false; // a command is out: it goes out once (a per-frame resend flood trips the TradeRequest guard {burst 2, 6/s} and gets bob kicked)
    size_t n0 = 0; // the answers held when it went out
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); for (NetClient* n : { &S.bob }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
int Have(const char* item) { return Host_ItemCount(S.bob.welcome.session, item); }
// Sends the command once, then returns its NEW answer (the deque grew since and its newest entry is that reqId), or
// null while waiting: the step must then return false. 5 s without one fails the scenario.
const MsgTradeResult* Answer(ScenarioCtx& c, uint32_t reqId, uint8_t side, int64_t qty, int64_t price) {
    if (!S.pending) {
        S.pending = true; S.t0 = c.clock; S.n0 = S.bob.trades.size();
        NetClient_Trade(S.bob, reqId, side, "egg", qty, price);
    }
    c.waitingForWall(TextFormat("trade answer %u", reqId));
    if (S.bob.trades.size() > S.n0 && S.bob.trades.back().reqId == reqId) { S.pending = false; return &S.bob.trades.back(); }
    if (c.clock - S.t0 > 5.0) c.fail(TextFormat("no trade answer to reqId %u within 5 s", reqId));
    return nullptr;
}
// One command, its refusal reason, and bob's 5 eggs untouched.
void Refused(ScenarioCtx& c, const char* what, const std::string& reason, const MsgTradeResult& r) {
    c.check(TextFormat("%s was refused", what), !r.applied);
    c.check(TextFormat("%s: reason '%s'", what, reason.c_str()), r.reason == reason, r.reason);
    c.eq(TextFormat("%s: bob still has 5 eggs", what), Have("egg"), 5);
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
    // (args: reqId, side 0 = the trader sells / 1 = the trader buys, qty, price; the stock is 32 eggs at 120;
    // a neutral player pays at least 150 and receives at most 84, so these prices pass the band check)
    s.step("the host refuses a sell: no copper", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, 1, 0, 30, 150);
        if (!r) return false;
        Refused(c, "selling 30 eggs", "player copper unknown", *r);
        return true;
    });
    s.step("the host refuses a buy: no copper", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, 2, 1, 2, 84);
        if (!r) return false;
        Refused(c, "buying 2 eggs", "player copper unknown", *r);
        return true;
    });
    s.step("the host refuses a replay", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, 1, 0, 30, 150);
        if (!r) return false;
        Refused(c, "the replay", "replay", *r);
        return true;
    });
    s.step("the refused sell left the trader's stock", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, 3, 0, 32, 150);
        if (!r) return false;
        Refused(c, "selling the whole stock", "player copper unknown", *r);
        return true;
    });
    s.step("the host refuses a price outside the band", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        const MsgTradeResult* r = Answer(c, 4, 0, 1, 300);
        if (!r) return false;
        Refused(c, "selling at 300", "price outside band", *r);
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
