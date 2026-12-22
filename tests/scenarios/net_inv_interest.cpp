// net/inv-interest (#3700): another player's grave and the visiting caravan's stock go only to players near them. The game
// hosts (--host; needs a GameNetworkingSockets build, else one SKIP check passes). A grave of "alice" and a caravan stand
// sit on the far side of the body before bob joins: bob is sent no grave and no stock. Moved there, he gets both, and a
// deal's new stock; moved away again, a further deal sends him nothing.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "caravan.h"
#include "combat.h"
#include "player.h"
#include "world.h"
#include "worldtypes.h"
#include <algorithm>
#include <map>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (as net/voice).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27983;
struct State {
    NetClient bob;
    uint64_t body = 0;
    DVec3 spawn{}, far{};
    double t0 = -1.0;
    int msgs = 0;
    int64_t stock = 0;
    bool skip = false;
} S;
void Update() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
// `seconds` of play since the first call (the next wait starts afresh).
bool Waited(ScenarioCtx& c, double seconds) {
    if (S.t0 < 0.0) S.t0 = c.T;
    if (c.T - S.t0 < seconds) return false;
    S.t0 = -1.0;
    return true;
}
bool Move(ScenarioCtx& c, const DVec3& to) { return Host_TeleportPlayer(c.world, S.bob.welcome.session, S.body, to, false); }
int64_t Stock() { int64_t n = 0; for (const NetCaravanGood& g : S.bob.lastCaravan.goods) n += g.stock; return n; }
// One unit dealt with the caravan on the host: its stock changes.
bool Deal() {
    const auto goods = Caravan_Goods();
    if (goods.empty()) return false;
    int64_t copper = 1000000;
    std::map<std::string, int64_t> items{ { goods.front().item, 1 } };
    return Caravan_Deal(&copper, &items, "sell", goods.front().item, 1).ok;
}
}

SCENARIO("net/inv-interest") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-inv-interest.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 120.0;
    s.realTime = true; // joins over real sockets
    s.step("a far grave and caravan, then bob joins", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            Planetoid* b = player.nearest;
            if (!b) return false;
            const DVec3 far = b->toLocalD(player.position) * -1.0; // the antipode of the host's spawn
            Combat_TestAddGrave(b->name, far, 0, "alice");
            Caravan_Reset(); // loads the stock table (the harness world has had no visit)
            c.check("the caravan carries goods", !Caravan_Goods().empty());
            Caravan_SetVisitForTests(WorldTime() - 5.0, WorldTime() + 600.0, 7, WorldTime() + 4000.0);
            Caravan_SetStandForTests(b->id, far);
            S.far = far;
            const std::string addr = "127.0.0.1:" + std::to_string(kPort);
            NetClient_Connect(S.bob, addr.c_str(), "bob");
        }
        Update();
        c.waitingFor("bob joined");
        if (S.bob.state != NetClient::State::Joined || !Host_PlayerLocal(c.world, S.bob.welcome.session, S.body, S.spawn)) return false;
        return Waited(c, 2.0);
    });
    s.step("far: no grave, no stock", 5.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        c.check("bob heard a graves list", S.bob.gravesMsgs > 0);
        c.check("bob was sent no far grave", S.bob.graveEntries == 0, std::to_string(S.bob.graveEntries));
        c.check("bob knows of the visit", S.bob.lastCaravan.active);
        c.check("bob was sent no far stock", S.bob.lastCaravan.goods.empty(), std::to_string(S.bob.lastCaravan.goods.size()));
        c.check("bob is moved there", Move(c, S.far));
        return true;
    });
    s.step("near: the grave and the stock", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        if (!Waited(c, 2.0)) return false;
        c.check("bob has the grave", S.bob.lastGraves == 1, std::to_string(S.bob.lastGraves));
        c.check("bob has the stock", Stock() > 0, std::to_string(Stock()));
        S.stock = Stock();
        c.check("a deal on the host", Deal());
        return true;
    });
    s.step("near: a deal reaches him", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        if (!Waited(c, 2.0)) return false;
        c.check("bob has the new stock", Stock() != S.stock, std::to_string(Stock()));
        c.check("bob is moved back", Move(c, S.spawn));
        return true;
    });
    s.step("away again", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        if (!Waited(c, 2.0)) return false;
        S.msgs = S.bob.caravanMsgs;
        c.check("a second deal on the host", Deal());
        return true;
    });
    s.step("far: a deal sends nothing", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        if (!Waited(c, 2.0)) return false;
        c.check("no caravan message for the far deal", S.bob.caravanMsgs == S.msgs, std::to_string(S.bob.caravanMsgs - S.msgs));
        NetClient_Disconnect(S.bob);
        return true;
    });
}
