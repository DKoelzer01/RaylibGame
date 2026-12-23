// net/assemble-request (#5589): a joined client's assembly-window Assemble is a request. The host consumes the parts from the
// inventory it keeps, adds the composed copy and the client receives it as a delta; a request for parts it does not hold,
// or a part that is not the slot's, is refused with the reason and changes nothing.
// The game hosts (--host; needs a GameNetworkingSockets build, else one SKIP check passes).
#include "scenario.h"
#include "composed.h"
#include "hostserver.h"
#include "inventory.h"
#include "net.h"
#include "netclient.h"
#include "player.h"
#include "world.h"
#include <algorithm>
#include <chrono>
#include <string>
#include <thread>

namespace {
constexpr uint16_t kPort = 27988;
// A frame at most every 1/60 s of wall time (a socket client polled thousands of times a second floods).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client, not a deadline
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
struct State {
    NetClient cl;
    Inventory inv;        // what the server's deltas land in
    double t0 = 0.0;
    bool skip = false;
    bool sent = false;    // the current step's request has gone out (a step body re-runs until it returns true)
    size_t chatFrom = 0;  // only a new refusal counts
} S;
bool ClientFrame(ScenarioCtx& c) {
    RealTime(); NetClient_Update(S.cl);
    if (S.cl.state != NetClient::State::Joined) { c.fail("the client lost the server"); return false; }
    return true;
}
bool Heard(const char* text) { for (size_t i = S.chatFrom; i < S.cl.chat.size(); ++i) if (S.cl.chat[i].text.find(text) != std::string::npos) return true; return false; }
// Sends the request once and waits for the refusal line.
bool Refused(ScenarioCtx& c, const AssemblySlots& slots, const char* text) {
    if (!S.sent) { S.sent = true; S.t0 = c.clock; S.chatFrom = S.cl.chat.size(); NetClient_Assemble(S.cl, "weapon_sword", slots); }
    c.waitingFor("the refusal");
    if (!Heard(text)) {
        if (c.clock - S.t0 > 10.0) c.fail(TextFormat("no \"%s\" after 10 s", text));
        return false;
    }
    S.sent = false;
    return true;
}
}

SCENARIO("net/assemble-request") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-assemble.sav", "--port", std::to_string(kPort), "--day" };
    s.timeout = 120.0;
    s.realTime = true; // joins over real sockets

    s.step("a player joins", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.cl.state == NetClient::State::Idle) {
            S.cl.inventory = &S.inv;
            NetClient_Connect(S.cl, TextFormat("127.0.0.1:%d", kPort), "smith");
            S.t0 = c.clock;
        }
        RealTime(); NetClient_Update(S.cl);
        c.waitingFor("the client to join and get its state");
        if (S.cl.state != NetClient::State::Joined || !S.cl.haveOwn) {
            if (c.clock - S.t0 > 30.0) c.fail(TextFormat("not joined after 30 s (state %d)", (int)S.cl.state));
            return false;
        }
        // Host_TestGive sends no delta: the client's copy is given the same parts by hand.
        c.check("two blades given", Host_TestGive(S.cl.welcome.session, "bronze_blade", 2));
        c.check("a handle given", Host_TestGive(S.cl.welcome.session, "wood_handle", 1));
        S.inv.add("bronze_blade", 2); S.inv.add("wood_handle", 1);
        return true;
    });

    s.step("a part that is not the slot's is refused", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        if (!Refused(c, AssemblySlots{ "wood_handle", "wood_handle", "" }, "Wrong part for this class")) return false;
        c.eq("the host keeps the blades", Host_InventoryAmount(S.cl.welcome.session, "bronze_blade"), 2);
        return true;
    });

    s.step("the host assembles and the client hears it", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        if (!S.sent) { S.sent = true; S.t0 = c.clock; NetClient_Assemble(S.cl, "weapon_sword", AssemblySlots{ "bronze_blade", "wood_handle", "" }); }
        c.waitingFor("the sword and the spent parts to arrive");
        if (S.inv.countInstances("weapon_sword") < 1 || S.inv.count("bronze_blade") > 0 || S.inv.count("wood_handle") > 0) {
            if (c.clock - S.t0 > 10.0) c.fail(TextFormat("after 10 s: %d sword, %d blade, %d handle", S.inv.countInstances("weapon_sword"), S.inv.count("bronze_blade"), S.inv.count("wood_handle")));
            return false;
        }
        c.eq("the host holds one sword", (double)Host_InstanceCount(S.cl.welcome.session, "weapon_sword"), 1);
        c.eq("the host's blades are spent", Host_InventoryAmount(S.cl.welcome.session, "bronze_blade"), 0);
        c.eq("the host's handle is spent", Host_InventoryAmount(S.cl.welcome.session, "wood_handle"), 0);
        c.eq("the client holds one sword, not two", (double)S.inv.countInstances("weapon_sword"), 1);
        c.eq("and no plain sword beside it", (double)S.inv.count("weapon_sword"), 0);
        S.sent = false;
        return true;
    });

    s.step("parts it no longer holds are refused", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (!ClientFrame(c)) return true;
        if (!Refused(c, AssemblySlots{ "bronze_blade", "wood_handle", "" }, "Not enough parts held")) return false;
        c.eq("still one sword on the host", (double)Host_InstanceCount(S.cl.welcome.session, "weapon_sword"), 1);
        NetClient_Disconnect(S.cl);
        return true;
    });
}
