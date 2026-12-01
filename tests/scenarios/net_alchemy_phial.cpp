// net/alchemy-phial: a joined player fills and empties phials from an essence tank, then pours them back,
// and finally refuses a water jar (aspects never mix).
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "hostserver.h"
#include "machineact.h"
#include "netclient.h"
#include "net.h"
#include "playerrecord.h"
#include "plots.h"
#include "world.h"
#include "terraintool.h"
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
constexpr uint16_t kPort = 27961;
struct State {
    NetClient bob;
    uint64_t bodyNet = 0;
    uint32_t plotId = 0;
    int tank = -1;
    double t0 = 0.0;
    bool skip = false;
    bool sent = false;

} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); for (NetClient* n : { &S.bob }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
bool Heard(const NetClient& n, const char* text) { for (const MsgChat& m : n.chat) if (m.text.find(text) != std::string::npos) return true; return false; }
std::string ChatTail(const NetClient& n) { std::string out; const size_t from = n.chat.size() > 4 ? n.chat.size() - 4 : 0; for (size_t i = from; i < n.chat.size(); ++i) out += (out.empty() ? "" : " | ") + n.chat[i].text; return out.empty() ? std::string("-") : out; }
Factory::MachineKey TankKey(ScenarioCtx& c) { return std::make_tuple(c.body->id, S.plotId, S.tank); }
int TankMeasures(ScenarioCtx& c, const char* item) {
    const std::vector<Factory::FluidSlots> f = Factory::ReadFluids({ TankKey(c) });
    if (f.empty() || !f[0].valid) return -1;
    int n = 0;
    for (const auto& st : f[0].in) if (st.first == item) n += st.second;
    return n;
}
void Use(ScenarioCtx& c, const std::string& item) {
    Host_TestPutPlayerAt(c.world, S.bob.welcome.session, S.bob.welcome.session);
    NetClient_MachineAction(S.bob, S.bodyNet, S.plotId, S.tank, kMachineActPhial, item, 0, 0, 0);
}
int Have(const char* item) { return Host_ItemCount(S.bob.welcome.session, item); }
}

SCENARIO("net/alchemy-phial") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-alchemy-phial.sav", "--port", std::to_string(kPort) };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } }; // Alchemy_Install: the essences are fluids to the factory, phials and jars are items (as magic/alchemy)
    s.timeout = 120.0;
    s.realTime = true;
    s.step("bob joins; an essence tank by him on the host", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) {
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            Teams_CreateSolo(PlayerId_FromName("bob"), "bob");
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
        Host_TestPutPlayerAt(c.world, S.bob.welcome.session, S.bob.welcome.session);
        uint64_t body = 0; DVec3 local;
        if (!c.check("bob is in the world on the host", Host_PlayerLocal(c.world, S.bob.welcome.session, body, local))) return true;
        Planetoid* b = Planetoid::findNet(body);
        if (!c.check("on the scenario's body", b == c.body)) return true;
        S.bodyNet = body;
        terrainTool.creative = true;
        const Vector3 up = Vector3Normalize(local.toFloat());
        const Vector3 east = Vector3Normalize(Vector3CrossProduct({ 0, 1, 0 }, up));
        const Vector3 at = Vector3Normalize(Vector3Add(Vector3Scale(up, Vector3Length(local.toFloat())), Vector3Scale(east, 3.0f)));
        const Vector3 ground = Vector3Scale(at, c.field->radius + c.field->elevation(at) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(ground, 0.0f, true);
        if (!c.check("essence tank placed", BuildTool_Place(*c.body, *plot, { PartType::EssenceTank, { 0, 0, 0 }, 0 }, false))) return true;
        S.plotId = plot->id;
        S.tank = plot->partAt({ 0, 0, 0 });
        Factory::Sync(c.world);
        Factory::WaitTicks(3); // the sim takes the layout only on granted ticks (as magic/alchemy)
        S.sent = false;
        S.t0 = 0.0; // (the next step's c.t starts at 0)
        return true;
    });
    // On the runner the factory thread had not taken the new tank yet when the pour ran in the step above: wait for it.
    s.step("the factory knows the tank: fire in it, phials in his hands", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        Factory::Sync(c.world); // once a frame, as the game does: it sends the changed plot's layout and takes the results
        Factory::WaitTicks(1);  // (granted ticks: the sim takes a layout only on a tick)
        const Plot* tp = c.body->plots ? c.body->plots->byId(S.plotId) : nullptr;
        c.waitingFor(TextFormat("the factory to know the tank (key %llu/%u/%d, plot %s with %d parts, part type %d, remote %d, bob %s)", (unsigned long long)c.body->id, S.plotId, S.tank,
                                tp ? "found" : "missing", tp ? (int)tp->parts.size() : -1, tp && S.tank >= 0 && S.tank < (int)tp->parts.size() ? (int)tp->parts[S.tank].type : -1, (int)Factory::Remote(), NetClient_StateName(S.bob.state)));
        const std::vector<Factory::FluidSlots> known = Factory::ReadFluids({ TankKey(c) });
        if (known.empty() || !known[0].valid) return false;
        static bool poured = false;
        if (!poured) {
            Factory::FluidMove fm;
            fm.hasTo = true;
            fm.to = TankKey(c);
            fm.toWhich = 0;
            fm.item = "essence_fire";
            fm.count = 20;
            fm.cap = 256;
            const int moved = Factory::MoveFluids({ fm })[0];
            if (moved != 20) { // (retried next frame)
                c.waitingFor(TextFormat("the tank is known (%zu in-slot fluids, %d free) but the pour moved %d of 20", known[0].in.size(), known[0].freeIn, moved));
                return false;
            }
            poured = true;
        }
        c.waitingFor(TextFormat("tank fire %d", TankMeasures(c, "essence_fire")));
        if (TankMeasures(c, "essence_fire") != 20) return false;
        c.eq("the tank holds 20 fire", TankMeasures(c, "essence_fire"), 20);
        // (#2807) a saved record from an earlier run may hold old phials and jars: take them all, so every count below starts at 0
        for (const char* item : { "phial", "phial_fire", "jar_fire", "jar_water", "mana_jar" }) {
            const int old = Host_ItemCount(S.bob.welcome.session, item);
            if (old > 0) c.check(TextFormat("old %s cleared", item), Host_TestGive(S.bob.welcome.session, item, -old));
        }
        c.check("bob is given 3 empty phials", Host_TestGive(S.bob.welcome.session, "phial", 3));
        S.sent = false;
        S.t0 = 0.0;
        return true;
    });
    s.step("the host fills his phials from the tank", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!S.sent) {
            if (c.t - S.t0 < 0.5) return false;
            Use(c, "phial");
            S.sent = true;
            S.t0 = c.t;
            return false;
        }
        c.waitingFor(TextFormat("phial_fire %d (empty phials %d, tank fire %d)", Have("phial_fire"), Have("phial"), TankMeasures(c, "essence_fire")));
        if (Have("phial_fire") != 3) {
            // (#2807) say why: the host answers a refused request with a chat line (out of reach, not there, not a phial use)
            if (c.t - S.t0 > 5.0) c.fail(TextFormat("bob's phials not filled 5 s after asking (empty %d, full %d, tank fire %d, bob %s, chat: %s)",
                                                    Have("phial"), Have("phial_fire"), TankMeasures(c, "essence_fire"), NetClient_StateName(S.bob.state), ChatTail(S.bob).c_str()));
            return false;
        }
        c.eq("the tank gave 3", TankMeasures(c, "essence_fire"), 17);
        c.eq("no empty phials left", Have("phial"), 0);
        S.sent = false;
        S.t0 = 0.0; // (the next step's c.t starts at 0)
        return true;
    });
    s.step("he pours them back", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!S.sent) {
            if (c.t - S.t0 < 0.5) return false;
            Use(c, "phial_fire");
            S.sent = true;
            S.t0 = c.t;
            return false;
        }
        c.waitingFor(TextFormat("phial %d", Have("phial")));
        if (Have("phial") != 3) {
            if (c.t - S.t0 > 5.0) c.fail("bob's phials not emptied 5 s after asking");
            return false;
        }
        c.eq("the tank is back to 20", TankMeasures(c, "essence_fire"), 20);
        c.eq("no full phials", Have("phial_fire"), 0);
        c.check("bob is given 2 fire jars", Host_TestGive(S.bob.welcome.session, "jar_fire", 2));
        S.sent = false;
        S.t0 = 0.0; // (the next step's c.t starts at 0)
        return true;
    });
    s.step("two fire jars pour in as 8 measures each", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!S.sent) {
            if (c.t - S.t0 < 0.5) return false;
            Use(c, "jar_fire");
            S.sent = true;
            S.t0 = c.t;
            return false;
        }
        c.waitingFor(TextFormat("mana_jar %d", Have("mana_jar")));
        if (Have("mana_jar") != 2) {
            if (c.t - S.t0 > 5.0) c.fail("bob's jars not converted 5 s after asking");
            return false;
        }
        c.eq("the tank holds 36", TankMeasures(c, "essence_fire"), 36);
        c.eq("no fire jars left", Have("jar_fire"), 0);
        S.bob.chat.clear();
        c.check("bob is given 1 water jar", Host_TestGive(S.bob.welcome.session, "jar_water", 1));
        S.sent = false;
        S.t0 = 0.0; // (the next step's c.t starts at 0)
        return true;
    });
    s.step("a water jar is refused: aspects never mix", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!S.sent) {
            if (c.t - S.t0 < 0.5) return false;
            Use(c, "jar_water");
            S.sent = true;
            S.t0 = c.t;
            return false;
        }
        c.waitingFor("aspects never mix");
        if (!Heard(S.bob, "aspects never mix")) {
            if (c.t - S.t0 > 5.0) c.fail(TextFormat("no refusal after 5 s (%zu chat lines; last: %s)", S.bob.chat.size(), ChatTail(S.bob).c_str()));
            return false;
        }
        c.eq("the water jar is kept", Have("jar_water"), 1);
        c.eq("the tank still holds 36 fire", TankMeasures(c, "essence_fire"), 36);
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
