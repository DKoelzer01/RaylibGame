// net/ruin-cache (#2072): a ruin cache opened by a joined client goes through the host. The game hosts (--host; needs a
// GameNetworkingSockets build, else one SKIP check passes); bob and carol join. The host puts a vault at bob's feet,
// opened by a crowbar (a tool: the opener a client's inventory decides; a power lock is charged by the host's factory).
// bob asks to open it with no crowbar: refused, still sealed. With one (the host gives it): the host opens it, bob keeps
// the crowbar and gets what the cache's pool rolls (#2312: a fixed stub's 4 stone before #2160); bob hears the result lines, and his game's result panel takes them (fed
// here as main.cpp's chat loop does); carol hears the part edit that marks it opened, and no result. carol then stands at
// the vault with a crowbar of her own: the host refuses her (opened already).
// The clients run in this process, so they don't apply the world (the host's is the real one): the checks read the host's
// plot and inventories, and what each client received. (#3421) carol stands by when bob opens it: she gets her own gear
// roll, and no result lines.
#include "scenario.h"
#include "hostserver.h"
#include "machineact.h"
#include "netclient.h"
#include "net.h"
#include "plots.h"
#include "ruincache.h"
#include "cacheopeners.h"
#include "gear.h"
#include "gearloot.h"
#include "world.h"
#include "worldtypes.h"
#include <algorithm>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (as net/team-store: a client polled thousands of times a second floods).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27956;
struct State {
    NetClient bob, carol;
    uint64_t body = 0;
    uint32_t plot = 0;
    Int3 cell{ 0, 0, 0 }; // the cache's cell: the one bob stands in (the host's 4 m reach check)
    DVec3 feet;           // bob's spot on the host when the cache was placed (body-local)
    double t0 = 0.0;
    bool skip = false, asked = false;
    int swords0 = -1; // (#4043) sword instances bob held when he asked: his record can carry a leftover from a past run
    int carolSwords0 = -1; // (#3421) and carol's: she stands by the cache when bob opens it
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); for (NetClient* n : { &S.bob, &S.carol }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
Plot* ThePlot() { Planetoid* b = Planetoid::findNet(S.body); return b && b->plots ? b->plots->byId(S.plot) : nullptr; }
int CacheIndex() { Plot* p = ThePlot(); return p ? p->partAt(S.cell) : -1; }
bool Opened() { Plot* p = ThePlot(); const int i = CacheIndex(); return i >= 0 && CacheOpened(p->parts[i]); }
// The request, from the cache's side. These clients don't play, so they send the host no player states: the host's copy
// of the player has no body and a stale place. A real client's states keep both current; here the host puts them there.
void Ask(ScenarioCtx& c, NetClient& n) {
    Host_TeleportPlayer(c.world, n.welcome.session, S.body, S.feet, false);
    NetClient_MachineAction(n, S.body, S.plot, CacheIndex(), kMachineActOpenCache, std::string(), 0, 0, 0); }
bool Heard(const NetClient& n, const std::string& text) { return std::any_of(n.chat.begin(), n.chat.end(), [&](const MsgChat& m) { return m.from == 0 && m.text == text; }); }
bool HeardStart(const NetClient& n, const std::string& head) { return std::any_of(n.chat.begin(), n.chat.end(), [&](const MsgChat& m) { return m.from == 0 && m.text.rfind(head, 0) == 0; }); }
// The reward lines of a cache's result ("  N item", after its title), without the indent.
std::vector<std::string> Rewards(const NetClient& n) {
    std::vector<std::string> r;
    for (const MsgChat& m : n.chat) if (m.from == 0 && m.text.rfind("  ", 0) == 0) r.push_back(m.text.substr(2));
    return r;
}
// What the server said to this client (a failure message: why a wait timed out).
std::string Said(const NetClient& n) { std::string s; for (const MsgChat& m : n.chat) if (m.from == 0) s += "[" + m.text + "] "; return s.empty() ? "nothing" : s; }
// The opening's part edit: a cache placed into our plot with the opened bit.
bool SawOpened(const NetClient& n) {
    return std::any_of(n.plotLog.begin(), n.plotLog.end(), [](const MsgPlotEdit& e) {
        return e.plot == S.plot && e.op == NetPartOp::Place && e.part.type == (uint8_t)PartType::RuinCache && (e.part.material & kCacheOpened);
    });
}
}

SCENARIO("net/ruin-cache") {
    s.tags = { "multiplayer", "net", "adventure" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-ruin-cache.sav", "--port", std::to_string(kPort) };
    s.timeout = 90.0;
    s.realTime = true; // (#1972) joins over real sockets: headless, sim time runs far ahead of them
    s.step("bob and carol join; a sealed cache at bob's feet", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (#3435: a skip without GNS, a failure with it)
            Scenario_NotListening(c);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            S.bob.keepPlotLog = S.carol.keepPlotLog = true;
            const std::string addr = TextFormat("127.0.0.1:%d", kPort);
            NetClient_Connect(S.bob, addr.c_str(), "bob");
            NetClient_Connect(S.carol, addr.c_str(), "carol");
            S.t0 = c.t;
        }
        UpdateAll();
        c.waitingFor(TextFormat("bob %s, carol %s", NetClient_StateName(S.bob.state), NetClient_StateName(S.carol.state)));
        DVec3& feet = S.feet;
        if (!(Joined(S.bob) && Joined(S.carol) && Host_PlayerLocal(c.world, S.bob.welcome.session, S.body, feet))) {
            if (c.t - S.t0 > 30.0) c.fail("bob and carol not both joined after 30 s");
            return false;
        }
        Planetoid* b = Planetoid::findNet(S.body);
        if (!c.check("bob's body on the host", b != nullptr)) return true;
        // (#3536) 100 m over the spin axis (body-local +Y): a planet's turn carries this point nowhere, so the
        // host's copy -- frozen where the teleport put it (these clients send no inputs, so the host never steps
        // it) and at best a frame stale at the check -- stays inside the cache's 4 m reach whatever the frame
        // time. An equator-side spot drifts ~105 m/s under the still world (#856) and the host refuses "That is
        // out of reach" on a slow runner. 100 m up keeps the cache rolling as the surface (band 0; the sandbox
        // ground is kSandboxHeight 50 m over the radius).
        S.feet = DVec3{ 0.0, (double) b->radius + 100.0, 0.0 };
        if (!b->plots) b->plots = std::make_unique<PlotSet>();
        // (the host's save outlives a run on the runner: a fresh plot each time, at bob's feet now)
        Plot* plot = b->plots->plotFor(feet.toFloat(), 0.0f, true);
        S.plot = plot->id;
        S.cell = plot->cellAt(plot->toPlot(feet));
        const int i = plot->partAt(S.cell);
        if (i >= 0) plot->remove(i);
        // a crowbar opens it (#2171: a vault's default is a power lock, charged by the host's factory, net/cache-power)
        const CacheOpener* crowbar = CacheOpener_Find("crowbar");
        if (!c.check("a crowbar opener (cache_openers.txt)", crowbar != nullptr)) return true;
        const uint8_t material = (uint8_t)((int)CacheKind::Vault | CacheOpenerBits(crowbar->index));
        c.check("the vault placed on the host", plot->place({ PartType::RuinCache, S.cell, 0, material }) >= 0);
        std::string e; c.check("a table that always drops a Rare stone sword from a vault", GearLoot_LoadText("source cache_vault | chance 100 | weights 0 0 1 0 0 0\npool 0 | weapon_sword stone - -\n", e), e);
        for (const char* item : { "crowbar" }) {
            const int have = Host_ItemCount(S.bob.welcome.session, item);
            if (have > 0) Host_TestGive(S.bob.welcome.session, item, -have);
            const int carolHas = Host_ItemCount(S.carol.welcome.session, item);
            if (carolHas > 0) Host_TestGive(S.carol.welcome.session, item, -carolHas);
        }
        S.bob.chat.clear(); S.carol.chat.clear();
        Ask(c, S.bob); // no crowbar yet
        S.t0 = 0.0; // (the next step's clock starts at 0)
        return true;
    });
    s.step("no crowbar: refused, still sealed", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor("the host's answer to bob");
        if (!HeardStart(S.bob, "Sealed: ")) { // (the wording names the opener: cache_openers.txt)
            if (c.t - S.t0 > 5.0) c.fail("bob heard no refusal 5 s after asking without a crowbar; heard: " + Said(S.bob));
            return false;
        }
        c.check("still sealed on the host", !Opened());
        c.check("no result lines", !HeardStart(S.bob, "Opened the "));
        c.check("bob gets a crowbar", Host_TestGive(S.bob.welcome.session, "crowbar", 1));
        S.asked = false; S.t0 = 0.0; // (the next step's clock starts at 0)
        return true;
    });
    s.step("with a crowbar: the host opens it; bob gets the result, carol sees it opened", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!S.asked && c.t - S.t0 > 0.5) { S.swords0 = Host_InstanceCount(S.bob.welcome.session, "weapon_sword"); S.carolSwords0 = Host_InstanceCount(S.carol.welcome.session, "weapon_sword"); Host_TeleportPlayer(c.world, S.carol.welcome.session, S.body, S.feet, false); Ask(c, S.bob); S.asked = true; S.t0 = c.t; } // (after the give reached the host's copy; the sword count before the ask, #4043)
        c.waitingFor("bob's result and carol's part edit");
        if (!S.asked || !(!Rewards(S.bob).empty() && SawOpened(S.carol))) {
            if (S.asked && c.t - S.t0 > 10.0) c.fail(std::string(TextFormat("10 s after asking: bob's reward lines %d, carol saw it opened %d, opened on the host %d", (int)Rewards(S.bob).size(), (int)SawOpened(S.carol), (int)Opened())) + "; bob heard: " + Said(S.bob));
            return false;
        }
        const std::vector<std::string> rewards = Rewards(S.bob); // (#2312) what the cache's pool rolled (#2160), not a fixed stub
        c.check("opened on the host", Opened());
        c.eq("bob's crowbar kept (the host's copy)", Host_ItemCount(S.bob.welcome.session, "crowbar"), 1);
        c.check("bob heard the result's title", Heard(S.bob, "Opened the sealed vault:"));
        c.note("bob's reward: " + Said(S.bob));
        c.check("bob saw it opened too", SawOpened(S.bob));
        c.check("bob heard his gear line", std::find(rewards.begin(), rewards.end(), std::string("Rare stone sword")) != rewards.end());
        // (#4043) the count is a delta, not 1: bob's player record (uuid from his name, netclient.cpp) carries the sword
        // instance a past run's drop left him across runs (SaveRecord on Drop; instances persist, gamesave.cpp slot_data),
        // and no Host_ helper removes an instance (removeAmount never touches slots with data, inventory.cpp). The gear line
        // above proves THIS run's drop: the host adds the instance before it sends the line (hostserver.cpp).
        c.eq("bob's sword copy on the host (his open added one)", Host_InstanceCount(S.bob.welcome.session, "weapon_sword"), (double)(S.swords0 + 1));
        c.eq("carol, standing by, got her own sword (#3421)", Host_InstanceCount(S.carol.welcome.session, "weapon_sword"), (double)(S.carolSwords0 + 1));
        GearLoot_Load();
        c.check("carol heard no result", !HeardStart(S.carol, "Opened the ") && Rewards(S.carol).empty());
        // bob's game: its chat loop gives each line from the server to the result panel (main.cpp)
        int taken = 0;
        for (const MsgChat& m : S.bob.chat) if (m.from == 0 && RuinCache_TakeHostLine(m.text)) ++taken;
        c.eq("bob's result lines the panel took (the title + each reward)", taken, (double)(1 + rewards.size()));
        c.check("bob's result panel shows the rewards he heard", RuinCache_LastResult() == rewards);
        c.check("a refusal line isn't taken", !RuinCache_TakeHostLine("Sealed: it needs a crowbar to pry it open"));
        // carol comes to the vault (Ask puts her at bob's spot) with a crowbar of her own
        c.check("carol gets a crowbar", Host_TestGive(S.carol.welcome.session, "crowbar", 1));
        S.carol.chat.clear();
        S.asked = false; S.t0 = 0.0; // (the next step's clock starts at 0)
        return true;
    });
    s.step("carol can't open it again: refused", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!S.asked && c.t - S.t0 > 0.5) { Ask(c, S.carol); S.asked = true; S.t0 = c.t; }
        c.waitingFor("the host's answer to carol");
        if (!S.asked || !Heard(S.carol, "Opened already: empty")) {
            if (S.asked && c.t - S.t0 > 5.0) c.fail("carol heard no refusal 5 s after asking at the opened cache; heard: " + Said(S.carol));
            return false;
        }
        c.check("still opened", Opened());
        c.eq("carol's crowbar kept", Host_ItemCount(S.carol.welcome.session, "crowbar"), 1);
        c.check("no reward for carol", Rewards(S.carol).empty());
        c.check("no result for carol", !HeardStart(S.carol, "Opened the "));
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        for (NetClient* n : { &S.bob, &S.carol }) NetClient_Disconnect(*n);
        return true;
    });
}
