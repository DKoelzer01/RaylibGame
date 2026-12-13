// magic/tome-join (#2592; closes #2495 (a joined client's tome tab may not see the team's pages)): the team's tome pages are
// the server's. The game hosts (--host; needs a GameNetworkingSockets build, else one SKIP check passes) with RAYLIBGAME_MAGIC=1
// (and not RAYLIBGAME_MAGIC_ALL). bob joins and asks to write First Sight (it costs nothing): the host's Tome_Team has it and
// bob's client hears the set with a higher version. A page whose prerequisite is missing is refused and changes nothing (no
// version bump, nothing sent). The host gives bob the aspects of Wider Sight; bob writes it: the host's tome has it, his
// aspects are spent on the server, and his client hears both pages. dave joins late into bob's team (RAYLIBGAME_HOST_TEAM): he
// has both pages with his join, at bob's version. The clients run in this process, so they don't apply the set to the tome
// (the host's is the real one): the checks read what each client received (what its Tome tab would show).
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "magic.h"
#include "playerrecord.h"
#include "tome.h"
#include "world.h"
#include <algorithm>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (as net/magic-state: a client polled thousands of times a second floods).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27958;
struct State {
    NetClient bob, dave;
    int bobTeam = 0;
    double t0 = 0.0;
    uint32_t versionAfterFirst = 0;
    int pagesSentAfterRefusal = 0, refusedBefore = 0;
    bool skip = false;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
bool Heard(const NetClient& n, const char* page) { return std::find(n.tomePages.begin(), n.tomePages.end(), page) != n.tomePages.end(); }
void UpdateAll() { RealTime(); for (NetClient* n : { &S.bob, &S.dave }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
}

SCENARIO("magic/tome-join") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-magic-tome-join.sav", "--port", std::to_string(kPort) };
    s.env = { { "RAYLIBGAME_MAGIC", "1" }, { "RAYLIBGAME_HOST_TEAM", "bob,dave" } };
    s.timeout = 120.0;
    s.realTime = true; // joins over real sockets
    s.step("bob joins and hears an empty tome with the join", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (the harness has no SKIP verdict: one passing check, said plainly)
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        c.check("magic is on", Magic_Enabled());
        if (S.bob.state == NetClient::State::Idle) {
            // A fresh team of one each (the host's save outlives a run where saves/ persists); dave joins bob's again by the env.
            for (const char* n : { "bob", "dave" }) Teams_CreateSolo(PlayerId_FromName(n), n);
            Tome_Reset(); // (a previous run's pages in a persisted save)
            NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
            S.t0 = c.clock;
        }
        UpdateAll();
        c.waitingFor(TextFormat("bob %s, %d TomePages", NetClient_StateName(S.bob.state), S.bob.tomePageMsgs));
        if (!(Joined(S.bob) && S.bob.tomePageMsgs > 0)) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined with a TomePages after 30 s");
            return false;
        }
        S.bobTeam = Teams_Of(PlayerId_FromName("bob"));
        c.check("bob has a team on the host", S.bobTeam != 0);
        c.eq("his team's tome is empty (the join's set)", (int)S.bob.tomePages.size(), 0);
        c.check("bob asks to write First Sight", NetClient_SendTomeUnlock(S.bob, "first_sight"));
        S.t0 = c.clock;
        return true;
    });
    s.step("the host writes First Sight and bob's client hears it", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor(TextFormat("bob hears first_sight %d, host unlocks %d", (int)Heard(S.bob, "first_sight"), Host_TomeUnlocks()));
        if (!Heard(S.bob, "first_sight")) {
            if (c.clock - S.t0 > 10.0) c.fail("bob didn't hear First Sight within 10 s");
            return false;
        }
        c.check("the host's Tome_Team has it", Tome_Team(S.bobTeam).Has("first_sight"));
        c.eq("bob's client has the host's version", (int)S.bob.tomeVersion, (int)Tome_Team(S.bobTeam).version);
        c.check("the version went up", S.bob.tomeVersion > 0);
        c.lt("s from the request to the answer (sent at once, not on a timer)", c.clock, 2.0); // (#3539) asked on the last step's last frame: this step's clock is the wait
        S.versionAfterFirst = S.bob.tomeVersion;
        // A page that needs one not written (Far Sight needs Wider Sight)
        // is refused: nothing changes, nothing is sent.
        S.refusedBefore = Host_TomeUnlocksRefused();
        S.pagesSentAfterRefusal = Host_TomePagesSent();
        c.check("bob asks for Far Sight (its prerequisite isn't written)", NetClient_SendTomeUnlock(S.bob, "far_sight"));
        S.t0 = c.clock;
        return true;
    });
    s.step("a page that can't be bought is refused and changes nothing", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor(TextFormat("host refusals %d (was %d)", Host_TomeUnlocksRefused(), S.refusedBefore));
        if (Host_TomeUnlocksRefused() <= S.refusedBefore) {
            if (c.clock - S.t0 > 10.0) c.fail("the host didn't count the refused request within 10 s");
            return false;
        }
        if (c.clock - S.t0 < 1.5) return false; // (give a wrong answer time to arrive)
        c.check("the host doesn't have Far Sight", !Tome_Team(S.bobTeam).Has("far_sight"));
        c.eq("the version is unchanged", (int)Tome_Team(S.bobTeam).version, (int)S.versionAfterFirst);
        c.eq("no TomePages was sent for it", Host_TomePagesSent(), S.pagesSentAfterRefusal);
        c.check("bob's client doesn't show it", !Heard(S.bob, "far_sight"));
        // The host gives bob what Wider Sight costs (air 6, light 4, order 2), on the server.
        c.check("aspects given", Host_TestAspect(S.bob.welcome.session, "air", 6.0f) && Host_TestAspect(S.bob.welcome.session, "light", 4.0f) && Host_TestAspect(S.bob.welcome.session, "order", 2.0f));
        c.check("bob asks to write Wider Sight", NetClient_SendTomeUnlock(S.bob, "wider_sight"));
        S.t0 = c.clock;
        return true;
    });
    s.step("Wider Sight is written, its cost spent on the server", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor(TextFormat("bob hears wider_sight %d", (int)Heard(S.bob, "wider_sight")));
        if (!Heard(S.bob, "wider_sight")) {
            if (c.clock - S.t0 > 10.0) c.fail("bob didn't hear Wider Sight within 10 s");
            return false;
        }
        c.check("the host's Tome_Team has both pages", Tome_Team(S.bobTeam).Has("first_sight") && Tome_Team(S.bobTeam).Has("wider_sight"));
        c.check("bob's client hears both", Heard(S.bob, "first_sight") && Heard(S.bob, "wider_sight"));
        c.check("the version went up again", S.bob.tomeVersion > S.versionAfterFirst);
        c.eq("bob's client has the host's version", (int)S.bob.tomeVersion, (int)Tome_Team(S.bobTeam).version);
        NetClient_Connect(S.dave, TextFormat("127.0.0.1:%d", kPort), "dave");
        S.t0 = c.clock;
        return true;
    });
    s.step("dave joins bob's team late and sees both pages with his join", 40.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor(TextFormat("dave %s, %d TomePages", NetClient_StateName(S.dave.state), S.dave.tomePageMsgs));
        if (!(Joined(S.dave) && S.dave.tomePageMsgs > 0)) {
            if (c.clock - S.t0 > 30.0) c.fail("dave not joined with a TomePages after 30 s");
            return false;
        }
        c.eq("dave is in bob's team", Teams_Of(PlayerId_FromName("dave")), S.bobTeam);
        c.check("dave hears First Sight and Wider Sight", Heard(S.dave, "first_sight") && Heard(S.dave, "wider_sight"), TextFormat("%d pages", (int)S.dave.tomePages.size()));
        c.eq("at bob's version", (int)S.dave.tomeVersion, (int)S.bob.tomeVersion);
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        for (NetClient* n : { &S.bob, &S.dave }) NetClient_Disconnect(*n);
        return true;
    });
}
