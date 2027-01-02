// magic/spellbook-team (#2920; the spell grammar #2578): kept spells are the server's. The game hosts (--host; needs a
// GameNetworkingSockets build, else one SKIP check passes); bob and carol join, in one team (RAYLIBGAME_HOST_TEAM).
//   A: bob keeps a spell in the team spellbook: carol's team store has it within 1 s, with bob as its author.
//   B: bob keeps one in his own library: he hears it, carol does not.
//   C: a program that cannot be read is refused and changes nothing.
//   D: carol keeps another spell under the same name in the spellbook (last write wins), then removes it; bob hears both.
// The save and load of both lists are unit tests (SpellLibraryTest).
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "playerrecord.h"
#include "spellhost.h"
#include "spelllibrary.h"
#include "spellgraph.h"
#include "world.h"
#include <algorithm>
#include <string>
#include <thread>

namespace {
// A frame at most every 1/60 s of wall time (as net/team-store).
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 28038; // 27994 is lane 16's; 28038 is unused by the other scenarios
struct State {
    NetClient bob, carol;
    std::string starter;
    int team = 0, step = 0;
    double t0 = 0.0;
    bool skip = false, sent = false;
} S;
void UpdateAll() { RealTime(); for (NetClient* n : { &S.bob, &S.carol }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
bool HasEntry(const NetClient& n, const char* author, const char* name) {
    return n.teamStoreText.find("spell\t" + S.starter + "\t" + author + "\t" + name + "\n") != std::string::npos;
}
}

SCENARIO("magic/spellbook-team") {
    s.tags = { "magic", "factory" }; // "factory": the runner scenario part that carries the magic ones
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-magic-spellbook-team.sav", "--port", std::to_string(kPort) };
    s.env = { { "RAYLIBGAME_HOST_TEAM", "bob,carol" }, { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 120.0;
    s.realTime = true; // joins over real sockets
    s.step("bob and carol join one team", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (#3435: a skip without GNS, a failure with it)
            Scenario_NotListening(c);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            for (const char* n : { "bob", "carol" }) Teams_CreateSolo(PlayerId_FromName(n), n); // (a kept save: fresh teams)
            SpellLibrary_Reset(); // and empty lists
            c.check("spell tables load", SpellHost_EnsureTables());
            S.starter = SpellGraph_Text(SpellGraph_Starter());
            const std::string addr = TextFormat("127.0.0.1:%d", kPort);
            NetClient_Connect(S.bob, addr.c_str(), "bob");
            NetClient_Connect(S.carol, addr.c_str(), "carol");
            S.t0 = c.clock;
        }
        UpdateAll();
        c.waitingFor(TextFormat("bob %s, carol %s", NetClient_StateName(S.bob.state), NetClient_StateName(S.carol.state)));
        S.team = Teams_Of(PlayerId_FromName("bob"));
        if (!(Joined(S.bob) && Joined(S.carol) && S.team && S.team == Teams_Of(PlayerId_FromName("carol")) &&
              S.bob.teamStoreTeam == S.team && S.carol.teamStoreTeam == S.team && S.bob.spellLibraryMsgs > 0)) {
            if (c.clock - S.t0 > 30.0) c.fail("bob and carol not both in one team after 30 s");
            return false;
        }
        return true;
    });
    s.step("A: a spellbook entry reaches the other member within 1 s", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!S.sent) {
            c.check("A: sent", NetClient_SendSpellLibraryEdit(S.bob, 1, 0, "shared", S.starter));
            S.sent = true; S.t0 = c.clock;
        }
        c.waitingFor("carol's team store to hold bob's spell");
        if (!HasEntry(S.carol, "bob", "shared")) return false;
        c.check("A: within 1 s", c.clock - S.t0 <= 1.0, TextFormat("%.2f s", c.clock - S.t0));
        S.sent = false;
        return true;
    });
    s.step("B: bob's own library is his alone", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!S.sent) {
            c.check("B: sent", NetClient_SendSpellLibraryEdit(S.bob, 0, 0, "mine", S.starter));
            S.sent = true; S.t0 = c.clock;
        }
        c.waitingFor("bob's library");
        if (S.bob.spellLibraryText.find("\tbob\tmine\n") == std::string::npos) return false;
        if (c.clock - S.t0 < 1.0) return false; // (time for a wrong send to reach carol)
        c.check("B: carol's library has nothing of it", S.carol.spellLibraryText.empty(), S.carol.spellLibraryText);
        c.check("B: nor the team store", S.carol.teamStoreText.find("\tmine\n") == std::string::npos);
        S.sent = false;
        return true;
    });
    s.step("C: an unreadable program is refused", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!S.sent) {
            c.check("C: sent", NetClient_SendSpellLibraryEdit(S.bob, 1, 0, "broken", "nonsense"));
            S.sent = true;
        }
        c.waitingFor("the refusal");
        if (Host_SpellLibraryRefused() < 1) return false;
        c.eq("C: the spellbook is unchanged", (int)SpellLibrary_Team(S.team).entries.size(), 1);
        S.sent = false;
        return true;
    });
    s.step("D: last write wins, then a removal", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        if (!S.sent) {
            c.check("D: sent", NetClient_SendSpellLibraryEdit(S.carol, 1, 0, "shared", S.starter));
            S.sent = true; S.step = 0;
        }
        c.waitingFor(S.step ? "bob to lose the entry" : "bob to hear carol's write");
        if (S.step == 0) {
            if (!HasEntry(S.bob, "carol", "shared")) return false;
            c.check("D: bob's write is replaced", !HasEntry(S.bob, "bob", "shared"));
            c.check("D: remove sent", NetClient_SendSpellLibraryEdit(S.carol, 1, 1, "shared", ""));
            S.step = 1;
            return false;
        }
        if (S.bob.teamStoreText.find("\tshared\n") != std::string::npos) return false;
        c.eq("D: the spellbook is empty", (int)SpellLibrary_Team(S.team).entries.size(), 0);
        NetClient_Disconnect(S.bob); NetClient_Disconnect(S.carol);
        return true;
    });
}
