// net/skill-slot (#3377): the host keeps each player's keystone slots. The game hosts (--host; needs a
// GameNetworkingSockets build, else one SKIP check passes) with a small table of its own (a combat skill with a duellist
// keystone, an unlearnt reaver keystone and a passive keen) and bob joins over real sockets. The host gives him a rank of
// duellist and of keen, and he hears them. Slotting with no camp, bed or bench nearby is refused; with a campfire at his
// feet it goes through: the host slots it, its effect counts in his stat multiplier and the state comes back to him. Two
// more requests are refused (a passive is no keystone, an unlearnt perk is not learnt) and unslotting takes the effect away.
// Last, a retraining request (#5648) takes his manual and both ranks, on the host and on his side.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "skills.h"
#include "skillplay.h"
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
constexpr uint16_t kPort = 27961;
// The table for the run (loaded before bob connects, the real one back at the end): one combat skill, a duellist keystone
// worth 0.20 of blade_damage a rank, an unlearnt reaver keystone of the same family and a passive keen (rank 3).
const char* const kTable =
    "skill blades \"Blades\" combat\n"
    "perk duellist blades 1 1 1 \"Duellist\" \"x\"\n"
    "kind duellist keystone\n"
    "effect duellist blade_damage 0.20\n"
    "perk reaver blades 1 1 1 \"Reaver\" \"y\"\n"
    "kind reaver keystone\n"
    "perk keen blades 1 1 3 \"Keen\" \"z\"\n";
struct State {
    NetClient bob;
    double t0 = 0.0;      // when the join began
    double sentAt = -1.0; // when this step's request went out (-1: not yet)
    bool skip = false;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void UpdateAll() { RealTime(); if (S.bob.state != NetClient::State::Idle) NetClient_Update(S.bob); }
bool SlottedOnBob(const std::string& perk) {
    for (int l = 0; l < 2; ++l)
        if (std::find(S.bob.skills.slotted[l].begin(), S.bob.skills.slotted[l].end(), perk) != S.bob.skills.slotted[l].end()) return true;
    return false;
}
}

SCENARIO("net/skill-slot") {
    s.tags = { "multiplayer", "net", "skills" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-net-skill-slot.sav", "--port", std::to_string(kPort) };
    s.timeout = 120.0;
    s.realTime = true; // joins over real sockets
    s.step("bob joins", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Skills_LoadText(kTable)) { c.fail("the test's skill table didn't load"); return true; } // (before bob connects: the host reads it)
        if (!Host_Listening()) { // (#3435: a skip without GNS, a failure with it)
            Scenario_NotListening(c);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
            S.t0 = c.clock;
        }
        UpdateAll();
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (!Joined(S.bob)) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        const uint32_t sid = S.bob.welcome.session;
        c.check("the host gives him a rank of duellist and of keen", Host_TestPerk(sid, "duellist", 1) && Host_TestPerk(sid, "keen", 1));
        S.t0 = c.clock;
        return true;
    });
    s.step("bob hears the ranks", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        UpdateAll();
        c.waitingFor("bob's ranks of duellist and keen");
        if (S.bob.skills.ranks["duellist"] != 1 || S.bob.skills.ranks["keen"] != 1) {
            if (c.clock - S.t0 > 10.0) c.fail("bob didn't hear his ranks within 10 s");
            return false;
        }
        c.eq("bob's duellist rank", S.bob.skills.ranks["duellist"], 1);
        c.eq("bob's keen rank", S.bob.skills.ranks["keen"], 1);
        return true;
    });
    s.step("no station nearby: the slot is refused", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        const uint32_t sid = S.bob.welcome.session;
        if (S.sentAt < 0.0) { // (once: the request goes out, then 1.5 s of frames for the answer)
            NetClient_SkillSlot(S.bob, "duellist", true);
            S.sentAt = c.clock;
            return false;
        }
        UpdateAll();
        if (Host_SkillSlotsRefused() < 1 && c.clock - S.sentAt < 8.0) { // poll for the refusal, then fall through to the checks
            c.waitingFor("the refusal");
            return false;
        }
        if (Host_SkillSlotsRefused() < 1) c.note(TextFormat("after %.1f s: %d refusals (want 1), %d slotted", c.clock - S.sentAt, Host_SkillSlotsRefused(), Host_SkillSlots()));
        c.eq("slot refused: no station", Host_SkillSlotsRefused(), 1);
        c.check("nothing slotted on the host", Host_TestSlotted(sid).empty());
        S.sentAt = -1.0;
        return true;
    });
    s.step("a campfire at his feet: the keystone goes in, and back to bob", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        const uint32_t sid = S.bob.welcome.session;
        if (S.sentAt < 0.0) { // (once: the campfire, then the request)
            if (!c.check("a campfire part at bob's feet", Host_TestStationBeside(c.world, sid))) return true;
            NetClient_SkillSlot(S.bob, "duellist", true);
            S.sentAt = c.clock;
            return false;
        }
        UpdateAll();
        c.waitingFor(TextFormat("slots %d, bob slotted", Host_SkillSlots()));
        if (Host_SkillSlots() != 1 || !SlottedOnBob("duellist")) {
            if (c.clock - S.sentAt > 10.0) c.fail("the slot didn't reach the host and bob within 10 s");
            return false;
        }
        c.check("host has the keystone slotted", Host_TestSlotted(sid).find("keystone_slot combat duellist") != std::string::npos);
        c.near("the stat effect applies on the host", Host_TestSkillStat(sid, "blade_damage"), 1.2, 1e-6);
        c.check("bob hears the keystone slotted", SlottedOnBob("duellist"));
        S.sentAt = -1.0;
        return true;
    });
    s.step("a passive and an unlearnt keystone are refused", 10.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        if (S.sentAt < 0.0) { // (once: both requests out, then 1.5 s of frames for the answers)
            NetClient_SkillSlot(S.bob, "keen", true);   // (not a keystone)
            NetClient_SkillSlot(S.bob, "reaver", true); // (not learnt)
            S.sentAt = c.clock;
            return false;
        }
        UpdateAll();
        if (Host_SkillSlotsRefused() < 3 && c.clock - S.sentAt < 8.0) { // poll for both refusals, then fall through to the checks
            c.waitingFor("the two refusals");
            return false;
        }
        if (Host_SkillSlotsRefused() < 3) c.note(TextFormat("after %.1f s: %d refusals (want 3), %d slotted", c.clock - S.sentAt, Host_SkillSlotsRefused(), Host_SkillSlots()));
        c.eq("both refused", Host_SkillSlotsRefused(), 3);
        c.eq("still one slot used", Host_SkillSlots(), 1);
        S.sentAt = -1.0;
        return true;
    });
    s.step("unslotting takes the effect away", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        const uint32_t sid = S.bob.welcome.session;
        if (S.sentAt < 0.0) {
            NetClient_SkillSlot(S.bob, "duellist", false);
            S.sentAt = c.clock;
            return false;
        }
        UpdateAll();
        c.waitingFor(TextFormat("slots %d", Host_SkillSlots()));
        if (Host_SkillSlots() != 2) {
            if (c.clock - S.sentAt > 10.0) c.fail("the unslot didn't reach the host within 10 s");
            return false;
        }
        c.near("effect gone on the host", Host_TestSkillStat(sid, "blade_damage"), 1.0, 1e-6);
        S.sentAt = -1.0;
        return true;
    });
    s.step("a retraining manual gives the tree back, on the host and on bob", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        const uint32_t sid = S.bob.welcome.session;
        if (S.sentAt < 0.0) {
            if (!c.check("a manual into bob's inventory on the host", Host_TestGive(sid, "retraining_manual", 1))) return true;
            NetClient_SkillSpend(S.bob, std::string(kSkillRetrainPrefix) + "blades");
            S.sentAt = c.clock;
            return false;
        }
        UpdateAll();
        c.waitingFor("bob's ranks to go");
        if (S.bob.skills.ranks.count("duellist") || S.bob.skills.ranks.count("keen")) {
            if (c.clock - S.sentAt > 10.0) c.fail("the retraining didn't reach bob within 10 s");
            return false;
        }
        c.check("the host's ranks are gone", Host_TestSkillStat(sid, "blade_damage") == 1.0 && !Host_TestGive(sid, "retraining_manual", -1));
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        Skills_Load("resources/data/skills.txt"); // (the real table back for whatever runs after this scenario)
        return true;
    });
}
