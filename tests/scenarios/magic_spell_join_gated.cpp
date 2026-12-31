// magic/spell-join-gated (#2597; the spell grammar #2578, PR F2): a joined player's spells with the tome's gates on. The game hosts
// (--host; needs a GameNetworkingSockets build, else one SKIP check passes) with RAYLIBGAME_MAGIC=1 and NOT RAYLIBGAME_MAGIC_ALL;
// bob joins in this process, in a fresh team with an empty tome.
//   A: the host gives bob a plain wand (the wand recipe is behind the Spellcraft page in tome.txt, so he cannot craft one before
//      it: a give stands in for the craft). With no page written he casts the starter (slot 0, book 0): a Cast result, 12.0 spent.
//   B: he writes First Sight and Spellcraft (the host gives the aspects), then inscribes Self -> Heal into slot 1: a FocusSlot
//      arrives, the host's book has the canonical text, the wand is an instance on the host.
//   C: with 40 health on the server he casts slot 1 of that book: a Cast result, and the server's health rose by Heal's 25.
//   D: an edit that uses Chill (its page is not written) is refused with the tome's text in a chat line; the book is unchanged.
//   E: bob leaves; the host saves and loads the save back (the books cleared in between); bob joins again: he still holds the
//      inscribed wand, the book has both spells, and his client hears both slots with the join.
// The client runs in this process, so it does not mirror the books (the host's table is the real one): the checks read what the
// client received.
#include "scenario.h"
#include "focusbooks.h"
#include "hostserver.h"
#include "magic.h"
#include "netclient.h"
#include "netproto.h"
#include "net.h"
#include "playerrecord.h"
#include "simclock.h"
#include "spellgraph.h"
#include "spellhost.h"
#include "survival.h"
#include "tome.h"
#include "world.h"
#include <algorithm>
#include <cmath>
#include <string>
#include <thread>

namespace {
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27962;
const char* kHeal = "g1/rt@1_4,se@8_4,he@15_4/0.0-1,1.0-2";
const char* kChill = "g1/rt@1_4,to@8_4,ch@15_4/0.0-1,1.0-2";
struct State {
    NetClient bob, bob2;
    double t0 = 0.0;
    bool skip = false, sent = false;
    int phase = 0;
    uint32_t seq = 0, book = 0;
    int casts0 = 0, edits0 = 0, refused0 = 0, slots0 = 0, pagesHeard0 = 0;
    float hp0 = 0.0f;
    std::string heal; // the canonical text the host keeps
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
void Update() { RealTime(); for (NetClient* n : { &S.bob, &S.bob2 }) if (n->state != NetClient::State::Idle) NetClient_Update(*n); }
uint32_t Bob() { return S.bob.welcome.session; }
bool Heard(const NetClient& n, const char* page) { return std::find(n.tomePages.begin(), n.tomePages.end(), page) != n.tomePages.end(); }
// The first answer to request `seq` that is not WindupStarted (popped from bob's results); false: not heard yet.
bool Outcome(uint32_t seq, MsgCastResult& out) {
    while (!S.bob.castResults.empty()) {
        const MsgCastResult m = S.bob.castResults.front();
        S.bob.castResults.pop_front();
        if (m.seq == seq && m.outcome != (uint8_t)NetCastOutcome::WindupStarted) { out = m; return true; }
    }
    return false;
}
}

SCENARIO("magic/spell-join-gated") {
    s.tags = { "magic", "factory" }; // "factory": the runner scenario part that carries the magic ones
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-magic-spell-join-gated.sav", "--port", std::to_string(kPort) };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 240.0;
    s.realTime = true; // joins over real sockets
    s.step("bob joins a fresh team with an empty tome and is given a plain wand", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) { // (#3435: a skip without GNS, a failure with it)
            Scenario_NotListening(c);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            c.check("magic is on", Magic_Enabled());
            Teams_CreateSolo(PlayerId_FromName("bob"), "bob"); // (the host's save outlives a run where saves/ persists)
            Tome_Reset();
            NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
            S.t0 = c.clock;
        }
        Update();
        c.waitingFor(TextFormat("bob %s, %d TomePages", NetClient_StateName(S.bob.state), S.bob.tomePageMsgs));
        if (!(Joined(S.bob) && S.bob.tomePageMsgs > 0)) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined with a TomePages after 30 s");
            return false;
        }
        c.eq("his team's tome is empty", (int)S.bob.tomePages.size(), 0);
        if (Host_ItemCount(Bob(), "wand") < 1) c.check("a plain wand is given", Host_TestGive(Bob(), "wand", 1));
        NetClient_SetLoadout(S.bob, "wand", false, 0);
        S.t0 = c.clock;
        return true;
    });
    s.step("A: the starter casts with no page written", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        if (!S.sent) {
            c.waitingFor(TextFormat("the server to let bob hold the wand (holds '%s')", Host_HeldItem(Bob()).c_str()));
            if (Host_HeldItem(Bob()) != "wand" || c.clock - S.t0 < 1.0) return false;
            Host_TestMagic(Bob(), 100.0f, 0);
            S.casts0 = SpellHost_CastsRun();
            S.seq = NetClient_Cast(S.bob, 0, 0, 0);
            c.check("A: the request goes out", S.seq != 0);
            S.sent = true; S.t0 = c.clock;
            return false;
        }
        MsgCastResult m;
        c.waitingFor("the starter's result");
        if (!Outcome(S.seq, m)) {
            if (c.clock - S.t0 > 10.0) c.fail("no result for the starter within 10 s");
            return false;
        }
        c.eq("A: the starter is cast (no page needed)", (int)m.outcome, (int)NetCastOutcome::Cast);
        c.eq("A: spent 12.0 (tenths)", (int)m.spentTenths, 120);
        c.eq("A: one cast ran on the host", SpellHost_CastsRun(), S.casts0 + 1);
        // B: the pages. First Sight costs nothing; Spellcraft costs order 4, fire 2, life 2.
        c.check("B: aspects given", Host_TestAspect(Bob(), "order", 4.0f) && Host_TestAspect(Bob(), "fire", 2.0f) && Host_TestAspect(Bob(), "life", 2.0f));
        c.check("B: bob asks to write First Sight", NetClient_SendTomeUnlock(S.bob, "first_sight"));
        S.sent = false; S.phase = 0; S.t0 = c.clock;
        return true;
    });
    s.step("B: Spellcraft is written and Self -> Heal inscribed into slot 1", 30.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        if (S.phase == 0) {
            c.waitingFor("bob to hear First Sight");
            if (!Heard(S.bob, "first_sight")) { if (c.clock - S.t0 > 10.0) c.fail("First Sight not heard within 10 s"); return false; }
            c.check("B: bob asks to write Spellcraft", NetClient_SendTomeUnlock(S.bob, "spellcraft"));
            S.phase = 1; S.t0 = c.clock;
            return false;
        }
        if (S.phase == 1) {
            c.waitingFor("bob to hear Spellcraft");
            if (!Heard(S.bob, "spellcraft")) { if (c.clock - S.t0 > 10.0) c.fail("Spellcraft not heard within 10 s"); return false; }
            S.edits0 = Host_FocusEdits(); S.slots0 = S.bob.focusSlotMsgs;
            c.check("B: bob asks to inscribe Self -> Heal into slot 1", NetClient_SendFocusEdit(S.bob, "wand", 0, 1, kHeal));
            S.phase = 2; S.t0 = c.clock;
            return false;
        }
        c.waitingFor(TextFormat("host edits %d (was %d), bob heard %d slots", Host_FocusEdits(), S.edits0, S.bob.focusSlotMsgs - S.slots0));
        if (Host_FocusEdits() <= S.edits0 || S.bob.focusSlotMsgs - S.slots0 < 2) {
            if (c.clock - S.t0 > 10.0) c.fail("the edit was not applied and both slots heard within 10 s");
            return false;
        }
        S.book = S.bob.lastFocusSlot.book;
        c.check("B: the FocusSlot names a book", S.book != 0);
        SpellGraph g; std::string err;
        c.check("B: the program parses here too", SpellGraph_Parse(kHeal, g, &err), err);
        S.heal = SpellGraph_Text(g);
        c.check("B: the host's book has the canonical text in slot 1", !S.heal.empty() && FocusBooks_Get(S.book, 1) == S.heal, FocusBooks_Get(S.book, 1));
        c.check("B: slot 0 keeps the starter", FocusBooks_Get(S.book, 0) == SpellGraph_Text(SpellGraph_Starter()));
        c.check("B: the wand is an instance on the host", Host_HasInstance(Bob(), "wand", Focus_Record(S.book)));
        c.eq("B: no plain wand left", Host_ItemCount(Bob(), "wand"), 0);
        S.phase = 0; S.sent = false; S.t0 = c.clock;
        return true;
    });
    s.step("C: bob casts Heal from slot 1 of the book", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        HostSpellCaster h;
        if (!(Host_SpellCaster(Bob(), h) && h.survival && h.magic)) { c.fail("bob's player is not on the host"); return true; }
        if (!S.sent) {
            c.waitingFor(TextFormat("bob's deck to be ready (%d ms)", SpellHost_WaitMs(Bob(), SimTick())));
            if (SpellHost_WaitMs(Bob(), SimTick()) > 0 || c.clock - S.t0 < 1.0) return false;
            S.bob.cast = CastGate(); // (the first cast's wait is long over; a fresh gate keeps the step free of its timing)
            Host_TestMagic(Bob(), 100.0f, 0);
            h.survival->health = 40.0f;
            S.hp0 = 40.0f;
            S.casts0 = SpellHost_CastsRun();
            S.seq = NetClient_Cast(S.bob, S.book, 1, 0);
            c.check("C: the request goes out", S.seq != 0);
            S.sent = true; S.t0 = c.clock;
            return false;
        }
        MsgCastResult m;
        c.waitingFor("Heal's result");
        if (!Outcome(S.seq, m)) {
            if (c.clock - S.t0 > 10.0) c.fail("no result for Heal within 10 s");
            return false;
        }
        c.eq("C: Heal is cast", (int)m.outcome, (int)NetCastOutcome::Cast);
        c.note(TextFormat("C: outcome %d reason %d spent %d", (int)m.outcome, (int)m.reason, (int)m.spentTenths));
        c.gt("C: it cost mana (tenths)", (double)m.spentTenths, 0.0);
        c.eq("C: one more cast ran", SpellHost_CastsRun(), S.casts0 + 1);
        c.between("C: the server's health rose by Heal's 25", h.survival->health - S.hp0, 24.0, 30.0);
        const FocusDeck* d = SpellHost_Deck(Bob());
        c.check("C: the deck cast from the book's slot 1", d && d->book == S.book && d->slot == 1);
        // D: Chill's page (Cold and Light) is not written.
        S.refused0 = Host_FocusEditsRefused(); S.edits0 = Host_FocusEdits();
        S.bob.chat.clear();
        c.check("D: bob asks to inscribe Chill over slot 1 (a wand has two slots)", NetClient_SendFocusEdit(S.bob, "wand", S.book, 1, kChill));
        S.sent = false; S.t0 = c.clock;
        return true;
    });
    s.step("D: an edit using Chill is refused with the tome's text", 20.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        c.waitingFor(TextFormat("host refusals %d (was %d), chat lines %d", Host_FocusEditsRefused(), S.refused0, (int)S.bob.chat.size()));
        // Bob's chat was cleared when he sent the edit; a quest line can arrive after the refusal line (#5915).
        std::string line;
        for (const auto& m : S.bob.chat)
            if (m.text.find("Inscribing failed") != std::string::npos) { line = m.text; break; }
        if (Host_FocusEditsRefused() <= S.refused0 || line.empty()) {
            if (c.clock - S.t0 > 10.0)
                c.fail(TextFormat("the refusal and its \"Inscribing failed\" chat line did not arrive within 10 s (last chat line: %s)",
                                  S.bob.chat.empty() ? "none" : S.bob.chat.back().text.c_str()));
            return false;
        }
        c.check("D: the chat line says inscribing failed", line.find("Inscribing failed") != std::string::npos, line);
        c.check("D: with the Locked text", line.find("not in your tome yet") != std::string::npos, line);
        c.eq("D: no edit applied", Host_FocusEdits(), S.edits0);
        c.check("D: slot 1 keeps Heal", FocusBooks_Get(S.book, 1) == S.heal);
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        S.phase = 0; S.t0 = c.clock;
        return true;
    });
    s.step("E: after a save and a load of the host the wand still has both spells", 60.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        Update();
        if (S.phase == 0) {
            HostSpellCaster h;
            c.waitingFor("the host to see bob go (his record is written then)");
            if (Host_SpellCaster(Bob(), h)) { if (c.clock - S.t0 > 12.0) c.fail("bob's player is still on the host 12 s after he left"); return false; }
            const bool saved = SaveWorld(c.world);
            FocusBooks_Clear(); // (what a new process starts with: the books must come from the save)
            const bool loaded = saved && LoadWorldSave(c.world);
            if (!c.check("E: saved and loaded", saved && loaded, LastLoadError())) { c.fail("no save round trip"); return true; }
            c.check("E: the loaded save has the book's Heal", FocusBooks_Get(S.book, 1) == S.heal, FocusBooks_Get(S.book, 1));
            c.check("E: and its starter", FocusBooks_Get(S.book, 0) == SpellGraph_Text(SpellGraph_Starter()));
            c.check("E: the team's tome still has Spellcraft", Tome_Team(Teams_Of(PlayerId_FromName("bob"))).Has("spellcraft"));
            NetClient_Connect(S.bob2, TextFormat("127.0.0.1:%d", kPort), "bob");
            S.phase = 1; S.t0 = c.clock;
            return false;
        }
        c.waitingFor(TextFormat("bob again: %s, %d FocusSlots, this run's book heard %d", NetClient_StateName(S.bob2.state), S.bob2.focusSlotMsgs, (int)S.bob2.focusBooksHeard.count(S.book)));
        // (#3050) the join sends every book bob holds, older runs' too (#3060): wait for this run's, not for any two messages.
        if (!(Joined(S.bob2) && S.bob2.focusSlotMsgs >= 2 && S.bob2.focusBooksHeard.count(S.book) != 0)) {
            if (c.clock - S.t0 > 40.0) c.fail("bob did not join again and hear this run's book within 40 s");
            return false;
        }
        const uint32_t again = S.bob2.welcome.session;
        c.check("E: bob still holds the inscribed wand", Host_HasInstance(again, "wand", Focus_Record(S.book)));
        // (#3050) a host save that outlives a run (the runner's saves/ persists) leaves bob's older inscribed wands in his record:
        // the join sends every book he holds, so the last one heard is not necessarily this run's. This run's must be among them.
        c.check("E: his client heard the book", S.bob2.focusBooksHeard.count(S.book) != 0, TextFormat("last heard %u, wanted %u", S.bob2.lastFocusSlot.book, S.book));
        c.check("E: a join starts with a fresh deck", SpellHost_Deck(again) == nullptr);
        NetClient_Disconnect(S.bob2);
        return true;
    });
}
