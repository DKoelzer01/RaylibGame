// magic/focus-inscribe (#2595; the spell grammar #2578, PR E): a joined player inscribes a spell into a focus and the server keeps
// the program. The game hosts (--host; needs a GameNetworkingSockets build, else one SKIP check passes) with RAYLIBGAME_MAGIC=1
// (and not RAYLIBGAME_MAGIC_ALL). bob holds a plain wand and asks to inscribe Chill (locked behind a tome page): refused with
// a chat line, no book, the wand stays plain. He then asks for Burn in slot 1: the plain wand becomes an inscribed copy with a
// new book (slot 0 keeps the starter), the host's book holds the canonical text, and bob's client hears the FocusSlot for it
// (and for the starter, with the inventory delta). A second edit of the same copy clears the slot and keeps the item. The
// clients run in this process, so they don't mirror (the host's table is the real one): the checks read what the client received.
#include "scenario.h"
#include "hostserver.h"
#include "netclient.h"
#include "net.h"
#include "magic.h"
#include "focusbooks.h"
#include "spellgraph.h"
#include "world.h"
#include <algorithm>
#include <string>
#include <thread>

namespace {
void RealTime() {
    static double next = 0.0;
    const double now = GetTime(); // wall-clock: real-time pacing of a socket client
    if (next > now) std::this_thread::sleep_for(std::chrono::duration<double>(next - now));
    next = std::max(now, next) + 1.0 / 60.0;
}
constexpr uint16_t kPort = 27959;
const char* kBurn = "g1/rt@1_4,to@8_4,bu@15_4/0.0-1,1.0-2";
const char* kChill = "g1/rt@1_4,to@8_4,ch@15_4/0.0-1,1.0-2";
struct State {
    NetClient bob;
    double t0 = 0.0;
    int wands0 = 0, refusedBefore = 0, editsBefore = 0, slotsHeardBefore = 0;
    uint32_t book = 0;
    bool skip = false;
} S;
bool Joined(const NetClient& n) { return n.state == NetClient::State::Joined; }
}

SCENARIO("magic/focus-inscribe") {
    s.tags = { "multiplayer", "net" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-magic-focus-inscribe.sav", "--port", std::to_string(kPort) };
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 120.0;
    s.realTime = true; // joins over real sockets
    s.step("bob joins and is given a plain wand; a locked spell is refused", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        if (!Host_Listening()) {
            c.check("SKIP: not listening (a build without GameNetworkingSockets)", true);
            S.skip = true; return true;
        }
        if (S.bob.state == NetClient::State::Idle) {
            FocusBooks_Clear();
            NetClient_Connect(S.bob, TextFormat("127.0.0.1:%d", kPort), "bob");
            S.t0 = c.clock;
        }
        RealTime(); NetClient_Update(S.bob);
        c.waitingFor(TextFormat("bob %s", NetClient_StateName(S.bob.state)));
        if (!Joined(S.bob)) {
            if (c.clock - S.t0 > 30.0) c.fail("bob not joined after 30 s");
            return false;
        }
        // (#2832) the host's save outlives a run where saves/ persists, so a run that failed after the give leaves bob a plain wand:
        // give one only when he has none, and count the others relative to what he holds then.
        if (Host_ItemCount(S.bob.welcome.session, "wand") < 1) c.check("a plain wand is given", Host_TestGive(S.bob.welcome.session, "wand", 1));
        S.wands0 = Host_ItemCount(S.bob.welcome.session, "wand");
        c.check("bob holds a plain wand", S.wands0 >= 1);
        S.refusedBefore = Host_FocusEditsRefused();
        c.check("bob asks to inscribe Chill (locked)", NetClient_SendFocusEdit(S.bob, "wand", 0, 1, kChill));
        S.t0 = c.clock;
        return true;
    });
    s.step("the refusal changes nothing", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.bob);
        c.waitingFor(TextFormat("host refusals %d (was %d)", Host_FocusEditsRefused(), S.refusedBefore));
        if (Host_FocusEditsRefused() <= S.refusedBefore) {
            if (c.clock - S.t0 > 10.0) c.fail("the host didn't count the refused edit within 10 s");
            return false;
        }
        c.eq("no book made", FocusBooks_Count(), 0);
        c.eq("the wand is still plain", Host_ItemCount(S.bob.welcome.session, "wand"), S.wands0);
        S.editsBefore = Host_FocusEdits();
        S.slotsHeardBefore = S.bob.focusSlotMsgs;
        c.check("bob asks to inscribe Burn into slot 1", NetClient_SendFocusEdit(S.bob, "wand", 0, 1, kBurn));
        S.t0 = c.clock;
        return true;
    });
    s.step("the plain wand becomes an inscribed copy with a book", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.bob);
        c.waitingFor(TextFormat("host edits %d (was %d), bob heard %d slots", Host_FocusEdits(), S.editsBefore, S.bob.focusSlotMsgs - S.slotsHeardBefore));
        if (S.bob.focusSlotMsgs - S.slotsHeardBefore < 2) {
            if (c.clock - S.t0 > 10.0) c.fail("bob didn't hear both slots of the new book within 10 s");
            return false;
        }
        c.eq("the host applied one edit", Host_FocusEdits(), S.editsBefore + 1);
        c.eq("one book", FocusBooks_Count(), 1);
        S.book = 1;
        c.check("slot 0 keeps the starter", FocusBooks_Get(S.book, 0) == SpellGraph_Text(SpellGraph_Starter()));
        c.check("slot 1 holds Burn", FocusBooks_Get(S.book, 1) == kBurn);
        c.eq("one plain wand became the copy", Host_ItemCount(S.bob.welcome.session, "wand"), S.wands0 - 1);
        c.check("bob holds the inscribed copy", Host_HasInstance(S.bob.welcome.session, "wand", Focus_Record(S.book)));
        S.editsBefore = Host_FocusEdits();
        S.slotsHeardBefore = S.bob.focusSlotMsgs;
        c.check("bob clears slot 1", NetClient_SendFocusEdit(S.bob, "wand", S.book, 1, ""));
        S.t0 = c.clock;
        return true;
    });
    s.step("clearing a slot keeps the item", 15.0, [](ScenarioCtx& c) {
        if (S.skip) return true;
        RealTime(); NetClient_Update(S.bob);
        c.waitingFor(TextFormat("host edits %d (was %d)", Host_FocusEdits(), S.editsBefore));
        if (Host_FocusEdits() <= S.editsBefore) {
            if (c.clock - S.t0 > 10.0) c.fail("the host didn't apply the clear within 10 s");
            return false;
        }
        c.check("slot 1 is empty", FocusBooks_Get(S.book, 1).empty());
        c.check("bob still holds the copy", Host_HasInstance(S.bob.welcome.session, "wand", Focus_Record(S.book)));
        c.eq("the transport refused no send", Net_SendFailures(), 0);
        NetClient_Disconnect(S.bob);
        return true;
    });
}
