#include "netguard.h"

#include <algorithm>
#include <cstdio>

// See netguard.h (#349).
namespace {
struct Limit { double rate, burst; }; // messages a second, and how many may come at once
constexpr double kKickAt = 40.0;      // violations (decaying one a second)
// What a client may send. Inputs: 60 packets a second at most (one a sim step), double for catch-up after a hitch.
Limit LimitOf(NetMsg k) {
    switch (k) {
        case NetMsg::Hello: return { 0.2, 2 };
        case NetMsg::Ping: return { 4, 8 };
        case NetMsg::Input: return { 130, 240 };
        case NetMsg::Chat: return { 1.5, 6 };
        case NetMsg::VoiceChat: return { 60, 120 };  // (#3134: 50 frames a second while push-to-talk is held)
        case NetMsg::Loadout: return { 10, 20 };
        case NetMsg::EditRequest: return { 30, 60 };  // (#329 has its own stroke budget behind this)
        case NetMsg::PartRequest: return { 30, 60 };  // (#330 likewise)
        case NetMsg::SyncWant: return { 0.2, 3 };     // (#776) once a join (its bitmask: 4096 bytes is 32k entries)
        case NetMsg::Resync: return { 0.1, 3 };       // (#3699) /resync, or the client's own timer (600 s); each costs an encode of every region
        case NetMsg::AnimalHit: return { 10, 20 };    // (#334; a swing cooldown is checked behind this)
        case NetMsg::UseItem: return { 4, 8 };        // (#337: eating, a canister, a cell)
        case NetMsg::Study: return { 1, 3 };          // (#5327: one per 3 s hold; the server's own cooldown is behind this)
        case NetMsg::RiftRequest: return { 2, 4 };    // (#3859: E at a rift end)
        case NetMsg::RitualRequest: return { 2, 4 };  // (#5443: a click on Start)
        case NetMsg::GlyphCast: return { 2, 4 };      // (#5443: a click on Cast; the client waits for the answer)
        case NetMsg::Recruit: return { 2, 4 };        // (#5576: an E press at a survivor)
        case NetMsg::BedUse: return { 2, 4 };         // (#800: a right-click on a bed)
        case NetMsg::CraftRequest: return { 4, 10 };  // (#338: a click, or a few)
        case NetMsg::AssembleRequest: return { 4, 10 }; // (#5589: an Assemble click)
        case NetMsg::MachineAction: return { 8, 20 };  // (#332: clicks in a machine screen, I / O, watch on open and close)
        case NetMsg::PlantAction: return { 10, 20 };   // (#335: a fell (bushes and stones fall in one swing), I / O on farmland; the fell rate is checked behind this)
        case NetMsg::DropItems: return { 6, 12 };     // (#865: Q drops one per press, a click outside the window a stack)
        case NetMsg::CreativeGive: return { 8, 20 };  // (#866: Catalog clicks and middle-clicks, a drag across the Catalog)
        case NetMsg::SkillSpend: return { 2, 6 };    // (#920: Learn clicks on the Skills tab)
        case NetMsg::SkillSlot: return { 2, 6 };     // (#3377: Slot and Unslot clicks on the Skills tab)
        case NetMsg::GearBench: return { 2, 6 };     // (#3353: a salvage or bench click)
        case NetMsg::ArmourOp: return { 2, 6 };      // (#3345: a click on an armour slot)
        case NetMsg::BeltResync: return { 2, 8 };    // (#1735: a client asks at most once a second per plot; a few plots at once)
        case NetMsg::MapPin: return { 4, 12 };       // (#1886: clicks on the full map, right clicks removing pins)
        case NetMsg::ResearchQueue: return { 4, 12 }; // (#1886: research tab clicks, Up and Remove)
        case NetMsg::SetGem: return { 2, 6 }; // (#1219, #2649: a click in the gem screen; it was missing, so every SetGem was dropped)
        case NetMsg::BakeWant: return { 0.2, 2 };    // (#998) once a join, when its erosion cache is not the server's
        case NetMsg::TomeUnlock: return { 1, 3 };    // (#2592: a click on a tome page)
        case NetMsg::ResearchSpend: return { 2, 6 }; // (#5327: a click; the host's reach/page checks are behind it)
        case NetMsg::FocusEdit: return { 2, 6 };     // (#2595: an inscription click)
        case NetMsg::SpellLibraryEdit: return { 2, 6 }; // (#2920: a keep or remove click)
        case NetMsg::Fire: return { 4, 8 };          // (#1222: a throw or shot every 0.6 s; the server's cooldown is checked behind this)
        case NetMsg::CastRequest: return { 6, 12 };  // (#2597: a cast press; the client's gate sends far fewer, the deck's Busy is checked behind this)
        case NetMsg::BarterRequest: return { 2, 6 }; // (#3781) a barter click
        case NetMsg::TradeRequest: return { 2, 6 }; // (#4032) a trade command, as a gear bench op
        case NetMsg::ForgeAction: return { 10, 24 }; // (#1613) a stroke a click, a few a second; the host's stroke queue and cap are checked behind this
        case NetMsg::PickupRules: return { 4, 8 };   // (#5637: a change of the rules; the client sends at most two a second)
        case NetMsg::InvLayout: return { 2, 6 };    // (#6929: a whole cell layout, up to two a second while mining (the 0.5 s debounce in SyncInvLayout))
        case NetMsg::Bye: return { 1, 2 };
        default: return { 0, 0 };                    // a server-to-client kind, or unknown: never from a client
    }
}
}

NetGuard::NetGuard() { for (int i = 0; i < kGuardKinds; ++i) { tokens[i] = -1.0; tokenTime[i] = 0.0; } }

GuardVerdict NetGuard_Violation(NetGuard& g, double now) {
    if (g.last >= 0.0) g.violations = std::max(0.0, g.violations - (now - g.last)); // (decay, also when no message)
    g.last = std::max(g.last, now);
    g.violations += 1.0; ++g.dropped;
    return g.violations > kKickAt ? GuardVerdict::Kick : GuardVerdict::Drop;
}

GuardVerdict NetGuard_Admit(NetGuard& g, NetMsg kind, size_t bytes, bool wellFormed, double now, std::string& why) {
    now = std::max(now, g.last); // (#5403: arrival times; never backwards, so no time is refilled twice)
    const double dt = g.last < 0.0 ? 0.0 : now - g.last;
    g.violations = std::max(0.0, g.violations - dt);
    g.last = now;
    const int k = (int)kind;
    const Limit lim = (k >= 0 && k < kGuardKinds) ? LimitOf(kind) : Limit{ 0, 0 };
    auto bad = [&](const char* w) { why = w; g.violations += 1.0; ++g.dropped; return g.violations > kKickAt ? GuardVerdict::Kick : GuardVerdict::Drop; };
    const size_t cap = kind == NetMsg::InvLayout ? kGuardMaxInvLayoutBytes : kGuardMaxBytes;
    if (bytes > cap) return bad("oversized message");
    if (lim.burst <= 0.0) return bad("a message kind clients don't send");
    if (!wellFormed) return bad("malformed message");
    double& t = g.tokens[k];
    t = t < 0.0 ? lim.burst : std::min(lim.burst, t + std::max(0.0, now - g.tokenTime[k]) * lim.rate); // (since this kind's last top-up)
    g.tokenTime[k] = now;
    if (t < 1.0) return bad("too many messages");
    t -= 1.0;
    return GuardVerdict::Accept;
}

// --test-net-guard: a normal client never trips it; floods, oversized, unexpected and garbage messages are dropped and,
// kept up, end in a kick; a short burst (a hitch) passes; violations wear off.
bool NetGuard_Test() {
    bool ok = true;
    auto check = [&](bool c, const char* what) { if (!c) { printf("bench: net guard: %s FAILED\n", what); ok = false; } };
    std::string why;
    { // 60 s of a normal client: 60 input packets, 1 ping a second, a chat line every 5 s, a loadout change every 10 s
        NetGuard g; int dropped = 0;
        for (int f = 0; f < 3600; ++f) {
            const double t = f / 60.0;
            dropped += NetGuard_Admit(g, NetMsg::Input, 180, true, t, why) != GuardVerdict::Accept;
            if (f % 60 == 0) dropped += NetGuard_Admit(g, NetMsg::Ping, 20, true, t, why) != GuardVerdict::Accept;
            if (f % 300 == 0) dropped += NetGuard_Admit(g, NetMsg::Chat, 60, true, t, why) != GuardVerdict::Accept;
            if (f % 600 == 0) dropped += NetGuard_Admit(g, NetMsg::Loadout, 30, true, t, why) != GuardVerdict::Accept;
        }
        check(dropped == 0, "a normal client is never dropped");
    }
    { // a 0.5 s hitch: the client's 30 queued input packets arrive at once
        NetGuard g; int dropped = 0;
        for (int f = 0; f < 60; ++f) NetGuard_Admit(g, NetMsg::Input, 180, true, f / 60.0, why);
        for (int i = 0; i < 30; ++i) dropped += NetGuard_Admit(g, NetMsg::Input, 180, true, 1.5, why) != GuardVerdict::Accept;
        check(dropped == 0, "a hitch's burst of inputs passes");
    }
    { // chat flood: 20 lines a second
        NetGuard g; int dropped = 0; bool kicked = false; double kickAt = -1.0;
        for (int i = 0; i < 400 && !kicked; ++i) {
            const GuardVerdict v = NetGuard_Admit(g, NetMsg::Chat, 40, true, i / 20.0, why);
            dropped += v != GuardVerdict::Accept; if (v == GuardVerdict::Kick) { kicked = true; kickAt = i / 20.0; }
        }
        check(dropped > 0 && kicked && kickAt > 1.0, "a chat flood is dropped, then kicked (not at once)");
        printf("bench: net guard: a 20/s chat flood: kicked after %.1f s\n", kickAt);
    }
    { // garbage: oversized, a server-only kind, malformed
        NetGuard g;
        check(NetGuard_Admit(g, NetMsg::Input, 10000, true, 0.0, why) == GuardVerdict::Drop && why == "oversized message", "oversized dropped");
        check(NetGuard_Admit(g, NetMsg::PlayerState, 40, true, 0.1, why) == GuardVerdict::Drop, "a server-only kind from a client dropped");
        { NetGuard sg; std::string w; check(NetGuard_Admit(sg, NetMsg::SetGem, 80, true, 0.0, w) == GuardVerdict::Accept, "a client's SetGem admitted (#2649)"); }
        check(NetGuard_Admit(g, NetMsg::Input, 40, false, 0.2, why) == GuardVerdict::Drop && why == "malformed message", "malformed dropped");
        bool kicked = false;
        for (int i = 0; i < 200 && !kicked; ++i) kicked = NetGuard_Admit(g, (NetMsg)kGuardKinds, 8, false, 0.3 + i * 0.01, why) == GuardVerdict::Kick;
        check(kicked, "a stream of garbage is kicked");
    }
    { // violations wear off: 30 bad messages, a minute of quiet, 30 more: no kick
        NetGuard g; bool kicked = false;
        for (int i = 0; i < 30; ++i) kicked |= NetGuard_Admit(g, NetMsg::PlayerState, 40, true, i * 0.01, why) == GuardVerdict::Kick;
        for (int i = 0; i < 30; ++i) kicked |= NetGuard_Admit(g, NetMsg::PlayerState, 40, true, 60.0 + i * 0.01, why) == GuardVerdict::Kick;
        check(!kicked, "violations decay");
    }
    printf("bench: net guard (#349): normal play, a hitch, a chat flood, garbage, decay -> %s\n", ok ? "PASS" : "FAIL");
    return ok;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2597): the cast request's bucket, and the table's head-room ----
#include <gtest/gtest.h>
#include "machineact.h" // kCrankSendEvery

TEST(NetGuardCast, ThirtyRequestsInASecondAdmitAtMostTwelveAndNeverKick) {
    NetGuard g; std::string why;
    int admitted = 0; bool kicked = false;
    for (int i = 0; i < 30; ++i) { // (all within one frame: the burst, no refill)
        const GuardVerdict v = NetGuard_Admit(g, NetMsg::CastRequest, 18, true, 10.0, why);
        admitted += v == GuardVerdict::Accept; kicked |= v == GuardVerdict::Kick;
    }
    EXPECT_EQ(admitted, 12) << "the burst";
    EXPECT_FALSE(kicked) << "18 drops are far from the kick";
    EXPECT_EQ(g.dropped, 18u);
    EXPECT_EQ(why, "too many messages");
}

TEST(NetGuardCast, RefillsSixASecond) {
    NetGuard g; std::string why;
    for (int i = 0; i < 12; ++i) EXPECT_EQ(NetGuard_Admit(g, NetMsg::CastRequest, 18, true, 0.0, why), GuardVerdict::Accept);
    EXPECT_EQ(NetGuard_Admit(g, NetMsg::CastRequest, 18, true, 0.0, why), GuardVerdict::Drop);
    int admitted = 0;
    for (int i = 0; i < 20; ++i) admitted += NetGuard_Admit(g, NetMsg::CastRequest, 18, true, 1.0, why) == GuardVerdict::Accept;
    EXPECT_EQ(admitted, 6) << "one second later: six more";
}

TEST(NetGuardCast, MalformedIsAViolationAndServerKindsAreRefused) {
    NetGuard g; std::string why;
    EXPECT_EQ(NetGuard_Admit(g, NetMsg::CastRequest, 18, false, 0.0, why), GuardVerdict::Drop);
    EXPECT_EQ(why, "malformed message");
    EXPECT_DOUBLE_EQ(g.violations, 1.0);
    EXPECT_EQ(NetGuard_Admit(g, NetMsg::CastResult, 16, true, 0.1, why), GuardVerdict::Drop) << "the server's kind, from a client";
    EXPECT_EQ(why, "a message kind clients don't send");
    EXPECT_EQ(NetGuard_Admit(g, NetMsg::SpellFx, 52, true, 0.2, why), GuardVerdict::Drop);
    // slot 6 does not parse: the host's NetWellFormed is what feeds `wellFormed`
    NetWriter w; NetWrite(w, MsgCastRequest{ 1, 0, 6, 0 });
    EXPECT_FALSE(NetWellFormed(w.bytes));
    NetWriter ok; NetWrite(ok, MsgCastRequest{ 1, 0, 5, 0 });
    EXPECT_TRUE(NetWellFormed(ok.bytes));
}

TEST(NetGuardCast, ArmourOpIsClientSentAndBurstLimited) {
    NetGuard g; std::string why;
    int admitted = 0;
    for (int i = 0; i < 6; ++i) admitted += NetGuard_Admit(g, NetMsg::ArmourOp, 20, true, 0.0, why) == GuardVerdict::Accept;
    EXPECT_EQ(admitted, 6) << "the burst";
    EXPECT_EQ(NetGuard_Admit(g, NetMsg::ArmourOp, 20, true, 0.0, why), GuardVerdict::Drop);
    EXPECT_EQ(why, "too many messages");
    NetGuard wg; std::string why2;
    EXPECT_EQ(NetGuard_Admit(wg, NetMsg::ArmourWorn, 40, true, 0.0, why2), GuardVerdict::Drop);
    EXPECT_EQ(why2, "a message kind clients don't send");
}

TEST(NetGuardCast, ResearchSpendIsClientSentAndBurstLimited) {
    NetGuard g; std::string why;
    int admitted = 0;
    for (int i = 0; i < 6; ++i) admitted += NetGuard_Admit(g, NetMsg::ResearchSpend, 20, true, 0.0, why) == GuardVerdict::Accept;
    EXPECT_EQ(admitted, 6) << "the burst";
    EXPECT_EQ(NetGuard_Admit(g, NetMsg::ResearchSpend, 20, true, 0.0, why), GuardVerdict::Drop);
    EXPECT_EQ(why, "too many messages");
}
TEST(NetGuardCast, LeyGridIsHostToClientOnly) { // (#6727) LimitOf's default {0,0}: a client-sent LeyGrid is dropped
    EXPECT_EQ((int)NetMsg::LeyGrid, 107);
    NetGuard g; std::string why;
    EXPECT_EQ(NetGuard_Admit(g, NetMsg::LeyGrid, 17, true, 0.0, why), GuardVerdict::Drop);
    EXPECT_EQ(why, "a message kind clients don't send");
}

TEST(NetGuardCast, TheTableHoldsEveryKind) {
    EXPECT_LE((int)NetMsg::Count, kGuardKinds - 8);
    EXPECT_EQ((int)NetMsg::SkillSlot, 65);
    EXPECT_EQ((int)NetMsg::GearBench, 66);
    EXPECT_EQ((int)NetMsg::TradeRequest, 71); EXPECT_EQ((int)NetMsg::TradeResult, 72); // (#4032)
    EXPECT_EQ((int)NetMsg::VoiceChat, 87);                                                     // (#3134)
    EXPECT_EQ((int)NetMsg::Wallet, 100);                                                       // (#5643)
    EXPECT_EQ((int)NetMsg::InvLayout, 108);                                                    // (#6929)
    EXPECT_EQ((int)NetMsg::SpellLibraryEdit, 110);                                             // (#2920)
    EXPECT_EQ((int)NetMsg::SpellLibrary, 111);                                                 // (#2920)
}

TEST(NetGuardCrank, HoldingACrankForTwoMinutesIsNeverDropped) { // (#1311)
    NetGuard g; std::string why;
    for (int i = 0; i * kCrankSendEvery < 120.0; ++i)
        ASSERT_EQ(NetGuard_Admit(g, NetMsg::MachineAction, 24, true, i * kCrankSendEvery, why), GuardVerdict::Accept) << i << ": " << why;
    EXPECT_EQ(g.dropped, 0u);
}

TEST(NetGuardInvLayout, LargeLayoutAdmittedButOversizeDropped) {
    { // a large layout passes under the InvLayout cap
        NetGuard g; std::string why;
        EXPECT_EQ(NetGuard_Admit(g, NetMsg::InvLayout, 20000, true, 0.0, why), GuardVerdict::Accept);
    }
    { // past the InvLayout cap is dropped
        NetGuard g; std::string why;
        EXPECT_EQ(NetGuard_Admit(g, NetMsg::InvLayout, kGuardMaxInvLayoutBytes + 1, true, 0.0, why), GuardVerdict::Drop);
        EXPECT_EQ(why, "oversized message");
    }
    { // the generic cap still applies to other kinds
        NetGuard g; std::string why;
        EXPECT_EQ(NetGuard_Admit(g, NetMsg::Input, 5000, true, 0.0, why), GuardVerdict::Drop);
        EXPECT_EQ(why, "oversized message");
    }
}

TEST(NetGuardVoice, FiftyFramesASecondPassAndAFloodIsCutThenKicked) {
    NetGuard g; std::string why;
    for (int i = 0; i < 500; ++i) ASSERT_EQ(NetGuard_Admit(g, NetMsg::VoiceChat, 72, true, i * 0.02, why), GuardVerdict::Accept) << i;
    NetGuard f; int admitted = 0; bool kicked = false;
    for (int i = 0; i < 200; ++i) {
        const GuardVerdict v = NetGuard_Admit(f, NetMsg::VoiceChat, 410, true, 1.0, why);
        admitted += v == GuardVerdict::Accept; kicked |= v == GuardVerdict::Kick;
    }
    EXPECT_EQ(admitted, 120) << "the burst";
    EXPECT_TRUE(kicked);
}
#endif
