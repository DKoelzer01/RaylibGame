#include "spelldeck.h"
#include <algorithm>

DeckReason Deck_Begin(FocusDeck& d, const DeckRequest& r) {
    if (!r.alive) return DeckReason::Dead;
    if (!r.holdsFocus) return DeckReason::NoFocus;
    if (!r.slotFilled) return DeckReason::EmptySlot;
    if (d.winding || r.tick < d.retryTick) return DeckReason::Busy;
    if (r.tick < r.readyTick && !Deck_DeadlineStale(r.tick, r.readyTick)) return DeckReason::Busy;
    if (!r.planOk) return DeckReason::Invalid;

    if (r.slot != d.slot || r.item != d.item || r.book != d.book) d.pos = 0;
    d.book = r.book;
    d.item = r.item;
    d.slot = r.slot;
    d.winding = true;
    d.fireTick = r.tick + Deck_Ticks(r.windupMs);
    d.staggers = r.staggersNow;
    ++d.casts;
    return DeckReason::None;
}

DeckEvent Deck_Tick(FocusDeck& d, long long tick, bool alive, int staggersNow) {
    if (!d.winding) return DeckEvent::None;
    if (!alive || staggersNow != d.staggers) {
        d.winding = false;
        d.retryTick = d.readyTick = tick + kDeckRetryTicks;
        return DeckEvent::Interrupted;
    }
    return tick >= d.fireTick ? DeckEvent::Fire : DeckEvent::None;
}

void Deck_Finish(FocusDeck& d, long long tick, bool noMana, int stepCount, int delayMs, int rechargeMs) {
    d.winding = false;
    if (noMana) { d.retryTick = d.readyTick = tick + kDeckRetryTicks; return; }   // the pool was too small: nothing spent, the step stays
    d.retryTick = 0;
    ++d.pos;
    if (d.pos >= stepCount) { d.pos = 0; d.readyTick = tick + Deck_Ticks(std::max(delayMs, rechargeMs)); }   // (#3695) the wait after the last step is the longer of the two, like Noita
    else d.readyTick = tick + Deck_Ticks(delayMs);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
DeckRequest Req() {
    DeckRequest r;
    r.tick = 100; r.alive = r.holdsFocus = r.slotFilled = r.planOk = true;
    r.book = 1; r.item = "wand"; r.slot = 0; r.windupMs = 494;
    return r;
}
}

TEST(SpellDeck, RefusalOrder) {
    FocusDeck d;
    DeckRequest r = Req();
    r.alive = false; r.holdsFocus = false; r.slotFilled = false; r.planOk = false; r.readyTick = 200;
    EXPECT_EQ(Deck_Begin(d, r), DeckReason::Dead);
    r.alive = true;      EXPECT_EQ(Deck_Begin(d, r), DeckReason::NoFocus);
    r.holdsFocus = true; EXPECT_EQ(Deck_Begin(d, r), DeckReason::EmptySlot);
    r.slotFilled = true; EXPECT_EQ(Deck_Begin(d, r), DeckReason::Busy);
    r.tick = 200;        EXPECT_EQ(Deck_Begin(d, r), DeckReason::Invalid);
    EXPECT_EQ(d.casts, 0u) << "a refusal changes nothing";
    EXPECT_FALSE(d.winding);
    r.planOk = true;     EXPECT_EQ(Deck_Begin(d, r), DeckReason::None);
    EXPECT_TRUE(d.winding);
    EXPECT_EQ(d.casts, 1u);
}

TEST(SpellDeck, WindupFloorsToTicks) {
    EXPECT_EQ(Deck_Ticks(494), 29);
    EXPECT_EQ(Deck_Ticks(0), 0);
    FocusDeck d;
    ASSERT_EQ(Deck_Begin(d, Req()), DeckReason::None);
    EXPECT_EQ(d.fireTick, 129);
}

TEST(SpellDeck, DeckAdvancesAndRecharges) {
    FocusDeck d;
    ASSERT_EQ(Deck_Begin(d, Req()), DeckReason::None);
    EXPECT_EQ(Deck_Tick(d, 128, true, 0), DeckEvent::None);
    EXPECT_EQ(Deck_Tick(d, 129, true, 0), DeckEvent::Fire);
    Deck_Finish(d, 129, false, 2, 350, 1200);
    EXPECT_EQ(d.pos, 1);
    EXPECT_EQ(d.readyTick, 150);
    EXPECT_FALSE(d.winding);
    DeckRequest r = Req();
    r.tick = 149; r.readyTick = 150; EXPECT_EQ(Deck_Begin(d, r), DeckReason::Busy);
    r.tick = 150; EXPECT_EQ(Deck_Begin(d, r), DeckReason::None);
    EXPECT_EQ(Deck_Tick(d, 179, true, 0), DeckEvent::Fire);
    Deck_Finish(d, 179, false, 2, 350, 1200);
    EXPECT_EQ(d.pos, 0) << "the last step wraps";
    EXPECT_EQ(d.readyTick, 251) << "the recharge, not the delay";
}

TEST(SpellDeck, LastStepWaitsTheLongerOfDelayAndRecharge) {
    FocusDeck d;
    ASSERT_EQ(Deck_Begin(d, Req()), DeckReason::None);
    Deck_Finish(d, 129, false, 1, 900, 300);   // (#3695) a focus whose delay outlasts its recharge
    EXPECT_EQ(d.pos, 0);
    EXPECT_EQ(d.readyTick, 183) << "129 + Deck_Ticks(max(900, 300)) = 129 + 54, not 129 + 18";
}

TEST(SpellDeck, SlotSwitchResetsPositionNotReadyTick) {
    FocusDeck d;
    ASSERT_EQ(Deck_Begin(d, Req()), DeckReason::None);
    Deck_Finish(d, 129, false, 2, 350, 1200);
    ASSERT_EQ(d.pos, 1);
    ASSERT_EQ(d.readyTick, 150);
    DeckRequest r = Req(); r.tick = 150; r.readyTick = 150; r.slot = 1;
    EXPECT_EQ(Deck_Begin(d, r), DeckReason::None);
    EXPECT_EQ(d.pos, 0) << "another slot starts at its first step";
    EXPECT_EQ(d.readyTick, 150) << "Begin never moves readyTick: swapping skips nothing";
}

TEST(SpellDeck, SecondCopyReadyWhileFirstWaits) {   // (#3695) one deck, two copies: the wait travels with the copy
    FocusDeck d;
    ASSERT_EQ(Deck_Begin(d, Req()), DeckReason::None);
    Deck_Finish(d, 129, false, 1, 350, 1200);
    ASSERT_EQ(d.readyTick, 201) << "copy A waits until 201";
    DeckRequest a = Req(); a.tick = 150; a.readyTick = 201;
    EXPECT_EQ(Deck_Begin(d, a), DeckReason::Busy) << "copy A still waits";
    DeckRequest b = Req(); b.tick = 150; b.readyTick = 0; b.item = "staff";
    EXPECT_EQ(Deck_Begin(d, b), DeckReason::None) << "copy B is ready at once";
    EXPECT_EQ(d.pos, 0) << "a different item still starts at step 0";
}

TEST(SpellDeck, StaleDeadlineIsReady) {   // (#3695) a deadline from an earlier process: ready at once, a real wait still waits
    FocusDeck d;
    DeckRequest r = Req(); r.tick = 100; r.readyTick = 100 + kDeckMaxWaitTicks + 1;
    EXPECT_EQ(Deck_Begin(d, r), DeckReason::None);
    FocusDeck e;
    DeckRequest s = Req(); s.tick = 100; s.readyTick = 100 + kDeckMaxWaitTicks;
    EXPECT_EQ(Deck_Begin(e, s), DeckReason::Busy);
}

TEST(SpellDeck, NoManaDoesNotAdvance) {
    FocusDeck d;
    ASSERT_EQ(Deck_Begin(d, Req()), DeckReason::None);
    Deck_Finish(d, 129, true, 2, 350, 1200);
    EXPECT_EQ(d.pos, 0);
    EXPECT_EQ(d.readyTick, 141);
    EXPECT_FALSE(d.winding);
}

TEST(SpellDeck, RetryTickRefusesEvenWithFreshCopyStamp) {
    FocusDeck d;
    ASSERT_EQ(Deck_Begin(d, Req()), DeckReason::None);
    Deck_Finish(d, 129, true, 2, 350, 1200);   // NoMana: retryTick = 141
    DeckRequest r = Req(); r.tick = 130; r.readyTick = 0;
    EXPECT_EQ(Deck_Begin(d, r), DeckReason::Busy);
    r.tick = 141; EXPECT_EQ(Deck_Begin(d, r), DeckReason::None);
}

TEST(SpellDeck, StaggerInterruptsAndSpendsNothing) {
    FocusDeck d;
    DeckRequest r = Req(); r.staggersNow = 3;
    ASSERT_EQ(Deck_Begin(d, r), DeckReason::None);
    EXPECT_EQ(Deck_Tick(d, 110, true, 4), DeckEvent::Interrupted);
    EXPECT_FALSE(d.winding);
    EXPECT_EQ(d.readyTick, 122);
    EXPECT_EQ(d.pos, 0);
    FocusDeck e;
    ASSERT_EQ(Deck_Begin(e, r), DeckReason::None);
    EXPECT_EQ(Deck_Tick(e, 110, false, 3), DeckEvent::Interrupted) << "death interrupts too";
    EXPECT_EQ(Deck_Tick(e, 111, true, 3), DeckEvent::None) << "not winding any more";
}
#endif
