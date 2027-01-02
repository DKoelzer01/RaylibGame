#ifndef SPELLDECK_H
#define SPELLDECK_H

// (#2596, the spell grammar #2578; spec build/spec-spell-phase1.md section 4.4) A player's cast deck, pure: which step of a focus's
// slot is next, whether a cast request is accepted, the wind-up and what happens at its end. No world, no inventory: the host
// (spellhost.cpp) gathers the facts, asks here, and does the effects. Ticks are 60 Hz.

#include <cstdint>
#include <string>

// The refusal of a request, in the order the checks run; the numbers are CastResult's Refused reasons on the wire.
enum class DeckReason : uint8_t { None = 0, Dead = 1, NoFocus = 2, EmptySlot = 3, Busy = 4, Invalid = 5 };

struct FocusDeck {
    uint32_t book = 0;            // the focus the deck last cast from
    std::string item;
    int slot = -1, pos = 0;       // pos: the next step of that slot's plan
    long long readyTick = 0;      // the last wait computed by Deck_Tick/Deck_Finish; the host writes it onto the held copy (#3695)
    long long retryTick = 0;      // the 12-tick wait after an interrupt, NoMana or NoFocus; separate from readyTick, the recharge/delay
    bool winding = false;
    long long fireTick = 0;       // when the wind-up ends
    int staggers = 0;             // survival.staggers when the wind-up began
    uint32_t casts = 0;           // casts started (the seed of the cast's random stream)
};

// One request's facts, gathered by the host.
struct DeckRequest {
    long long tick = 0;
    bool alive = true, holdsFocus = false, slotFilled = false, planOk = false;
    uint32_t book = 0;
    std::string item;
    int slot = 0;
    int windupMs = 0;             // the wind-up of the step at `pos` (PlanStep::windupMs)
    int staggersNow = 0;          // survival.staggers now
    long long readyTick = 0;      // the held copy's stored deadline (#3695): the next request is accepted from this tick
};

constexpr int kDeckRetryTicks = 12;   // after an interrupt or a pool too small: 0.2 s
constexpr long long kDeckMaxWaitTicks = 3600;   // 60 s at 60 Hz: no real recharge (data-driven foci.txt, affixes only shorten it) can run this long, so a stored deadline further ahead belongs to an earlier process
constexpr bool Deck_DeadlineStale(long long tick, long long readyTick) { return readyTick - tick > kDeckMaxWaitTicks; }   // (#3695) a deadline further ahead than any real recharge: treat the copy as ready

constexpr long long Deck_Ticks(int ms) { return (long long)ms * 60 / 1000; }   // floored

// The checks in order, the first that fails is the answer: !alive Dead; !holdsFocus NoFocus; !slotFilled EmptySlot; winding, tick <
// d.retryTick (the short retry wait) or tick < r.readyTick (the recharge/delay) Busy; !planOk Invalid. On None: if slot, item or book differs from the deck's, pos = 0 first; then
// winding = true, fireTick = tick + Deck_Ticks(windupMs), staggers = staggersNow, ++casts, and the deck remembers book, item, slot.
// A refusal changes nothing.
DeckReason Deck_Begin(FocusDeck& d, const DeckRequest& r);

enum class DeckEvent : uint8_t { None, Interrupted, Fire };
// Each tick while winding (None when not winding): !alive or staggersNow != d.staggers -> Interrupted (winding = false,
// retryTick = readyTick = tick + kDeckRetryTicks, the short retry wait, pos unchanged); tick >= fireTick -> Fire (still winding: the host calls Deck_Finish).
DeckEvent Deck_Tick(FocusDeck& d, long long tick, bool alive, int staggersNow);

// The end of a wind-up that fired. noMana: retryTick = readyTick = tick + kDeckRetryTicks, the short retry wait, pos unchanged. Else (a cast or a fizzle): retryTick = 0 and ++pos; when
// pos >= stepCount: pos = 0 and readyTick = tick + Deck_Ticks(max(delayMs, rechargeMs)), else readyTick = tick + Deck_Ticks(delayMs). winding = false. (#3695: the wait after the last step is the longer of the two, like Noita)
void Deck_Finish(FocusDeck& d, long long tick, bool noMana, int stepCount, int delayMs, int rechargeMs);

#endif
