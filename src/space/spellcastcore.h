#ifndef SPELLCASTCORE_H
#define SPELLCASTCORE_H

// (#2596, the spell grammar #2578; spec build/spec-spell-phase1.md 4.4) The cast host's core: a request starts a wind-up on the
// caster's deck, each tick the deck is stepped, and at the fire tick the step is paid for (Cast_AttemptStep) and an instance of the
// plan starts in the interpreter. It knows no world: the caster comes through a lookup, the world through SpellWorldApi, so a test
// drives it with fakes and the hostserver and the offline game bind it to the real world.

#include "magicsight.h"
#include "spellcast.h"
#include "spelldeck.h"
#include "spellrun.h"

#include <functional>
#include <map>
#include <memory>

// What the host sees of a caster this tick.
struct SpellCasterView {
    bool alive = false;
    bool holdsFocus = false;     // the held item is a focus and the inventory holds the copy named by item + book
    std::string item;
    uint32_t book = 0;
    float delayScale = 1.0f;      // (#3675) the copy's focus affixes: factors on the focus's delay and recharge
    float rechargeScale = 1.0f;
    int staggers = 0;            // SurvivalState::staggers
    long long readyTick = 0;     // (#3695) the held copy's stored deadline: the next request is accepted from this tick
    bool hasCell = false;        // the host found an inventory cell for the held copy (its stamp, if any, is in readyTick; no stamp means ready). When false, readyTick is ignored.
    MagicPlayerState* magic = nullptr;
};

struct SpellCastRequest {
    uint64_t caster = 0;
    int focusType = -1;          // index into Foci_Types()
    int slot = 0;
    std::shared_ptr<const SpellPlan> plan;   // nullptr: the program was empty (EmptySlot) or did not compile (Invalid, planOk below)
    bool slotFilled = false;     // the book's slot holds a program
    uint64_t hint = 0;           // the creature the caster's client aimed at
};

struct SpellCastAnswer {
    DeckReason reason = DeckReason::None;
    int windupMs = 0;            // when reason == None: the wind-up of the step about to fire
};

enum class SpellCastOutcome : uint8_t { Cast, Fizzled, NoMana, Interrupted, NoFocus };
struct SpellCastEvent {
    uint64_t caster = 0;
    SpellCastOutcome outcome = SpellCastOutcome::Cast;
    int step = 0;
    float spent = 0.0f;
    bool backlash = false;       // the strain reached its backlash point: the caller applies Burden_BacklashHealth, empties the pool
    uint32_t castId = 0;         // when Cast
    // (#2597, for CastResult) the plan's step count, the time until the deck accepts the next request, and (NoMana) whether the
    // step fits a full pool only without the burden surcharge.
    int steps = 0;
    int waitMs = 0;
    bool burdenOnly = false;
};

class SpellCastCore {
public:
    using Lookup = std::function<bool(uint64_t caster, SpellCasterView& out)>;
    SpellCastCore(uint64_t worldSeed, Lookup lookup);
    ~SpellCastCore();
    SpellCastCore(const SpellCastCore&) = delete;
    SpellCastCore& operator=(const SpellCastCore&) = delete;

    SpellCastAnswer Request(long long tick, const SpellCastRequest& r);
    // Decks first, then the interpreter. Events (fired, fizzled, interrupted...) are appended to `out`.
    void Step(long long tick, SpellWorldApi& api, std::vector<SpellCastEvent>& out);

    bool Winding(uint64_t caster) const;
    const FocusDeck* Deck(uint64_t caster) const;
    // (#2597) The caster left (a disconnect) or starts again (a join): its deck is gone. Its live casts end by themselves (Alive).
    void Drop(uint64_t caster) { decks_.erase(caster); }
    SpellRun& Run() { return *run_; }
    int Refused() const { return refused_; }
    int Casts() const { return casts_; }
    // Was the step that started cast `castId` a big one (strain at 0.5 a unit)? false when unknown; the last 512 casts are kept.
    bool Big(uint32_t castId) const;

private:
    struct Entry { FocusDeck deck; std::shared_ptr<const SpellPlan> plan; int focusType = -1; uint64_t hint = 0; };
    SpellRun* run_;
    Lookup lookup_;
    std::map<uint64_t, Entry> decks_;
    int refused_ = 0, casts_ = 0;
    std::map<uint32_t, bool> big_;
};

#endif
