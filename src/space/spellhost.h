#ifndef SPELLHOST_H
#define SPELLHOST_H

// (#2595, the spell grammar #2578; spec build/spec-spell-phase1.md section 4.4 and 5.1) The server side of spells: what the owner of
// a world (offline, a host, a dedicated server) does for a spell request. This file holds the pure rules a test can drive with an
// inventory and a tome; the hostserver and the offline game call them and do the sending.

#include "spellcastcore.h"
#include "tome.h"

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

class Inventory;
class Scene;
class Player;
struct SurvivalState;
struct MagicPlayerState;

// The data a spell needs (mana kinds, spell tokens, foci), loaded on first use: nothing in the game loads them at start, only the
// tests did. Cheap when loaded; false when a table would not load (the caller refuses).
bool SpellHost_EnsureTables();

struct SpellEditResult {
    bool ok = false;
    std::string error;       // the text for "Inscribing failed: <error>" when !ok
    uint32_t book = 0;       // the book the slot now lives in (a new one after a plain copy was converted)
    bool converted = false;  // a plain copy became an inscribed one: the inventory changed (the caller sends the deltas first)
};

// Inscribes `program` (the text of a spell graph, or "" to clear the slot) into `slot` of the focus `item` the player holds.
// book 0: the player must hold a plain copy, it becomes an instance with a new book (a plain wand's book starts with the starter
// in slot 0); else the copy carrying that book's record must be in the inventory. Refused (nothing changed) when `item` is not a
// focus, the slot does not exist, `winding` (a cast is under way), the program does not parse or compile for this focus with the
// team's unlocked tokens (`allTokens`: creative), or the converted copy has no room. On success the book holds the canonical text.
SpellEditResult SpellHost_ApplyEdit(Inventory& inv, const std::string& item, uint32_t book, int slot, const std::string& program,
                                    const TomeState& team, bool allTokens, bool winding);

// ---- The cast (F1, #2596): the world side of SpellCastCore. Contract between the three F1 pieces (build/spec-f1-split.md) ----

// A caster as the host sees it: the local session, or a remote player on a host. Pointers are valid until the next tick.
struct SpellCaster {
    uint64_t id = 0;
    MagicPlayerState* magic = nullptr;
    SurvivalState* survival = nullptr;
    Inventory* inventory = nullptr;
    Player* player = nullptr;
    int team = 0;
    uint32_t conn = 0;           // 0: the local session
    int heldCell = -1;           // (#3695) the inventory cell of the held copy, -1: unknown (remote casters name only the item)
};
bool SpellHost_Caster(Scene& world, uint64_t id, SpellCaster& out);   // false: no such player

// A press of the cast key on `slot` of the focus the caster holds. `hint` is the creature NetId the client aimed at (0: none).
// Offline and on a host this is a direct call; F2 (#2597) calls it for a remote's CastRequest. The answer tells the caller
// whether a wind-up began (windupMs) or why not.
SpellCastAnswer SpellHost_Request(Scene& world, long long tick, uint64_t caster, int slot, uint64_t hint);
// Once a sim tick on Offline and Host: the decks, then the interpreter. Events (a cast, a fizzle...) are appended to `out` if not null;
// backlash is applied here (Burden_BacklashHealth), the log line `host: cast ...` is written here.
void SpellHost_Step(Scene& world, long long tick, std::vector<SpellCastEvent>* out = nullptr);
// For the HUD wind-up bar: true while `caster` winds up; `fraction` 0..1 of the wind-up elapsed.
bool SpellHost_Winding(uint64_t caster, long long tick, float& fraction);
void SpellHost_Reset();          // a new world, a left game: drops decks, live casts, events and counters

// ---- F1 contract, second part (the lead, 2026-11-30) ----

// The local session's caster id; a remote player's is its session id on the host (hostserver.h, always below 2^32).
constexpr uint64_t kSpellLocalCaster = 1ull << 32;

// SpellHost_Request and SpellHost_Step with a world that may be null (the two above forward here with &world). With a test rig
// set (below) the world is never touched, so a unit test passes nullptr.
SpellCastAnswer SpellHost_RequestAt(Scene* world, long long tick, uint64_t caster, int slot, uint64_t hint);
void SpellHost_StepAt(Scene* world, long long tick, std::vector<SpellCastEvent>* out);

// What happened, for the HUD (toasts, sounds), the runner's scenarios and tests: one entry a cast event of SpellHost_Step and one
// a refund, every caster's, oldest first; the last 64 are kept. seq starts at 1 and rises by one an event (SpellHost_Reset
// starts again at 1 and empties the list), so a reader remembers the last seq it handled.
struct SpellHostEvent {
    uint32_t seq = 0;
    long long tick = 0;
    uint64_t caster = 0;
    bool refund = false;         // false: a cast event (outcome, step, spent, backlash, castId); true: a refund (refunded, reason, castId)
    SpellCastOutcome outcome = SpellCastOutcome::Cast;
    int step = 0;
    float spent = 0.0f;
    bool backlash = false;
    uint32_t castId = 0;
    float refunded = 0.0f;       // pool units given back (Cast_RefundStep's return)
    int reason = 0;              // SpellRefundReason
    int steps = 0;               // (#2597) a cast event: the plan's step count
    int waitMs = 0;              // (#2597) a cast event: until the deck accepts the next request
    bool burdenOnly = false;     // (#2597) NoMana: the step fits a full pool only without the burden surcharge
};
const std::vector<SpellHostEvent>& SpellHost_Events();
int SpellHost_CastsRun();        // casts that went off (SpellCastCore::Casts)
int SpellHost_CastsRefused();    // requests refused (SpellCastCore::Refused)
const FocusDeck* SpellHost_Deck(uint64_t caster);   // nullptr: this caster has not cast yet (HUD pips, tests)
// The fill of the wind-up bar (pure): 0 at startTick, 1 at fireTick, clamped to 0..1; 1 when fireTick <= startTick.
// SpellHost_Winding's fraction is this with the tick the wind-up was accepted at and the deck's fireTick.
float SpellHost_WindupFill(long long startTick, long long fireTick, long long tick);
// The program the caster's held focus casts from `slot` now ("" none): Focus_Program of its book, or RAYLIBGAME_MAGIC_SPELL's
// override (spec section 9). For the HUD and the spell keys.
std::string SpellHost_ProgramOf(Scene* world, uint64_t caster, int slot);

// ---- F2 (#2597): a joined player's cast ----

// SpellHost_RequestAt for a remote player's CastRequest, which names the copy it casts from: `book` 0 is a plain copy of the held
// focus, else the copy carrying that book. The inventory must hold that copy (else NoFocus), and it stays the copy of this caster's
// casts until its next request (the check at the fire tick uses it too).
SpellCastAnswer SpellHost_RequestBook(Scene* world, long long tick, uint64_t caster, uint32_t book, int slot, uint64_t hint);
// The caster left (a disconnect) or starts again (a join): its deck, wind-up and picked copy are dropped. Its live casts run out
// (the caster is no longer alive to the interpreter) and a refund to it is dropped.
void SpellHost_Drop(uint64_t caster);
// Milliseconds until `caster`'s deck accepts a request (0: now, or no deck): the waitMs of a Busy answer.
int SpellHost_WaitMs(uint64_t caster, long long tick);

// ---- P4 (#2767, spec build/spec-spell-phase2.md 4.4): carriers that fly ----

// The world reports the end of a flying carrier the host's interpreter launched (SpellWorldApi::Launch): what it met and where
// (body-local). Queued; the next SpellHost_Step applies its effects and releases its triggers. An unknown carrier is ignored.
// In the game the caller is the projectile listener (spellcarriers.h), from Projectiles_Step, which the sim tick runs before
// SpellHost_Step: an arrival is applied on the tick of the hit.
void SpellHost_OnCarrier(uint32_t carrier, CarrierEnd what, const SpellTarget& target, const DVec3& at, long long tick);

// Tests: casters come from `casters` (it fills the caster and the item it holds: id and record) and the world side is `api`,
// instead of the real world (spellworld.h). Setting or clearing a rig also does SpellHost_Reset(). (nullptr, nullptr): the real world.
using SpellHostCasterFn = std::function<bool(uint64_t id, SpellCaster& out, std::string& heldItem, std::string& heldData)>;
void SpellHost_TestRig(SpellHostCasterFn casters, SpellWorldApi* api);

#endif
