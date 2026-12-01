#ifndef SPELLCARRIERS_H
#define SPELLCARRIERS_H

// (#2767, the spell grammar #2578; spec build/spec-spell-phase2.md 4.4) Carriers that fly: the world side of a bolt. A bolt is a
// shot of the projectile core (projectiles.h) on listener 1, flown as the projectiles.txt row its token names (`flies`), in the
// colour of its first effect's mana kind. The core reports where it ends; this module turns that into a carrier end for the
// spell interpreter (SpellRun_OnCarrier, through the sink). A host's clients fly a copy (Animals_FxShot / Animals_FxEnded: the
// CreatureFx message every shot rides), so a bolt needs no message of its own.
// P4: a bolt meets creatures, the ground and parts. Players come with P6 (the mask and the caster skip are passed already).
// P5 (#2808): a burst, the carrier that does not fly: everything within its radius of a point, nearest first.

#include "projectiles.h"
#include "spellrun.h"
#include "spelltokens.h"

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

// How a carrier ended, in the interpreter's terms.
struct SpellCarrierEnd {
    uint32_t carrier = 0;
    CarrierEnd what = CarrierEnd::Expire;
    SpellTarget target;      // Creature: its NetId; Player: its caster id (kSpellLocalCaster, or a session); else None
    DVec3 at;                // body-local: where it hit; for the ground or a part the last free point before it
};
using SpellCarrierSink = std::function<void(const SpellCarrierEnd&)>;

// Registers listener 1 (once) and sets who hears the ends of carriers (the cast host). Safe to call every launch.
void SpellCarriers_Init(SpellCarrierSink sink);
// The projectiles.txt row a bolt flies as: `<flies>_<the mana kind's id>` when that row exists, else `<flies>`, else row 0.
ProjKind SpellCarriers_Row(const std::string& flies, int manaKind);
// One event of the projectile core as a carrier end. Terrain and Part: Solid at `rest`; Creature: its NetId (netOf(index)) at
// `pos`; Player: session 0 is the local caster, else the session, at `pos`; Expire: at `pos`. False: a client's copy (no end).
bool SpellCarriers_MapEvent(const ProjHit& h, const std::function<uint64_t(int)>& netOf, SpellCarrierEnd& out);
// Starts a bolt of `carrier` (a token with `flies`) from `from` (body, origin, dir; body-local): 0.6 m along dir when the scope
// is the cast press (from.target.kind == None), at dir x the token's speed. Returns the carrier id (the shot's), 0: none.
// finds, pvp and skipSession decide whether it can meet players (P6; until then creatures only).
uint32_t SpellCarriers_Launch(const SpellCtx& from, const SpellToken& carrier, int manaKind, uint8_t finds, bool pvp, uint32_t skipSession);
// Ends a carrier now, with no event (its clients' copies too); returns where it was (its launch point when the shot is gone).
DVec3 SpellCarriers_End(uint32_t carrier);
int SpellCarriers_Live();    // carriers launched here and not ended yet
void SpellCarriers_Reset();  // ends them all (a new world)

// (#2808, spec 4.4) A burst: an area effect at a point, at once. One thing it could reach.
struct SpellBurstCand {
    SpellTarget target;      // Creature: its NetId
    DVec3 at;                // body-local: where it is
    float distM = 0.0f;      // metres from the burst's centre
};
// The rule (pure): those within radiusM, nearest first (ties: the lower id), at most `max`. Fills hits and at; returns the count.
int SpellCarriers_BurstPick(std::vector<SpellBurstCand> cands, float radiusM, int max, std::vector<SpellTarget>& hits, std::vector<DVec3>& at);
// What a burst of radiusM at from.origin (body-local on from.body, a NetId) reaches: the creatures on that body, by the rule
// above. Terrain does not block it (phase 2). Creatures only until P6 (`caster` is for its players). 0: no such body.
class Scene;
int SpellCarriers_Burst(Scene& world, const SpellCtx& from, float radiusM, int max, uint64_t caster, std::vector<SpellTarget>& hits, std::vector<DVec3>& at);

constexpr float kSpellBoltStartM = 0.6f;   // a cast's bolt starts this far along the aim (a ranged shot starts 0.5 m out)

#endif
