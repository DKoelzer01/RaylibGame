#ifndef SPELLCARRIERS_H
#define SPELLCARRIERS_H

// (#2767, the spell grammar #2578; spec build/spec-spell-phase2.md 4.4) Carriers that fly: the world side of a bolt. A bolt is a
// shot of the projectile core (projectiles.h) on listener 1, flown as the projectiles.txt row its token names (`flies`), in the
// colour of its first effect's mana kind. The core reports where it ends; this module turns that into a carrier end for the
// spell interpreter (SpellRun_OnCarrier, through the sink). A host's clients fly a copy (Animals_FxShot / Animals_FxEnded: the
// CreatureFx message every shot rides), so a bolt needs no message of its own.
// A bolt meets creatures, the ground and parts, and (P6, #2820) players when it carries something for them or the server plays
// pvp; never its own caster.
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
// (#2820) It meets creatures always, and players too when one of its effects does something to a player (finds & kFindPlayer:
// a heal) or the server plays pvp; never the player `skipSession` (its caster: the bolt leaves from inside the caster's capsule).
uint32_t SpellCarriers_Launch(const SpellCtx& from, const SpellToken& carrier, int manaKind, uint8_t finds, bool pvp, uint32_t skipSession);
// The shot Launch spawns (pure given the tables): its place, speed, row, mask (kProjHits*) and the session it skips.
ProjSpawn SpellCarriers_Spawn(const SpellCtx& from, const SpellToken& carrier, int manaKind, uint8_t finds, bool pvp, uint32_t skipSession);
// (#2918) The flight of the first bolt in a program (graph order), for the aim preview: the canonical text parsed, the first carrier token with a non-empty flies and speedDm > 0, spawned as SpellCarriers_Spawn does (mana kind -1, finds 0, no pvp, skipSession 0xFFFFFFFF) from the cast press (from.target.kind None), then Proj_PreviewShot. 0 when the text does not parse, has no bolt, or from.body is 0.
int SpellCarriers_PreviewArc(const std::string& program, const SpellCtx& from, DVec3* out, int maxPoints, bool* hit = nullptr);
// A caster in the projectile core's player numbering (ProjSpawn::skipSession): the local caster is 0, a remote one its session.
uint32_t SpellCarriers_SkipOf(uint64_t caster);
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
// above, and (#2820) the players on it (SpellWorld_Players), the caster included. Terrain does not block it (phase 2). 0: no such body.
// BurstPlayer (pure): a player as a burst sees it, measured from the nearest point of its capsule axis (feet to head), x the body's scale.
SpellBurstCand SpellCarriers_BurstPlayer(uint64_t id, Vector3 feet, Vector3 centre, float scale);
class Scene;
int SpellCarriers_Burst(Scene& world, const SpellCtx& from, float radiusM, int max, uint64_t caster, std::vector<SpellTarget>& hits, std::vector<DVec3>& at);

// (#2900, `seek`) The creature a seeking bolt turns toward (pure): the caster's hint when it is among `cands` (at any distance: the
// caster aimed at it), else the nearest within rangeM (ties: the lower id). False: nothing to seek.
bool SpellCarriers_SeekPick(const std::vector<SpellBurstCand>& cands, uint64_t hint, float rangeM, SpellBurstCand& out);
// (pure) `vel` turned toward `toward` by at most maxRad, its speed kept; a zero `toward` leaves it.
Vector3 SpellCarriers_Turn(Vector3 vel, Vector3 toward, float maxRad);
// Turns flying carrier `carrier` toward its seek target now (the hostile creatures on its body, SpellCarriers_SeekPick). True: it turned.
bool SpellCarriers_Seek(uint32_t carrier, uint64_t hint, float rangeM);
constexpr float kSpellSeekTurnRad = 1.05f;   // at most 60 degrees a look (every kSpellSeekTicks)

constexpr float kSpellBoltStartM = 0.6f;   // a cast's bolt starts this far along the aim (a ranged shot starts 0.5 m out)

#endif
