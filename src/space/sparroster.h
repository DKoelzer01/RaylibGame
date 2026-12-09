#ifndef SPARROSTER_H
#define SPARROSTER_H

// (#3246) The sparring-bot roster: styles x skill tiers x weapon kits.
// The gym's opponents are not one bot but cells of a roster (spar.h: SparStyle, SparTier, SparKit, SparRosterEntry): each cell
// picks its policy (SparRoster_Policy) and its gear (SparRoster_Equip) from the tables in sparroster.cpp.

#include "spar.h"

#include <cstdint>
#include <string>

// The names of the enum values, lowercase (spammer turtle heavy dodger kiter counter / novice mid competent expert /
// sword_shield spear two_hander unarmed); the save and CLI read them back.
const char* SparStyle_Name(SparStyle s);
const char* SparTier_Name(SparTier t);
const char* SparKit_Name(SparKit k);
// Held out of the training set (spar.h): the Kiter and the Counter, which fight by rules the player never plays by.
bool SparStyle_HeldOut(SparStyle s);
// "novice,mid" or "all" (case-insensitive) -> a bit per SparTier; 0 for a name it does not know (0 also means "no roster").
uint8_t SparRoster_ParseTiers(const char* list);
// One cell of the roster, decided by the args alone (no rng, no clock: the same args give the same cell).
// set 0: the training styles, 1: only the held-out ones, 2: every style. tiers 0: Competent only.
SparRosterEntry SparRoster_Draw(uint32_t seed, uint8_t tiers, int set);
// The cell's policy; jitterSeed 0 is the table as written, else a +-15% roll on the reaction window, its timing error and
// the swing rate (the odds and the tuning numbers stay: the table is what is meant, the roll is only the run's noise).
SparPolicy SparRoster_Policy(const SparRosterEntry& e, uint32_t jitterSeed);
// The cell's gear: the weapon of its kit (and the wooden shield only with the sword), baseDamage as the fight gives it.
void SparRoster_Equip(SparBot& b, const SparRosterEntry& e, float baseDamage);

// (#3282) The kit tables. Weapon classes drawn: Knife Sword Axe Mace Spear TwoHanded. A shield only with Knife, Sword, Axe, Mace. Armour is a worn set from armour.txt: none, none, hide, bronze (flat 0, 0, 1, 2). ranged from {0,1,2}.
bool Gym_KitHeldOut(const GymKit& k);   // THE held-out kit: a Mace with a shield (any armour, any ranged), never drawn in training
GymKit Gym_KitDraw(uint32_t seed, int mode); // mode 1 training (never held out), 2 only held out, 3 any; deterministic per (seed, mode)
std::string Gym_KitName(const GymKit& k);    // e.g. "mace+shield+a4+bow", "spear+a0" (no shield: no +shield; ranged none: no suffix)
void Gym_KitEquip(SparBot& b, const GymKit& k, float baseDamage); // weapon = Weapon_Spec(k.weapon), shield = Shield_Of("wooden_shield") or nullptr, b.resist.armour = k.armour, b.baseDamage = baseDamage; no shield: pDodge = min(0.9, pDodge + pBlock), pBlock = 0; a shield with pBlock <= 0: pBlock = min(0.25, 1 - pDodge); a kit with armourSet takes that set's flat armour AND per-type resistances

// (#3246) One cell run against one creature: the fights it ran and what they say about it.
struct SparCell {
    SparRosterEntry e;
    int fights = 0;
    double creatureWin = 0, botWin = 0, pressure = 0, meanSeconds = 0, swingsPerSec = 0;
    double moveMix[(int)MoveKind::Count] = {};
};
// Runs `fights` fights of one cell (fixed entry, fight seeds seed*2654435761u + i*40503u + 1u). pressure = mean
// (100 - clamp(botHealth,0,100))/100. creatureWin/botWin are shares; moveMix shares of the creature's moves.
SparCell SparRoster_RunCell(const SparRosterEntry& e, const std::string& creature, int group, int fights, uint32_t seed);
// Prints a table to `out`: for each style (set filter as SparRoster_Draw's set: 0 training, 1 held-out, 2 all), each tier
// in the tiers mask, each kit: one line `roster: style tier kit n=.. creature_win=.. bot_win=.. pressure=.. secs=..
// mix(approach/light/circle/back/heavy/feint)=..`; then per tier and per style a mean line `roster-tier: tier ...` and
// `roster-style: style ...` over its cells (same columns, means of the cells). Returns 0, or 1 when the creature is unknown.
int SparRoster_Report(const std::string& creature, int group, int fights, uint32_t seed, uint8_t tiers, int set, FILE* out);

#endif
