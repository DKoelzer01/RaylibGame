#ifndef ELITEFX_H
#define ELITEFX_H

// (#3355) Elite modifier helpers: pure functions the combat sim and the creature brain call with the rolled elite id
// (0 = plain) to apply the five modifiers' effects. Each reads its numbers from Elites_Mod(id)->Num(key, default); the
// modifier is looked up by key, never by hard-coded id. Id 0 means none, so every function is the identity.

#include "creatures.h"
#include "damage.h"

#include <cstdint>

// Elite_Spec: a copy of `base` with the modifier's spec changes applied.
//   frenzied: cooldown *= Num("cooldown",1), windUp *= Num("windup",1)
//   tracker:  sight *= Num("sense_x",1), aggroRange *= Num("sense_x",1),
//             chaseRange *= Num("forget_x",1), hearing *= Num("hear_x",1),
//             and darkSight = 1 when Num("no_dark_penalty",0) > 0.
// Other ids: unchanged copy.
CreatureSpec Elite_Spec(int id, const CreatureSpec& base);

// Elite_SpeedMul: move-speed multiplier.
//   frenzied: Num("speed",1)
//   armoured: Num("slow",1)
//   else: 1.0f
float Elite_SpeedMul(int id);

// Elite_TakenMul: incoming-damage multiplier.
//   armoured: 1 - Num("resist_all",0)
//   else: 1.0f
float Elite_TakenMul(int id);

// Elite_StrikeStatus: the StatusKind a hit applies.
//   venomous: StatusKind::Poison
//   else: current
StatusKind Elite_StrikeStatus(int id, StatusKind current);

// Elite_Leech: health healed from a hit for a vampiric elite.
//   vampiric: heal = dealt * Num("leech",0); the total of every heal in one fight is capped at
//             Num("heal_cap",0) * maxHealth.  heal = min(heal, cap - leeched), at least 0;
//             leeched += heal; returns heal.
//   other ids: 0.
float Elite_Leech(int id, float dealt, float maxHealth, float& leeched);

// (#3355) Elite net flags for AnimalNet.flags: bit 8 = elite, bits 16/32/64 = id-1.
// Elite_NetBits: the bits for an elite id, 0 for id 0 or an id outside 1..8.
// Elite_FromNetBits: the elite id from the flags, 0 when bit 8 is clear.
uint8_t Elite_NetBits(int id);
int Elite_FromNetBits(uint8_t flags);

#endif
