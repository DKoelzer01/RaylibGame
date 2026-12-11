#pragma once
// (#3433) Ability runtime: the active ability, its window end and its cooldown end. Seconds throughout.
#include <string>
#include "skills.h" // AbilityDef, SkillState

struct AbilityRuntime { std::string active, activeKind; double activeUntil = 0, cooldownUntil = 0; };
extern AbilityRuntime gAbility; // this player's runtime; defined in ability.cpp

// The family's ability: bound perk, rank >= 1 (s.ranks), its `ability` id, then Skills_FindAbility;
// nullptr when unbound or any step fails.
const AbilityDef* Ability_DefOf(const SkillState& s, const std::string& family);
// Window seconds: spin params[0]; flurry params[0]*params[1]; rush params[1]; heavy/wave/leap/unknown 0; missing param = 0.
double Ability_Window(const AbilityDef& d);
struct AbilityCheck { bool ok = false; std::string why; }; // why "" when ok
// First failing reason wins: "not bound" (d null); "busy" (active non-empty and now < activeUntil);
// "cooldown %.1f s" (now < cooldownUntil: seconds left); "too tired" (stamina < d->stamina).
AbilityCheck Ability_CanCast(const AbilityRuntime& r, const AbilityDef* d, float stamina, double now);
// false when busy or on cooldown (no stamina check: the caller paid); else active = d.id, activeKind = d.kind,
// activeUntil = now + Ability_Window(d), cooldownUntil = now + d.cooldown; true.
bool Ability_Start(AbilityRuntime& r, const AbilityDef& d, double now);
// Cooldown seconds left, never negative.
double Ability_CooldownLeft(const AbilityRuntime& r, double now);
// now < activeUntil, and activeKind == kind when kind is given.
bool Ability_Active(const AbilityRuntime& r, double now, const char* kind = nullptr);
std::string Ability_HudText(const SkillState& s, const std::string& family, const AbilityRuntime& r, double now); // "" when no bound def; else "Name" or "Name 3.2 s" (cooldown left, one decimal)
