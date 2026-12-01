#ifndef SPELLPLANS_H
#define SPELLPLANS_H

// (#2596, the spell grammar #2578; spec build/spec-spell-phase1.md 4.4) The plan cache of the cast host: a program is parsed and
// compiled once per (focus type, program text, the team's tome version, creative) and the plan is shared by every cast of it.
// A newly unlocked page changes the tome version, so the next cast compiles afresh.

#include "spellcompile.h"
#include "tome.h"

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

// Per token (SpellTokens_All() order): usable by the team? `all` (creative, RAYLIBGAME_MAGIC_ALL): every token.
std::vector<bool> SpellTokens_UnlockedMask(const TomeState& team, bool all);

// The plan of `program` for the focus type `focusType` (an index into Foci_Types()), or nullptr when the text does not parse or
// compile (the issues, errors and warnings, go to *issues when given). Failures are not cached. At most kSpellPlansMax entries:
// when a new one would exceed it the whole cache is dropped first.
constexpr int kSpellPlansMax = 256;
std::shared_ptr<const SpellPlan> SpellPlans_Get(int focusType, const std::string& program, const TomeState& team, bool all,
                                                std::vector<SpellIssue>* issues = nullptr);
int SpellPlans_Size();
void SpellPlans_Clear();

#endif
