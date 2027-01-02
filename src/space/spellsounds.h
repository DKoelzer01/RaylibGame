#ifndef SPELLSOUNDS_H
#define SPELLSOUNDS_H

// (#5254) When the spell, potion and ritual cues (audiosynth_spells.h) play. Named sounds are audio v2; the spell cues are
// silent on the old engine, SpellSounds_Cue falls back to an Sfx there.

#include "audio.h"

#include <raylib.h>
#include <string>

class Planetoid;

enum class SpellSoundPhase { Windup, Release, Impact };

std::string SpellSound_Name(SpellSoundPhase phase, int manaKind);  // "spell_impact_fire"; no such kind: "..._none"
int SpellSound_KindOfToken(int token);                             // the effect token's mana kind, -1 none
float SpellSound_WindupPitch(int windupMs);                        // stretches the recipe toward the wind-up's length, 0.5..2
// The repeat limiter. True, and `last` = now: the sound is audible and `gap` seconds passed since `last` (or the clock went
// back). An inaudible one leaves `last` alone, so it can't silence a nearby one.
bool SpellSound_Take(double now, double& last, double gap, bool audible);

void SpellSounds_Windup(int manaKind, int windupMs);               // the local caster's own
void SpellSounds_Release(int manaKind);                            // the local caster's own
void SpellSounds_Impact(const std::string& code, const Planetoid& body, Vector3 local); // an effect `code` landing there
void SpellSounds_Fizzle(const DVec3& spot);                       // essence spilled at an outlet
void SpellSounds_Cue(const char* name, Sfx fallback, float volume = 1.0f, float fallbackPitch = 1.0f);
// The level for a spell-cue name from the sound levels file: the full name first, then the phase prefix
// ("spell_windup", "spell_release", "spell_impact") for spell_* names, else `fallback`.
float SpellSound_CueLevel(const std::string& name, float fallback);

#endif
