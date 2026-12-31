#ifndef AUDIOSYNTH_SPELLS_H
#define AUDIOSYNTH_SPELLS_H

// (#5254) Procedural spell and ritual cues. Three spell recipes, each voiced by the mana kind's id ("spell_windup_<kind>",
// "spell_release_<kind>", "spell_impact_<kind>"; kind "none" when a spell has none), and "potion_drink", "essence_fizzle",
// "ritual_start", "ritual_refuse". Recordings of the same name in resources/audio replace them. Mono float PCM at 44.1 kHz.

#include <string>
#include <vector>

constexpr float kSpellWindupSeconds = 0.7f; // the wind-up recipe's length at pitch 1

// False: not a spell cue.
bool AudioSynth_SpellCue(const std::string& name, unsigned seed, std::vector<float>& out);

#endif
