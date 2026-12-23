#ifndef PLAYERCUES_H
#define PLAYERCUES_H

// (#5252) The player's movement, survival and combat sounds: one table row each (playercues.cpp), synthesised from the row's
// recipe. A file in resources/audio with the row's name replaces it. The character is a GUESS, tuned in playtest.

#include "audiomixer.h" // AudioPriority

#include <string>
#include <vector>

// A synth recipe (also creaturecues.cpp's): `hits` equal bursts over `seconds`, each a tone sliding f0 -> f1 (tone = its
// share) plus low-passed noise (noise = its share, lp = the one-pole coefficient: small = dull), fading at `decay` 1/s.
// decay 0: a seamless loop (the jetpack). stepped: each burst holds one pitch, f0 for the first to f1 for the last (hits >= 2).
struct CueRecipe { float seconds, f0, f1, tone, noise, lp, decay; int hits; bool stepped = false; };
std::vector<float> Cue_Synth(const CueRecipe& r, unsigned seed);   // peak 0.7

enum class PlayerCue {
    Jump, Jetpack, Swim, Climb,
    HurtSuffocate, HurtVacuum, HurtStarve, HurtPoison, HurtBurn, HurtBleed, Death, Respawn, Eat,
    Dodge, Ability, Swing, HitMelee, BowShot, Throw, Windup, WindupHeavy, Bite, Block, Parry,
    GravePickup, WaterScoop, WaterPour, DartHiss, MeteorImpact,
    OxygenLow, OxygenCritical,
    Count
};

const char* PlayerCue_Name(PlayerCue c);
AudioPriority PlayerCue_Priority(PlayerCue c);
// Plays the cue for the local player (2D). The old engine (v2 off) plays the placeholder effect the event had before, or
// nothing where it was silent. scale: on the volume (a distant meteor).
void PlayerCue_Play(PlayerCue c, float scale = 1.0f);
// The cue for a creature's hit on the local player, by what met it. Count: dodged (the dodge has its own cue).
PlayerCue PlayerCue_ForHit(bool parried, bool dodged, bool blocked);
// Plays it; a dodged hit is silent with v2 on and keeps the old engine's effect with v2 off.
void PlayerCue_PlayHit(bool parried, bool dodged, bool blocked);
// The synth behind a cue's name (audio.cpp's procedural dispatch). False: not a player cue.
bool AudioSynth_PlayerCue(const std::string& name, unsigned seed, std::vector<float>& out);

#endif
