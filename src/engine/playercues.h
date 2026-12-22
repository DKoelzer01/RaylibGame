#ifndef PLAYERCUES_H
#define PLAYERCUES_H

// (#5252) The player's movement, survival and combat sounds: one table row each (playercues.cpp), synthesised from the row's
// recipe. A file in resources/audio with the row's name replaces it. The character is a GUESS, tuned in playtest.

#include "audiomixer.h" // AudioPriority

#include <string>
#include <vector>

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
