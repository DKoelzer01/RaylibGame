#ifndef CREATURECUES_H
#define CREATURECUES_H

// (#5255) Creature and combat sounds beyond the creature framework's five events: elite shields, creature shots, the
// ceiling drop, theft, feint and large creatures' footfalls (one table row each, creaturecues.cpp), and the passive
// voices grazer, fowl and neutral ("creature_<event>_<voice>"). A file in resources/audio with the name replaces the
// synth. Audio v2 only. The character is a GUESS, tuned in playtest.

#include "dvec3.h"

#include <string>
#include <vector>

enum class CreatureCue {
    ShieldAbsorb, ShieldBreak,
    ShotStone, ShotSpear, ShotDart, ShotPass, ShotImpact,
    ShotHit, ShotParried, ShotBlocked, ShotDodged,
    Drop, Theft, Feint, Footfall,
    Count
};

const char* CreatureCue_Name(CreatureCue c);
void CreatureCue_Play(CreatureCue c);   // 2D: what meets the local player. Count: nothing
// At a place, on the Creatures bus, heard within the row's range. volume, pitch: on the row's. Count: nothing.
void CreatureCue_PlayAt(CreatureCue c, const DVec3& at, float volume = 1.0f, float pitch = 1.0f);
float CreatureCue_Range(CreatureCue c); // m: silent past it
// The synth behind a cue's or a passive voice's name. False: neither.
bool AudioSynth_CreatureCue(const std::string& name, unsigned seed, std::vector<float>& out);

#endif
