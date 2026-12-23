#ifndef CREATURESOUNDS_H
#define CREATURESOUNDS_H

// Creature sounds (#1246, audio plan #1003 step 11): the creature framework's events (#1223: gCreatureEvent - idle, alert,
// the attack's telegraph at its wind-up, hurt, death) played where the creature is, on the Creatures bus. A row's own
// sound name (creatures.txt sound_<event>=) plays when the asset slot has it; otherwise the procedural voice of its
// faction ("creature_<event>_<faction>": beast growls, lurker rattles, scavenger screeches, ooze gurgles, undead moans,
// construct tones), pitched a little per species. Telegraphs are Critical (never dropped, captioned as important with an
// edge arc, #1244); creatures alerted to or fighting the player near by raise the music's danger layer (#1245).
// Audio v2 only; no change to the creature code (it only calls the hook).

#include "audiomixer.h" // AudioPriority
#include "creaturecues.h"
#include "creatures.h"
#include "dvec3.h"
#include "netid.h"

#include <string>

// Pure helpers (tested).
// The voice for a faction: one of the six procedural voices ("beast" for factions without their own).
const char* CreatureSound_Voice(const std::string& faction);
// The procedural fallback's name for an event and a faction ("creature_telegraph_lurker").
std::string CreatureSound_Fallback(CreatureEvent e, const std::string& faction);
AudioPriority CreatureSound_Priority(CreatureEvent e);
// A species' pitch (0.88..1.12, from its id): two species of one faction sound apart.
float CreatureSound_Pitch(const std::string& species);
// How much an event near the player (at `dist` m) raises the danger layer (0..1).
float CreatureSound_Danger(CreatureEvent e, float dist);

// ---- (#5255) Wildlife, settlers, shields, shots, footfalls ----
// The voice of a passive wildlife species (no creatures.txt row): "grazer" or "fowl"; nullptr for any other.
const char* CreatureSound_PassiveVoice(const std::string& species);
// The sound of a species' event when its row names none: passive wildlife by species, settlers (faction "villager") the
// neutral voice with no idle or alert call (""), everything else CreatureSound_Fallback.
std::string CreatureSound_Name(const std::string& species, const std::string& faction, CreatureEvent e);
constexpr float kPassiveIdleEvery = 90.0f;  // s between one animal's idle calls, on average (GUESS)
// What a hit on an elite shield sounds like: nothing absorbed: Count; emptied: the break.
CreatureCue CreatureSound_ShieldCue(float shieldLeft, float absorbed);
// A creature's shot that met the local player.
CreatureCue CreatureSound_ShotCue(bool parried, bool dodged, bool blocked);
// Whether a shot's owner is a creature: players' shots sound in ranged.cpp.
bool CreatureSound_FromCreature(uint64_t owner);
// Footfalls: large creatures only (longest side from 1.3 m, grown; settlers none), one a gait cycle, at most one every
// kFootfallGap s from all creatures together (the voice pool). GUESS numbers.
constexpr float kLargeCreature = 1.3f;
constexpr double kFootfallGap = 0.12;
bool CreatureSound_IsLarge(float longestSide, float age, const std::string& faction);
bool CreatureSound_Stepped(float gaitBefore, float gaitAfter);
bool CreatureSound_FootfallAllowed(double now, double& last); // takes the slot when it is free
void CreatureSounds_Footfall(const DVec3& at, float longestSide); // a large creature's step there

void CreatureSounds_Init();               // installs the hook (keeps any hook already set and calls it too)
void CreatureSounds_Update(float dt);     // once a frame: the danger layer, decaying

#endif
