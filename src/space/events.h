#ifndef EVENTS_H
#define EVENTS_H

// World events (#177), first: meteor showers. (#2716, user 2026-11-30) Each player has a timer: a shower comes a random
// 1-2 hours of world time after their last one (the first 1-2 h after they appear), rolled by the authority (single-player
// or the host) on the gameplay RNG. One shower at a time: two minutes of streaks across the sky for every player whose sky
// is dark (cosmetic, per viewer), and two meteors that come down 80-180 m from the player it was for, on dry land (none
// when that player is off the ground: they burn up). A player whose timer comes due during another's shower waits for it
// to end; one who isn't there when due waits 1-2 h afresh from their return, and a world-time jump (an idle server catching up, #2691)
// brings at most one shower each. A --host process's own player is a stand-in at the spawn: it has no timer (on the
// 47-h idle playtest server every shower landed there, #2691). Each impact flashes, throws up dust, carves a crater and
// leaves a hot, glowing meteorite (PartType::Meteorite) at its bottom: broken apart it gives nickel-iron and now and then
// platinum or iridium ore, otherwise found only in space. A client never rolls: it applies the host's shower
// (Events_ApplyShower) and receives the impacts as world edits.

#include <cstdint>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>

// Tuning (user, 2026-11-30, #2716): a player's next shower comes this long (world time, uniform) after their last.
// (Was 5% world-wide per 10 game minutes, user 2026-11-15: a mean of 3.3 h, but every player's sky.)
constexpr double kMeteorShowerMinGapSeconds = 3600.0, kMeteorShowerMaxGapSeconds = 7200.0;

class Scene;
class Planetoid;

struct EventsShower { double start = -1.0, end = -1.0; uint32_t id = 0; }; // what the host sends its clients

void Events_Update(Scene& world, float dt);  // the authority's roll and impacts, then this viewer's streaks
void Events_Draw3D(Scene& world);          // the streaks
void Events_AddLights(Scene& world);       // impact flashes and hot meteorites into world.localLights (#139)
void Events_Reset();
void Events_Save(FILE* f);
bool Events_LoadLine(const char* tok, FILE* f);
bool Events_ShowerOn();
long long Events_LastImpactTick();         // the sim tick of the last meteorite that came down; -1 before any (#2735)
void Events_ForceShower();                 // tests and debugging: a shower now (its meteors near any player on the ground)
void Events_SetLocalPlayerTimer(bool on);  // false: the local player gets no showers (a --host server's stand-in; #2716)
int Events_PlayerTimers();                 // players with a shower timer (tests)
EventsShower Events_GetShower();
void Events_ApplyShower(const EventsShower& s); // a client: the host's shower
uint32_t Events_ShowerCount();             // showers so far in this world
void Events_ImpactTargets(int& atPlayer, int& atCentres); // where meteorites landed so far (tests)
// Tests: a meteor comes down `dist` metres from the player on a bearing (radians): true if it landed (dry ground).
bool Events_TestImpact(Scene& world, Planetoid& body, float dist, float bearing);
// (#4308) What a broken meteorite gives, rolled on the game stream (the authority rolls, #316): 6-10 nickel-iron ore, 35%
// 2 platinum ore, 12% 1 iridium ore, and (GUESS numbers) 15% 1-2 meteoric iron ore, the magic metal's world source.
std::vector<std::pair<std::string, int>> Events_MeteoriteLoot();
int Events_Streaks();                      // streaks drawn so far (tests)
// (#2732) A meteor's crater and meteorite land over a few frames (the terrain folds on a worker): these finish them now
// (before a save) and count the ones still landing (tests).
void Events_FinishLandings();
int Events_PendingLandings();
int Events_LandedLater();                  // landings that finished on a later frame (tests)

#endif
