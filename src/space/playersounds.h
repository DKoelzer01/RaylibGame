#ifndef PLAYERSOUNDS_H
#define PLAYERSOUNDS_H

// (#5252) The local player's sounds that follow from its state rather than from one call: the jump take-off, the jetpack,
// swimming and ladder strokes, damage over time, the low oxygen alarm, death, respawn and the dodge. Watched once a frame, so prediction replays
// and the server's numbers need no hooks of their own.

#include "playercues.h"

#include <vector>

class Scene;
class Player;
struct SurvivalState;

struct PlayerSoundSample {
    bool dead = false, grounded = true, onLadder = false, swimming = false, flying = false;
    bool suffocating = false, vacuum = false, starving = false, poisoned = false, burning = false, bleeding = false;
    float upSpeed = 0.0f;   // m/s against the ground
    float moved = 0.0f;     // m against the ground since the last sample
    int dodges = 0;
    float oxygen = 100.0f;      // %
    bool stepped = true;        // the player's own step ran (not aboard a rocket or ship, nor behind a loading screen)
    bool worldLoading = false;  // entering a world (a load, a new world, a join)
};

// The decisions, pure: the cues one sample raises after the last. now: SimTime().
struct PlayerSoundTracker {
    bool known = false;
    PlayerSoundSample last;
    float stroke = 0.0f;            // m swum or climbed since the last stroke's sound
    double nextJump = 0.0;
    double nextHurt[6] = {};        // suffocate, vacuum, starve, poison, burn, bleed
    double nextAlarm = 0.0;         // low oxygen; 0 again once refilled above the re-arm level
    void update(const PlayerSoundSample& s, double now, std::vector<PlayerCue>& out);
};

// stepped, worldLoading: as PlayerSoundSample's.
void PlayerSounds_Update(Scene& world, const Player& player, const SurvivalState& survival, bool stepped, bool worldLoading);

#endif
