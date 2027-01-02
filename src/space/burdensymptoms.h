#pragma once

#include <cstdint>

#include "dvec3.h"

class Planetoid;

// Burden symptoms, the visible half (#2403, Magic pass 2 U5; the magic doc section 6). Unsettled and up: a shimmer at the
// screen edges. Marked and up: a harmless wisp sometimes follows you (a cast shoos it). The shade (Overburdened) is a
// creature and comes in a later slice. Never unfair: nothing here touches the world, only the player's own view, and every
// symptom pauses while loading, paused, in a menu, asleep, in a fight or inside a shrine's ward. Behind RAYLIBGAME_MAGIC.

struct BurdenQuiet {            // when symptoms must not fire
    bool loading = false, paused = false, menu = false, asleep = false, fight = false, inWard = false;
    bool any() const { return loading || paused || menu || asleep || fight || inWard; }
};

// 0 below Unsettled; 0.25 at burden 20 rising to 1 at 100 (GUESS). Scales the edge shimmer's opacity and reach.
float Burden_ShimmerStrength(float burden);

struct BurdenWisp {
    bool present = false;
    float age = 0.0f;           // seconds since it appeared (it fades in and out)
    float untilNext = 60.0f;    // seconds of quiet left before the next chance of one
    float fadeOut = 0.0f;       // > 0: shooed or lost, fading (seconds left)
    unsigned rng = 0x9E3779B9u;
};

constexpr float kWispChanceEvery = 90.0f; // s between chances at Marked and up (GUESS)
constexpr float kWispChance = 0.5f;       // chance at each (GUESS)
constexpr float kWispStays = 25.0f;       // s it follows before drifting off (GUESS)
constexpr float kWispFade = 1.5f;         // s to fade in or out

void Wisp_Update(BurdenWisp& w, float burden, float dt, const BurdenQuiet& quiet);
void Wisp_Shoo(BurdenWisp& w);            // a cast shoos it
float Wisp_Alpha(const BurdenWisp& w);    // 0..1 for drawing
// Where it floats, relative to the player (m): a slow bob around the shoulder, in the player's right/up/forward frame.
void Wisp_Offset(const BurdenWisp& w, float& right, float& up, float& fwd);

// The shade (#2496): at Overburdened, once an in-game day, a weak creature is drawn to the player. It is announced (a toast
// and a subtitle) kShadeWarn s before it comes; quiet cancels the announcement (the day is not used up). It fades if its
// player gets kShadeLeash m away for kShadeLeashFor s. The rules are pure; the game spawns, tracks and removes the creature.
struct BurdenShade {
    long long lastDay = -1;     // the in-game day one last came (one a day)
    float warnIn = -1.0f;       // >= 0: announced, coming in this many seconds
    bool present = false;       // the creature is out
    float away = 0.0f;          // seconds its player has been past the leash
};
enum class ShadeAct { None, Warn, Summon, Dismiss };

constexpr float kShadeBurden = 80.0f;    // Overburdened
constexpr float kShadeWarn = 4.0f;       // s from the announcement to its coming (GUESS)
constexpr float kShadeDist = 18.0f;      // m from the player it appears (GUESS)
constexpr float kShadeLeash = 45.0f;     // m: a player this far away has left it (GUESS)
constexpr float kShadeLeashFor = 5.0f;   // s past the leash before it fades (GUESS)

// day: the in-game day number; dist: the shade's distance to its player (m; < 0 unknown, e.g. another body: counts as away).
ShadeAct Shade_Update(BurdenShade& s, float burden, long long day, float dist, float dt, const BurdenQuiet& quiet);
void Shade_Gone(BurdenShade& s);          // it fell, or could not be placed

class Scene;
void BurdenSymptoms_Update(Scene& world, float dt);   // local player: advances the wisp and the shade (from the magic update)
uint64_t BurdenSymptoms_ShadeId();                    // the shade's animal net id, 0 none (tests)
bool BurdenSymptoms_RemoteInWard(Planetoid* body, const DVec3& worldPos); // whether a remote host's world position is inside a shrine's ward
void BurdenSymptoms_HostShade(Scene& world, uint32_t session, float burden, Planetoid* body, const DVec3& worldPos, float dt);
void BurdenSymptoms_HostShadeDrop(uint32_t session); // despawn its shade (if any) and erase its state
uint64_t BurdenSymptoms_HostShadeId(uint32_t session); // tests: 0 none
void BurdenSymptoms_HostShadeClearAll();               // despawn every remote shade and drop all their state
bool BurdenSymptoms_HostShadeHasState(uint32_t session); // tests: whether the session has any shade state
void BurdenSymptoms_DrawHUD();                        // the edge shimmer
void BurdenSymptoms_Draw3D(Scene& world);             // the wisp
void BurdenSymptoms_Shoo();                           // (#1253) the local player cast: the wisp drifts off
