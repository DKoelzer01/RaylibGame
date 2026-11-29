#pragma once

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

class Scene;
void BurdenSymptoms_Update(Scene& world, float dt);   // local player: advances the wisp (called from the magic update)
void BurdenSymptoms_DrawHUD();                        // the edge shimmer
void BurdenSymptoms_Draw3D(Scene& world);             // the wisp
void BurdenSymptoms_Shoo();                           // (#1253) the local player cast: the wisp drifts off
