#ifndef MENACE_H
#define MENACE_H

// The cave menace director (#3690, docs/project/design/creature-menace.md): one level per player, raised by that player's
// noise near cave creatures. At the cap the creatures round the player go home for a while. Logic only: animals.cpp feeds
// it and the host alone decides. Not saved. Every number is a GUESS.
namespace MenaceTune {
    constexpr float kCap = 100.0f;
    constexpr float kMiddle = 60.0f;      // band start (below kCap): a cave creature drifts toward a heard noise and calls
    constexpr float kDriftSpeed = 0.3f;   // walk speed (BrainOut speed 0..1) for the middle-band drift
    constexpr double kCallGap = 4.0;      // s between middle-band calls
    constexpr float kPerLoudness = 5.0f;    // menace per unit of noise loudness (a dig stroke 6, a melee hit 10, a walking step 2)
    constexpr float kDecay = 3.0f;          // menace lost per second
    constexpr double kBatch = 0.4;          // s: noises this close together count once, as the loudest
    constexpr double kWithdrawFor = 30.0;   // s the creatures stay away after the cap; the level starts again from 0
    constexpr float kReach = 48.0f;         // m: noise counts with a cave creature this near; creatures this near withdraw
}

struct Menace {
    float level = 0.0f;
    double at = 0.0;               // when the level was last brought up to date
    double batchAt = -1e9;         // the running batch: when it began and its loudest noise
    float batchLoud = 0.0f;
    double withdrawUntil = -1.0;
};

inline bool Menace_Withdrawing(const Menace& m, double now) { return now < m.withdrawUntil; }
inline bool Menace_Middle(float level) { return level >= MenaceTune::kMiddle && level < MenaceTune::kCap; }
float Menace_Level(const Menace& m, double now);              // with the decay up to now
void Menace_Noise(Menace& m, float loudness, double now);
bool Menace_On();                                             // RAYLIBGAME_MENACE=0: off (A/B)

#endif
