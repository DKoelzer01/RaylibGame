#ifndef ANIMCLOCK_H
#define ANIMCLOCK_H

#include <cmath>

// (#4843) The animation clock is wrapped before it goes into a float (a shader uniform, a sinf), and the wrap is only
// unseen when the period is a whole number of cycles of every rate that reads it. Add a rate: check it against its period.
// kSinClockPeriod = 20 pi s: every sin rate that is a multiple of 0.1 rad/s (tree sway, grass, lava pulse, fire flicker).
inline constexpr double kSinClockPeriod = 62.83185307179586;
// The ward dome's drift (ward.fs: 0.05 rad/s): one full turn.
inline constexpr double kWardClockPeriod = 2.0 * kSinClockPeriod;
// waterfall.fs: its noise repeats every 32 cells and scrolls by time * {0.5, 0.7, 1.3} and time * b/255 * {2, 3, 9}
// (the #6033 trial's sheet: its baked tile repeats every 8 s).
inline constexpr double kWaterfallClockPeriod = 16320.0;

inline float WrappedClock(double t, double period) { return (float)std::fmod(t, period); }

#endif
