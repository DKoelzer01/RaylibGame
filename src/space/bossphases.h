#ifndef BOSSPHASES_H
#define BOSSPHASES_H

// (#3095) Boss phase engine, slice 1: a seeded phase-order shuffler and the phase start times.
// Logic only (no world, no hook): a boss feeds it its phase list and a seed, so a fixed pattern can't be farmed.

#include <cstdint>
#include <vector>

namespace bossphases {

// (#3095) GUESS values, untested tuning, named in one block on purpose:
constexpr int kMaxPhases = 16;       // phase-list cap one fight may hold
constexpr int kShuffleTries = 32;    // shuffles until no two equal phases sit side by side
constexpr double kMinGap = 2.0;      // s: minimum gap between two consecutive phase starts
constexpr double kJitterBound = 0.5; // s: +- jitter around each phase's nominal start

// Fisher-Yates with an LCG seeded from `seed` (the constants of Move_RngStep in creatures.h), up to
// kShuffleTries tries, until no two equal phases are side by side (min-gap rule: the same telegraph
// never twice in a row); an impossible multiset (one phase over half the list) uses the tries and
// the last one is returned. The multiset of `phases` is kept; longer than kMaxPhases: the first
// kMaxPhases are used. Empty in: empty out.
std::vector<int> ShuffleOrder(const std::vector<int>& phases, uint32_t seed);

// Start time (s from fight start) of each phase of `order`: t[i] = i * kMinGap + (2*u - 1) * kJitterBound,
// u in [0,1) from an LCG seeded with `seed` (its own stream). 2*kJitterBound < kMinGap keeps
// consecutive starts at least kMinGap - 2*kJitterBound apart.
std::vector<double> PhaseTimes(const std::vector<int>& order, uint32_t seed);

}  // namespace bossphases
#endif
