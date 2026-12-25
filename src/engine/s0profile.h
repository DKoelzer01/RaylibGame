#ifndef S0PROFILE_H
#define S0PROFILE_H

// (#4176, board 8487) The steady flow a river window starts from, so that little is left to settle: the river's water surface
// computed along it (a one-dimensional backwater profile on the solver's own bed), and the speed that carries its discharge.
//
// The river's columns are cut into sections kStepUm of way long, by their distance from where the river leaves (or from water
// that stands already). From there upstream each section's level follows from the one below by the energy equation with
// Manning's friction (the columns' roughness, the solver's); where the bed drops too steeply for that, the water passes at critical depth.
// Then downstream from each such place: fast (supercritical) flow, until it has less momentum than the slow flow the first
// pass found (a hydraulic jump). A drop of over a metre between two sections is a fall: the water under it starts anew.
//
// What it leaves out, the settling still finds: the level's tilt across a bend, eddies, the grid's own resistance on a
// slanting narrow channel beyond a mean loss, 3D falls.
// Doubles, with + - * / and square roots only: the same result on every machine (no fused operations, no fast-math).

#include <cstdint>
#include <memory>
#include <vector>

namespace swe { struct RiverBed; }

namespace s0sites {

// (#6008) The river as generated, per column, row by row: what its friction is computed from.
struct RoughIn {
    int W = 0;                      // columns a side
    std::vector<int64_t> bedUm;     // the ground, as generated: without the player's edits
    std::vector<int64_t> levelUm;   // the generated water surface; -1: none
    std::vector<int64_t> rateMm3s;  // the river's discharge there
    std::vector<int32_t> widthMm;   // the river's width there; 0: not a river's column
    std::vector<int32_t> carvedUm;  // its channel's depth
};

constexpr int kRoughE4 = 300, kMaxRoughE4 = 10000; // Manning's n * 1e4: the solver's own bed; the most a river gets (GUESS: a stream over boulders)

// (#6008) Manning's n * 1e4 per column with which the river carries its discharge at the generated level: n = K sqrt(S) / Q, K the
// sum of depth^(5/3) over the cross-section through the column (square to the surface's fall), S the fall of the generated
// surface within kSlopeReach columns of it. It counts for the water up to that level only (swe::RiverBed). The generator fills a channel 0.8 to 1 m deep on any slope; at n = 0.03 a steep one drains to 0.2 m.
// From the generated river alone, so the same in every window (but where the window's edge cuts the cross-section), and never
// under kRoughE4: where the level is one that the discharge holds by itself (a generator that follows the flow), and off the
// rivers, the bed is the solver's own.
//
// Over that level a wave runs at the solver's own n, but on a bed that falls more than about 2 cm a metre that is a flow over
// Froude 1.5, which breaks up into roll waves by itself (0.45 m high at 8%, on a river nobody touched). So there the water over
// the level has at least the n of that limit, kRollN sqrt(S), S the generated fall over kSlopeReach columns each way: 0.035 at
// 3%, 0.057 at 8%. Never more than the river's own n. From the ground too: nothing switches while water runs.
constexpr double kRollN = 0.2; // d^(1/6) / (1.5 sqrt(g)), d 0.8 m
struct Rough { std::vector<uint16_t> nE4, overE4; }; // swe::RiverBed's
Rough RiverRoughness(const RoughIn& in);

struct ProfileIn {
    int W = 0;                      // columns a side, row by row
    std::vector<int64_t> bedUm;     // the solver's bed
    std::vector<int64_t> rateMm3s;  // the river's discharge there; 0: not a river's column, or not simulated
    std::vector<int64_t> levelUm;   // the level where it is given (the outlets', water that stands already); -1: to find
    std::vector<uint8_t> side;      // 1: ground the river may stand over where it is lower than its level; empty: none
    std::shared_ptr<const swe::RiverBed> rough; // null: kRoughE4 everywhere
    std::vector<int> outlets;       // the columns the river leaves by; without a level there, the critical depth
};

struct Profile {
    std::vector<int64_t> levelUm;   // of the water surface, the ground beside the river included; -1: none found (no way down to an outlet)
    std::vector<int64_t> velX, velY; // of the column's water, 1e-9 m/s
    int sections = 0, critical = 0, fast = 0; // how many; at critical depth; in supercritical flow
};

Profile SteadyProfile(const ProfileIn& in);

} // namespace s0sites

#endif
