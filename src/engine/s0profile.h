#ifndef S0PROFILE_H
#define S0PROFILE_H

// (#4176, board 8487) The steady flow a river window starts from, so that little is left to settle: the river's water surface
// computed along it (a one-dimensional backwater profile on the solver's own bed), and the speed that carries its discharge.
//
// The river's columns are cut into sections kStepUm of way long, by their distance from where the river leaves (or from water
// that stands already). From there upstream each section's level follows from the one below by the energy equation with
// Manning's friction (n = 0.03, the solver's); where the bed drops too steeply for that, the water passes at critical depth.
// Then downstream from each such place: fast (supercritical) flow, until it has less momentum than the slow flow the first
// pass found (a hydraulic jump). A drop of over a metre between two sections is a fall: the water under it starts anew.
//
// What it leaves out, the settling still finds: the level's tilt across a bend, eddies, the grid's own resistance on a
// slanting narrow channel beyond a mean loss, 3D falls.
// Doubles, with + - * / and square roots only: the same result on every machine (no fused operations, no fast-math).

#include <cstdint>
#include <vector>

namespace s0sites {

struct ProfileIn {
    int W = 0;                      // columns a side, row by row
    std::vector<int64_t> bedUm;     // the solver's bed
    std::vector<int64_t> rateMm3s;  // the river's discharge there; 0: not a river's column, or not simulated
    std::vector<int64_t> levelUm;   // the level where it is given (the outlets', water that stands already); -1: to find
    std::vector<uint8_t> side;      // 1: ground the river may stand over where it is lower than its level; empty: none
    std::vector<int64_t> tableUm;   // PROTOTYPE
    std::vector<int> outlets;       // the columns the river leaves by; without a level there, the critical depth
};

struct Profile {
    std::vector<int32_t> roughE4; // PROTOTYPE
    std::vector<int64_t> levelUm;   // of the water surface, the ground beside the river included; -1: none found (no way down to an outlet)
    std::vector<int64_t> velX, velY; // of the column's water, 1e-9 m/s
    int sections = 0, critical = 0, fast = 0; // how many; at critical depth; in supercritical flow
};

Profile SteadyProfile(const ProfileIn& in);

} // namespace s0sites

#endif
