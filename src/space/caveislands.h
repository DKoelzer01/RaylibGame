#ifndef CAVEISLANDS_H
#define CAVEISLANDS_H

// (#1116, #1465) Floating rock in cave chambers: for each chamber within R m of the start, the density on a 1 m grid over a
// box +-50 m across and +-28 m up around its centre (local frame); solid cells connected (6-neighbour) to the box's boundary
// are the surrounding rock, any other solid component floats. The user's rule (#1465): no cave kind may add floating rock,
// so the caves/islands scenario holds the total to today's budget. `--cave-islands R` prints it (print = true).

#include <atomic>

class PlanetField;

// (#2025) The measurement takes minutes of CPU, so a caller with a main loop runs it on a thread of its own and watches
// this: the rooms measured so far of the total, and `cancel` to end it early (the result is then incomplete).
struct CaveIslandsProgress {
    std::atomic<int> done{ 0 }, total{ 0 };
    std::atomic<bool> cancel{ false };
};

struct CaveIslands {
    int chambers = 0;
    long long pieces = 0, volume = 0;  // floating components and their m^3, over all chambers
    long long byHeight[8] = {};        // m^3 by mean height from the chamber centre: -28..+28 m in 8 bins
    long long byDistance[8] = {};      // m^3 by mean distance across from it: 0..72 m in 8 bins
    long long byFloor[7] = {};    // (#2025) chamber floating m^3 by height above the chamber floor: 0..28 m in 7 bands of 4 m
    long long byCeil[7] = {};     // by height below the chamber's dome top, the same 7 bands
    long long byFeature[5] = {};  // by nearest cave feature: boulder, column, sheet slab, tunnel wall, other
    int caverns = 0;                   // (#1465) large caverns (centre kind 4) within cavernRange, on a 2 m grid
    long long cavernPieces = 0, cavernVolume = 0;
    int sheets = 0;                    // (#1465) sheet caves (kind 5) within the same range, 2 m grid
    long long sheetPieces = 0, sheetVolume = 0;
    float seconds = 0.0f;
};

// The rooms are measured on up to 8 threads (each room's numbers are its own, so the totals don't depend on the threads).
CaveIslands CaveIslands_Measure(const PlanetField& pf, unsigned seed, float R, bool print, float cavernRange = 0.0f, CaveIslandsProgress* progress = nullptr);

#endif
