#ifndef CAVEKINDS_H
#define CAVEKINDS_H

// (#1465 infrastructure, step 2) Cave segment kinds as a table: a segment's kind (s[15]) picks one row, and the CPU
// (voxel.cpp CaveGraphDistance) and the GPU (terrain.glsl caveGraphDistance) read the same parameters, so a new kind
// (sheet, cavern, ice, crystal) is a row here plus its segments, and goes through the same wall-noise code (the user's
// rule: every cave uses today's walls). The GLSL copy is generated from this table when a compute shader is loaded
// (CaveKinds_Glsl, the `#pragma cave_kinds` line in terrain.glsl), so the two can't drift.
//
// Today's four rows reproduce the old inline rules exactly (bit-identical density, --test-terrain-gpu, --cave-stats hash).

#include <string>

enum class CaveKind : int { Passage = 0, Mouth = 1, Solid = 2, Chamber = 3, Cavern = 4, Sheet = 5, Geode = 6, Fissure = 7, Alcove = 8 };

struct CaveKindDef {
    const char* name;
    int solid;          // 1: a solid inside (aprons, lips, boulders, columns): solid = max(solid, r - distance), no bore
    float outline;      // the large-scale outline noise's weight on the bore (passages 0.2; mouths' noise-cut 0.4)
    int lopsided;       // 1: taller on one side (mouths)
    float rubble;       // rubble mounds on the floor, x max(0, rubble noise) (mouths 0.35)
    float fixedLevel;   // >= 0: the floor level as a share of the bore instead of the wandering noise level (mouths 0.45)
    float floorR;       // > 0: a level floor this share of the radius down (chambers 0.4: boulders sit on it), else level x bore
    int tilt;           // 1: the floor tilts with the tilt noise (passages); 0: level
    int scaleToPassage; // 1: swell and outline scaled by min(1, 8 m / r): at a passage's size on a big bore (chambers, #1116)
    float intrude;      // the wall noise's reach as a share of the bore (0.55; mouths 0.65)
    float outcropCap;   // > 0: wall outcrops at most this many metres (chambers 4, #1116: floating rock), else the bore's
    int wander;         // 1: the roof pockets and the sideways wander scaled by min(1, 8 m / r) too (caverns: at full size they
                        //    fold a big dome and leave floating rock, --cave-islands)
    float crease;       // the wall noise's crease term (hard-edged ~3 m ridges) x this (1; chambers 0.5, #2431: floating rock)
    int slot;           // 1: the wall noise is looked up at a point squeezed toward the wall in the kind's own (flattened) measure, not by the
                        //    plain distance from the axis (fissures: against a slot's half-height the plain one stretched the
                        //    noise ~10x up the walls at mid-height, into thin fins)
};

constexpr CaveKindDef kCaveKinds[] = {
    //  name       solid outline lop rubble level floorR tilt scale intrude cap   wander crease slot
    { "passage",   0,    0.2f,   0,  0.0f,  -1.0f, 0.0f,  1,   0,    0.55f,  0.0f, 0,     1.0f, 0 },
    { "mouth",     0,    0.4f,   1,  0.35f, 0.45f, 0.0f,  0,   0,    0.65f,  0.0f, 0,     1.0f, 0 },
    { "solid",     1,    0.2f,   0,  0.0f,  -1.0f, 0.0f,  0,   0,    0.55f,  0.0f, 0,     1.0f, 0 },
    // (#2431) roof pockets and wander at a passage's size, as the caverns: at full size the pockets (the roof x1-1.5 over
    // ~5 m) fold the dome along vertical rays and leave floating rock (--cave-islands 800, seed 42: 825 -> 340 m^3 without them).
    // The crease term at half weight: its hard ridges shed sub-metre crumbs (30 chambers: 472 -> 353 m^3; off 350; the large
    // forms keep the outcrops' size, #1022)
    { "chamber",   0,    0.2f,   0,  0.0f,  -1.0f, 0.4f,  0,   1,    0.55f,  4.0f, 1,     0.5f, 0 },
    // (#1465) a large cavern (r 50-150 m, rare and deep): the chamber's rules exactly (swell and outline at a passage's
    // size, a level floor, outcrops capped at 4 m: the floating-rock control), and its roof pockets and wander at that size too
    { "cavern",    0,    0.2f,   0,  0.0f,  -1.0f, 0.4f,  0,   1,    0.55f,  4.0f, 1,     1.0f, 0 },
    // (#1465) a sheet cave: a wide, low bedding-plane passage (half-width 12-25 m, height x0.12-0.2) in layered rock: a level
    // floor at the noise level (no tilt: along the bedding), swell, outline, pockets and wander at a passage's size, outcrops
    // capped at 3 m (they stay in the low roof)
    { "sheet",     0,    0.2f,   0,  0.0f,  -1.0f, 0.0f,  0,   1,    0.55f,  3.0f, 1,     1.0f, 0 },
    // (#1474) a geode: a small hollow (r 1-3 m) in a gem formation (gem_formations.txt, shape geode), lined with crystals
    // (the ore layer's material). Round: no outline term, the "floor" a full radius down (none), no tilt; swell, pockets and
    // wander at a passage's size; wall outcrops capped at 0.5 m (crystal knobs, not boulders). Never connected to a passage.
    { "geode",     0,    0.0f,   0,  0.0f,  -1.0f, 1.0f,  0,   1,    0.55f,  0.5f, 1,     1.0f, 0 },
    // (#1076) a fault fissure: a tall narrow slot along a fault line. The segment's `up` lies ACROSS the slot (level, at right
    // angles to the strike) and its radius is the slot's half-height, so `flat` (0.05-0.2) is width over height: the distance
    // stays true along the height and the strike and only grows faster across the width, and the gather box and the
    // single-sample bound are a hall's (a tall `flat` on a level radius would read 10 m over the slot as under 1 m from it,
    // and every block for hundreds of metres above would have to list it). No floor cut (the "floor" would be one wall: a
    // full radius away), no tilt, swell, outline, pockets and wander at a passage's size; the wall noise uncapped, so it is
    // a passage's share of the width (a clear core half the width, as every passage), looked up in the slot's own measure (slot 1).
    { "fissure",   0,    0.2f,   0,  0.0f,  -1.0f, 1.0f,  0,   1,    0.55f,  0.0f, 1,     1.0f, 1 },
    // (#2528) Alcove: a walk-behind recess at a waterfall lip (surface-model.md step 7). The recess is its own branch
    // in CaveGraphDistance / terrain.glsl caveGraphDistance reading the record's a/b/up/radius/flat fields; the table
    // columns are unused (all zero; solid 0: carved).
    { "Alcove",     0,    0.0f,   0,  0.0f,   0.0f, 0.0f,  0,   0,    0.0f,   0.0f, 0,     0.0f, 0 },
};
constexpr int kCaveKindCount = (int)(sizeof(kCaveKinds) / sizeof(kCaveKinds[0]));
// (#2025) smooth-min merge radius (m) for the bore cuts; emitted as kSminK; RAYLIBGAME_CAVE_MINWALL=0 turns it off.
constexpr float kSminK = 5.0f;

// A segment's stored kind (a float, s[15]) -> its row: the nearest whole kind, clamped (past the last: the last, as the
// old `kind > 2.5` read anything above as a chamber; below 0: a passage).
inline int CaveKind_Index(float k) {
    const int i = (int)(k + 0.5f);
    return k < 0.5f ? 0 : i >= kCaveKindCount ? kCaveKindCount - 1 : i;
}

// The table as GLSL const arrays (kCK_* indexed by kind), for terrain.glsl's `#pragma cave_kinds` line.
std::string CaveKinds_Glsl();

#endif
