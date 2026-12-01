#ifndef WORLDTAINT_H
#define WORLDTAINT_H

// World taint (#2879): the strain and burden of automated magic goes into the world around the machine. A coarse
// per-body field of cells (kCellM metres a side, body-local), each holding a strength per mana kind in permille.
// Two layers per kind: temporary (fades with WorldTaint_Tick, cleansable) and permanent (Void and Rot only, never
// fades). Integer permille throughout so the field stays deterministic next to the 20 Hz factory sim.
//
// Read side for the visuals (#2771, Lighting and Graphics): WorldTaint_At, WorldTaint_Cells, WorldTaint_Version.
// Main thread only, no GL. `kind` is the mana kind index of mana.txt (Mana_Find); -1 means no taint.
// Not saved yet and no gameplay effects yet (burden, temperature, creature/plant tells): the field and its API first.

#include "dvec3.h"
#include <vector>

constexpr double kWorldTaintCellM = 32.0; // GUESS: a machine's neighbourhood; the visuals bake a texture over these

struct WorldTaintSample {
    int kind = -1;           // the dominant mana kind here, -1 for none
    float strength = 0.0f;   // 0..1
    bool permanent = false;  // the dominant kind's taint is (at least half) the permanent layer
};

struct WorldTaintCell {
    DVec3 centre;            // body-local centre of the cell
    double sizeM = kWorldTaintCellM;
    int kind = -1;
    float strength = 0.0f;
    bool permanent = false;
};

// Only Void and Rot taint is permanent (user ruling, round 6 on #2578).
bool WorldTaint_KindCanBePermanent(int kind);

// Adds `amountPermille` of `kind` to the cell holding `localPos`; clamped at 1000 per layer. `permanent` is ignored
// (stored as temporary) for kinds that cannot be permanent. Bumps the body's version when the field changes.
void WorldTaint_Add(int bodyId, const DVec3& localPos, int kind, int amountPermille, bool permanent);

// Fades every temporary entry of the body by `permille`; empty cells go. Bumps the version when anything changed.
void WorldTaint_Tick(int bodyId, int permille);

// Cleansing: removes up to `permille` of temporary taint (all kinds) from the cells within `radius` of `localPos`.
// Permanent taint stays. Returns the permille removed in total.
int WorldTaint_Cleanse(int bodyId, const DVec3& localPos, double radius, int permille);

WorldTaintSample WorldTaint_At(int bodyId, const DVec3& localPos);

// The tainted cells whose centre is within `radius` of `centre` (plus half a cell), in a fixed order (cell index).
void WorldTaint_Cells(int bodyId, const DVec3& centre, double radius, std::vector<WorldTaintCell>& out);

// Bumps whenever any cell of the body changes: a consumer re-bakes only on a new value.
unsigned WorldTaint_Version(int bodyId);

void WorldTaint_Clear(); // everything (a new world, and the tests)

#endif
