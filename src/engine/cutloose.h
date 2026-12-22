#ifndef CUTLOOSE_H
#define CUTLOOSE_H

// #215: the runtime cut-loose pass after a carve. A brush stroke can slice off a chunk of ground that no longer
// touches the world (an overhang undercut, a bridge's last pillar); that loose rubble stays floating and lit like the
// terrain it fell out of. This pass flood-fills the solid components around the carve and carves away the small ones
// (they come down, credited to the player). Pure module: it only reads a DensityField and returns TerrainEdits, so no
// Planetoid and no world are needed - tests and the game call the same thing.

#include <vector>

#include "voxel.h" // Vector3, TerrainEdit, VoxelMaterial, ISO_LEVEL, DensityField, TerrainDeltas

struct CutLooseResult {
    std::vector<TerrainEdit> edits;   // one 1.3 m radius carve sphere per removed cell, deterministic order
    float volume = 0.0f;              // m^3 of ground removed (cells * 0.5^3)
    VoxelMaterial material = VoxelMaterial::Rock; // dominant material among the removed cells
    bool aborted = false;             // the 4096 visited-cell cap was hit: edits empty, nothing carved
};

// Samples a box of kStep-spaced cells around `centre`, flood-fills the solid components that start inside the brush
// and returns the carve spheres for every component not held by the world (see the constants in cutloose.cpp).
// `deltas` may be null (no player edits to account for). The field is read, never changed.
CutLooseResult CutLoose_AfterCarve(const DensityField& field, const TerrainDeltas* deltas,
                                   Vector3 centre, float brushRadius);

#endif // CUTLOOSE_H
