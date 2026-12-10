#pragma once
#include "microcell.h"
#include <vector>
struct MicroMask;
// Faces: 0 +x, 1 -x, 2 +y, 3 -y, 4 +z, 5 -z.
struct MicroQuad { uint8_t face = 0, material = 0, x = 0, y = 0, z = 0, du = 0, dv = 0; };
// (x,y,z) = min corner in bits (0..16) of the rectangle ON the face plane (+x face of bit x sits at x+1; -x face at x). Axes: u,v are the other two axes cyclic: face axis x -> u=y,v=z; axis y -> u=z,v=x; axis z -> u=x,v=y. du,dv = extents in bits (1..16).
struct MicroNeighbors { const MicroCell* cell[6] = {}; const MicroMask* part[6] = {}; }; // per face direction: the adjacent micro cell and the adjacent cell's part shape raster; nullptr = nothing there
void MicroMesh_Build(const MicroCell& c, const MicroNeighbors& n, std::vector<MicroQuad>& out); // appends; deterministic order: layer, face 0..5, slice 0..15, greedy
