#pragma once
#include <raylib.h>
#include "microcell.h"
#include "plots.h"
#include <unordered_map>
#include <unordered_set>
#include <vector>
struct MicroMask;
// Faces: 0 +x, 1 -x, 2 +y, 3 -y, 4 +z, 5 -z.
struct MicroQuad { uint8_t face = 0, material = 0, x = 0, y = 0, z = 0, du = 0, dv = 0; };
// (x,y,z) = min corner in bits (0..16) of the rectangle ON the face plane (+x face of bit x sits at x+1; -x face at x). Axes: u,v are the other two axes cyclic: face axis x -> u=y,v=z; axis y -> u=z,v=x; axis z -> u=x,v=y. du,dv = extents in bits (1..16).
struct MicroNeighbors { const MicroCell* cell[6] = {}; const MicroMask* part[6] = {}; }; // per face direction: the adjacent micro cell and the adjacent cell's part shape raster; nullptr = nothing there
void MicroMesh_Build(const MicroCell& c, const MicroNeighbors& n, std::vector<MicroQuad>& out); // appends; deterministic order: layer, face 0..5, slice 0..15, greedy

MicroCell MicroCell_Downsample(const MicroCell& c); // far LOD: 4x4x4-bit blocks (bx,by,bz in 0..3) become solid if >=16 bits set

struct MicroSectionInput {
    Int3 key; // section key; its cells are key*16 .. key*16+15
    std::unordered_map<Int3, MicroCell> cells; // copies: the section's micro cells and the ring of cells around it
    std::unordered_map<Int3, MicroMask> masks; // part shape raster of cells holding a part (same range)
    std::unordered_map<Int3, float> sky; // per micro cell sky exposure 0..1; missing = 1
    std::unordered_set<Int3> sunShut; // (#4881) cells Minimal gives no direct sun: y carries +2
    std::vector<Color> matColor; // by material id; alpha = pattern id
    bool far = false; // far LOD: downsample cells by 4x4x4-bit blocks before meshing
};
struct MicroSectionMesh {
    std::vector<float> pos, nrm, sky;
    std::vector<unsigned char> col;
    int triangles() const { return (int)pos.size() / 9; }
};
void MicroSection_Mesh(const MicroSectionInput& in, MicroSectionMesh& out); // pure, no GL, thread safe; appends
