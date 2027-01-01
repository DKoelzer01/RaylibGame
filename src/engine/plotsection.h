#pragma once
#include <raylib.h>
#include "plots.h"
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

constexpr int kSectionGridSide = 5 * kSectionCells; // 80: key-2..key+2
enum SectionCellFlags : uint8_t { kCellOccupied = 1, kCellBlocksSky = 2, kCellGlass = 4, kCellFull = 8, kCellFreeMoved = 16, kCellMeshed = 32 };
struct SectionCell { uint8_t flags = 0; CellShape shape; Color color{ 0, 0, 0, 255 }; FreeXform xform; };
struct SectionInput {
    Int3 key;
    std::vector<SectionCell> grid; // kSectionGridSide^3, index ((z*80)+y)*80+x relative to key*16-32
    std::vector<Int3> ownCells;    // this section's cells, in build order
    std::vector<float> cellSky;    // parallel to ownCells, precomputed terrain sky 0..1
    bool skyProbes = false, sunShut = false, partAo = false, splitGlass = false;
    float aoStrength = 2.0f;
};
struct SectionMeshOut {
    std::vector<float> pos, nrm, sky; std::vector<unsigned char> col;
    std::vector<std::pair<size_t, size_t>> glassRanges; long skyCellReads = 0;
};
void Section_Mesh(const SectionInput& in, SectionMeshOut& out); // defined in a later chunk
extern const Vector3 kFaceN[6]; extern const Int3 kFaceD[6];
void Clip(std::vector<Vector3>& poly, Vector3 n, float d); // keep dot(n,p) <= d
std::vector<Vector3> CubeFace(int f); // unit cube face f, CCW from outside
float PolyArea(const std::vector<Vector3>& p);
void EmitPoly(const std::vector<Vector3>& poly, Vector3 n, Vector3 base, Color col,
              std::vector<float>& pos, std::vector<float>& nrm, std::vector<unsigned char>& colr);
template <class Blocks> float SunShutPack(bool sunShut, Blocks&& blocks, Int3 from, float terrainSky) {
    if (!sunShut) return 0.0f;
    bool shut = terrainSky < 0.45f;
    for (int dy = 0; dy < 16 && !shut; ++dy) shut = blocks(Int3{ from.x, from.y + dy, from.z });
    return shut ? 2.0f : 0.0f;
}
