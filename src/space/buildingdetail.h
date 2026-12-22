#ifndef BUILDINGDETAIL_H
#define BUILDINGDETAIL_H

#include "plots.h"
#include <vector>
#include <cmath>

// Return the first orientation whose piece material fills the half of its cell facing -outward. Derived from
// Plot::Footprint; deterministic 0.5 m integer-cell scan.
inline int DetailOrient(PartType type, const Int3& outward) {
    for (int o = 0; o < 24; ++o) {
        std::vector<std::pair<Int3, CellShape>> footprint;
        Plot::Footprint(Part{ type, { 0, 0, 0 }, (uint8_t)o, 0 }, footprint);
        if (footprint.size() != 1) continue;
        const CellShape shape = footprint[0].second;
        auto isWallSide = [&](int i) {
            return std::fabs(shape.n[i].x - (float)outward.x) < 1e-6f
                && std::fabs(shape.n[i].y - (float)outward.y) < 1e-6f
                && std::fabs(shape.n[i].z - (float)outward.z) < 1e-6f;
        };
        auto hasHalfPlaneDistance = [&](int i) { return std::fabs(std::fabs(shape.d[i]) - 0.5f) < 1e-6f; };
        if (type == PartType::Panel) {
            if (shape.planes == 1 && isWallSide(0) && hasHalfPlaneDistance(0)) return o;
        } else if (type == PartType::Post) {
            if (shape.planes == 2 && std::fabs(shape.n[0].y) < 1e-6f && std::fabs(shape.n[1].y) < 1e-6f
                && ((isWallSide(0) && hasHalfPlaneDistance(0)) || (isWallSide(1) && hasHalfPlaneDistance(1)))) return o;
        }
    }
    return 0;
}

// Wall run: a segment of wall with detail parts placed along it.
struct WallRun { Int3 base{}; int axis = 0; int length = 0; int height = 0; Int3 outward{}; }; // axis 0 = along +x (cells advance along Int3{1,0,0}; axis kept for later slices); outward = signed unit vector on the other horizontal axis; base = first ground cell; height = cells above it.

constexpr int kPostSpacingCells = 5; // GUESS: 2.5 m spacing
constexpr int kFrameRowCells = 1; // 1 cell out
constexpr int kEaveRowCells = 2; // 2 cells out

inline std::vector<Part> BuildingDetail_Frame(const WallRun& run) {
    std::vector<Part> parts;
    if (run.length <= 0 || run.height <= 0) return parts; // a degenerate run gives no pieces (parts is the empty result vector).
    std::vector<int> postI;
    for (int i = 0; i < run.length; i += kPostSpacingCells) postI.push_back(i);
    if (postI.back() != run.length - 1) postI.push_back(run.length - 1); // the last cell always gets a post column; no duplicate when spacing reaches it. postI is non-empty here because the guard returns for length <= 0.
    
    // Posts
    for (int i : postI) {
        for (int y = 0; y < run.height; ++y) {
            Int3 cell;
            cell.x = run.base.x + i * 1 + kFrameRowCells * run.outward.x;
            cell.y = run.base.y + y;
            cell.z = run.base.z + i * 0 + kFrameRowCells * run.outward.z;
            int o = DetailOrient(PartType::Post, run.outward);
            parts.push_back(Part{ PartType::Post, Plot::SingleCellOrigin(Part{ PartType::Post, cell, (uint8_t)o, 0 }, cell), (uint8_t)o, 0 });
        }
    }
    
    // Beams (row = kFrameRowCells)
    for (int i = 0; i < run.length; ++i) {
        Int3 cell;
        cell.x = run.base.x + i * 1 + kFrameRowCells * run.outward.x;
        cell.y = run.base.y + run.height;
        cell.z = run.base.z + i * 0 + kFrameRowCells * run.outward.z;
        int o = DetailOrient(PartType::Panel, run.outward);
        parts.push_back(Part{ PartType::Panel, Plot::SingleCellOrigin(Part{ PartType::Panel, cell, (uint8_t)o, 0 }, cell), (uint8_t)o, 0 });
    }
    
    // Eaves (row = kEaveRowCells)
    for (int i = 0; i < run.length; ++i) {
        Int3 cell;
        cell.x = run.base.x + i * 1 + kEaveRowCells * run.outward.x;
        cell.y = run.base.y + run.height;
        cell.z = run.base.z + i * 0 + kEaveRowCells * run.outward.z;
        int o = DetailOrient(PartType::Panel, run.outward);
        parts.push_back(Part{ PartType::Panel, Plot::SingleCellOrigin(Part{ PartType::Panel, cell, (uint8_t)o, 0 }, cell), (uint8_t)o, 0 });
    }
    
    return parts;
}

#endif // BUILDINGDETAIL_H
