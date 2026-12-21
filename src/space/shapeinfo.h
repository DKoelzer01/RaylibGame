#ifndef SHAPEINFO_H
#define SHAPEINFO_H

#include "plots.h" // PartType, Int3, Plot::Footprint, PartCostCount, GetBuildMaterial
#include <string>

namespace ShapeInfo {

// Bounding dimensions and per-piece cost of one shape piece, from the build tool's tables (plots.cpp).
struct Info {
    Int3 cells;       // bounding box in plot cells (x wide, y high, z deep), identity orientation; 1 cell = kCellSize m
    int cost;         // material items for one piece (PartCostCount)
    const char* item; // GetBuildMaterial(material).item
};

Info Of(PartType t, int material = 0);

std::string Line(PartType t, int material = 0); // "1 x 1 x 1, cost 4 stone_brick"

} // namespace ShapeInfo

#endif // SHAPEINFO_H
