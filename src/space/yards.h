#pragma once
// Yard sets (#3732): surroundings for a building site, from resources/data/yards.txt; Yards_Plan
// expands one set into parts + terrain edits, deterministic from a seed. BuildSite puts it round a generated building.
#include <string>
#include <vector>
#include "plots.h" // Part, PartType, IsShape, BuildMaterialForItem, kCellSize
#include "voxel.h" // TerrainEdit, Int3
struct YardEntry { // one line of a set file; rectangles: inclusive x0..x1, z0..z1; points: x0, z0
    std::string kind; // path, fence, gate, heap, garden, well, part, tree
    std::string type; // part command: the part type name
    int x0 = 0, y0 = 0, z0 = 0, x1 = 0, z1 = 0, n = 0, orient = 0;
    std::string material; // shape item id (oak_log, stone_brick, sandstone_brick); empty: kind's default
};
struct YardSet { std::string name; std::vector<YardEntry> entries; };
// Plot-local: origins are cells (y 0 = ground); edit centres metres from the yard corner,
// identity axes - the caller turns/shifts them onto the plot like BuildSite.
struct YardPlan { std::vector<Part> parts; std::vector<TerrainEdit> edits; };
bool Yards_Load(const std::string& path = "resources/data/yards.txt"); // false: no file
const YardSet* Yards_Find(const std::string& name); // nullptr: none
size_t Yards_Count();
YardPlan Yards_Plan(const YardSet& set, uint64_t seed);
// The set pushed out round a building covering cells lo..hi (x, z; centred on 0): every coordinate moves out past its side.
YardSet Yards_Fit(const YardSet& set, Int3 lo, Int3 hi);
