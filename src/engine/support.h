#ifndef SUPPORT_H
#define SUPPORT_H

// (#3728) Support per material: sideways values from resources/data/support.txt. Derived, never saved.
#include <vector>
#include "plots.h" // Part, BuildMaterialCount, GetBuildMaterial, BuildMaterialForItem

// Loads `path`: one entry per BuildMaterial index, 0 when the material is not listed. A line is
// "material name | sideways"; '#' and malformed lines are skipped silently (like machines.txt).
// False only when the file cannot be opened.
bool Support_LoadTable(const char* path);
// The table, indexed by BuildMaterial index (empty before the first Support_LoadTable).
const std::vector<int>& Support_Sideways();

// (#3728) The pieces with no support, indices ascending. Flood from the ground: every cell at
// y <= groundY is grounded. Support climbs (a cell above a supported cell keeps a fresh budget of
// its own material) and runs sideways, limited by the spanning piece: beside a cell held from below it
// gets its own sideways value - 1, beside any other min(own value, neighbour's budget) - 1; below 0 it
// does not hold. A cell keeps the largest budget any path brings it. A multi-cell piece is supported
// when any of its cells is. Fixed neighbour order: up, +x, -x, +z, -z.
std::vector<int> Support_FindUnsupported(const std::vector<Part>& pieces, int groundY);
std::vector<int> Support_FindUnsupported(const std::vector<Part>& pieces, int groundY, const std::vector<int>& roles);

// (#3728) Posts for the shell: the Cube pieces of `postMaterial` to add, straight columns from groundY up to
// under an unsupported piece, through free cells only. Greedy, lowest piece index first. A piece with no clear
// column and no supported neighbour stays unsupported.
std::vector<Part> Support_PlanPosts(const std::vector<Part>& pieces, int groundY, uint8_t postMaterial);

#endif
