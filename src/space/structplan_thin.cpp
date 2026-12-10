// (#3563) Thin walls: a v2 wall bu (2 x 2 cells) keeps only its outer cell layer, built of 1-cell Cubes.
#include "structplan.h"

#include <array>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace {

// A bu in the building's bu grid on storey k: 'W' a wall bu, 'I' inside (a walling volume of a storey above k
// covers the cell; a porch or a gantry has no wall), else 'O' open air.
char Cls(const SpMass& m, const std::set<std::array<int, 3>>& walls, int k, int x, int y) {
    if (walls.count({ k, x, y })) return 'W';
    for (size_t v = 0; v < m.volumes.size(); ++v) {
        const SpRect& r = m.volumes[v];
        if (m.kinds[v] != "porch" && m.kinds[v] != "gantry" && m.storeys[v] > k
            && x >= r.x && x < r.x + r.w && y >= r.y && y < r.y + r.h) return 'I';
    }
    return 'O';
}

// Which half of a 2-cell run the wall keeps: 0 the first, 1 the second; fallback when both or neither side is open.
int Layer(char neg, char pos, int fallback) {
    if (neg == 'O' && pos != 'O') return 0;
    if (pos == 'O' && neg != 'O') return 1;
    return fallback;
}

// Mask bits of a 2-cell row (cz == l) or column (cx == l); bit (cx + 2 * cz), l 0 the first cell, 1 the second.
int RowMask(int l) { return l == 0 ? 3 : 12; }
int ColMask(int l) { return l == 0 ? 5 : 10; }

} // namespace

bool SpThinExterior(const SpMass& m, const std::set<std::array<int, 3>>& walls, int k, int bx, int by) {
    return Cls(m, walls, k, bx - 1, by) == 'O' || Cls(m, walls, k, bx + 1, by) == 'O'
        || Cls(m, walls, k, bx, by - 1) == 'O' || Cls(m, walls, k, bx, by + 1) == 'O';
}

int SpThinKeepMask(const SpMass& m, const std::set<std::array<int, 3>>& walls, int k, int bx, int by) {
    const char nx = Cls(m, walls, k, bx - 1, by), px = Cls(m, walls, k, bx + 1, by);
    const char nz = Cls(m, walls, k, bx, by - 1), pz = Cls(m, walls, k, bx, by + 1);
    const bool armsX = nx == 'W' || px == 'W'; // another wall bu runs along x through this one
    const bool armsZ = nz == 'W' || pz == 'W'; // another wall bu runs along z through this one
    if (!armsX && !armsZ) return 15; // a lone wall bu keeps its whole 2 x 2 top
    if (armsX && !armsZ) return RowMask(Layer(nz, pz, 0)); // only one cell layer survives, on the open side in z
    if (armsZ && !armsX) return ColMask(Layer(nx, px, 0));
    // A cross keeps one layer per axis; with both sides walled it reads the layer off the arm bu that is walled
    // along one axis only (a wall ending there shows which cell layer the corner is).
    int lz = Layer(nz, pz, -1);
    if (lz < 0) {
        for (int ax : { bx - 1, bx + 1 }) { // -x first, in a fixed order
            if (Cls(m, walls, k, ax, by) != 'W') continue;
            if (Cls(m, walls, k, ax, by - 1) == 'W' || Cls(m, walls, k, ax, by + 1) == 'W') continue;
            lz = Layer(Cls(m, walls, k, ax, by - 1), Cls(m, walls, k, ax, by + 1), 0);
            break;
        }
    }
    if (lz < 0) lz = 0;
    int lx = Layer(nx, px, -1);
    if (lx < 0) {
        for (int ay : { by - 1, by + 1 }) { // -y first, in a fixed order
            if (Cls(m, walls, k, bx, ay) != 'W') continue;
            if (Cls(m, walls, k, bx - 1, ay) == 'W' || Cls(m, walls, k, bx + 1, ay) == 'W') continue;
            lx = Layer(Cls(m, walls, k, bx - 1, ay), Cls(m, walls, k, bx + 1, ay), 0);
            break;
        }
    }
    if (lx < 0) lx = 0;
    return RowMask(lz) | ColMask(lx);
}

void StructPlan_ThinWallsV2(const SpMass& m, const BuildingStyle& st, SpBuilt& out) {
    if (out.wallBus.empty() || out.roles.size() != out.parts.size()) return; // nothing recorded, or roles do not match parts
    const int N = st.storeyCells; // cells per storey
    const std::set<std::array<int, 3>> walls(out.wallBus.begin(), out.wallBus.end());
    std::vector<Part> np;
    std::vector<SpRole> nr;
    for (size_t i = 0; i < out.parts.size(); ++i) {
        const Part& part = out.parts[i];
        const SpRole role = out.roles[i];
        const Int3 o = part.origin;
        const int bx = o.x >> 1, by = o.z >> 1; // the bu this part's origin cell lies in (1 bu = 2 cells)
        const int cx = o.x & 1, cz = o.z & 1;   // which cell of that bu
        const int k = o.y / N;                  // its storey; rules A..C read the bu grid, so only the shell's wall bu
        // counts (storey 0 only, recorded by the v2 shell) are touched
        const bool inWallBu = k >= 0 && walls.count({ k, bx, by }) != 0;
        if (inWallBu && part.type == PartType::Block
            && (role == SpRole::Wall || role == SpRole::Plinth || role == SpRole::Trim) && cx == 0 && cz == 0) {
            // A: a 2 x 2 x 2 Block becomes 1-cell Cubes of the kept cell columns, so the wall reads one cell thick.
            const int mk = SpThinKeepMask(m, walls, k, bx, by);
            if (mk == 15) {
                np.push_back(part);
                nr.push_back(role);
            } else
                for (int dy = 0; dy < 2; ++dy)
                    for (int z2 = 0; z2 < 2; ++z2)
                        for (int x2 = 0; x2 < 2; ++x2)
                            if ((mk & (1 << (x2 + 2 * z2))) != 0) {
                                np.push_back(Part{ PartType::Cube, { o.x + x2, o.y + dy, o.z + z2 }, 0, part.material });
                                nr.push_back(role);
                            }
            continue;
        }
        if (inWallBu
            && ((part.type == PartType::Cube && role == SpRole::Wall) || (part.type == PartType::Slab && role == SpRole::Trim))) {
            // B: a 1-cell piece of a wall bu stands only in a cell column the mask keeps.
            const int mk = SpThinKeepMask(m, walls, k, bx, by);
            if ((mk & (1 << (cx + 2 * cz))) == 0) continue;
        }
        if (inWallBu && part.type == PartType::Block && role == SpRole::Roof && cx == 0 && cz == 0) {
            // C: a roof Block over a wall bu thins with the highest walled storey of that bu.
            int kt = -1;
            for (const std::array<int, 3>& w : walls)
                if (w[1] == bx && w[2] == by && (kt < 0 || w[0] > kt)) kt = w[0];
            if (kt >= 0 && o.y >= (kt + 1) * N && SpThinExterior(m, walls, kt, bx, by)) {
                const int mk = SpThinKeepMask(m, walls, kt, bx, by);
                if (mk == 15) {
                    np.push_back(part);
                    nr.push_back(role);
                } else
                    for (int dy = 0; dy < 2; ++dy)
                        for (int z2 = 0; z2 < 2; ++z2)
                            for (int x2 = 0; x2 < 2; ++x2)
                                if ((mk & (1 << (x2 + 2 * z2))) != 0) {
                                    np.push_back(Part{ PartType::Cube, { o.x + x2, o.y + dy, o.z + z2 }, 0, part.material });
                                    nr.push_back(role);
                                }
                continue;
            }
        }
        np.push_back(part); // every other part stands as built
        nr.push_back(role);
    }
    // The floor fillers: a thinned wall bu leaves holes in the upper storey's floor slab, so fill the cells nothing
    // covers any more (set order: the same cells every run).
    std::set<std::array<int, 3>> occ;
    for (const Part& p : np) {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(p, fp);
        for (const auto& c : fp) occ.insert({ c.first.x, c.first.y, c.first.z });
    }
    const uint8_t floorM = (uint8_t)std::max(0, BuildMaterialForItem(st.palette.floor.c_str()));
    for (const std::array<int, 3>& w : walls) {
        const int k = w[0], bx = w[1], by = w[2];
        if (k < 1) continue; // the ground storey stands on the plot floor
        const int mk = SpThinKeepMask(m, walls, k, bx, by);
        for (int z2 = 0; z2 < 2; ++z2)
            for (int x2 = 0; x2 < 2; ++x2) {
                if ((mk & (1 << (x2 + 2 * z2))) != 0) continue; // that cell column keeps its own floor
                const std::array<int, 3> cell = { 2 * bx + x2, k * N, 2 * by + z2 };
                if (occ.count(cell) != 0) continue;
                np.push_back(Part{ PartType::Slab, { cell[0], cell[1], cell[2] }, 0, floorM });
                nr.push_back(SpRole::Floor);
                occ.insert(cell);
            }
    }
    out.parts.swap(np);
    out.roles.swap(nr);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// (#3563) The keep mask of a 6 x 5 bu main block: its perimeter plus a partition at x = 3, y 1..3.
TEST(StructThin, KeepMask) {
    SpMass m;
    m.volumes = { SpRect{ 0, 0, 6, 5 } };
    m.kinds = { "main" };
    m.storeys = { 1 };
    m.w = 6;
    m.h = 5;
    std::set<std::array<int, 3>> walls;
    for (int x = 0; x < 6; ++x) { walls.insert({ 0, x, 0 }); walls.insert({ 0, x, 4 }); }
    for (int y = 0; y < 5; ++y) { walls.insert({ 0, 0, y }); walls.insert({ 0, 5, y }); }
    walls.insert({ 0, 3, 1 });
    walls.insert({ 0, 3, 2 });
    walls.insert({ 0, 3, 3 });

    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 2, 0), 3);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 2, 4), 12);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 0, 2), 5);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 5, 2), 10);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 0, 0), 7);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 5, 4), 14);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 0, 4), 13);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 5, 0), 11);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 3, 2), 5);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 3, 0), 7);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 3, 4), 13);

    // A wall bu with no other wall bu beside it keeps all four cells.
    const std::set<std::array<int, 3>> lone = { { 0, 2, 2 } };
    EXPECT_EQ(SpThinKeepMask(m, lone, 0, 2, 2), 15);

    // A porch volume beside the south wall carries no wall, so that wall still reads the open side.
    m.volumes.push_back(SpRect{ 2, -2, 2, 2 });
    m.kinds.push_back("porch");
    m.storeys.push_back(1);
    EXPECT_EQ(SpThinKeepMask(m, walls, 0, 2, 0), 3);

    EXPECT_TRUE(SpThinExterior(m, walls, 0, 2, 0));
    EXPECT_TRUE(SpThinExterior(m, walls, 0, 0, 0));
    EXPECT_FALSE(SpThinExterior(m, walls, 0, 3, 2));
}

// (#3563) Every building that built a wall bu of the v2 shell ends up with one-cell-thick walls: no two parts share a
// cell, and the 1-cell wall Cubes outnumber the 2 x 2 x 2 wall Blocks by more than ten to one.
TEST(StructThin, PassThinsWalls) {
    for (const char* culture : { "medieval", "colony", "native", "steampunk" })
        for (const char* building : { "cottage", "hab", "temple", "depot" }) {
            for (int storeys : { 1, 2 })
                for (unsigned seed = 1; seed <= 4; ++seed) {
                    const std::string where = std::string(building) + " " + culture + " seed " + std::to_string(seed);
                    SiteBrief brief;
                    brief.building = building; brief.culture = culture; brief.size = "small";
                    brief.storeys = storeys; brief.wear = 0.f;
                    SpBuilt out; std::vector<SpIssue> iss;
                    ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, iss)) << where;
                    ASSERT_FALSE(out.wallBus.empty()) << where << " the shell built a wall bu to thin";
                    std::set<std::array<int, 3>> occ;
                    int wallCubes = 0, blocks = 0;
                    for (size_t j = 0; j < out.parts.size(); ++j) {
                        std::vector<std::pair<Int3, CellShape>> fp;
                        Plot::Footprint(out.parts[j], fp);
                        for (const auto& c : fp)
                            EXPECT_TRUE(occ.insert({ c.first.x, c.first.y, c.first.z }).second)
                                << where << " cell " << c.first.x << "," << c.first.y << "," << c.first.z;
                        if (out.parts[j].type == PartType::Cube && out.roles[j] == SpRole::Wall) ++wallCubes;
                        if (out.parts[j].type == PartType::Block
                            && (out.roles[j] == SpRole::Wall || out.roles[j] == SpRole::Plinth)) ++blocks;
                    }
                    EXPECT_GT(wallCubes, 0) << where;
                    EXPECT_LT(10 * blocks, wallCubes) << where; // fewer than a tenth: the Cubes carry the walls
                }
        }
}
#endif // RAYLIBGAME_UNIT_TESTS
