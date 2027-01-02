#include "support.h"

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <string>

namespace {
// Trim " \t\r\n" from both ends ("" when all whitespace), like machines.txt's column trim.
std::string Trim(const std::string& s) {
    const size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    const size_t b = s.find_last_not_of(" \t\r\n");
    return s.substr(a, b - a + 1);
}

// Split on sep with std::getline, each part Trimmed.
std::vector<std::string> Split(const std::string& line, char sep) {
    std::vector<std::string> out;
    std::stringstream ss(line);
    std::string part;
    while (std::getline(ss, part, sep)) out.push_back(Trim(part));
    return out;
}

std::vector<int> gSideways;

// Int3 has no operator<: an ordered key for the cell -> owner map (voxel.h), lowest cell first.
struct Int3Less { bool operator()(const Int3& a, const Int3& b) const { return a.x != b.x ? a.x < b.x : (a.y != b.y ? a.y < b.y : a.z < b.z); } };
} // namespace

bool Support_LoadTable(const char* path) {
    gSideways.assign(BuildMaterialCount(), 0);
    std::ifstream f(path);
    if (!f) return false;
    std::string line;
    while (std::getline(f, line)) {
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        const std::vector<std::string> parts = Split(line, '|');
        if (parts.size() < 2) continue;
        const std::string& name = parts[0];
        int value = atoi(parts[1].c_str());
        if (value < 0) value = 0;
        for (int i = 0; i < BuildMaterialCount(); ++i) {
            if (strcmp(GetBuildMaterial(i).name, name.c_str()) == 0) { gSideways[i] = value; break; }
        }
    }
    return true;
}

const std::vector<int>& Support_Sideways() { return gSideways; }

std::vector<int> Support_FindUnsupported(const std::vector<Part>& pieces, int groundY) {
    return Support_FindUnsupported(pieces, groundY, {});
}

// The sideways budget of one piece: sidewaysOf(m) pieces for material m, clamped into the table.
// A Roof role (6) spans 10 whatever its material; a Trim role (2) is terminal (see flood below).
std::vector<int> Support_FindUnsupported(const std::vector<Part>& pieces, int groundY, const std::vector<int>& roles) {
    auto roleOf = [&](int pieceIdx) {
        return pieceIdx < (int)roles.size() ? roles[pieceIdx] : -1;
    };
    auto sidewaysOfPiece = [&](int pieceIdx) {
        if (roleOf(pieceIdx) == 6) return 10; // GUESS: roof spans like planks
        if (Support_Sideways().empty()) return 0;
        return Support_Sideways()[std::clamp((int)pieces[pieceIdx].material, 0, (int)Support_Sideways().size() - 1)];
    };
    // Every cell once, owned by the first piece that claims it. `owner` maps a cell to its
    // cell index; `cellPiece` maps that index back to the owning piece (they differ for
    // multi-cell pieces).
    std::vector<Int3> cells;
    std::vector<int> cellPiece;
    std::map<Int3, int, Int3Less> owner;
    for (int i = 0; i < (int)pieces.size(); ++i) {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(pieces[i], fp);
        for (const auto& c : fp) {
            if (owner.count(c.first)) continue; // an earlier piece owns it
            owner[c.first] = (int)cells.size();
            cells.push_back(c.first);
            cellPiece.push_back(i);
        }
    }
    // Flood from the ground: the seeds are the grounded cells, then a fixed neighbour order.
    std::vector<char> supported(cells.size(), 0);
    std::vector<int> budget(cells.size(), 0);
    std::vector<char> fromBelow(cells.size(), 0); // held from below: ground seed or climbed
    std::vector<int> qi;
    for (int j = 0; j < (int)cells.size(); ++j) {
        if (cells[j].y > groundY) continue;
        if (roleOf(cellPiece[j]) == 6) continue; // a Roof needs a wall/post below it, not the ground line
        supported[j] = 1;
        fromBelow[j] = 1;
        budget[j] = roleOf(cellPiece[j]) == 2 ? 0 : sidewaysOfPiece(cellPiece[j]); // Trim holds nothing
        if (roleOf(cellPiece[j]) != 2) qi.push_back(j); // Trim is terminal: never flood from it
    }
    static const int kDirs[5][3] = { {0,1,0}, {1,0,0}, {-1,0,0}, {0,0,1}, {0,0,-1} };
    for (size_t head = 0; head < qi.size(); ++head) {
        const int j = qi[head];
        for (int d = 0; d < 5; ++d) {
            const Int3 n = { cells[j].x + kDirs[d][0], cells[j].y + kDirs[d][1], cells[j].z + kDirs[d][2] };
            const auto found = owner.find(n);
            if (found == owner.end()) continue;
            const int k = found->second;
            // Climbing: the cell above gets its own material's fresh budget. Sideways spends one
            // from the target's own value, capped by what the neighbour has left unless the
            // neighbour is held from below (a wall, a post). So a material with 0 never hangs, and
            // a from-below neighbour is never worse than a side-held one (order independent).
            const bool isTrim = roleOf(cellPiece[k]) == 2;
            const int own = sidewaysOfPiece(cellPiece[k]);
            // Trim beside a wall or plinth cell (SpRole 0, 1) is fixed to it; elsewhere its material rule holds.
            const bool fixedToWall = isTrim && (roleOf(cellPiece[j]) == 0 || roleOf(cellPiece[j]) == 1);
            const int next = d == 0 ? own : fixedToWall ? 0 : (fromBelow[j] ? own : std::min(own, budget[j])) - 1;
            if (next < 0) continue; // the run has spent its sideways budget
            if (supported[k] && (budget[k] > next || (budget[k] == next && (d != 0 || fromBelow[k])))) continue;
            supported[k] = 1;
            budget[k] = next;
            fromBelow[k] = d == 0 ? 1 : 0;
            if (!isTrim) qi.push_back(k); // Trim is terminal: mark it, never flood onward
        }
    }
    // A multi-cell piece is supported when any of its cells is.
    std::vector<char> supportedPiece(pieces.size(), 0);
    for (int j = 0; j < (int)cells.size(); ++j)
        if (supported[j]) supportedPiece[cellPiece[j]] = 1;
    std::vector<int> out;
    for (int i = 0; i < (int)pieces.size(); ++i)
        if (!supportedPiece[i]) out.push_back(i);
    return out;
}

std::vector<Part> Support_PlanPosts(const std::vector<Part>& pieces, int groundY, uint8_t postMaterial) {
    std::set<Int3, Int3Less> taken;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (const Part& p : pieces) {
        Plot::Footprint(p, fp);
        for (const auto& c : fp) taken.insert(c.first);
    }
    std::vector<Part> all = pieces;
    for (bool added = true; added;) {
        added = false;
        for (int i : Support_FindUnsupported(all, groundY)) {
            Plot::Footprint(all[i], fp);
            for (const auto& c : fp) {
                bool clear = c.first.y > groundY;
                for (int y = groundY; clear && y < c.first.y; ++y) clear = !taken.count({ c.first.x, y, c.first.z });
                if (!clear) continue;
                for (int y = groundY; y < c.first.y; ++y) {
                    all.push_back(Part{ PartType::Cube, { c.first.x, y, c.first.z }, 0, postMaterial });
                    taken.insert({ c.first.x, y, c.first.z });
                }
                added = true;
                break;
            }
            if (added) break; // flood again: one post often holds its neighbours too
        }
    }
    return std::vector<Part>(all.begin() + pieces.size(), all.end());
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(Support, TableLoadsFromDataFile) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const std::vector<int>& t = Support_Sideways();
    ASSERT_EQ(t.size(), (size_t)BuildMaterialCount());
    EXPECT_EQ(t[BuildMaterialForItem("oak_planks")], 10);
    EXPECT_EQ(t[BuildMaterialForItem("pine_planks")], 10);
    EXPECT_EQ(t[BuildMaterialForItem("stone_brick")], 0);
    EXPECT_EQ(t[BuildMaterialForItem("brick")], 0);
    EXPECT_EQ(t[BuildMaterialForItem("iron_plate")], 16); // GUESS, see support.txt
    EXPECT_EQ(t[BuildMaterialForItem("heat_shield_tile")], 10); // GUESS, see support.txt
}

TEST(Support, FloatingPieceFalls) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const int oak = BuildMaterialForItem("oak_planks");
    const std::vector<Part> pieces{
        Part{ PartType::Cube, { 0, 0, 0 }, 0, (uint8_t)oak },
        Part{ PartType::Cube, { 0, 1, 0 }, 0, (uint8_t)oak },
        Part{ PartType::Cube, { 4, 3, 0 }, 0, (uint8_t)oak }, // no path to the ground
    };
    EXPECT_EQ(Support_FindUnsupported(pieces, 0), (std::vector<int>{ 2 }));
}

TEST(Support, WoodRunOfTenHoldsElevenFalls) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const int oak = BuildMaterialForItem("oak_planks");
    std::vector<Part> pieces{
        Part{ PartType::Cube, { 0, 0, 0 }, 0, (uint8_t)oak }, // the post, grounded
        Part{ PartType::Cube, { 0, 1, 0 }, 0, (uint8_t)oak }, // its top: a fresh budget of 10
    };
    for (int x = 1; x <= 11; ++x) pieces.push_back(Part{ PartType::Cube, { x, 1, 0 }, 0, (uint8_t)oak });
    EXPECT_EQ(Support_FindUnsupported(pieces, 0), (std::vector<int>{ 12 })); // x = 1..10 hold, the 11th falls
}

TEST(Support, StoneOverhangFalls) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const int stone = BuildMaterialForItem("stone_brick"); // sideways 0: no overhang
    const std::vector<Part> pieces{
        Part{ PartType::Cube, { 0, 0, 0 }, 0, (uint8_t)stone },
        Part{ PartType::Cube, { 1, 1, 0 }, 0, (uint8_t)stone }, // beside the post, not above it
        Part{ PartType::Cube, { 0, 1, 0 }, 0, (uint8_t)stone }, // climbing the post holds
    };
    EXPECT_EQ(Support_FindUnsupported(pieces, 0), (std::vector<int>{ 1 }));
}

TEST(Support, StoneRowAtGroundLevelHolds) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const int stone = BuildMaterialForItem("stone_brick");
    std::vector<Part> pieces;
    for (int x = 0; x <= 4; ++x) pieces.push_back(Part{ PartType::Cube, { x, 0, 0 }, 0, (uint8_t)stone });
    EXPECT_TRUE(Support_FindUnsupported(pieces, 0).empty()); // a wall on the ground holds
}

TEST(Support, LaterPathFromBelowRefreshesTheBudget) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const uint8_t oak = (uint8_t)BuildMaterialForItem("oak_planks");
    std::vector<Part> pieces;
    auto add = [&](int x, int y, int z) { pieces.push_back(Part{ PartType::Cube, { x, y, z }, 0, oak }); };
    for (int y = 0; y <= 3; ++y) add(0, y, 0);    // the near post
    for (int x = 1; x <= 11; ++x) add(x, 3, 0);   // its run: (10,3,0) is reached first, with nothing left
    add(10, 0, 16);                               // the long way round to under (10,3,0)
    for (int z = 8; z <= 16; ++z) add(10, 1, z);
    for (int z = 0; z <= 8; ++z) add(10, 2, z);
    EXPECT_TRUE(Support_FindUnsupported(pieces, 0).empty()); // (11,3,0) hangs off the refreshed (10,3,0)
}

TEST(Support, OakBoardOnStoneWallHeld) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const uint8_t stone = (uint8_t)BuildMaterialForItem("stone_brick"); // sideways 0
    const uint8_t oak = (uint8_t)BuildMaterialForItem("oak_planks");
    const std::vector<Part> pieces{
        Part{ PartType::Cube, { 0, 0, 0 }, 0, stone },
        Part{ PartType::Cube, { 0, 1, 0 }, 0, stone }, // the wall, held from below
        Part{ PartType::Cube, { 1, 1, 0 }, 0, oak },   // sideways off the wall: oak's own value
    };
    EXPECT_TRUE(Support_FindUnsupported(pieces, 0).empty());
}
TEST(Support, SidewaysRunLengthFollowsTable) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const int oak = BuildMaterialForItem("oak_planks");
    const int run = Support_Sideways()[oak]; // read from the table, not hardcoded
    std::vector<Part> pieces{
        Part{ PartType::Cube, { 0, 0, 0 }, 0, (uint8_t)oak },
        Part{ PartType::Cube, { 0, 1, 0 }, 0, (uint8_t)oak },
    };
    for (int x = 1; x <= run + 1; ++x) pieces.push_back(Part{ PartType::Cube, { x, 1, 0 }, 0, (uint8_t)oak });
    EXPECT_EQ(Support_FindUnsupported(pieces, 0), (std::vector<int>{ (int)pieces.size() - 1 })); // the (run+1)th falls
}
TEST(Support, StoneBesideAShortOakRunFalls) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const uint8_t oak = (uint8_t)BuildMaterialForItem("oak_planks");
    const uint8_t stone = (uint8_t)BuildMaterialForItem("stone_brick");
    const std::vector<Part> pieces{
        Part{ PartType::Cube, { 0, 0, 0 }, 0, oak },
        Part{ PartType::Cube, { 0, 1, 0 }, 0, oak },
        Part{ PartType::Cube, { 1, 1, 0 }, 0, oak },
        Part{ PartType::Cube, { 2, 1, 0 }, 0, stone }, // the run has budget left, stone has none of its own
    };
    EXPECT_EQ(Support_FindUnsupported(pieces, 0), (std::vector<int>{ 3 }));
}
TEST(Support, AddingASupportNeverDropsAPiece) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const uint8_t oak = (uint8_t)BuildMaterialForItem("oak_planks");
    const uint8_t iron = (uint8_t)BuildMaterialForItem("iron_plate");
    std::vector<Part> pieces{
        Part{ PartType::Cube, { 0, 0, 0 }, 0, iron },
        Part{ PartType::Cube, { 0, 1, 0 }, 0, iron },
        Part{ PartType::Cube, { 1, 1, 0 }, 0, iron },
    };
    for (int x = 2; x <= 12; ++x) pieces.push_back(Part{ PartType::Cube, { x, 1, 0 }, 0, oak });
    const std::vector<int> last{ 13 }; // x = 2..11 hold: ten oak pieces, off a side-held piece as off a post
    EXPECT_EQ(Support_FindUnsupported(pieces, 0), last);
    pieces.push_back(Part{ PartType::Cube, { 1, 0, 0 }, 0, iron }); // a second post under (1,1,0)
    EXPECT_EQ(Support_FindUnsupported(pieces, 0), last);
}
TEST(Support, MultiCellBeamSupportsTheCubeAboveIt) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const uint8_t oak = (uint8_t)BuildMaterialForItem("oak_planks");
    const std::vector<Part> pieces{
        Part{ PartType::Beam2, { 0, 0, 0 }, 0, oak }, // cells (0,0,0) and (0,0,1)
        Part{ PartType::Cube, { 3, 3, 3 }, 0, oak },  // floating: unsupported
        Part{ PartType::Cube, { 0, 1, 0 }, 0, oak },  // above the beam: supported
    };
    EXPECT_EQ(Support_FindUnsupported(pieces, 0), (std::vector<int>{ 1 }));
}

TEST(Support, PostsHoldALongWoodRun) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const uint8_t oak = (uint8_t)BuildMaterialForItem("oak_planks");
    std::vector<Part> pieces{ Part{ PartType::Cube, { 0, 0, 0 }, 0, oak }, Part{ PartType::Cube, { 0, 1, 0 }, 0, oak } };
    for (int x = 1; x <= 15; ++x) pieces.push_back(Part{ PartType::Cube, { x, 1, 0 }, 0, oak });
    const std::vector<Part> posts = Support_PlanPosts(pieces, 0, oak);
    ASSERT_EQ(posts.size(), 1u);
    EXPECT_EQ(posts[0].origin.x, 11); // under the first piece past the budget
    EXPECT_EQ(posts[0].origin.y, 0);
    pieces.insert(pieces.end(), posts.begin(), posts.end());
    EXPECT_TRUE(Support_FindUnsupported(pieces, 0).empty());
}

TEST(Support, PostsOnlyGoThroughFreeCells) {
    ASSERT_TRUE(Support_LoadTable("resources/data/support.txt"));
    const uint8_t stone = (uint8_t)BuildMaterialForItem("stone_brick");
    const std::vector<Part> pieces{
        Part{ PartType::Cube, { 3, 0, 0 }, 0, stone }, // grounded, in the way below the next one
        Part{ PartType::Cube, { 3, 2, 0 }, 0, stone }, // a gap under it: its column is not clear
        Part{ PartType::Cube, { 6, 2, 0 }, 0, stone }, // clear to the ground: a two-cell post
    };
    const std::vector<Part> posts = Support_PlanPosts(pieces, 0, stone);
    ASSERT_EQ(posts.size(), 2u);
    for (int y = 0; y < 2; ++y) {
        EXPECT_EQ(posts[y].origin.x, 6);
        EXPECT_EQ(posts[y].origin.y, y);
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
