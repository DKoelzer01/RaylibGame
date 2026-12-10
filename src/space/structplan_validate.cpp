#include "structplan.h"
#include <map>
#include <set>
#include <tuple>
#include <queue>
#include <cmath>
#include <string>

// Static helpers
static std::map<std::tuple<int,int,int>, int> BuildOcc(const std::vector<Part>& parts) {
    std::map<std::tuple<int,int,int>, int> occ;
    for (int i = 0; i < (int)parts.size(); ++i) {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(parts[i], fp);
        for (auto& [cell, shape] : fp) {
            auto key = std::make_tuple(cell.x, cell.y, cell.z);
            if (occ.find(key) == occ.end())
                occ[key] = i;
        }
    }
    return occ;
}

static Int3 SizeOf(const std::vector<Part>& parts) {
    Int3 size = {0, 0, 0};
    for (const auto& p : parts) {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(p, fp);
        for (auto& [cell, shape] : fp) {
            size.x = std::max(size.x, cell.x + 1);
            size.y = std::max(size.y, cell.y + 1);
            size.z = std::max(size.z, cell.z + 1);
        }
    }
    return size;
}

static void Walkable(const std::map<std::tuple<int,int,int>, int>& occ, Int3 size,
    const std::vector<std::pair<std::string, Int3>>& loots,
    const std::vector<SpLadder>& ladders, std::vector<SpIssue>& out) {
    // An agent position is a cell where the feet stand: the cell and the 3 above empty (4 cells, 2 m: a door gap), and solid below or
    // y == 0; or an empty cell on a ladder (y0..y1+1 within Chebyshev 1 of the column). Moves: 4 neighbours in x/z
    // with a step of -1..+1 cells, and straight up/down while on a ladder. Flood from the ground ring just outside the
    // footprint.
    auto solid = [&](int x, int y, int z) { return occ.count(std::make_tuple(x, y, z)) > 0; };
    auto onLadder = [&](int x, int y, int z) {
        for (const SpLadder& l : ladders)
            if (std::abs(x - l.x) <= 1 && std::abs(z - l.z) <= 1 && y >= l.y0 && y <= l.y1 + 1) return true;
        return false;
    };
    auto ok = [&](int x, int y, int z) {
        if (y < 0 || y > size.y + 1 || x < -1 || x > size.x || z < -1 || z > size.z) return false;
        if (solid(x, y, z)) return false;
        if (onLadder(x, y, z)) return true;
        for (int dy = 1; dy <= 3; ++dy) if (solid(x, y + dy, z)) return false;
        return y == 0 || solid(x, y - 1, z);
    };

    std::set<std::tuple<int,int,int>> reached;
    std::queue<std::tuple<int,int,int>> bfs;
    auto visit = [&](int x, int y, int z) {
        if (!ok(x, y, z)) return;
        if (reached.insert(std::make_tuple(x, y, z)).second) bfs.push(std::make_tuple(x, y, z));
    };
    for (int x = -1; x <= size.x; ++x)
        for (int z = -1; z <= size.z; ++z)
            if (x < 0 || x >= size.x || z < 0 || z >= size.z) visit(x, 0, z);

    static const int kDx[4] = { -1, 1, 0, 0 }, kDz[4] = { 0, 0, -1, 1 };
    while (!bfs.empty()) {
        const auto [cx, cy, cz] = bfs.front(); bfs.pop();
        for (int d = 0; d < 4; ++d)
            for (int dy = -1; dy <= 1; ++dy) visit(cx + kDx[d], cy + dy, cz + kDz[d]);
        if (onLadder(cx, cy, cz)) { visit(cx, cy + 1, cz); visit(cx, cy - 1, cz); }
    }

    // Each loot needs a reached position within Chebyshev 1 in x/z and 2 cells in y.
    for (const auto& [table, cell] : loots) {
        bool found = false;
        for (int x = cell.x - 1; x <= cell.x + 1 && !found; ++x)
            for (int z = cell.z - 1; z <= cell.z + 1 && !found; ++z)
                for (int y = cell.y - 2; y <= cell.y + 2 && !found; ++y)
                    found = reached.count(std::make_tuple(x, y, z)) > 0;
        if (!found) out.push_back({ "V2", "walkable: loot " + table + " unreachable" });
    }
}
static void Supported(const std::map<std::tuple<int,int,int>, int>& occ,
    const std::vector<Part>& parts, std::vector<SpIssue>& out) {
    if (parts.empty()) return;

    // BFS over occupied cells (6 neighbours) from occupied y==0 cells.
    // A part is reached if any of its cells is reached.
    std::set<std::tuple<int,int,int>> reachedCells;
    std::queue<std::tuple<int,int,int>> bfs;

    for (auto& [key, idx] : occ) {
        auto [x, y, z] = key;
        if (y == 0 && !reachedCells.count(key)) {
            reachedCells.insert(key);
            bfs.push(key);
        }
    }

    const int dx6[] = {1, -1, 0, 0, 0, 0};
    const int dy6[] = {0, 0, 1, -1, 0, 0};
    const int dz6[] = {0, 0, 0, 0, 1, -1};

    while (!bfs.empty()) {
        auto [cx, cy, cz] = bfs.front(); bfs.pop();
        for (int d = 0; d < 6; ++d) {
            int nx = cx + dx6[d], ny = cy + dy6[d], nz = cz + dz6[d];
            auto key = std::make_tuple(nx, ny, nz);
            if (occ.find(key) == occ.end()) continue;
            if (reachedCells.count(key)) continue;
            reachedCells.insert(key);
            bfs.push(key);
        }
    }

    // A part is reached if any of its footprint cells is in reachedCells
    int r = 0;
    int n = (int)parts.size();
    for (int i = 0; i < n; ++i) {
        std::vector<std::pair<Int3, CellShape>> fp;
        Plot::Footprint(parts[i], fp);
        bool reached = false;
        for (auto& [cell, shape] : fp) {
            if (reachedCells.count(std::make_tuple(cell.x, cell.y, cell.z))) {
                reached = true;
                break;
            }
        }
        if (!reached) ++r;
    }

    if (r > 0) out.push_back({"V3", "supported: " + std::to_string(r) + " parts float"});
}

static void Budget(const std::vector<Part>& parts,
    const std::vector<std::pair<std::string, Int3>>& loots,
    const std::vector<std::pair<std::string, int>>& guards,
    const std::string& kind, const std::string& size, std::vector<SpIssue>& out) {
    int lim = (kind == "ruin") ? 360 : 160;            // v1 plans (no size class)
    // v2 size classes (#3563, GUESS): walls are 1-cell Cubes now and the classes are bigger; the user expects cities of
    // millions of parts, so this only catches a runaway builder.
    if (size == "tiny") lim = 2500;
    else if (size == "small") lim = 6000;
    else if (size == "medium") lim = 14000;
    else if (size == "large") lim = 30000;
    int n = (int)parts.size();

    if (n > lim)
        out.push_back({"V5", "budget: " + std::to_string(n) + " parts over " + std::to_string(lim) + " for " + (size.empty() ? kind : size)});

    int chests = 0, torches = 0;
    for (const auto& p : parts) {
        if (p.type == PartType::Chest) ++chests;
        if (p.type == PartType::Torch) ++torches;
    }
    if (chests > 3)
        out.push_back({"V5", "budget: " + std::to_string(chests) + " chests over 3"});
    if ((int)loots.size() > 4)
        out.push_back({"V5", "budget: " + std::to_string((int)loots.size()) + " loots over 4"});
    if (torches > 12)
        out.push_back({"V5", "budget: " + std::to_string(torches) + " torches over 12"});

    int guardSum = 0;
    for (const auto& [species, count] : guards)
        guardSum += count;
    if (guardSum > 4)
        out.push_back({"V5", "budget: " + std::to_string(guardSum) + " guards over 4"});

    if (kind == "ruin" && loots.empty())
        out.push_back({"V5", "budget: a ruin needs 1 loot"});
}
bool StructPlan_ValidateParts(const std::vector<Part>& parts,
    const std::vector<std::pair<std::string, Int3>>& loots, const std::string& kind,
    std::vector<SpIssue>& out, const std::string& sizeClass) {
    size_t before = out.size();
    Int3 size = SizeOf(parts);
    auto occ = BuildOcc(parts);
    std::vector<SpLadder> ladders; // empty
    Walkable(occ, size, loots, ladders, out);
    Supported(occ, parts, out);
    std::vector<std::pair<std::string, int>> guards; // empty
    Budget(parts, loots, guards, kind, sizeClass, out);
    return out.size() == before;
}

bool StructPlan_Validate(const SpBuilt& b, const SiteBrief& brief, const std::string& kind, std::vector<SpIssue>& out) {
    const size_t before = out.size();
    const auto occ = BuildOcc(b.parts);
    Walkable(occ, b.size, b.loots, b.ladders, out);
    Supported(occ, b.parts, out);
    // V3: support repair may drop at most 10% of the parts the builder made
    const int made = (int)b.parts.size() + b.repaired;
    if (b.repaired * 10 > made)
        out.push_back({ "V3", "supported: repair removed " + std::to_string(b.repaired) + " of " + std::to_string(made) + " parts" });
    // V4 fits: footprint 28x28 m ruin / 24x24 m camp (56 / 48 cells), 20 cells high
    const int lim = kind == "camp" ? 48 : 56;
    if (b.size.x > lim || b.size.z > lim)
        out.push_back({ "V4", "fits: footprint " + std::to_string(b.size.x) + "x" + std::to_string(b.size.z) + " over " + std::to_string(lim) });
    if (b.size.y > 20) out.push_back({ "V4", "fits: height " + std::to_string(b.size.y) + " over 20" });
    Budget(b.parts, b.loots, b.guards, kind, brief.size, out);
    return out.size() == before;
}

bool StructPlan_ValidateSeeds(const std::string& text, std::vector<SpIssue>& out) {
    StructPlan p;
    std::string err;
    if (!StructPlan_Parse(text, p, err)) { out.push_back({ "V0", err }); return false; }
    const size_t before = out.size();
    for (unsigned seed = 1; seed <= 3; ++seed) {
        const SiteBrief brief = StructPlan_PlaceholderBrief(p.kind, "Meadow", seed);
        SpBuilt b;
        std::vector<SpIssue> issues;
        if (StructPlan_Build(text, brief, seed, b, issues)) StructPlan_Validate(b, brief, p.kind, issues);
        for (const SpIssue& i : issues) out.push_back({ i.validator, "seed " + std::to_string(seed) + ": " + i.message });
    }
    return out.size() == before;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "structplan.h"

static const char* kWall = "plan 1\nname Wall count\nkind ruin\nbiomes Meadow\nstyle stone_brick oak_planks\nfootprint 8 8\nfloors 1\nroof none\nstory test \"wall count test plan for the shell\"\nroom a 0 8 8 entry\nlink outside a door\n";
static const char* kLoot = "plan 1\nname Wall loot\nkind ruin\nbiomes Meadow\nstyle stone_brick oak_planks\nfootprint 8 8\nfloors 1\nroof none\nstory test \"wall count test plan for the shell\"\nroom a 0 8 8 entry\nlink outside a door\nloot a ruin_common\n";

static SpBuilt BuildWall() {
    SpBuilt b;
    std::vector<SpIssue> iss;
    EXPECT_TRUE(StructPlan_Build(kWall, SiteBrief{}, 0, b, iss));
    return b;
}

TEST(StructPlanValidate, FloatingSlab) {
    SpBuilt b = BuildWall();
    b.parts.push_back({PartType::Block, Int3{2, 12, 2}, 0, 0});
    std::vector<SpIssue> iss;
    StructPlan_ValidateParts(b.parts, b.loots, "ruin", iss);
    ASSERT_FALSE(iss.empty());
    EXPECT_EQ(iss[0].validator, "V3");
    EXPECT_EQ(iss[0].message, "supported: 1 parts float");
}

TEST(StructPlanValidate, OverBudget) {
    SpBuilt b = BuildWall();
    for (int i = 0; i < 400; ++i)
        b.parts.push_back({PartType::Block, Int3{20 + 2 * i, 0, 20}, 0, 0});
    std::vector<SpIssue> iss;
    StructPlan_ValidateParts(b.parts, b.loots, "ruin", iss);
    bool found = false;
    for (auto& i : iss)
        if (i.message.find("budget: ") == 0) { found = true; break; }
    EXPECT_TRUE(found);
}

// A closed ring of 2-cell blocks, 3 blocks (6 cells) high, around a 2x2-block interior: no door, too tall to step.
static std::vector<Part> SealedBox() {
    std::vector<Part> parts;
    for (int y = 0; y < 6; y += 2)
        for (int x = 0; x < 8; x += 2)
            for (int z = 0; z < 8; z += 2)
                if (x == 0 || x == 6 || z == 0 || z == 6) parts.push_back({ PartType::Block, Int3{ x, y, z }, 0, 0 });
    return parts;
}

TEST(StructPlanValidate, SealedLoot) {
    const std::vector<std::pair<std::string, Int3>> loots = { { "ruin_common", Int3{ 3, 0, 3 } } };
    std::vector<SpIssue> iss;
    EXPECT_FALSE(StructPlan_ValidateParts(SealedBox(), loots, "ruin", iss));
    ASSERT_EQ(iss.size(), 1u);
    EXPECT_EQ(iss[0].message, "walkable: loot ruin_common unreachable");
}

TEST(StructPlanValidate, OpenBoxLootReachable) {
    std::vector<Part> parts = SealedBox();
    // a door: drop the x == 0 wall blocks at z == 2, 4, all 3 high
    std::vector<Part> open;
    for (const Part& q : parts)
        if (!(q.origin.x == 0 && (q.origin.z == 2 || q.origin.z == 4))) open.push_back(q);
    const std::vector<std::pair<std::string, Int3>> loots = { { "ruin_common", Int3{ 3, 0, 3 } } };
    std::vector<SpIssue> iss;
    EXPECT_TRUE(StructPlan_ValidateParts(open, loots, "ruin", iss)) << (iss.empty() ? "" : iss[0].message);
}

TEST(StructPlanValidate, ExamplePasses) {
    SpBuilt b;
    std::vector<SpIssue> iss;
    const SiteBrief brief = StructPlan_PlaceholderBrief("ruin", "Meadow", 1);
    ASSERT_TRUE(StructPlan_Build(kLoot, brief, 1, b, iss));
    StructPlan_Validate(b, brief, "ruin", iss);
    for (const SpIssue& i : iss) ADD_FAILURE() << i.validator << ": " << i.message;
    EXPECT_TRUE(StructPlan_ValidateSeeds(kLoot, iss));
}

TEST(StructPlanValidate, BudgetBySizeClass) {
    auto countV5 = [](const std::vector<SpIssue>& iss) {
        int n = 0;
        for (const auto& i : iss)
            if (i.validator == "V5" && i.message.find("parts over") != std::string::npos) ++n;
        return n;
    };
    auto makeParts = [](int count) {
        std::vector<Part> parts;
        for (int i = 0; i < count; ++i)
            parts.push_back({ PartType::Block, Int3{ 2 * (i % 40), 0, 2 * (i / 40) }, 0, 0 });
        return parts;
    };

    // size "tiny": limit 2500
    {
        SiteBrief brief; brief.size = "tiny";
        SpBuilt b; b.parts = makeParts(2400); b.size = Int3{ 80, 1, 80 };
        std::vector<SpIssue> iss;
        StructPlan_Validate(b, brief, "ruin", iss);
        EXPECT_EQ(countV5(iss), 0);
    }
    {
        SiteBrief brief; brief.size = "tiny";
        SpBuilt b; b.parts = makeParts(2600); b.size = Int3{ 80, 1, 80 };
        std::vector<SpIssue> iss;
        StructPlan_Validate(b, brief, "ruin", iss);
        EXPECT_EQ(countV5(iss), 1);
    }

    // size "small": limit 6000
    {
        SiteBrief brief; brief.size = "small";
        SpBuilt b; b.parts = makeParts(5900); b.size = Int3{ 80, 1, 80 };
        std::vector<SpIssue> iss;
        StructPlan_Validate(b, brief, "ruin", iss);
        EXPECT_EQ(countV5(iss), 0);
    }
    {
        SiteBrief brief; brief.size = "small";
        SpBuilt b; b.parts = makeParts(6100); b.size = Int3{ 80, 1, 80 };
        std::vector<SpIssue> iss;
        StructPlan_Validate(b, brief, "ruin", iss);
        EXPECT_EQ(countV5(iss), 1);
    }

    // size "medium": limit 14000
    {
        SiteBrief brief; brief.size = "medium";
        SpBuilt b; b.parts = makeParts(13900); b.size = Int3{ 80, 1, 80 };
        std::vector<SpIssue> iss;
        StructPlan_Validate(b, brief, "ruin", iss);
        EXPECT_EQ(countV5(iss), 0);
    }
    {
        SiteBrief brief; brief.size = "medium";
        SpBuilt b; b.parts = makeParts(14100); b.size = Int3{ 80, 1, 80 };
        std::vector<SpIssue> iss;
        StructPlan_Validate(b, brief, "ruin", iss);
        EXPECT_EQ(countV5(iss), 1);
    }

    // size "large": limit 30000
    {
        SiteBrief brief; brief.size = "large";
        SpBuilt b; b.parts = makeParts(29900); b.size = Int3{ 80, 1, 80 };
        std::vector<SpIssue> iss;
        StructPlan_Validate(b, brief, "ruin", iss);
        EXPECT_EQ(countV5(iss), 0);
    }
    {
        SiteBrief brief; brief.size = "large";
        SpBuilt b; b.parts = makeParts(30100); b.size = Int3{ 80, 1, 80 };
        std::vector<SpIssue> iss;
        StructPlan_Validate(b, brief, "ruin", iss);
        EXPECT_EQ(countV5(iss), 1);
    }

    // v1 (size ""): old 360 limit for ruin
    {
        SiteBrief brief; brief.size = "";
        SpBuilt b; b.parts = makeParts(400); b.size = Int3{ 80, 1, 80 };
        std::vector<SpIssue> iss;
        StructPlan_Validate(b, brief, "ruin", iss);
        EXPECT_EQ(countV5(iss), 1);
    }
}
#endif
