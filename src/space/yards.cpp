#include "yards.h"

#include <raymath.h>
#include <algorithm>
#include <cstring>
#include <sstream>
#include <vector>

namespace {

// The set file's lines: "set <name>" opens one, every other line is an entry of the last.
std::vector<YardSet> gYards;

uint32_t YardsHash(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdull; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ull; x ^= x >> 33;
    return (uint32_t)x;
}
// Takes the seed by reference: every draw advances it, so the plan's order alone fixes the yard.
float YardsUnit(uint64_t& s) { s = YardsHash(s + 0x9e3779b97f4a7c15ull); return (uint32_t)(s >> 8) * (1.0f / 16777216.0f); }

PartType YardsTypeNamed(const std::string& n) {
    static const std::pair<const char*, PartType> kNames[] = {
        { "cube", PartType::Cube }, { "slab", PartType::Slab }, { "fence", PartType::Fence }, { "gate", PartType::Gate },
        { "farmland", PartType::Farmland }, { "hand_pump", PartType::HandPump }, { "post", PartType::Post },
        { "beam2", PartType::Beam2 }, { "shrine", PartType::Shrine }, { "campfire", PartType::Campfire },
    };
    for (auto& k : kNames) if (n == k.first) return k.second;
    return PartType::Count;
}

} // namespace

bool Yards_Load(const std::string& path) {
    gYards.clear();
    FILE* f = fopen(path.c_str(), "r");
    if (!f) return false;
    char line[512];
    while (fgets(line, sizeof line, f)) {
        line[strcspn(line, "\r\n")] = 0; // CRLF checkouts: a trailing CR would spoil the last word
        if (line[0] == '#' || line[0] == 0) continue;
        std::stringstream ss(line);
        std::string cmd;
        if (!(ss >> cmd)) continue;
        if (cmd == "set") {
            gYards.push_back({});
            std::string name;
            std::getline(ss >> std::ws, name);
            gYards.back().name = name;
            continue;
        }
        if (gYards.empty()) continue; // an entry before any "set" line: nowhere to put it
        YardSet* cur = &gYards.back();
        YardEntry e;
        e.kind = cmd;
        if (cmd == "path" || cmd == "fence" || cmd == "garden") {
            if (!(ss >> e.x0 >> e.z0 >> e.x1 >> e.z1)) continue;
        } else if (cmd == "heap") {
            if (!(ss >> e.x0 >> e.z0 >> e.n) || e.n <= 0) continue;
            ss >> e.material; // optional: empty is the kind's default
        } else if (cmd == "gate" || cmd == "well" || cmd == "tree") {
            if (!(ss >> e.x0 >> e.z0)) continue;
            // tree: parsed but dropped - TreeSystem has no plant API to place it with.
        } else if (cmd == "part") {
            int o = 0;
            if (!(ss >> e.type >> e.x0 >> e.y0 >> e.z0 >> o)) continue;
            const PartType t = YardsTypeNamed(e.type);
            if (t == PartType::Count) continue; // a type this build doesn't have
            e.orient = o;
            ss >> e.material; // optional
        } else continue; // an unknown command: the yard stands without it
        cur->entries.push_back(e);
    }
    fclose(f);
    return !gYards.empty();
}

const YardSet* Yards_Find(const std::string& name) {
    for (const YardSet& s : gYards) if (s.name == name) return &s;
    return nullptr;
}
size_t Yards_Count() { return gYards.size(); }

YardSet Yards_Fit(const YardSet& set, Int3 lo, Int3 hi) {
    auto out = [](int v, int a, int b) { return v < 0 ? v + a : v > 0 ? v + b : 0; };
    YardSet fit = set;
    for (YardEntry& e : fit.entries) {
        e.x0 = out(e.x0, lo.x, hi.x); e.x1 = out(e.x1, lo.x, hi.x);
        e.z0 = out(e.z0, lo.z, hi.z); e.z1 = out(e.z1, lo.z, hi.z);
    }
    return fit;
}

YardPlan Yards_Plan(const YardSet& set, uint64_t seed) {
    YardPlan plan;
    uint64_t h = seed; // no rand(), no clock: the file order and this seed alone decide the yard
    std::vector<Int3> used; // cells already taken, so an entry never lands on another
    auto occupied = [&](int x, int y, int z) {
        for (const Int3& u : used) if (u.x == x && u.y == y && u.z == z) return true;
        return false;
    };
    // Every part goes through here, so a gate placed before its fence replaces that fence's cell.
    auto add = [&](PartType t, int x, int y, int z, int o, const std::string& mat) {
        if (occupied(x, y, z)) return;
        used.push_back({ x, y, z });
        const int m = (!mat.empty() && IsShape(t)) ? std::max(0, BuildMaterialForItem(mat.c_str())) : 0;
        plan.parts.push_back({ t, { x, y, z }, (uint8_t)o, (uint8_t)m });
    };
    auto matDefault = [](const std::string& kind) {
        return kind == "path" ? std::string("stone_brick") : kind == "heap" ? std::string("oak_log") : std::string();
    };
    for (const YardEntry& e : set.entries) {
        const std::string mat = !e.material.empty() ? e.material : matDefault(e.kind);
        const int x0 = e.x0, z0 = e.z0, x1 = e.x1, z1 = e.z1; // the entry's rectangle, in plot cells
        if (e.kind == "path") { // a walk: along z0 to x1, then up the last column (its corner cell is already used)
            const int sx = x1 >= x0 ? 1 : -1, sz = z1 >= z0 ? 1 : -1;
            for (int x = x0;; x += sx) { add(PartType::Slab, x, 0, z0, 0, mat); if (x == x1) break; }
            for (int z = z0;; z += sz) { add(PartType::Slab, x1, 0, z, 0, mat); if (z == z1) break; }
        } else if (e.kind == "fence") { // the rectangle's border only, its middle left open
            for (int x = x0; x <= x1; ++x) for (int z = z0; z <= z1; ++z)
                if (x == x0 || x == x1 || z == z0 || z == z1) add(PartType::Fence, x, 0, z, 0, mat);
        } else if (e.kind == "gate") {
            add(PartType::Gate, e.x0, 0, e.z0, 0, mat);
        } else if (e.kind == "heap") { // a loose pile: tries around the spot, then the patch filled row-major
            const int spread = 2 + e.n / 2;
            for (int i = 0; i < e.n; ++i) {
                int cx = e.x0 - spread / 2, cz = e.z0 - spread / 2;
                for (int a = 0; a < 32; ++a) {
                    cx = e.x0 - spread / 2 + (int)(YardsUnit(h) * spread);
                    cz = e.z0 - spread / 2 + (int)(YardsUnit(h) * spread);
                    if (!occupied(cx, 0, cz)) break;
                }
                if (occupied(cx, 0, cz)) { // tries all hit taken cells: rescan row-major
                    bool free = false;
                    for (int z = e.z0 - spread / 2; z <= e.z0 + spread / 2 && !free; ++z)
                        for (int x = e.x0 - spread / 2; x <= e.x0 + spread / 2; ++x)
                            if (!occupied(x, 0, z)) { cx = x; cz = z; free = true; break; }
                    if (!free) break; // patch full: stop, never fall back to (0, 0)
                }
                add(PartType::Cube, cx, 0, cz, 0, mat);
            }
        } else if (e.kind == "garden") {
            for (int x = x0; x <= x1; ++x) for (int z = z0; z <= z1; ++z) add(PartType::Farmland, x, 0, z, 0, mat);
            TerrainEdit ed{}; // metres from the yard corner: the till brush covers the whole plot
            ed.till = true;
            ed.center = { 0.5f * (float)(x0 + x1 + 1) * kCellSize, 0.0f, 0.5f * (float)(z0 + z1 + 1) * kCellSize };
            ed.radius = 0.5f * Vector3Length({ (float)((x1 - x0 + 1) * kCellSize), 0.0f, (float)((z1 - z0 + 1) * kCellSize) });
            plan.edits.push_back(ed);
        } else if (e.kind == "well") {
            add(PartType::HandPump, e.x0, 0, e.z0, 0, mat);
        } else if (e.kind == "part") {
            add(YardsTypeNamed(e.type), e.x0, e.y0, e.z0, e.orient, mat);
        } // tree: nothing to place it with
    }
    return plan;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"

TEST(Yards, YardsTxtParses) {
    ASSERT_TRUE(Yards_Load("resources/data/yards.txt"));
    EXPECT_EQ(Yards_Count(), 3u);
    const YardSet* f = Yards_Find("forest_farmstead");
    ASSERT_NE(f, nullptr);
    ASSERT_EQ(f->entries.size(), 7u);
    static const char* kKinds[] = { "gate", "fence", "path", "heap", "garden", "well", "tree" };
    for (size_t i = 0; i < f->entries.size(); ++i) EXPECT_EQ(f->entries[i].kind, kKinds[i]);
    EXPECT_EQ(f->entries[3].n, 6); // heap 5 5 6
    EXPECT_NE(Yards_Find("camp"), nullptr);
    EXPECT_EQ(Yards_Find("nope"), nullptr);
}

TEST(Yards, PlanIsSeededAndStable) {
    const YardSet* f = Yards_Find("forest_farmstead");
    ASSERT_NE(f, nullptr);
    const YardPlan a = Yards_Plan(*f, 7), b = Yards_Plan(*f, 7);
    ASSERT_EQ(a.parts.size(), b.parts.size());
    for (size_t i = 0; i < a.parts.size(); ++i) {
        EXPECT_EQ((int)a.parts[i].type, (int)b.parts[i].type);
        EXPECT_EQ(a.parts[i].origin.x, b.parts[i].origin.x);
        EXPECT_EQ(a.parts[i].origin.y, b.parts[i].origin.y);
        EXPECT_EQ(a.parts[i].origin.z, b.parts[i].origin.z);
    }
    ASSERT_EQ(a.edits.size(), b.edits.size());
    ASSERT_FALSE(a.edits.empty());
    EXPECT_TRUE(a.edits[0].till);
    auto sum = [](const YardPlan& p) {
        int64_t s = 0;
        for (const Part& pa : p.parts) if (pa.type == PartType::Cube) s += (int64_t)pa.origin.x * 31 + pa.origin.z;
        return s;
    };
    EXPECT_NE(sum(Yards_Plan(*f, 8)), sum(a)); // a different seed scatters the heap elsewhere
}

TEST(Yards, HeapAndPathExpand) {
    YardSet s;
    s.name = "test";
    s.entries.push_back({ "heap", "", 10, 0, 10, 0, 0, 5, 0, "" });
    s.entries.push_back({ "path", "", 0, 0, 0, 3, 0, 0, 0, "" });
    const YardPlan p = Yards_Plan(s, 3);
    int cubes = 0, slabs = 0;
    for (const Part& pa : p.parts) {
        if (pa.type == PartType::Cube) ++cubes;
        if (pa.type == PartType::Slab) { ++slabs; EXPECT_EQ(pa.material, (uint8_t)BuildMaterialForItem("stone_brick")); }
    }
    EXPECT_EQ(cubes, 5);
    EXPECT_EQ(slabs, 4);
}
TEST(Yards, HeapFillsWhenCrowded) {
    // n=5 -> spread 4: tries cover x0-2..x0+1; the fallback the whole patch x0-2..x0+2.
    // Slabs fill every cell but z0+2: every cube comes from the fallback and must land.
    for (uint64_t seed : { 1ull, 7ull, 42ull }) {
        const int x0 = 10, z0 = 10;
        YardSet s;
        s.name = "crowded";
        for (int z = z0 - 2; z <= z0 + 2; ++z) // slabs first: they occupy the patch
            for (int x = x0 - 2; x <= x0 + 2; ++x)
                if (z != z0 + 2) s.entries.push_back({ "part", "slab", x, 0, z, 0, 0, 0, 0, "" });
        s.entries.push_back({ "heap", "", x0, 0, z0, 0, 0, 5, 0, "" });
        const YardPlan p = Yards_Plan(s, seed);
        int cubes = 0;
        for (const Part& pa : p.parts) if (pa.type == PartType::Cube) ++cubes;
        EXPECT_EQ(cubes, 5) << "seed " << seed;
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
