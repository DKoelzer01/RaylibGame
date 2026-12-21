// v2 feature builder (#3244 D4): chimney / smokestack from p.features (role Column).
// Deterministic: integer maths only, no rand().
#include "structplan.h"
#include "voxel.h"

#include <algorithm>
#include <array>
#include <cstdint>
#include <set>
#include <string>
#include <vector>

namespace {
uint8_t FeatureMaterial(const std::string& item) { return (uint8_t)std::max(0, BuildMaterialForItem(item.c_str())); }

// 1 + the highest footprint cell y of the role's parts inside V's cell rect; -1 if there are none.
int RoleTopBase(const SpBuilt& out, SpRole role, const SpRect& V, int u) {
    int top = -1;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (size_t i = 0; i < out.parts.size() && i < out.roles.size(); ++i) {
        if (out.roles[i] != role) continue;
        fp.clear();
        Plot::Footprint(out.parts[i], fp);
        for (const auto& c : fp)
            if (c.first.x >= u * V.x && c.first.x < u * (V.x + V.w) && c.first.z >= u * V.y && c.first.z < u * (V.y + V.h))
                top = std::max(top, c.first.y);
    }
    return top < 0 ? -1 : top + 1;
}
} // namespace

// (#3244 D4) One stack (role Column) at the given bu end, from cell y 0 to top (cells); false when a cell is taken
// (inside a volume rect or held by an existing part's footprint): nothing is added then. The chimney is a 1 x 2 cell
// Cube column hugging the end wall (2 cells across the ridge, 1 cell of depth), the smokestack a stack of
// SpUnitPart(u) (Block at u = 2, 1x1x1 Cube at u = 1).
static bool AddStack(SpBuilt& out, const SpMass& m, int bx, int bz, int top, uint8_t plinthM, uint8_t accentM, uint8_t trimM,
                     bool chimney, bool plusSide, bool alongX, int plinthCourses, int u) {
    // Occupancy: every cell of every existing part (parts added earlier this call are in out.parts too).
    std::set<std::array<int, 3>> occupied;
    std::vector<std::pair<Int3, CellShape>> fp;
    for (const Part& part : out.parts) {
        fp.clear();
        Plot::Footprint(part, fp);
        for (const auto& c : fp) occupied.insert({ c.first.x, c.first.y, c.first.z });
    }
    // The cells over y in [0, top) must stay clear of volumes and parts: the chimney's u cells (the depth bu nearest
    // the wall, the u along bu), the smokestack's u*u cells (u*bx..u*bx+u-1, u*bz..u*bz+u-1).
    // Chimney: 1 cell of depth (cell u*end+u-1 on the minus side, u*end on the plus side) x the u along cells (manual fix of
    // the worker's 1 x 1 footprint, which also offset both axes).
    const int dOff = plusSide ? 0 : u - 1;
    const int cx0 = u * bx + (chimney && alongX ? dOff : 0);
    const int cz0 = u * bz + (chimney && !alongX ? dOff : 0);
    const int w = !chimney ? u : (alongX ? 1 : 2), d = !chimney ? u : (alongX ? 2 : 1);
    for (int y = 0; y < top; ++y)
        for (int dx = 0; dx < w; ++dx)
            for (int dz = 0; dz < d; ++dz) {
                const int x = cx0 + dx, z = cz0 + dz;
                for (const SpRect& R : m.volumes)
                    if (x >= u * R.x && x < u * (R.x + R.w) && z >= u * R.y && z < u * (R.y + R.h)) return false;
                if (occupied.count({ x, y, z })) return false;
            }
    if (chimney) {
        // One Cube per cell: w x d cells for each y in [0, top); the course is y / u.
        for (int y = 0; y < top; ++y) {
            const int course = y / u;
            uint8_t mat = (course < plinthCourses || accentM == 0) ? plinthM : accentM; // accent not a build material: plinth
            for (int dx = 0; dx < w; ++dx)
                for (int dz = 0; dz < d; ++dz) {
                    out.parts.push_back(Part{ PartType::Cube, { cx0 + dx, y, cz0 + dz }, 0, mat });
                    out.roles.push_back(SpRole::Column);
                }
        }
        return true;
    }
    // n = (top + u - 1) / u SpUnitPart(u) parts, origin (u*bx, u*c, u*bz), c in 0..n-1.
    const int n = (top + u - 1) / u;
    for (int c = 0; c < n; ++c) {
        uint8_t mat = plinthM;
        if (c % 4 == 3 && c > 0) mat = trimM;
        out.parts.push_back(Part{ SpUnitPart(u), { u * bx, u * c, u * bz }, 0, mat });
        out.roles.push_back(SpRole::Column);
    }
    return true;
}

void StructPlan_FeaturesV2(const StructPlan& p, const SpMass& m, const BuildingStyle& st, SpBuilt& out) {
    if (m.volumes.empty()) return;
    const int u = SpUnit(p); // (#3563) cells per bu
    const bool chimney = std::find(p.features.begin(), p.features.end(), "chimney") != p.features.end();
    const bool smokestack = std::find(p.features.begin(), p.features.end(), "smokestack") != p.features.end();
    if (!chimney && !smokestack) return;
    const SpRect V = m.volumes[0];
    // The ridge axis: along x when the volume is wider, else along z. The two ends sit one bu out.
    const bool alongX = V.w >= V.h;
    const int minus = alongX ? V.x - 1 : V.y - 1;
    const int plus = alongX ? V.x + V.w : V.y + V.h;
    const int cross = alongX ? V.y + V.h / 2 : V.x + V.w / 2; // the other axis: the volume's middle
    const uint8_t plinthM = FeatureMaterial(st.palette.plinth);
    const uint8_t accentM = FeatureMaterial(st.palette.accent);
    const uint8_t trimM = FeatureMaterial(st.palette.trim);
    // wallTop (cells): 1 + the highest Wall footprint y inside V's cell rect, else one storey.
    const int wb = RoleTopBase(out, SpRole::Wall, V, u);
    const int wallTop = wb >= 0 ? wb : st.storeyCells;
    // The ends to try, in the feature's order: chimney minus first, smokestack plus first.
    const int order[2] = { chimney ? minus : plus, chimney ? plus : minus };
    // The stack's height (cells), from the walls and the roofs over volume 0.
    int top;
    if (chimney) {
        const int rb = RoleTopBase(out, SpRole::Roof, V, u);
        const int roofTop = rb >= 0 ? rb : wallTop;
        top = roofTop + 2; // cells: the stack rises 1 m over the roof
    } else {
        top = wallTop + 8; // cells: 4 m of stack over the walls
    }
    // Both features may be built (different ends); the second must also respect the cells the first took.
    // Along the end wall the middle is usually a window or door with shutters and a sill outside: try the bu
    // nearest the middle first, then outwards (manual edit of the worker's mid-span-only rule).
    const int lo = alongX ? V.y : V.x, hi = alongX ? V.y + V.h - 1 : V.x + V.w - 1;
    bool done = false;
    for (int end : order) {
        for (int off = 0; off <= hi - lo && !done; ++off)
            for (int sgn = -1; sgn <= 1 && !done; sgn += 2) {
                if (off == 0 && sgn > 0) continue;
                const int c = cross + sgn * off;
                if (c < lo || c > hi) continue;
                const int bx = alongX ? end : c;
                const int bz = alongX ? c : end;
                // The chimney's depth bu is the one nearest the wall: u*end+u-1 on the minus side, u*end on the plus side.
                const bool plusSide = end == plus;
                if (AddStack(out, m, bx, bz, top, plinthM, accentM, trimM, chimney, plusSide, alongX, st.plinthCourses, u)) done = true;
            }
        if (done) break;
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// (#3244 D4) The feature stacks: parts with role Column (Blocks for the smokestack, Cubes for the chimney), only when
// the plan holds the feature.
namespace {
int CountColumnBlocks(const SpBuilt& out) {
    int n = 0;
    for (size_t i = 0; i < out.parts.size() && i < out.roles.size(); ++i)
        if ((out.parts[i].type == PartType::Block || out.parts[i].type == PartType::Cube) && out.roles[i] == SpRole::Column) ++n;
    return n;
}

bool HasFeature(const StructPlan& p, const char* name) {
    return std::find(p.features.begin(), p.features.end(), name) != p.features.end();
}

// kinds x sizes x seeds 0..99: the count is 0 without the feature; with it 0 or >= 6 (0 only when both ends are
// blocked). `built` counts the runs that did build a stack (the successes).
void RunFeatureLoop(const std::vector<std::string>& kinds, const char* culture, const char* feature, int& built) {
    built = 0;
    for (const std::string& kind : kinds) {
        const StructKind* k = StructKind_Get(kind.c_str());
        ASSERT_TRUE(k != nullptr) << kind;
        for (const char* size : { "tiny", "small" })
            for (unsigned seed = 0; seed < 100; ++seed) {
                SiteBrief b;
                b.building = kind; b.culture = culture; b.size = size; b.storeys = k->storeysMin;
                StructPlan p; std::string err;
                ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(b, seed), p, err)) << err;
                SpBuilt out; std::vector<SpIssue> is;
                if (!StructPlan_BuildV2(b, seed, out, is)) continue;
                const int count = CountColumnBlocks(out);
                const std::string where = kind + " " + culture + " " + size + " seed " + std::to_string(seed);
                if (HasFeature(p, feature)) {
                    EXPECT_TRUE(count == 0 || count >= 6) << where << " count " << count;
                    if (count > 0) ++built;
                } else {
                    EXPECT_EQ(count, 0) << where;
                }
            }
    }
}
} // namespace

TEST(StructShell, ChimneyFromFeature) {
    int builtMedieval = 0, builtSteampunk = 0;
    RunFeatureLoop({ "cottage", "hall" }, "medieval", "chimney", builtMedieval);
    RunFeatureLoop({ "hall", "depot", "workshop" }, "steampunk", "smokestack", builtSteampunk);
    EXPECT_GE(builtMedieval, 30);
    EXPECT_GE(builtSteampunk, 30);
}

TEST(StructShell, AddStackGridUnit) {
    // Smokestack: one Block per u cells tall, at u*bx, u*c, u*bz.
    SpMass m;
    {
        SpBuilt out;
        EXPECT_TRUE(AddStack(out, m, 1, 0, 4, 0, 0, 0, false, true, true, 0, 2));
        ASSERT_EQ(out.parts.size(), 2u);
        EXPECT_EQ(out.parts[0].type, PartType::Block);
        EXPECT_EQ(out.parts[1].type, PartType::Block);
        EXPECT_EQ(out.parts[0].origin, (Int3{ 2, 0, 0 }));
        EXPECT_EQ(out.parts[1].origin, (Int3{ 2, 2, 0 }));
        ASSERT_EQ(out.roles.size(), 2u);
        EXPECT_EQ(out.roles[0], SpRole::Column);
        EXPECT_EQ(out.roles[1], SpRole::Column);
    }
    {
        SpBuilt out;
        EXPECT_TRUE(AddStack(out, m, 1, 0, 4, 0, 0, 0, false, true, true, 0, 1));
        ASSERT_EQ(out.parts.size(), 4u);
        EXPECT_EQ(out.parts[0].origin, (Int3{ 1, 0, 0 }));
        EXPECT_EQ(out.parts[1].origin, (Int3{ 1, 1, 0 }));
        EXPECT_EQ(out.parts[2].origin, (Int3{ 1, 2, 0 }));
        EXPECT_EQ(out.parts[3].origin, (Int3{ 1, 3, 0 }));
    }

    // RoleTopBase: the bu-space V rect scaled by u.
    {
        SpBuilt out;
        out.parts.push_back(Part{ PartType::Block, { 2, 0, 0 }, 0, 0 });
        out.roles.push_back(SpRole::Wall);
        EXPECT_GT(RoleTopBase(out, SpRole::Wall, SpRect{ 1, 0, 1, 1 }, 2), 0);
        EXPECT_EQ(RoleTopBase(out, SpRole::Wall, SpRect{ 0, 0, 1, 1 }, 2), -1);
        EXPECT_GT(RoleTopBase(out, SpRole::Wall, SpRect{ 2, 0, 1, 1 }, 1), 0);
        EXPECT_EQ(RoleTopBase(out, SpRole::Wall, SpRect{ 2, 0, 1, 1 }, 2), -1);
    }

    // Determinism: the same brief and seed build the same parts in the same order.
    for (unsigned seed = 1; seed <= 5; ++seed) {
        SiteBrief b;
        b.building = "hall";
        b.culture = "medieval";
        b.size = "small";
        b.storeys = 2;
        SpBuilt out0, out1;
        std::vector<SpIssue> is0, is1;
        ASSERT_TRUE(StructPlan_BuildV2(b, seed, out0, is0));
        ASSERT_TRUE(StructPlan_BuildV2(b, seed, out1, is1));
        ASSERT_EQ(out0.parts.size(), out1.parts.size());
        ASSERT_EQ(out0.roles.size(), out1.roles.size());
        for (size_t i = 0; i < out0.parts.size(); ++i) {
            EXPECT_EQ(out0.parts[i].type, out1.parts[i].type) << " part " << i;
            EXPECT_EQ(out0.parts[i].origin.x, out1.parts[i].origin.x) << " part " << i;
            EXPECT_EQ(out0.parts[i].origin.y, out1.parts[i].origin.y) << " part " << i;
            EXPECT_EQ(out0.parts[i].origin.z, out1.parts[i].origin.z) << " part " << i;
            EXPECT_EQ(out0.parts[i].orient, out1.parts[i].orient) << " part " << i;
            EXPECT_EQ(out0.parts[i].material, out1.parts[i].material) << " part " << i;
            EXPECT_EQ(out0.roles[i], out1.roles[i]) << " part " << i;
        }
    }
}

TEST(StructShell, AddStackGridOneSmokestack) {
    // (#3563) u = 1: four 1x1x1 Cubes, one cell apart in y, no shared cells.
    SpMass m;
    SpBuilt out;
    EXPECT_TRUE(AddStack(out, m, 1, 0, 4, 0, 0, 0, false, true, true, 0, 1));
    ASSERT_EQ(out.parts.size(), 4u);
    ASSERT_EQ(out.roles.size(), 4u);
    std::vector<std::pair<Int3, CellShape>> fp;
    std::set<std::tuple<int, int, int>> cells;
    for (size_t i = 0; i < out.parts.size(); ++i) {
        EXPECT_EQ(out.roles[i], SpRole::Column) << " part " << i;
        EXPECT_EQ(out.parts[i].type, PartType::Cube) << " part " << i;
        fp.clear();
        Plot::Footprint(out.parts[i], fp);
        for (const auto& c : fp) EXPECT_TRUE(cells.insert(std::make_tuple(c.first.x, c.first.y, c.first.z)).second);
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
