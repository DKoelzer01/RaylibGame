#include "worktaint.h"
#include "mana.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <map>
#include <string>
#include <tuple>

namespace {
    struct Key {
        int body, x, y, z;
        bool operator<(const Key& o) const { return std::tie(body, x, y, z) < std::tie(o.body, o.x, o.y, o.z); }
    };
    struct Cell {
        std::array<int, kManaMaxKinds> temp{}, perm{}; // permille, 0..1000 each
        bool empty() const {
            for (int k = 0; k < kManaMaxKinds; ++k) if (temp[k] > 0 || perm[k] > 0) return false;
            return true;
        }
    };
    std::map<Key, Cell> cells;           // ordered: iteration (and so the output order) is deterministic
    std::map<int, unsigned> versions;

    int Index(double v) { return (int)std::floor(v / kWorldTaintCellM); }
    Key KeyAt(int body, const DVec3& p) { return { body, Index(p.x), Index(p.y), Index(p.z) }; }
    DVec3 CentreOf(const Key& k) {
        return { (k.x + 0.5) * kWorldTaintCellM, (k.y + 0.5) * kWorldTaintCellM, (k.z + 0.5) * kWorldTaintCellM };
    }
    // The dominant kind of a cell: the largest total (both layers, capped at 1000), the lowest kind on a tie.
    WorldTaintSample Dominant(const Cell& c) {
        WorldTaintSample s;
        int best = 0;
        for (int k = 0; k < kManaMaxKinds; ++k) {
            const int total = std::min(1000, c.temp[k] + c.perm[k]);
            if (total > best) { best = total; s.kind = k; s.strength = total / 1000.0f; s.permanent = c.perm[k] > 0 && c.perm[k] >= c.temp[k]; }
        }
        return s;
    }
    void Bump(int body) { ++versions[body]; }
}

bool WorldTaint_KindCanBePermanent(int kind) {
    if (kind < 0 || kind >= Mana_Count()) return false;
    const std::string& id = Mana_Kind(kind).id;
    return id == "void" || id == "rot";
}

void WorldTaint_Add(int bodyId, const DVec3& localPos, int kind, int amountPermille, bool permanent) {
    if (kind < 0 || kind >= kManaMaxKinds || amountPermille <= 0) return;
    Cell& c = cells[KeyAt(bodyId, localPos)];
    auto& layer = (permanent && WorldTaint_KindCanBePermanent(kind)) ? c.perm : c.temp;
    const int before = layer[kind];
    layer[kind] = std::min(1000, before + amountPermille);
    if (layer[kind] != before) Bump(bodyId);
}

void WorldTaint_Tick(int bodyId, int permille) {
    if (permille <= 0) return;
    bool changed = false;
    for (auto it = cells.lower_bound({ bodyId, INT32_MIN, INT32_MIN, INT32_MIN }); it != cells.end() && it->first.body == bodyId;) {
        for (int k = 0; k < kManaMaxKinds; ++k) {
            const int next = std::max(0, it->second.temp[k] - permille);
            changed |= next != it->second.temp[k];
            it->second.temp[k] = next;
        }
        it = it->second.empty() ? cells.erase(it) : std::next(it);
    }
    if (changed) Bump(bodyId);
}

int WorldTaint_Cleanse(int bodyId, const DVec3& localPos, double radius, int permille) {
    if (permille <= 0) return 0;
    int removed = 0;
    for (auto it = cells.lower_bound({ bodyId, INT32_MIN, INT32_MIN, INT32_MIN }); it != cells.end() && it->first.body == bodyId;) {
        const DVec3 d = CentreOf(it->first) - localPos;
        if (d.length() <= radius + kWorldTaintCellM * 0.5) {
            for (int k = 0; k < kManaMaxKinds; ++k) {
                const int next = std::max(0, it->second.temp[k] - permille);
                removed += it->second.temp[k] - next;
                it->second.temp[k] = next;
            }
        }
        it = it->second.empty() ? cells.erase(it) : std::next(it);
    }
    if (removed > 0) Bump(bodyId);
    return removed;
}

WorldTaintSample WorldTaint_At(int bodyId, const DVec3& localPos) {
    const auto it = cells.find(KeyAt(bodyId, localPos));
    return it == cells.end() ? WorldTaintSample{} : Dominant(it->second);
}

void WorldTaint_Cells(int bodyId, const DVec3& centre, double radius, std::vector<WorldTaintCell>& out) {
    out.clear();
    for (auto it = cells.lower_bound({ bodyId, INT32_MIN, INT32_MIN, INT32_MIN }); it != cells.end() && it->first.body == bodyId; ++it) {
        const DVec3 c = CentreOf(it->first);
        if ((c - centre).length() > radius + kWorldTaintCellM * 0.5) continue;
        const WorldTaintSample s = Dominant(it->second);
        if (s.kind < 0) continue;
        out.push_back({ c, kWorldTaintCellM, s.kind, s.strength, s.permanent });
    }
}

unsigned WorldTaint_Version(int bodyId) {
    const auto it = versions.find(bodyId);
    return it == versions.end() ? 0u : it->second;
}

void WorldTaint_Clear() { cells.clear(); versions.clear(); }

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2879) ----
#include <gtest/gtest.h>

TEST(WorldTaint, AddSampleTickAndCleanse) {
    ASSERT_TRUE(Mana_Load());
    WorldTaint_Clear();
    const int fire = Mana_Find("fire"), rot = Mana_Find("rot"), earth = Mana_Find("earth");
    ASSERT_GE(fire, 0); ASSERT_GE(rot, 0); ASSERT_GE(earth, 0);
    EXPECT_EQ(WorldTaint_At(1, { 5, 5, 5 }).kind, -1) << "an untouched field has no taint";
    EXPECT_EQ(WorldTaint_Version(1), 0u);

    WorldTaint_Add(1, { 5, 5, 5 }, fire, 400, false);
    const unsigned v1 = WorldTaint_Version(1);
    EXPECT_GT(v1, 0u);
    WorldTaintSample s = WorldTaint_At(1, { 20, 30, 1 }); // the same 32 m cell
    EXPECT_EQ(s.kind, fire);
    EXPECT_FLOAT_EQ(s.strength, 0.4f);
    EXPECT_FALSE(s.permanent);
    EXPECT_EQ(WorldTaint_At(1, { 40, 5, 5 }).kind, -1) << "the next cell is clean";
    EXPECT_EQ(WorldTaint_At(2, { 5, 5, 5 }).kind, -1) << "another body is clean";

    WorldTaint_Add(1, { 5, 5, 5 }, fire, 900, false);
    EXPECT_FLOAT_EQ(WorldTaint_At(1, { 5, 5, 5 }).strength, 1.0f) << "clamped at 1000 permille";

    // Fire cannot be permanent: asking for it stores the temporary layer. Rot can.
    WorldTaint_Add(1, { -5, -5, -5 }, fire, 500, true);
    EXPECT_FALSE(WorldTaint_At(1, { -5, -5, -5 }).permanent);
    WorldTaint_Add(1, { -5, -5, -5 }, rot, 700, true);
    s = WorldTaint_At(1, { -5, -5, -5 });
    EXPECT_EQ(s.kind, rot) << "700 rot outweighs 500 fire";
    EXPECT_TRUE(s.permanent);

    // Tick fades the temporary layers only: the fire cell goes, the permanent rot stays.
    const unsigned v2 = WorldTaint_Version(1);
    WorldTaint_Tick(1, 1000);
    EXPECT_GT(WorldTaint_Version(1), v2);
    EXPECT_EQ(WorldTaint_At(1, { 5, 5, 5 }).kind, -1);
    s = WorldTaint_At(1, { -5, -5, -5 });
    EXPECT_EQ(s.kind, rot);
    EXPECT_FLOAT_EQ(s.strength, 0.7f);
    const unsigned v3 = WorldTaint_Version(1);
    WorldTaint_Tick(1, 1000);
    EXPECT_EQ(WorldTaint_Version(1), v3) << "nothing left to fade: no change, no bump";

    // Cleanse removes temporary taint near a point and reports how much; permanent taint stays.
    WorldTaint_Add(1, { 100, 0, 0 }, earth, 300, false);
    WorldTaint_Add(1, { 100, 0, 0 }, rot, 200, true);
    EXPECT_EQ(WorldTaint_Cleanse(1, { 100, 0, 0 }, 10.0, 250), 250 - 0) << "300 earth, up to 250 removed";
    EXPECT_EQ(WorldTaint_At(1, { 100, 0, 0 }).kind, rot) << "50 earth left against 200 permanent rot";
    EXPECT_EQ(WorldTaint_Cleanse(1, { 900, 0, 0 }, 10.0, 250), 0) << "nothing there";
    EXPECT_EQ(WorldTaint_At(1, { -5, -5, -5 }).kind, rot);
}

TEST(WorldTaint, CellsListsTheTaintedCellsInOrder) {
    ASSERT_TRUE(Mana_Load());
    WorldTaint_Clear();
    const int fire = Mana_Find("fire"), rot = Mana_Find("rot");
    WorldTaint_Add(7, { 70, 0, 0 }, fire, 300, false);
    WorldTaint_Add(7, { 5, 0, 0 }, rot, 800, true);
    WorldTaint_Add(7, { 5000, 0, 0 }, fire, 300, false);
    std::vector<WorldTaintCell> cellsOut;
    WorldTaint_Cells(7, { 0, 0, 0 }, 100.0, cellsOut);
    ASSERT_EQ(cellsOut.size(), 2u) << "the far cell is out of range";
    EXPECT_EQ(cellsOut[0].kind, rot) << "cell index order: x = 0 before x = 2";
    EXPECT_DOUBLE_EQ(cellsOut[0].centre.x, 16.0);
    EXPECT_DOUBLE_EQ(cellsOut[0].sizeM, 32.0);
    EXPECT_TRUE(cellsOut[0].permanent);
    EXPECT_EQ(cellsOut[1].kind, fire);
    EXPECT_FLOAT_EQ(cellsOut[1].strength, 0.3f);
    WorldTaint_Cells(8, { 0, 0, 0 }, 100.0, cellsOut);
    EXPECT_TRUE(cellsOut.empty());
}
#endif
