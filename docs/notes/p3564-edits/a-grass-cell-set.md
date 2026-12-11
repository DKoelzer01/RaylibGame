# Chunk A (#3564 step 3a): GrassCellSet + the persistent per-plot grass state

One behaviour: GrassBlockPlot's three sets become an additive wrapper whose count/empty/insert keep their
std::unordered_set meaning, so every reader compiles and behaves unchanged (foliage.cpp:124-129,
voxel.cpp:4374/4568/5125/5339, audioscene.cpp:104-105), while chunk B's producer applies edits in O(changed)
instead of rebuilding whole sets. Plus the persistent per-plot state chunk B keys on: the new GrassPlotState
struct and the new Planetoid::grassStates member (unused until B). No production logic changes: the old Sync
(world.cpp:601-617) and the audio fixtures (audioscene.cpp:274-276, 311) keep compiling through insert().

## Files
1. src/engine/foliage.h — one include, the new type, three member type swaps.
2. src/engine/worldtypes.h — the new GrassPlotState struct, the new grassStates member.
3. src/engine/audioscene.cpp — one test in its existing RAYLIBGAME_UNIT_TESTS block.

## foliage.h
Add `#include <unordered_map>` after `#include <memory>` (line 5).
Add the new type `GrassCellSet` between line 32 (blank line after the ScatterGrass declaration) and line 33
(the `// #830:` comment), verbatim:
```cpp
// (#3564) One blocker set with an incremental base: base is shared and never mutated (published snapshots keep
// reading it), delta holds the edits since the base (1 = present, 0 = removed), nAdded counts live inserts.
// count/empty/insert keep their std::unordered_set meaning: empty() never returns true while count() is true
// somewhere; it may return false while the set is logically empty, which the readers gate on.
struct GrassCellSet {
    std::shared_ptr<const std::unordered_set<Int3>> base;
    std::unordered_map<Int3, char> delta;
    int nAdded = 0;
    bool count(const Int3& c) const {
        const auto it = delta.find(c);
        if (it != delta.end()) return it->second != 0;
        return base && base->count(c) != 0;
    }
    bool empty() const { return nAdded == 0 && (!base || base->empty()); }
    void insert(const Int3& c) { delta[c] = 1; ++nAdded; }
    void set(const Int3& c, bool present) {
        const auto it = delta.find(c);
        const bool was = it != delta.end() ? it->second != 0 : (base && base->count(c) != 0);
        delta[c] = present ? 1 : 0;
        if (present && !was) ++nAdded;
        if (!present && was) --nAdded;
    }
    void compact() { // fold the delta into a fresh base object; the old base stays untouched
        if (delta.empty()) return;
        auto b = std::make_shared<std::unordered_set<Int3>>(base ? *base : std::unordered_set<Int3>());
        for (const auto& kv : delta) { if (kv.second) b->insert(kv.first); else b->erase(kv.first); }
        base = b; delta.clear(); nAdded = 0;
    }
};
```
Then replace GrassBlockPlot (lines 35-37) with, verbatim:
```cpp
struct GrassBlockPlot { DVec3 origin{}; Vector3 east{}, up{}, north{}; float radius = 0.0f; GrassCellSet cells;
                        GrassCellSet solid;  // (#908) solid: building blocks (not glass, not small parts): they shade the ground under them
                        GrassCellSet full; }; // (#1773) the solid cells a block fills whole: the water mesh stays out of them
```

## worldtypes.h
Add the new struct `GrassPlotState` above `class Planetoid : public Object {` (line 85; line 83 is the previous
class's closing brace), verbatim:
```cpp
// (#3564) The persistent per-plot grass-blocker state (main thread only), keyed by plot id in Planetoid::grassStates.
struct GrassPlotState {
    GrassCellSet cells, solid, full;
    float radius = 0.0f; // grow-only bound over the plot's cells, metres; readers gate reach on it
};
```
Add the new public member `Planetoid::grassStates` after line 171 (`std::unique_ptr<PlotSet> plots;`), verbatim
(no new include: <unordered_map> already arrives via foliage.h at line 15):
```cpp
    std::unordered_map<uint32_t, GrassPlotState> grassStates;     // (#3564) the persistent per-plot grass blocker state, by plot id (main thread only)
```

## audioscene.cpp — the test
Add after line 338 (the closing brace of the last test in the block), before `#endif` (line 339), verbatim:
```cpp
// (#3564) GrassCellSet semantics: delta over a shared base, insert, copy independence, compact.
TEST(GrassCellSet, MembershipDeltaCopyAndCompact) {
    GrassCellSet s;
    EXPECT_TRUE(s.empty());
    s.insert(Int3{ 0, 0, 0 });
    EXPECT_TRUE(s.count(Int3{ 0, 0, 0 }));
    EXPECT_FALSE(s.empty());
    s.set(Int3{ 1, 2, 3 }, true);
    EXPECT_TRUE(s.count(Int3{ 1, 2, 3 }));
    s.set(Int3{ 1, 2, 3 }, false);
    EXPECT_FALSE(s.count(Int3{ 1, 2, 3 }));
    auto base = std::make_shared<std::unordered_set<Int3>>(std::unordered_set<Int3>{ Int3{ 5, 5, 5 } });
    GrassCellSet t; t.base = base;
    t.set(Int3{ 5, 5, 5 }, false);
    EXPECT_FALSE(t.count(Int3{ 5, 5, 5 }));
    EXPECT_EQ(base->count(Int3{ 5, 5, 5 }), 1u); // the shared base is untouched
    GrassCellSet u = t; // the copy takes the delta; later edits of the original do not reach it
    t.set(Int3{ 6, 6, 6 }, true);
    EXPECT_FALSE(u.count(Int3{ 6, 6, 6 }));
    EXPECT_TRUE(t.count(Int3{ 6, 6, 6 }));
    GrassCellSet v;
    v.set(Int3{ 7, 7, 7 }, true);
    v.compact();
    EXPECT_TRUE(v.count(Int3{ 7, 7, 7 }));
    EXPECT_TRUE(v.delta.empty());
    GrassCellSet w = v;
    v.set(Int3{ 8, 8, 8 }, true);
    v.compact(); // compact folds into a fresh base object
    EXPECT_FALSE(w.count(Int3{ 8, 8, 8 }));
    EXPECT_TRUE(v.count(Int3{ 8, 8, 8 }));
    EXPECT_TRUE(w.count(Int3{ 7, 7, 7 }));
}
```

Test: TEST(GrassCellSet, MembershipDeltaCopyAndCompact) — insert/set/count/empty semantics, a shared base never
mutated, copy independence, compact() folding the delta into a fresh base object.
test_cmd: $TESTS --gtest_filter=GrassCellSet.*
must_fail_on_base: true (GrassCellSet does not exist on the base; the test cannot compile without it).