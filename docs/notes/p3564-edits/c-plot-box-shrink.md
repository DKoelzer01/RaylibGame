# Chunk C (#3564 step 3a): Plot::remove shrinks the box incrementally — per-axis coord counts

One behaviour: removing a part no longer walks every cell of the plot (rebuildBox cost 81 ms per removal at
1M parts in the mega layout, 5 ms at 100k). Each axis keeps a coord -> count map of occupied cells; the box
bound of an axis is the map's first/last key, so a removal fixes the box in O(log n) and only when it erases
the last cell at a bound face. The box stays exact (same cellMin/cellMax rebuildBox gave), so boxOverlaps /
plotFor / bounds and the existing PlotBounds/PlotFor/PlotCull tests are unchanged; growBox's effect on place
is unchanged.

## Files
1. src/engine/plots.h — one include, two new private members, one new private method declaration.
2. src/engine/plots.cpp — growBox, the new shrinkBox, the remove() call site, rebuildBox, one test.

## plots.h
Add `#include <map>` after `#include <cstdint>` (line 17).
After line 294 (`Int3 boxMin{ 1, 1, 1 }, boxMax{ 0, 0, 0 };`), insert verbatim:
```cpp
    // (#3564) per-axis occupied-coord counts: the box bound of an axis is the map's first / last key, so remove()
    // shrinks the box in O(log n) per cell instead of walking every cell (rebuildBox).
    std::map<int, int> axisX, axisY, axisZ;
```
After line 295 (`void growBox(Int3 c);`), add the new private method declaration, verbatim:
```cpp
    void shrinkBox(Int3 c); // (#3564) the incremental counterpart of growBox, called per removed cell
```

## plots.cpp
1. growBox (lines 846-850): insert as the FIRST line of its body, verbatim:
```cpp
    ++axisX[c.x]; ++axisY[c.y]; ++axisZ[c.z];
```
(The rest of growBox, including the empty-box special case at line 847, is unchanged.)
2. Add the new definition of `Plot::shrinkBox` after growBox's closing brace (line 850; line 851 is rebuildBox —
the functions are packed with no blank lines), verbatim:
```cpp
// (#3564) One removed cell: drop its coords from the per-axis counts; when a coord that WAS a box bound on an
// axis loses its last cell, that bound becomes the map's next first / last key — or the empty sentinel
// (1,1,1)/(0,0,0) when the map is empty (then the plot holds no cells at all and every axis resets together).
void Plot::shrinkBox(Int3 c) {
    const int coord[3] = { c.x, c.y, c.z };
    std::map<int, int>* const maps[3] = { &axisX, &axisY, &axisZ };
    int* const los[3] = { &boxMin.x, &boxMin.y, &boxMin.z };
    int* const his[3] = { &boxMax.x, &boxMax.y, &boxMax.z };
    for (int a = 0; a < 3; ++a) {
        auto it = maps[a]->find(coord[a]);
        if (it == maps[a]->end() || --it->second > 0) continue; // still occupied elsewhere: no bound can move
        maps[a]->erase(it);
        const bool wasLo = *los[a] == coord[a], wasHi = *his[a] == coord[a];
        if (!wasLo && !wasHi) continue;
        if (maps[a]->empty()) { *los[a] = 1; *his[a] = 0; continue; }
        if (wasLo) *los[a] = maps[a]->begin()->first;
        if (wasHi) *his[a] = maps[a]->rbegin()->first;
    }
}
```
3. remove() (lines 813-829): inside the per-cell loop, after line 821 (`changedCells.push_back(c.first);`),
insert verbatim:
```cpp
        shrinkBox(c.first); // (#3564) O(log n) box maintenance, replacing the rebuildBox() walk
```
and DELETE line 823 (`    rebuildBox(); // (#2733) one pass over the cells: removals are rare next to the queries`).
Nothing else in remove() changes: the removed part becomes a PartType::Count sentinel at its own index, so the
indices stored in cells stay stable; lines 824-828 are unchanged.
4. rebuildBox (lines 851-854): replace the body with, verbatim (remove() no longer calls it; the counts must
stay consistent if it ever is):
```cpp
void Plot::rebuildBox() {
    axisX.clear(); axisY.clear(); axisZ.clear(); // (#3564) rebuild the per-axis counts along with the box
    boxMin = { 1, 1, 1 }; boxMax = { 0, 0, 0 };
    for (const auto& kv : cells) growBox(kv.first);
}
```

## Test — append in the RAYLIBGAME_UNIT_TESTS block, after line 2380 (the closing brace of the last test in the
block), before `#endif` (line 2381), verbatim:
```cpp
// (#3564) The box stays exact under removal: the per-axis counts replace the rebuildBox walk without changing
// cellMin/cellMax, so boxOverlaps / plotFor / bounds keep answering as before.
TEST(PlotBox, BoxTracksPlaceAndRemoveExactly) {
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 0.0f, 100.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    for (int x = 0; x < 5; ++x) ASSERT_GE(p->place(Part{ PartType::Cube, Int3{ x, 0, 0 }, 0, 0 }), 0);
    EXPECT_TRUE(p->cellMin() == Int3{ 0, 0, 0 });
    EXPECT_TRUE(p->cellMax() == Int3{ 4, 0, 0 });
    EXPECT_TRUE(p->remove(0)); // the min face goes: x's lower bound moves to 1, y/z still hold at 0
    EXPECT_TRUE(p->cellMin() == Int3{ 1, 0, 0 });
    EXPECT_TRUE(p->cellMax() == Int3{ 4, 0, 0 });
    for (int idx = 1; idx < 5; ++idx) EXPECT_TRUE(p->remove(idx)); // indices stay valid after remove
    EXPECT_TRUE(p->cellMin() == Int3{ 1, 1, 1 }); // empty again: the sentinel
    EXPECT_TRUE(p->cellMax() == Int3{ 0, 0, 0 });
    ASSERT_GE(p->place(Part{ PartType::Cube, Int3{ 2, 3, 0 }, 0, 0 }), 0); // growBox after the box went empty
    EXPECT_TRUE(p->cellMin() == Int3{ 2, 3, 0 });
    EXPECT_TRUE(p->cellMax() == Int3{ 2, 3, 0 });
}
```

Test: TEST(PlotBox, BoxTracksPlaceAndRemoveExactly) — the box is exact through place/remove/re-place sequences:
a bound-face removal shrinks it, emptying it returns the sentinel, re-placing regrows it.
test_cmd: $TESTS --gtest_filter=PlotBox.*:PlotBounds.*:PlotFor.*:PlotCull.*
must_fail_on_base: false — the box is exact on the base too (rebuildBox); this test is the regression guard for
the optimization and passes without the change by design.