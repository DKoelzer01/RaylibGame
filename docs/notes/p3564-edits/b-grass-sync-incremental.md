# Chunk B (#3564 step 3a): incremental grass sync — apply changedCells in O(changed)

One behaviour: SyncGrassBlockers (world.cpp:596-628) folds each changedCell into the plot's persistent state in O(1) instead of rebuilding whole sets per edit (861 ms per edit at 1M parts, mega); snapshots share immutable bases, so a held one keeps its meaning; a body with plots but no foliage drains changedCells. Requires chunk A (GrassCellSet, GrassPlotState, the new Planetoid::grassStates member). world.cpp is the only file.

## Constant and helper
Add the new constant above the `// #830:` comment at line 594, verbatim:
```cpp
constexpr int kGrassCompact = 4096; // (#3564) delta entries at which SyncGrassBlockers compacts a plot's state
```
Then add the new helper `static void GrassBuildBase(const Plot& pl, GrassPlotState& st)` below it — the one O(plot) walk (first edit after a load, then after each compaction): read lines 602-616 and give `st.cells`, `st.solid`, `st.full` that loop's membership (cells = every occupied cell; solid = cells whose part satisfies PartBlocksSky; full = the solid ones with shape.full), clear each `delta`, reset the live-insert counts, and set `st.radius = std::max(st.radius, r)`, r = the max over cells of line 613's radius formula.

## SyncGrassBlockers
Keep lines 594-600 and 618-628 verbatim. Replace lines 601-617 (the old snapshot build through `Grass_SetBlockers(...);`) with, verbatim:
```cpp
    // (#3564) apply: O(changed) per edit, not O(plot)
    for (const auto& pl : p.plots->plots) {
        if (pl->changedCells.empty()) continue;
        GrassPlotState& st = p.grassStates[pl->id];
        if (!st.cells.base && !st.solid.base && !st.full.base) GrassBuildBase(pl, st); // first edit after a load
        for (const Int3 c : pl->changedCells) {
            const auto it = pl->cells.find(c); // the CURRENT cells map and parts: O(1)
            const bool present = it != pl->cells.end();
            const bool blk = present && PartBlocksSky(pl->parts[it->second.part]);
            st.cells.set(c, present); st.solid.set(c, blk); st.full.set(c, blk && it->second.shape.full);
            if (present) st.radius = std::max(st.radius, sqrtf((float)(c.x * c.x + c.y * c.y + c.z * c.z)) * kCellSize + kCellSize);
            if (st.cells.delta.size() >= kGrassCompact) { st.cells.compact(); st.solid.compact(); st.full.compact(); }
        }
    }
    // (#3564) publish: shared immutable bases, copied deltas
    auto snap = std::make_shared<GrassBlockers>();
    for (const auto& pl : p.plots->plots) {
        if (pl->cells.empty()) continue; // as the old loop did (line 603)
        auto it = p.grassStates.find(pl->id);
        if (it == p.grassStates.end()) { GrassPlotState st; GrassBuildBase(pl, st); it = p.grassStates.emplace(pl->id, std::move(st)).first; }
        GrassBlockPlot g;
        g.origin = pl->origin; g.east = pl->east; g.up = pl->up; g.north = pl->north;
        g.cells = it->second.cells; g.solid = it->second.solid; g.full = it->second.full;
        g.radius = it->second.radius; // grow-only bound
        snap->push_back(std::move(g));
    }
    Grass_SetBlockers(static_cast<const DensityField*>(p.field.get()), snap);
```

## draw()
Replace line 677 with:
```cpp
    if (plots && field && profile && profile->foliage) SyncGrassBlockers(*this); // (#830) grass only grows on worlds with foliage (#1274)
    else if (plots) for (auto& pl : plots->plots) pl->changedCells.clear(); // (#3564) a body without foliage never syncs: drain the edits instead of piling them up
```

## Tests — add after line 3674 (the last test's closing brace), before `#endif` (line 3675), verbatim:
```cpp
// (#3564) The incremental snapshot equals the from-scratch one after edits, and a snapshot a worker holds
// keeps its meaning after later edits and a second publish.
TEST(GrassSync, IncrementalEqualsFromScratchAndHeldStaysUnchanged) {
    auto b = MakeBody({ 0.0, 0.0, 0.0 }, { 0.0f, 0.0f, 0.0f });
    b->plots = std::make_unique<PlotSet>();
    auto pl = b->plots->createAt(1, Vector3{ 0.0f, 60000.0f, 0.0f });
    ASSERT_NE(pl, nullptr);
    ASSERT_GE(pl->place(Part{ PartType::Cube, Int3{ 0, 0, 0 }, 0, 0 }), 0);
    SyncGrassBlockers(*b);
    const auto snap0 = Grass_BlockersOf(static_cast<const DensityField*>(b->field.get())); // held across the edits
    const int glass = pl->place(Part{ PartType::Cube, Int3{ 1, 0, 0 }, 0, 3 }); // removed below
    ASSERT_GE(glass, 0);
    ASSERT_GE(pl->place(Part{ PartType::Cube, Int3{ 2, 0, 0 }, 0, 0 }), 0);
    ASSERT_TRUE(pl->remove(glass));
    SyncGrassBlockers(*b);
    EXPECT_TRUE(snap0->at(0).cells.count(Int3{ 0, 0, 0 })); // the held snapshot still says the cell is there
    EXPECT_TRUE(snap0->at(0).solid.count(Int3{ 0, 0, 0 }));
    const auto snap = Grass_BlockersOf(static_cast<const DensityField*>(b->field.get()));
    GrassBlockers want; GrassBlockPlot g; // the from-scratch walk
    for (const auto& kv : pl->cells) { g.cells.insert(kv.first);
        if (PartBlocksSky(pl->parts[kv.second.part])) { g.solid.insert(kv.first); if (kv.second.shape.full) g.full.insert(kv.first); } }
    want.push_back(std::move(g));
    ASSERT_EQ(snap->size(), want.size());
    for (int x = -1; x <= 3; ++x) { const Int3 c{ x, 0, 0 };
        EXPECT_EQ(snap->at(0).cells.count(c), want.at(0).cells.count(c));
        EXPECT_EQ(snap->at(0).solid.count(c), want.at(0).solid.count(c));
        EXPECT_EQ(snap->at(0).full.count(c), want.at(0).full.count(c)); }
}
```

Both behaviours the base already has (the old rebuild is correct, only O(plot)), so the test passes on the base by design: must_fail_on_base: false — it guards the optimization; the perf target is measured by the reviewer's scenario run.
test_cmd: $TESTS --gtest_filter=GrassSync.*