---
id: water.gotcha-brick-snapshot-map-key
title: "Per-brick test snapshots must key by the map key, not walk position: Site::bricks rehashes mid-run"
kind: gotcha
area: water
topics: [fluids, tests, cpu-tick, snapshots]
sources: ["src/engine/fluid.cpp:293", "src/engine/fluid.cpp:155", "src/engine/fluid.cpp:165", "src/engine/fluid.cpp:Site::ensure", "src/engine/fluid.cpp:FlushEnsures", "#4166", "job 20261217-112922664-345f"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1712
status: draft
---
Companion to `water.gotcha-cpu-rig-pitfalls` (the rig pattern itself); the sorted-key precedent is `water.invariant-waterhash-sorted`.

- `Site::bricks` is `std::unordered_map<int64_t, std::unique_ptr<Brick>>` (fluid.cpp:293), keyed by the packed `Key(bi, bj, bk)` int64 (fluid.cpp:155: `((i + 1024) << 22) | ((j + 1024) << 11) | (k + 1024)`, bricks in +-1024). Bricks are only ADDED during a run: `Site::ensure` (fluid.cpp:322) is the only writer (`bricks[Key(bi, bj, bk)] = std::move(nb)`, fluid.cpp:328), queued and flushed in one fixed order by `FlushEnsures` at the end of each tick (fluid.cpp:3557), and never erased individually - only `Fluid::Reset` drops them (`sites.clear()`, fluid.cpp:4055). Every insertion can rehash, so `bricks` iteration order shifts mid-run.
- A test that snapshots per-brick sums into a vector indexed by walk position k and re-walks `sp->bricks` later reads `b0[k]` past the end once new bricks exist: the #4166 rig test printed garbage deltas like -9205357640488126946 (undefined reads), while its total-based printfs stayed reliable.
- Fix: key the snapshot by the map's own key - `std::map<int64_t, long long> b0; for (const auto& kv : sp->bricks) b0[kv.first] = sum;` then `b0.find(kv.first)`; bricks created mid-run miss the find (count them as out-of-range).
- For printing coordinates use the Brick members `int bi = 0, bj = 0, bk = 0;` (fluid.cpp:165): (bi, bj) alone is NOT unique - 16 z-layers share one column.
- Keep the raw `Site* sp = scene.get()` BEFORE `sites.push_back(std::move(scene))` (see `water.gotcha-cpu-rig-pitfalls`).
