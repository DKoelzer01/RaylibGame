---
id: water.gotcha-brick-snapshot-map-key
title: "Per-brick test snapshots must key by the map key, not walk position: Site::bricks rehashes mid-run"
kind: gotcha
area: water
topics: [fluids, tests, cpu-tick, snapshots]
sources: ["src/engine/fluid.cpp:Site::bricks", "src/engine/fluid.cpp:Key", "src/engine/fluid.cpp:Brick", "src/engine/fluid.cpp:Site::ensure", "src/engine/fluid.cpp:FlushEnsures", "src/engine/fluid.cpp:Fluid::Restore", "#4166"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kbb2-g4
status: draft
---
Companion to `water.gotcha-cpu-rig-pitfalls` (the rig pattern itself); the sorted-key precedent is `water.invariant-waterhash-sorted`.

- `Site::bricks` is `std::unordered_map<int64_t, std::unique_ptr<Brick>>`, keyed by the packed `Key(bi, bj, bk)` int64 (`((i + 1024) << 22) | ((j + 1024) << 11) | (k + 1024)`, bricks in +-1024). Ticking only ADDS bricks, through `Site::ensure` (the CPU tick queues its requests and `FlushEnsures` adds them in one fixed order); no brick is erased on its own - `Fluid::Reset` and `Fluid::Restore` drop whole sites. An insertion can rehash, so `bricks` iteration order can shift mid-run.
- A test that snapshots per-brick sums into a vector indexed by walk position k and re-walks `sp->bricks` later compares the wrong bricks, and reads past the end of the vector once new bricks exist (the #4166 rig test hit this).
- Fix: key the snapshot by the map's own key - `std::map<int64_t, long long> b0; for (const auto& kv : sp->bricks) b0[kv.first] = sum;` then `b0.find(kv.first)`; bricks created mid-run miss the find (count them as out-of-range).
- For printing coordinates use the Brick members `int bi = 0, bj = 0, bk = 0;`: (bi, bj) alone is NOT unique - bricks stacked in one column differ only in bk.
- Keep the raw `Site* sp = scene.get()` BEFORE `sites.push_back(std::move(scene))` (see `water.gotcha-cpu-rig-pitfalls`).
