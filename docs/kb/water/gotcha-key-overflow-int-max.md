---
id: water.gotcha-key-overflow-int-max
title: Key() and brick indices overflow signed int near INT_MAX (UBSan, unfixed)
kind: gotcha
area: water
topics: [fluids, saves, fuzzing]
sources: [src/engine/fluid.cpp:Key, src/engine/fluid.cpp:Fluid::Load, src/engine/fluid.cpp:Site::ensure, "#3549", "#3526"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1705
status: draft
---
UBSan reported signed overflow in Key() during parser fuzzing (#3526, FuzzSaves.FluidLoad, seed 35266); #3549 lists it with no fix planned. Key(i, j, k) packs brick coordinates as (int64_t)(i + 1024) << 22 | (int64_t)(j + 1024) << 11 | (int64_t)(k + 1024) (src/engine/fluid.cpp:Key): each + 1024 addition runs in int before the int64_t cast, so a coordinate near INT_MAX overflows there, not in the shift. Saves reach it: Fluid::Load reads each bricks line's bi, bj, bk with %d and calls Site::ensure, whose Site::find call keys with Key before Site::inRange rejects the index. A fix range-checks parsed coordinates before Key(); the save format stays. Not the 11-bit field collision of water.gotcha-cell-key-overflow (range +-1024; this is signed overflow near INT_MAX). Verified by code reading only; no UBSan run reproduced it.
