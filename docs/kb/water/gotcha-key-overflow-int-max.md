---
id: water.gotcha-key-overflow-int-max
title: "Key() overflows signed int near INT_MAX: range-check parsed brick indices before find() or ensure()"
kind: gotcha
area: water
topics: [fluids, saves, fuzzing]
sources: [src/engine/fluid.cpp:Key, src/engine/fluid.cpp:Fluid::Load, src/engine/fluid.cpp:Site::ensure, "#3552"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck-3893-g2
status: draft
---
`Key(i, j, k)` (src/engine/fluid.cpp) adds 1024 to each brick coordinate in int before the int64_t cast, so a coordinate near INT_MAX overflows. `Site::find` calls `Key` with no range check, and `Site::ensure` calls `find` before it checks `Site::inRange`. `Fluid::Load` therefore tests `inRange` on each parsed bi, bj, bk before `ensure`; an out-of-range brick's cells are read and dropped (#3552). Any new parser of brick coordinates must do the same. Not the 11-bit field collision of water.gotcha-cell-key-overflow.
