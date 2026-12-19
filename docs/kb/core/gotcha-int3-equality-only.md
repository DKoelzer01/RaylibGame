---
id: core.gotcha-int3-equality-only
title: Int3 has operator== only - no EXPECT_NE, ordering or std::sort on it
kind: gotcha
area: core
topics: [tests, voxel]
sources: ["src/engine/voxel.h:Int3"]
paths: [src/engine/voxel.h]
confidence: code-verified
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
`struct Int3 { int x, y, z; }` (src/engine/voxel.h) defines `operator==` and nothing else: no `!=` of its own, no `<`.
GoogleTest's `EXPECT_NE`/`EXPECT_LT` and `std::sort`, `std::set` or `std::map` keyed on it do not compile. In a test or
spec use a flag loop (`found = true` when `p.origin == cell`), compare the three fields, or sort pairs with a comparator
that orders `.x`, `.y`, `.z`. Write this into a code_worker spec, or the job fails to build.

It also has no `operator[]`: copy an anchor cell with `o.anchor.x = a; o.anchor.y = b; o.anchor.z = c;`. `anchor[i]` or a
range-for over an Int3 does not compile, so save and network code that touches an Int3 field uses `.x/.y/.z`.
