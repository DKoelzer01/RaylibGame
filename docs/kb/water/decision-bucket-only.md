---
id: water.decision-bucket-only
title: Fluids are carried only in a bucket; lava meeting water becomes Obsidian
kind: decision
area: water
topics: [lava, bucket, inventory]
sources: ["#1469 user decisions 2026-11-29"]
paths: []
confidence: doc-derived
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck-water2
status: reviewed
---
Ruled: fluids are held only in a bucket item with a state (later also capsules or portable tanks; no loose fluid items); lava touching water becomes a new Obsidian terrain material replacing the lava cell only.
Where: a comment on #1469 (lava as a simulated fluid kind) dated 2026-11-29, relayed by the Water session (the fluid.h comment dates the bucket ruling 2026-11-30). docs/notes/decisions.md has only "lava + water -> obsidian" (underground plan, #1465), not the bucket ruling.
Not built yet: `CrustLava` places Basalt (no Obsidian `VoxelMaterial` exists) and crude oil is still scooped as a raw item. Both are held (Water session, 2026-12-04, unverified): Basalt is a placeholder until an Obsidian terrain material exists; crude oil stays a raw item until Progression's refinery inputs are agreed with the coordinator. Do not "fix" either before its condition is met: `water.fluid-kinds`.
