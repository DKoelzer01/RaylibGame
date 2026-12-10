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
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
Fluids are held only in a bucket item with a state (no loose fluid items); lava touching water becomes a new Obsidian material replacing the lava cell only.
Where: a comment on #1469 (lava as a simulated fluid kind) dated 2026-11-29, relayed by the Water session; not in docs/notes/decisions.md (the fluid.h comment dates the bucket ruling 2026-11-30).
The ruling stands (owner, 2026-12-04): Basalt in `CrustLava` is a placeholder until an Obsidian terrain material exists (`obsidian` is only an item and an ore today); crude oil stays a raw item until Progression's refinery inputs are agreed with the coordinator. Do not "fix" either without that: `water.fluid-kinds`.
