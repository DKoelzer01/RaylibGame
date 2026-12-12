---
id: space.gotcha-milestone-tiers
title: Tier milestones are allowed only on tiers 3 to 8, and need a deliver, a build and a find
kind: gotcha
area: space
topics: [progression, tiers, milestones, plan13, data]
sources: [src/space/researchgate.cpp:ResearchGate_ValidateMilestones, src/space/researchgate.cpp:kFinds, resources/data/tiers.txt, "#1276", "#1279", "#1280"]
paths: [src/space/researchgate.cpp, resources/data/tiers.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 1223afdc Space
status: reviewed
---
**Trap:** Plan 13 gives every space tier a milestone (tier 9 an outpost on a Belt asteroid, tier 10 a running
fusion reactor). `ResearchGate_ValidateMilestones` (researchgate.cpp, Progression's) reports a milestone on any tier
outside `kFirstMilestoneTier..kLastMilestoneTier` as an error: "only tiers 3-8 have them". Tiers 3 to 7 must have
one; tier 8 may.

**And a milestone is three things:** at least one `deliver`, one `build` and one `find` line. `build` knows only
lab_node, throughput and rocket_on_pad; `find` only the ids in `kFinds` (`space.contract-progression-tiers`). None
of them means "a station in orbit" or "a base on Luna".

**How it shows:** a tier 8 milestone with only a delivery, or any milestone on tier 9, fails data validation.

**What to do:** with Progression, add a build or find id that reads a Space fact (a deployed station,
`visitedMoon`), and for tiers 9 and up raise `kLastMilestoneTier`. This is why tier 8 has no milestone (#1276).
