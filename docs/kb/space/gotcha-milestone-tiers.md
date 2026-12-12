---
id: space.gotcha-milestone-tiers
title: Tier milestones are allowed only on tiers 3 to 8, and need a deliver, a build and a find
kind: gotcha
area: space
topics: [progression, tiers, milestones, plan13, data]
sources: [src/space/researchgate.cpp:ResearchGate_ValidateMilestones, src/space/researchgate.cpp:kFinds, resources/data/tiers.txt, "#1276", "#1279", "#1280", "#3770", "#3836"]
paths: [src/space/researchgate.cpp, resources/data/tiers.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-12 33c3f7b8 Space
status: reviewed
---
**Trap:** Plan 13 gives every space tier a milestone (tier 9 an outpost on a Belt asteroid, tier 10 a running
fusion reactor). `ResearchGate_ValidateMilestones` (researchgate.cpp, Progression's) reports a milestone on any tier
outside `kFirstMilestoneTier..kLastMilestoneTier` as an error: "tier N: a milestone (only tiers 3-8 have them; tiers
0-2 end on tasks)" (researchgate.cpp:262). Tiers 3 to 7 must have one; tier 8 may.

**And a milestone is three things:** at least one `deliver`, one `build` and one `find` line. `build` knows only
lab_node, throughput and rocket_on_pad; `find` only the ids in `kFinds` (`space.contract-progression-tiers`). None
of them means "a station in orbit" or "a base on Luna".

**What step 1 of #3770 added (PR #3836, merged 2026-12-12) and how little of it is live.** The bounds are unchanged:
`kFirstMilestoneTier = 3, kLastMilestoneTier = 8, kRequiredMilestoneTier = 7` (src/space/researchgate.h:56); only the
validation text moved to "tier N: a milestone (only tiers 3-8 have them; tiers 0-2 end on tasks)"
(researchgate.cpp:262). A tier can switch with an indented `gate | milestones` line under its header in tiers.txt
(default `gate | tasks`; refused at tier 0; researchgate.cpp:205). A switched tier takes any mix of lines: it opens on
N of them, N = `ResearchGate_MilestoneNeed` (2 for tiers up to 3, 3 up to 6, 4 above; researchgate.cpp:257), and the
deliver/build/find triangle is enforced only on tiers that have NOT switched (`ResearchGate_ValidateMilestones`,
researchgate.cpp). A milestone on a tier below 3 is an error unless that tier is switched. A milestone line gains an
optional 4th column, the track (TEC default, MAG, EXP, CIV), and an optional 5th reserved `latch|persistent` flag
(parsed, never read). The check kinds are deliver, build, find and the new `core` (the tier's core research done,
takes no argument; researchgate.cpp:187-189); `build` still accepts only lab_node, throughput and rocket_on_pad
(researchgate.cpp:274), and `find` ids are still the six in `kFinds` (researchgate.cpp:53).

**How it shows:** a tier 8 milestone with only a delivery, or any milestone on tier 9, fails data validation. The
switch itself ships dormant: the shipped tiers.txt is unchanged and every tier still gates on tasks. The user ruling
2026-12-11 (#3663, decisions.md "Tier gates: milestones from any track") is what holds it there - a tier switches only
when all four tracks are designed and playable for it.

**What to do:** with Progression, add a build or find id that reads a Space fact (a deployed station,
`visitedMoon`), and for tiers 9 and up raise `kLastMilestoneTier`. This is why tier 8 has no milestone (#1276).
