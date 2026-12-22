---
id: space.gotcha-milestone-tiers
title: Tier milestones are allowed only on tiers 3 to 8, and need a deliver, a build and a find
kind: gotcha
area: space
topics: [progression, tiers, milestones, plan13, data]
sources: [src/space/researchgate.cpp:ResearchGate_ValidateMilestones, src/space/researchgate.cpp:Mark, src/space/researchgate.h:kFirstMilestoneTier, resources/data/tiers.txt, docs/notes/decisions.md, "#1276", "#3663", "#3770"]
paths: [src/space/researchgate.cpp, src/space/researchgate.h, resources/data/tiers.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 p2-3893-batch2
status: reviewed
---
**Trap:** Plan 13 gives every space tier a milestone (tier 9 an outpost on a Belt asteroid, tier 10 a running
fusion reactor). The bounds are in researchgate.h:56: `kFirstMilestoneTier = 3, kLastMilestoneTier = 8,
kRequiredMilestoneTier = 7`. Tiers 3 to 7 must have one; tier 8 (Luna) may. `ResearchGate_ValidateMilestones`
(researchgate.cpp:259) reports a milestone on a tier above 8, or below 3 on a tier that still gates on tasks, as an
error (:262): "a milestone (only tiers 3-8 have them; tiers 0-2 end on tasks)".

**And on a tier that still gates on tasks a milestone is three things:** at least one `deliver`, one `build` and one
`find` line (:277-281, "the milestone has no delivery / no working build / no find"). `build` knows only lab_node,
`throughput <item> <per minute> <minutes>` and rocket_on_pad (:273-274); `find` only the ids in `kFinds` (:53:
coal_seam, crystal_sample, vent_sample, seafloor_survey, moon_survey, sounding_rocket). None of them means "a station
in orbit" or "a base on Luna".

**The gate switch (#3770):** a `gate | milestones` line indented under a tier (:205-211, default `gate | tasks`) puts
that tier in `milestoneGateTiers`, committed only when the whole file parses (:217); tier 0 is refused. On a switched
tier the gate is `ResearchGate_MilestoneMet` alone (:234) -- its tasks do not gate (:237) -- and the tier opens on
`ResearchGate_MilestoneNeed(tier)` (:257) of its lines in any mix: 2 at tier 3 and below, 3 at tier 6 and below, 4
above. `core` (:187-189) is a line kind that takes no argument and counts passively from `ResearchGate_CoreDone`
(:286-289), so it needs no marking hook. The shipped resources/data/tiers.txt has no `gate | milestones` line on
staging, so every tier there still gates on tasks.

**The latch flag is read:** `MilestoneLine::persistent` (researchgate.h:64) is parsed from the 5th column
(:175-178) and read in `Mark` (:312-317): a persistent line returns early and does not latch into
`ResearchState::milestoneDone` on the first pass, while every other line latches once and toasts. All three checks
accept a switched tier wherever it is (#3770), each testing `ResearchGate_TierGatesOnMilestones(tier)`
(researchgate.cpp:255, declared researchgate.h:73) first:
`ResearchGate_HandIn` (:334), the file-local `CheckThroughput` (:378) and `ResearchGate_MarkBuild`
(:359). Without the switch the fallback ranges differ: HandIn and CheckThroughput accept
`kFirstMilestoneTier..kLastMilestoneTier`, MarkBuild only `kFirstMilestoneTier..kRequiredMilestoneTier`
(constants researchgate.h:56). Test: TEST(ResearchGate, SwitchedTierOutsideTheOldBoundsMarksItsBuildLine)
(researchgate.cpp:797).

**Ruling:** docs/notes/decisions.md, 2026-12-11, "#3663 Tier gates: milestones from any track": N by phase (2 in
phase I, 3 in phase II, 4 in phases III-V), which is what `ResearchGate_MilestoneNeed` returns, and persistent
milestones latching after 30 minutes of real play in phase II -- that 30-minute rule is the decision, not code on
staging today.

**How it shows:** a tier 8 milestone with only a delivery, or any milestone on tier 9, fails data validation.

**What to do:** with Progression, add a build or find id that reads a Space fact (a deployed station, `visitedMoon`),
and for tiers 9 and up raise `kLastMilestoneTier`. This is why tier 8 has no milestone (#1276).
