---
id: space.gotcha-milestone-tiers
title: "Tier milestones: which tiers may have one, what a tasks tier needs, and how a milestones gate differs"
kind: subsystem
area: space
topics: [progression, tiers, milestones, plan13, data]
sources: ["src/space/researchgate.cpp:ResearchGate_ValidateMilestones", "src/space/researchgate.cpp:ResearchGate_MilestoneMet", "src/space/researchgate.cpp:ResearchGate_MarkCiv", "src/space/researchgate.h:kFirstMilestoneTier", resources/data/tiers.txt, docs/notes/decisions.md, "#1276", "#3663", "#3770", "#3782"]
paths: [src/space/researchgate.cpp, src/space/researchgate.h, resources/data/tiers.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-3893
status: draft
---
**Bounds** (researchgate.h): `kFirstMilestoneTier = 3`, `kLastMilestoneTier = 8`, `kRequiredMilestoneTier = 7`. Tiers 3 to
7 must have a milestone; tier 8 (Luna) may, and the shipped tiers.txt gives it one (deliver anorthite, build
rocket_on_pad, find luna_sample). `ResearchGate_ValidateMilestones` rejects a milestone outside 3-8 unless the tier is
switched to a milestones gate, or it is below 3 and all its lines are CIV (tiers 1 and 2 are).

**A tasks tier inside 3-8** needs at least one `deliver`, one `build` and one `find` line. `build` knows lab_node,
`throughput <item> <per minute> <minutes>` and rocket_on_pad; `find` only the ids in `kFinds` (coal_seam, crystal_sample,
vent_sample, seafloor_survey, moon_survey, sounding_rocket, luna_sample). A `find` line is handed in by taking the item
`<find id>_sample` (the id itself when it already ends in `_sample`), or a `ruin_schematic` as a stand-in
(`ResearchGate_HandIn`). Lines may also be `core` (no argument) or a civ
kind: settlers-housed, room-role, settlers-fed, needs-met, settlers-working, caravan-trades, mill-fed, harvest. Its gate
is every one of its tasks plus the milestone: every core research node and every non-CIV line. A `core` line is never marked into
`milestoneDone`, so a non-CIV `core` line in a tasks tier keeps it shut; it counts only in a milestones gate. No kind or find id means "a station in orbit".

**Milestones gate (#3770):** a `gate | milestones` line under a tier (default `gate | tasks`) makes the tier open on
`ResearchGate_MilestoneNeed(tier)` of its lines in any mix (2 up to tier 3, 3 up to tier 6, 4 above); tasks do not gate.
Tier 0 is refused. The shipped tiers.txt has no such line.

**Marking:** `ResearchGate_HandIn`, `CheckThroughput`, `ResearchGate_MarkBuild` and `ResearchGate_MarkFind` work on tiers
3-8 and on switched tiers; `ResearchGate_MarkCiv` marks tiers 1-8. A `persistent` line (5th column) does not latch into
`ResearchState::milestoneDone`; other marked lines latch once.

**Adding a check kind** needs no save-format or protocol change: the latch is (tier, line index), saved through
`gMilestoneSaveFields`, and the client gets line text. It needs a parser case (`ResearchGate_LoadMilestonesText`),
validation (`ResearchGate_ValidateMilestones`), a label (`ResearchGate_LineLabel`) and a caller that marks it.

**Ruling:** docs/notes/decisions.md "Tier gates: milestones from any track" (2026-12-11, #3663).

**What to do:** for tiers 9 and up, raise `kLastMilestoneTier` or switch the tier's gate; a new Space fact needs a find or
build id (with Progression).
