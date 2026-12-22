# Research insight from activity (#3666): sources, stacking, build slices

Design plan, 2026-12-18, verified against staging 9a41a1ce.

## Built (2026-12-21)
The cap and entry point (`Research_Boost`, saved `boosted` lines), cache boosts through it, the insight pool drawing into queued nodes (`Research_AddInsight`, pool at most 10 units), and the kill and magic-study producers. Differs from slice 2: no per-day cap (the pool and per-node caps bound it), and a joined player's studies give nothing yet (the host counts them since #5327 but adds no insight for them). Left: a per-day cap, a Research-tab line, civ deeds.

## What existed before (verified)
- `ResearchState::insight` (src/space/research.h:46) is the pool: saved, merged with max on join (research.cpp:224). No code adds to it and none spends it; only tests write it. The #3666 claim is confirmed.
- Units reach nodes only from labs (`Research_AddUnits`, research.cpp:235; researchlabs.cpp:48) and ruin-cache boosts (cacherewards.cpp:13-23), which write `progress` directly with no cap.
- Kill XP rides the `gSkillEvent` -> `Skills_Event` bus (bus defined at terraintool.h:46). Magic study counts per type (`MagicPlayerState::studied`, magicsight.h:28). No civ-deed hook exists (townsfolk v0 #3818 is unbuilt).

Missing: producers (kills, magic study, civ deeds -> insight), a consumer (insight -> units) and the shared cap.

## Stacking rule (ruling 2026-12-11, decisions.md:1135)
One cap shared by all research boosts: activity insight, cache boosts (#2072) and civ artifacts and books (#3165, from #3152/#3153) together add at most 25% of a node's units (floor, GUESS). Labs and packs are the main path, exempt. A per-node boost ledger in ResearchState (saved), clamped, overflow dropped. Cache boosts route through it; their test changes with it.

## Build slices
1. **Cap and entry point**: `Research_BoostUnits(ResearchState&, const std::string& nodeId, int units)` with a saved per-node ledger, 25% clamp; route cacherewards.cpp through it. Unit test: all boosts share one per-node cap. Files: src/space/research.h, research.cpp, cacherewards.cpp.
2. **Producers**: kill events (gSkillEvent) and magic-study events add team insight, tier-scaled, per-day cap (GUESS). Unit test: a kill and a study add insight. Files: src/space/researchinsight.cpp (new), src/space/research.h.
3. **Consumer and civ**: spend insight on the queue head under the same cap; a Research-tab line; the civ-deeds hook lands with #3818/#3770.

Keeps "insight never a whole node" (progression-ladder.md:94) and the one-owning-track ruling (decisions.md:1133).
