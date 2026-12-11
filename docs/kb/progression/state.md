---
id: progression.state
title: Where Progression stands on 2026-12-04
kind: state
area: progression
topics: [state, open, issues]
sources: ["#997", "#1763", "#1402", "#1735", "#1271", "#1427", "#1429", "#1001", "#1347", "#2390", "#2391", "#2422", "#2497", "#2508", "#2375", "#1694", "#996", tools/ci/known_failures.txt, src/engine/plots.h:PartType, resources/data/transmute.txt]
paths: [tools/ci/known_failures.txt]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b5be3c6c Progression
status: reviewed
---
Dated 2026-12-04, staging fa7f157d. From the issue tracker (each issue looked up on this date) and the code. An issue
labelled `fixed in open PR` is merged to staging and stays open until develop; several issues below are in staging
without that label, so read the code, not the label.

**In staging (umbrella issues open):** the ladder #1271 (tier rewrite 0-7, research gating from tier 3), research
#1030 (research system and tech tree), tiered machines #1427, multiblocks #1429 (large boiler #2260), thin belts
#1735, ore drills #2071, ruin caches #2072, gems as a byproduct #2211. Magic crafting: integer mana algebra #2388,
transmute.txt #2389, the transmutation circle part and its strain #2391, chambers #2392, mana mixer and infusion coil
#2393, siphon turns #1347 (`kSiphonSlotSeconds`, GUESS), jar measures #2390 (`jar_measures 8`, GUESS).

**Open work.**
- #1763 (formed structures in the far summary sim): a plot with a structure never enters summary.
- #1402 (alchemy: far plots' summary sim and distilleries draining by pipe).
- #997 (distant-factory summary simulation, production stats, 10k-machine benchmark): tracking.
- Magic steps with no part type in `PartType` (seen): #2394 and #2399 (environmental generators), #2395 (runic
  workbench), #2396 (essence-infused machines), #2397 (infusion altar), #2398 (sending runes), #2409 (wards; the
  smelting and stasis half is Progression's).
- Design or report work: #1694 (progression walkthrough: player minutes per milestone), #996 (ore chain split), #1695
  (large-scale item logistics beyond belts and chests), #1696 (power generation ladder).
- Old cell conveyors and thin belts both exist; the ruling (decisions.md, 2026-11-23) says old conveyors auto-convert.
  The conversion is not built as far as a check on 2026-12-08 showed (no code turns a conveyor cell into a belt), but the
  `beltsim.h` header comment "no code calls it yet (PR 3)" is stale: `factory.cpp` includes `beltsim.h` and `beltsync.h` and keeps
  `beltRuns` and `belts` per run (#1735 PRs 3 and 4). Item nets stay until the conversion is built.
- Bugs filed from the card review: #3001 (saved recipe index loaded unchecked), #3004 (rotary pump on an essence run
  not refused), #3005 (MbStart starts alternate rows without the alternate being chosen).
- Essence spills do not reach the fluid sim yet (comment in `src/space/alchemy.cpp:Alchemy_Update`).

**Known test problems (all open):** #2422 (factory/rotation fails in ~10% of runner runs), #2497
(factory/summary-ingame fails in ~10% of runner runs), #2508 (factory/large-boiler light and smoke checks under
runner load), #2375 (build/multiblock-lamps and build/multiblock-ghost fail in no-render runs), #2869
(--test-progression fails at the kiln step). See `progression.test-map-flags-and-flaky`.

**Provisional values (GUESS, the user confirms):** belt speed 6/64 (accepted, check in playtest), gem rates, siphon
slot 36 s, jar 8 measures, research units and times, every number in transmute.txt and alchemy.txt.

**The queue** is not in this card: `my_queue(area="progression")` (empty on 2026-12-04).
