# Tubes: build steps (issue #1695)

Plan 2026-12-11, staging. Sources: #1695 (accepted 2026-11-23, comment 2; ruling docs/notes/decisions.md:264-265), docs/project/design/machines-and-logistics.md:115-120; #1695 comment 3 (2026-12-11): tube work moves forward, sending runes (#2398) wait.

Each step: at most 3 chunks, one PR, in order. Step 1 is first.

## The accepted design (summary)
- Belt speed tiers T2-T4 (today only `belt basic | speed 6`, resources/data/conduits.txt:9).
- Item tubes at LV on the conduit sub-grid: sizes 2-4, packets, shortest path, round-robin ties, filters, overflow waits at the source.
- Storage network at MV: controller, drives (no type limits), interfaces, terminal; machines pull/push. Guess: 64k (MV) / 1M (HV) items, 8 EU/t per drive.
- Autocrafting at HV: patterns, crafting processors, "Craft missing" via the planner, hand steps listed.
- Wireless and cross-plot storage: later, at EV.

## Ground rules for every step
- Tubes are conduit runs: append `Tube` to ConduitKind after Belt (src/engine/conduit.h:35). No new PartType.
- Runs save by kind NAME (conduit.cpp:480-489): "tube" is save-additive; kSaveVersion stays 14.
- Sim is integer-only, deterministic, fixed order; factory 20 Hz.
- kNetProtocol bump + tools/ci/protocol_reservations.txt reservation (next free >= 105) is a manual edit, never a code_worker job. Free NetMsg ids 67-71 (GearBench=66, Count=67, Count <= 72 static_assert, src/engine/netproto.h).
- New part types append before Count in PartType (src/engine/plots.h); kPartSaveNames must match; v13 palette frozen (src/engine/plots.cpp:115-125).

## Step 1 - Tube conduit kind (FIRST TO BUILD)
One chunk, ~100 lines, no dependencies. Files: src/engine/conduit.h, src/engine/conduit.cpp.
- Append `Tube` to ConduitKind (conduit.h:35).
- kKindNames (conduit.cpp:86): append "tube".
- ParseKind (conduit.cpp:506): loop bound 3 -> 4; error "kind must be cable, pipe, belt or tube".
- PortKindFits: Tube fits ItemIn/ItemOut like Belt.
Tests (must fail on base): TEST(Conduit, ParseTubeKind), TEST(Conduit, SaveLoadTubeRunRoundTrip) - "tube" parses and a "tube" run line round-trips; unknown kinds still rejected.
Save: additive kind name only. Protocol: none. Part-order: not needed.

## Step 2 - Tube item, material, single-player placement
Up to 3 chunks. Depends on step 1.
- New `tube` item (resources/data/items.txt; only vacuum_tube exists) + LV recipe (resources/data/recipes.txt).
- conduits.txt: `tube basic | item tube | units 8 | speed 4` (1/64 cell/tick; question 2).
- Single-player tool path shared with belts; host place handler src/space/hostserver.cpp:2281-2314 refuses non-Belt kinds (NetPartOp BeltAdd) - MP placement is step 4.
Tests: data-parse unit tests, Conduit_CheckPlace on tube runs.
Save: run lines cover placement, additive. Protocol: none.

## Step 3 - Tube sim: packets, routing, filters
Up to 3 chunks. Depends on step 2. No protocol impact.
- New src/engine/tubesim.h/.cpp modelled on beltsim.h: packets (item + destination), shortest path, round-robin ties, filters, overflow waits at source; integer-only, deterministic, FNV-1a checksum.
- src/engine/factory.cpp: BuildTubes beside BuildBelts (:1106, called :1353); StepTubes after StepBelts in TickPlot (:2159); StateHash mixes the tube checksum (:3026).
- Save: packet contents as new `t <plot> <run id> ...` lines in Factory::Save (additive, like `b` lines, 64 per line).
Tests: tubesim unit tests (insert, step, checksum, determinism) plus one Factory scenario; must fail on base.

## Step 4 - Tube net sync and multi-player placement
Up to 3 chunks. Depends on steps 2-3. Protocol impact: YES.
- NetMsg ids 67-69 TubeSnapshot/TubeSteps/TubeResync (like Belt 51/52/53); client replay like BeltReplica (kPlayout 4 behind); per-plot checksum + resync.
- kNetProtocol bump + ledger reservation (>= 105), manual edit, BEFORE the code chunks.
- Host handler: placement sync; recommend NetPartOp TubeAdd/TubeRemove (question 3).
Tests: client replica matches the plot every step, modelled on Factory.AClientsBeltReplicaMatchesThePlotEveryStep.

## Step 5 - Storage network (MV)
Up to 3 chunks. Depends on step 3; may land alongside step 4.
- Append part types before Count: storage controller, drive, interface, terminal (plots.h + kPartSaveNames). Part-order append: YES.
- Drives: no type limits; 64k (MV) / 1M (HV) items; 8 EU/t per drive.
- Machines pull/push via interfaces; terminal shows contents.
- Save: no version bump (v14 saves parts by name); new line type for drive contents.
Tests: unit (capacity, no type limits, EU draw) plus one scenario.

## Step 6 - Autocrafting (HV)
Up to 3 chunks. Depends on step 5.
- Crafting patterns and processors, "Craft missing" via the planner, hand steps listed.
Tests: planner unit tests plus one scenario.

## Step 7 - Wireless and cross-plot storage (EV, later)
Deferred by the design; not specced yet.

## Belt tiers T2-T4
Data-only (resources/data/conduits.txt); lands any time after step 1. Speeds 8/10/12 recommended (question 6).

## Open questions
1. `tube` item/recipe: none exists (only vacuum_tube). Recommend `tube` at LV, `tube 2 = steel_plate 2, glass 1`; pin in step 2 spec.
2. Tube speed unpinned. Recommend 4 (1/64 cell/tick) - packets amortise it; belts stay the throughput path.
3. MP placement sync: new NetMsg ids or NetPartOp extension? Recommend NetPartOp (TubeAdd/TubeRemove) in step 4; check ui-ux.recipe-add-a-netmsg if payload-only needs the kNetProtocol bump.
4. Storage capacity/EU (64k / 1M / 8 EU-t) are guesses. Recommend keeping, pinning in step 5.
5. "No type limits" scope. Recommend one item type per drive, unlimited drives.
6. Belt tier speeds unpinned. Recommend 8/10/12.
