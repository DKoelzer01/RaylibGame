# Tree Planting

Issue #4325. Design note, no code yet.

## 1. Goal and rulings

- Ruling of 2026-12-14 (#3671): saplings come from trees, planting happens on soil,
  trees grow over time. Two routes out of it: a tech route (a tree farm machine, a
  Factory concern) and a magic route (growth acceleration, a Magic concern).
- Multiplayer must be as seamless as single player (#3907, decisions.md:1398).
- Save-breaking changes are allowed, so a new world-save section is acceptable.

## 2. What exists today

Citations checked against staging at the time of writing; re-verify line numbers before building.

- `trees.h:10-15` — tiles are built from the seed alone; edits only hide or re-seat
  plants, they never create one (#3256).
- `trees.h:70-71` — species mix: dominant species 60%, two others at 20% each.
- `trees.h:106-107` — regrowth: `kRegrowDelay` 600 s, `kRegrowTime` 1200 s.
- `trees.h:119-122` — `chopSize`: medium oak about 14 hits for 5 logs, giant about 55
  hits for 26 logs.
- `terraintool.cpp:924-980` — `TerrainTool_PlantDrops`, drops include
  logs = clamp(3*chopSize, 1, 48).
- `farming.cpp:140-229` — crop growth: daylight only, x2 within 4 m of water,
  x1.5 in rain.
- `farming.h:40` — `gFarmRequest`, the request hook the planting flow can mirror.
- `hostserver.cpp:1027-1121` — the server owns plants, removals are sent as diffs;
  `SendAllPlants` at join (`hostserver.cpp:2104`), `StepPlants` per tick
  (`hostserver.cpp:3632`).
- `netclient.cpp:469` — `NetMsg::Plants`; `netclient.cpp:165` — the sync-held list.
- `world.cpp:3120-3144` — save section "plants", version 6, removals stored as
  id + time.
- `decisions.md:250` — crops and saplings need light; sky light counts (#1739).
- `decisions.md:980-983` — T2 circle rituals (#1259); T6 wards include a growth ward
  (#2409).
- `decisions.md:992-1008` — glyphs (#3793), with a taboo on glyphs on living things.
- `progression_test.cpp:375`, `progression_test.cpp:447-450` — the T2 walkthrough
  chops about 340 logs and burns 198 of them.
- There is no sapling item in `resources/data/items.txt`, and `gather.txt` has no
  sapling entries. Nothing drops, carries or plants one today.
## 3. Design: sapling, planting, growth

- A generic "sapling" item: a new row in `resources/data/items.txt` in the format of
  the seed rows at `items.txt:173-177` (id, name, stack size, colour, description).
  One sapling item for all species; the species is rolled at planting, not carried.
- Species at planting is rolled from the local dominant species mix
  (`trees.h:70-71`): 60% the dominant species, 20% each of the two others.
- Felling a wild tree drops 1 sapling: extend `TerrainTool_PlantDrops`
  (`terraintool.cpp:924-980`), which already carries the log drop formula.
- Planting: the use key on soil (grass or dirt). Farmland is not required, this is a
  tree, not a crop.
- Light: sky light must reach the planting spot, the same rule crops and saplings
  already have (`decisions.md:250`, #1739).
- Spacing: no other plant within 3 m of the planting spot. GUESS (tunable).
- Growth mirrors crops (`farming.cpp:140-229`): daylight only, x2 rate within 4 m of
  water, x1.5 in rain. Ripe after 3600 daylight seconds. GUESS (tunable; compare
  `kRegrowTime` 1200 s and the 1200 s regrowth window at `trees.h:106-107`).
- Harvest with the harvest key. Logs by class: small 3, medium 5, large 12,
  extra-large 26. GUESS (tunable, matched to the felling yields at
  `trees.h:119-122`). The tree also returns 1-2 saplings (GUESS) and the spot becomes
  a new sapling, so a plantation is a loop and not a one-off.
- Chopping an unripe planted tree returns its sapling and no logs: no incentive to
  farm by cutting young trees.

## 4. Wood balance

- A 4x4 plantation at 3 m spacing, all large class: 16 trees x 12 logs = 192 logs per
  cycle. GUESS. That is about the 200 logs the T2 session burns
  (`progression_test.cpp:375`, `progression_test.cpp:447-450`), so one plantation is
  roughly one session's worth of wood.
- A water channel next to the rows applies the crop x2 water bonus
  (`farming.cpp:140-229`), cutting the 3600 daylight-second ripening time to about
  1800 s. GUESS (depends on the daylight fraction of a cycle).
- These numbers must be tuned against the walkthrough bench, not shipped as final.
  Every figure in this section is GUESS.

## 5. Tech route questions for coordinator-10 (Factory)

Machine internals are not decided here. Questions:

- Which machine and part harvests, and which replants? The formats to fit:
  `machines.txt` (part, volts, power, EU per tick, fuels, water, ports) and
  `machine_recipes.txt` (part, output, input, seconds, count).
- Power source: the T2 water wheel, or something better?
- Should a tree farm also drop saplings at a fixed rate, or must the player hand-feed
  saplings like seeds?
## 6. Magic route questions for coordinator-12 (Magic)

Spell internals are not decided here. Questions:

- Should growth acceleration be a T2 circle ritual (#1259, `decisions.md:980-983`) or
  an extension of the T6 growth ward (#2409)?
- How does it interact with the taboo on glyphs on living things (#3793,
  `decisions.md:992-1008`)? Trees are living things, so a direct growth glyph on a
  sapling may be barred; the spell would have to act on the ground or the weather
  around the sapling instead.
- Should it also drop extra saplings, or only speed the ripening timer?

## 7. Multiplayer and save

- The server keeps ownership of plants, as it does today: the `gFarmRequest` pattern
  (`farming.h:40`), removals as diffs in `NetMsg::Plants`
  (`hostserver.cpp:1027-1121`, `netclient.cpp:469`).
- Planted trees are NOT derivable from the seed. `trees.h:10-15` builds tiles from the
  seed alone and edits never create a plant (#3256), so a planted tree needs its own
  per-tree overlay record: plant id, species variant, planted-at world time.
- The overlay lives in a new world-save section, merged at tile rebuild. Save-breaking
  changes are allowed for this issue.
- Clients need a new or extended plant message, sent in full at join and diffed per
  tick like `Plants` (`hostserver.cpp:2104`, `hostserver.cpp:3632`), and held for
  sync like FarmFields (`netclient.cpp:165`).

## 8. Slices and escalation

- S1 sapling item + felling drop (ours): `resources/data/items.txt` row, extend
  `TerrainTool_PlantDrops`; unit test on the drop.
- S2 planting + growth + harvest core (ours): new save section for the overlay; unit
  tests named Trees.PlantSaplingOnSoil and Trees.GrowthRipensAfterDaylightSeconds.
- S3 overlay storage + net message (coordinator-7/8, Worldgen or Terrain).
- S4 multiplayer sync of the overlay (coordinator-10).
- S5 tech route machine (coordinator-10).
- S6 magic route (coordinator-12).

Escalation, a blocking question for coordinator-7 and coordinator-8: TreeSystem
cannot support per-tree growth state today, because tiles are built from the seed
alone and edits never create plants (#3256, `trees.h:10-15`). Either a planted-overlay
merged at tile rebuild, or a worldgen/terrain format change, is required before S2 can
ship.
