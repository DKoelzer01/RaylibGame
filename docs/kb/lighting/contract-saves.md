---
id: lighting.contract-saves
title: Contract: what Lighting's systems put in a save
kind: contract
area: lighting
areas: [lighting, core]
topics: [saves, items, creatures, combat]
sources: [src/space/animals.h:Animals_Save, src/space/combat.h:Combat_Save, src/engine/itemdata.h, src/engine/composed.h:Composed_ConvertInventory, src/engine/lightgrid.h, "CLAUDE.md Git and PRs"]
paths: [src/space/animals.cpp, src/space/combat.cpp, src/engine/itemdata.cpp, src/engine/composed.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
The save format and its loader belong to the core/UI side; these are the lines Lighting's systems write and must keep readable.

**Saved**
- **Item data:** each slot's record travels with the slot (`key=value;...`), sanitized so it cannot break the line (`lighting.item-data`).
- **Old tools:** `Composed_ConvertInventory` turns pre-composed tool ids and their wear into composed items on load (`Composed.ConvertInventoryMovesOldToolsAndTheirWear`; scenario `tools/composed-convert`).
- **Animals:** `Animals_Save` / `Animals_LoadLine`: lines `animal`, `animal_id`, `animal_home`, `animal_tiles`. Ordinary cave creatures are skipped (the spawn rules bring them back); nests (`creature_nest`) are kept; shades are skipped. Tamed, named and boss creatures do not exist in code yet.
- **Combat:** graves and dropped piles with ids and owners, `Combat_Save` / `Combat_LoadLine` (`Combat.DroppedPilesKeepIdsAndOwnersOverASave`, `Combat.GraveLoadKeepsOffHandAndOwnLines`).
- **Tool wear** for plain tools (`ToolWearState`, per player; its save lines were not looked up: unverified). Composed copies carry wear in their record (`w`).

**Not saved (rebuilt)**
- The light grid: rebuilt from its sources after a load.
- Projectiles in flight: projectiles.cpp has no save or load function.
- Particles, spell and ward effects, local lights (not re-checked by this pass: unverified).
- Shader program cache and terrain mesh caches are local files, not part of a save.

**Project rules**
- Save-breaking changes are allowed but must be noted in the PR. Versioned save migration is planned, not built.
- A save-format change is a manual edit (not a code_worker job) and needs the owning session told.
- New part types append at the end: saves store part type numbers.

**In a spec:** a new persistent field needs its save line, its load path, a default for old saves, and a unit test that round-trips it.

Water's save contract: `water.contract-saves`.

Animals also write `animal_elite <id>` after `animal_home`, only for an elite (id 1..`Elites_Count()`, row order of `elites.txt`, never changed). `Animals_LoadLine` ignores an id above the table (elite stays 0); old saves and older builds have no line. Saved, not re-derived, because a load reseeds `Animal::rng`. Details: `lighting.elite-creatures`.
