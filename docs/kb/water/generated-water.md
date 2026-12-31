---
id: water.generated-water
title: How the sea, rivers, lakes and ponds get their water
kind: subsystem
area: water
topics: [rivers, lakes, ponds, sea, classification]
sources: [src/engine/voxel.cpp:PlanetField::waterSourceAt, src/engine/voxel.cpp:PlanetField::drainableLake, src/engine/fluid.cpp:Classify, src/engine/fluid.cpp:PinPondFace, src/engine/rivers.h:RiverNetwork, src/engine/watersurface.h, "docs/notes/decisions.md:791", "#360", "#559", "#384"]
paths: [src/engine/voxel.cpp, src/engine/fluid.cpp, src/engine/rivers.h, src/engine/rivers.cpp, src/engine/watersurface.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot fact-check
status: reviewed
---
**Generated water is a function, not data.** `PlanetField::waterSourceAt(dir)` returns a `WaterSource` for a unit
direction: `kind` 0 none, 1 river, 2 lake, 3 pond; `level` in m over sea level; for a pond its id, centre and radius.
The sea is not reported by it: a column whose ground (`pf->radius + pf->elevation(dir)`) lies under
`seaLevelRadius()` is sea. Moons and the sandbox have none (`if (moon || sandbox) return s`).
- Rivers and lakes come from `RiverNetwork` (`lakeAt`, `nearest`); with the erosion bake the network is the bake's own
  drainage (bake-native, #547).
- Ponds come from `pondOfCell` / `ForPondCellsNear`.
- The drawn level at every level of detail is `WaterSurface::Reader::drawLevel`.

**Infinite or finite (user rulings).** Sea, rivers and lakes are infinite; ponds are finite once disturbed
(decisions.md:791, "all lakes infinite now", replaces Plan 4's finite small lakes). `PlanetField::drainableLake` has `kDrainableCells = 0`, so on staging **every lake is infinite**
(see `water.deadend-drainable-lakes`).

**When the simulation meets generated water** (`Classify`, once per brick, in parallel on workers): per column it finds
the bed and the generated level and kind (internally 1 river, 2 lake, 4 sea, 5 pond), then per cell:
- solid if the terrain density (edits included) is at or over `ISO_LEVEL`, or a build part covers it;
- an open cell under an **infinite** level becomes `kSource | kStatic` with `target` = the level: held there every
  step (except inside a released river reach, `water.river-release`). Sources feed only `kDug` cells (cells an edit opened), so natural dips beside a river are not flooded;
- an open cell under a **pond** level gets the pond's water once, as ordinary finite cells (`Brick::basin`), and the
  brick pulls in the neighbour bricks that hold more of the pond, so the pond joins the simulation whole and can
  drain. A neighbour that cannot join (site edge or full) makes that face a pinned source (`PinPondFace`, #384);
- a cell under a roof (ground or build part) gets no generated water (#559); under a river, lake or sea level it
  is `kDug`, so water may reach it from the side (under a pond level it is not marked);
- a cell an edit changed holds generated water only if it held it before the edit (#1520,
  `water.gotcha-dig-beside-river`).
A reclassified or loaded brick keeps its stored fill (`keepFill`): a drained pond stays drained.

There is **no take-over**: nothing generated is hidden; chunks draw published cells and generated water as one surface.
`docs/notes/architecture.md` still names `PlanetField::claimPond`; that symbol no longer exists.

Dams on rivers are a separate mechanism: `water.river-release`.

Do not: store generated water; make a pond column a source (a pond is "never an infinite source, even its rim");
let a river's level win at sea (#190: at sea the sea's level wins).
