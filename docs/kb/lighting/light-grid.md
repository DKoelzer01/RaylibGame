---
id: lighting.light-grid
title: The light grid: static lights in 1 m cells
kind: subsystem
area: lighting
topics: [lights, caves, light-level, creatures]
sources: [src/engine/lightgrid.h:LightGrid, src/space/lightlevel.h:LightLevel_At, src/space/lightlevel.cpp, src/engine/locallights.h:LocalLights_UploadGrid, tests/scenarios/light_torch_room.cpp, "docs/notes/decisions.md Rulings 2026-11-23 Light grid", "#1739", "#1765"]
paths: [src/engine/lightgrid.cpp, src/engine/lightgrid.h, src/space/lightlevel.cpp, src/space/lightlevel.h, src/engine/locallights.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Placed lights spread through a grid of 1 m cells in body-local space (#1739; engine side src/engine/lightgrid.*, class `LightGrid`; game side src/space/lightlevel.*), so many torches light a whole room instead of only the nearest few.

**Rules.**
- A cell holds a level 0-255 and a colour. A source emits `LightGrid::Emission(radiusM, r, g, b)`: 8 levels per metre of reach, reach capped at 31 m.
- Light loses 8 per metre across a face (`kStep`), 11 across an edge, 14 across a corner (chamfer distance: the lit shape is close to a sphere).
- A cell keeps the brightest arrival; lights do not add. Ties are broken by colour, so the result does not depend on the order of work. Colour travels unchanged with the level.
- Solid cells stop light; it goes around edges.
- Storage is sparse 16 x 16 x 16 cell bricks (`kBrick`), created when light reaches them; each caches which cells are opaque from the owner's `OpacityFn`.

**API (lightgrid.h).** `AddSource`, `RemoveSource` (same value as added), `ClearSources`, `RefreshOpacity(min.., max..)` after a terrain or part edit, `SetOpaque`, `Update(budget)` (applies at most `budget` queued cells; <= 0 = all; true when nothing is left), `Busy`, `SetNewBrickCap`, `At(x, y, z)`, `TakeDirty`.

**Lifetime.** Nothing is saved: the game rebuilds the grid from terrain and parts after a load, and in multiplayer each machine builds its own from the same data. Not thread-safe: main thread only.

**To the GPU.** `LocalLights_UploadGrid(grid, cam, anchor, gridFromRender, gain)` uploads a 128 m cube around the camera as a wrap-around RGBA8 3D texture on unit 18; `gridLight()` in `shadow.glsl` samples it. A null grid or gain <= 0 turns it off.

**Who reads levels on the CPU:** `LightLevel_At(body, local)`. Its only callers in src/space: cave creature spawning (animals.cpp `CaveSiteGridLevel`, 1 m over the floor, feeding `SpawnSite_Light` and `Animals_CaveSiteDark`: a lit site is not a spawn site) and the light readout in gameui.cpp (1.5 m above the player's feet). Crops do not read the grid. A creature row's `light=avoids|drawn` (`LightPref`) is brain data; how the brain's light input is gathered was not read (unverified).

**Switch:** `RAYLIBGAME_LIGHT_GRID=0` turns it off (unset = on; otherwise `EnvFlag`, in lightlevel.cpp).

**Not done:** sky light entering the grid through cave mouths (#1765, deferred by the user). Held and moving lights stay point lights (`lighting.local-lights`).

**Tests.** Unit: `LightGrid.OpenSpaceFalloffIsChamferedKeepsItsColourAndEndsAtTheReach`, `.TheBrighterLightWinsAndTiesDoNotDependOnOrder`, `.AWallStopsLightAndItGoesAroundTheEdge`, `.RemovingASourceDarksItsLightAndKeepsTheOther`, `.DigAndFillMatchARebuild`, `.ASourceInsideASolidCellStillShinesOut`. Scenarios (tags `light`, `world`: on the runner too): `light/torch-room` (36 torches in a sealed 24 x 24 x 4 m room: level >= 60 between torches, >= 20 in the far corner, rock dark, a dug tunnel lit >= 20 at 3 m, a lit site is not a dark spawn site), `light/flare-cave` (level > 100 at a resting flare, > 40 at 4 m, 0 and no sources after the burn).

**Do not:** add the levels of two lights together in new code; forget `RefreshOpacity` after an edit that opens or closes a cell.
