---
id: lighting.overview
title: Lighting and Graphics: the area on one page
kind: overview
area: lighting
topics: [rendering, shaders, sky, streaming, creatures, combat, items]
sources: [src/engine/scene.cpp:Scene::drawScene, src/engine/simclock.h:SimTime, .github/workflows/selfhosted.yml, src/engine/scenetarget.h, src/engine/world.h:LodSettings, src/space/main.cpp, src/space/creatures.h, src/space/combat.h, src/engine/composed.h, "docs/kb/INDEX.md"]
paths: [src/engine/scene.cpp, src/engine/scene.h, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
The Lighting and Graphics session owns how the world is drawn and several gameplay systems that grew out of it.

**Rendering (src/engine, static lib)**
- `Scene::drawScene` (scene.cpp) is the frame: shadow maps, sky, terrain and objects, grass, water, game hooks, art models, translucent queue, HDR composite. See `lighting.frame-draw-order`.
- Offscreen target: reverse-Z float depth, RGBA16F colour, exposure, tonemap, bloom, SSAO, contact shadows (scenetarget.cpp): `lighting.hdr-scene-target`.
- Sun shadows: three cascades (32 m, 200 m, 2000 m half extents): `lighting.sun-shadows`.
- Sky: Hillaire LUTs (skyphys.cpp), sky light and moonlight: `lighting.physical-sky`, `lighting.sky-light-ambient`.
- Lights: tiled point lights (locallights.cpp) and the static 1 m light grid (lightgrid.cpp): `lighting.local-lights`, `lighting.light-grid`.
- Shaders: `resources/*.vs/.fs/.glsl` hot-reloaded through `HotShader`, with `#include`: `lighting.shader-hot-reload`. Compute shaders in `resources/compute/*.comp`: `lighting.compute-shader-compile`.
- Planet scale: positions are body-local doubles; drawing is relative to `Scene::renderOrigin`: `lighting.render-origin`.
- Terrain streaming and LOD (world.cpp, voxel.cpp): `lighting.streaming-lod`.
- Particles, instance batch, translucent queue, art models: `lighting.particles`, `lighting.translucent-queue`, `lighting.art-model-drawing`.
- Grass, trees and wind (foliage.cpp, trees.cpp, wind.cpp); weather (src/space/weather.cpp): `lighting.foliage-wind`, `lighting.weather`.

**Gameplay (src/space, game.exe)**
- Creatures: data rows + pure brain (creatures.h) + world side (animals.cpp): `lighting.creatures-brain`, `lighting.creature-spawning`.
- Combat steps 1-8: damage types and status (damage.h), melee phases (melee.h), poise, parry/dodge (defense.h), projectiles and ranged (projectiles.h, ranged.h), player damage entry (combat.h): `lighting.combat-damage`, `lighting.combat-melee-defense`, `lighting.projectiles`.
- Item data records and composed tools/weapons (src/engine/itemdata.h, composed.h), the anvil and disassembler cores (src/engine/forge.h, disassembly.h): `lighting.item-data`, `lighting.composed-tools`, `lighting.forge-disassembly`.
- Item icons and the first-person hands (itemicons.h, viewmodel.h): `lighting.item-icons-viewmodel`.
- Magic visuals: spell FX, ward domes and runes, machine looks (spellfx.h, wardfx.h, machinemodels.h): `lighting.spell-ward-fx`, `lighting.machine-looks`.

**Entry points**
- `main.cpp` sets `world.onDraw3D` (game draws inside the lit 3D pass) and `world.onDraw3DLate` (spell and ward FX, late particles); `ArtGame_Install` sets `world.onSubmitModels`.
- `worldUpdate(Scene&, float uploadBudgetMs)` streams terrain each frame.
- Sim runs at a fixed 60 Hz (`SimTime`/`SimDt`); gameplay and timed visuals use sim or game time, not `GetTime()` (`lighting.gotcha-gettime-visuals-runner`).

**Threads:** drawing, particles, light grid and projectiles run on the main thread; creature move probes fan out through `AiParallelFor` (animals.cpp). Terrain meshing uses worker jobs (terrain area).

**Data files (resources/data):** animals.txt, creatures.txt, factions.txt, projectiles.txt, composed_classes.txt, part_materials.txt, items.txt, loot.txt, spellfx.txt, models.txt.

**Tests:** a scenario's tags decide where it runs. The runner runs tags `fluid`, `frames`, `factory`, `craft`, `skills`, `world`, `caves`, `combat`, `creatures`, `audio`, `net` (and `budget` scenes); a scenario with only local tags (`visual`, `light`, `perf`, `fx`, `local`) runs on the user's PC: `lighting.test-map-where-tests-run`; the runner's PR tiers draw nothing unless the scenario needs pictures: `lighting.switch-no-render`. Maps: `lighting.test-map-light-visual`, `-magic-visual`, `-perf-streaming`, `-combat-creatures`, `-unit-tests`, `-unit-tests-combat`. Measuring a look: `lighting.gotcha-luminance-checks`.

**Rulings and state:** `lighting.decision-render-rulings`, `lighting.decision-lod-rulings`, `lighting.decision-gameplay-rulings`, `lighting.state`. A/B switches for combat and creatures: `lighting.switch-combat-steps`.

**Do not:** read `renderOrigin` in simulation code, draw depth-less effects from the wrong hook, or time visuals with wall time. Each has a card. Several comments and notes describe older code (two cascades, far/mid/near passes): `lighting.gotcha-stale-comments`.
