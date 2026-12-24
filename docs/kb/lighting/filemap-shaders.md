---
id: lighting.filemap-shaders
title: "File map: shaders and what includes what"
kind: filemap
area: lighting
topics: [shaders, glsl, files]
sources: [src/engine/scene.cpp:ExpandShaderIncludes, resources/lighting.fs, resources/shadow.glsl, resources/hemisphere.glsl, resources/skyphys_haze.glsl, resources/biometint.glsl, resources/wind.glsl]
paths: [resources/lighting.fs, resources/shadow.glsl, resources/hemisphere.glsl, resources/skyphys_haze.glsl]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
World shaders are in `resources/` (`#version 330`); compute shaders in `resources/compute/` (`*.comp`). `#include "file"` is expanded by the game (`lighting.shader-hot-reload`).

**Shared include files.**
| file | provides |
|---|---|
| `shadow.glsl` | near and far sun shadow lookup (`sunShadowNormal`, `sunShadowSimple`), `localLights()`, `gridLight()`, `sunTint()` |
| `hemisphere.glsl` | hemisphere ambient and bounce |
| `skyphys_haze.glsl` | distance haze from the haze table (unit 15) |
| `skyphys.glsl` | sky scattering lookups for the dome |
| `biometint.glsl` | biome colour tint |
| `wind.glsl` | wind sway for vertex shaders |

**Who includes what.**
| shader | includes | draws |
|---|---|---|
| `lighting.vs` / `lighting.fs` | shadow, skyphys_haze, hemisphere, biometint | terrain |
| `trees.vs` / `trees.fs` | wind (vs); shadow, skyphys_haze, hemisphere, biometint | trees |
| `grass.vs` / `grass.fs` | wind (vs); shadow, hemisphere, biometint | grass |
| `parts.fs` | shadow, skyphys_haze, hemisphere | built parts |
| `art.vs` / `art.fs` | shadow, hemisphere | art models |
| `art.vs` / `art_depth.fs` | none | art models in the shadow pass |
| `water.fs` | shadow, skyphys_haze | water (Water session) |
| `instanced.fs` | shadow, hemisphere | instanced cubes and cylinders |
| `particles.fs` | shadow | particles |
| `atmosphere.fs` | skyphys | sky dome |
| `depth.vs` / `depth.fs`, `trees.vs` / `tree_depth.fs` | wind (trees.vs) | shadow pass |

Compute shaders with includes: `terrain_density.comp`, `terrain_test.comp` (`fluid_step.comp` and `half_test.comp` went with the GPU fluid sim, #4907).

Also: far-sphere (`farsphere`), ring (`ring_rocks`, `ring_band`), `ward`, `waterfall` shaders, each a `HotShader` (farsphere in scene.h, the rest in their own .cpp); `particles.vs`, `instanced.vs`, `parts.vs`, `water.vs`, `lighting.vs` have no includes. The skybox uses plain `LoadShader`.

**Consequences.**
- An edit to `shadow.glsl` recompiles eight shaders and can break all of them: check the log for "failed to compile" after saving.
- A uniform declared in an include must be set for every shader that includes it, or that shader reads zero.
- The post-process shaders (tonemap, bloom, FXAA, exposure, Hi-Z) are not here: they are strings in `src/engine/scenetarget.cpp`.
- Ore colours and patterns (resources/data/ores.txt, `Ores_ShaderTable`) reach lighting.fs only in `Scene::applyLightingShader` (`oreColour`, `orePattern`, `oreCount`): at setup and after a shader hot reload. A runtime palette change (`UiPalette_Set`, UI roles) does not re-upload them.
- A terrain shader change that alters vertices or the density compute can break the GPU bit-exact terrain test; colour-only changes do not (`lighting.contract-terrain`).
