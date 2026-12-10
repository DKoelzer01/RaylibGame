---
id: lighting.contract-art
title: Contract: Lighting draws what Art supplies
kind: contract
area: lighting
areas: [lighting, art]
topics: [art, models, rendering]
sources: [src/engine/artdraw.h, src/space/artsubmit.cpp, resources/data/models.txt, "docs/notes/decisions.md Art overhaul 2026-11-29", "#2454", "#2450"]
paths: [src/engine/artdraw.h, src/engine/artdraw.cpp, resources/data/models.txt, resources/art.fs]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
**Art promises**
- Models as `.glb` (textured, optionally skinned with clips), listed in `resources/data/models.txt` as `model <kind>:<name> <file>` lines, with ids such as `creature:<id>`, `part:<item>`, `proj:arrow`, `workpiece:<shape>`, `port:belt`, `port:shaft`; `attach` lines place adapter models between two parts.
- The CPU side: `art::ArtModel`, the registry and hot reload (`art::ArtModels_Poll`).
- Named materials that code can address (e.g. `mana_glow`), and clips named like the game state (or a `clip <state> <name>` line) for machine looks.

**Lighting promises**
- The draw path: `ArtDraw_Submit(model, toRender, tint, pose)` from `Scene::onSubmitModels`, shadow casting in the near and far cascades, lit drawing with the shared shadow and hemisphere code (`art.vs`, `art.fs`, `art_depth.fs`), the immediate path for the viewmodel (`ArtDraw_DrawNow`).
- Tint and glow inputs: `ArtTint` (up to 4 material tints, `emissive`, `glowMaterial`, `glowRgb`).
- A code-drawn fallback where a model is missing, so the game never shows nothing.

**Shared rules**
- A missing model is not an error at run time; scenarios that need one check for it.
- `.glb` files are Git LFS objects: a checkout without LFS sees pointers; the runner does (#2882, open), so model scenarios are judged on the PC.
- Art scenarios (`visual/art-*`) are tagged `visual`, `art` and run on the PC.

**Open between the two:** translucent and dissolving model materials (the shade creature) need a model path into the translucent queue (#2774); the user's style pick decides the model refinement pass (#1996).

**Change rule:** a new shader input for models (a uniform, a vertex attribute) is Lighting's change and needs Art told; a new model id prefix is Art's and needs a submit site in `artsubmit.cpp`'s callers.
