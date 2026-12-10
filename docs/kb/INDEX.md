# Knowledge areas (#2986)

Each area is owned by one session (its queue slug in docs/queues/areas.txt). Finer subjects are `topics:` tags.
`kb_index(area)` lists an area's cards; `kb_search(query)` finds cards by meaning; `kb_for_paths(files)` returns the
invariants, gotchas, contracts and dead ends for the files a change touches.

| area | covers | owner session |
|---|---|---|
| core | invariants that hold everywhere (planet-scale doubles, body frames, threads and GL, determinism, part order, saves), build and test recipes | Coordinator |
| terrain | voxel terrain, marching cubes, density, erosion, rivers, caves, biomes | Terrain |
| water | fluids, lakes and rivers' water, Plan 11 body frames | Water |
| lighting | rendering, shaders, sky, HDR, streaming, LOD, creatures and combat, item data, composed tools | Lighting and Graphics |
| ui-ux | UI, accessibility, multiplayer and netcode, scenario harness, audio, spells and rituals (magic adventure side) | UI/UX and Adventure |
| progression | factory, ladder, tiered machines, research, magic crafting and essence logistics | Progression |
| space | rocketry, orbits, bodies, Plan 13 | Space |
| art | asset pipeline, models, textures, budgets | Art |
| tools-and-ci | CI, runner, merge bot, hooks, coordination scripts, the editor | Tools and CI |
| infrastructure | deweyserver, local models, MCP, code_worker, benches | Deweyserver Infrastructure |
| project | pointers to the project source of truth in docs/project/: vision, feature registry, where to read what | Coordinator |
