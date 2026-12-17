# Art pass and asset pipeline

State: Shipped (features.md, 2026-12-08: "Art pipeline and models"). Area: art. Flag: -.
Tracking: #2450 (art overhaul and content workflow, tracking), #1996 (Blender refinement pass), #2452 (style-test
slice), #2456 (local art model study), #1719 (static .glb pipeline); also #2454 (model pipeline), #2465 (parts with no
model), #2550 (pixel tiles and tiered machine frames), #2559, #2685, #2672 (art coverage: every remaining model after the accepted first pass; open).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- Art Pass Plan (web page): https://claude.ai/artifact/ExZH7LBnBqz7Nhak8P3kyg (2026-11-29)
- RaylibGame Plan 5 - Art, life and world variety: https://claude.ai/artifact/5igt2VrsTyNhZ3BZ94teHX (2026-11-12)
- docs/notes/decisions.md, "Art overhaul and content workflow", "Art pass", "Plan 5 answers", knowledge-card review
  rulings (Art, 2026-12-04), static models (#1719, 2026-11-23)
- #2450, #1996, #2452, #2456, #1719 issue bodies; ruling comments on #2450, #2452 and #2456
- docs/art/ in the repo: [style-guide.md](../../art/style-guide.md) (look, budgets, frames, rigs, making a model),
  [assets.md](../../art/assets.md) (folder layout, models.txt, budgets, LFS, Blender export, scripted models),
  [inventory.md](../../art/inventory.md) (every code-built model, ranked by roughness). Linked, not copied.

## What it is
Ringbound's models were built in C++ from boxes and procedural meshes. The art pass replaces them one at a time with
small, textured, rigged .glb models made by scripted Blender, while the code model stays as the fallback, so art never
blocks or breaks the game. Alongside it the project gets a hands-on content workflow (file-based assets, hot reload, a
separate engine editor) so other people can later join for art and story. The look stays stylized low-poly, higher
resolution than Minecraft but unrealistic, with some PBR.

## Design
Pipeline (source: Art Pass Plan; docs/art/assets.md)
- A Blender script on the share (`Z:\art-sources\<kind>\`) -> `tools/art/build_model.sh` ->
  `assets/models/<kind>/<name>.glb` in Git LFS -> one line in `resources/data/models.txt` (hot reload) -> before/after
  shots in game, looked at before the PR. A missing or broken file draws the code model. Human-made art can replace any
  model later by exporting to the same path and frame.
- Static models (#1719): .glb in `assets/models/<pack>/`, a THIRDPARTY entry per asset (source, author, licence); a
  static-model renderer with instanced draws, the lit/shadowed/HDR material path, LOD, frustum and Hi-Z cull,
  body-local placement and simple collision; a data hook so structures and dungeons place model pieces by name.
- Only exported .glb files live in the repo; `.blend` sources and the Blender build scripts stay on the deweyserver
  share; static check 12 refuses `.blend` files.

Look (source: style guide summary in #2452 comments; decisions below)
- Boxes and chamfers, flat shading, small baked colour textures, white tintable parts (tinted by material or tier).
- Pixel tile textures in a "Faithful 64x modded" look: 64 px/m on machines and creatures, 128 px/m on the avatar,
  256 px/m on held tools; machines get one frame per family, components more complex by tier, colours from the casing
  material (#2550).
- Dark species (hornhide, dusk stalker) get a lighter base with darker markings so they do not read as silhouettes.

Budgets (static check 12; confirmed 2026-12-04)
| Class | Triangles | Texture | Rig |
|---|---|---|---|
| Held tool | ~100 | 128 px | none |
| Machine part | ~100-300 | 256 px | none, or a spinning node |
| Creature, avatar | ~400 | 256 px | 13-15 joints, 5-8 clips |
Hard limits: 256 KB a .glb, 512 px textures, 64 joints.

Phases (in the inventory's accepted roughness order; small PRs of 3-5 models, each with a before/after shot)
0. Pipeline and style test: inventory (#2451), LFS and budgets (#2453), loader, registry and hot reload (#2454), the
   slice (anvil, pickaxe, woolback, avatar; #2452), style guide, local model study (#2456).
1. Creatures (~11 models): quadrupeds from the woolback's rig (thornback, hornhide, plains runner, dusk stalker, tunnel
   lurker), clucker, ooze, nest, ruin sentinel; avatar clips for prone, swim, fly; attack and flee clips.
2. Parts with no model (~25): bloomery, bellows, steam and LV assemblers, compressor, cutter, gearbox, stress gauge,
   research table, essence tank, bed, ruin cache; rocket and station parts (reviewed with Space); multiblock casing and
   hatch. Pipes, conveyors, cables and plates stay code-built with the shared texture palette.
3. Visible defects (3): water wheel paddles (#2464), windmill sails, parts with no model (#2465); may go before 2.
4. Detailed machines and held tools (~30): one textured .glb per machine with the same silhouette; axe, shovel, hoe,
   sword, spear, mace, knife, heads tinted by material.
5. Not yet inventoried: crops, the ship, formed multiblocks, flares, the fishing bobber.
Sizes are GUESS (L, L, S, L, M).

Plan 5 (2026-11-12, the earlier art pass; mostly superseded)
- A: procedural code-built animal models with vertex-shader animation and a needs-based utility AI (hunger, thirst,
  fatigue, fear; herds; predators only chase; local A* paths; senses), machine models built from boxes. The creature AI
  is now Plan 12 and #3089; the models are being replaced by the .glb pass.
- B: ten biomes, regional size (now Shipped, biome variants). C: Minecraft-style 3D terrain (superseded for overhangs by
  the 2026-11-19 noise-field ruling, #999). D: terrain textures, "some PBR", higher resolution than Minecraft but fairly
  unrealistic.
- Light items that landed: shared `shadow.glsl`, hardware PCF, an icon for every item, procedural part surface patterns,
  a particle system (details in lighting.md and decisions.md "Art pass").

## Decisions
- 2026-11-12 (Plan 5 answers, decisions.md): A procedural code-built animal models with a glTF slot later, predators
  only chase, machine models after the animals; B all ten biomes, regional 2-5 km, save-breaking fine; C dramatic terrain
  tied to biomes with flat building spots, rare floating islands, ravines and cave mouths in the same pass; D some PBR,
  stylized, higher resolution than Minecraft but fairly unrealistic. "Procedural models only" is replaced by the
  2026-11-29 .glb pipeline below.
- 2026-11-23 (#1719, decisions.md): CC0 packs as placeholders; plan accepted: .glb in `assets/models/<pack>/`, a
  THIRDPARTY entry per asset.
- 2026-11-29 (#2450, decisions.md): keep the low-poly look; the rough parts are animations and missing textures; a
  style-test slice of 3-4 models first; Git LFS for small models; code models stay as the fallback via a data file, one
  swap at a time; small PRs into staging, no long-lived art branch; the Art session owns the pass and pipeline (#2451-
  #2454, #2456); Tools and CI owns the editor (#2455, a separate `editor.exe`) and the engine/game boundary audit
  (#2457); Lighting and Graphics keeps the renderer side of #1719; a local art model may make interim assets (#2456,
  study only, nothing installed without Dewey's OK). The slice is the woolback, the avatar, the anvil (over the furnace)
  and the pickaxe; the inventory ranking is accepted. `.blend` sources on the share, only .glb in the repo.
- 2026-11-29 (#2450 comment, "for decisions.md"): texture style "Faithful 64x modded", one machine frame per family with
  components more complex by tier, colours from the casing material (#2550).
- 2026-11-30 (#2450 and #2452 comments, "for decisions.md"): the first-pass look is accepted, including the slice's
  GUESSes (64 px/m tiles and the others) and the creature set; a refinement pass comes later; for now, cover all
  remaining textures, materials, creatures and models. This answers the slice's look questions 1-4 (baked textures,
  dark woolback legs, round faceted helmet, flat shading) as taken.
- 2026-12-04 (decisions.md, card review): the Blender build scripts stay on the share only (Dewey declined moving them
  into the repo); size budgets 256 KB a .glb, 512 px textures, 64 joints confirmed; the y-axis rotation machines
  (millstone, steam lab, steam assembler) get a side shaft port.
- Not decided: splitting the engine into its own repo (#2457 audit is the input).

## Build status and steps
- Phase 0: done (pipeline end to end; slice merged, e.g. #2494, #2514, #2520; slice on pixel tiles #2555, #2576).
- Phase 1: creature set built and accepted 2026-11-30 (eight creatures plus avatar clips).
- Phase 2: in progress by 2026-11-30 (#2465 open; #2577 anvil workpiece).
- Phase 3: #2464 closed; #2465 open. Phases 4-5: unknown.
- #2454 (model pipeline), #2451, #2453 still open as issues though the work is merged; #2550 open; #2685 (smoke from the
  wrong corner of a turned kiln) and #2559 open (features.md).
- #1996 (Blender refinement pass): open; was to move to Art once a direction was picked (now picked); the 2026-11-30
  ruling puts the refinement pass later.
- #1719: open; .glb models draw on the GPU with skinning (#2500 and follow-ups); the structure and dungeon placement hook
  and LOD state unknown.
- #2455 engine editor: Designed (features.md), owned by Tools and CI.

## Open questions
- #2456 image model trial (approved by the user 2026-12-08, install included): FLUX.1 [schnell] (Apache-2.0), quantized, on
  the 5060 Ti when the code model is idle, for base-colour textures only; installing it on deweyserver needs Dewey's OK.
- Export check tools (glTF-Validator, gltfpack) need Dewey's tool permission (Art Pass Plan dependencies).
- Several tinted materials per draw (suit plus tier accent): asked of Lighting and Graphics; the suit accent shows white
  until then.
- The 2026-11-29 art rulings are in decisions.md ("Art overhaul and content workflow"); the 2026-11-30 first-pass acceptance ("cover all remaining", #2450 ruling, tracked by #2672) is still not recorded there (upkeep; checked 2026-12-11).

## Not reached
- docs/art/local-model-study.md (named in #2456's comment as part of #2533): not present on this branch.
- Preview and capture folders on the deweyserver share (`Z:\claude-media\art-slice\`, `art-tiles\`, `art-creatures\`):
  images, not read from here.
