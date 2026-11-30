# Art style guide (#2452, style-test slice)

What the four style-test models (anvil, pickaxe, woolback, avatar) settled, for every model after them. The user's
rulings are in #2450 and docs/notes/decisions.md; the storage and size rules are in [assets.md](assets.md); the
inventory and its ranking are in [inventory.md](inventory.md). Open look questions stay on #2452 until the user answers.

## Look

- **Low-poly, flat-shaded, blocky** (user, 2026-11-29: keep the current low-poly look; the avatar's round helmet "looked
  odd", the blocky suit reads better). Build from boxes and square or octagonal tubes; chamfer an edge rather than round it.
  No smooth shading: every face flat.
- **Same silhouettes as the code models.** A .glb replaces a code model one for one (code models stay as the fallback),
  so keep its proportions, pivot and size: a swap must not move the object, its hit box or what it holds.
- **Pixel tiles, not noise** (user, 2026-11-29, #2550: the Faithful 64x modded look). Each material is a 64 x 64 px
  pixel-art tile with a palette of 4-6 colours: planks with seams, butt joints and nails; riveted, bevelled plates;
  brick courses. No procedural noise. Tiles repeat at a fixed density, 64 px per metre (GUESS, one Minecraft block),
  projected per face along its main axis (`box_uvs` in `Z:\art-sources\lib\artkit.py`), so texels have the same size on
  every face; small decals (screens, lamps, dials) fit one tile to their face instead. The exporter writes
  magFilter NEAREST (Blender "Closest") and the game magnifies those textures nearest, so pixels stay square. Tiles live
  in `Z:\art-sources\tiles\`, drawn by `lib/tiles.py`; a hand-painted PNG there replaces the generated one. Keep
  metallic at 0.4 or less: the tile carries the shading. No normal maps, no painted lighting or AO.
- **Tiers share a frame; the casing shows the material** (user, 2026-11-29, #2550). A machine family keeps one base
  frame across tiers and gains components per tier (more arms, motors, cabling, a screen), as Factorio's assemblers
  1/2/3. The colour comes from the casing material (oak, iron, steel, brass), never a tier colour. Every 1 m machine
  casing wears the same trim (`casing_trim`: foot and lid bands, corner posts).
- **Tintable parts are white.** A part the game colours (suit colour, tier accent, a tool head's material) is a separate
  material, light grey or white in the texture, named for its role; the game multiplies it by a linear colour
  (`ArtTint`, `powf(c / 255, 2.2)`). One tint per draw today (#2513); the avatar's accent waits for a multi-material tint.

## Budgets (the slice, as measured)

| model | triangles | texture | joints | clips |
|---|---|---|---|---|
| anvil (machine part) | 86 | 3 tiles of 64 px (#2550; was 256 px baked) | - | - |
| pickaxe (held tool) | 96 | 128 px | - | - |
| woolback (creature) | 408 | 256 px | 14 | idle, walk, run, graze, rest |
| avatar (player) | 416 | 256 px | 13 | idle, walk, run, crouch, jump, swing |

Treat these as the scale for their class: a small part or tool around 100 triangles at 128-256 px, a creature or
character around 400 with 13-15 joints. The hard limits are checked in CI (assets.md, static check 12).

## Frames and units

- Metres; glTF axes = the game's model axes: +Y up, +Z forward (the object's front), +X its right.
- Origin where the code model's origin is: a machine part on its cell's floor centre; a creature or the avatar between
  the feet; a held tool at the code handle's centre (viewmodel.cpp's `handle` frame), handle along +Y.
- Plot parts are drawn through a z-mirror (the plot frame is left-handed): model them as seen from the front, as usual.

## Rigs and clips

- Joints named for what they move (`hips`, `spine`, `head`, `upperarm_R`, `forearm_R`, `hand_R`, `thigh_L` ...). The game
  looks some up by name: `hand_R` (where a held item goes), `forearm_R`, `upperarm_R`, `head`.
- Clips are named for the game state that plays them (`idle`, `walk`, `run`, ...); `clip <state> <clip>` in
  resources/data/models.txt maps any other name. Walk and run cycles loop over one stride: the game phases them by its
  own gait, so the foot plants line up at any speed.
- Rigid skinning (each vertex on one joint, or split 50/50 on the ring at a bend) suits the blocky look and keeps
  joints from collapsing.

## Making a model

1. A Blender Python build script on the share (`Z:\art-sources\<kind>\<name>_build.py`, the slice's four are the
   templates): geometry, materials, bake, rig, clips, export to `assets/models/<kind>/<name>.glb`, preview renders.
2. Run it with `tools/art/build_model.sh <script> [preview dir]` (headless Blender, about a minute; waits out quiet
   windows).
3. Add one line to resources/data/models.txt; the running game reloads it. Check it in game with a scenario shot
   or a capture, before and after.
