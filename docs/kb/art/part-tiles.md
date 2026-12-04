---
id: art.part-tiles
title: Pixel tiles on building shapes: the parts_tiles.png atlas and parts.fs
kind: subsystem
area: art
topics: [tiles, textures, shapes, plots, shader]
sources: [src/engine/plots.cpp:PartTiles, src/engine/plots.cpp:Plot::draw, resources/parts.fs, tests/scenarios/visual_art_part_tiles.cpp, "#2550", "#2672"]
paths: [src/engine/plots.cpp, resources/parts.fs, resources/textures/parts_tiles.png, tests/scenarios/visual_art_part_tiles.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
Building shapes (blocks, slabs and the like) never get a `.glb` (`art.machine-part-art`). Their look is the plot
mesh drawn with `resources/parts.fs`, which since #2672 batch H lays the art models' pixel tiles (#2550) over five of
its patterns.

**The atlas.** `resources/textures/parts_tiles.png`: 256 x 128 px, 4 x 2 slots of 64 px, one tile a metre (as on the
models). It is a plain git file, not LFS. Its source is `Z:\art-sources\tiles\atlas_build.py` on the share (per the
shader's comment; not read).

**Binding.** `src/engine/plots.cpp:PartTiles` loads it once, on first draw (GL, main thread), with mips, nearest
magnification, trilinear minification and up to 8x anisotropy; `Plot::draw` puts it in the material's diffuse map.
A missing file is not an error.

**The shader.** `partTiles()` is true only when `texture0` is exactly 256 x 128; otherwise (the file missing, or
another draw using this shader with raylib's 1 x 1 default) every pattern stays procedural. `tileSlot(pat, ln)` maps
pattern 1 -> slot 0, 2 -> 1, 6 -> 2, 8 -> 3, and 11 -> 4 on a log's sides only (its ends keep their rings); the
comment names them cut stone, metal plate, planks, brick and bark. Other patterns return -1 and stay procedural
(marble, for one). `tile()` multiplies the tile, divided by its mean (read at mip 6), by the part's own colour, so
oak and birch planks share one tile; it samples at most mip 4.

**Test.** `visual/art-part-tiles` builds a wall of seven materials and takes two shots (4 m and 12 m). It checks
only that each material exists and each block places; the look is judged by eye (`art.gotcha-shot-tolerance`).

Do not: change the atlas size or slot grid without `partTiles()`, `tileSlot` and `tile()`'s `kSlot`; add a tile
without a slot in `tileSlot` and in `atlas_build.py`; expect a tile to carry its own colour (the part's colour wins).
