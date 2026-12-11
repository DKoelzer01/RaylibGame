---
id: art.gotcha-tile-png-cache
title: A tile painter change does nothing until the cached tile PNG is deleted
kind: gotcha
area: art
topics: [tiles, blender, share]
sources: ["Z:/art-sources/lib/tiles.py (header)", "C:/Users/dewey/RaylibGame-art/build/session-handoff.md 2026-11-29 19:50, 2026-12-01 00:35", "#2550", "#2839"]
paths: [tools/art/rebuild_all.sh]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 0f04f969 Art
status: reviewed
---
Symptom: you change a painter in `Z:\art-sources\lib\tiles.py`, rebuild a model, and its texture is unchanged.

Cause: each tile kind is painted once and written to `Z:\art-sources\tiles\<kind>.png`; a file already there is used
as it is. That is on purpose: a hand-painted PNG dropped into the folder wins over the painter, and every model
sharing the tile gets the same pixels.

What to do: delete the PNGs of the kinds you changed, then re-export every model that uses them
(`tools/art/rebuild_all.sh`, which misses the rigged creatures, fx and test models: `art.state`). Never delete a
hand-painted tile; none is marked as such, so ask before clearing the folder. The shape atlas
(`resources/textures/parts_tiles.png`, `art.part-tiles`) is built from the same tiles by `atlas_build.py` and needs
its own rebuild.
