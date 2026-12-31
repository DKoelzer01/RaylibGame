---
id: lighting.gotcha-lod-still-camera-reselect
title: A still camera re-selects the LOD every frame while builds arrive
kind: gotcha
area: lighting
topics: [streaming, lod, performance]
sources: [src/engine/world.cpp:UpdateLod, src/engine/worldtypes.h:Planetoid, "#1579", "PR #5109"]
paths: [src/engine/world.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
**Symptom:** `UpdateLod` costs CPU every frame with the camera standing still.

**Cause:** it returns early only when `lodDirty` is false and the camera is within 1 m of the last selection. Every arriving foreground build sets `lodDirty` (terrain edits, request and free caps do too). The 10 Hz limit for a still camera applies only when `lodSettings.zoom` > 1 (#1579).

**Tried:** extending the 10 Hz limit to unzoomed views (PR #5109, closed): per its closing comment no frame-time gain on the horizon view, and `terrain/lod-pit-return` failed, because a wall-clock limit delays covering the view.

**Do not:** re-add that limit without passing that scenario and measuring a gain.
