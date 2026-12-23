---
id: water.contract-saves
title: "Water in saves: what is written, what is rebuilt on load"
kind: contract
area: water
areas: [water, core]
topics: [saves, fluids, frames]
sources: [src/engine/fluid.cpp:Fluid::Save, src/engine/fluid.cpp:Fluid::Load, src/engine/world.cpp, src/engine/saveversion.h:kSaveVersion, src/space/gamesave.cpp, "#164", "#1674", "#1693", "#2074", "CLAUDE.md", "docs/notes/code-worker.md"]
paths: [src/engine/fluid.cpp, src/engine/world.cpp, src/engine/saveversion.h, src/space/gamesave.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kbw-factcheck
status: reviewed
---
The world save calls `Fluid::Save` / `Fluid::Load` once per body, with the body's id
(world.cpp). `kSaveVersion` is 17 (saveversion.h). Both wait for a running step (`WaitIdle`).

**Written (text lines):** `water <sites> cell <size>`; per site `site <origin> <e> <u> 0 <bricks>`; `springs N`, each line
ending `r <rel>` (the released reach it feeds, -1: none), plus `p <period> <on> <phase>` for a periodic source (#164);
`releases N`; each brick run-length encoded as `v*run`, v = fill + 256 x kind. After all sites: `riverflow` (the river
links' flow shares).
- Bricks written: wet ones, plus `basin` (pond) and `reach` (released river) bricks even when drained, so a drained
  pond or dammed reach does not refill on load.
- Generated water is never written. Sources and solid cells are written as 0.

**Rebuilt on load:** `shut`, flags, sources, solids: every loaded brick is reclassified against the current terrain and
keeps its fill and kind (`keepFill`; capped to the open room, 0 in solid cells, a source cell takes its level). `n` = cross(u, e).
`Spring::acc` and `Spring::scaleQ` are not saved: after a load they are 0 and 1024 (natural flow) until the river
measure updates the scale.

**Promises to keep:**
- The kind **number** is in the save: never reorder or remove lines in `resources/data/fluids.txt`; append.
- A save without `cell` is read as 1 m; a site saved at another cell size is read and dropped (#1674).
- Changing the line format is a save-breaking change: allowed, but say so in the PR (CLAUDE.md), and it counts as a
  manual-edit case for code_worker (protocol/save change).

**Frames:** with `RAYLIBGAME_FRAMES=1` the player record has `player_frame <netId> F|C <pos> <vel>` (gamesave.cpp),
read only when frames are on.

Do not: save `drawn` or `shut`.
