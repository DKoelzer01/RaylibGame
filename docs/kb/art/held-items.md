---
id: art.held-items
title: Held items by model: the item: ids, the third-person hand and the first-person viewmodel
kind: subsystem
area: art
topics: [items, tools, viewmodel, avatar, foci, ranged]
sources: [src/space/viewmodel.cpp:FocusRunesTint, src/space/viewmodel.cpp:Viewmodel_FocusArtDrawn, src/space/avatar.cpp:Avatar_SubmitArt, src/space/avatar.cpp:Avatar_Draw3D, src/space/projectiles.cpp:Projectiles_SubmitArt, src/space/projectiles.cpp:BoltCore, src/space/spellfx.cpp, resources/data/models.txt, "#2620", "#2780"]
paths: [src/space/viewmodel.cpp, src/space/avatar.cpp, src/space/projectiles.cpp, src/space/spellfx.cpp, resources/data/models.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
**Ids.** `item:<item id>` for the ranged weapons (`weapon_bow`, `weapon_sling`, `throwing_stone`) and spell foci
(any item `IsFocus` accepts); `item:<ToolTypeName(type)>` for tools: one model per tool **type**, not per tier or
material. `proj:arrow` is the arrow, in flight and nocked.

**First person** (`src/space/viewmodel.cpp`): the hand stays code boxes; the item is drawn with `ArtDraw_DrawNow`
(flat-lit, after the main pass, no shadow), under `entry->placement()` and a hand transform set in code.
- Ranged: the bow swings from the glove to the middle of the view as `Ranged_Draw()` goes 0 to 1; its string is two
  code boxes to the model's nock points (hard-coded at (0, +-0.556, 0.114) m: a rebuilt bow must keep them); the
  nocked arrow is `proj:arrow`; the sling's pouch holds `item:throwing_stone`. Poses and sizes are GUESSes.
- Foci (#2780): drawn in the tool's handle frame at 0.65 scale; `FocusRunesTint` lights the material `runes` when the
  held copy is inscribed. `Viewmodel_FocusArtDrawn()` is the test hook.
- Tools: the `head` material takes the tier's or the composed head's colour (per models.txt's comment; the tint code
  was not read).

**Third person** (`Avatar_SubmitArt`): the same ids, hung in a hand frame from the joints `hand_R` and `forearm_R`
(`art.creature-avatar-posing`); a tool's `head` takes the tier colour. Foci only when magic is enabled. An item
without a model is drawn by code at that hand (`Avatar_Draw3D`).

**Arrows in flight:** `Projectiles_SubmitArt` submits `proj:arrow` to the normal queue; `Projectiles_ArtDrawn()`
counts them.

**Not through models.txt:** spell fx meshes. `assets/models/fx/bolt_core.glb` (`src/space/projectiles.cpp:BoltCore`)
and `assets/models/fx/burst_shell.glb` (`src/space/spellfx.cpp`) are loaded by path on first use, main thread;
the bolt core with raylib's `LoadModel` and a sphere when the file is missing (the burst shell's loader was not
read). `LoadArtModel`'s rules and hot reload do not apply to them.

**Tests:** `visual/art-pickaxe`, `visual/art-held-tools`, `visual/art-ranged`, `visual/art-foci`,
`visual/art-avatar-held`, `visual/art-viewmodel` (`art.test-map-scenarios`).

Do not: add a per-tier tool model (tint the `head`); move a bow's nocks or a focus's grip without the viewmodel code.
