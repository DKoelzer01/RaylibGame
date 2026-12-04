---
id: art.invariant-names-are-interface
title: Material, joint and clip names in a .glb are an interface the game reads by string
kind: invariant
area: art
topics: [names, tint, rig, clips, blender]
sources: [src/engine/artmodel.h:ArtModel, src/space/avatar.cpp:Avatar_SubmitArt, src/space/animals.cpp:Animals_SubmitArt, src/space/machinemodels.cpp:Machines_SubmitArt, src/space/machinemodels.cpp:MachineLook_Name, src/space/viewmodel.cpp, docs/art/style-guide.md]
paths: [src/space/avatar.cpp, src/space/animals.cpp, src/space/machinemodels.cpp, src/space/viewmodel.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
The game finds parts of a model with `ArtModel::materialIndex(name)`, `nodeIndex(name)` and `clipIndex(name)` /
`art::ClipFor`. All return -1 when absent, and every caller treats -1 as "skip": no error, no log.

Names in use on staging:
- materials: `suit`, `accent`, `trim` (avatar); `head` (tools); `runes` (spell foci); `metal` (workpieces);
  `slime`, `ore` (the ooze); `mana_glow` (machines).
- joints: `head`, `upperarm_R`, `forearm_R`, `hand_R` (avatar rig and creatures that wear it).
- clips: `idle`, `walk`, `run`, `graze`, `rest` (creatures); plus `crouch`, `jump`, `swing`, `prone`, `swim`, `fly`
  (avatar); `working`, `idle`, `blocked`, `unpowered` (machines). A `clip <state> <name>` line in models.txt maps
  another clip name.

If broken (a rename in a Blender script, or a new model on the avatar rig without these names): the tint silently
stays white or grey, the head stops following the look, the held item disappears, or the object stands in its rest
pose.
