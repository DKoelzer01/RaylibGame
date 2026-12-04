---
id: art.creature-avatar-posing
title: How creatures and the avatar are posed from .glb clips (clip, joint and material names)
kind: subsystem
area: art
topics: [creatures, avatar, animation, clips, rig, tint]
sources: [src/space/animals.cpp:Animals_SubmitArt, src/space/animals.cpp:SpeciesArt, src/space/animals.cpp:HumanoidOf, src/space/avatar.cpp:Avatar_SubmitArt, src/space/avatar.cpp:Avatar_Draw3D, src/engine/artregistry.cpp:ClipFor, docs/art/style-guide.md, "#2452", "#2646", "#2863", "#2665"]
paths: [src/space/animals.cpp, src/space/avatar.cpp, docs/art/style-guide.md]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
**Creatures** (`Animals_SubmitArt`): the id is `creature:<species id>` (`SpeciesArt`). Humanoid species never use
it directly: `HumanoidOf` turns them into `AvatarState`s and they go through the avatar path.
- Clips asked by name through `art::ClipFor`, per animal per frame (not cached): `idle`, `walk`, `run`, `graze`,
  `rest`. Any may be absent.
- Idle runs on the game clock, offset per animal. Walk blends in by `moveSpeed / species walk speed` once the animal
  moves faster than 0.02 m/s, run between the walk and run speeds. Walk and run are sampled at the **gait phase**
  (`gait / 2 pi * clip duration`), so a clip must be exactly one stride. Graze (state Graze, standing still) and rest
  ease in over 0.3 s (GUESS).
- Blob species (the ooze): scaled and wobbled in code; materials `slime` and `ore` are tinted.

**Avatar** (`Avatar_SubmitArt`): the id is `AvatarState::model` when set and loaded (e.g. `creature:shade`), else
`avatar:player`. Skipped beyond 160 m or out of view.
- Clips: `idle`, `walk`, `run`, `crouch`, `jump`, `swing`, `prone`, `swim`, `fly`. Walk is full at 1.5 m/s, run from
  3 to 6 m/s (GUESS). Crouch and jump ease over 0.15 s. A swimming, prone or flying avatar whose model **lacks that
  clip is not submitted**: the code body draws it.
- Joints looked up by name: `head` (pitched by the look, +-60 degrees), `upperarm_R`, `forearm_R`, `hand_R`. The
  swing clip is applied to those three arm joints only. A held item hangs in a hand frame built from `hand_R` and
  `forearm_R` positions; without both, nothing is held by model.
- Materials tinted by name: `suit` and `trim` (the picked suit colour), `accent` (the tier's colour). A missing
  material is simply not tinted.
- Held items by model: `item:<held id>` for the bow, sling, stone and (when magic is enabled) spell foci;
  `item:<tool type name>` for tools (one model per tool type; the "head" material takes the tier colour). An item
  without a model is drawn by code at the hand (`Avatar_Draw3D`). See `art.held-items`.

Tints are linear: an sRGB byte goes through `powf(c / 255, 2.2)`.

The avatar's clip, joint and material indices are cached per models.txt id and re-resolved when the model's
`generation` changes (a hot reload). Creature lookups are not cached.

Do not: rename a clip, joint or material in a Blender script without the code (`art.invariant-names-are-interface`);
make a walk clip of two strides.
