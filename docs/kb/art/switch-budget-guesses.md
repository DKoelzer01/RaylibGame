---
id: art.switch-budget-guesses
title: Provisional art numbers (GUESS) the user has not confirmed
kind: switch
area: art
topics: [budgets, guess, tuning]
sources: [tools/ci/asset_budgets.txt, src/engine/artmodel.h:kMaxImageSize, src/engine/artmodel.h:kMaxJoints, docs/art/assets.md, docs/art/style-guide.md, src/space/machinemodels.cpp:MachineLook_Emissive, src/space/avatar.cpp:Avatar_SubmitArt, src/space/animals.cpp:Animals_SubmitArt, "decisions.md 2026-11-29 Art overhaul", "#2479"]
paths: [tools/ci/asset_budgets.txt, src/engine/artmodel.h, src/space/machinemodels.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 0f04f969 Art
status: reviewed
---
decisions.md (2026-11-29) calls the art budgets GUESSes for the user to confirm. A #2452 (style-test slice) comment
of 2026-11-30 records the first-pass look accepted "including the slice's GUESSes (64 px/m tiles and the others
listed above)". Art's reading: that accepted the look numbers (tile size and density); the size budgets (256 KB,
512 px, 64 joints) were never put to the user and stay GUESS. Change one only with the user's word, everywhere it lives:

- `.glb` size: 262144 bytes (256 KB), `tools/ci/asset_budgets.txt` (CI error above).
- Texture: 512 px a side, `art::kMaxImageSize` (load refused above) and docs/art/assets.md.
- Joints per skin: `art::kMaxJoints` = 64 (load refused above).
- Tiles: 64 x 64 px at 64 px per metre (style guide; set in the Blender kit on the share).
- Machine look emissive: working 1.0, idle 0.3, unpowered 0, blocked 0.3-1.0 at 1.5 Hz (`MachineLook_Emissive`,
  logged on #2479 (decisions for review)); crossfade `kMachineLookBlendS` 0.3 s.
- Avatar blends: full walk at 1.5 m/s, full run at 6 m/s (from 3).
