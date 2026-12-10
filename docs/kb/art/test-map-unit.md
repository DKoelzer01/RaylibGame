---
id: art.test-map-unit
title: Unit tests that guard the art loader, registry, tint and machine looks
kind: test-map
area: art
topics: [tests, unit, gtest, loader, registry]
sources: [src/engine/artmodel.cpp, src/engine/artregistry.cpp, src/engine/artdraw.cpp, src/space/machinemodels.cpp, tools/ci/test_asset_budgets.sh]
paths: [src/engine/artmodel.cpp, src/engine/artregistry.cpp, src/engine/artdraw.cpp, src/space/machinemodels.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 0f04f969 Art
status: reviewed
---
GoogleTest blocks under `RAYLIBGAME_UNIT_TESTS` at the end of each .cpp; they run in hosted CI (`game_tests`) with no
GL and no LFS bytes. Fixtures are `.glb` files the tests write themselves (`WriteTestGlb`, `WriteRigGlb`;
`ArtModelTest_WriteGlb(name, texSize)` in artmodel.cpp, which the registry tests use too).

**`src/engine/artmodel.cpp`**
- `ArtModel.LoadsSkinnedTexturedGlb`: a skinned, textured fixture loads; materials are found by name.
- `ArtModel.NearestSamplerMarksImage`: magFilter NEAREST sets `Image::nearest`.
- `ArtModel.PoseToJointMatrices`, `ArtModel.RotationAndScaleKeys`: clip sampling and the joint matrices.
- `ArtModel.RefusesMissingPointerAndOverBudget`, `ArtModel.RefusesJpeg`: the refusal rules.
- `ArtModel.RigLoadTime`: a 40-joint, 6000-vertex rig with 4 clips loads in under 1000 ms (loose; the printed
  time is the number to read).
- `ArtModel.GenerationIsUniqueAcrossLoads`.

**`src/engine/artregistry.cpp`**
- `ArtRegistry.ParsesTable`, `ArtRegistry.ParsesAttachLines`: the models.txt grammar.
- `ArtRegistry.FallbackLoadAndHotReload`: no entry and missing file give null; the first use starts the load; a
  broken re-export keeps the old model; a good one swaps a new `generation`; a removed table line returns to null.
- `ArtRegistry.LoadsOnTheJobSystem`: a load through a 1-thread `JobSystem` lands within 10 s.
- `ArtRegistry.ShippedModelsLoad`: the real `resources/data/models.txt` parses, every file exists under
  `assets/models/`, and each loads; an LFS pointer counts as "existence only". Skipped unless run from the repo
  root. **This is the test a bad models.txt line or a missing `.glb` fails in CI.**

**`src/engine/artdraw.cpp`:** `ArtTint.FourMaterialsAndTheRestUntinted`, `ArtTint.TheFirstFieldsStillWorkAlone`.

**`src/space/machinemodels.cpp`:** `MachineLook.FromTheFactoryStatusAndItsGlow`.

**Shell:** `bash tools/ci/test_asset_budgets.sh` (7 cases for static check 12: no models, pointer in budget, over
budget, raw binary, no licence...). Not run by CI; run by hand.

A spec that changes the loader's accept/refuse rules or the table grammar names the test to extend here and sets
`must_fail_on_base=true` for a test+fix chunk.
