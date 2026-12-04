---
id: lighting.test-map-light-visual
title: Test map: light, render, fx and world-rendering scenarios
kind: test-map
area: lighting
topics: [scenarios, rendering, lights, captures]
sources: [tests/scenarios/light_torch_room.cpp, tests/scenarios/light_flare_cave.cpp, tests/scenarios/light_particles_cave.cpp, tests/scenarios/light_pit_sun.cpp, tests/scenarios/visual_contact_shadows.cpp, tests/scenarios/visual_translucent_glass.cpp, tests/scenarios/visual_far_seams.cpp, tests/scenarios/render_frustum_paths.cpp, tests/scenarios/fx_dust_near_eye.cpp, tests/scenarios/visual_lights.cpp, .github/workflows/selfhosted.yml]
paths: [tests/scenarios, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Where a scenario runs follows its tags (`lighting.test-map-where-tests-run`). R = on the runner (the tag in brackets) and on the PC; PC = PC only. Magic and machine visuals: `lighting.test-map-magic-visual`.

| scenario | where | asserts |
|---|---|---|
| `light/torch-room` | R (`world`) | 36 torches are grid sources; level >= 60 between torches, >= 20 in the far corner; rock is 0; 3 m into a dug tunnel >= 20; the lit room is no cave spawn site |
| `light/flare-cave` | R (`world`) | room dark first; a thrown flare rests on the floor; grid level > 100 at it, > 40 at 4 m; after the burn level 0 and no sources |
| `light/pit-sun` | R (`world`) | a cave mouth within 4 km is found; one 6 m pit seen from rim, floor and cave mouth: views only, a person judges |
| `light/particles-cave` | PC | a burst in a sealed room sees sky < 0.2 (> 0.9 above ground); the lit particle shader drew the dust |
| `visual/contact-shadows` | PC | a block's sunlit base is over 5 % darker than open ground; fails with `RAYLIBGAME_CONTACT_SHADOWS=0 RAYLIBGAME_SSAO=0` |
| `visual/translucent-glass` | R (`world`) | glass has its own meshes; opaque triangles unchanged; `Translucent_LastCount() > 0` |
| `visual/far-seams` | PC | under 5 % of sampled frames show 30 or more thin sky pixels under the far ridge |
| `render/frustum-paths` | PC | each of six headings draws under half of 48 creatures and 48 puffs; together they see all |
| `fx/dust-near-eye` | PC | dust 0.3 m from the eye changes under 15 % of the screen; a burst 2 m away still shows |

**Views without checks (PC):** `visual/lamps`, `visual/torch` (tags `visual`, `lights`, `planet`; their asserts were not read), `visual/far-sphere-day`, `visual/far-sphere-night`, `visual/asteroid-night`, `visual/dust-burst`, the `visual/shot-*` set. Held items and icons: `lighting.item-icons-viewmodel`. `visual/art-*` are Art's.

A visual change is not done until its capture was looked at; force the weather and mind exposure in a luminance check (`lighting.gotcha-luminance-checks`).
