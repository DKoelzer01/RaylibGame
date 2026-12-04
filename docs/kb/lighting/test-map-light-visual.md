---
id: lighting.test-map-light-visual
title: Test map: light, visual, fx and render scenarios
kind: test-map
area: lighting
topics: [scenarios, rendering, lights, captures]
sources: [tests/scenarios/light_torch_room.cpp, tests/scenarios/light_flare_cave.cpp, tests/scenarios/light_particles_cave.cpp, tests/scenarios/light_pit_sun.cpp, tests/scenarios/visual_contact_shadows.cpp, tests/scenarios/visual_translucent_glass.cpp, tests/scenarios/visual_mana_field.cpp, tests/scenarios/visual_far_seams.cpp, tests/scenarios/render_frustum_paths.cpp, tests/scenarios/fx_dust_near_eye.cpp, tests/scenarios/visual_spellfx.cpp, tests/scenarios/visual_machine_states.cpp, .github/workflows/selfhosted.yml, tools/ci/static_checks.sh]
paths: [tests/scenarios, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c lighting-verify
status: draft
---
**Where they run is decided by tags, not by the name.** A scenario with a tag from the runner's lists (`world`, `factory`, `creatures`, `combat`, ...) runs on the runner (GPU through EGL; `visual/`, `light/` and `perf/` names are drawn even in no-render tiers). One with only local tags (`visual`, `light`, `fx`, `perf`) runs on the PC (machine slot, `capture` skill). R = runner, PC = PC only.

| scenario | where | asserts |
|---|---|---|
| `light/torch-room` | R (`world`) | 36 torches are grid sources; level >= 60 between torches, >= 20 in the far corner; rock and the surface above are 0; 3 m into a dug tunnel >= 20; the lit room is no cave spawn site |
| `light/flare-cave` | R | dark before; grid level > 100 at the resting flare, > 40 at 4 m; dark and no sources after the burn |
| `light/pit-sun` | R | views only (pits, a shaft, a cave mouth): a person judges |
| `light/particles-cave` | PC | a burst in a sealed room sees sky < 0.2 (> 0.9 outside); the lit particle shader drew it |
| `visual/contact-shadows` | PC | a block's sunlit base is over 5 % darker than open ground; fails with `RAYLIBGAME_CONTACT_SHADOWS=0 RAYLIBGAME_SSAO=0` |
| `visual/translucent-glass` | R (`world`) | glass has its own meshes; opaque triangles unchanged; `Translucent_LastCount() > 0` |
| `visual/mana-field` | R (`world`) | shells queued as translucent; expired shells dissolve and are freed; ground and air as before |
| `visual/far-seams` | PC | under 5 % of sampled frames show 30 or more thin sky pixels under the far ridge |
| `render/frustum-paths` | PC | each of six headings draws under half of 48 creatures and 48 puffs; together they see all |
| `fx/dust-near-eye` | PC | dust 0.3 m from the eye changes under 15 % of the screen; a burst 2 m away still shows |
| `visual/spellfx-table` | PC | every code delivers; marks counted; 40 burns in a frame give 100-300 particles; a ring brightens the ground |
| `visual/spellfx` | PC | unknown code `zz` ignored; a spell light brightens the ground, then "dark again" |
| `visual/machine-states` | R (`factory`) | the millstone shows the working look, posed by its clip; a working panel glows brighter than an unpowered one |

**Views without checks:** `visual/far-sphere-day`, `visual/far-sphere-night`, `visual/asteroid-night`, `visual/dust-burst`, the `visual/shot-*` set.

**Not listed:** more `visual/*` views (lamps, torch, held items, spell wind-up, ward dome, ley glow, siphon stream), `perf/mana-field` (R) and `visual/art-*` (Art). A visual change is not done until its capture was looked at.
