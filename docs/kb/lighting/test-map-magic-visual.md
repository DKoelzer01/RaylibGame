---
id: lighting.test-map-magic-visual
title: Test map: magic and machine visual scenarios
kind: test-map
area: lighting
topics: [scenarios, magic, fx, machines, captures]
sources: [tests/scenarios/visual_spellfx.cpp, tests/scenarios/visual_wardfx.cpp, tests/scenarios/visual_spell_windup.cpp, tests/scenarios/visual_ley_glow.cpp, tests/scenarios/visual_siphon_stream.cpp, tests/scenarios/visual_mana_field.cpp, tests/scenarios/visual_machine_states.cpp, tools/ci/known_failures.txt, "#2840", "#2882"]
paths: [tests/scenarios, tools/ci/known_failures.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Tags `magic`, `planet`, `lights`, `machines` are in no runner list, so most of these run on the PC only (`lighting.test-map-where-tests-run`). Rows marked * had their asserts read on staging.

| scenario | where | asserts |
|---|---|---|
| `visual/mana-field` | R (`world`) | shells queued as translucent; expired shells dissolve and are freed; ground and air as before. Failed on the runner until the fade used `SimTime()` (#2840, `lighting.gotcha-gettime-visuals-runner`) |
| `perf/mana-field` | R (`world`) | not read |
| `visual/machine-states` | R (`factory`) | the millstone shows the working look, posed by its clip; a working panel glows brighter than an unpowered one. Known failure on the runner: `.glb` files arrive as LFS pointers (#2882) |
| `visual/spellfx-table` * | PC | every code delivers; a 40-burn volley leaves at most 300 particles; marks and a ring brighten the ground |
| `visual/spellfx` * | PC | burn has particles; unknown code `zz` is ignored; one spell light, uploaded as a local light, brightens the ground by over 4 of 255; `ch`, `he`, `li` emit; the light runs out after 3 s |
| `visual/ward-dome` * | PC | needs `RAYLIBGAME_MAGIC=1` (rune glyphs come from the spell icon atlas). Dome drawn and over 2 of 255 brighter than bare ground; a hit adds one ripple, over 1 brighter, gone after its life; a rune on the drawn ground is over 2 brighter, a trigger over 2 more |
| `visual/spell-windup` | PC | a hornhide spawns; the wind-up ring shows; "the flash is over" at the end |
| `visual/ley-glow` | PC | a strong ley line within 600 m; glow off and on compared (not re-read) |
| `visual/siphon-stream` | PC | needs the mana field (`RAYLIBGAME_MAGIC`); a node within 3 km; a siphon is placed; motes run node to siphon (not re-read) |

**In a spec:** a new magic visual gets a `visual/` scenario with a counter check (`WardFx_DomesDrawn`, `Particles_Count`, `SpellFx_LightCount`) and a luminance difference over a screen box, plus a capture a person looks at. Luminance traps: `lighting.gotcha-luminance-checks`.
