---
id: lighting.switch-combat-steps
title: RAYLIBGAME_COMBAT1/2/3/4/7=0 and RAYLIBGAME_CREATURES=0: the old paths for A/B
kind: switch
area: lighting
topics: [combat, creatures, env, ab-test]
sources: [src/space/damage.cpp:Combat1_On, src/space/damage.cpp:Combat3_On, src/space/melee.cpp:Combat2_On, src/space/defense.cpp:Combat4_On, src/space/ranged.cpp:Combat7_On, src/space/creatures.cpp:Creatures_On, tests/scenarios/creatures_arena.cpp, tests/scenarios/combat_throw.cpp]
paths: [src/space/damage.cpp, src/space/melee.cpp, src/space/defense.cpp, src/space/ranged.cpp, src/space/creatures.cpp]
confidence: code-verified
supersedes: [lighting.switch-creatures]
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Six switches, all default on, each read once with plain `getenv` (not `EnvFlag`): off only when the first character is `0`.

| variable | off means |
|---|---|
| `RAYLIBGAME_COMBAT1` | damage types, resistances, status effects ignored (`Combat1_On`) |
| `RAYLIBGAME_COMBAT2` | the old one-click hit; no phases (`Combat2_On`) |
| `RAYLIBGAME_COMBAT3` | no poise or stagger (`Combat3_On`) |
| `RAYLIBGAME_COMBAT4` | no parry, dodge, sprint cost or winded state; the wooden shield as before (`Combat4_On`) |
| `RAYLIBGAME_COMBAT7` | no throws, sling or bow (`Combat7_On`); `combat/throw` fails fast with "RAYLIBGAME_COMBAT7=0" |
| `RAYLIBGAME_CREATURES` | hostile and night animals run the code older than the brain (`Creatures_On`) |

No `COMBAT5`, `6` or `8` variable exists.

`creatures/arena-thornback` (brain) and `creatures/arena-thornback-old` (old path) run the same checks: a change to shared attack code in animals.cpp keeps both green.

**Do not:** build features on the off paths. Deleting them is the user's call (asked on #2986; the area session recommends deleting them once the combat steps are playtest-confirmed in develop: each off path doubles the code a change must keep working).
