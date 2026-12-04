---
id: lighting.test-map-combat-creatures
title: Test map: combat, creature and tool scenarios
kind: test-map
area: lighting
topics: [scenarios, combat, creatures, runner]
sources: [tests/scenarios/combat_spell_bolt.cpp, tests/scenarios/combat_proj_bounce.cpp, tests/scenarios/creatures_ooze.cpp, tests/scenarios/creatures_sentinel.cpp, tests/scenarios/combat_melee.cpp, tests/scenarios/combat_poise.cpp, tests/scenarios/combat_parry_dodge.cpp, tests/scenarios/combat_throw.cpp, tests/scenarios/combat_damage_types.cpp, tests/scenarios/creatures_arena.cpp, tests/scenarios/creatures_spawn.cpp, tests/scenarios/tools_composed_convert.cpp, tools/ci/known_failures.txt]
paths: [tests/scenarios, tools/ci/known_failures.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Tags `combat` and `creatures` run headless on the deweyserver runner (`selfhosted.yml`; read with `ci_summary`). Every name exists as a `SCENARIO("...")` on staging. Asserts of rows marked * were read; the rest come from file comments.

| scenario | asserts |
|---|---|
| `combat/melee` * | a swing starts; contact inside the hit window; lock-on toggles |
| `combat/poise` * | two hits do not stagger, the third does; still staggered at 0.5 s, over later |
| `combat/parry-dodge` * | a timed tap parries (PARRY bar shown, gone on success); a late one blocks |
| `combat/damage-types` * | each type brings its effect; the player is poisoned and cured |
| `combat/throw`, `combat/projectile-wall`, `combat/bow-arc`, `combat/arrow-recover` | one file (combat_throw.cpp): a throw hurts the dummy, a wall stops a shot, the bow's arc; `combat/throw` fails fast with "RAYLIBGAME_COMBAT7=0" * |
| `combat/proj-bounce` * (also `magic`, `planet`) | a shot lives after a bounce, then ends |
| `combat/spell-bolt` * (also `magic`, `visual`, `planet`) | rows `spell_bolt_fire`, `spell_bolt_frost` load with the bolt look |
| `combat/weapons-composed` * | a bronze sword is crafted, its head is bronze, it fights as a sword |
| `tools/composed-convert` * (tag `world`, not `combat`) | an old tool converts; save and load keeps the record; an icon per head |
| `creatures/arena-thornback`, `-thornback-old` * | brain and old code alike: charge from 8 m, hit for 8, 1.6-4 s between rams, gives up at 40 m |
| `creatures/arena-lurker`, `creatures/lurker-ceiling` | clings, drops on the player |
| `creatures/arena-miner`, `creatures/miner-turn` | asleep until woken, then strikes |
| `creatures/arena-ooze` *, `-scavenger`, `-sentinel` * | a split ooze keeps "the same ore"; the scavenger takes the pile; the sentinel: no bleed from a heavy slash, no poison from a bite |
| `creatures/cave-spawn`, `creatures/cave-spawn-region` (also `caves`) | spawns in a dark chamber by the rules |
| `creatures/flee-threat` | not read |

**Known failures (tools/ci/known_failures.txt; do not re-diagnose):** `creatures/arena-scavenger` (the thief sometimes never takes the pile, #2601); `perf/creatures-crowd` and `-200` (loading-screen timeout on a loaded runner, #2586); join-test creature lines (#1421, UI/UX). Entries carry an "until" date: read the file for the current list.
