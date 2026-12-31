---
id: progression.test-map-research-magic
title: Scenarios that guard research and magic crafting
kind: test-map
area: progression
topics: [tests, scenarios, research, magic, alchemy]
sources: [tests/scenarios/research_labs.cpp, tests/scenarios/magic_machines.cpp, tests/scenarios/magic_alchemy.cpp, tests/scenarios/magic_mixer.cpp, tests/scenarios/magic_mixer_pipes.cpp, tests/scenarios/magic_transmute.cpp, tests/scenarios/magic_chamber.cpp, tests/scenarios/magic_tome_gate.cpp, tests/scenarios/magic_tome_join.cpp, tools/ci/scenario_owners.txt]
paths: [tests/scenarios/, tools/ci/scenario_owners.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dbbcdab67 kbp3-g2
status: reviewed
---
Asserts from file headers. Magic scenarios need `RAYLIBGAME_MAGIC` on; all run in the sandbox.

| scenario | asserts |
|---|---|
| `research/labs` | with a small test node table: one LV lab finishes a 4-unit tier 3 node from steam packs; two labs finish an 8-unit node in about the same time; an LV lab never starts a tier 5 node and keeps its packs |
| `magic/machines` | a siphon on the nearest ley node fills jars with the node's kind; a mana dynamo burns a jar |
| `magic/alchemy` | a distillery boils eggs into Life essence; a pipe run fills a tank; a second tank of Fire on the run makes it refuse; a cauldron brews the cleansing draught (lifts 15 burden once a day) |
| `magic/mixer` | Fire and Frost cancel into Aether: 8 of each in, 2 x 8 x the cancel rate out (`Mana_CombineMeasures`) |
| `magic/mixer-pipes` | essence reaches the mixer and leaves the infusion coil through pipe runs (`Alchemy_Update`); the coil's Aether from quartz arrives in a tank |
| `magic/transmute` | circle, no power: 10 stone and 4 Aether make 2 dirt and use all of both (400 permille) |
| `magic/chamber` | MV chamber: 6 stone and 4 Aether make 2 dirt (850 permille) |
| `magic/tome-gate` | a machine and a recipe a tome page lists are locked until the team wrote the page; creative mode and ordinary items stay free |
| `magic/tome-join` | a page a joined client writes lands in the host team tome; a missing prerequisite changes nothing; a late joiner gets both pages |

**Stale comment:** `research_labs.cpp`'s header says nothing is gated by research yet; the gate exists
(`progression.research-and-gate`).

**Same prefix, not covered here** (26): `magic/shrine`, `magic/mana-conjure`, `magic/conjure-tint`,
`magic/quest-jar-brew`, `magic/ritual`, `magic/aim-preview`, `magic/burden-shade`, `magic/focus-inscribe`,
`magic/focus-book-sweep`, `magic/glyph-forbidden`, `magic/glyph-window`, `magic/spell-cast`, `-deck`, `-refund`,
`-bench`, `-bolt`, `-bolt-wall`, `-bolt-join`, `-bolt-bench`, `-bounce`, `-burst`, `-pulse`, `-join`, `-join-gated`,
`-heal-other`, `-pvp`. `tools/ci/scenario_owners.txt` routes every `magic/` failure to Progression.

Unit suites: `progression.test-map-research-magic-unit`.
