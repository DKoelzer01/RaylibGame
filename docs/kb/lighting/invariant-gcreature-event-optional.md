---
id: lighting.invariant-gcreature-event-optional
title: gCreatureEvent is optional: creature fx paths are no-ops in unit tests
kind: invariant
area: lighting
topics: [combat, creatures, tests]
sources: [src/space/creatures.h:gCreatureEvent, src/space/creatures.cpp:Creature_Event]
paths: [src/space/creatures.h, src/space/creatures.cpp, src/space/creaturesounds.cpp, src/space/animals.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 Lighting and Graphics
status: draft
---
`gCreatureEvent` (src/space/creatures.h: an inline `std::function<void(species, CreatureEvent, body, local, sound)>`) is the host-installed fx hook. `Creature_Event` (src/space/creatures.cpp) calls it only under `if (gCreatureEvent)`, and nothing in tests/ ever sets it: every path through the hook (the creature sounds for idle, alert, telegraph, hurt and death) is a no-op in headless gtest runs, so tests need no audio session. `Creature_Event` still bumps its own per-event counter first, which tests can read.

**Contract for new fx.** Fire a new creature effect through `Creature_Event` (src/space/animals.cpp calls it), never the hook directly. The game wires the hook in src/space/creaturesounds.cpp, chaining an existing hook rather than replacing it. Related: lighting.creatures-brain, lighting.recipe-combat-test-setup.
