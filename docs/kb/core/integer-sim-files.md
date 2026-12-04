---
id: core.integer-sim-files
title: The factory's belt, conduit and rotation sim files are integer-only
kind: invariant
area: core
areas: [core, progression]
topics: [determinism, factory, static-checks]
sources: [tools/ci/sim_integer_files.txt, tools/ci/static_checks.sh, "src/engine/beltsim.cpp:TEST(BeltSim, FixedRunMatchesTheGoldenHash)", "#1015"]
paths: [tools/ci/sim_integer_files.txt, tools/ci/static_checks.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
The files listed in `tools/ci/sim_integer_files.txt` may use no `float`, no `double` and no libm (`<cmath>`) outside
their unit-test block. At b5be3c6c these are, under src/engine: `beltsim`, `conduit`, `conduitnet`, `rotation`,
`rotationparts`, `rotationplot` (each .cpp and .h).

Why: the factory thread's state (belts, conduit networks, shaft rotation) must be bit-identical on every machine and
compiler, for multiplayer sync checksums and the golden hashes in game_tests on the Windows and Linux CI legs.

A float input from the world (wind, a wheel's speed) is turned into an integer before it reaches these files
(rotationsources.cpp, per the list's header).

Enforced by static check 7 (tools/ci/static_checks.sh): an **error**, "CI ok" goes red.

If broken without the check: `BeltSim.FixedRunMatchesTheGoldenHash` or the `determinism/state-hash` factory hash
differs between CI legs.
