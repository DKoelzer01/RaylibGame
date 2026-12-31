---
id: progression.invariant-integer-sim-files
title: The listed sim files use integers only
kind: invariant
area: progression
topics: [determinism, factory, ci]
sources: [tools/ci/sim_integer_files.txt, tools/ci/static_checks.sh]
paths: [tools/ci/sim_integer_files.txt, src/engine/beltsim.cpp, src/engine/conduit.cpp, src/engine/conduitnet.cpp, src/engine/rotation.cpp, src/engine/rotationparts.cpp, src/engine/rotationplot.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d9 kbp2-g1
status: reviewed
---
The files in `tools/ci/sim_integer_files.txt` contain no `float`, no `double` and no `<cmath>` / `<math.h>` before their
`#ifdef RAYLIBGAME_UNIT_TESTS` line. On staging the list is `beltsim`, `conduit`, `conduitnet`, `pipetank`,
`pipetanknet`, `rotation`, `rotationparts`, `rotationplot`, `tubesim`, `signalsim`, `wirenet` (`.cpp` and `.h`, all in
`src/engine/`). Static check 7 in `tools/ci/static_checks.sh`
enforces it.

`src/engine/factory.cpp` is **not** on the list: it uses floats for views, timing and parsing ("0.25%"), but machine
state (progress, energy, stacks, carries) is integer.

**Why.** Host, client replica and every worker order must reach the same state; float results can differ by compiler
and platform.

**If broken:** CI's static check fails; if the check is bypassed, a client's belt replica can mismatch the host's
`Belt_PlotChecksum` (it resyncs), and golden hashes can differ between the Windows and Linux CI legs.

World floats (river speed, wind) are turned into integers in `rotationsources.cpp` before they reach the sim.
