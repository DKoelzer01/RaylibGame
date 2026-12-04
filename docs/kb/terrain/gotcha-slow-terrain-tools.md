---
id: terrain.gotcha-slow-terrain-tools
title: Terrain tools that outlast their timeout
kind: gotcha
area: terrain
topics: [tools, benches, timeouts]
sources: [src/space/main.cpp, "docs/notes/testing.md", "#387", C:/Users/dewey/RaylibGame-terrain/build/session-handoff.md]
paths: [src/space/main.cpp]
confidence: session-claim
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
- `--cave-stats R [D]` samples the caves within R m of the start (columns every 2 m, samples every 0.5 m). At -O1
  (agent and sandbox builds) R 150 with D 600 took over 300 s on the sandbox and `--cave-islands 800` about 110 s;
  R 60 D 600 is the quick form (Terrain session, 2026-11-28; `--cave-stats 400` "over 100 s" has no record). The
  scenario `caves/islands` takes 200-530 s on the runner. Size the timeout to R.
- `--cave-stats`, `--cave-islands` and the other bench tools need `--bench 1` to create the world.
- `RAYLIBGAME_GPU_VERIFY_ALL=1` checks every block against the CPU: about 20 FPS (unverified).
- Under a debugger the Windows debug heap made chunk builds about 26x slower (#387): set `_NO_DEBUG_HEAP=1` or do
  not time under gdb.
- A run that prints no result line is not a pass: a sandbox `--test-terrain-gpu` run once exited 1 without a
  "bench: terrain gpu" line (session-claim). Gate on the exit code and on the PASS lines.

Timing numbers need a -O3 build and a quiet slot.
