---
id: space.switch-bodies-file
title: "--bodies <file>: run another system definition"
kind: switch
area: space
topics: [bodies, cli, tests]
sources: [src/space/main.cpp, src/engine/world.cpp:ReloadSystemDef, resources/data/bodies_asteroids.txt, tests/scenarios/frames_ride.cpp]
paths: [src/space/main.cpp, src/engine/world.cpp, resources/data/bodies_asteroids.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b fact-check
status: reviewed
---
**Name:** command line `--bodies <path>`; main.cpp stores it in `worldGen.bodiesPath`. **Default:**
`resources/data/bodies.txt` (Terra, Luna, the ring, three asteroids near it, the star, and a far belt with six named asteroids).

**The other shipped file:** `resources/data/bodies_asteroids.txt`, the old start system: `asteroid planetoid_0
radius=50 position=64,0,0 spin=0` and a loose ring of 7 asteroids (`ring planetoid radius=50 count=7 size=0.5,3
extent=1500 flatten=0.2 maxspin=3`). It has no planet. A scenario asks for it
with `s.args = { "--bodies", "resources/data/bodies_asteroids.txt" };` (tests/scenarios/frames_ride.cpp); `tools/regression.sh` uses it for `--test-orbit` and `--test-ride`.

**On a bad file:** `LoadSystemDef` returns false and logs the errors. At start (no system loaded yet)
`ReloadSystemDef` then runs `LegacySystemDef(8, 50, 1500, 3, {64,0,0})`, a similar asteroid system; on a reload it
keeps the current system. A typo in the path therefore still starts a world: check the log
for "falling back to the built-in start system" (the later "Generating world (... from <path>)" line names the requested
path even then).

Benches that need the planet (`--test-rocket`) refuse an asteroid system: "needs the planet".
