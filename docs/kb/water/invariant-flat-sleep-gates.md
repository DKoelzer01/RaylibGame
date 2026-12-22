---
id: water.invariant-flat-sleep-gates
title: Flat sleep (FlatSleepDue) has four gates; a rippling or trickling brick never flat-sleeps
kind: invariant
area: water
topics: [fluids, sleep, flatness, settle]
sources: [src/engine/fluid.cpp:FlatSleepDue, src/engine/fluid.cpp:publishBrick, src/engine/fluid.cpp:Touch, "#2762", "#3437", "#680", "#968"]
paths: [src/engine/fluid.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 ede4e5f6 kb-water-sleep-3893i
status: draft
---
`FlatSleepDue` (fluid.cpp, #2762; behind `FlatSleepOn` / `RAYLIBGAME_FLUID_FLATSLEEP`, on by default) sleeps an awake brick by flatness alone only when all four gates pass, and `publishBrick` runs it before the settle window:
1. every wet column's surface (top wet cell's row * 255 + ground share + fill, integers only so CPU and GPU agree, #968) lies within `kFlatDiff` of every other's; a dry brick or a rippled surface fails and resets the streak (`flatSince = -1`);
2. the surface has been flat for `kFlatSleepSteps` consecutive sim steps;
3. a current is published (`colFlow` not empty - a trickle cannot be told from a pond otherwise, #3437) and its mean nonzero-column net current is below `kSteadyNet`: a stream keeps running;
4. the brick's water volume is within 2 mm over its area of the volume recorded at the settle window's start (`checkVol`, the same tolerance the window's `volumeHeld` uses): a drain keeps running (#680).

Inside `FlatSleepDue` only gate 1 resets the streak; gates 2-4 defer without resetting. Outside it, `Touch` (an edit or neighbour wake), a brick that is no longer active, and a flat sleep itself also set `flatSince = -1`. So a lake rippling above `kFlatDiff` never flat-sleeps (it can still settle-sleep: drift within `kSettleDiff`, volume held, no current - `water.invariant-cpu-settle-net-current`), and a gentle current below `kSteadyNet` with a flat surface sleeps rather than staying steady (steady needs net current at least `kSteadyNet` once a current is published). The constants live at the top of fluid.cpp; read the formulas there, never pin numbers. Tests: suite `FluidFlatSleep` in fluid.cpp.
