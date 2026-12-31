---
id: water.contract-steady-bench-mass-units
title: Steady-bench mass check compares exact integer fill units, the m^3 print hides unit deltas
kind: contract
area: water
topics: [fluids, benches, testing]
sources: [src/engine/fluid.cpp:BenchVolume, src/engine/fluid.cpp:RunSteadyBench, src/engine/waterfield.h:WaterField::CellVolume, src/space/main.cpp, "#4166"]
paths: [src/engine/fluid.cpp, src/engine/fluid.h, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck-water2
status: draft
---
The steady-bench conservation verdict compares exact integer fill units, never cubic meters. BenchVolume (fluid.cpp) sums every brick's fill bytes of a site into a long long. RunSteadyBench (fluid.cpp) records start and end with it per repeat and fails massOk when end != start: non-steady repeats are exact, steady repeats tolerate up to 5% drift. The m^3 values are display-only: volumeStart/volumeEnd are units * WaterField::CellVolume() / 255.0, printed with %.3f by main.cpp, and one fill unit is CellVolume()/255 m^3, so a loss of a few units can print 224 m^3 -> 224 m^3 while massOk is false (#4166). The canal/river/steady bench line also prints the integer totals (unitsStart -> unitsEnd) and, for a failed non-steady run, the first tick the total moved; the --bench-fluid-cpu and asleep lines print m^3 only. When debugging bench mass loss, compare BenchVolume integers across ticks and repeats; never read unit-level deltas off the m^3 print. Evaporation cannot fire during a bench run (water.subsystem-cpu-bench-harness), so a non-steady delta is a conservation defect.
