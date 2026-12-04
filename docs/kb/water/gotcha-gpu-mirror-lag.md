---
id: water.gotcha-gpu-mirror-lag
title: GPU mode: the CPU mirror is a dispatch behind, so CPU-side changes can collide
kind: gotcha
area: water
topics: [fluids, gpu, conservation]
sources: [src/engine/fluid.cpp:GpuDelta, resources/compute/fluid_delta.comp, "#840", "#235"]
paths: [src/engine/fluid.cpp, resources/compute/fluid_delta.comp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 fa7f157d water-session
status: reviewed
---
Symptom (#840 (GPU fluid mode deletes water a CPU change adds), closed): a
dam-break fill lost ~1 m^3 of 149 with face flow, ~5% with the column model.

Cause: in GPU mode pours, takes, springs and levelling change the CPU's mirror of the cells and reach the GPU
as deltas (`GpuDelta`, applied by `resources/compute/fluid_delta.comp`). The mirror is at least a dispatch older than
the GPU, so a cell the mirror had room for can be full there; the shader clamped at 255 and dropped the rest.

Fix in place: mode 0 keeps each entry's excess; mode 1 (one thread, list order, deterministic) puts it up the cell's
column into open cells of its kind. Removals clamp at 0.

What to do: a new CPU-side cell change calls `GpuDelta` per changed cell and never assumes the mirror is current; test
volume in both modes (`fluid/mass-ledger`, `fluid/mass-ledger-cpu`).
