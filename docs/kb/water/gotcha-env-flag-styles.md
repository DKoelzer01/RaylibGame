---
id: water.gotcha-env-flag-styles
title: Water env switches parse their value four different ways
kind: gotcha
area: water
topics: [env, switches, ab-testing]
sources: [src/engine/envflag.h, src/engine/frames.cpp:Frames_On, src/engine/fluidkernel.h:FluidKernel::Params, src/engine/fluid.cpp:ShutOn, "#751", "CLAUDE.md Build and run", "src/engine/fluidkernel.cpp:Pass::colPair"]
paths: [src/engine/envflag.h, src/engine/fluid.cpp, src/engine/fluidkernel.h, src/engine/frames.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kb-cards-water-batch2-3893c
status: draft
---
Symptom: an A/B run silently runs the default path. #751 (env switches test only presence): `FLUID_CPU=0` selected the
CPU kernel and sent two investigations the wrong way.

Four styles are in use; read the line before you set a value:
- `EnvFlag("X")`: off when unset, "", "0", "false", "off" (e.g. `FLUID_CPU`, `RAYLIBGAME_FLUID_LOCKSTEP`).
- `EnvFlagOr("X", true)`: on unless set to an off value (`FLUID_COLUMNS`, `RAYLIBGAME_FLUID_PRESSURE`).
- `!(getenv("X") && getenv("X")[0] == '0')`: on unless the value starts with `0`; "off" does **not** turn it off
  (`RAYLIBGAME_WATER_SHUT`, most `RAYLIBGAME_RIVER_*`, `RAYLIBGAME_FRAMES` since F8a #2114, `RAYLIBGAME_AUDIO_V2`).
- `e && e[0] == '1'`: on only when the value starts with `1`; "true" does **not** turn it on (`RAYLIBGAME_MUSIC_SOON`, music.cpp).

Also: some names have no `RAYLIBGAME_` prefix (`FLUID_CPU`, `FLUID_COLUMNS`, `FLUID_NOADVECT`); a typo runs the default
with no warning; most are read once at first use, so a later change does
nothing. In a scenario set them in `s.env`.

A function-local `static const bool x = EnvFlag("X")` inside a per-cell function still runs the thread-safe-initialisation guard check on every call - the static caches the value, not the check. `Pass::colPair` (fluidkernel.cpp) reads FLUID_ADVECT_Q and FLUID_COL_QUARTER that way. Hoist such reads to file scope so they happen once at load; precedent: the file-scope `static const bool columns = EnvFlagOr("FLUID_COLUMNS", true)` (fluid.cpp). EnvFlag is inline in envflag.h, visible wherever fluidkernel.h is included.
