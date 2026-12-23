---
id: water.gotcha-env-flag-styles
title: Water env switches parse their value in several different ways
kind: gotcha
area: water
topics: [env, switches, ab-testing]
sources: [src/engine/envflag.h, src/engine/frames.cpp:Frames_On, src/engine/fluidkernel.h:FluidKernel::Params, src/engine/fluid.cpp:ShutOn, "#751", "CLAUDE.md Build and run", src/space/scenario.cpp:SetEnv]
paths: [src/engine/envflag.h, src/engine/fluid.cpp, src/engine/fluidkernel.h, src/engine/frames.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 kbpilot-w1
status: draft
---
Symptom: an A/B run silently runs the default path. #751 (env switches test only presence): `FLUID_CPU=0` selected the
CPU kernel and sent two investigations the wrong way.

Several styles are in use; read the line before you set a value:
- `EnvFlag("X")`: off when unset, "", "0", "false", "off" (e.g. `RAYLIBGAME_CPU_LOD`, `RAYLIBGAME_FLUID_LOCKSTEP`).
- `EnvFlagOr("X", true)`: on unless set to an off value (`FLUID_COLUMNS`, `RAYLIBGAME_FLUID_PRESSURE`).
- `!(getenv("X") && getenv("X")[0] == '0')`: on unless the value starts with `0`; "off" does **not** turn it off
  (`RAYLIBGAME_WATER_SHUT`, most `RAYLIBGAME_RIVER_*`, `RAYLIBGAME_FRAMES` since F8a #2114, `RAYLIBGAME_AUDIO_V2`).
- `e && e[0] == '1'`: on only when the value starts with `1`; "true" does **not** turn it on (`RAYLIBGAME_MUSIC_SOON`, music.cpp).
- `getenv(...) && atoi(...) == 0` turns it off (`RAYLIBGAME_FLUID_LEVEL`, `RAYLIBGAME_FLUID_GROUPS`): "off" or an empty value also turns it off.

Also: some names have no `RAYLIBGAME_` prefix (`FLUID_COLUMNS`, `FLUID_NOADVECT`; `FLUID_CPU` is gone with the GPU sim, #4907); a typo runs the default
with no warning; most are read once at first use, so a later change does
nothing. A scenario's `s.env` is applied after static init: a switch read at file scope (`FLUID_ADVECT_Q`,
`RAYLIBGAME_STEADY_NET`, `RAYLIBGAME_CPU_LOD`, `RAYLIBGAME_CPU_FAR`, `RAYLIBGAME_CPU_SLOTS`)
ignores it; set those in the process environment. `FLUID_COL_QUARTER` is read at file scope (`Pass::colPair`) and again
on first use in `Substep`/`TickFused`, so setting it from a scenario half-applies it (pass 3 is skipped while `colPair`
still records moves: column flows move nothing); set it only in the process environment.

Do not move a read to file scope if a scenario must be able to set it: a function-local `static` reads it on first use.
