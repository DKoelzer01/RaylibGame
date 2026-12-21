---
id: lighting.gotcha-default-on-env-switches
title: "Default-on render switches use EnvFlagOr: unset gives on, 0/false/off turn them off"
kind: gotcha
area: lighting
topics: [env, render]
sources: [src/engine/envflag.h:EnvFlagOr, src/engine/scene.cpp, src/engine/wind.cpp, src/engine/scenetarget.cpp, src/engine/skyphys.cpp, "#3042"]
paths: [src/engine/envflag.h, src/engine/scene.cpp, src/engine/wind.cpp, src/engine/scenetarget.cpp, src/engine/skyphys.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-21 1b14ecd7 kb-review
status: draft
---
The ten default-on render switches — WIDE_SHADOWS and WATER_SSR (scene.cpp), HDR, HIZ, CONTACT_SHADOWS, SSAO, AUTO_EXPOSURE and BLOOM (scenetarget.cpp), WIND (wind.cpp) and SKY_PHYS (skyphys.cpp) — are read with `EnvFlagOr(name, true)` (src/engine/envflag.h): unset or empty gives the default (on); "0", "false" or "off" turn the switch off; any other value turns it on. `EnvFlag` is the helper for default-off switches. Use `EnvFlagOr` in new default-on code. (#3042 changed the read from `e[0] != '0'`, which left "off" and "false" on.)
