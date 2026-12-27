---
id: water.switch-fall-trial
title: "RAYLIBGAME_FALL_TRIAL: the S0 fall sheet as white streams with gaps"
kind: switch
area: water
topics: [water, waterfall, env, rendering]
sources: [src/engine/fallstrands.h:TrialOn, src/space/waterfalls.cpp:BakeTrialTile, resources/waterfall.fs:trialSheet, src/engine/s0surface.cpp:Build, tests/scenarios/world_s0_window_draw.cpp, "#6033"]
paths: [src/space/waterfalls.cpp, resources/waterfall.fs, src/engine/fallstrands.h]
confidence: code-verified
supersedes: []
verified: 2026-12-26 ea35d2cb authored
status: draft
---
**Name:** `RAYLIBGAME_FALL_TRIAL`, read once by `fallstrands::TrialOn()`. **Default: off**; only a value starting with `1`
turns it on. It only shows with the S0 window's sheets (`RAYLIBGAME_WATER_S0`).

**On:** the S0 sheets are drawn as white streams with gaps (`waterfall.fs` `trialSheet`, pattern baked in
`waterfalls.cpp`). The flow per metre of lip sets the white's share of the width only up to about 0.6 m^2/s; more water
fills the gaps with clear dark water. The white comes up slowly from 1 m before the lip and the water of a flow that makes a curtain goes over it clear, not thin (the river
is not drawn under the sheet, so a thin lip showed bare rock); looked down on, the first metres are not white. The river's own surface is not continued down under the sheet
past the lip. **Off:** today's sheet.

**Tests that set it:** `world/s0-window-falls` sets `fallstrands::gTrialForce` for one off/on pair at the real fall and
counts changed pixels, and white and dark ones in the middle of the sheet; its other steps run with the switch as the environment has it.
