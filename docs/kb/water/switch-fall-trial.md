---
id: water.switch-fall-trial
title: "RAYLIBGAME_FALL_TRIAL: the S0 fall sheet as white streams with gaps"
kind: switch
area: water
topics: [water, waterfall, env, rendering]
sources: [src/engine/fallstrands.h:TrialOn, src/space/waterfalls.cpp:BakeTrialTile, resources/waterfall.fs:trialMain, src/engine/fallstrands.h:TrialSheet, resources/waterfall.vs:main, src/engine/s0surface.cpp:Build, tests/scenarios/world_s0_window_draw.cpp, "#6033"]
paths: [src/space/waterfalls.cpp, resources/waterfall.fs, resources/waterfall.vs, src/engine/fallstrands.h, src/engine/s0surface.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-31 46378fc72 coordinator-17
status: draft
---
**Name:** `RAYLIBGAME_FALL_TRIAL`, read once by `fallstrands::TrialOn()`. **Default: off**; only a value starting with `1`
turns it on. It only shows with the S0 window's sheets (`RAYLIBGAME_WATER_S0`).

**On:** a sheet at least 1.5 m wide with at least 0.2 m^2/s (`fallstrands::TrialSheet`) is drawn as white streams with
gaps (`waterfall.fs` `trialMain`, pattern baked in `waterfalls.cpp`); a thinner or weaker flow keeps the old look (it
has no strands yet). The flow per metre of lip sets the white's share of the width only up to about 0.6 m^2/s; more water
fills the gaps with clear dark water. The river's own surface runs on over the lip (`kTrialApronM`, 0.25 m fallen) and
not below; the sheet's clear water comes over it there, rippled, and darkens further down. Longer than that, the end of
the river's run showed as a thin line. Looked down on, the first metres have little white. Light and fog are worked out
per vertex, so that the falls pass stays cheap. Up to 18 m from the eye (gone from 35 m) a fine grain breaks the streams
up and a second, dimmer layer of streams shows 0.45 m behind them. Over the last 1.6 m above the pool the sheet churns
into dense white. The sheet writes its opacity into the frame's alpha (translucent coverage, as glass): contact shadows are worked
out from depth after the water, and without it those of the lip's ground behind were painted over the sheet as a
dotted dark line. Alpha writes are held from then to the translucent pass (`SceneTarget_HoldCoverage`), so that opaque
things drawn after the falls keep theirs on pixels no sheet covers (over a sheet they keep the sheet's coverage). The lip's path is rounded
as water leaving at 2.2 m/s (`kTrialLipMps`). Towards a side the clear water thins out in ragged threads. The S0 water
tiles are not stencil-claimed against each other (`s0surface.cpp` `Pass::draw`): claimed, the pool drawn first took the
lip water's pixels and from above the sheet and the pool showed there as a panel with ruled edges. A diagonal lip drops
over two faces of each column: the one-column sheets at right angles to a trial sheet beside them are marked `Sheet::covered` and are not drawn,
nor is water under them (`fallstrands.cpp` `Build`). The river's run past the lip comes up from nothing over
`kTrialApronEndColumns` (2) from a sheet's side: at full width it stood out as a tongue. **Off:** today's sheet.

**Tests that set it:** `world/s0-window-falls` sets `fallstrands::gTrialForce` for one off/on pair at the real fall and
counts changed pixels, and white and dark ones in the middle of the sheet; its other steps run with the switch as the environment has it.
