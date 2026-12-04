---
id: lighting.translucent-queue
title: The translucent queue: sorted blended surfaces after the opaque world
kind: subsystem
area: lighting
topics: [rendering, translucency, blending, magic]
sources: [src/engine/translucent.h:Translucent_Submit, src/engine/scene.cpp:Scene::drawScene, src/engine/scenetarget.h:SceneTarget_ClearCoverage, "#2581", "docs/notes/decisions.md Translucent ground 2026-11-30"]
paths: [src/engine/translucent.cpp, src/engine/translucent.h, src/engine/scene.cpp]
confidence: code-verified
supersedes: [lighting.switch-translucent]
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
Blended surfaces (glass, the mana field) are not drawn where they are met in the frame. They are queued and drawn once, sorted, after everything opaque (#2581, src/engine/translucent.*).

**API.** `Translucent_Enabled()`, `Translucent_Submit(distanceSq, draw)`, `Translucent_Pending()`, `Translucent_Flush()`, `Translucent_FrontPass()`, `Translucent_LastCount()`, `Translucent_SortOrder`.

**Flush.** `Scene::drawScene` calls `Translucent_Flush()` after the water pass, `onDraw3D` and `ArtDraw_Flush`, and before `onDraw3DLate`. Items are drawn far to near (ties keep submit order). State for each: depth test on, depth write off, premultiplied blend (ONE, ONE_MINUS_SRC_ALPHA). Each item's `draw` runs twice: back faces, then front faces (`Translucent_FrontPass()` is true in the second call; lines and other unculled geometry draw only then, or they blend twice). The callback binds its own shader and lighting.

**Coverage.** When anything is pending, `SceneTarget_ClearCoverage()` runs first: the target's alpha then records translucent coverage for the composite's AO (comment in `Scene::drawScene`). `RAYLIBGAME_TRANSLUCENT_COVERAGE=0` skips it (A/B).

**Switch:** `RAYLIBGAME_TRANSLUCENT=0` makes `Translucent_Enabled()` false: nothing is queued and glass and mana-field surfaces draw opaque in the normal passes, as before #2581. Default on: unset or empty is on; otherwise it is read through `EnvFlag` (`0`, `false`, `off` are off). `_COVERAGE` parses the same way. Code that submits checks `Translucent_Enabled()` and keeps an opaque fallback; `visual/mana-field` checks its shells only when it is on, and expects no shells when off. Use the switch to A/B a sorting or blending problem and to measure the queue's cost.

**Users today:** glass parts (their own meshes) and mana-field shells of terrain nodes (`SubmitTranslucentGround` in world.cpp). Blend art models and ghosts are planned, not built.

**Writing a new translucent thing:**
- Submit every frame with the squared distance from the camera to the item.
- Output premultiplied colour (rgb already times alpha).
- Do not write depth.
- A scenario that checks it asserts `Translucent_LastCount() > 0`.

**Ruling:** a translucent terrain material only fills air; it never reshapes or re-materials the real ground it touches (`lighting.decision-render-rulings`).

**Tests:** unit `Translucent.FlushOrderIsFarToNearAndStableForTies`; scenarios `visual/translucent-glass`, `visual/mana-field`.

**Do not:** draw a blended surface directly from `onDraw3D`: it sorts wrongly against water and other blended surfaces.
