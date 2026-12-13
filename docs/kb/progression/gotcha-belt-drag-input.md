---
id: progression.gotcha-belt-drag-input
title: Belt-tool drag: what each input does, there is no height action anywhere, and wheel cannot be faked headless
kind: gotcha
area: progression
topics: [belts, build-tool, input, tests]
sources: [src/space/belttool.cpp:BeltTool_Update, src/space/belttool.cpp:BeltTool_BenchDrag, src/engine/playerinput.h:Act, src/space/buildtool.h:BuildToolState, src/engine/playerinput.cpp]
paths: [src/space/belttool.cpp, src/engine/playerinput.h, src/engine/playerinput.cpp, src/space/buildtool.h]
confidence: code-verified
supersedes: []
verified: 2026-12-13 b992aa01 p2-3893-batch3
status: draft
---
**Symptom.** You want a belt raise/lower input to reuse, or you try to drive a belt-tool drag from a headless test. Neither exists as it stands.

**Cause.** There is no height action anywhere: the `Act` enum (src/engine/playerinput.h) has no raise/lower and `BuildToolState` (src/space/buildtool.h) has no height field - build-tool height is raycast/aim-driven. The belt-tool drag vocabulary (BeltTool_Update, src/space/belttool.cpp): Act::Primary cancels the drag; Act::Rotate toggles xFirst; Act::Flip toggles reversed; holding Act::Secondary places on release; Ctrl/Alt+wheel toggles beltMode (belt vs tube) and the bare wheel is read only under that guard. DragEnd projects the far end onto drag.a's floor plane (out.y = drag.a.y) unless the crosshair is on a machine of that plot, so off a machine drag.b.y always equals drag.a.y. And the wheel cannot be faked: PlayerInput carries gFakeLook / gFakeHeld / gFakeSlot / gFakePressed but no wheel fake - `wheel` comes from `GetMouseWheelMove()` (src/engine/playerinput.cpp) - and BeltTool_Update also needs a Scene&, player.nearest, AimFloor raycasts and IsKeyDown.

**What to do.** Test belt drags with `BeltTool_BenchDrag` plus `BeltTool_Planned` / `BeltTool_PlannedCheck` (src/space/belttool.cpp) from the file's own RAYLIBGAME_UNIT_TESTS block (same file, so the anonymous-namespace drag state is reachable); the unit test TubeModePlansATubeRunForTheDragGhost in that block is the working example.
