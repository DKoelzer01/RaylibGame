---
id: progression.gotcha-belt-drag-input
title: "Belt-tool drag: each input, and the bare wheel lifts the far end during a drag"
kind: gotcha
area: progression
topics: [belts, build-tool, input, tests]
sources: [src/space/belttool.cpp:BeltTool_Update, src/space/belttool.cpp:WheelLift, src/space/belttool.cpp:BeltTool_BenchDrag, src/engine/playerinput.h:Act, src/space/buildtool.h:BuildToolState, src/engine/playerinput.cpp, src/space/hotbar.cpp]
paths: [src/space/belttool.cpp, src/engine/playerinput.h, src/engine/playerinput.cpp, src/space/buildtool.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2 kb-factcheck-progression1-3893
status: draft
---
**Symptom.** You try to drive a belt-tool drag from a headless test, or add another bare-wheel action during a drag. The input devices have no wheel fake, and the bare wheel already has a job during a drag.

**Cause.** The belt-tool drag vocabulary (BeltTool_Update, src/space/belttool.cpp): Act::Primary cancels the drag; Act::Rotate toggles xFirst; Act::Flip toggles reversed; holding Act::Secondary places on release; Ctrl/Alt+wheel toggles beltMode (belts vs the old cell conveyor), cancels the drag and never reaches the drag branch. During a drag the bare wheel IS the height action (#3997 step 2b, #4051): WheelLift moves drag.lift one cell per click, clamped to +-8; the far end's y is LiftEndY() = drag.a.y + drag.lift * 8, and DragEnd projects the view ray onto that plane unless the crosshair is on a machine of that plot. There is still no raise/lower in the Act enum (src/engine/playerinput.h) and no height field in BuildToolState (src/space/buildtool.h), and playerinput.h has gFakeLook / gFakeHeld / gFakeSlot / gFakePressed but no wheel fake: the device path reads `wheel` from `GetMouseWheelMove()` (src/engine/playerinput.cpp). A test can still build a `PlayerInput` with `wheel` set and pass it in (TEST(Hotbar, WheelDoesNotScrollTheHotbarDuringABeltDrag), src/space/hotbar.cpp), but BeltTool_Update also needs a Scene&, player.nearest, AimFloor raycasts and IsKeyDown.

**What to do.** Test belt drags with `BeltTool_BenchDrag` plus `BeltTool_Planned` / `BeltTool_PlannedCheck` from the file's own RAYLIBGAME_UNIT_TESTS block (same file, so the anonymous-namespace drag state is reachable); TubeModePlansATubeRunForTheDragGhost is the working example. For the wheel lift call `WheelLift(1.0f)` / `WheelLift(-1.0f)` directly, set `drag.lift` and `drag.b`, then `Replan()` - TEST(BeltTool, WheelLiftMovesThePlannedEnd) is the working example.
