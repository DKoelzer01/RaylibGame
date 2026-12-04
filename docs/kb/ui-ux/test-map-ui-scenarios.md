---
id: ui-ux.test-map-ui-scenarios
title: What each ui/* scenario asserts
kind: test-map
area: ui-ux
topics: [ui, testing, scenarios]
sources: [tests/scenarios/ui_aim_creature.cpp, tests/scenarios/ui_cancel_load.cpp, tests/scenarios/ui_catalog_slots.cpp, tests/scenarios/ui_chat_history.cpp, tests/scenarios/ui_frame_cap.cpp, tests/scenarios/ui_interface_size.cpp, tests/scenarios/ui_join_field.cpp, tests/scenarios/ui_quest_tier_popup.cpp, tests/scenarios/ui_shader_progress.cpp, tests/scenarios/ui_status_bar.cpp, tests/scenarios/ui_tab_loading.cpp, tests/scenarios/ui_trace_log.cpp, tests/scenarios/ui_map_live.cpp, tests/scenarios/ui_pause_grass.cpp, tests/scenarios/ui_spell_editor.cpp]
paths: [tests/scenarios]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
Files `tests/scenarios/ui_<name>.cpp`; tags `world, ui` unless noted.

- `ui/aim-creature` (#1564; tag `creatures`): aimed at a hornhide, `Animals_Aiming()` is true and no ground is aimed; beside it, the reverse.
- `ui/cancel-load` (#2249; wall clock): a confirmed Cancel on the loading screen (`LoadCancel_Inject`, `gMenuRequest`) unloads the world and writes no save; a join cancels to Offline within 5 s; the next load opens.
- `ui/catalog-slots` (#887): Catalog and Inventory slots are the same size at interface size 1.0 and 1.5.
- `ui/chat-history` (#1563): three submitted lines give 6 history lines above the open line.
- `ui/frame-cap` (#1624): `fpsCap` 0, 500, 144 become `FramePacer_Target()` after `Settings_Apply`. Checks nothing headless.
- `ui/interface-size` (#1153): `uiScale` 0, 0.75, 1.0, 1.25, 1.5 apply live; 0 equals Auto.
- `ui/join-field` (#2238): Ctrl+A, Backspace, Ctrl+V, Ctrl+Backspace in menu fields; limits 64 (address), 10 digits (seed), 40 (save name).
- `ui/quest-tier-popup` (#1558): every tier's pop-out lies inside the screen.
- `ui/shader-progress` (#2240; env `RAYLIBGAME_COLD_SHADERS=1`): the progress bar shows, holds, fades; SKIP check when nothing compiles in the background.
- `ui/status-bar` (#1777): timed effects drain with sim time, end on time, re-add without a duplicate, remove at once.
- `ui/tab-loading` (#2369): Inventory and Map presses during a loading screen open nothing; one press after it opens the window.
- `ui/trace-log` (#2245; wall clock, `--log-level trace`): raylib, shader, frame and menu-key lines appear at trace only.
- `ui/map-live` (#1795; nightly; known failure #2423): a turned plot's parts, a pit and poured water show on both maps in place and colour.
- `ui/pause-grass` (#511; tags `ui, visual, planet`): no pixel moves and no clock advances while paused.
- `ui/spell-editor` (#2598; tags `world, ui, magic`; magic env): the tab opens untruncated; model calls build a spell (wrong-type wire and loop refused); Inscribe stores it; a cast hurts a hornhide.
