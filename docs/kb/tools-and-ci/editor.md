---
id: tools-and-ci.editor
title: The engine editor (editor.exe) - a design, no code yet
kind: subsystem
area: tools-and-ci
topics: [editor, design, art, imgui]
sources: [docs/notes/editor-design.md, "decisions.md 2026-11-29 (art and content)", tools/ci/engine_boundary.sh, "#2455", "#2457", "#2450", "#2453"]
paths: [docs/notes/editor-design.md, CMakeLists.txt, tools/ci/engine_boundary.sh]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
**State on staging: nothing is built.** There is no `src/editor` folder and no `RAYLIBGAME_EDITOR` option in
`CMakeLists.txt` (code_grep). ImGui and rlImGui are already vendored and linked into the `engine` library, which
the game's debug UI uses. The only artefacts are `docs/notes/editor-design.md` (merged
through PR #2569) and static check 14, which already forbids `src/engine` from including `src/editor`. Issue #2455
(engine editor v1) is open and last in the Tools and CI queue.

**The design, in short** (`docs/notes/editor-design.md`):
- A second executable, `editor.exe`, on the engine static library, with ImGui, behind the CMake option
  `-DRAYLIBGAME_EDITOR=ON`; the default is OFF.
- v1 scope: asset browser, model viewer with the game's lighting, prefab and scene placement, hot reload.
- It reuses what the game has (the design names the art model loader, the model registry
  `resources/data/models.txt`, the art draw path and the debug UI); these names are from the design, not re-checked (unverified).
- New text formats in `resources/data/`: `prefabs.txt` and `scenes.txt`.
- Verification: unit tests for each parser; `editor.exe --selftest` loads every model, prefab and scene and exits
  non-zero on error; that is the one editor check CI would run, in its own build job.
- Milestones, each a small PR: (1) the CMake option and a window previewing one `.glb`; (2) asset browser, stats,
  budgets, `--selftest`; (3) prefab and scene parsers (tests first), placement UI, undo, save; (4) hot reload and an
  artists' how-to.

**Hard rules (user, 2026-11-29):** `game.exe` is untouched; the editor never changes game timing, tests or CI tiers;
a build without the editor is the default.

**Ownership (decisions.md, art and content, #2450):** Tools and CI owns the editor (#2455) and the engine boundary
check (#2457); Art owns assets and budgets.

**Open questions in the design** (each has a recommendation, none ruled on as far as the sources show): whether the
renderer runs without a planet (recommended: a sandbox body); who consumes prefabs first; boundary work before
milestone 3; the budget numbers (GUESS until Art sets them, #2453).

For a spec writer: any editor task today starts at milestone 1. Do not write a spec that assumes editor files,
an `editor` target, or `prefabs.txt` exist.

Do not: add editor code to the `game` target; put editor-only code in `src/engine` behind an `#ifdef` to
dodge the boundary check.
