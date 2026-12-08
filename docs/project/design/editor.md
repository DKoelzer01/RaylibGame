# Engine editor

State: Designed (features.md, 2026-12-08). Area: tools-and-ci (Art and Infrastructure collaborate).
Flag: - (planned CMake option `-DRAYLIBGAME_EDITOR=ON`, default off). Tracking: #2455 (engine editor v1).

Sources (condensed here on 2026-12-08; the original stays where it is):
- docs/notes/editor-design.md (the full design, draft for review, written 2026-11-29): read it for details
- #2455 (engine editor v1) issue title and state
- docs/notes/decisions.md, "Art overhaul and content workflow (user, 2026-11-29, #2450)"

## Summary
The full design is in [docs/notes/editor-design.md](../../notes/editor-design.md); this file only points to it.

- **What:** `editor.exe`, a second executable linked to the `engine` library, where an artist or designer views a model
  under the game's light, places structures and props, and saves them to data files without starting the game.
- **Hard rules (user, 2026-11-29):** `game.exe` is untouched; the editor never changes game timing, the test suite or
  the CI tiers; a build without the editor is the default. Tools and CI owns it (decisions.md, #2450).
- **Boundary:** nothing in `src/engine` includes `src/editor` or `src/space` (the #2457 check); shared loaders and
  validators live in `src/engine` with unit tests.
- **v1 scope:** an asset browser over `assets/` and `resources/data/`; a model and animation viewer with the game's
  lighting, clip scrubbing, stats and budget warnings from `resources/data/art_budgets.txt` (shared with the art CI
  check, #2453); prefab and scene placement with 1 m grid snapping and undo/redo; hot reload.
- **Formats:** new line-based text files `prefabs.txt` and `scenes.txt` in `resources/data/`; ids checked against the
  game's tables; `frame world` positions as body-local doubles. The game does not consume them in v1.
- **Not in v1:** material editor, dungeon and structure layout, story and dialogue tooling, terrain sculpting,
  multiplayer editing.
- **CI:** one extra build job with `editor.exe --selftest` (loads every model, prefab and scene, checks budgets).
- **Milestones:** 1 window with a lit `.glb` preview; 2 asset browser, stats, budgets, `--selftest`; 3 prefab and scene
  parsers then placement UI; 4 hot reload and an artist how-to.
- **Open questions (in the design):** whether the renderer runs without a planet (recommend the sandbox body); who
  consumes prefabs first; #2457 before milestone 3; per-kind art budgets are guesses until Art sets them.

## Build status
No editor code exists (the design says so as of staging 3a690579); #2455 is open (gh api, 2026-12-08).

## Not reached
Nothing: all sources were read.
