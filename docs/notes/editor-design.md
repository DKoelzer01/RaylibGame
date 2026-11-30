# Engine editor v1 (editor.exe): design (#2455)

Status: draft for review (Tools and CI; Art and Infrastructure collaborate). Written 2026-11-29 from the code as of staging
3a690579. No editor code exists yet; this fixes scope, formats and the sharing rule before any.

## Goal and non-goals

One tool where an artist or designer can see a model under the game's light, place structures and props, and save them into
the data files, without starting the game. Not in v1: material editor, dungeon/structure layout, story and dialogue tooling
(v2, separate issues), terrain sculpting, multiplayer editing.

Hard rules (user, 2026-11-29): `game.exe` is untouched by the editor; the editor never changes game timing, the test suite
or the CI tiers; a build without the editor is the default.

## Shape: a second executable on the engine library

- CMake: `add_executable(editor src/editor/*.cpp)` linked to `engine` (static lib, links raylib and the vendored imgui +
  rlImGui already: CMakeLists.txt lines 99-131). Behind `-DRAYLIBGAME_EDITOR=ON` (default OFF; the CI builds it in one
  extra job so it cannot rot, never in the playtest build). Output `editor.exe` beside `game.exe` only when asked.
- Nothing in `src/engine` may include `src/editor` or `src/space` (the boundary check of #2457 enforces it). Code the editor
  needs from the game (how a machine, creature or avatar is drawn) moves into `src/engine` first, or the editor shows the
  model through the generic art path only. v1 takes the second route (below).

## What the editor can reuse today (read from the code)

| Need | Already in `src/engine` |
|---|---|
| Load a model without GL, pose it | `artmodel.h/.cpp`: `.glb` into GL-free `art::ArtModel`, clips and pose evaluation (#2454) |
| Which object uses which model | `artregistry.h`: `resources/data/models.txt` (`model creature:woolback creatures/woolback.glb scale 0.5 yaw 90 offset ...`, `clip` lines), parsed by `art::ParseModelTable` |
| Draw an art model with tint and instances | `artdraw.h` |
| ImGui | `debugui.cpp` (rlImGuiSetup/Begin/End), vendored in `third_party/` |
| Lighting, sky, shadow, HDR | in the renderer; the editor wants the same pass with a fake "world" of just the previewed object. **To confirm:** how far `Scene` and the lighting setup run without a planet (open question 1) |

## v1 scope

1. **Asset browser** over `assets/` and `resources/data/`: tree, filter by type (.glb, textures, shaders, data .txt), a
   thumbnail for models, "used by" from `models.txt` (which object ids point at this file).
2. **Model and animation viewer** under the game's light: time-of-day slider, shadow on/off, HDR exposure; clip list with
   play/scrub; statistics (triangles, bones, materials, texture sizes, draw calls) and **budget warnings** from a data file
   (`resources/data/art_budgets.txt`, per object kind: max triangles, bones, texture size). The same numbers feed a CI check
   on art PRs (#2453), so the editor and CI cannot disagree.
3. **Prefab and scene placement.** A *prefab* = a named group of parts/props with local transforms (a hut, a ruin, a camp). A
   *scene* = prefab instances plus loose props at positions in a named frame (a plot, a ruin site, a test arena). Place,
   move, rotate, delete, duplicate; snapping to the 1 m plot grid; undo/redo; save.
4. **Hot reload**: models, textures, shaders and data files reload when changed on disk (the game already hot-reloads
   shaders and `resources/`); the editor watches the same folders and its viewer refreshes. A game running beside it picks
   up the same files.

## File formats (new; text, diffable, in `resources/data/`, per the repo's data-first rule)

Same style as `models.txt` and `multiblocks.txt`: one record per line, `#` comments, later line wins, parse errors name the
line. No JSON/XML: the existing parsers and tests are line based.

```
# prefabs.txt  (v1)
prefab hut_small                       # name
  part wall_stone   0 0 0   yaw 0      # <part id> <x y z in metres, prefab-local> [yaw deg] [scale s]
  part door_wood    0 0 2   yaw 90
  prop torch        1 1.4 0
end
```
```
# scenes.txt  (v1)
scene camp_ruin  frame plot            # frame: plot | ground | world (how the origin and up are defined)
  prefab hut_small  12 0 -4  yaw 30
  prop barrel       3 0 1
end
```

- Ids are the game's item/part/prop ids (checked against `items.txt` and the part table on save: an unknown id is an error
  naming the line, not a silent drop).
- Positions are body-local doubles when `frame world` (planet scale: float cannot hold them, CLAUDE.md "Planet-scale
  precision"); the file stores decimals, the editor computes in doubles and draws relative to a render origin.
- Whether the game *consumes* prefabs and scenes (structures, ruins and dungeons come from code and caches today) is not part
  of v1: v1 writes and validates the files; a small loader in `src/engine` (shared, with unit tests) is what the game adopts
  later, one feature at a time. This keeps "game.exe is untouched" true.

## Sharing code with the game

- Loaders and validators (`ParsePrefabTable`, `ParseSceneTable`, the budget check) live in `src/engine` with GoogleTest, like
  `art::ParseModelTable`: both executables and the CI tools use one parser.
- The editor's UI, gizmos, undo stack and file watching live in `src/editor` and never leak back.
- Rendering: v1 draws through `artdraw` and the engine's renderer with a preview world (flat ground, sky, the game's light).
  Machines, creatures and the avatar are drawn by `src/space` code today (the `*_SubmitArt` hooks installed from main.cpp);
  until that moves into the engine, the editor previews their `.glb` through the generic path (no gameplay-driven pose).

## Verification and CI

- Unit tests for each parser and validator (engine). A GUI has no scenario test; instead `editor.exe --selftest` loads every
  `.glb` in `models.txt`, every prefab and scene, validates them against the budgets and exits non-zero on error. That is the
  one editor check the CI runs, headless, in the extra build job.
- The editor build is its own CI job: the game, tests and timing jobs are unaffected (`RAYLIBGAME_EDITOR=OFF` there).
- Capture: the viewer and placement UI are visual, so each milestone gets a `capture` recording.

## Milestones (each a small PR into staging)

1. CMake option + an `editor.exe` window with the lighting preview of one `.glb` (a file path, no other UI).
2. Asset browser + viewer stats + budget file + `--selftest`.
3. Prefab/scene parsers in the engine (tests first), then placement UI, undo/redo, save.
4. Hot reload; a how-to for artists in `docs/notes/`.

## Open questions (with a recommendation each)

1. **Can the renderer run without a planet?** (Lighting and Graphics) The sky, shadow and HDR passes read `Scene` and the body
   setup. If they need a body, the editor creates a tiny sandbox body (scenarios already run `--sandbox`, a flat plane).
   Recommendation: use the sandbox body; no engine change.
2. **Who consumes prefabs first?** (Progression/Art) A candidate is ruin and camp placement; until a session adopts it the
   files are authored but unused. Recommendation: Art uses scenes for the model test scenes first (#2453), the world after.
3. **Boundary work first?** The #2457 check should exist before the editor's first PR so `src/engine` stays clean; the audit
   may list game code the editor wants moved into the engine (draw hooks). Recommendation: #2457 before milestone 3.
4. **Budgets** (Art): the triangle, bone and texture limits per object kind are GUESS until Art sets them (#2453).
