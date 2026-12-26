---
id: terrain.state
title: "Terrain: where it stands (2026-12-04)"
kind: state
area: terrain
topics: [state, open-issues]
sources: ["#2516", "#2526", "#2876", "#2875", "#2873", "#2847", "#2431", "#2744", "#2321", "#2152", "#1468", C:/Users/dewey/RaylibGame-terrain/build/session-handoff.md, "decisions.md 2026-12-25"]
paths: []
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe Terrain
status: reviewed
---
**Going forward (user, 2026-12-25):** one multi-pass bake replaces the surface model below. The text is dated 2026-12-04; today's ground stays until a new terrain stack replaces it. Build nothing new the old way: no landform added at run time.
Ruling: docs/notes/decisions.md "Terrain: every landform comes out of one bake, in several passes"; plan: `claude-media/notes/terrain/2026-12-25-bake-plan.md`.

Dated 2026-12-04, staging b5be3c6c. The Terrain session's handoff is from 2026-12-01 and the session was paused
then. Issue states are from the issue index of 2026-12-04; "open" below includes items whose fix is merged but not
yet in develop.

**On staging**: bake version 37; option B on all faces; bake-native rivers stored in `.rivers` (RIV3) with stored
valley shapes and the freeboard rule; fall sites with plunge pools; caves in three depth bands with connectors down
to the mantle; fault fissures; the underground 3D rock field; LOD bridges and skirts.

**In progress (surface model, #2516 "Surface terrain: one cohesive model for cliffs, overhangs, rivers, lakes and
waterfalls")**
- #2525 (river long profile by rock hardness): on staging, on by default (off only with `RAYLIBGAME_RIVER_PROFILE=0`, and only with `params.bedRock`; `src/engine/rivers.cpp`).
- #2526 (still water as one rule): step 5b ponds are on staging, on by default (`RAYLIBGAME_STILL_WATER=0` restores the old rule; `terrain.pond-still-water`); 5c (lakes and plunge pools), #2527, #2528 are left; #2529 is held for the user (state of 2026-12-08, not re-checked).
- #2527 (cliff-band field in the bake), #2528 (alcove primitive on the cave-segment channel): backlog.
- #2529 (delete option A and the old river paths): held for the user.

**Open problems**
- #2875 (world/rivers-downstream fails on seed 2554: surface rises 8.1 m): cause not known.
- #2873 (hard-rock falls with the lip past the cliff edge); #2847 (water/river-on-ground fails on seed 2554).
- #1965 (small ponds no longer generate: only large lakes appear).
- #2431 (floating rock from the carve: minimum thickness and roof rule; first steps merged, board In review);
  #2025 (caves/islands over budget).
- #2744 (shallow cave chunks at level 0 spend about 50 ms after the density pass): cause not stated.
- #1060 (big chamber segments cost 0.4 s of preload; a later comment says 0.6-0.9 s).
- #2321 (perf/flyby-gaps fails on staging: GPU density queue peak about 25k blocks).
- #2802 (first refined LOD still takes about 0.5 s after a jump; a fix PR is open); #2152 (sky-coloured cracks in a cliff face, no
  reproduction lately).
- #1914 / #1917 (bake over 3 min on a low-end laptop; progress bar stalls near 30%).

**Design only or not started**: #1468 (underground structures joined into the cave graph; moved to Terrain
2026-11-30; a design proposal, board In progress), #1076 step
2 (chockstones), overhangs (#999, #1231, #1232), #2532 (10 m erosion tiles, research).

**Known failures**: no terrain-owned line in `tools/ci/known_failures.txt`; the idle-world deadline line (#2119)
names `caves/sinkhole` and `world/ponds` in its note.
