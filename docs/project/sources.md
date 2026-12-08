# Where older material lives, and what to move here

## Material to move into docs/project/design/ (one file per feature, own words, with a status header)
- Plan pages on claude.ai: Plans 2-13, Factory and Progression, Combat, Magic, Audio, Overhangs, Underground Overhaul,
  Biome variants, Translucency, Spell UI look, Art pass. Most have no build status; features.md now carries it.
- Design text written into issue bodies (plans.md list of 2026-11-23): #1650, #1740, #166, #1694, #1695, #1696, #1613,
  #1734, #1723, #1620, #1735, #1739, #1576, #1703, #1610, #1690, #1693, #1692, #1722, #1725, #1719.
- claude-media notes: research (creature mind stack, in-game model stack, inference runtime, voice and NPC dialogue,
  Dec 7-8), ai (AI playtester plan), terrain (still water #2526), water (fluid review), kb (knowledge store design).
- Worktree-only files that rulings cite and that are lost with a worktree: build/surface-model-review.md,
  build/spec-spell-phase1.md, build/spec-spell-phase2.md, build/plan-spell-phases-2-7.md.

## Pages and files to retire or point here
- docs/notes/plans.md: replace with a pointer to this folder.
- docs/queues/*.txt and docs/queues/README.md: most first lines are merged; the stop hook that read them is off since
  2026-12-04. Retire or point here.
- Master Plan page (says it is the source of truth; status board predates combat, magic and audio designs).
- Roadmap page (public, old T0-T10 ladder, voice chat "Maybe").
- README.md (game description as of 2026-11-11): rewrite its overview from vision.md.

## Edits needed to existing files
- decisions.md: mark superseded: Plan 11 P0 (P1 since 11-27); m84 and ladder flow (11-24, 11-28; ladder retired 11-29);
  restart at 250K (180K since 11-29); delegates 20 jobs/day (no limit since 12-05, allowlist.md); two shadow cascades
  (three in code); voice chat out of scope (in scope 12-08). Add the #999 amendment of 11-29 and the magic pass 2 answers
  once Dewey confirms.
- CLAUDE.md: standing topic sessions, stop guard and queue rules no longer describe how work runs
  (coordinator -> topic subagents -> delegates -> code_worker); the Models line's "once #2297 and #2328 merge" is done.
- docs/multiplayer.md: 30 Hz and Steam sockets (code: 60 Hz, GameNetworkingSockets); voice chat not covered.
- docs/hosting.md: the Linux build and Pterodactyl egg exist now.
- docs/plans/magic-pass-2.md: step 6 Spells and the ladder line are out of date.
- tools/ci/known_failures.txt: six lines past their date on the 12-08 tip.
- Knowledge cards: none updated since 12-04 (about 158 commits since). Stale state cards: terrain (#2876, #2526 5b
  merged), ui-ux (#2917, #2918, #2922, #2279 landed), progression (known-failure lines dropped 12-07), tools-and-ci,
  core (architecture.md save version fixed 12-04). Infrastructure has no state card. The AI playtester has no area.
  Corrections proposed 2026-12-08 with the roadmap: terrain.state (kb proposal 65: #2525 and #2526 5b are on staging)
  and ui-ux.state (kb proposal 66: the #2918 aim preview and #2921 are on staging). The project.* cards are proposals
  62-64, filed under core until the project area's INDEX.md row merges.
- Working title: plan pages say Planetoid; the title is Ringbound everywhere (11-24, confirmed 12-08).
