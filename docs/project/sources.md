# Where older material lives, and what to move here

## Phase 2 (2026-12-08): done and left
Done on branch project-docs-phase2:
- Design text: 27 files in design/ (one per feature), condensed from the plan pages, the issue bodies listed below and
  the repo notes; each file names its sources and what it could not reach. features.md's Design column points to them.
- Retired with a banner (nothing deleted): docs/notes/plans.md, docs/queues/ (README and the area files), the README
  overview (rewritten from vision.md).
- Stale files: decisions.md superseded lines marked; the #999 placed-alcove amendment and the magic pass 2 answers
  recorded; CLAUDE.md (how work runs, plans, roadmap link; its own commit); docs/multiplayer.md (as-built note);
  docs/hosting.md (Linux server and egg); docs/plans/magic-pass-2.md (step 6 and the ladder).
Left:
- The share notes (Z:\claude-media\notes\research, ai, terrain, water, kb) could not be read from the cloud session
  that did phase 2; the design files summarise them from issues and cards and name them under "Not reached". A session
  on the PC or deweyserver should fold in what they add.
- The four worktree-only spell and surface files below are still only in worktrees: copy them to the share or the repo.
- External pages (the plan pages, Master Plan, the public Roadmap page): not edited; questions.md items 12 and 18.
- tools/ci/known_failures.txt: the six expired lines are left to their owners (questions.md item 17).
- CLAUDE.md's Models line: #2297 and #2328 are still open, so "once #2297 and #2328 are merged" is not done yet (the
  line below was wrong); left as is.
- Knowledge cards: refreshed state cards proposed through kb_propose (see the PR); none written directly.

## Material to move into docs/project/design/ (one file per feature, own words, with a status header) - done 2026-12-08 except the share notes and worktree files
- Plan pages on claude.ai: Plans 2-13, Factory and Progression, Combat, Magic, Audio, Overhangs, Underground Overhaul,
  Biome variants, Translucency, Spell UI look, Art pass. Most have no build status; features.md now carries it.
- Design text written into issue bodies (plans.md list of 2026-11-23): #1650, #1740, #166, #1694, #1695, #1696, #1613,
  #1734, #1723, #1620, #1735, #1739, #1576, #1703, #1610, #1690, #1693, #1692, #1722, #1725, #1719.
- claude-media notes: research (creature mind stack, in-game model stack, inference runtime, voice and NPC dialogue,
  Dec 7-8), ai (AI playtester plan), terrain (still water #2526), water (fluid review), kb (knowledge store design).
- Worktree-only files that rulings cite and that are lost with a worktree: build/surface-model-review.md,
  build/spec-spell-phase1.md, build/spec-spell-phase2.md, build/plan-spell-phases-2-7.md.

## Pages and files to retire or point here
- ~~docs/notes/plans.md: replace with a pointer to this folder.~~ Banner added 2026-12-08.
- ~~docs/queues/*.txt and docs/queues/README.md~~: retired with a banner 2026-12-08 (areas.txt left as it is: the hook's map).
- Master Plan page (says it is the source of truth; status board predates combat, magic and audio designs).
- Roadmap page (public, old T0-T10 ladder, voice chat "Maybe").
- ~~README.md (game description as of 2026-11-11): rewrite its overview from vision.md.~~ Done 2026-12-08.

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
