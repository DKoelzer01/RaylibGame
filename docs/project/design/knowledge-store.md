# Knowledge store

State: not a row in features.md (project tooling); in use since 2026-12-04. Area: core and tools-and-ci (the
Coordinator keeps `core` and the store's upkeep). Flag: -. Tracking: #2986 (knowledge store for delegated local-model
sessions), #2990 (kb_propose and the delegate envelope).

Sources (condensed here on 2026-12-08; the originals stay where they are):
- docs/kb/README.md (card format, kinds, confidence, upkeep)
- docs/kb/INDEX.md (areas and owners)
- #2986 (knowledge store) and #2990 (kb_propose and the delegate envelope) issue bodies
- docs/notes/decisions.md, "Knowledge-card review rulings (user, 2026-12-04, #2986)" and "Vision and project source of
  truth (user, 2026-12-08)"
- kb_index on staging (2026-12-08); docs/delegates/protocol.md (the report's "New facts learned" section)

## What it is
Curated, small, sourced knowledge cards per area in `docs/kb/`, served by the deweyserver MCP. They exist so sessions
with a small context (first the local Qwen4 delegates that write specs for code_worker, then every Claude session after
a restart) can find what they need without reading the repo, which filled a 128K context in the ops bench (#2984).
A card answers one question needed before a correct spec or change: how a subsystem works, an invariant, a trap, a dead
end, how to test something, an interface between areas. Cards do not replace the user's rulings (decisions.md; decision
cards only point there) or the code, and they hold no live state (branches, PRs, run ids).

## Design
(source: docs/kb/README.md, INDEX.md, #2986, #2990)

Layout:
- `docs/kb/INDEX.md`: the areas, what each covers, the owning session.
- `docs/kb/<area>/<slug>.md`: one card. The per-area index is built from the front matter by the MCP.
- `docs/kb/<area>/EXAM.md`: the gap exam (questions, answer keys, sources), written by someone who has not seen the
  cards. None is in the tree on this branch.

Areas and owners:

| Area | Covers | Owner |
|---|---|---|
| core | invariants everywhere (planet-scale doubles, body frames, threads and GL, determinism, part order, saves), build and test recipes | Coordinator |
| terrain | voxel terrain, marching cubes, density, erosion, rivers, caves, biomes | Terrain |
| water | fluids, lakes and rivers' water, Plan 11 body frames | Water |
| lighting | rendering, shaders, sky, HDR, streaming, LOD, creatures and combat, item data, composed tools | Lighting and Graphics |
| ui-ux | UI, accessibility, multiplayer and netcode, scenario harness, audio, spells and rituals | UI/UX and Adventure |
| progression | factory, ladder, tiered machines, research, magic crafting and essence logistics | Progression |
| space | rocketry, orbits, bodies, Plan 13 | Space |
| art | asset pipeline, models, textures, budgets | Art |
| tools-and-ci | CI, runner, merge bot, hooks, coordination scripts, the editor | Tools and CI |
| infrastructure | deweyserver, local models, MCP, code_worker, benches | Deweyserver Infrastructure |
| project | pointers to docs/project/: vision, feature registry, where to read what | Coordinator |

Size on 2026-12-08: kb_index on staging reports 487 cards in the first ten areas (art 36, core 54, infrastructure 14,
lighting 60, progression 57, space 52, terrain 53, tools-and-ci 50, ui-ux 52, water 59). The `project` area (3 cards:
feature-registry, vision, where-to-read) is on this branch and not yet on staging.

Card front matter: `id` (`<area>.<slug>`, stable), `title`, `kind`, `area` (owner), `areas` (contract cards: every
owner), `topics` (free tags), `sources`, `paths` (files whose change may make the card wrong), `confidence`,
`supersedes`, `verified` (date, staging commit, who), `status` (draft, exam-checked, reviewed).

Card kinds and sizes (words):

| Kind | What | Words |
|---|---|---|
| overview | the area on one page | 300-600 |
| subsystem | how one part works and why | 150-600 |
| recipe | how to do or test something, step by step | 150-400 |
| filemap | which files hold what | 100-400 |
| test-map | which scenarios, benches and unit tests guard a part | 100-300 |
| invariant | one thing that must always hold, and what breaks if not | 50-150 |
| gotcha | one trap: symptom, cause, what to do | 50-150 |
| deadend | one ruled-out cause or approach, with evidence and date | 50-150 |
| switch | one env flag or provisional (GUESS) value | 50-150 |
| contract | an interface between areas | 100-300 |
| decision | a pointer to a ruling in decisions.md | up to 3 lines |
| state | where the area stands: open problems, known failures | 150-400 |
| glossary | project words | any |

Confidence: `code-verified` (checked against staging, cites `path:symbol`), `doc-derived` (from notes, issues, plans),
`session-claim` (from a handoff or memory, unchecked). `exam-checked` means a delegate found and used the card, not that
it is true. Body rules: facts first, then why, then what not to do; `path:symbol`, never line numbers; units on numbers;
no code beyond a one-line signature; unsourced facts marked `(unverified)`.

Retrieval (MCP): `kb_index(area)`, `kb_search(query)` by meaning (falls back to word matching when the embedding server
is down; nothing found means a gap), `kb_get(id)`, `kb_for_paths(files)` (invariants, gotchas, contracts and dead ends
for the files a change touches), and `kb_stale` (cards whose cited symbols or paths changed since `verified`).

Proposal flow (#2990, closed):
1. A delegated session that learns a fact the cards lack or get wrong calls `kb_propose(area, kind, title, text,
   sources, paths, confidence, about)`; `about` names an existing card for a correction. It is append-only and
   size-capped, and open to the read-only local identities; nothing reaches `docs/kb` without review.
2. Every delegate report has a required "New facts learned" list, each line with its proposal id
   (docs/delegates/protocol.md); a report without it is incomplete.
3. The coordinator reviews `kb_proposals(status, area)` and closes each with `kb_proposal_close(id, outcome, note)`
   (accepted, merged into a card, rejected; Claude sessions only).
4. A curator pass turns accepted proposals into cards in the next docs/kb PR.

Upkeep: a PR that changes how something works updates its card in the same PR; new traps get a gotcha card and a line
in docs/notes/incidents.md.

## Decisions
- 2026-12-04 11:20 (user, #2986): start the knowledge store; move topic sessions toward agent definitions plus
  knowledge stores, with Claude coordinators delegating to local Qwen4-35B-A3B sessions.
- 2026-12-04 (user, "Knowledge-card review rulings"): each area session keeps its own cards current; the Coordinator
  keeps `core` and runs `kb_stale` after merges. (The same section holds area rulings raised during card review:
  issue references, tooling ownership, water, art budgets, combat old paths, terrain seeds, spell scenario routing,
  delegate budget of 20 code_worker jobs a day with 4 waiting, the stop guard off.)
- 2026-12-08 (user, "Vision and project source of truth"): one project source of truth: full text in `docs/project/`
  plus short `project.*` cards. The knowledge store is the current source; GitHub board 5 lags in places, so where they
  differ the knowledge store wins and the board is corrected.

## Build status and steps
Plan steps from #2986 (the issue is open):
1. Cards per area, indexed by the MCP with staleness against git: done (487 cards on staging; kb tools live).
2. Extraction pass per area, then review passes and a gap exam per area: extraction and review done (most cards
   `reviewed`); no EXAM.md files are in the tree, so the exam state is unknown.
3. Agent definitions per area that start from the knowledge store (relates to #2296): unknown.
4. Delegate harness for Qwen4 sessions and the escalation path: docs/delegates/protocol.md and allowlist.md exist;
   further state unknown.
#2990 (kb_propose and the envelope) is closed.

## Open questions
- None recorded without an answer in the sources read.

## Not reached
- The design doc `Z:\claude-media\notes\kb\2026-12-04-knowledge-store-design.md` (v2 after review) and the rest of
  `Z:\claude-media\notes\kb`: share notes are not readable from here.
