# Project source of truth

This folder is the one place for what Ringbound (the RaylibGame repository) is meant to be, what is designed, what is
built, and what waits on Dewey. Every session reads it before planning work. Started 2026-12-08 from an audit that found
the vision, design and status spread over seven places that contradicted each other.

| File | Holds | Authority |
|---|---|---|
| vision.md | What the game is, its pillars, what is out of scope | Dewey (confirmed 2026-12-08) |
| roadmap.md | Current priorities and milestones | The knowledge store is the current source; GitHub board 5 lags in places and is a cross-check |
| features.md | One row per feature: state, flag, design, issues, open questions | Updated by the PR that changes a feature's state |
| design/<feature>.md | The design text for each feature, moved here from plan pages, issue bodies and notes (27 files since 2026-12-08; features.md's Design column links each) | The feature's owning area |
| decisions.md (docs/notes) | Dewey's rulings, dated | Dewey; superseded lines carry "Superseded by" |
| questions.md | Everything waiting on Dewey, one list | Replaces the scattered question lists and #2479's unanswered rows |
| sources.md | Where older material lives and what still needs moving here | The 2026-12-08 audit |
| audio-plan.md | Audio status and roadmap (#1003 audio plan): what exists, open issues, proposed order | Draft for review; design text in design/audio.md |
| design/progression-walkthrough.md | Estimated player minutes per milestone, bare hands to the first EBF (#1694); report-only | Design note; the pacing rulings in docs/notes/decisions.md win |

Design plans for open issues: [research-insight-sources.md](design/research-insight-sources.md) (#3666),
[trader-dataset-gates.md](design/trader-dataset-gates.md) (#3211).

## How sessions read it
- Coordinator: README, vision.md, roadmap.md and features.md at start.
- Topic subagent: its features' rows in features.md, their design/ files, then `kb_for_paths` for the files it touches.
- Delegates: the `project.*` knowledge cards point here; `kb_search` finds them.

## Upkeep
- A PR that changes a feature's state updates its features.md row in the same PR.
- An implementation PR also updates its feature's design file where the build differs from or settles the design, and
  the knowledge cards for the files it changes (`kb_for_paths`; edit the card in the PR or `kb_propose` a new fact),
  listed in the PR body under "Docs and knowledge" (user, 2026-12-09).
- A decisions PR marks each ruling it replaces with "Superseded by <date>".
- New questions for Dewey go in questions.md; answered ones move into decisions.md.
- Where the knowledge store and the board disagree, the knowledge store wins; fix the board.
- Weekly: rows and cards whose `verified` commit is far behind staging get re-checked.
