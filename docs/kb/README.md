# Knowledge cards (#2986)

Curated, small, sourced knowledge per area, for sessions with a small context: the local delegates (Qwen4 sessions
that write specs for code_worker) first, and every Claude session after a restart. Design (v2 after review):
`Z:\claude-media\notes\kb\2026-12-04-knowledge-store-design.md`.

A card answers one question a session needs before it writes a correct spec or change in an area: how a subsystem
works, an invariant, a trap, a dead end, how to test something, an interface between areas. Cards do not replace
docs/notes (the user's rulings stay in decisions.md; decision cards only point there) or the code (look it up with
code_find/code_body). Live state (branches, PRs, run ids, orders) stays out: issues and docs/queues hold it.

## Layout
- `docs/kb/INDEX.md`: the areas, what each covers, the owning session.
- `docs/kb/<area>/<slug>.md`: one card. The per-area index is built from the front matter by the MCP (`kb_index`).
- `docs/kb/<area>/EXAM.md`: the gap exam (questions, answer keys, sources), written by someone who has not seen the cards.

## A card
```
---
id: water.fluid-step                  # <area>.<slug>, stable
title: How a fluid step runs           # quote it when it contains ": " (title: "A: B"), static check 18
kind: subsystem
area: water                           # the owning area (docs/kb/INDEX.md)
areas: [water, terrain]               # contract cards only: every owner
topics: [fluids, jobs]                # free tags (multiplayer, magic, audio, scenarios...)
sources: [src/space/fluid.cpp:FluidSim::step, "docs/notes/architecture.md#Fluids", "#1773", "decisions.md 2026-11-21"]
paths: [src/space/fluid.cpp]          # files whose change may make the card wrong
confidence: code-verified             # code-verified | doc-derived | session-claim
supersedes: []                        # ids this card replaces; required, keep [] when none (static check 18)
verified: 2026-12-04 dbee6a5e extraction   # date, staging commit, who
status: draft                         # draft | exam-checked | reviewed
---
Body.
```
**Kinds and sizes**
| kind | what | words |
|---|---|---|
| overview | the area on one page: parts, where they live, entry points | 300-600 |
| subsystem | how one part works and why | 150-600 |
| recipe | how to do or test X, step by step | 150-400 |
| filemap | which files hold what | 100-400 |
| test-map | which scenarios, benches and unit tests guard a part; what must stay bit-exact | 100-300 |
| invariant | ONE thing that must always hold, and what breaks if not | 50-150 |
| gotcha | ONE trap that has bitten us: symptom, cause, what to do | 50-150 |
| deadend | ONE ruled-out cause or approach: what was tried, evidence, date | 50-150 |
| switch | ONE env flag or provisional (GUESS) value: what it does, its default, who confirms it | 50-150 |
| contract | an interface between areas: what each side promises | 100-300 |
| decision | a POINTER to a ruling: one line of what, where it is (decisions.md date), when | <= 3 lines |
| state | where the area stands: open problems, known failures (no branch/PR churn) | 150-400 |
| glossary | project words and what they mean | any |

**confidence**: `code-verified` = the facts were checked against staging code (cite `path:symbol`);
`doc-derived` = from docs/notes, issues or plans; `session-claim` = from a handoff or a session's memory, not checked.
`status: exam-checked` means a delegate found and used the card, not that it is true.

**Body rules:** facts first, then the why, then what not to do. `path:symbol`, never line numbers. Numbers carry
units. No code listings beyond a one-line signature or command. Say what you do not know; mark a fact without a source
`(unverified)`.

## Upkeep
A PR that changes how something works updates its card in the same PR. `kb_stale` lists cards whose cited symbols or
`paths` changed since `verified`. New traps get a gotcha card and a line in docs/notes/incidents.md.
