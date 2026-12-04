---
id: tools-and-ci.decisions-ci-and-process
title: Rulings for CI, merging, perf and process (pointers)
kind: decision
area: tools-and-ci
topics: [decisions, ci, process]
sources: [".github/workflows/selfhosted.yml (comments: user 2026-11-28)", "decisions.md 2026-11-29", "#2315", "#2297", "#2412", "#2459", "#2381", "#2450"]
paths: [docs/notes/decisions.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
- Runner (`docs/notes/decisions.md`, 2026-11-28): the nightly is the only schedule (#2315); merge-train trial for staging (#2297); a newer dispatch cancels the older run (#2117). Session waker removed (2026-12-04, #2994); `build/stop-all-work` stays (#2966).
- 2026-11-29: the PC is the perf authority, runner budgets report only (#2412). Ladder retired (#2381): bot bases change only with the user's OK. Tools and CI owns the editor and the boundary check (#2450).
- Process audit 2 (2026-11-29, #2459): a 7-day process freeze, one process batch a day (#2469); code_worker strict rule (CLAUDE.md, 2026-12-01).
