---
id: core.decision-saves
title: Decision: versioned saves with migration; saves before 13 are dropped; names, not enum order
kind: decision
area: core
topics: [saves, migration, compatibility]
sources: ["docs/notes/decisions.md", "CLAUDE.md Git and PRs", "#1693", "#1881"]
paths: [docs/notes/decisions.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Versioned saves with migration were accepted (#1693; saves before 13 are dropped), and world saves get a name palette
instead of relying on enum order (user, 2026-11-26, #1881). Save-breaking changes are still allowed when noted in the
PR (CLAUDE.md). In practice: `core.saves-versioning`, `core.recipe-bump-save-version`.
