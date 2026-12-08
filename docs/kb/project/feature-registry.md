---
id: project.feature-registry
title: Where each feature stands and where its design is (pointer)
kind: state
area: project
topics: [status, features, design]
sources: ["docs/project/features.md"]
paths: [docs/project/features.md]
confidence: code-verified
supersedes: []
verified: 2026-12-08 770d59b audit
status: draft
---
docs/project/features.md has one row per feature: owning area, state (Shipped, Flagged, Building, Designed, Idea),
the env flag that turns it on or off, the design file, open issues and what waits on Dewey. States were checked against
env-flag defaults in src/ and merged PRs, not docs. Priority is not here: docs/project/roadmap.md holds it, from the
knowledge store (board 5 lags and is only a cross-check). A PR that changes a feature's state updates its row in the same
PR. Do not trust queue files (docs/queues) or docs/notes/plans.md for status; both are stale.
