---
id: core.decision-testing
title: Decision: the user's testing rulings (where tests run, limits, evidence)
kind: decision
area: core
topics: [tests, process]
sources: ["docs/notes/testing.md", "CLAUDE.md Testing", "#478", "#662", "#1016"]
paths: [docs/notes/testing.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
User rulings, dated in testing.md: one full regression, only at the end (2026-11-14); record what you verify (2026-11-15,
#478); the camera shows what a test tests, sim benches use `--sandbox` (2026-11-16, #662); a hard 15-minute limit per
test batch (2026-11-17); where tests run (2026-11-19, #1016). In practice: `core.test-map-where-tests-run`.
