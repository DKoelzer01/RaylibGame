---
id: water.decision-dry-channels
title: Rivers have no dry reaches; a dry bed is a bug
kind: decision
area: water
topics: [rivers]
sources: ["docs/notes/decisions.md 2026-11-22", "#1438", "docs/notes/architecture.md Fluids"]
paths: []
confidence: doc-derived
supersedes: []
verified: 2026-12-22 9d9b1628 kb-factcheck-water2
status: reviewed
---
Rivers are infinite carved water with no dry reaches; a dry river bed is a bug (#1438): stated in docs/notes/architecture.md (Fluids), not as a dated ruling.
docs/notes/decisions.md 2026-11-22 rules only the fix: fade detail and rock features inside channels, after Plan 11 F5, with wider rivers (#637). A reach below a dam that holds the flow does run dry (`water.river-release`).
