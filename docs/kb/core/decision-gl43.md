---
id: core.decision-gl43
title: Decision: OpenGL 4.3 is a hard requirement (user, 2026-11-13)
kind: decision
area: core
topics: [gl, rendering, compatibility]
sources: ["docs/notes/decisions.md", "#185", "#286"]
paths: [docs/notes/decisions.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
OpenGL 4.3 is required; there is no 3.3 fallback (user, 2026-11-13, #185). Features of GL 4.4-4.6 sit behind runtime
checks (#286). Read decisions.md before changing it; the rule in practice: `core.gl-43-floor`.
