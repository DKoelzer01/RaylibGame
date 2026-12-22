---
id: project.where-to-read
title: Which project document to read for what
kind: recipe
area: project
topics: [onboarding, sources]
sources: ["docs/project/README.md", "#2479"]
paths: [docs/project/README.md]
confidence: doc-derived
supersedes: []
verified: 2026-12-08 770d59b audit
status: draft
---
1. What the game should be: docs/project/vision.md.
2. What to work on next: docs/project/roadmap.md, from the knowledge store (board 5 lags; correct it when they differ).
3. Whether a feature exists and how it is gated: docs/project/features.md.
4. How a feature is designed: the Design column of docs/project/features.md. Designs move into docs/project/design/
   <feature>.md one by one (sources.md); once a feature has that file, plan pages and issue bodies are older copies.
5. What Dewey ruled: docs/notes/decisions.md; check for a "Superseded by" mark.
6. What waits on Dewey: docs/project/questions.md; add new questions there, never only in an issue or a handoff.
7. How code works: the area's knowledge cards and kb_for_paths.

Revertible choices a session took (GUESS values) still go on issue #2479, one comment each; design files cite it. docs/project/questions.md is for open questions to Dewey: do not move #2479 rows there, although docs/project/README.md says it replaces #2479's unanswered rows.
