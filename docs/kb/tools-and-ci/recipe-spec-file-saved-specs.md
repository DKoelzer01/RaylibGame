---
id: tools-and-ci.recipe-spec-file-saved-specs
title: spec_file '<task>/<chunk>' resolves the delegate's saved spec server-side
kind: recipe
area: tools-and-ci
topics: [code_worker, delegates, specs]
sources: ["docs/delegates/protocol.md"]
paths: ["docs/delegates/protocol.md"]
confidence: doc-derived
verified: 2026-12-13 8d1bcd14 Tools and CI
supersedes: []
status: draft
---
spec_lint takes spec_file '<task>/<chunk>' instead of spec text (tool_help spec_lint): the server resolves it to out/chunks/<chunk>.md of the delegate task folder named <task>, across runs - a reviewer or a later delegate resubmits a saved spec without pasting it. That is why the delegate protocol (docs/delegates/protocol.md, step 4) saves each chunk's final spec to out/chunks/<chunk>.md before queueing.

`code_worker_status(job)` returns the diff and summary but not the spec text. For a resubmission of a job that created new files the diff IS the file's content: rebuild the spec as "create <path> with exactly this content" plus the pinned changes, run spec_lint, and say so in the report. Watch the 6,000-char limit.
