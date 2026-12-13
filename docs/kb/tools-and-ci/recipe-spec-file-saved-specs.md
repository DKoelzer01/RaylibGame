---
id: tools-and-ci.recipe-spec-file-saved-specs
title: spec_file '<task>/<chunk>' resolves the delegate's saved spec server-side
kind: recipe
area: tools-and-ci
topics: [code_worker, delegates, specs]
sources: ["docs/protocol.md"]
paths: ["docs/protocol.md"]
confidence: doc-derived
verified: 2026-12-13 8d1bcd14 Tools and CI
status: draft
---
spec_lint and code_worker take spec_file '<task>/<chunk>' instead of spec text: the server resolves it to out/chunks/<chunk>.md of the delegate task folder named <task>, across runs - a reviewer or a later delegate resubmits a saved spec without pasting it. That is why the delegate protocol (docs/protocol.md) requires saving each chunk's final spec before queueing.
