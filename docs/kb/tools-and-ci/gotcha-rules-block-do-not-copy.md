---
id: tools-and-ci.gotcha-rules-block-do-not-copy
title: Docs specs need a do-not-copy line: workers have copied model-rules blocks into cards
kind: gotcha
area: tools-and-ci
topics: [code_worker, kb, cards, delegates]
sources: ["tools/llm-bench/worker-rules.md", "tools/llm-bench/worker.sh"]
paths: ["tools/llm-bench/worker.sh"]
confidence: session-claim
verified: 2026-12-13 8d1bcd14 Tools and CI
status: draft
---
worker.sh (model_rules) appends the model-rules block (tools/llm-bench/worker-rules.md, between the model-rules markers) to every job's spec, docs-only ones included; on 2026-12-12 three docs jobs of delegate kb-core-cards-build-a copied its project-invariants list verbatim into their card bodies. Fix that worked: add to each docs spec a line saying the card body is project knowledge only and no text from the appended model rules block may be copied into it - phrased without quoting the block's placeholder tokens, since under the strict-tests check a quoted token not in the base reads as a named test the chunk must add.
