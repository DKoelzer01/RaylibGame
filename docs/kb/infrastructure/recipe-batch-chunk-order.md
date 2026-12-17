---
id: infrastructure.recipe-batch-chunk-order
title: Order batch chunks so every step stays green; riskiest last
kind: recipe
area: infrastructure
topics: [code_worker, batches]
sources: ["#3244 E6b/E6c delegate runs", "docs/notes/code-worker.md"]
paths: [docs/notes/code-worker.md]
confidence: session-claim
supersedes: []
verified: 2026-12-12 82883233 kb-batch-order-fix
status: draft
---
Each code_worker job runs its own test_cmd (and the hidden game_tests check) on the stack of chunks up to and including
it. So order a batch so that stack is green at every step, whatever order the envelope numbers the chunks in.
- A chunk whose new behaviour breaks assertions another chunk updates: submit the test-updating chunk FIRST (make its edits
  no-ops before the behaviour exists, e.g. relax a bound), then the behaviour chunk. The riskiest chunk goes last.
- A hidden dependency that lands later turns the batch red: e.g. a massing chunk that adds multi-volume shapes needs the
  layout chunk that assigns upper-floor rooms to volume 0 first, or a "rooms cover the footprint" test fails.
- A chunk that fails makes every later chunk sharing its files skip: resubmit the failed chunk together with the skipped
  ones under a NEW batch name.

- **Disjoint files do not mean parallel (2026-12-12, #3893, corrects the 2026-12-11 #2232 claim).** Chunks of one
  batch run one after another and stack on the previous chunk's result: each chunk bases on the batch's head
  (tools/llm-bench/worker.sh:143-151), a passing chunk becomes the batch's new head (:219-223), and the claim lock
  keeps two chunks of one batch from running at once (:126-130). Different batches run side by side. A chunk whose
  test asserts another chunk's behaviour (e.g. a gem-effect test that needs the stat-row chunk) must be queued after
  the chunk it depends on, or based on a commit that contains it: a chunk that fails is left out of the batch, and
  chunks sharing its files or naming them in their spec are skipped (#2618).
- An import-dependent chunk (its code imports a module another chunk creates) dies with ModuleNotFoundError when the predecessor is left out of the batch: submit the dependency-creating chunk first, and write the dependent chunk's tests behaviour-independent - hand-built inputs for exact asserts, property asserts for integration - so they never assert the predecessor's exact behaviour.
