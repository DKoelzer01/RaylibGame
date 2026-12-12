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
verified: 2026-12-10 e832bc73 kb-review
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

- **Disjoint files are not semantic independence (2026-12-11, #2232).** Batch chunks with disjoint file sets run in parallel from the same base. A chunk whose test asserts another chunk's behaviour (e.g. a gem-effect test that needs the stat-row chunk) fails on that base although its diff is right: queue it after the chunk it depends on, or base it on a commit that contains it.
