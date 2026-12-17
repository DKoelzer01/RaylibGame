---
id: infrastructure.recipe-batch-diff-recovery
title: Recover a past code_worker batch's diffs and state through the MCP tools without its run folder
kind: recipe
area: infrastructure
topics: [code-worker, batch, delegate-pipeline]
sources: ["job 20261213-080401468-3b98", "#4024", "#908"]
paths: []
confidence: session-claim
supersedes: []
verified: 2026-12-13 0f6ba701 kb-core-infra-deferred-3893c
status: draft
---
When a delegate must reproduce an earlier code_worker batch (same chunks, new fixes) and the earlier run folder (out/chunks/, the delegate report) is unreadable from the current session, the batch state is still recoverable through the MCP tools (the tool outputs below were checked on 2026-12-13; that rebuilding the specs from the diffs reproduced the batch is a session claim): code_worker_batch(<batch name>) returns every chunk's job id, state, status, base/head shas and the local review verdict; code_worker_status(<job>) returns the job's complete diff, the test runs with their output tail, and the apply command. The diffs are the source of truth for re-specing: they are what the jobs actually applied, so rebuilding each chunk's spec from the diffs reproduced the batch exactly (#4024 s2 -> s3). Saved spec files alone are not enough: a spec may have been edited after queueing.
