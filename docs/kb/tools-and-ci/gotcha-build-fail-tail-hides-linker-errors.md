---
id: tools-and-ci.gotcha-build-fail-tail-hides-linker-errors
title: A code_worker build_fail result hides the linker's undefined-symbol lines
kind: gotcha
area: tools-and-ci
topics: [code_worker, build_fail, linker, test_output_tail]
sources: ["proposal #1670", "tools/llm-bench/worker.sh", "job 20261217-002356193-47fa"]
paths: [tools/llm-bench/worker.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-17 0d272892 lw23-kb-card-1670
status: draft
---

A code_worker result with status build_fail carries a test_output_tail built by tools/llm-bench/worker.sh: the last 25 lines of the run's test log (empty when the build never reached the test) plus up to 10 lines matching lowercase 'error' in the build log. A link failure's per-symbol diagnostics - the "undefined reference to" lines - contain no 'error', so they are dropped, and only the final "collect2: error: ld returned 1 exit status" survives; a make "Error 1" line is capitalised and drops too. The result exposes no log endpoint (only patch_url, bundle_url, apply, apply_http), so which symbol failed cannot be read from the job data: the agent's summary field, or verifying every symbol the diff references against the base branch, is the only evidence. Observed on job 20261217-002356193-47fa, whose diff's symbols were all present on staging.
