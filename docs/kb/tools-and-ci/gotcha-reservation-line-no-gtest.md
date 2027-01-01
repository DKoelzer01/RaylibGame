---
id: tools-and-ci.gotcha-reservation-line-no-gtest
title: A version reservation line has no gtest, and code_worker takes at most 6 files
kind: gotcha
area: tools-and-ci
topics: [code_worker, specs, protocol, reservations]
sources: [tools/ci/static_checks.sh, tools/ci/reservation_clash.sh, tools/ci/protocol_reservations.txt, tools/llm-bench/server/mcp-patches/patch_mcp_local.py, "#4326", "kb proposal #1899"]
paths: [tools/ci/static_checks.sh, tools/ci/protocol_reservations.txt, tools/llm-bench/server/mcp-patches/patch_mcp_local.py]
confidence: code-verified
supersedes: []
verified: 2026-12-22 f2a87f10 kb-tools-batch4
status: draft
---
`tools/ci/protocol_reservations.txt` is read by static check 6 and `tools/ci/reservation_clash.sh` (check 7); no gtest reads it. A chunk that only adds a reservation line has no test to name: say "no test" in its spec.

`code_worker` refuses a job with more than 6 files (`files: 1-6 repo-relative paths`, `tools/llm-bench/server/mcp-patches/patch_mcp_local.py`). A change that bumps a version and touches more, such as a new part type with its data files, goes in as two batch chunks: code and data with the test, then the reservation line alone. See tools-and-ci.contract-version-reservations.
