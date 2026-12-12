---
id: tools-and-ci.gotcha-static-checks-as-test-cmd
title: tools/ci/static_checks.sh is a valid test_cmd for YAML or script-only chunks, but needs BASH set
kind: gotcha
area: tools-and-ci
topics: [code_worker, test_cmd, static-checks]
sources: [tools/llm-bench/bin/testcmd.sh, tools/ci/static_checks.sh, tools/ci/prereview.sh, "#2926"]
paths: [tools/llm-bench/bin/testcmd.sh, tools/ci/static_checks.sh, tools/ci/prereview.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
`tools/llm-bench/bin/testcmd.sh` classifies a command that has no game or test-binary variable as KIND `plain` ("scripts,
static checks"): it needs no game build and takes its result from the command's exit code. So a chunk whose deliverable is
not C++ (a `.github/workflows/*.yml`, a data file, a script) can use `tools/ci/static_checks.sh` as its test_cmd. The rule
"a command that runs no test is refused" (#2926, see `tools-and-ci.gotcha-code-worker-runs-scenarios`) targets game
commands that only print help or lists, not static checks.

**Needs `BASH`.** `static_checks.sh` runs its sub-scripts through `"$BASH"` under `set -u` and never assigns it, so plain
`bash tools/ci/static_checks.sh` dies at the first sub-script call. Use `BASH=bash tools/ci/static_checks.sh`
(`prereview.sh` sets it itself, because a PATH `bash` may be busybox, #2324). Without a BASE argument it skips the history
checks but still runs check 5 (every scenario in exactly one runner step's tag list: this validates a workflow edit),
check 8 (`known_failures.txt` expiry) and check 10 (quarantine lines); `KNOWN_TODAY=<YYYY-MM-DD>` overrides "today" for 8
and 10. (That the code_worker harness accepts this exact command: unverified.)
