---
id: tools-and-ci.gotcha-grep-c-or-echo-doubles
title: "grep -c prints 0 and exits 1 on no match, so a || echo 0 fallback prints the count twice"
kind: gotcha
area: tools-and-ci
topics: [shell, grep, ci-scripts]
sources: ["tools/ci/nogl_scenarios.sh", "tools/ci/shader_lint.sh", "tools/ci/wall_clock_check.sh", "tools/llm-bench/run.sh", "#4220", "#3893"]
paths: [tools/ci/nogl_scenarios.sh, tools/ci/shader_lint.sh, tools/ci/wall_clock_check.sh, tools/llm-bench/run.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 28ab14a9 kb-bash-gotchas-rsi-1523b
status: draft
---
**Symptom:** a match count comes back as the two-line string "0" plus "0" whenever a file has no matches, and a numeric comparison or arithmetic on it then fails. **Cause:** grep -c prints the count 0 and exits with status 1 when no line matches, so `keeps=$(grep -c pat file || echo 0)` captures grep's 0 and the fallback's 0. The exit-status half is visible in the repo: tools/ci/nogl_scenarios.sh, tools/ci/shader_lint.sh, tools/ci/wall_clock_check.sh and tools/llm-bench/run.sh all guard grep -c with `|| true` for exactly this reason. **Fix:** never chain `|| echo 0` onto grep -c; use `|| true` and keep grep's single 0 line, and default an empty value (grep printed nothing, e.g. a missing file) separately.
