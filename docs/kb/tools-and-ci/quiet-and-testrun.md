---
id: tools-and-ci.quiet-and-testrun
title: quiet.sh, testrun.sh, summarize_log.sh - run things without flooding context
kind: recipe
area: tools-and-ci
topics: [output, logs, testrun, quiet]
sources: [tools/quiet.sh, tools/testrun.sh, tools/summarize_log.sh, tools/cw-wait.sh, docs/notes/testing.md, "#1874", "#1876", "#2137", "#2213", "#2290"]
paths: [tools/quiet.sh, tools/testrun.sh, tools/summarize_log.sh, tools/cw-wait.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 tools-and-ci-verify
status: draft
---
**Foreground: `tools/quiet.sh [--label L] [--log FILE] [--tail N] [--max N] [--all] -- <command...>`** (#1876)
1. Runs the command with the full log in `build/logs/<label>-<time>.log` (logs older than 1 day are pruned).
2. Prints one line, `quiet: <label> exit=<rc> in <s>s, <n> lines -> <log>`, then: the first errors, distinct warnings
   (capped), every FAIL verdict, a PASS count (`--all` lists them), bench and scenario summary lines, and the last
   lines when the failure is unexplained.
3. Exits with the command's exit code, so `tools/quiet.sh -- cmake --build build/check -j 4 && tools/quiet.sh -- ...`
   gates the run on the build.

**Background: `tools/testrun.sh start|status|wait|stop|list|selftest`** (#2290), instead of a hand-written wait loop.
1. `tools/testrun.sh start <label> -- <command...>` starts the command through quiet.sh and returns at once; state
   and log are in `build/testruns/<label>/`.
2. `tools/testrun.sh wait <label>` blocks up to its deadline (default 900 s) and prints the summary. Exit codes: the
   run's own; 124 at the deadline; 125 when the process died without a result; 1 when a scenario's verdict is not
   PASS although the process exited 0 (#2137).
3. `stop <label>` ends the run's process tree. The machine slot rules apply to the command as to any run.

**A log that already exists: `tools/summarize_log.sh <file|-> [focus]`** (#2213) returns at most about 15 lines with
the exact errors and file:line. It asks the local model (`LOCAL_LLM`, timeout `LOCAL_SUMMARIZE_TIMEOUT`, default
90 s) and falls back to a plain filter when the model does not answer. For logs on deweyserver use the MCP
`summarize_log(path=...)`; for CI use `gh_ci_summary`, `ci_summary`, `runner_digest`.

**Waiting on code_worker: `tools/cw-wait.sh [--minutes N] <job-id>...`** polls the jobs every 30 s and keeps a
marker file fresh so the stop guard lets the turn end while it waits (`tools-and-ci.stop-guard`).

Rules (CLAUDE.md): every test batch has a hard 15-minute limit; check a run 15 to 45 s after starting it; never read
a raw CI or runner log into context when a summary tool answers.

Do not: pipe a build or test straight into the conversation; write `while ! grep ...; do sleep` loops without a
deadline; trust exit code 0 from a multi-scenario run without the PASS count.
