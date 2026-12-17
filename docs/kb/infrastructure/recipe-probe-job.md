---
id: infrastructure.recipe-probe-job
title: Probe job: a code_worker job that only writes a docs/ findings file, to read what the delegate cannot
kind: recipe
area: infrastructure
topics: [code_worker, probe, delegates]
sources: [tools/llm-bench/run.sh, tools/llm-bench/worker.sh, tools/llm-bench/bin/mini_agent.py, "#3563"]
paths: [tools/llm-bench/run.sh, tools/llm-bench/worker.sh, tools/llm-bench/bin/mini_agent.py]
confidence: session-claim
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
**When.** A delegate cannot read the code on its job base (a feature-branch base: `repo/` is a sparse staging copy and
`code_find`/`code_grep`/`code_body` index only staging, develop and ladder), but code_worker reads its own worktree on any pushed
base. Queue a probe job instead of guessing (used on #3563 on 2026-12-11).

**Recipe.** Same base as the planned fix; `files` = one NEW `docs/<probe>.md`; the spec opens "This job creates docs/<probe>.md
(a new file); it is the only file you may edit", then numbered steps: run the failing test and capture the failure, paste the
setup and the failing assert with line numbers, cite declarations as path:line, do the arithmetic, give a verdict and a
minimal fix. State that the named test still fails and that is expected (never change the assertion). The job returns
`tests_fail` BY DESIGN; read the findings from `code_worker_status` (the docs diff, `test_output_tail`, the summary).

**Traps.**
- `tools/llm-bench/run.sh` does `git add -N -- src tests resources tools docs`, and the job diff is `git diff`: a file written
  anywhere else (repo root, build/) is untracked, invisible in the diff, and the job ends `no_change`. Write findings under docs/.
- `mini_agent.py` edit/write accept only exact paths from `task.files` (no globs, no directories): list the findings file.
- The diff cap is `MAX_LINES=300` (`worker.sh`): a findings file over it ends `too_large`. Pin a budget in the spec (about 190
  lines; cut prose before verbatim excerpts); a too_large job's status still returns the diff truncated at the cap. (session-claim)
- The write tool refuses to create `docs/probe-*.md` when a same-named file exists in the checkout; rename. (session-claim)
