# code_worker: the full rule

Moved from CLAUDE.md (#3584). CLAUDE.md keeps the summary: every code edit goes through code_worker; no manual edits of src/, tests/, resources/ or tools/ while it can do the task.

- **code_worker, STRICT RULE (#2214; user 2026-11-28, made strict 2026-12-01):** every code edit goes through the
  deweyserver MCP `code_worker`, in every session (feature sessions, subagents, the coordinator). **No manual edits
  of source, tests, shaders or data** (`src/`, `tests/`, `resources/`, `tools/`) with Edit, Write or sed while
  code_worker can do the task. This holds until the user lifts it, or code_worker shows it can't carry it (below).
  - **How:** batched (`batch="<name>"`, several independent chunks at once). Read code_worker's own help for the size
    and step limits (they change with the model; don't copy them here). A job that exceeds them is split, not edited by hand.
    Pin every value, name, input and the test in the spec; for files over ~1,000 lines give the function, its line range
    and the insertion point; test+fix chunks set `must_fail_on_base=true`. Build and test in the sandbox
    (`tools/sandbox.sh`); `code_worker_batch(name)` gives one `apply` command.
  - **apply_batch override (user 2026-12-15):** `apply_batch` refuses a chunk whose local review verdict is
    "wrong" unless called with `override=<reason>`; the reason goes in the PR body. A `review.json` flag can
    describe an earlier job diff rather than the merged diff, so a valid reason may read "flag is on an earlier job
    diff; the merged diff is X" (audit of 17 flagged batches 2026-12-15: 4 real, 13 false alarms).
  - **Workflow edits (Planner ruling 2026-12-15):** any batch touching `.github/workflows/` needs the Planner's review before its PR is labelled ready; workflow files stay inside code_worker scope.
  - **Delegates first (user, 2026-12-08, #3184):** prefer a Qwen4 delegate (`delegate_request`, `tools/delegate.sh`) for
    writes; call code_worker directly only for what a delegate can't take.
  - **Waiting (user 2026-12-08 #3184, #3221; reworked 2026-12-10 #3584):** after submitting code_worker jobs or a delegate,
    start ONE background wait: `powershell -NoProfile -ExecutionPolicy Bypass -File tools/coord/wait-jobs.ps1 -Jobs
    <id>,<id> -Delegates <name>` via the Bash tool with `run_in_background: true`, then do other work or end the turn; the
    session wakes when it exits (exit 0 all done, 2 still pending after `-MaxMinutes` (default 180): start it again, 3 MCP
    unreachable). Subagents (whose turn ending ends them) run it in the foreground with `-MaxMinutes 9` and a 600000 ms
    tool timeout, repeating until exit 0. No repeated `code_worker_wait` / `delegate_wait` polling calls. Then pick up the
    result (`delegate_report`, the job output). (Two coordinators idled for hours on 2026-12-08 after ending a turn with a
    job or delegate pending and nothing to wake them.)
  - **Review (reworked 2026-12-10, #3605, #3614; v3 2026-12-11, #3623):** specs are not checked before they are queued
    (the `build` delegate writes and queues them). Every diff is read after the batch passes, in three layers. A `review`
    delegate does the first pass (one verdict per job: ok / nit / wrong, with the line and why), and Haiku gates answer
    the mechanical yes/no questions (diff inside the job's files, named tests ran and passed). The topic subagent
    reviews those verdicts and the delegate's report against the issue and opens the diffs the delegate or a gate
    flagged. The coordinator does the final review before `ready` (passing tests don't prove it right). Nits only: apply
    as-is. Anything else: send it back to a delegate (a new request, or the chunk resubmitted from its saved spec) and
    rerun the chunk, don't patch the diff by hand. **Trailers:** a commit that applies code_worker output keeps
    `Code-Worker: <local model>` (from the job); missing trailers make the commits unauditable. Each batch names its
    reviewer in the PR body (the coordinator who does the final review).
  - **Manual edits allowed only when** code_worker can't do the task: a job failed twice after the spec was
    sharpened, the change needs a visual or interactive loop (shaders, camera, UI feel: you tune it with captures),
    a design or multi-file refactor too big for one chunk even when split, a protocol/save change, deweyserver or the
    model is down or art-mode is on (jobs fail then), a one-line fix to code_worker's own output or to docs, or a hook or PowerShell script change whose tests run only on the PC (`hook-tests`),
    or, until Thu 2026-12-24 11:00 CST only, work done by a Claude subagent while there are no local delegates or code_worker jobs (`claude-only`; decisions.md, "Claude subagents in every topic lane until Thursday 12-24"; guard exception approved by the user 2026-12-21, 18:16 CST; the guard refuses the keyword from that instant on, and the PR body lists the hand-edited files),
    or work for S0 as the default water, done by a Claude subagent (`s0-default`, until S0 is the default; then the keyword goes), or any task
    of a Claude subagent while local mode is on (`local-mode`; the guard accepts it only while `~/llm/LOCAL_MODE` exists) (both: guard
    exceptions approved by the user 2026-12-24, 21:0x CST; the PR body lists the hand-edited files),
    or a pure keep-both merge-conflict join while merging staging into a branch (`merge-join`, user 2026-12-13): keep
    both sides as they are, with no other change, under a code slot. A conflict that needs new code goes back to a
    delegate. CI tests the result.
    Say so in the PR body: "manual edit: <file>, <why code_worker couldn't>".
    Hook-enforced (#3612): `.claude/hooks/edit-guard.ps1` refuses edits under src/, tests/, resources/, tools/ unless `build/manual-edit.txt` (gitignored) has a first line naming one of: failed-twice, visual-loop, big-refactor, protocol-save, server-down, one-line, hook-tests, merge-join, s0-default, local-mode (only while local mode is on; both only in the Linux port `edit_guard.py`), claude-only (until Thu 2026-12-24 11:00 CST). Off: RAYLIBGAME_EDIT_GUARD=0.
  - **Issues:** if code_worker keeps failing for a reason that isn't your spec (model, tool, server), file an issue
    (area Tools and CI), tell the coordinator, and fall back to manual edits for that task only.
  - Architecture, high-level design, planning and the final review stay with Claude sessions; delegates draft specs,
    splits, queueing, first-pass reviews and CI triage (CLAUDE.md, "Local models draft, Claude reviews"); subagents
    review the results only (#3623); Haiku runs the mechanical gates, and reviews docs-only, test-only and all-clear
    batches (sessions.md, "Review subagent model by batch", user 2026-12-13); code_worker writes the code.
  Notes: `Z:\claude-media\research\inputs\code_worker-pilot-notes.md`.
