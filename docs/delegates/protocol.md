# Delegate protocol (#2990, part of #2986)

How a coordinating Claude session hands a task to a **delegate** (a local-model session, e.g. Qwen4, that refines the
spec and runs code_worker batches) and what the delegate hands back. Both sides are plain Markdown with the headings
below, so a script can check them and a person can read them.

## 1. The envelope (coordinator -> delegate)

Launch a delegate with `tools/delegate.sh <envelope.md> [name]` (run it in the background; DELEGATE_MODEL=auto|pc|server picks the Qwen4, #3108).

```
# Task: <one line>
issue: #N (<title>)            area: <kb area>           base: staging
budget: <max code_worker jobs>, <max wall time>        reviewer: <session that reads every diff>
## Goal
What must be true when the task is done, in the user's terms. One behaviour per task.
## Known
Facts the coordinator already has: the cause if known, the files and functions (path:symbol), values to keep,
the test that must pass. Card ids to read first (kb_get).
## Constraints
What not to touch; protocol/save rules; user decisions that apply (decisions.md date).
## Escalate when
Conditions that stop the delegate and come back: a decision only the user can make, a change outside the listed
files, a test that cannot be written, two failed jobs on one chunk, any doubt about a card marked session-claim.
```

### Envelope kinds (user, 2026-12-10, #3605; v2 #3614; v3 user 2026-12-11, #3623: subagents review only)
Add a line `kind: build | review | triage` under `issue:` (no line = `build`). **Nobody checks a spec before it is
queued (v3):** the requester (a Claude subagent) reviews the result, the report and the batch's diffs once it passes. A
wrong spec or diff comes back as a new envelope of the same kind whose Known section names what was wrong (or the chunk
is resubmitted from its saved spec); a second miss goes to the requester's coordinator.
- **build** (the default flow): the delegate reads the pinned code, writes the spec chunks (section 1 size limits, chunk
  rules in tools/llm-bench/worker-rules.md section 3), runs `spec_lint` and queues them as ONE code_worker batch
  (section 2). It does not stop for a check between spec and queue. A task too big for one envelope is split into
  several `build` envelopes, each queueing its own batch (later ones may base on an earlier job's result commit sha):
  by the requester up front, or by the delegate itself as a split plan (section 2, "Split plans"). **Split by file (user 2026-12-11, #3627):** give chunks disjoint file sets wherever the work allows;
  chunks of one batch that share a file run one after another, independent ones run side by side.
- **investigate** (a `build` or `triage` envelope whose Goal is a question, user 2026-12-11, #3627): "why does X
  happen" work. The delegate reads the code with the lookups, may queue probe or scenario jobs (budget as given) and
  reports findings with `file:line` evidence and a ready-to-send `build` envelope for the fix. The requester reviews
  the findings instead of reading the code itself; visual or screenshot checks stay with the requester.
- **spec** (kept for design questions only, budget 0 jobs): writes `out/spec.md` and queues nothing, when the
  coordinator wants a design read before any code; not part of the normal change flow.
- **review** (budget 0 jobs): Known names the batch (`code_worker_batch`) or the job ids, the issue's acceptance points
  and anything to watch. The delegate reads every job's diff and its test result and reports one verdict per job under
  "Done": `<job id> ok | nit | wrong | unsure: <file:line> <why>`, plus, for `wrong`, the spec change that would fix it.
  It queues nothing.
- **triage** (budget 0 jobs): Known names the CI run (`ci_summary` or `gh_ci_summary` id) or the failing test and the
  branch. The delegate reads the summary (and only the log lines it needs) and checks tools/ci/known_failures.txt. It
  reports per failure: known (#N) or new, the likely cause with `file:line` evidence, and a ready-to-send `build`
  envelope for the fix under "Escalations". It queues nothing.

### Envelope checklist (from the UI/UX pilot, #3024; each line is a run that was lost without it)
- **Reading cap:** "spend at most 15 minutes reading before writing specs". Without it a delegate in a large UI file read
  and re-specced for ~2 h (run 5); with it specs were queued in ~10 min (run 6).
- **Pin the code a chunk changes:** for a file over ~600 lines give the functions, their line ranges and the insertion
  points, so the delegate reads those and not the whole file.
- **Pin how a scenario reaches its screen:** the hook or flag that opens it (e.g. a `*_TestCreate(seed)` hook), never
  "start a New World" left open. A bench flag such as `--test-menus` drives its own flow and is not an entry point (run 7).
- **Window-only checks are the reviewer's:** the sandbox is headless; anything that needs a drawn screen (menus, the
  bake screen, captures) is run by the reviewer on the PC. code_worker's usual `test_cmd` covers unit tests; it can run a headless scenario
  as `test_cmd` (card tools-and-ci.gotcha-code-worker-runs-scenarios), but the reviewer runs anything that needs a window.
- **Never delete or reset shared state:** caches (the erosion bake cache), saves, other sessions' build dirs.
- **One behaviour per run:** a UI wiring task with many design points is split by gesture or step (run 5 had 8).

### Size limits (user, 2026-12-08; delegate-pipeline review, 2026-12-08)
- Envelope: at most **3 chunks**, a budget of at most 3 jobs (over 6 is refused; `delegate_request` warns over 3, over
  4 Goal items, no reading cap, an envelope over 8 KB, HTML entities), about 3 source files, under about 400 new or changed
  lines in total, one behaviour (two diagnose-and-fix items at most). A new module over 150 lines is one envelope,
  pre-split into header, core and tests.
- **No plan document over about 8 KB:** paste the 1-2 KB that matter or name sections with line ranges.
- Each code_worker spec at most **2.5 KB**, expected diff at most about **100 lines**, 1-2 files, one test filter.
  Chains of at most 3 jobs, riskiest last; independent chunks go in their own batch.
- Do not use a delegate for a task already pinned line by line, or one that only resubmits saved specs: queue those
  directly.
- Requesters pass `coordinator="pilot 1"` or `"pilot 2"` to `delegate_request`: each coordinator has its own quota of
  3 pending tasks and the runner alternates between them.
- Plain text only: write `&`, `<`, `>` as themselves, never as `&amp;` or `&lt;` (an escaped signature fails the job).

## 2. What the delegate does
1. Read the cards: `kb_for_paths(files)` (read_first first), `kb_search` for the task, `kb_get` each one that applies.
2. Look the code up on the envelope's `base:` branch; never guess a name or value. On the runner, `repo/` is a
   read-only copy of the base: Read and Grep it (the `code_*` lookups index staging, ladder and develop only, so on any
   other base they show the wrong code). **Read only your own folder** (`repo/`, `docs/`, `out/`): never code_worker's
   live work tree (`~/llm/bench/jobwork`), `~/mcp-stack/code`, other runs' folders or session transcripts; they hold
   other jobs' changes, not the base. Without `repo/` (the PC launcher) and a non-indexed base, escalate and ask for
   the code in the envelope rather than reading another tree. Do not read a plan or research document over about 8 KB: read the
   sections the envelope names. (A reader with a checkout uses `git show <base>:path`.)
3. Write the chunks (tools/llm-bench/worker-rules.md section 3), run `spec_lint` on each, fix what it finds.
4. Save each chunk's final spec to `out/chunks/<chunk>.md` and queue the batch (code_worker).
5. Write every fact it learned that the cards lacked or got wrong as card edits in a docs chunk of the same batch
   (`docs/kb/<area>/<card>.md`, plus the `docs/kb/INDEX.md` line for a new card), queued with the code chunks (user,
   2026-12-13). The batch's review subagent checks them with the code and they merge in the same PR. A run with no
   batch (investigation, triage) proposes them with `kb_propose` instead, at most about 10 a run. Only facts that hold
   on staging or develop (user, 2026-12-10, #3642): a fact true only on a feature branch stays in the report, marked
   `branch <name>: re-propose after merge`, and is neither written nor proposed. Tool complaints (spec_lint, caps) are
   not facts either: report them in "Not done / blocked".
6. Report and exit as soon as the batch is queued (status `queued`); it does not wait for the jobs (#3024 pilot: runs 5-7
   held a large context on the shared model for hours while their jobs sat in the queue). The reviewer collects the
   batch (`code_worker_batch`), reads every diff and resubmits a wrong chunk from its saved spec, or launches a new
   delegate with a sharper envelope.

### Split plans (user, 2026-12-13)
After step 2, a **top-level** `build` delegate checks whether the task fits one batch. It splits when the work needs
more than 3 chunks or more than 6 jobs, or holds several independent parts (separate behaviours, separate file sets
that could merge on their own). It does **not** split when:
- the envelope says `no-split` (in Constraints), or
- it is itself a part (its prompt says "part of <parent>"; a part never splits again: if it still does not fit, it
  reports `escalated`), or
- the pieces must land together (one would break the build or a test without the other): that is one part, or an
  escalation if it is still too big.

To split, write 2-4 parts to `out/split/1.md`, `out/split/2.md`, ... Each part is a full envelope (section 1: Task,
base, issue, kind, Goal, Known, Constraints, Escalate when, reading cap, budget) plus:
```
## Owns
- <path>          (every file this part may change; no file in two parts)
```
Order the parts so a later part that needs an earlier one's code says so in Known ("bases on part 1's result").
Then write REPORT.md with `status: split`, one line per part under "Done" (`<n>: <task line> - owns <files>`),
"New facts learned" as usual (proposed with `kb_propose`, since there is no batch), and stop. It writes no specs
and queues no jobs. A part does only its own Goal and changes only its Owns files.

## 3. The report (delegate -> coordinator)

```
# Report: <task line>
status: queued | split | partial | blocked | escalated
## Done
What changed, branch or job ids, the tests that now pass (names), evidence.
## Jobs
<job id> <chunk> <spec file> <spec_lint verdict>
## Not done / blocked
What and why; what would unblock it.
## Escalations
Questions only the coordinator or user can answer, each with the delegate's recommendation.
## New facts learned            (required; "none" is an answer)
- <fact> -> chunk <chunk> (card <card id>) (no batch: kb_propose #<proposal id>; or: branch <name>: re-propose after merge)
## Cards that misled me
- <card id>: what was wrong (also corrected in the docs chunk, or proposed when there is no batch)
```

A report without "New facts learned" is incomplete. Card edits in a batch are checked by the batch's review subagent.
For a run with no batch, the coordinator reviews its proposals (`kb_proposals`) with the report and closes each one
(`kb_proposal_close`); accepted ones become cards in its next docs/kb PR.

**No volatile values in cards (#3893):** a card names where a value lives (`kNetProtocol` in netproto.h, the save
version, a tier bound, a known-failures line), never the value itself, and never "as of <date>" states of data
files or issues. Such values go stale within one merge cycle; proposals that pin them are rejected or rewritten.

**Review at 100, now a backstop (user, 2026-12-12, #3893; 2026-12-13):** most facts now arrive as card edits in their
batch (step 5), so the queue holds only proposals from runs with no batch that their coordinator has not closed yet.
If 100 are ever open, the Planner reviews all of them. It closes duplicates, dated states and stale facts itself, and gives the rest to the owning lanes as card-writing
lane tasks (by area; one docs PR per lane), which verify session-claims, write the cards and close each proposal as
merged or rejected. The server adds a `planner` lane task when the open count reaches 100.

## 4. Who may do what
Delegates run as a `delegate-N` MCP identity: every read-only tool (lookups, `spec_lint`, the `kb_*` reads,
`kb_propose`) and code_worker within a budget; the exact list, the budget and the launcher's flags are in
docs/delegates/allowlist.md (#2996). They do not push, merge, label PRs, close proposals or post outside the task.
Anything else is an escalation.
