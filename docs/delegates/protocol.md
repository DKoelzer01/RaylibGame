# Delegate protocol (#2990, part of #2986)

<!-- Parsed strings, do not change: envelope headings (# Task:, ## Goal, ## Known, ## Constraints,
## Escalate when, ## Owns), the `status:` line values, the out/REPORT.md, out/split/, out/chunks/ paths. -->

How a coordinating Claude session hands a task to a **delegate** (a local-model session that refines
specs and runs code_worker batches) and what it hands back. Both sides are plain Markdown with the
headings below, so a script can check them.

## Rules at a glance

One rule per topic, decision first, **default** in bold; these rules are the only place the numbers live.

1. Tests: every chunk names its tests (`TEST(Suite, Name)`, `SCENARIO("area/name")`) and `test_cmd`
   selects only those (`--gtest_filter=Suite.Name*`). `must_fail_on_base=true` only for a bug fix
   (tests use existing symbols; **default true**); **false** for a new feature (tests call symbols the
   chunk adds; **default false**), and say so in the chunk. `tests_missing` means a named test is
   absent from the diff: resubmit with exact names, never drop the test.
2. Escalate: **proceed by default**, noting doubt in the report. Stop with `status: escalated` only
   for: a user decision, a file outside Owns, a test that cannot be written, two failed jobs on one
   chunk, or a session-claim card contradicting the spec. Everything else is `partial` or `blocked`.
3. Counts: one batch holds **at most 3 chunks** (default and cap) and **3 jobs**; the envelope's
   `budget:` is the job cap, default 3. Anything over 3 chunks is a split (rule 4).
4. Split: a top-level `build` delegate writes a split plan (`status: split`, 2-4 parts) when the task
   needs over 3 chunks; otherwise it queues one batch. Never split on `no-split` Constraints, when you
   are a part, or when the pieces must land together (then escalate if still too big).
5. Report: write `out/REPORT.md` as soon as the batch is queued; the first line after the title is
   `status:` one of queued, split, blocked, escalated (rule 2) or partial, with the sections of
   section 3's template.
6. Facts: in a batch run, put facts about other cards in `kb_propose`; write a card only as a new file
   (`docs/kb/<area>/<id>.md` plus its INDEX.md line), never edit an existing one unless Owns lists it.
   A run with no batch: `kb_propose` only. Only facts true on staging or develop; a card names where a
   value lives, never the value, never "as of <date>" states.
7. Spec size: a chunk spec is at most **2,500 characters**, at most 3 files (1-2 is usual), one test
   filter, a diff of about 100 lines. Over 2,500 splits the chunk; 6,000 is refused.
8. Files: a chunk may change only the files in its job `files`; a split part's `## Owns` is the union
   of its chunks' files, no file in two parts. An unlisted file means escalate (rule 2).

## 1. The envelope (coordinator -> delegate)

Launch with `tools/delegate.sh <envelope.md> [name]` (run it in the background; DELEGATE_MODEL=auto|pc|server
picks the Qwen4, #3108).

```
# Task: <one line>
issue: #N (<title>)            area: <kb area>           base: staging
kind: build                    budget: 3
## Goal
What must be true when the task is done, in the user's terms. One behaviour per task.
## Known
Facts the coordinator has: the cause, files and functions (path:symbol), values to keep, the test that
must pass, card ids to read first (kb_get).
## Constraints
User decisions that apply. `no-split` forbids a split plan (rule 4).
## Escalate when
Rule 2's list, plus anything extra this task must stop on.
```

Add a `kind:` line under `issue:` (no line = `build`; history in docs/delegates/requester-checklist.md):

| kind | budget | what it does |
|---|---|---|
| build | as given | the default flow (section 2): read the pinned code, write the spec chunks (rule 7), run `spec_lint`, queue ONE batch (rule 3). |
| investigate | as given | a `build` whose Goal is a question: reads the code, may queue probe or scenario jobs, reports findings with `file:line` evidence and a ready-to-send `build` envelope for the fix. |
| spec | 0 | design questions only: writes `out/spec.md`, queues nothing. |
| review | 0 | Known names the batch or job ids; reads every diff and test result; reports one verdict per job under Done (`<job id> ok \| nit \| wrong \| unsure: <file:line> <why>`) plus the spec change that would fix a `wrong`. Queues nothing. |
| triage | 0 | Known names the CI run id or failing test and the branch; reads the summary and tools/ci/known_failures.txt; reports per failure known (#N) or new with the likely cause, and a ready-to-send `build` envelope under Escalations. Queues nothing. |

An envelope covers about 3 source files and one behaviour (two diagnose-and-fix items at most); a new
module over 150 lines is pre-split into header, core and tests. No plan document over about 8 KB. Do
not use a delegate for a task already pinned line by line, or one that only resubmits saved specs. The
server enforces the envelope cap, the quota and plain text only (never HTML entities):
docs/delegates/allowlist.md.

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
