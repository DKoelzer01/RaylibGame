# Requester checklist (delegate protocol, #4405)

For the requester (coordinator) that writes envelopes and reviews delegate results. This file is NOT
inlined in delegate prompts; the delegate's rules are in docs/delegates/protocol.md.

## Envelope checklist (from the UI/UX pilot, #3024; each line is a run that was lost without it)
- **Reading cap:** "spend at most 15 minutes reading before writing specs". Without it a delegate in a
  large UI file read and re-specced for ~2 h (run 5); with it specs were queued in ~10 min (run 6).
- **Pin the code a chunk changes:** for a file over ~600 lines give the functions, their line ranges
  and the insertion points, so the delegate reads those and not the whole file.
- **Pin how a scenario reaches its screen:** the hook or flag that opens it (e.g. a `*_TestCreate(seed)`
  hook), never "start a New World" left open. A bench flag such as `--test-menus` drives its own flow
  and is not an entry point (run 7).
- **Window-only checks are the reviewer's:** the sandbox is headless; anything that needs a drawn screen
  (menus, the bake screen, captures) is run by the reviewer on the PC. Window checks are the reviewer's.
- **Never delete or reset shared state:** caches (the erosion bake cache), saves, other sessions' build dirs.
- **One behaviour per run:** a UI wiring task with many design points is split by gesture or step
  (run 5 had 8).

## Envelope history and server-side limits
- Kinds: `kind: build | review | triage` was added under `issue:` (user, 2026-12-10, #3605); v2 (#3614);
  v3 (user, 2026-12-11, #3623): subagents review only - the requester reviews the result, report and
  batch diffs once they pass. A wrong spec or diff comes back as a new envelope of the same kind whose
  Known names what was wrong (or the chunk is resubmitted from its saved spec); a second miss goes to
  the requester's coordinator.
- Investigate and split-by-file (user 2026-12-11, #3627): give chunks disjoint file sets wherever the
  work allows; chunks of one batch that share a file run one after another, independent ones side by side.
- Size limits (user, 2026-12-08; #4510): the numbers live in `docs/rules/limits.json`, stated in protocol.md
  rules 3 and 7; server-side, `delegate_request` refuses a budget over 3 jobs (4-6 warn until 2026-12-22).
- Quota: requesters pass `coordinator="<lane>"` to `delegate_request`. A lane aims to keep 2-3 delegates queued
  ahead; the server caps it at 6 queued or running per lane, 10 for a focus (priority 1) lane, and the runner alternates between lanes.
- Plain text only: write `&`, `<`, `>` as themselves, never as `&amp;` or `&lt;` (an escaped signature
  fails the job).
- Pilot history (#3024): runs 5-7 held a large context on the shared model for hours while their jobs sat
  in the queue; hence a delegate reports and exits once the batch is queued.

## Proposal backstop (user, 2026-12-12, #3893; 2026-12-13)
Most facts now arrive as `kb_propose` from runs with no batch whose coordinator has not closed them yet.
If 100 are ever open, the Planner reviews all of them. It closes duplicates, dated states and stale facts
itself, and gives the rest to the owning lanes as card-writing lane tasks (by area; one docs PR per lane),
which verify session-claims, write the cards and close each proposal as merged or rejected. The server
adds a `planner` lane task when the open count reaches 100.
