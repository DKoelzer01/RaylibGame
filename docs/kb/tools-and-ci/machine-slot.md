---
id: tools-and-ci.machine-slot
title: The machine slot (tools/slot.sh) - one session runs the game at a time
kind: subsystem
area: tools-and-ci
topics: [slot, machine, quiet-window, playtest]
sources: [tools/slot.sh, .claude/hooks/machine-guard.ps1, CLAUDE.md#The machine slot, "#1477", "#2065", "#2880", "#4012"]
paths: [tools/slot.sh, tools/slot.tests.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-14 63e387ca Tools and CI
status: reviewed
---
The user's PC has one GPU and the user plays on it. `tools/slot.sh` is a cooperative lock that the machine guard
enforces (`tools-and-ci.machine-guard`).

**Commands**
- `tools/slot.sh request <minutes> [quiet] <what>`: queue and wait (polls every 10 s, up to 60 min); prints
  `GO: ...` when the machine is yours. Run it in the background and act on GO.
- `tools/slot.sh take <minutes> [quiet] <what>`: take it only if free.
- `tools/slot.sh extend <minutes>`, `free`, `status`, `wait-quiet` (blocks up to 30 min until someone else's quiet
  window ends).
- For hooks and scripts: `holds`, `holder-info`, `quiet-other`, `queue-rm`, `queue-top`.

**Rules the script applies**
- A hold is at most 15 minutes; only the names `playtest` and `regression` may hold longer.
- A hold expires on its own 120 s after its end time, so a crashed session cannot block the queue.
- A queued request line carries a trailing heartbeat field: epoch seconds the waiter last saw the line (line format
  contract: `tools-and-ci.contract-slot-queue-line`). `queue_beat` in `tools/slot.sh`, run under the mutex by
  `status` (via its sweep), `take`, `request` (at enqueue and on every pass of its wait loop), `free`, `queue-rm` and
  `queue-top`, refreshes the caller's own line and drops lines whose heartbeat is stale beyond the limit stated in
  `queue_beat`, so a live waiter drops a dead head on its next poll pass (every 10 s) once the line is stale. A line without the heartbeat field (an
  older `slot.sh` line) is stamped fresh on first sight. `holds`, `holder-info`, `quiet-other`, `extend` and
  `wait-quiet` do not sweep. Tests: `tools/slot.tests.sh` in a throwaway repo (`tools-and-ci.recipe-slot-throwaway-repo-test`).
- The holder's name is the worktree folder, or `SLOT_NAME` when set (the coordinator uses `playtest`).
- `free` by a session that holds nothing removes its own queued requests (#2880); `free --force` frees someone
  else's hold.
- It warns when C: has under `SLOT_DISK_WARN_GB` (default 20) GB free (#2065).

**State** lives in the main checkout, shared by every worktree: `.machine-lock` (one line
`holder|mode|until|what|session`), `.machine-queue`, and the mutex folder `.machine-lock.d`.

**Quiet mode** means nobody else compiles or runs: take it for timing, A/B runs and screenshots. During someone
else's quiet window the guard refuses builds; use `tools/sandbox.sh` meanwhile.

**What needs the slot:** `game.exe`, `game_tests`, benches, captures, scenarios, `tools/regression.sh`. What does not:
a build outside a quiet window, `tools/sandbox.sh`, anything on the runner.

Why: perf numbers are invalid while another session compiles; two games at once stalled each other's tests; a bench
during a playtest disturbs the user.

Do not: hold the slot while waiting for something else; take it while the holder is `playtest`; delete the lock
files by hand (`free --force` is the tool); run the script under busybox (`tools-and-ci.gotcha-busybox-bash`; it
re-runs itself under Git's bash when it can).
