---
id: tools-and-ci.switch-perf-budgets-enforce
title: PERF_BUDGETS_ENFORCE - runner perf budgets are report-only
kind: switch
area: tools-and-ci
topics: [perf, runner, budgets, provisional]
sources: [tools/ci/perf_budgets.sh, tools/ci/perf_budgets.txt, .github/workflows/selfhosted.yml, docs/notes/testing.md, "decisions.md 2026-11-29 (perf review)", "#1690", "#2412"]
paths: [tools/ci/perf_budgets.sh, tools/ci/perf_budgets.txt, .github/workflows/selfhosted.yml]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Tools and CI
status: reviewed
---
Read by `tools/ci/perf_budgets.sh`. **Default `0`; the workflow sets `0`.**

The `perf` job (only on a dispatch with `perf=true`, any tier, #3568) runs the `tag:budget` scenarios 3 times under the
exclusive GPU lock and compares the medians with the GPU vendor's limits: `tools/ci/perf_budgets.txt` for NVIDIA,
`tools/ci/perf_budgets_<vendor>.txt` otherwise (`perf_budgets_intel.txt` is uncalibrated: no entries). The vendor comes
from the GL renderer in each `results.json` (`stamp.gpu`), then the `GPU:` / `HEADLESS: EGL` lines in
`PERF_BUDGETS_GPU_LOG`, then `PERF_BUDGETS_VENDOR` (the runner's environment); `PERF_BUDGETS_FILE` overrides the file.
A vendor not known, runs on different GPUs, or a file with no entries: nothing is judged, the numbers are listed. Over a limit by up to 20% is flagged; by more is "over". With
`PERF_BUDGETS_ENFORCE=1` "over" exits 1; with `0` it prints "would block" and exits 0. A limit of 0 is not judged.
`docs/notes/testing.md` gives how the limits were set: the day's median x1.25 for means, x1.35 for p95 (provisional).

Ruling (decisions.md, perf review 2026-11-29, #2412): the PC is the perf authority; runner budgets only report.
Turning enforcement on is the user's decision. The PC's own check is `tools/perf_check.sh` against
`tools/ci/perf_baseline_pc.txt` (quiet slot, `-O3` build).

For a spec: do not cite a runner budget line as a pass or fail of a perf change.
