---
id: tools-and-ci.switch-quiet-slot
title: RAYLIBGAME_QUIET_SLOT is read into the results stamp, but no tool sets it
kind: switch
area: tools-and-ci
topics: [perf, scenarios, machine-slot]
sources: [src/space/scenario.cpp, tools/slot.sh, tools/quiet.sh, tools/perf_check.sh, "#2433", "kb proposal #1914"]
paths: [src/space/scenario.cpp, tools/slot.sh, tools/quiet.sh, tools/perf_check.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-22 f2a87f10 kb-tools-batch4
status: draft
---
`results.json` has `stamp.quiet_slot`, true only when the env var `RAYLIBGAME_QUIET_SLOT` starts with `1` (`src/space/scenario.cpp`). The comment there says `tools/slot.sh`'s quiet holder sets it, but no script or workflow does (searched 2026-12-22), so the field is false unless you export the variable yourself. Do not read `false` as "the machine was busy".

`tools/perf_check.sh` does not read the field: it refuses to start when `tools/slot.sh status` shows a quiet window held by someone else, and judges timing validity from `stamp.timing_valid`.
