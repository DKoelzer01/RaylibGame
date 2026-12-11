---
id: ui-ux.contract-loadcancel-counters
title: LoadCancel counters are process-cumulative; the injection queue survives screens
kind: contract
area: ui-ux
topics: [scenarios, load]
sources: ["src/space/loadcancel.cpp:LoadCancel_Counts", "src/space/loadcancel.cpp:LoadCancel_Inject", "src/space/loadcancel.cpp:LoadCancel_Frame", "tests/scenarios/ui_cancel_load.cpp"]
paths: [src/space/loadcancel.cpp, src/space/loadcancel.h]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`LoadCancel_Counts(opened, confirmed)` returns process-cumulative totals nothing resets, so a scenario snapshots the baseline
before it triggers its own dialog. `LoadCancel_Reset()` clears only `open` and `shown`. The `LoadCancel_Inject` queue persists
across screens and is consumed one item per `LoadCancel_Frame` call (empty queue = None); `LoadCancel_Frame` runs only from
waiting screens, so queued answers survive title and New World frames. Frame semantics: dialog closed + ClickCancel (or Esc
or a real key) opens it (opens++); dialog open + Yes/Enter confirms and returns true (confirms++); Keep/Esc closes and
returns false. To cancel a bake screen: queue None frames, ClickCancel, more None frames, then Enter: one answer per
bake-screen frame (`ui/cancel-load` does this).
