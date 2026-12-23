---
id: space.gotcha-machineact-insertslot-sites
title: MachineAct_InsertSlot has three call sites; a new parameter needs a default or all three must change
kind: gotcha
area: space
topics: [machineact, ui, callers]
sources: [src/space/machineact.cpp:MachineAct_InsertSlot, src/space/machineact.h, "#526"]
paths: [src/space/machineact.cpp, src/space/machineact.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 coordinator-15 fact-check
status: draft
---
**Trap:** `MachineAct_InsertSlot` (defined in `src/space/machineact.cpp`, prototype in machineact.h) takes trailing default arguments (`centi = 0`, `data = {}`, `fresh = -1`) and has exactly three call sites: gameui.cpp twice (both chest inserts: an item with its own record, and a plain stack) and main.cpp once. A new parameter without a default forces edits at all three sites, and the main.cpp one is far from the UI code. Following the existing pattern, give a new parameter a default and the callers stay untouched; reserve the no-default form for parameters every site must pass explicitly.
