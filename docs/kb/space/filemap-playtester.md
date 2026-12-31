---
id: space.filemap-playtester
title: "AI playtester: module map and where each verb's targets are defined"
kind: filemap
area: space
topics: [playtester]
sources: ["src/space/ptaction.cpp", "src/space/ptparse.cpp:PtParse_Action", "src/space/ptrun.cpp:PtRun_Step", "#3086"]
paths: [src/space/ptaction.cpp, src/space/ptparse.cpp, src/space/ptpolicy.cpp, src/space/ptrun.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
Files (src/space): ptaction.cpp runs every verb (unknown: code "unknown"); ptparse.cpp parses lines; ptobserve.cpp renders
the observation; ptstall.cpp stall rules; ptrun.cpp run loop; ptreport.cpp report files; ptpolicy.cpp scripted tier-0
walkthrough and tip; ptpolicyllm.cpp and ptllm.cpp the model policy and transport; ptmonkey.cpp random policy.

Verb targets (ptaction.cpp unless said):
- goto: the list in `PtAct_GotoUnknown`; `goto machine <name>` looks in `gMachines` (filled by place).
- gather: tree, stone, bush only.
- mine: the table `PtAct_MineMaterials`.
- equip/eat: the inventory; eat also needs `Survival_IsFood`.
- craft: `itemDB.recipes()`; for the scripted and monkey policies, "craft planks" picks the species in `PtPolicy_Resolve` (ptpolicy.cpp).
