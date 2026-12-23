---
id: core.contract-playtest-verdict-chain
title: "PtRun verdicts: PASS, stalls and turn_budget are decided once per turn, in that order; the report is written on the verdict frame"
kind: contract
area: core
topics: [playtest, ptrun, stalls]
sources: ["src/space/ptrun.cpp:PtRun_Step", "src/space/ptstall.cpp:PtStall_Check", "src/space/ptreport.h", "src/space/ptmonkey.h"]
paths: [src/space/ptrun.cpp, src/space/ptstall.cpp, src/space/ptreport.h, src/space/ptmonkey.h]
confidence: code-verified
supersedes: []
verified: 2026-12-15 976d6569 kb-core-cards-3893h
status: draft
---
PtRun_Step (src/space/ptrun.cpp) returns false on the action-in-flight frames and on the pre-action frames that start a turn; it returns true only from the pre-action branch that sets the verdict. Before returning true it fills the log fields (policy, seed, commit, model, gameMin, handbook) and calls PtReport_Write(log, gCfg.outDir) when outDir is non-empty - src/space/ptreport.h says it writes report.md, milestones.csv, turns.jsonl, stalls.md and handbook.md into dir.

The verdict is decided once per turn, in the pre-action branch, in this order: "PASS" when obs.tier >= gCfg.goalTier; "stalls" when log.stalls.size() >= gCfg.maxStalls (default 4); "turn_budget" when gTurn >= gCfg.maxTurns; otherwise the policy's StopReason() when PtPolicy::Next returns false; if none holds, the turn advances (gTurn increments and the action begins).

Stalls: PtStall_Check (src/space/ptstall.cpp) returns a rule name (died, bad_reply, repeat_fail, loop, idle, no_progress) or an empty string; PtRun_NewStall records a stall when the rule is non-empty and differs from the rule checked on the previous action turn; an empty check also becomes that comparison value, so a rule repeated after an empty check is recorded again. The "stalls" verdict needs maxStalls recorded stalls (default 4; playtest/monkey sets it above its turn budget). A policy whose Next always returns true (PtPolicy_Monkey, src/space/ptmonkey.h, whose header says "the run ends on its turn budget") never reaches the StopReason() branch, so its run ends at the first of goalTier, maxStalls stalls or the turn budget.
