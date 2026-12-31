---
id: core.contract-playtest-turn-labels
title: "Playtest report turn labels are read back from STALL, TIP and result strings"
kind: contract
area: core
areas: [core]
topics: [playtest, ptrun]
sources: ["src/space/ptrun.cpp:PtRun_Step", "src/space/ptreport.cpp", "src/space/ptobserve.cpp", "src/space/ptaction.cpp"]
paths: [src/space/ptrun.cpp, src/space/ptreport.cpp, src/space/ptobserve.cpp, src/space/ptaction.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck-5495
status: draft
---
Each fresh stall appends ` | STALL <rule>: <hint>` to the result line, and a later tip ` | TIP <tip>` (20 turns or more
after the stall, only while its task is still open); both reach the next turn's observation (`LAST`). `ptreport.cpp` labels a turn "assist" when its obs holds
`| STALL ` or `| TIP `, and "shortcut" when its result text holds "travel charged" or "oracle found it". Rewording those
strings in ptrun or ptaction breaks the labels. Verdict order: `core.contract-playtest-verdict-chain`.
