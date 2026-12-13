---
id: progression.contract-researchgate-test-hooks
title: ResearchGate test hooks: SelectTeam pins the team, GateOn opens the gate, and MilestoneMet ignores the gate
kind: contract
area: progression
topics: [tests, research, researchgate]
sources: [src/space/researchgate.cpp:selectedTeam, src/space/researchgate.cpp:ResearchGate_Team, src/space/research.cpp:Research_Team, "#542"]
paths: [src/space/researchgate.cpp, src/space/research.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 p2-122
status: draft
---
**Contract.** `src/space/researchgate.cpp` carries test hooks that production code shares: a file-static `selectedTeam` int, 0 meaning unset; `ResearchGate_SelectTeam(n)` pins a team and `ResearchGate_Team()` returns `Research_Team(selectedTeam ? selectedTeam : ResearchTab_Team())`. A test that pins a team must restore it with `ResearchGate_SelectTeam(0)`. `Research_Team(int)` (`src/space/research.cpp`) is a `std::map` `operator[]`, so any index is safe: team 7 inserts an empty entry rather than failing. A `GateOn` guard struct in the test file turns the research gate on for the test's duration. Note: `ResearchGate_MilestoneMet` ignores `ResearchGate_On()` and checks only the tier gate mode.
