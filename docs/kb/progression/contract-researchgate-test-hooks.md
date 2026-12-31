---
id: progression.contract-researchgate-test-hooks
title: "ResearchGate test hooks: SelectTeam pins the team, GateOn turns the gate on, and MilestoneMet ignores the gate switch"
kind: contract
area: progression
topics: [tests, research, researchgate]
sources: [src/space/researchgate.cpp:selectedTeam, src/space/researchgate.cpp:ResearchGate_Team, src/space/research.cpp:Research_Team, "#542", src/space/research.cpp:Research_Load]
paths: [src/space/researchgate.cpp, src/space/research.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b coordinator-15-kbp1
status: draft
---
**Contract.** `src/space/researchgate.cpp` carries test hooks that production code shares: a file-static `selectedTeam` int, 0 meaning unset; `ResearchGate_SelectTeam(n)` pins a team and `ResearchGate_Team()` returns `Research_Team(selectedTeam ? selectedTeam : ResearchTab_Team())`. A test that pins a team must restore it with `ResearchGate_SelectTeam(0)`. `Research_Team(int)` (`src/space/research.cpp`) is a `std::map` `operator[]`, so any index is safe: team 7 inserts an empty entry rather than failing. A `GateOn` guard struct in the test file turns the research gate on for the test's duration. The gate is ON by default (`ResearchGate_On`, src/space/researchgate.cpp: on since ladder step L6b); `RAYLIBGAME_LADDER=0` or `ResearchGate_SetOn(bool)` turns it off; a test that turns it off must turn it back on. Note: `ResearchGate_MilestoneMet` ignores `ResearchGate_On()`: it answers from the `ResearchState` passed in and the tier's gate mode.

**Unit-test recipe** (the test block in src/space/researchgate.cpp). `ASSERT_TRUE(Research_Load())` first - src/space/research.h gives it the default path "resources/data/research.txt" and the tests run from the repo root - then the `GateOn` guard, then a default `ResearchState s;` meaning nothing researched: `ResearchGate_RecipeAllowed(s, id)` and `ResearchGate_PartAllowed(s, part)` are false for what a shipped node names until that node is done, and true for what no node names; `s.done.insert("<node id>")` opens that node's gates. Do not hard-code a node id: `ResearchGate_NodeForRecipe(id)` / `ResearchGate_NodeForPart(part)` return the gating node, or nullptr when no node gates it - assert it is non-null and use its `id` in `s.done`. A machine part is gated through both its PartType and its item's recipe: the BlastFurnace test checks that `ResearchGate_PartAllowed(s, PartType::BlastFurnace)` and `ResearchGate_RecipeAllowed(s, "blast_furnace")` are both false with nothing researched; it does not assert that they name the same node.
