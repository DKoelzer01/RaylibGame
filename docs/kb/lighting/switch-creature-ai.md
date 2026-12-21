---
id: lighting.switch-creature-ai
title: Creature AI: RAYLIBGAME_AI_TIERS=0 runs every mind every update; #1650 distance tiers gone
kind: switch
area: lighting
topics: [creatures, ai, scheduling, switches]
sources: [src/space/animals.cpp:AiTiersOn, src/space/creatures.h:MindSched, "#3689", "#1650"]
paths: [src/space/animals.cpp, src/space/creatures.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 2bb2ac99 kbcards-lighting-4
status: draft
---
- AiTiersOn (animals.cpp): static const bool from RAYLIBGAME_AI_TIERS at startup; value starting with 0 = every mind decides every update ("as before #1650"); overload shows as reaction delay, never frame time.
- #1650 distance tiers gone from staging: no kEngagedRange, no AI kNearRange, no 0.2 s / 1.0 s mind periods. Replaced by #3689 MindSched (creatures.h): kBudgetMs 2.0, kMaxActive 200, kMaxEngaged 30, kDefaultMindMs 0.05. Mind_Plan: engaged first, round-robin, at most min(maxActive, budgetMs/perMindMs).
- Diagnostics (animals.cpp): RAYLIBGAME_CREATURE_SLOW=ms prints the time breakdown; gAiReused counts decisions reused between updates (#1650).
- Trap: kNearRange survives unrelated — creaturelegs.h 35 m (foot IK), waterfalls.cpp 300 m (foam), cavegas.cpp 40 m (gas). Citing kEngagedRange or the old mind periods in a card or test is stale.
