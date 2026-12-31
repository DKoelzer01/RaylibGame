---
id: progression.gotcha-tiers-txt-task-order
title: "tiers.txt tier-0 task order is pinned by a scenario: never add, remove or reorder task lines"
kind: gotcha
area: progression
topics: [tiers, quest-book, scenarios, tests]
sources: ["tests/scenarios/quests_campfire_no_screen.cpp", "resources/data/tiers.txt", "src/space/survival.cpp:QuestBook_TaskDone", "#1728"]
paths: [resources/data/tiers.txt, tests/scenarios/quests_campfire_no_screen.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d9 kbp2-g1
status: draft
---
**The trap.** The quests/campfire-no-screen scenario (`tests/scenarios/quests_campfire_no_screen.cpp`, header cites #1728) completes a tier-0 quest BY TASK INDEX: it declares a task-index constant `kTask` near the top of the file, whose comment names the tier-0 task line in `resources/data/tiers.txt`, and checks `QuestBook_TaskDone(0, kTask)` (src/space/survival.cpp) before and after the firing.

**So:** never add, remove or reorder `task |` lines under tier 0 of tiers.txt - the index shifts and the scenario checks another task (the unit test `Survival.Tier0TaskTextNamesCraftableIds` also expects 7 tier-0 tasks, in place). Editing the TEXT column of a task line does not shift the index (position comes from line order; the loaders read columns positionally - see progression.gotcha-tiers-txt-gate-and-loaders).

**Text is pinned too.** Unit tests in src/space/survival.cpp call `LoadTiers()` on the real file and assert on task text
(e.g. `Survival.TierSevenOrbitTaskTextNamesFortyKm`): grep that block before rewording a task.
