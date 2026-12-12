---
id: progression.gotcha-tiers-txt-gate-and-loaders
title: tiers.txt: the gate column applies only to tiers without tasks, and two loaders parse the file
kind: gotcha
area: progression
topics: [tiers, quest-book, research]
sources: [src/space/survival.cpp:QuestBook_Update, src/space/survival.cpp:LoadTiers, src/space/researchgate.cpp:ResearchGate_LoadMilestonesText, "#3665"]
paths: [resources/data/tiers.txt, src/space/survival.cpp, src/space/researchgate.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 p2-122
status: draft
---
**Gate column.** Header lines are `N | name | gate item | hint`. `QuestBook_Update` (`src/space/survival.cpp`) reads the gate
column only inside `if (t.tasks.empty())`: a task-less tier opens once its gate item is made or placed. A tier WITH tasks
advances when all its tasks are Done, so its gate column is never checked and `-` is safe there (the UI fallback in
`survival.cpp` also fires only for task-less tiers). `QuestBook_TaskDone(i, k)` is `Done(i,k) || i < Q().tier`: every
task of a lower tier counts as done once the book has advanced.

**Two parsers.** (1) `ResearchGate_LoadMilestonesText` (`src/space/researchgate.cpp`): a header is any line with >= 4
columns whose first is not "task"; indented `milestone | <spec> | <text>` lines (deliver/build/find, " or "
alternatives) read columns 1 and 2 by position. (2) `LoadTiers` (`survival.cpp`): the same headers via its own splitter
(columns 1..3 = name/gate/hint, 4+ ignored) plus `task | <kind> <target> [n] | <text>` read with sscanf. Both skip `#`
and blank lines.

**Consequence.** A trailing column is safe only while neither parser's positional indices shift; inserting before column
2 or 3 breaks both. Unit tests read the shipped file from the repo root, so a format change must keep it loadable by both. The milestone loaders differ: `ResearchGate_LoadMilestonesText` commits the parsed milestones and `milestoneGateTiers` only when the parse succeeds and never validates; `ResearchGate_LoadMilestones` validates after loading, prints the problems, and still returns true; restoring the shipped table is the argless `LoadMilestones()`.
