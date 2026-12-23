---
id: progression.gotcha-tiers-txt-gate-and-loaders
title: "tiers.txt: the gate column applies only to tiers without tasks, and two loaders parse the file"
kind: gotcha
area: progression
topics: [tiers, quest-book, research]
sources: [src/space/survival.cpp:QuestBook_Update, src/space/survival.cpp:LoadTiers, src/space/researchgate.cpp:ResearchGate_LoadMilestonesText, "#3665"]
paths: [resources/data/tiers.txt, src/space/survival.cpp, src/space/researchgate.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 591525d9 kbp2-g1
status: draft
---
**Gate column.** Header lines are `N | name | gate item | hint`. `QuestBook_Update` (`src/space/survival.cpp`) reads the gate
column only inside `if (t.tasks.empty())`: a task-less tier opens once its gate item is made or placed. A tier WITH tasks
needs all its tasks Done and never has its gate column checked, so `-` is safe there (the UI fallback in `survival.cpp`
also fires only for task-less tiers). `QuestBook_TaskDone(i, k)` is `Done(i,k) || i < Q().tier`: every task of a lower
tier counts as done once the book has advanced.

**Tasks are not the only gate.** `gQuestTierGate` (`ResearchGate_InstallTierGate`, `src/space/researchgate.cpp`), with the
research gate on, also holds tiers 3-7 until their research milestone is met (tier 8 too when it has one). With the research gate on, a tier marked
`gate | milestones` (none in the shipped file) ignores its tasks and opens on its milestone count.

**Two parsers.** (1) `ResearchGate_LoadMilestonesText` (`src/space/researchgate.cpp`): reads indented
`milestone | <spec> | <text> [| track [| latch]]` lines (" or " alternatives in the spec; a bad track or latch value fails
the parse) and `gate | tasks` or `gate | milestones` lines; a header is any other line with >= 4 columns whose first is
not "task", and only its tier number is read. (2) `LoadTiers` (`survival.cpp`): headers by `IsTierHeader` (>= 4 columns,
not task/milestone/gate; columns 1..3 = name/gate/hint, 4+ ignored) plus `task | <kind> <target> [n] | <text>` read with
sscanf. Both skip `#` and blank lines.

**Consequence.** Both ignore a trailing column on a header line; on a milestone line columns 3 and 4 (0-based) are already
track and latch. A column inserted into a header shifts `LoadTiers`' name/gate/hint. Unit tests read the shipped file from
the repo root, so a format change must keep it loadable by both. The milestone loaders differ: `ResearchGate_LoadMilestonesText` commits the parsed milestones and `milestoneGateTiers` only when the parse succeeds and never validates; `ResearchGate_LoadMilestones` validates after loading, prints the problems, and still returns true; restoring the shipped table is the argless `LoadMilestones()`.
