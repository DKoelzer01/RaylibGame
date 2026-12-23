---
id: progression.research-and-gate
title: Research (nodes, labs, team state) and the research gate
kind: subsystem
area: progression
topics: [research, ladder, gating, multiplayer]
sources: [src/space/research.h, src/space/researchgate.h, resources/data/research.txt, resources/data/tiers.txt, tests/scenarios/research_labs.cpp, "#1030", "#1193", "#1271", "#1348", "#1886"]
paths: [src/space/research.cpp, src/space/research.h, src/space/researchgate.cpp, src/space/researchgate.h, src/space/researchlabs.cpp, resources/data/research.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-22 ce0e85ca kb-batch-11
status: reviewed
---
**Nodes** (`resources/data/research.txt`, checked by `Research_Validate`):
`node <id> | <name> | tier <3..7> | core | branch <line> | units <n> | time <seconds per unit> | packs ... | needs ... |
unlocks recipe:<output> machine:<part> | tome <page>`. Core nodes are required for their tier's milestone; branch nodes
are optional and give content, never percentages. A node's packs are its tier's kind and every earlier kind
(`Research_PackOfTier`: "steam_pack" for tier 3 up to "rocket_pack" for tier 7).

`Research_Validate` refuses a node outside tiers 3 to 7, and `Research_PackOfTier` has packs only for those: a tier 8
node needs code before data, although tier 8 milestones are allowed.

**Labs.** A lab is a factory machine (steam_lab on a shaft; lv_lab, mv_lab, hv_lab on EU). It runs the team's queued node
of a tier up to its own: one unit takes one of each pack and the ticks of its `research_t<tier>` recipe (machine_recipes.txt; the node's `time` is only shown in the Research tab); N labs run N units at once (linear). The
main thread sets the lab's variant (`researchlabs.cpp`: "research_t<tier>", or "research_none" when idle). Finished units come back
through `Factory::DrainOutputs` into `Research_AddUnits`.

**State.** `ResearchState` (done, queue, progress, insight, milestoneDone, ladderMigrated, boosted) is **per team**
(`Research_Team`), saved as `team_research <id> ... team_research_end`, sent to late joiners, merged with
`Research_Merge`. The queue holds at most `kResearchQueueMax` (32) nodes; a joined client changes it with `MsgResearchQueue`.

**The gate** (`src/space/researchgate.h`) is ON: an item whose recipe or machine a node unlocks is locked until the node
is done. Hooks: hand recipes (`RecipeBook_Unlocked`), part placement (`BuildTool_Place` with `charge`; belts in
`belttool.cpp`; the host checks a joined player's placement again in `hostserver.cpp`) and machine recipes
(`ResearchGate_Update`, main thread, every 0.5 s, not on a joined client -> `Factory::SetLockedOutputs`). Creative mode
and scripted placements are free.
`RAYLIBGAME_LADDER=0` turns the gate off. With magic on, the machines and recipes a tome page lists (tome.txt `unlocks`) are also gated
(`ResearchGate_TomeBlocksPart`, `ResearchGate_TomeBlocksRecipe`); a node's `tome` field is only shown in the Research tab.

**Milestones** (`tiers.txt` `milestone | deliver / build / find / core ... | text` lines, plus settlement kinds in the
parser) close tiers 3 to 8 (`kFirstMilestoneTier`, `kLastMilestoneTier`; `kRequiredMilestoneTier` = 7), and other tiers
with `gate | milestones`. No option kind reads a skill level: skill levels never gate a milestone (ruling, #3671).

**A new milestone check kind** needs no save or wire change: the save names a met line by tier and line id, and the host
sends completed lines back as text. It does need the parser (`ResearchGate_LoadMilestonesText`), validation
(`ResearchGate_ValidateMilestones`), a label (`ResearchGate_LineLabel`) and a code path that marks it.

**Stale comments (seen).** `research.h`, `research.txt` and the `research/labs` scenario header still say "nothing is
gated by research yet"; `recipebook.h` says `RecipeBook_Unlocked` checks the recipe_unlocks condition "alone". Both are
false since ladder step L6b.

**Do not** keep research per player, or gate only the hand recipe: a locked machine recipe must also be locked in the factory.

Quest counters for machine products hang off `gFactoryMade`: `GameUI_InitPickupFeed` (`gameui.cpp`) sets `gFactoryMade` to
`QuestBook_NoteMade` (`survival.cpp`; `jar_` and `potion_` items raise `arcane_jar` and `arcane_brew` there), and
`hostserver.cpp` wraps it to credit the team whose claim covers the plot. Add a counter for a machine product in
`QuestBook_NoteMade`, not in a second hook.
