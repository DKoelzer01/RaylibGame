---
id: progression.gotcha-dangling-unlocks-recipe
title: A research node whose 'unlocks recipe:' id does not exist is silently inert
kind: gotcha
area: progression
topics: [research, recipes, validation]
sources: [src/space/research.cpp:Research_Validate, src/space/researchgate.cpp:ResearchGate_RecipeAllowed, src/engine/inventory.cpp:ItemDB::load, "#3790"]
paths: [src/space/research.cpp, src/space/researchgate.cpp, resources/data/research.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-12 ddcb6fa9 kb-review-6
status: draft
---
`Research_Validate` (`src/space/research.cpp`) checks node ids, tiers, packs, needs and cycles only; it never checks that an
`unlocks recipe:<id>` target exists. `ItemDB::load` drops recipe lines whose ids do not resolve (a `LOG_WARN`, not fatal), and
`ResearchGate_RecipeAllowed` allows any recipe no node claims. Net effect: a node whose `unlocks recipe:` id has no item row
and no recipe line unlocks nothing, with no error and no test failure (#3790 found four: rifle T4, shield_module T5,
diving_suit T6, survey_scanner T6).

**What to do:** when adding or renaming a recipe, grep `research.txt` for `unlocks recipe:<id>` and confirm the id exists in
`items.txt`/`materials.txt` and `recipes.txt`. The only test that can catch a missing item is
`ItemDBData.EveryRecipeItemResolves`, and only when a recipe line references it.

#4234 added the recipes/research-unlocks-resolve scenario (`tests/scenarios/recipes_research_unlocks_resolve.cpp`): it parses
every `unlocks recipe:<id>` token in `resources/data/research.txt` and fails unless each id is an output of a `recipes.txt` or
`machine_recipes.txt` row, or is listed in the file's `kKnownGaps` allowlist; it also fails when a listed id starts resolving,
so the allowlist must be updated in the same change that adds the row.
