---
id: tools-and-ci.gotcha-test-recipes-bench
title: "--test-recipes FAIL: the unreachable items are on a non-FAIL line, and code-sourced items must be exempted in the bench"
kind: gotcha
area: tools-and-ci
topics: [bench, regression, recipes, items]
sources: [src/space/main.cpp, tools/regression.sh, tools/ci/regression_summary.sh, "#1549", src/space/recipereach.cpp:RecipeReach_Compute, "#2386"]
paths: [src/space/main.cpp, tools/ci/regression_summary.sh, src/space/recipereach.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-B
status: draft
---
Symptom: the nightly regression shows only `bench: recipes: FAIL`. The item list is on an earlier line without that word
(`bench: recipes: N items, M reachable from the world; unreachable: ...`), and the ore-use list (#214) on another, so
the summary's "FAIL lines" block omits both: read the shard's full log.

Cause of most false "unreachable": `RecipeReach_Compute` (`src/space/recipereach.cpp`, used by the `benchRecipes`
block in `src/space/main.cpp` and by a unit test, #2386) builds reachability from data files and a few fixed rules; it
does not run the code systems that hand out items (alchemy, mana siphon, spoilage, gear bench). A new item whose only
source is code needs an entry in its `codeSourced` set (with its source named) or a rule. Jars match by the `jar_`
prefix, not by aspect: not every mana kind is an aspect.

PASS needs both the missing list and the ore-use list empty; the "nothing uses" list is information only.
