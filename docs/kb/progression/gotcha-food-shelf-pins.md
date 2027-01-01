---
id: progression.gotcha-food-shelf-pins
title: A foods.txt shelf-days change breaks hardcoded freshness pins in factory and survival tests
kind: gotcha
area: progression
topics: [food, tests, data, factory]
sources: ["src/engine/factory.cpp:TEST(Factory, ChestFoodAgesAndTurnsToRotAndSurvivesTheSave)", src/space/survival.cpp:Survival_ShelfDays, resources/data/foods.txt, "#3802"]
paths: [resources/data/foods.txt, src/engine/factory.cpp, src/space/survival.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 42c3d624 kb-review-set-A
status: draft
---
**Symptom.** A data-only change to the shelf-days column of resources/data/foods.txt turns unit tests red.
**Cause.** The chest lazy fill reads the data through `gFoodShelfDays` (`Survival_ShelfDays`), but the tests expect
constants: `Factory.ChestFoodAgesAndTurnsToRotAndSurvivesTheSave` expects raw_meat 288000 ticks (4 days), twice, and
`Survival.FoodShelfLifeAndRotItem` (survival.cpp) pins the days of several foods.
**What to do.** Update those expectations in the same PR. Pins that set `freshLeft` by hand do not depend on the data.
