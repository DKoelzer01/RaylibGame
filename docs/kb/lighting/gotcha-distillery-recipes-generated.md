---
id: lighting.gotcha-distillery-recipes-generated
title: Distillery recipes are generated from aspects.txt, not hand-written data
kind: gotcha
area: lighting
topics: [alchemy, aspects, distillery]
sources: ["src/space/alchemy.cpp:Alchemy_Recipes", "#435"]
paths: [src/space/alchemy.cpp, src/space/alchemy.h]
confidence: code-verified
supersedes: []
verified: 2026-12-12 kbcards-lighting-3c
status: draft
---
No data file lists distillery recipes. Alchemy_Recipes (src/space/alchemy.cpp) iterates Aspects_Sources() - the 17 aspects of resources/data/aspects.txt, pinned by TEST(Tome, TheShippedTablesLoadAndValidate) - skips non-"item:" types and builds one PartType::Distillery recipe per item aspect, with at most 4 outputs (the strongest aspects). A comment in src/space/factory.h points at a recipe table that is not the source. An aspect with no item source yields no recipe; TEST(Tome, EveryItemWithAspectsExists) pins that every item aspect exists.
