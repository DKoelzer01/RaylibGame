---
id: space.recipe-questbook-update-test
title: "Driving QuestBook_Update in a unit test: stack a book, silence gQuestNews, restore both"
kind: recipe
area: space
topics: [tests, quests, survival, side-effects]
sources: [src/space/survival.cpp:QuestBook_Update, src/space/survival.h:gQuestNews, "#545"]
paths: [src/space/survival.cpp, src/space/survival.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kbs1-g1
status: draft
---
**Goal:** drive `QuestBook_Update` (`src/space/survival.cpp`) in a unit test without touching the UI.

**Setup.** Stack-allocate a `QuestBookState`, call `QuestBook_Select(&book)` (passing nullptr restores the local book), then `QuestBook_SetTier(n)`; then call `QuestBook_Update()`.

**Side lines.** `QuestBook_Update` ends with `QuestTree_Update`. A fresh book has `ownObtained` false, so `get` tasks read the global inventory's totals; set `book.ownObtained = true` to keep them on the book. `QuestBook_SetTier(n)` only sets the tier; that unlocks side nodes requiring `tier n` or lower (once any required nodes are done). An unlocked node whose task is already met completes during the update and pays its reward into the global inventory unless `gQuestReward` is set.

**The trap: side effects.** A tier advance (to a tier that exists) fires `GameUI_TierBanner`, `Audio_Play(Sfx::Fanfare)`, `Music_Event(Achievement)` and, with `player.nearest` set, a `ParticleBurst` (the else branch of the update); with `gQuestNews` set it takes the server-news path instead. Set `gQuestNews` (an inline `std::function` in survival.h) to a no-op lambda before the update and restore it afterwards, along with `QuestBook_Select(nullptr)`.

**Data.** `LoadTiers` reads `resources/data/tiers.txt` relative to the current directory; tests run from the repo root, so the real file loads.
