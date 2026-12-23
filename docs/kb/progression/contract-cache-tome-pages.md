---
id: progression.contract-cache-tome-pages
title: "caches.txt tome-page draws: eligibility, weights, first_sight excluded"
kind: contract
area: progression
topics: [caches, tome, magic]
sources: [resources/data/caches.txt, resources/data/loot.txt, src/space/magicdiscovery.cpp, "#2405"]
paths: [resources/data/caches.txt, resources/data/loot.txt, src/space/magicdiscovery.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 37dbf6d2b coordinator-15-kbp1
status: draft
---
`resources/data/caches.txt`: a ruin cache draws tome pages with weight `page 6` (cache small), `page 8` (vault), `page 10`
(deep_vault; weights marked GUESS, #2405). The category exists only with magic on. A page is drawn only if the team could
be given it now (not owned; prerequisite pages and research done). The page list (`page <id> | <name>` rows lower in the
file) leaves out `first_sight` on purpose: First Sight comes from discovery (`src/space/magicdiscovery.cpp`, `kPage =
"first_sight_page"`, `kCrystal = "resonant_crystal"`; routes Node, Crystal, Loot, Creature). A page found in a cache costs
the team no aspects. `first_sight_page` also lies in the `loot.txt` tables (see `progression.gotcha-loot-magic-composition`).
