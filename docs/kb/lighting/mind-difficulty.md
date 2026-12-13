---
id: lighting.mind-difficulty
title: Difficulty x mind features: mind_difficulty.txt (#3294)
kind: contract
area: lighting
topics: [creatures, difficulty, data]
sources: [src/space/creatures.cpp:MindDiff_Apply, resources/data/mind_difficulty.txt, "#3294"]
paths: [src/space/creatures.cpp, src/space/creatures.h, resources/data/mind_difficulty.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
`resources/data/mind_difficulty.txt` has one row per difficulty (peaceful, easy, normal, hard; index = worldDifficulty, easy is 3): cunning_cap, habit_cap, habit_evidence, habit_tau, aim_sigma, tokens_delta, tokens_big_bonus, tokens_big_at. Loaded once (`MindDiff_Table`), applied per resolved row by `MindDiff_Apply` next to `Difficulty_Apply` (once per world difficulty, not per frame) into `CreatureSpec::md`. Readers: `Mind_EffCunningCap` (in `Move_Weights`), `Habit_Shifts` and `Habit_Decay`, `Squad_Tokens(c, members)` (animals.cpp, spar.cpp), `Aim_SigmaDeg`. The mind level (`CreatureSpec::mind`) never changes with difficulty (rule R4). A row's `squadtokens@<d>=` or `cunning@<d>=` exception sets `mdTokensOverride` / `mdCunningOverride` and wins over the table. Normal reproduces the pre-#3294 constants (habit cap 1.5, 4 events, tau 20 s). Check: `game.exe --gym-mind-difficulty --gym-creature <id>`; unit tests `MindDifficulty.*`. All values GUESS.
