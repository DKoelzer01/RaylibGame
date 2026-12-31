---
id: lighting.filemap-creature-gym
title: "Creature gym: sparring, weight search and archive files and switches"
kind: filemap
area: lighting
topics: [creatures, ai, gym]
sources: [src/space/main.cpp, src/space/spar.cpp:Gym_Main, src/space/gymsearch.cpp:GymSearch_Main, src/space/gymarchive.h, src/space/gymmap.cpp:GymMap_Run, "#3215", "#3242"]
paths: [src/space/spar.cpp, src/space/gymsearch.cpp, src/space/gymarchive.h, src/space/gymmap.cpp, src/space/cmaes.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
- `spar.cpp` / `sparroster.cpp`: headless bot-vs-creature fights, `--gym` (`Gym_Main`). Fidelity: lighting.gym-fidelity.
- `cmaes.h/.cpp`: the CMA-ES optimiser.
- `gymsearch.h/.cpp`: stage A weight search, `--gym-search` (`GymSearch_Main`); fitness bands `GymBands`; `--gym-eval l,c,b,h,f` scores one weight vector; `--gym-search-out FILE` writes the result.
- `gymmap.cpp` + `gymarchive.h/.cpp`: MAP-Elites archive over the picker genes (`GymMap_Run`; `--gym-map N`, parsed by `GymSearch_Main`, so argv[1] is still `--gym-search`).

`--gym` and `--gym-search` are dispatched only as argv[1] (src/space/main.cpp). The learned-policy half (Mind interface, MLP, `.mind`) is tracked in #3215.
