---
id: lighting.gotcha-one-path-search
title: All walkers share one time-sliced A* search
kind: gotcha
area: lighting
topics: [creatures, pathfinding, performance]
sources: [src/space/animals.cpp:PathBegin, src/space/animals.cpp:PathStep, src/space/animals.h:Animals_PathBegin, src/space/settlersched.cpp, "#3776"]
paths: [src/space/animals.cpp, src/space/animals.h, src/space/settlersched.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-3893
status: draft
---
**Trap:** creatures and settlers share a single search (`gSearch`, src/space/animals.cpp): at most `kPathFrameMs` (1 ms) a frame and `kPathTotalMs` (60 ms) in all. `Animals_PathBegin` overwrites whatever is in flight.

**What to do:** use the wrappers in src/space/animals.h. Before beginning, check `Animals_PathBusy(frame)`; while stepping `Animals_PathStep`, check the search is still yours (`Animals_PathHeldBy`); use an owner id that cannot collide (creatures use their index >= 0, settlers negative ones). PathStep returns false while searching; an empty route means none worth taking. Replan only when the goal moved over 0.5 m or the path is old (10 s), with a wait after each plan (1 s on a route, 3 s on empty), as settlersched.cpp does.
