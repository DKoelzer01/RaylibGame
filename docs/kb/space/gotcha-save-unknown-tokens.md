---
id: space.gotcha-save-unknown-tokens
title: The save loader skips an unknown line word by word, not as a line
kind: gotcha
area: space
topics: [saves, rocket, station, compatibility]
sources: [src/space/gamesave.cpp:GameSave_Register, src/space/rocket.h:Rocket_LoadLine, src/space/station.cpp:Station_LoadLine]
paths: [src/space/gamesave.cpp, src/space/rocket.cpp, src/space/station.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 dd25b264 coordinator-15 kbpilot
status: reviewed
---
**Trap:** the extras loop in `GameSave_Register` (gamesave.cpp) reads one whitespace-separated token (`%63s`) at a
time until `end_extras` and offers it to each `..._LoadLine` in turn, then compares it with the inline
keys (`difficulty`, `xp_rate`, `world_length`, `ladder`). A token nobody takes is dropped and the loop reads the next word. Nothing
skips to the end of the line.

**How it shows:** a build that does not know a new line still loads the save, but every argument of that line is
offered as a token too. An argument that is itself a line token (`rocket`, `station`, `ladder`,
`difficulty`, a body named like one) starts that handler in the middle of the unknown line, and it eats what
follows.

**What to do:** give a new space line its own token and only numbers or single-letter flags as arguments. Make a
`..._LoadLine` consume its whole line before it returns true. Lines: `space.contract-saves`.
