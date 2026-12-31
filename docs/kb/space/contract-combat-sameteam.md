---
id: space.contract-combat-sameteam
title: Combat_SameTeam is true for equal names before it consults gSameTeam
kind: contract
area: space
topics: [combat, teams, tests]
sources: [src/space/combat.cpp:Combat_SameTeam, src/space/combat.h:gSameTeam, src/space/hostserver.cpp]
paths: [src/space/combat.cpp, src/space/combat.h]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 coordinator-15 kbs2
status: draft
---
`Combat_SameTeam(a, b)` (`src/space/combat.cpp`) returns true at once when `a == b`; only otherwise it calls `gSameTeam` (a
`std::function<bool(const std::string&, const std::string&)>` declared in `combat.h`, set from `TeamOfName` in
`hostserver.cpp`). So a player is always "same team" as themselves, and a unit test that installs a `gSameTeam` lambda must
use distinct names per side, or the equality shortcut hides the lambda.
