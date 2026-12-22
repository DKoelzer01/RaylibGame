---
id: space.invariant-joined-peer-has-team
title: "Every joined peer has a team: TeamOfSession is not 0 for a joined session"
kind: invariant
area: space
topics: [multiplayer, teams]
sources: ["src/space/hostserver.cpp:LoadRecord", "src/space/hostserver.cpp:TeamOfSession", "src/space/playerrecord.cpp:Teams_Join", "#604", "#5124"]
paths: [src/space/hostserver.cpp, src/space/playerrecord.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1bfc52a7 kb-triage-set6
status: draft
---
`LoadRecord`, run on a session's first join, always calls `Teams_Join` (a team of one if the uuid has none), and leave or
kick goes through `SplitOff` -> `Teams_CreateSolo`. So the "no team" branch for a joined session is defence only.
Gates written `team && !allowed(...)` would let a teamless session through: write new gates fail-closed, as
`CraftUnlockedFor` does. A unit test can still get team 0 with a `Session` whose uuid is empty.
