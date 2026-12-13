---
id: ui-ux.contract-msg-damage
title: Hits on remote players ride MsgDamage — no new wire message
kind: contract
area: ui-ux
topics: ["multiplayer", "combat", "netproto"]
sources: ["src/engine/netproto.h:MsgDamage", "src/space/netclient.cpp:OnMessage", "src/space/hostserver.cpp:gAnimalDamageRemote", "#3907", "#4021"]
paths: ["src/engine/netproto.h", "src/space/netclient.cpp", "src/space/hostserver.cpp"]
confidence: code-verified
supersedes: []
verified: 2026-12-13 8d1bcd14 UI/UX
status: draft
---

`MsgDamage` (src/engine/netproto.h) is the existing server-to-client player-hit message: amount, kind,
the source body and its body-local position, the shove (`knockback`, and the knockX/Y/Z triple #3907),
what the hit dealt with its types and outcome bits (`dealt`, `type`, `extraType`, `outcome`, #3907), the
hit-fx hint, and the `StatusKind` the hit brings (#4021). **A new damage source on a remote player needs
no new NetMsg id.**

**Host side:** resolve the hit on the remote's SurvivalState through `Combat_DamageFor` inside the
`gAnimalDamageRemote` hook (src/space/hostserver.cpp), then fill MsgDamage (`m.body` = the remote's
netId, `m.local` = the body-local source) and send it.

**Client side** (src/space/netclient.cpp, `NetMsg::Damage`): after the Joined guard, the mirror fields
(`++c.damageTaken`, the `lastDamage*` records, `lastDamageBlocked`) are recorded BEFORE the `gNetRole`
early return (ui-ux.recipe-onmessage-injection); behind it only hit feel — `sv.lastHitAt`/
`lastHitStrength`, `NetClient_ApplyHitStatus`, damage numbers and hit fx. **The health change arrives
separately in MsgVitals** (ui-ux.contract-vitals-authority). Any future damage source on a remote player
follows the same route.
