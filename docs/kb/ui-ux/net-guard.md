---
id: ui-ux.net-guard
title: NetGuard - per-kind rate limits on what clients send
kind: subsystem
area: ui-ux
topics: [multiplayer, server, security, netcode]
sources: [src/space/netguard.h, src/space/netguard.cpp:LimitOf, src/space/netguard.cpp:NetGuard_Admit, "#349", "#2047", "#2649"]
paths: [src/space/netguard.h, src/space/netguard.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-12 879ace52 kb-new-cards-ui-build
status: draft
---
Every message a client sends goes through `NetGuard_Admit(g, kind, bytes, wellFormed, now, why)` on the host before it is read (`hostserver.cpp` calls it with `NetPeek(m.data)`, `m.data.size()`, `NetWellFormed(m.data)`). It returns `GuardVerdict { Accept, Drop, Kick }`.

**Refusal reasons (the `why` text):** "oversized message" (over `kGuardMaxBytes = 4096` bytes), "a message kind clients don't send" (`LimitOf(kind)` has burst <= 0), "malformed message" (`ParseAny` failed), "too many messages" (token bucket empty). Each refusal is a violation; violations decay one a second and `kKickAt = 40.0` kicks the session.

**The table** `netguard.cpp:LimitOf(NetMsg)` gives {messages per second, burst}: Hello {0.2, 2}, Ping {4, 8}, Input {130, 240}, Chat {1.5, 6}, Loadout {10, 20}, EditRequest {30, 60}, PartRequest {30, 60}, SyncWant {0.2, 3}, AnimalHit {10, 20}, UseItem {4, 8}, BedUse {2, 4}, CraftRequest {4, 10}, MachineAction {8, 20}, PlantAction {10, 20}, DropItems {6, 12}, CreativeGive {8, 20}, SkillSpend {2, 6}, BeltResync {2, 8}, MapPin {4, 12}, ResearchQueue {4, 12}, SetGem {2, 6}, BakeWant {0.2, 2}, TomeUnlock {1, 3}, FocusEdit {2, 6}, Fire {4, 8}, CastRequest {6, 12}, Bye {1, 2}. Everything else: {0, 0} = refused.

The LimitOf rates count messages per second, not bytes (Input {130, 240}, src/space/netguard.cpp:15): adding a field to a message needs no guard change. The only byte check is `kGuardMaxBytes = 4096` (src/space/netguard.h:28, checked at netguard.cpp:63). `NetGuard_Admit`'s one production call site is `Peer::OnMessage` (src/space/hostserver.cpp:2848), the host receive path, so host-to-client traffic is ungated: nothing checks a message the host sends.

**Capacity:** `kGuardKinds = 80` buckets with `static_assert((int)NetMsg::Count <= kGuardKinds - 8)`: at `Count = 65` there is room for 7 more ids before `kGuardKinds` must grow.

**Tests:** `game.exe --test-net-guard` (`NetGuard_Test`); unit tests `NetGuardCast.ThirtyRequestsInASecondAdmitAtMostTwelveAndNeverKick`, `RefillsSixASecond`, `MalformedIsAViolationAndServerKindsAreRefused`, `TheTableHoldsEveryKind` (pins `(int)NetMsg::SpellFx == 64`, so a new last id must update it). Scenario `magic/spell-join` part B sends 30 raw CastRequests and expects at most 12 to reach the host, no kick.

A new client-to-server message with no `LimitOf` case is dropped (logged for the first 20 drops only): `ui-ux.recipe-add-a-netmsg`.
