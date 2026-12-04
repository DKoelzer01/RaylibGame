---
id: ui-ux.test-map-net
title: Tests that guard multiplayer
kind: test-map
area: ui-ux
topics: [multiplayer, testing, scenarios]
sources: [tests/scenarios/net_team_store.cpp, tests/scenarios/net_late_join_lag.cpp, tests/scenarios/net_creative_fly.cpp, tests/scenarios/saves_server_player.cpp, src/engine/netproto.cpp, src/space/netguard.cpp, src/space/hostserver.cpp, src/space/netclient.cpp, tools/ci/known_failures.txt, tools/ci/nightly_scenarios.txt, tools/ci/scenario_map.txt]
paths: [tests/scenarios, src/engine/netproto.cpp, src/space/netguard.cpp, src/space/hostserver.cpp, src/space/netclient.cpp, tools/ci/known_failures.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b5be3c6c ui-ux-verify
status: draft
---
**No-window self tests (exit early):** `--test-netproto` (every message round-trips, fuzz), `--test-net-guard`, `--test-net-interest`, `--test-server-admin`, `--test-claims`.

**Unit tests (hosted CI):** `NetProto.*` (8: `SelfTestEveryMessageRoundTrips`, `UnknownIdsAreRejected`, `EveryIdAloneParsesWithoutACrash`, `PlayerStatePositionPrecisionEverywhere`, `QuantizeIsIdempotent`, `BitFlipsNeverCrash`, `ABeltRequestOutsideItsBoundsIsRefused`, `TheLargestValueEachSenderWritesReadsBack`); `NetGuardCast.*` (4; `TheTableHoldsEveryKind` pins the last message id); `Net.RefusedSendsAreCountedPerTypeAndResult`; `NetClientInventory.ReplayingTheServersJournalGivesTheSameItems`; `CastGate.*` (8); in `hostserver.cpp`: `HostBuild.TheSameCommitAbbreviatedToDifferentLengthsMatches`, `HostIdle.PausesWhenEmptyAndReportsThePauseOnTheFirstConnection`, `ServerPerf.WarnsAfterFiveSecondsOfDropsAndReportsTheRecovery`, `HostTimeout.ALoadingClientGetsLongerThanOneInTheGame`, `HostLoadout.TheHeldItemCountsOnlyWhenThePlayerHasIt`, `HostAdmission.PerAddressAndPendingCaps`; one test in `teamstore.cpp`.

**Scenarios** (tags `multiplayer, net`: runner part 2; the game hosts, clients are in-process, `ui-ux.gotcha-inprocess-clients`; one SKIP check without GNS): `net/team-store` (#1886), `net/join-late-spawn` (#2256), `net/late-join-lag` (#347), `net/creative-fly`, `net/creative-fly-lag`, `net/magic-state` (#2400), `net/remote-shot`, `net/belts`, `net/belt-edit`, `net/cache-power`, `net/alt-recipe`, `net/alchemy-phial`, `net/ruin-cache`; `saves/server-player` (#2157; tags `saves, net`); `frames/net-correction` (nightly); `magic/focus-inscribe`, `magic/tome-join` and the spell joins (`ui-ux.test-map-spells`). What each asserts was not re-read in the verify pass.

**Runner SERVER step:** `tools/test_server.sh`, `tools/test_join.sh` (two real processes). `tools/ci/scenario_map.txt`: a change to `net*`, `hostserver`, `hostprocess`, `serveradmin`, `claims`, `mpbots`, `gamesave` selects `SERVER,tag:world`; `serverconsole`, `joininfo`, `savemigrate`, `saveversion` select `SERVER,tag:world,tag:craft,tag:factory`. `teamstore` and `teamquests` match no line (DEFAULT `tag:world`).

**Known failures (`tools/ci/known_failures.txt`, lines expire):** `net/late-join-lag` (#1972; also quarantined to nightly until 2026-12-12), the join test (#1421, #2720), a "waiting for an idle world" line (#2119). Check that file and `scenario_history(name)` before diagnosing a red net test.
