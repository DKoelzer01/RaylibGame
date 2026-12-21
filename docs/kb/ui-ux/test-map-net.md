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
verified: 2026-12-04 b86e3ffe ui-ux-session
status: reviewed
---
**No-window self tests (exit early):** `--test-netproto` (every message round-trips, fuzz), `--test-net-guard`, `--test-net-interest`, `--test-server-admin`, `--test-claims`.

**Unit tests (hosted CI):** `NetProto.*` (8: `SelfTestEveryMessageRoundTrips`, `UnknownIdsAreRejected`, `EveryIdAloneParsesWithoutACrash`, `PlayerStatePositionPrecisionEverywhere`, `QuantizeIsIdempotent`, `BitFlipsNeverCrash`, `ABeltRequestOutsideItsBoundsIsRefused`, `TheLargestValueEachSenderWritesReadsBack`); `NetGuardCast.*` (4; `TheTableHoldsEveryKind` pins the last message id); `Net.RefusedSendsAreCountedPerTypeAndResult`; `NetClientInventory.ReplayingTheServersJournalGivesTheSameItems`; `CastGate.*` (8); in `hostserver.cpp`: `HostBuild.TheSameCommitAbbreviatedToDifferentLengthsMatches`, `HostIdle.PausesWhenEmptyAndReportsThePauseOnTheFirstConnection`, `ServerPerf.WarnsAfterFiveSecondsOfDropsAndReportsTheRecovery`, `HostTimeout.ALoadingClientGetsLongerThanOneInTheGame`, `HostLoadout.TheHeldItemCountsOnlyWhenThePlayerHasIt`, `HostAdmission.PerAddressAndPendingCaps`; one test in `teamstore.cpp`.

**Scenarios** (tags `multiplayer, net`: runner part 2; `s.realTime = true`; the game hosts with `--host <save> --port N` in `s.args`, clients are in-process, `ui-ux.gotcha-inprocess-clients`; one passing SKIP check when `!Host_Listening()`, i.e. without GNS): the 13 `net/*` scenarios (there are no others): `net/team-store`, `net/join-late-spawn`, `net/late-join-lag`, `net/creative-fly`, `net/creative-fly-lag`, `net/magic-state`, `net/remote-shot`, `net/belts`, `net/belt-edit`, `net/cache-power`, `net/alt-recipe`, `net/alchemy-phial`, `net/ruin-cache`; `saves/server-player` (tags `saves, net`); `magic/focus-inscribe`, `magic/tome-join` and the spell joins (`ui-ux.test-map-magic-scenarios`). What each asserts: `ui-ux.test-map-net-scenarios`. `frames/net-correction` is a single-player frames test (no socket), not net coverage. Each scenario has its own port (27953-27965); some share one, which is harmless because scenarios run one at a time.

**Runner SERVER step:** `tools/test_server.sh`, `tools/test_join.sh` (two real processes). `tools/ci/scenario_map.txt`: a change to `net*`, `hostserver`, `hostprocess`, `serveradmin`, `claims`, `mpbots`, `gamesave` selects `SERVER,tag:world`; `serverconsole`, `joininfo`, `savemigrate`, `saveversion` select `SERVER,tag:world,tag:craft,tag:factory`. `teamstore` and `teamquests` match no line (DEFAULT `tag:world`).

**Known failures (`tools/ci/known_failures.txt`, lines expire):** `net/late-join-lag` (#1972; also quarantined to nightly until 2026-12-12), the join test (#1421, #2720), a "waiting for an idle world" line (#2119). Check that file and `scenario_history(name)` before diagnosing a red net test.

Update 2026-12-10: also `net/skill-melee-xp` (port 27966, #3433) and `net/elite-tells` (port 27967, #3622); ports run 27953-27967.
`net/elite-tells`: the client decodes the elite id from MsgAnimals flags via `NetClient::animalFlags`, recorded before the
`gAnimalsReplicated` early return (a host process keeps no animal copies). The "13 scenarios" count above is stale. Net
scenarios run on the runner only in selfhosted.yml tier=full; the sandbox has no GNS and passes only the SKIP check
(`ui-ux.gotcha-net-scenario-skip-without-gns`).
