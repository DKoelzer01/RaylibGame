---
id: tools-and-ci.gotcha-test-join-clock-snap
title: test_join clock-snap check fails on any carol timeout, not only a bad clock
kind: gotcha
area: tools-and-ci
topics: [join, clock, net, test]
sources: [tools/test_join.sh, src/space/netclient.h:kBigCorrection, src/space/netclient.cpp, "#797", "#2720"]
paths: [tools/test_join.sh, src/space/netclient.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-27 028d0a58 coordinator-24
status: draft
---
`tools/test_join.sh` passes "clock snap at join (#797): carol" only if carol's log has a `join: test hook: world clock moved` line and a `bench: join` line, and no `join: big correction`. Carol runs under a 300 s `timeout`, so a slow or failed bake download, or any other stall before those lines, kills her and fails the check with no clock involved. A "big correction" is the first reconcile error over `kBigCorrection` (5.0 m, `src/space/netclient.h`), logged once per connection. Read carol's log for the missing line before blaming the clock sync; the check does not read the bench line's PASS/FAIL.
