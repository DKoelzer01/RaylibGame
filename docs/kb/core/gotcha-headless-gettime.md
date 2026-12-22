---
id: core.gotcha-headless-gettime
title: GetTime()'s epoch differs per build, so a gate on a zero-seeded map passes on Linux and refuses on Windows
kind: gotcha
area: core
topics: [tests, platform, headless, time]
sources: [src/platform/rcore_headless.c:GetTime, CMakeLists.txt, src/space/hostserver.cpp:lastAnimalHit, "#3433"]
paths: [src/platform/rcore_headless.c, src/space/hostserver.cpp, CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-13 0f6ba701 kb-core-infra-deferred-3893c
status: draft
---
GetTime() is NOT time-since-boot in every build.
- The Linux headless build (game_tests) compiles src/platform/rcore_headless.c into raylib (CMakeLists.txt:49,82); its GetTime() (rcore_headless.c:489, return at :494) is CLOCK_MONOTONIC minus CORE.Time.base. When InitTimer never ran (unit tests) base stays 0, so it returns seconds since boot (huge).
- The Windows CI job (w64devkit) and any non-headless build FetchContent real raylib 5.5, whose GetTime() counts from platform init ("since initialized window"); the game_tests process never initializes the platform, so GetTime() can be ~0 or below any small threshold.

Gotcha: code gating on `GetTime() - last < X` where `last` comes from a std::map that default-constructs to 0.0 passes on Linux (GetTime() huge) and REFUSES the first event on Windows. Real case: #3433's per-creature hit cooldown - lastAnimalHit (hostserver.cpp:365), kAnimalHitCooldown (hostserver.cpp:456), gate `GetTime() - last < kAnimalHitCooldown` (:1422-1423); HostMelee.TheHitCooldownIsPerCreature failed on the Windows job only, refused +3 instead of +1. The rule is already followed in the unit tests: they seed the map with `GetTime() - 1000.0` before exercising the gate (hostserver.cpp:4343-4344); InitTimer runs from InitPlatform (rcore_headless.c:556), which a unit-test binary never calls.

Rule for unit tests: seed such timestamp maps with `GetTime() - N` (N >> X) before exercising the gate, and add precondition asserts that name each refusal gate. Production hosts always run with raylib initialized: a test-only hazard, not a server bug.
