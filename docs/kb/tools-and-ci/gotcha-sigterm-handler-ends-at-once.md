---
id: tools-and-ci.gotcha-sigterm-handler-ends-at-once
title: "SIGTERM and SIGINT end the game at once: the console-stop handler is not a polled flag"
kind: gotcha
area: tools-and-ci
topics: [signals, scenarios, timeouts, code_worker]
sources: [src/engine/utils/logger.cpp, src/space/main.cpp, "#1527", "#4089", "proposal #1480"]
paths: [src/engine/utils/logger.cpp, src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-15 8e82daee kb-tools-triage-3893d
status: draft
---
The console-stop handler ends the game at once. Log_InstallConsoleStop in src/engine/utils/logger.cpp installs OnConsoleStop for SIGINT and SIGTERM (and the Windows console control event); src/space/main.cpp calls it early, and --server installs its own. The handler flushes the crash log, prints one "stopped from outside ... ending at once, nothing saved" line and calls _exit(128 + sig) immediately: it is not a flag the frame loop polls. Nothing in src/ blocks signals (no sigprocmask, no pthread_sigmask), so SIGTERM cannot be deferred during loading either. "The game survives SIGTERM while loading" is therefore false on staging: a timeout wrapper around a scenario run sends a SIGTERM the game acts on at once, and nothing is saved. If a probe with an inner timeout still hits the outer harness limit, the cause is elsewhere: build time outside the timed command, machine load, or the sim running slower than wall time.
