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
The console-stop handler ends the game at once. On POSIX, Log_InstallConsoleStop in src/engine/utils/logger.cpp installs OnConsoleStop for SIGINT and SIGTERM; on Windows it registers the same handler for console control events. It does nothing when the environment variable RAYLIBGAME_CONSOLE_STOP is 0. src/space/main.cpp calls it early in main(); --server later installs its own shutdown handler for these signals. OnConsoleStop flushes the crash log, prints one "stopped from outside ... ending at once, nothing saved" line and calls _exit(128 + sig). It is not a flag the frame loop polls. So a SIGTERM from a timeout wrapper around a scenario run ends the process at once, with nothing saved, whatever phase it is in.
