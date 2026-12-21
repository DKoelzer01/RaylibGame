---
id: tools-and-ci.gotcha-decompression-memory-alloc-pressure
title: "\"Failed to re-allocate required decompression memory\" is raylib-internal: it means malloc pressure, not bad data"
kind: gotcha
area: tools-and-ci
topics: [scenarios, raylib, memory, ci]
sources: ["kb proposal #1649", "#4042", src/space/main.cpp:RaylibToLog, CMakeLists.txt:FetchContent_Declare(raylib)]
paths: [src/space/main.cpp, CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-17 32fa46e2 lw23-kb-card-1649
status: draft
---
The warning "Failed to re-allocate required decompression memory" appears in scenario output but has zero hits anywhere in the repository. raylib 5.5 is a FetchContent dependency (CMakeLists.txt:FetchContent_Declare(raylib)), its sources are outside the repo and code index (space.gotcha-raylib-not-greppable), and it is the only zlib user in the headless build (no direct zlib use in src/), so the string comes from raylib's decompression buffer re-alloc failing (#4042 investigation). RaylibToLog (src/space/main.cpp:RaylibToLog) prints every raylib LOG_WARNING and above to stdout with a WARNING, ERROR or FATAL prefix, so the warning shows up in scenario logs. Reading: at that moment the process was under real memory pressure; this is not a signal that the compressed data is corrupt (corrupt data makes inflate fail through a different path). In the #4042 investigation, a SIGSEGV in __libc_free following this warning was attributed to raylib's error path, not the game's NULL handling.
