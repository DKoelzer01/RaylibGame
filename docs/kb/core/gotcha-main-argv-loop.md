---
id: core.gotcha-main-argv-loop
title: main.cpp has braceless for-if argv loops: a line inserted before the if steals the loop body
kind: gotcha
area: core
topics: [main, argv, flags]
sources: [src/space/main.cpp:main, "CLAUDE.md Build and run"]
paths: [src/space/main.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
Symptom: after adding a flag, another flag stops working, or the game reads `argv[argc]`.

Cause: `main()` (src/space/main.cpp) scans argv in many separate loops. Several have **no braces**: a `for (...)` line
followed by one `if (...) { ... }`, e.g. the first loop in `main`, the `--test-crash`
and `--log-level` loops, and one-liners such as `for (...) if (std::string(argv[i]) == "--no-msaa") msaa = false;`.
A statement placed between such a `for` and its `if` becomes the loop body; the old `if` then runs once, after the
loop, with `i == argc`.

What to do:
- Add a flag **inside the big braced loop** (it begins with `if (Recorder_ParseArg(argc, argv, i)) continue;` and
  holds `--bench`, `--seed`), as its own `if` line. A flag with a value checks `i + 1 < argc`.
- In a spec, give the insertion point by a nearby line's text, never a line number.

