---
id: core.gotcha-main-unknown-flags
title: main.cpp ignores unknown argv flags - a typo'd flag runs the game normally
kind: gotcha
area: core
topics: [main, argv, specs]
sources: ["src/space/main.cpp:main", "core.gotcha-main-argv-loop", "#3244"]
paths: [src/space/main.cpp]
confidence: session-claim
supersedes: []
verified: 2026-12-10 e832bc73 kb-review
status: draft
---
`main()` scans argv in separate self-contained loops and nothing rejects a flag no loop knows: it passes every loop and the
game starts normally (checked on a feature branch, not re-read on staging). So never rely on the game refusing a typo; and
a code_worker chunk that only adds a function with no caller yet can use a test_cmd that passes the not-yet-wired flag and
expects exit 0 as a build-and-run gate, while the grep-style evidence belongs to the chunk that adds the loop. Value flags
check `i + 1 < argc`; see `core.gotcha-main-argv-loop` for where to insert.
