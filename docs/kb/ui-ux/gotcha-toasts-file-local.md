---
id: ui-ux.gotcha-toasts-file-local
title: GameUI toasts are file-local and cannot be read by other modules
kind: gotcha
area: ui-ux
topics: [ui, playtester]
sources: ["src/space/gameui.cpp:GameUI_Toast", "#3097"]
paths: [src/space/gameui.cpp, src/space/ptobserve.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
The toast is file-local state in gameui.cpp (`toast` string and `toastUntil`), set by `GameUI_Toast(const char*)`; there is no
getter on staging (2026-12-10), so no other module can read recent toasts. For the AI playtester (#3097) `PtObs::events`
cannot be filled from toasts; `gQuestNews` (survival.h) is an output callback, not readable state either. A tap needs a new
getter in gameui.cpp: that is a code change, not something to assume exists.
