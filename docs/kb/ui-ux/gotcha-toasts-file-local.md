---
id: ui-ux.gotcha-toasts-file-local
title: "Toast text is file-local to gameui.cpp; other modules can only read the toast count"
kind: gotcha
area: ui-ux
topics: [ui, playtester]
sources: ["src/space/gameui.cpp:GameUI_Toast", "#3097", "src/space/gameui.cpp:GameUI_TestToastCount", "#4024"]
paths: [src/space/gameui.cpp, src/space/ptobserve.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 c397ab50 coordinator-22
status: draft
---
The toast is file-local state in gameui.cpp (`toast` string and `toastUntil`), set by `GameUI_Toast(const char*)`; there is no
getter for the text, so no other module can read recent toasts. There is a test-only call counter, `GameUI_TestToastCount()`
(#4024, ui-ux.recipe-no-toast-assert). For the AI playtester (#3097) `PtObs::events`
cannot be filled from toasts; `gQuestNews` (survival.h) is an output callback, not readable state either. Reading the text needs a new
getter in gameui.cpp: that is a code change, not something to assume exists.
