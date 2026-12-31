---
id: space.gotcha-llm-submit-fences-user-messages
title: "Llm_Submit fences and caps user messages unless the request is prefenced"
kind: gotcha
area: space
topics: [llm, testing]
sources: ["src/space/llm.cpp:FencedRequest", "src/engine/textsafe.cpp:TextSafe_PromptSlot"]
paths: [src/space/llm.cpp, src/engine/textsafe.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
Unless `LlmRequest::prefenced` is set, `Llm_Submit` rewrites each user message through `TextSafe_PromptSlot("turn", ...)`:
sanitized and capped at 512 bytes, then each `<` and `>` replaced by a 3-byte `‹` / `›` (so the body can end up over 512),
and wrapped in `<<<PLAYER_TURN>>>` / `<<<END_TURN>>>` lines (34 bytes more). `LlmEngineRun` called directly does not fence.
Prompt-length tests must count whichever path they use. Trader and plan-hint requests set prefenced: the trader builder
sanitizes the player line (`Trader_SanitizePlayerLine`); the plan-hint turn holds no free player text.
