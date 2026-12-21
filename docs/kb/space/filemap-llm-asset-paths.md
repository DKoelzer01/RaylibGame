---
id: space.filemap-llm-asset-paths
title: "Where the game's LLM assets live: weights in models/, schemas and eval sets in resources/ai, no personas file"
kind: filemap
area: space
topics: [llm, assets, trader]
sources: ["src/space/llm.cpp", "src/space/trader.cpp", "src/engine/llm/aischema.cpp"]
paths: [src/space/llm.cpp, src/space/trader.cpp]
confidence: code-verified
verified: 2026-12-13 kb-llm-infra-cards-3893g
status: draft
supersedes: []
---
The game looks for LLM weights only in the cwd-relative models/ folder: Llm_WeightsPresent (src/space/llm.cpp) scans "models/*.rbm" (FindFirstFileA under _WIN32, opendir plus readdir otherwise) and LlmEngineLoad loads the first sorted match as models/<name>, caching on success only and retrying on failure. There is no weights path under resources/ai: that tree holds the schema registry (resources/ai/schemas/<id>.txt, read cwd-relative by AiSchema_Load), the eval sets (resources/ai/evals/*.jsonl, llmrun eval's default cases file) and the lore text (resources/ai/lore/bible.md). No personas file exists: Trader_RequestTrade (src/space/trader.cpp) builds the persona string inline ("trader " plus the trader name). The engine backend runs on a submitted request only when RAYLIBGAME_LLM_ENGINE_BACKEND is set non-empty and not "0" and weights are present; otherwise the reply is the scripted seam ScriptedReply (space.switch-llm-test-seams, space.subsystem-game-llm-backend-threads). Scan and cache mechanics: space.gotcha-engine-model-cache-no-reset.
