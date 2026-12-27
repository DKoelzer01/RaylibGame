---
id: space.filemap-llm-asset-paths
title: "Where the game's LLM assets live: weights in models/, prompt, schemas and eval sets in resources/ai"
kind: filemap
area: space
topics: [llm, assets, trader]
sources: ["src/space/llm.cpp:LlmEngineLoad", "src/space/llm.cpp:Llm_Submit", "src/space/trader.cpp:Trader_BuildRequest", "src/engine/llm/trader_prompt.cpp:Trader_BuildSystem", "src/engine/llm/llm_tokenizer.cpp:Tok_LoadFromWeightsEnv", "src/engine/llm/aischema.cpp", "kb proposal 2204"]
paths: [src/space/llm.cpp, src/space/trader.cpp, src/engine/llm/trader_prompt.cpp, src/engine/llm/llm_tokenizer.cpp]
confidence: code-verified
verified: 2026-12-27 028d0a58 coordinator-25
status: draft
supersedes: []
---
The game looks for LLM weights only in the cwd-relative models/ folder: Llm_WeightsPresent (src/space/llm.cpp) scans "models/*.rbm" (FindFirstFileA under _WIN32, opendir plus readdir otherwise) and LlmEngineLoad loads the file named by the "base" line of models/manifest.txt as models/<name> (without one, dev builds, or RAYLIBGAME_LLM_ALLOW_NO_MANIFEST=1, take the first sorted match, while a release build refuses with an install error), caching on success only and retrying on failure. `RAYLIBGAME_LLM_WEIGHTS_DIR` is read only by `Tok_LoadFromWeightsEnv` (src/engine/llm/llm_tokenizer.cpp), used by the TokGolden unit tests; neither `LlmEngineLoad` nor `Llm_WeightsPresent` reads it, so weights for the game must be staged into `models/` first. There is no weights path under resources/ai: that tree holds the trader system prompt (resources/ai/prompts/trader_system.txt), the schema registry (resources/ai/schemas/<id>.txt, read cwd-relative by AiSchema_Load), the eval sets (resources/ai/evals/*.jsonl, llmrun eval's default cases file) and the lore text (resources/ai/lore/bible.md). No per-trader personas file exists: Trader_BuildRequest (src/space/trader.cpp) sets the persona from Trader_BuildSystem (src/engine/llm/trader_prompt.cpp), which is that prompt file (an inline copy if it cannot be read) plus per-trader sections; trade, temper and the like are fixed placeholders from Trader_PromptCtxFor. Llm_Submit takes the dev backend first when RAYLIBGAME_LLM_DEV_BACKEND is set non-empty; else the engine backend when RAYLIBGAME_LLM_ENGINE_BACKEND is set non-empty and not "0" and a .rbm is present; else the reply is the scripted seam ScriptedReply (space.switch-llm-test-seams, space.subsystem-game-llm-backend-threads). Scan and cache mechanics: space.gotcha-engine-model-cache-no-reset.
