---
id: space.gotcha-trader-prompt-over-ctx-128
title: "Trader prompt does not fit the unpatched ctx-128 synthetic base"
kind: gotcha
area: space
topics: [llm, trader, engine-backend, testing]
sources: ["src/space/llm.cpp:LlmEngineRun", "src/engine/llm/llm_forward.cpp:Llm_ForwardPrefill", "src/space/trader.cpp:Trader_BuildRequest", "src/engine/llm/llm_synth.cpp", "src/engine/llm/trader_prompt.cpp", "resources/ai/prompts/trader_system.txt", "tests/scenarios/trader_talk_engine_synthetic.cpp", "kb proposal #1668"]
paths: [src/space/llm.cpp, src/space/trader.cpp, tests/scenarios/trader_talk_engine_synthetic.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 1b75574b kb-factcheck
status: draft
---
The trader persona (trader_system.txt, about 1.3 KB, rendered by Trader_BuildSystem) plus a per-trader section does not fit the unpatched Synth_Rbm base: its synthetic GGUF writes qwen3.context_length = 128 tokens (src/engine/llm/llm_synth.cpp). LlmEngineRun fails the request before generation. With the prefix cache on (the default) the system-prompt prefix is itself over 128 tokens, so Llm_KvPrefixBuild fails first and the error is "kv prefix build failed"; with RAYLIBGAME_LLM_PREFIX=0 it is "prompt too long: N tokens > cap" (cap = min(ctx, 4096)). A trader talk through Trader_TalkBegin (adapterClass "trader", maxTokens 44 from Trader_BuildRequest, src/space/trader.cpp) then ends Failed with its reason suffixed " (engine: <that error>)" (space.gotcha-llm-trader-appends-engine-error). For scenarios: a fixture needing a valid Synth_Rba adapter must swap in the unpatched Synth_Rbm bytes (Synth_Rba pins the base hash, infrastructure.gotcha-synth-rba-base-hash-pins-unpatched-base); the trader scenario fixture patches qwen3.context_length to 2048 tokens instead (tests/scenarios/trader_talk_engine_synthetic.cpp).
