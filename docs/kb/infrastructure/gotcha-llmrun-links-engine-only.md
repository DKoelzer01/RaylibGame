---
id: infrastructure.gotcha-llmrun-links-engine-only
title: The RAYLIBGAME_LLM_TOOLS tools link only engine: src/space APIs are unavailable in tools/llm
kind: gotcha
area: infrastructure
topics: [llm, tools, build]
sources: ["CMakeLists.txt", "tools/llm/llmrun.cpp"]
paths: [CMakeLists.txt, tools/llm/llmrun.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 75a02bd6 kbcards-llm-3893-b2
status: draft
---
Under the RAYLIBGAME_LLM_TOOLS option, CMakeLists.txt builds rbmconvert and llmrun and links each with target_link_libraries PRIVATE engine only. Anything in src/space (e.g. PtLlm_Call, the Llm_Submit / Llm_Pump API) cannot be called from tools/llm/llmrun.cpp or another engine-only tool; a new subcommand needing prompt building or chat plumbing must use engine-level APIs (llm/aijson.h, llm/aischema.h, llm_model.h) or duplicate the logic.
