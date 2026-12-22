---
id: space.gotcha-llm-reset-for-tests-keeps-pending
title: LlmEngineResetForTests resets the engine model cache only; g_pending and g_lastEngineError survive
kind: gotcha
area: space
topics: [llm, engine-backend, testing]
sources: ["src/space/llm.cpp:LlmEngineResetForTests", "#3893"]
paths: [src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 fact-check
status: draft
---
LlmEngineResetForTests in src/space/llm.cpp takes g_engineMu, assigns LlmEngineModel() = EngineModel() and sets g_lastEngineRunUsedPool = false. Those are the only two things it resets: the file-static request queue g_pending and the fallback-error string g_lastEngineError keep their contents across a reset. Llm_Pump erases an entry when it delivers it, except a dev entry (engine ones included) past its deadline: it delivers Timeout, marks the entry cancelled and keeps it, and a later pump erases it once its thread is done (Llm_Cancel erases non-dev entries at once), so an undelivered, uncancelled Llm_Submit entry is still queued after a reset and a later Llm_Pump delivers it. Llm_LastEngineError keeps returning the previous fallback error until Llm_Submit's engine branch clears it (g_lastEngineError.clear(), before starting the worker thread) or a later engine fallback in Llm_Pump replaces it.
