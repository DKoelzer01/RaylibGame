---
id: infrastructure.contract-aimanifest-verify-hashes-itself
title: "AiManifest_Verify hashes entry files itself; no loaded model needed"
kind: contract
area: infrastructure
topics: [llm, manifest]
sources: ["src/engine/llm/llm_manifest.cpp:AiManifest_Verify", "src/space/llm.cpp:LlmEngineLoad", "src/space/llm.cpp:Llm_WeightsStatus", "#3213"]
paths: [src/engine/llm/llm_manifest.cpp, src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 83a98d1e kb-review-coordinator-6
status: draft
---
AiManifest_Verify (src/engine/llm/llm_manifest.cpp) opens each entry's file under dir, hashes its bytes with Llm_Sha256Hex and compares with entry.hash; on a missing file err is "missing file: <path>", on a mismatch "sha256 mismatch: <path>". No loaded model is needed. Both callers in src/space/llm.cpp exclude adapter entries before Verify: LlmEngineLoad hashes each adapter itself per class, lower-casing the manifest hash before comparing, and Llm_WeightsStatus never hashes adapters.
Both callers pass dir "models", so a manifest path is relative to models/ ("adapter trader.rba <sha256>", not "models/trader.rba"); LlmEngineLoad reads an adapter as "models/" + path, and its class key is the file name without ".rba" (EngineAdapterClass).

Verify covers every entry it is given (file, schema and base), so a missing base weights file fails as "missing file: <path>" before any base-specific message. Llm_WeightsStatus checks the base file BEFORE calling Verify and reports "base weights missing: <path>; model off, scripted fallback"; LlmEngineLoad still calls Verify first, so there its "base weights file named by the manifest is missing" text is not reached for a manifest-named base. A new missing-base message must be checked ahead of the Verify call.
