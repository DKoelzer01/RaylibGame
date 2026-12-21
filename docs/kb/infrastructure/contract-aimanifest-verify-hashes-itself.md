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
verified: 2026-12-15 81c9f940 kb-infra-cards-3893z
status: draft
---
AiManifest_Verify (src/engine/llm/llm_manifest.cpp) opens each entry's file under dir, hashes its bytes with Llm_Sha256Hex and compares with entry.hash; on a missing file err is "missing file: <path>", on a mismatch "sha256 mismatch: <path>". No loaded model is needed. Both callers in src/space/llm.cpp exclude adapter entries before Verify: LlmEngineLoad hashes each adapter itself per class, lower-casing the manifest hash before comparing, and Llm_WeightsStatus never hashes adapters.
