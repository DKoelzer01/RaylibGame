---
id: infrastructure.contract-manifest-kind-sets-duplicated
title: "Manifest kind sets are duplicated in parser and fetch script"
kind: contract
area: infrastructure
topics: [llm, manifest, tools]
sources: ["src/engine/llm/llm_manifest.cpp:AiManifest_Parse", "tools/llm/fetch_weights.sh", "#3213"]
paths: [src/engine/llm/llm_manifest.cpp, tools/llm/fetch_weights.sh]
confidence: code-verified
supersedes: []
verified: 2026-12-15 81c9f940 kb-infra-cards-3893z
status: draft
---
The manifest kind sets live in two places and are not equal. AiManifest_Parse (src/engine/llm/llm_manifest.cpp) accepts the kinds file, adapter, schema and base, and requires a 64-hex-digit hash for every kind except adapter. tools/llm/fetch_weights.sh skips lines starting with "#" or "schema" and blank lines; its kind check accepts only file, adapter and base, and any other line fails with "fetch_weights: bad manifest line" and exit 1. So a schema line is parsed and hash-checked by the engine but silently skipped by the fetch script.
