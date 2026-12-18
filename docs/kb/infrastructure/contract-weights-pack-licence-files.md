---
id: infrastructure.contract-weights-pack-licence-files
title: "Weights-pack licence contract: LICENSE, NOTICE and PROVENANCE.txt as regular files"
kind: contract
area: infrastructure
topics: [llm, weights, packaging, ci]
sources: ["#1655", "src/engine/llm/llm_manifest.cpp:AiManifest_LicenceFilesPresent", "src/space/llm.cpp:Llm_WeightsStatus", "CMakeLists.txt:RAYLIBGAME_BUNDLE_LLM_PACK", "tools/ci/test_bundle_llm_pack.sh", "resources/llm/PROVENANCE.txt", "#3213", "#4516"]
paths: [src/engine/llm/llm_manifest.cpp, src/space/llm.cpp, CMakeLists.txt, tools/ci/test_bundle_llm_pack.sh, resources/llm/PROVENANCE.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-17 d1cae81e lw23-kb-card-1655
status: draft
---
A weights pack must carry LICENSE, NOTICE and PROVENANCE.txt beside the model files, each as a regular file. AiManifest_LicenceFilesPresent (src/engine/llm/llm_manifest.cpp) checks std::filesystem::is_regular_file for each of the three names under a pack directory and fills the missing list in the order LICENSE, NOTICE, PROVENANCE.txt; a directory of one of those names does not count.

Both callers in src/space/llm.cpp enforce it against models/: LlmEngineLoad fails with "install error: licence files missing: <list>", and Llm_WeightsStatus appends " (warning: licence files missing: <list>)" to the weights status line, or fails with the same install error in a release build without the bypass.

CMakeLists.txt enforces the same set at configure time: with RAYLIBGAME_BUNDLE_LLM_PACK=ON, RAYLIBGAME_LLM_PACK_DIR (the rbm-weights/<model>-<quant>/<version>/ pack) must contain manifest.txt, LICENSE, NOTICE, PROVENANCE.txt and at least one *.rbm (globbed with LIST_DIRECTORIES OFF); any missing entry stops configure with a FATAL_ERROR naming them. tools/ci/test_bundle_llm_pack.sh runs these configure cases against a fake pack dir (for example removing NOTICE and expecting configure to fail with NOTICE in the log).

The repo-side sources are all in resources/llm/: PROVENANCE.txt (#4516) and LICENSE and NOTICE (#3213) are each present there as regular files.
