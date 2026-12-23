---
id: space.gotcha-weights-status-manifest-ok-prefix
title: Llm_WeightsStatus manifest-ok line is pinned verbatim by three unit tests
kind: gotcha
area: space
topics: [llm, testing]
sources: ["src/space/llm.cpp:Llm_WeightsStatus", "src/space/llm.cpp:Llm_WarmUp", "#3213"]
paths: [src/space/llm.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 46de9de1 fact-check
status: draft
---
Llm_WeightsStatus (src/space/llm.cpp) builds one status line: "weights: models/<first sorted .rbm>, manifest ok" once models/manifest.txt parses and verifies. When AiManifest_LicenceFilesPresent reports LICENSE, NOTICE or PROVENANCE.txt missing, a dev build (or a release build with WeightsBypass()) appends " (warning: licence files missing: <names>)" to that line, while a release build without WeightsBypass() fails with "install error: licence files missing: <names>" instead. Its only production caller, Llm_WarmUp, logs the line once to stderr. Three unit tests pin the manifest-ok string with verbatim EXPECT_EQ: WeightsStatusNamesTheModel, WeightsStatusLicenceWarning and WeightsStatusLicenceAllPresent; any change that rewords the line breaks those assertions unless they are updated in the same diff.
