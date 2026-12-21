---
id: tools-and-ci.subsystem-shader-lint
title: Static check 15: shader text lint and layout static_asserts for GLSL-mirrored structs
kind: subsystem
area: tools-and-ci
topics: [static-checks, shaders]
sources: ["tools/ci/shader_lint.sh", "tools/ci/static_checks.sh", "#3335", "#3339", "#3341"]
paths: [tools/ci/shader_lint.sh, tools/ci/shader_lint.tests.sh, tools/ci/static_checks.sh, src/engine/terrainarena.cpp, src/engine/terraingpu.cpp]
confidence: doc-derived
supersedes: []
verified: 2026-12-10 92d03199 kb-review
status: draft
---
Hosted CI is null GL, so no GLSL compiles there. `tools/ci/shader_lint.sh [BASE]` text-checks resources/**/*.{glsl,fs,vs,comp} as static check 15; its tests are
`shader_lint.tests.sh` (skipped with STATIC_SKIP_SELFTESTS=1; `SHADER_LINT_ROOT` sets the tree scanned). A hit on a line not in BASE's copy of the file is an ::error; one already in BASE
(or no BASE) is a ::warning; a line with `shader-lint-ok: <why>` is never flagged. Comments are stripped before matching, except for R2.
Rules: R1 a shadow map declared as plain sampler2D; R2 #include without a quoted file or with a missing target; R3 #version above 430; R4 any #extension without the escape;
R5 `#pragma optionNV(fastmath on)`; R6 legacy names (texture2D, texture3D, textureCube, shadow2D, gl_FragColor, gl_FragData, varying, attribute). A new rule is one awk block plus
a positive and a negative test, tied to an issue.

Struct asserts: C++ structs uploaded to an SSBO and mirrored in GLSL (TableEntry and Command in terrainarena.cpp, BlockGpu in terraingpu.cpp, the fluid GpuTick delta,
raylib Matrix == 64 B in artdraw.cpp) carry size and offset `static_assert`s naming the GLSL file; a new such struct gets the same. The project has no std140 uniform blocks, only SSBOs.
(From the PR text; rule list not re-read in the script: unverified.)
