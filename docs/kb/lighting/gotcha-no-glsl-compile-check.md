---
id: lighting.gotcha-no-glsl-compile-check
title: No GLSL compile check; text-contract tests must not self-match
kind: gotcha
area: lighting
topics: [shaders, testing, ci]
sources: ["tools/ci/shader_lint.sh", "#809"]
paths: [tools/ci/shader_lint.sh]
confidence: code-verified
status: draft
---
No GLSL compile check exists: hosted CI has no GL, so tools/ci/shader_lint.sh applies text rules only (tools-and-ci.subsystem-shader-lint) - a shader that compiles nowhere still passes. A shader is compiled only when a GL context loads it at runtime (hot reload included), so a shader change needs a run with a capture. A text-contract unit test (reading the shader file and its C++ wiring as text: env-flag name, uniform name, value sent) can pin the wiring without GL; trap: a test living in the file it searches matches itself, so build the search string by concatenation and say why in a comment. Visual correctness stays with the reviewer's capture.
