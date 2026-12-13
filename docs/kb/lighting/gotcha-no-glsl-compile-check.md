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
No GLSL compile check exists: hosted CI has no GL, so tools/ci/shader_lint.sh applies text rules only (tools-and-ci.subsystem-shader-lint) - a shader that compiles nowhere still passes. The practical check for a shader change: a text-contract unit test reading the shader file and its C++ wiring as text from the repo root (env-flag name, uniform name, value sent). Trap: a test living in the file it searches matches itself - build the search string by concatenation, e.g. std::string("RAYLIBGAME_WATER_") + "FILM_DRAPE", with a comment saying why. Visual correctness stays with the reviewer's capture.
