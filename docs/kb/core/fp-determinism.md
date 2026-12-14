---
id: core.fp-determinism
title: Float results must not depend on compiler flags: no FMA contraction, no fast-math
kind: invariant
area: core
topics: [determinism, floats, build, terrain]
sources: [CMakeLists.txt, "src/engine/voxel.cpp:TEST(Voxel, TerrainSamplesMatchOneGoldenOnEveryPlatform)", "src/engine/llm/llm_train.cpp:Llm_TrainForward", "#1015", "#1905", "#1758", "docs/notes/architecture.md Caves"]
paths: [CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-14 3a987eda kb-llm-infra-cards-3893j
status: reviewed
---
`engine`, `game_objs` and `game` compile with `-ffp-contract=off` (CMakeLists.txt): no fused multiply-add, so float
code rounds the same whatever the compiler, `-march` or `-O` level. There is no `-ffast-math`. `-O1` agent builds and
`-O3` playtest builds give the same float results (the comment at `RAYLIBGAME_FAST_BUILD`).

What depends on it: the CPU terrain matching the GLSL shader bit for bit (`core.cpu-gpu-terrain-twin`); a Windows
client and a Linux server computing the same world (#1905); player and vehicle physics on the host.

Unit tests inherit the same guarantee: the flag is a per-target PRIVATE option applied to engine, the game object library (game_objs), the game exe, the rbmconvert and llmrun tools (when RAYLIBGAME_LLM_TOOLS is on), and game_tests itself (each under a GNU-or-Clang guard in CMakeLists.txt). game_tests recompiles every .cpp that carries a unit-test block and links the remaining objects, so the test code and the code it tests always compile without contraction. Two paths that perform the same scalar operations in the same order give bit-identical floats, so a unit test may compare them with exact equality (EXPECT_EQ) instead of a tolerance: LlmTrain.ForwardMatchesTokenLoop compares the trainer's sequence forward (Llm_TrainForward) against the per-token Llm_ForwardToken loop with EXPECT_EQ. Mirror the operation order (ascending-index sums, scalar dot products) or exact equality breaks; the CPU kernels are likewise held bit-exact against their scalar twin (core.subsystem-llm-cpu-kernels). The third-party imgui and raylib targets do not get the flag.

Rules: never add `-ffast-math`, `-march=native` or a contraction pragma; do not replace float expressions in terrain
code with "equivalent" forms (reordering changes rounding). In GLSL twins, store every `a*b+c` handed to a function in
a `precise` variable first (docs/notes/architecture.md, Caves).

If broken: `Voxel.TerrainSamplesMatchOneGoldenOnEveryPlatform` fails on one CI leg only, or `--test-terrain-gpu` fails.
