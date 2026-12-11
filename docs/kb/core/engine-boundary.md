---
id: core.engine-boundary
title: src/engine never includes game code (src/space, src/editor, src/fantasy)
kind: invariant
area: core
areas: [core, tools-and-ci]
topics: [layout, includes, static-checks]
sources: [tools/ci/engine_boundary.sh, tools/ci/static_checks.sh, CMakeLists.txt, src/engine/plots.h:gPartArtModel, "#2457"]
paths: [tools/ci/engine_boundary.sh, CMakeLists.txt]
confidence: code-verified
supersedes: []
verified: 2026-12-04 b86e3ffe Coordinator
status: reviewed
---
The `engine` static library is built first; the game links it. A file under `src/engine` must not `#include` anything
from `src/space`, `src/editor` or `src/fantasy`: not by path, and not by a bare header name that exists only there.

Enforced by static check 14 (`tools/ci/engine_boundary.sh`): an **error** with a `::error file=...` annotation.

How engine code calls into the game instead: a hook the game sets. Examples in src/engine/plots.h:
`extern bool (*gPartArtModel)(PartType t);` ("Set by the game ... Null: every part is meshed"), and `gWorldGenWait`
(world.h) for the loading screen during world generation. A spec that needs engine code to ask the game something adds
a function pointer or `std::function` in the engine header, null-safe, and sets it from src/space.


If broken: the PR's static-checks job fails; without the check, a dependency cycle the build only hides while both
directories are on the include path.
