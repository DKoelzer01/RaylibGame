---
id: space.invariant-body-names-one-token
title: "Body names are single whitespace-free tokens"
kind: invariant
area: space
topics: [saves, bodies]
sources: ["src/engine/bodies.cpp:ParseBodyDef", "src/engine/ring.cpp", "src/space/structures.cpp:Structures_LoadLine", "#3859"]
paths: [src/engine/bodies.cpp, src/engine/ring.cpp, src/space/structures.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-22 24aa82a6 kb-factcheck
status: draft
---
`ParseBodyDef` reads a name with `ss >> d.name`; the legacy start body is "planetoid_0" and promoted ring rocks are
"<name>_<n>". Save lines that embed a body name (`structure_rifts <body> ...`) are read back token by token
(`Structures_LoadLine`, fscanf " %127s") and names are written unescaped. A new way of naming bodies must keep names free of
whitespace.
