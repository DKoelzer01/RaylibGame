---
id: lighting.gotcha-stale-comments
title: Comments and notes that describe older rendering and gameplay code
kind: gotcha
area: lighting
topics: [comments, docs, shadows, depth, streaming, review]
sources: [src/engine/scene.cpp:Scene::drawScene, resources/shadow.glsl, src/space/animals.h, src/engine/tools.h, src/engine/gpucompute.h, src/engine/world.cpp:worldUpdate, "docs/notes/decisions.md Shadows 2026-11-12", "docs/notes/architecture.md", "#2986"]
paths: [src/engine/scene.cpp, resources/shadow.glsl, src/space/animals.h, src/engine/tools.h, src/engine/gpucompute.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 eff4e2e0 Lighting and Graphics
status: reviewed
---
**Symptom:** a spec quotes a comment or a note and describes code that no longer exists.

**Known stale on staging (the code is right in each case; area review, #2986):**
- "Two shadow cascades" in decisions.md (2026-11-12) and in comments of shadow.glsl, lighting.fs, trees.fs, grass.fs and scene.cpp: there are three (`lighting.sun-shadows`).
- Far / mid / near depth passes in scene.cpp comments: with reverse-Z there is one near pass (`lighting.hdr-scene-target`).
- animals.h "placeholder coloured boxes"; tools.h "`<tier>_<type>` items" (`lighting.creatures-brain`, `lighting.composed-tools`).
- architecture.md's streaming "time budget" and "`_BUSY=0`" (`lighting.streaming-lod`).
- Issue numbers in gpucompute.h comments (the program cache, the compiler threads) point at unrelated issues.

**What to do:** check a comment's claim with `code_body` before it goes into a spec; fix the comment in the PR that touches the code. Changing decisions.md's wording is the coordinator's.
