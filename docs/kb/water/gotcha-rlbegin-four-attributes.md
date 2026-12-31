---
id: water.gotcha-rlbegin-four-attributes
title: rlBegin batch shaders only get the four standard vertex attributes
kind: gotcha
area: water
topics: [rendering, shaders, waterfalls]
sources: [src/space/waterfalls.cpp:UploadTrial, resources/waterfall.vs, resources/particles.vs]
paths: [src/space/waterfalls.cpp, resources/waterfall.vs, resources/particles.vs]
confidence: code-verified
supersedes: []
verified: 2026-12-27 028d0a58 coordinator-24
status: draft
---
Shaders drawn through `rlBegin(RL_TRIANGLES)` receive only `vertexPosition`, `vertexTexCoord`, `vertexNormal` and `vertexColor` from rlgl's batch vertex; `resources/particles.vs` declares exactly those four. A fifth input declared in such a shader is never bound by the batch and reads the GL default, silently. The fifth input `vertexFlow` in `resources/waterfall.vs` works only because `src/space/waterfalls.cpp:UploadTrial` binds it explicitly with `rlSetVertexAttribute` on a real VAO. Put extra per-vertex data in an existing channel, or submit an explicit VAO/mesh, not a fifth batch attribute.
