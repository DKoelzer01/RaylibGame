---
id: terrain.recipe-hiz-occlusion-consumer
title: "Adding a GPU Hi-Z occlusion-cull consumer: the hizOccluded pattern and its staleness contract"
kind: recipe
area: terrain
topics: [hiz, occlusion, culling, gpu]
sources: ["resources/compute/chunk_cull.comp:hizOccluded", "resources/compute/tree_cull.comp", "src/engine/world.cpp", "src/engine/trees.cpp", "src/engine/scenetarget.cpp:SceneTarget_HiZ", "#134", "#910", "#3410"]
paths: [resources/compute/chunk_cull.comp, src/engine/world.cpp, src/engine/trees.cpp, src/engine/scenetarget.cpp]
confidence: code-verified
verified: 2026-12-13 p2-3893-cards-batch9-triage-writes
status: draft
---
**The test.** hizOccluded in resources/compute/chunk_cull.comp projects the box's footprint with the pyramid frame's view-projection, picks the mip level whose footprint rectangle spans at most a couple of texels, compares against the pyramid's min-depth values (reverse-Z: smaller = farther, so the min is the conservative occluder depth) and reports the box occluded (the caller then sets vis = false). resources/compute/tree_cull.comp carries its own copy, hizOccluded(vec3 c, float r). The pyramid is R32F with a full mip chain and stays GPU-resident (scenetarget.cpp): do not read it back to the CPU to cull.

**Two call-site guards** (chunk_cull.comp and tree_cull.comp): (1) skip the test when the box is near the camera - the distance from the box to the body-local camera hizCam, minus the box half-diagonal, must exceed the hizNear uniform, fed from the env RAYLIBGAME_HIZ_NEAR in metres and read at each call site (#910: walking past geometry must not pop); (2) inflate the tested box - chunk_cull tests 2.0 * h * overlap, overlap being the chunk overlap-cell factor.

**Staleness contract.** The pyramid was built from LAST frame's resolved depth: a consumer must cull with that frame's placement and view. Record the last frame seen - hizBody/hizBodyFrame in src/engine/world.cpp, hizFrame/hizModel/hizAnchor in src/engine/trees.cpp (trees shift the recorded model by the anchor's motion since) - and skip the cull (draw everything) when the frame, body or placement jumped (teleport, new body).

**View-projection.** Use the one SceneTarget_HiZ returns; it is built from SceneTarget_PlainProjection() - the TAA-jittered projection would test against a shifted image (#3410).

**Off switches.** RAYLIBGAME_REVZ=0 or RAYLIBGAME_HIZ=0 leaves no pyramid (SceneTarget_HiZ returns false); trees add RAYLIBGAME_TREE_HIZ=0 for A/B. A consumer must fall back to drawing everything.

See also: lighting.hdr-scene-target.
