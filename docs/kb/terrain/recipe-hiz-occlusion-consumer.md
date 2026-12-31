---
id: terrain.recipe-hiz-occlusion-consumer
title: "Adding a GPU Hi-Z occlusion-cull consumer: the hizOccluded pattern and its staleness contract"
kind: recipe
area: terrain
topics: [hiz, occlusion, culling, gpu]
sources: [resources/compute/chunk_cull.comp:hizOccluded, resources/compute/tree_cull.comp, src/engine/world.cpp, src/engine/trees.cpp, src/engine/scenetarget.cpp:SceneTarget_HiZ, src/engine/scene.cpp, "#134", "#910", "#3410", src/engine/taa.cpp:HiZGuard, src/engine/scenetarget.cpp:SceneTarget_ResetHistory]
paths: [resources/compute/chunk_cull.comp, resources/compute/tree_cull.comp, src/engine/world.cpp, src/engine/trees.cpp, src/engine/scenetarget.cpp, src/engine/scene.cpp, src/engine/taa.cpp]
confidence: code-verified
supersedes: []
verified: 2026-12-13 6a4c54df p2-3893-cards-batch9
status: draft
---
**The test.** hizOccluded in resources/compute/chunk_cull.comp projects the box's footprint with the pyramid frame's view-projection, picks the mip level whose footprint rectangle spans at most a couple of texels, compares against the pyramid's min-depth values (reverse-Z: smaller = farther, so the min is the conservative occluder depth) and reports the box occluded (the caller then sets vis = false). resources/compute/tree_cull.comp carries its own copy, hizOccluded(vec3 c, float r). The pyramid is R32F with a full mip chain and stays GPU-resident (scenetarget.cpp): do not read it back to the CPU to cull.

**Two call-site guards** (chunk_cull.comp and tree_cull.comp): (1) skip the test when the object is near the camera - the distance to the camera (hizCam, the body-local camera, in chunk_cull; camPos, render space, in tree_cull) minus the object's bounding radius must exceed the hizNear uniform, fed from the env RAYLIBGAME_HIZ_NEAR in metres, read once at each of the two C++ call sites (world.cpp, trees.cpp) (#910: walking past geometry must not pop); (2) chunk_cull tests the box including the chunk's overlap cell (side 2.0 * h * overlap, overlap being the chunk overlap-cell factor), not the bare chunk size.

**Staleness contract.** The pyramid was built from LAST frame's resolved depth: a consumer must cull with that frame's placement and view. Record the last frame seen - hizBody/hizBodyFrame in src/engine/world.cpp, hizFrame/hizModel/hizAnchor in src/engine/trees.cpp (trees shift the recorded model by the anchor's motion since) - and skip the cull (draw everything) unless the pyramid's frame (SceneTarget_HiZFrame) is the frame the recorded placement belongs to.

**View-projection.** Use the one SceneTarget_HiZ returns; scene.cpp sets it through SceneTarget_SetHiZView as the view times SceneTarget_PlainProjection() - the TAA-jittered projection would test against a shifted image (#3410).

**Off switches.** RAYLIBGAME_REVZ=0 (no scene target at all) or RAYLIBGAME_HIZ=0 leaves no pyramid, so SceneTarget_HiZ returns false; trees add RAYLIBGAME_TREE_HIZ=0 for A/B. A consumer must fall back to drawing everything.

See also: lighting.hdr-scene-target.

**Moving camera and cuts** (#4842). The near guard is not fixed: both call sites pass it through
`Taa::HiZGuard(base, eyeStep)` = max(base, 24 * eyeStep) metres, eyeStep being the eye's movement since the pyramid's
frame. `SceneTarget_ResetHistory` (teleport, respawn, load, warp, recorder start) marks the pyramid invalid, so
`SceneTarget_HiZFrame` is -1 and that one frame culls by frustum only.
