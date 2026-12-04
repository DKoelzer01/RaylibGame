---
id: art.model-loader
title: What LoadArtModel reads from a .glb, what it refuses, what it ignores
kind: subsystem
area: art
topics: [glb, loader, skinning, clips, budgets]
sources: [src/engine/artmodel.cpp:LoadArtModel, src/engine/artmodel.h:ArtModel, src/engine/artmodel.h:kMaxJoints, src/engine/artmodel.h:kMaxImageSize, src/engine/artmodel.cpp:IsLfsPointer, "#2454", "#2550"]
paths: [src/engine/artmodel.cpp, src/engine/artmodel.h]
confidence: code-verified
supersedes: []
verified: 2026-12-04 e4296734 art-verify
status: draft
---
`art::LoadArtModel(path, &err)` returns a `shared_ptr<const ArtModel>` or null with `*err` set. It uses raylib's
cgltf and image decoders, touches no GL, and may run on any thread. A null result means "draw the code model".

**Refused (null):** no such file; a Git LFS pointer (`IsLfsPointer`, the message says "run git lfs pull"); not glTF;
buffers fail; `cgltf_validate` fails; a primitive that is not a triangle list or has no POSITION; an index past the
vertex count; an image that is neither embedded nor a file beside the `.glb`, or fails to decode; an image that is not PNG (JPEG is refused on purpose: not every raylib build
decodes it); an image wider or taller than `kMaxImageSize` (512 px); a skin with more than `kMaxJoints` (64); a node
hierarchy that is not a tree; a vertex naming a joint its skin lacks or one past `kMaxJoints`; an animation channel whose key count does not
match its times.

**Ignored, listed once each in `ArtModel::warnings`** (logged at load): TEXCOORD_1 and later, `KHR_texture_transform`,
morph targets and morph-weight animation, JOINTS_1/WEIGHTS_1 (4 influences a vertex, `kMaxInfluences`).

**What comes out.**
- `nodes`, sorted so parents come before children; `meshes` (per mesh, `Primitive`s of 40-byte `Vertex`: pos, normal,
  uv, 4 joints, 4 unorm8 weights); `skins`; `clips` (T/R/S channels, Step/Linear/Cubic); `materials`; `images` (RGBA8).
- `Material::name` is the Blender material name. `Image::nearest` is set when any sampler using the image has
  magFilter NEAREST (9728); wrap modes come from the first sampler seen. Base-colour and emissive images are sRGB.
- `bounds` (rest pose) and `animBounds` (rest united with every clip sampled at 30 Hz, 2 to 240 samples a clip): cull
  with `animBounds`.
- `generation`: a counter unique across all loads; the GPU cache re-uploads when it differs.
- Normals are computed (smooth) when the file has none. UV V is not flipped.

**Pose maths (same file):** `RestPose`, `SampleClip(m, clip, t, loop, out)` (sets only the clip's channels: start
from `RestPose`), `BlendPoses`, `NodeGlobals`, `JointMatrices`. raylib matrix order: `MatrixMultiply(a, b)` applies
a first.

Do not: add a second image format or raise a limit here without changing `docs/art/assets.md` and
`tools/ci/asset_budgets.txt` too; call anything GL from the loader.
