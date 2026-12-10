// Art models (#2454): the CPU side of a .glb model, parsed, decoded and posed without GL, so a model loads on a job
// thread and the pose maths is unit-tested. The Art session owns this file (loader, hot reload, pose evaluation);
// Lighting and Graphics own the GPU side (upload, shaders, shadow casters, culling), keyed on ArtModel::generation.
//
// Frame: glTF +Y up, metres, applied transforms at export (docs/art/assets.md). A model is drawn under its object
// transform and the body's localModel, so nothing inside a model needs doubles (it is metres across).
// Matrices use raylib's conventions: MatrixMultiply(a, b) applies a first, then b; Vector3Transform(v, m) applies m.
#pragma once
#include <cstdint>
#include <memory>
#include <string>
#include <vector>
#include "raylib.h"
#include "raymath.h"

namespace art {

constexpr int kMaxJoints = 64;      // per skin; a creature rig is 20-40 bones (GUESS). A larger skin fails to load.
constexpr int kMaxInfluences = 4;   // per vertex: JOINTS_0 / WEIGHTS_0 only
constexpr int kMaxImageSize = 512;  // texture budget (docs/art/assets.md): a larger image fails to load

// One interleaved vertex, 40 bytes. Static meshes have joints = 0, weights = {255, 0, 0, 0}.
struct Vertex {
    float pos[3];       // mesh space
    float normal[3];    // computed (smooth) when the file has none
    float uv[2];        // TEXCOORD_0, top-left origin as glTF (V not flipped: the renderer handles it at upload)
    uint8_t joints[4];  // index into Skin::joints (not node indices)
    uint8_t weights[4]; // unorm8, sum 255
};
static_assert(sizeof(Vertex) == 40, "the renderer's vertex layout");

struct Image {
    int width = 0, height = 0;   // <= kMaxImageSize each
    std::vector<uint8_t> rgba8;  // decoded, width * height * 4, top row first
    bool srgb = false;           // used as base colour or emissive: sRGB; normal and metal-rough: linear
    bool nearest = false;        // a sampler asks magFilter NEAREST (Blender "Closest"): pixel-art tiles stay crisp (#2550)
    int wrapS = 10497, wrapT = 10497; // the sampler's wrap modes, GL enums: 10497 REPEAT, 33071 CLAMP_TO_EDGE, 33648 MIRRORED_REPEAT
    bool wrapSet = false;        // (loader) a sampler has set wrapS/wrapT
};

struct Material {   // glTF metallic-roughness; -1 = no texture
    std::string name;  // the Blender material name: the game tints by it ("suit", "head"; #2452, ArtTint)
    float baseColor[4] = {1, 1, 1, 1};
    float metallic = 1.0f, roughness = 1.0f; // glTF defaults
    float emissive[3] = {0, 0, 0};
    float emissiveStrength = 1.0f;           // KHR_materials_emissive_strength (HDR glow)
    int baseColorImage = -1, normalImage = -1, metalRoughImage = -1, emissiveImage = -1;
    enum class Alpha : uint8_t { Opaque, Mask, Blend } alpha = Alpha::Opaque;
    float alphaCutoff = 0.5f;
    bool doubleSided = false;
};

struct Primitive {                  // one draw: one material
    std::vector<Vertex> vertices;
    std::vector<uint32_t> indices;  // triangle list
    int material = -1;              // -1 = the default material
    BoundingBox bounds{};           // rest, mesh space
};

struct Transform3 { Vector3 t{0, 0, 0}; Quaternion r{0, 0, 0, 1}; Vector3 s{1, 1, 1}; };

struct Node {
    std::string name;
    int parent = -1;   // parents come before children (the loader sorts)
    int mesh = -1;     // index into ArtModel::meshes
    int skin = -1;     // index into ArtModel::skins
    Transform3 rest;   // local transform
};

struct Skin {
    std::vector<int> joints;          // node index per joint, <= kMaxJoints
    std::vector<Matrix> inverseBind;  // one per joint
};

struct Clip {
    std::string name;       // the game's clip name: idle, walk, run, attack... (export guide)
    float duration = 0.0f;  // seconds: the last key time
    struct Channel {
        int node = -1;
        enum class Path : uint8_t { T, R, S } path = Path::T;
        enum class Interp : uint8_t { Step, Linear, Cubic } interp = Interp::Linear;
        std::vector<float> times;   // seconds, ascending
        std::vector<float> values;  // 3 (T, S) or 4 (R) floats per key; Cubic: in-tangent, value, out-tangent per key
    };
    std::vector<Channel> channels;
    BoundingBox bounds{};   // model space, every vertex over the clip (sampled at 30 Hz): culling and shadows
};

struct ArtModel {
    std::string path;
    uint64_t generation = 0;  // unique across all models and reloads: the GPU cache re-uploads when it differs
    std::vector<Node> nodes;
    std::vector<std::vector<Primitive>> meshes;  // per mesh, its primitives
    std::vector<Skin> skins;
    std::vector<Clip> clips;
    std::vector<Material> materials;
    std::vector<Image> images;
    BoundingBox bounds{};      // rest pose, model space
    BoundingBox animBounds{};  // bounds united with every clip's bounds: cull with this one
    int triangles = 0;
    std::vector<std::string> warnings;  // features in the file that the loader ignores (TEXCOORD_1, morphs...), once each
    int clipIndex(const std::string& name) const;      // -1 if absent
    int materialIndex(const std::string& name) const;  // -1 if absent
    int nodeIndex(const std::string& name) const;      // -1 if absent (e.g. "hand_R": where the avatar holds a tool)
};

// Loads and decodes a .glb (raylib's cgltf and image decoders; no GL) on any thread. Returns null with *err set when
// the file is missing, is a Git LFS pointer (CI checkouts never pull LFS, docs/art/assets.md), fails to parse or breaks
// a budget: the caller then draws the code model.
std::shared_ptr<const ArtModel> LoadArtModel(const std::string& path, std::string* err);
// True for the text a Git LFS pointer file starts with (the real file was not fetched).
bool IsLfsPointer(const void* data, size_t size);

// ---- Pose evaluation -> the renderer's matrices ----
struct Pose { std::vector<Transform3> local; };  // one per node
void RestPose(const ArtModel& m, Pose& out);
// Sets the channels' nodes from clip at t seconds (wrapped when loop, else clamped); other nodes keep out's values, so
// start from RestPose. out must have one entry per node.
void SampleClip(const ArtModel& m, int clip, float t, bool loop, Pose& out);
// out = a blended towards b by wB in [0, 1]: lerp T and S, normalised lerp of R along the shortest arc.
void BlendPoses(const Pose& a, const Pose& b, float wB, Pose& out);
// out[i] = node i's model-space transform (its local after its parents'), one per node. Static mesh nodes draw with
// MatrixMultiply(out[node], objectTransform) then the body's localModel.
void NodeGlobals(const ArtModel& m, const Pose& pose, Matrix* out);
// out[j] = MatrixMultiply(skin.inverseBind[j], global(skin.joints[j])), model space, one per joint; returns the count
// (skin.joints.size()). The renderer skins pos' = sum_i w_i * out[joints_i] * pos, then applies the object transform
// and localModel; the skinned mesh node's own transform is not applied (as glTF says). globals: NodeGlobals' output
// when the caller already has it, else null.
int JointMatrices(const ArtModel& m, int skin, const Pose& pose, Matrix* out, const Matrix* globals = nullptr);

}  // namespace art
