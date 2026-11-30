// Art models (#2454): .glb loading into the GL-free art::ArtModel, and pose evaluation. See artmodel.h.
#include "artmodel.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdarg>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iterator>

// raylib compiles cgltf's implementation into rmodels.c (SUPPORT_FILEFORMAT_GLTF); this file uses its declarations
// only, so there is one copy of the parser and the headless server build links it too.
#include "external/cgltf.h"

namespace art {

namespace {

std::atomic<uint64_t> gGeneration{0};

// printf into a std::string: raylib's TextFormat is not thread-safe (a static ring) and caps at 1 KB.
std::string Fmt(const char* fmt, ...) __attribute__((format(printf, 1, 2)));
std::string Fmt(const char* fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    const int n = vsnprintf(nullptr, 0, fmt, ap);
    va_end(ap);
    std::string s(n > 0 ? (size_t)n : 0, '\0');
    va_start(ap, fmt);
    vsnprintf(s.data(), s.size() + 1, fmt, ap);
    va_end(ap);
    return s;
}

BoundingBox EmptyBox() { return BoundingBox{{INFINITY, INFINITY, INFINITY}, {-INFINITY, -INFINITY, -INFINITY}}; }
void Grow(BoundingBox& b, Vector3 p) {
    b.min = Vector3Min(b.min, p);
    b.max = Vector3Max(b.max, p);
}
void Grow(BoundingBox& b, const BoundingBox& o) {
    if (o.min.x > o.max.x) return;
    Grow(b, o.min);
    Grow(b, o.max);
}
bool Empty(const BoundingBox& b) { return b.min.x > b.max.x; }

// glTF stores matrices column-major; raylib's Matrix names its fields m<column-major index>.
Matrix FromGltf(const float* f) {
    Matrix m;
    m.m0 = f[0];  m.m1 = f[1];  m.m2 = f[2];  m.m3 = f[3];
    m.m4 = f[4];  m.m5 = f[5];  m.m6 = f[6];  m.m7 = f[7];
    m.m8 = f[8];  m.m9 = f[9];  m.m10 = f[10]; m.m11 = f[11];
    m.m12 = f[12]; m.m13 = f[13]; m.m14 = f[14]; m.m15 = f[15];
    return m;
}

Matrix ToMatrix(const Transform3& x) {
    return MatrixMultiply(MatrixMultiply(MatrixScale(x.s.x, x.s.y, x.s.z), QuaternionToMatrix(x.r)),
                          MatrixTranslate(x.t.x, x.t.y, x.t.z));
}

Transform3 Decompose(const Matrix& m) {
    Transform3 x;
    x.t = {m.m12, m.m13, m.m14};
    const Vector3 c0{m.m0, m.m1, m.m2}, c1{m.m4, m.m5, m.m6}, c2{m.m8, m.m9, m.m10};
    x.s = {Vector3Length(c0), Vector3Length(c1), Vector3Length(c2)};
    Matrix r = MatrixIdentity();
    if (x.s.x > 0) { r.m0 = c0.x / x.s.x; r.m1 = c0.y / x.s.x; r.m2 = c0.z / x.s.x; }
    if (x.s.y > 0) { r.m4 = c1.x / x.s.y; r.m5 = c1.y / x.s.y; r.m6 = c1.z / x.s.y; }
    if (x.s.z > 0) { r.m8 = c2.x / x.s.z; r.m9 = c2.y / x.s.z; r.m10 = c2.z / x.s.z; }
    x.r = QuaternionNormalize(QuaternionFromMatrix(r));
    return x;
}

Quaternion NlerpShortest(Quaternion a, Quaternion b, float w) {
    if (a.x * b.x + a.y * b.y + a.z * b.z + a.w * b.w < 0.0f) b = {-b.x, -b.y, -b.z, -b.w};
    return QuaternionNormalize({a.x + (b.x - a.x) * w, a.y + (b.y - a.y) * w, a.z + (b.z - a.z) * w,
                                a.w + (b.w - a.w) * w});
}

template <class T> int IndexOf(const T* base, const T* p) { return p ? (int)(p - base) : -1; }

bool ReadFile(const std::string& path, std::vector<uint8_t>& out) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    out.assign(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
    return true;
}

// Bytes of an image: its buffer view (a .glb embeds them) or a file next to the model.
bool ImageBytes(const cgltf_image& img, const std::string& dir, std::vector<uint8_t>& out, std::string& ext) {
    const char* mime = img.mime_type ? img.mime_type : "";
    if (img.buffer_view && img.buffer_view->buffer && img.buffer_view->buffer->data) {
        const uint8_t* p = (const uint8_t*)img.buffer_view->buffer->data + img.buffer_view->offset;
        out.assign(p, p + img.buffer_view->size);
        ext = strstr(mime, "jpeg") ? ".jpg" : ".png";
        return true;
    }
    if (img.uri && strncmp(img.uri, "data:", 5) != 0) {
        const std::string file = dir + img.uri;
        const char* e = strrchr(img.uri, '.');
        ext = e ? e : ".png";
        return ReadFile(file, out);
    }
    return false; // data: URIs: export as .glb
}

// Unorm8 weights that sum to exactly 255 (the largest weight takes the rounding remainder).
void QuantiseWeights(const float w[4], uint8_t out[4]) {
    float sum = 0;
    for (int i = 0; i < 4; ++i) sum += std::max(w[i], 0.0f);
    if (sum <= 0) { out[0] = 255; out[1] = out[2] = out[3] = 0; return; }
    int total = 0, biggest = 0;
    for (int i = 0; i < 4; ++i) {
        out[i] = (uint8_t)std::lround(std::max(w[i], 0.0f) / sum * 255.0f);
        total += out[i];
        if (w[i] > w[biggest]) biggest = i;
    }
    out[biggest] = (uint8_t)(out[biggest] + (255 - total));
}

void SmoothNormals(Primitive& p) {
    std::vector<Vector3> n(p.vertices.size(), Vector3{0, 0, 0});
    for (size_t i = 0; i + 2 < p.indices.size(); i += 3) {
        const uint32_t a = p.indices[i], b = p.indices[i + 1], c = p.indices[i + 2];
        const Vector3 pa{p.vertices[a].pos[0], p.vertices[a].pos[1], p.vertices[a].pos[2]};
        const Vector3 pb{p.vertices[b].pos[0], p.vertices[b].pos[1], p.vertices[b].pos[2]};
        const Vector3 pc{p.vertices[c].pos[0], p.vertices[c].pos[1], p.vertices[c].pos[2]};
        const Vector3 f = Vector3CrossProduct(Vector3Subtract(pb, pa), Vector3Subtract(pc, pa)); // area-weighted
        n[a] = Vector3Add(n[a], f); n[b] = Vector3Add(n[b], f); n[c] = Vector3Add(n[c], f);
    }
    for (size_t i = 0; i < n.size(); ++i) {
        const Vector3 u = Vector3Length(n[i]) > 0 ? Vector3Normalize(n[i]) : Vector3{0, 1, 0};
        p.vertices[i].normal[0] = u.x; p.vertices[i].normal[1] = u.y; p.vertices[i].normal[2] = u.z;
    }
}

bool LoadPrimitive(const cgltf_primitive& src, const cgltf_data* data, Primitive& dst, std::string& err) {
    if (src.type != cgltf_primitive_type_triangles) { err = "a primitive is not a triangle list"; return false; }
    const cgltf_accessor *pos = nullptr, *nrm = nullptr, *uv = nullptr, *jnt = nullptr, *wgt = nullptr;
    for (cgltf_size i = 0; i < src.attributes_count; ++i) {
        const cgltf_attribute& a = src.attributes[i];
        if (a.type == cgltf_attribute_type_position) pos = a.data;
        else if (a.type == cgltf_attribute_type_normal) nrm = a.data;
        else if (a.type == cgltf_attribute_type_texcoord && a.index == 0) uv = a.data;
        else if (a.type == cgltf_attribute_type_joints && a.index == 0) jnt = a.data;
        else if (a.type == cgltf_attribute_type_weights && a.index == 0) wgt = a.data;
    }
    if (!pos) { err = "a primitive has no POSITION"; return false; }
    const size_t n = pos->count;
    dst.vertices.assign(n, Vertex{});
    dst.bounds = EmptyBox();
    for (size_t i = 0; i < n; ++i) {
        Vertex& v = dst.vertices[i];
        cgltf_accessor_read_float(pos, i, v.pos, 3);
        Grow(dst.bounds, Vector3{v.pos[0], v.pos[1], v.pos[2]});
        if (nrm) cgltf_accessor_read_float(nrm, i, v.normal, 3);
        if (uv) cgltf_accessor_read_float(uv, i, v.uv, 2);
        if (jnt && wgt) {
            cgltf_uint j[4] = {0, 0, 0, 0};
            float w[4] = {0, 0, 0, 0};
            cgltf_accessor_read_uint(jnt, i, j, 4);
            cgltf_accessor_read_float(wgt, i, w, 4);
            for (int k = 0; k < 4; ++k) {
                if (j[k] >= (cgltf_uint)kMaxJoints) { err = "a vertex names a joint past kMaxJoints"; return false; }
                v.joints[k] = (uint8_t)j[k];
            }
            QuantiseWeights(w, v.weights);
        } else {
            v.weights[0] = 255;
        }
    }
    if (src.indices) {
        dst.indices.resize(src.indices->count);
        for (size_t i = 0; i < dst.indices.size(); ++i) dst.indices[i] = (uint32_t)cgltf_accessor_read_index(src.indices, i);
    } else {
        dst.indices.resize(n);
        for (size_t i = 0; i < n; ++i) dst.indices[i] = (uint32_t)i;
    }
    for (uint32_t ix : dst.indices)
        if (ix >= n) { err = "an index is past the vertex count"; return false; }
    if (!nrm) SmoothNormals(dst);
    dst.material = IndexOf(data->materials, src.material);
    return true;
}

// Model-space position of every vertex of the model in this pose, into b.
void GrowPosed(const ArtModel& m, const Pose& pose, BoundingBox& b) {
    std::vector<Matrix> globals(m.nodes.size());
    NodeGlobals(m, pose, globals.data());
    Matrix joints[kMaxJoints];
    for (size_t ni = 0; ni < m.nodes.size(); ++ni) {
        const Node& node = m.nodes[ni];
        if (node.mesh < 0) continue;
        const bool skinned = node.skin >= 0;
        if (skinned) JointMatrices(m, node.skin, pose, joints, globals.data());
        for (const Primitive& p : m.meshes[node.mesh]) {
            for (const Vertex& v : p.vertices) {
                const Vector3 pos{v.pos[0], v.pos[1], v.pos[2]};
                if (!skinned) { Grow(b, Vector3Transform(pos, globals[ni])); continue; }
                Vector3 s{0, 0, 0};
                for (int k = 0; k < kMaxInfluences; ++k) {
                    if (!v.weights[k]) continue;
                    s = Vector3Add(s, Vector3Scale(Vector3Transform(pos, joints[v.joints[k]]), v.weights[k] / 255.0f));
                }
                Grow(b, s);
            }
        }
    }
}

} // namespace

bool IsLfsPointer(const void* data, size_t size) {
    static const char kHead[] = "version https://git-lfs";
    return size >= sizeof(kHead) - 1 && memcmp(data, kHead, sizeof(kHead) - 1) == 0;
}

template <typename T>
static int IndexByName(const std::vector<T>& v, const std::string& name) {
    for (size_t i = 0; i < v.size(); ++i)
        if (v[i].name == name) return (int)i;
    return -1;
}
int ArtModel::clipIndex(const std::string& name) const { return IndexByName(clips, name); }
int ArtModel::materialIndex(const std::string& name) const { return IndexByName(materials, name); }
int ArtModel::nodeIndex(const std::string& name) const { return IndexByName(nodes, name); }

std::shared_ptr<const ArtModel> LoadArtModel(const std::string& path, std::string* errOut) {
    std::string err;
    auto fail = [&](const std::string& why) -> std::shared_ptr<const ArtModel> {
        if (errOut) *errOut = path + ": " + why;
        return nullptr;
    };
    std::vector<uint8_t> bytes;
    if (!ReadFile(path, bytes)) return fail("no such file");
    if (IsLfsPointer(bytes.data(), bytes.size())) return fail("a Git LFS pointer (run git lfs pull)");

    cgltf_options options{};
    cgltf_data* data = nullptr;
    if (cgltf_parse(&options, bytes.data(), bytes.size(), &data) != cgltf_result_success) return fail("not a glTF file");
    std::unique_ptr<cgltf_data, void (*)(cgltf_data*)> own(data, cgltf_free);
    if (cgltf_load_buffers(&options, data, path.c_str()) != cgltf_result_success) return fail("buffers failed to load");
    if (cgltf_validate(data) != cgltf_result_success) return fail("glTF validation failed");

    auto m = std::make_shared<ArtModel>();
    m->path = path;
    const size_t slash = path.find_last_of("/\\");
    const std::string dir = slash == std::string::npos ? "" : path.substr(0, slash + 1);

    // Images, then which of them are sRGB (their use decides).
    m->images.resize(data->images_count);
    for (size_t i = 0; i < data->images_count; ++i) {
        std::vector<uint8_t> raw;
        std::string ext;
        if (!ImageBytes(data->images[i], dir, raw, ext)) return fail("an image is neither in the .glb nor a file beside it");
        // PNG only: raylib decodes JPEG only when SUPPORT_FILEFORMAT_JPG is on, which not every build guarantees, so a
        // JPEG would load on one machine and fall back on another (docs/art/assets.md).
        if (ext != ".png" && ext != ".PNG") return fail("an image is not a PNG (export textures as PNG)");
        ::Image img = LoadImageFromMemory(ext.c_str(), raw.data(), (int)raw.size());
        if (!img.data) return fail("an image failed to decode");
        if (img.width > kMaxImageSize || img.height > kMaxImageSize) {
            const int w = img.width, h = img.height;
            UnloadImage(img);
            return fail(Fmt("an image is %dx%d, over the %d budget", w, h, kMaxImageSize));
        }
        ImageFormat(&img, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
        Image& out = m->images[i];
        out.width = img.width;
        out.height = img.height;
        const uint8_t* px = (const uint8_t*)img.data;
        out.rgba8.assign(px, px + (size_t)img.width * img.height * 4);
        UnloadImage(img);
    }
    auto warn = [&](const std::string& w) {
        if (std::find(m->warnings.begin(), m->warnings.end(), w) == m->warnings.end()) m->warnings.push_back(w);
    };
    auto imageOf = [&](const cgltf_texture_view& v) {
        if (!v.texture || !v.texture->image) return -1;
        if (v.texcoord != 0) warn("a texture uses TEXCOORD_1 or later: drawn with TEXCOORD_0");
        if (v.has_transform) warn("KHR_texture_transform ignored");
        const int idx = (int)IndexOf(data->images, v.texture->image);
        // 9728 = GL_NEAREST in glTF's sampler enum; one nearest use makes the image nearest (one GL texture per image).
        if (idx >= 0 && v.texture->sampler && v.texture->sampler->mag_filter == 9728) m->images[idx].nearest = true;
        // Its wrap modes (GL enums, glTF's default REPEAT); the first use with a sampler decides (#2550).
        if (idx >= 0 && v.texture->sampler && !m->images[idx].wrapSet) {
            m->images[idx].wrapS = v.texture->sampler->wrap_s;
            m->images[idx].wrapT = v.texture->sampler->wrap_t;
            m->images[idx].wrapSet = true;
        }
        return idx;
    };

    m->materials.resize(data->materials_count);
    for (size_t i = 0; i < data->materials_count; ++i) {
        const cgltf_material& s = data->materials[i];
        Material& d = m->materials[i];
        if (s.name) d.name = s.name;
        if (s.has_pbr_metallic_roughness) {
            const cgltf_pbr_metallic_roughness& p = s.pbr_metallic_roughness;
            memcpy(d.baseColor, p.base_color_factor, sizeof d.baseColor);
            d.metallic = p.metallic_factor;
            d.roughness = p.roughness_factor;
            d.baseColorImage = imageOf(p.base_color_texture);
            d.metalRoughImage = imageOf(p.metallic_roughness_texture);
        }
        memcpy(d.emissive, s.emissive_factor, sizeof d.emissive);
        if (s.has_emissive_strength) d.emissiveStrength = s.emissive_strength.emissive_strength;
        d.normalImage = imageOf(s.normal_texture);
        d.emissiveImage = imageOf(s.emissive_texture);
        d.alpha = s.alpha_mode == cgltf_alpha_mode_mask    ? Material::Alpha::Mask
                  : s.alpha_mode == cgltf_alpha_mode_blend ? Material::Alpha::Blend
                                                           : Material::Alpha::Opaque;
        d.alphaCutoff = s.alpha_cutoff;
        d.doubleSided = s.double_sided;
        if (d.baseColorImage >= 0) m->images[d.baseColorImage].srgb = true;
        if (d.emissiveImage >= 0) m->images[d.emissiveImage].srgb = true;
    }

    m->meshes.resize(data->meshes_count);
    for (size_t i = 0; i < data->meshes_count; ++i) {
        m->meshes[i].resize(data->meshes[i].primitives_count);
        for (size_t k = 0; k < data->meshes[i].primitives_count; ++k) {
            const cgltf_primitive& src = data->meshes[i].primitives[k];
            if (!LoadPrimitive(src, data, m->meshes[i][k], err)) return fail(err);
            if (src.targets_count) warn("morph targets ignored");
            for (cgltf_size a = 0; a < src.attributes_count; ++a)
                if ((src.attributes[a].type == cgltf_attribute_type_joints || src.attributes[a].type == cgltf_attribute_type_weights) &&
                    src.attributes[a].index > 0)
                    warn("JOINTS_1 / WEIGHTS_1 ignored: 4 influences per vertex");
            m->triangles += (int)m->meshes[i][k].indices.size() / 3;
        }
    }

    // Nodes in an order where parents come first (breadth-first from the roots); remap[] maps glTF index -> ours.
    std::vector<int> order, remap(data->nodes_count, -1);
    for (size_t i = 0; i < data->nodes_count; ++i)
        if (!data->nodes[i].parent) order.push_back((int)i);
    for (size_t q = 0; q < order.size(); ++q) {
        const cgltf_node& n = data->nodes[order[q]];
        for (size_t c = 0; c < n.children_count; ++c) order.push_back(IndexOf(data->nodes, n.children[c]));
    }
    if (order.size() != data->nodes_count) return fail("the node hierarchy is not a tree");
    for (size_t i = 0; i < order.size(); ++i) remap[order[i]] = (int)i;
    m->nodes.resize(order.size());
    for (size_t i = 0; i < order.size(); ++i) {
        const cgltf_node& s = data->nodes[order[i]];
        Node& d = m->nodes[i];
        d.name = s.name ? s.name : "";
        d.parent = s.parent ? remap[IndexOf(data->nodes, s.parent)] : -1;
        d.mesh = IndexOf(data->meshes, s.mesh);
        d.skin = IndexOf(data->skins, s.skin);
        if (s.has_matrix) {
            d.rest = Decompose(FromGltf(s.matrix));
        } else {
            if (s.has_translation) d.rest.t = {s.translation[0], s.translation[1], s.translation[2]};
            if (s.has_rotation) d.rest.r = {s.rotation[0], s.rotation[1], s.rotation[2], s.rotation[3]};
            if (s.has_scale) d.rest.s = {s.scale[0], s.scale[1], s.scale[2]};
        }
    }

    m->skins.resize(data->skins_count);
    for (size_t i = 0; i < data->skins_count; ++i) {
        const cgltf_skin& s = data->skins[i];
        if (s.joints_count > (cgltf_size)kMaxJoints)
            return fail(Fmt("a skin has %d joints, over kMaxJoints %d", (int)s.joints_count, kMaxJoints));
        Skin& d = m->skins[i];
        for (size_t j = 0; j < s.joints_count; ++j) {
            d.joints.push_back(remap[IndexOf(data->nodes, s.joints[j])]);
            float f[16] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1};
            if (s.inverse_bind_matrices) cgltf_accessor_read_float(s.inverse_bind_matrices, j, f, 16);
            d.inverseBind.push_back(FromGltf(f));
        }
    }

    // A skinned mesh's vertices name joints of its node's skin only (the bounds and the renderer index by them).
    for (const Node& node : m->nodes) {
        if (node.mesh < 0 || node.skin < 0) continue;
        const size_t count = m->skins[node.skin].joints.size();
        for (const Primitive& p : m->meshes[node.mesh])
            for (const Vertex& v : p.vertices)
                for (int k = 0; k < kMaxInfluences; ++k)
                    if (v.weights[k] && v.joints[k] >= count) return fail("a vertex names a joint its skin does not have");
    }

    m->clips.resize(data->animations_count);
    for (size_t i = 0; i < data->animations_count; ++i) {
        const cgltf_animation& s = data->animations[i];
        Clip& d = m->clips[i];
        d.name = s.name ? std::string(s.name) : Fmt("clip%d", (int)i);
        for (size_t c = 0; c < s.channels_count; ++c) {
            const cgltf_animation_channel& ch = s.channels[c];
            if (!ch.target_node || !ch.sampler) continue;
            Clip::Channel o;
            if (ch.target_path == cgltf_animation_path_type_translation) o.path = Clip::Channel::Path::T;
            else if (ch.target_path == cgltf_animation_path_type_rotation) o.path = Clip::Channel::Path::R;
            else if (ch.target_path == cgltf_animation_path_type_scale) o.path = Clip::Channel::Path::S;
            else { warn("morph weight animation ignored"); continue; }
            o.node = remap[IndexOf(data->nodes, ch.target_node)];
            o.interp = ch.sampler->interpolation == cgltf_interpolation_type_step           ? Clip::Channel::Interp::Step
                       : ch.sampler->interpolation == cgltf_interpolation_type_cubic_spline ? Clip::Channel::Interp::Cubic
                                                                                           : Clip::Channel::Interp::Linear;
            const cgltf_accessor* in = ch.sampler->input;
            const cgltf_accessor* out = ch.sampler->output;
            o.times.resize(in->count);
            cgltf_accessor_unpack_floats(in, o.times.data(), o.times.size());
            o.values.resize(cgltf_accessor_unpack_floats(out, nullptr, 0));
            cgltf_accessor_unpack_floats(out, o.values.data(), o.values.size());
            const size_t width = o.path == Clip::Channel::Path::R ? 4 : 3;
            const size_t perKey = o.interp == Clip::Channel::Interp::Cubic ? 3 * width : width;
            if (o.times.empty() || o.values.size() != o.times.size() * perKey) return fail("an animation channel's keys do not match its times");
            d.duration = std::max(d.duration, o.times.back());
            d.channels.push_back(std::move(o));
        }
    }

    // Bounds: the rest pose, and every clip sampled at 30 Hz (at least its two ends, at most 240 samples).
    Pose pose;
    RestPose(*m, pose);
    m->bounds = EmptyBox();
    GrowPosed(*m, pose, m->bounds);
    if (Empty(m->bounds)) m->bounds = BoundingBox{{0, 0, 0}, {0, 0, 0}};
    m->animBounds = m->bounds;
    for (size_t c = 0; c < m->clips.size(); ++c) {
        Clip& clip = m->clips[c];
        clip.bounds = EmptyBox();
        const int samples = std::clamp((int)std::ceil(clip.duration * 30.0f) + 1, 2, 240);
        for (int k = 0; k < samples; ++k) {
            RestPose(*m, pose);
            SampleClip(*m, (int)c, clip.duration * k / (samples - 1), false, pose);
            GrowPosed(*m, pose, clip.bounds);
        }
        if (Empty(clip.bounds)) clip.bounds = m->bounds;
        Grow(m->animBounds, clip.bounds);
    }
    m->generation = ++gGeneration;
    return m;
}

void RestPose(const ArtModel& m, Pose& out) {
    out.local.resize(m.nodes.size());
    for (size_t i = 0; i < m.nodes.size(); ++i) out.local[i] = m.nodes[i].rest;
}

void SampleClip(const ArtModel& m, int clipIx, float t, bool loop, Pose& out) {
    if (clipIx < 0 || clipIx >= (int)m.clips.size()) return;
    const Clip& clip = m.clips[clipIx];
    if (loop && clip.duration > 0) {
        t = std::fmod(t, clip.duration);
        if (t < 0) t += clip.duration;
    }
    for (const Clip::Channel& ch : clip.channels) {
        if (ch.node < 0 || ch.node >= (int)out.local.size()) continue;
        const int width = ch.path == Clip::Channel::Path::R ? 4 : 3;
        const bool cubic = ch.interp == Clip::Channel::Interp::Cubic;
        const int stride = cubic ? 3 * width : width;
        const int valueAt = cubic ? width : 0; // a cubic key is in-tangent, value, out-tangent
        const int n = (int)ch.times.size();
        float v[4];
        const auto key = [&](int k, int part) { return &ch.values[(size_t)k * stride + part]; };
        if (t <= ch.times[0] || n == 1) {
            memcpy(v, key(0, valueAt), width * sizeof(float));
        } else if (t >= ch.times[n - 1]) {
            memcpy(v, key(n - 1, valueAt), width * sizeof(float));
        } else {
            const int k1 = (int)(std::upper_bound(ch.times.begin(), ch.times.end(), t) - ch.times.begin());
            const int k0 = k1 - 1;
            const float dt = ch.times[k1] - ch.times[k0];
            const float s = dt > 0 ? (t - ch.times[k0]) / dt : 0.0f;
            const float* a = key(k0, valueAt);
            const float* b = key(k1, valueAt);
            if (ch.interp == Clip::Channel::Interp::Step) {
                memcpy(v, a, width * sizeof(float));
            } else if (cubic) {
                const float* outA = key(k0, 2 * width);
                const float* inB = key(k1, 0);
                const float s2 = s * s, s3 = s2 * s;
                for (int i = 0; i < width; ++i)
                    v[i] = (2 * s3 - 3 * s2 + 1) * a[i] + (s3 - 2 * s2 + s) * dt * outA[i] + (-2 * s3 + 3 * s2) * b[i] +
                           (s3 - s2) * dt * inB[i];
            } else if (width == 4) {
                const Quaternion q = QuaternionSlerp({a[0], a[1], a[2], a[3]}, {b[0], b[1], b[2], b[3]}, s);
                v[0] = q.x; v[1] = q.y; v[2] = q.z; v[3] = q.w;
            } else {
                for (int i = 0; i < width; ++i) v[i] = a[i] + (b[i] - a[i]) * s;
            }
        }
        Transform3& x = out.local[ch.node];
        if (ch.path == Clip::Channel::Path::T) x.t = {v[0], v[1], v[2]};
        else if (ch.path == Clip::Channel::Path::S) x.s = {v[0], v[1], v[2]};
        else x.r = QuaternionNormalize({v[0], v[1], v[2], v[3]});
    }
}

void BlendPoses(const Pose& a, const Pose& b, float wB, Pose& out) {
    const size_t n = std::min(a.local.size(), b.local.size());
    out.local.resize(n);
    for (size_t i = 0; i < n; ++i) {
        out.local[i].t = Vector3Lerp(a.local[i].t, b.local[i].t, wB);
        out.local[i].s = Vector3Lerp(a.local[i].s, b.local[i].s, wB);
        out.local[i].r = NlerpShortest(a.local[i].r, b.local[i].r, wB);
    }
}

void NodeGlobals(const ArtModel& m, const Pose& pose, Matrix* out) {
    for (size_t i = 0; i < m.nodes.size(); ++i) {
        const Transform3& local = i < pose.local.size() ? pose.local[i] : m.nodes[i].rest;
        const Matrix l = ToMatrix(local);
        const int p = m.nodes[i].parent;
        out[i] = p >= 0 ? MatrixMultiply(l, out[p]) : l; // parents come first
    }
}

int JointMatrices(const ArtModel& m, int skinIx, const Pose& pose, Matrix* out, const Matrix* globals) {
    if (skinIx < 0 || skinIx >= (int)m.skins.size()) return 0;
    std::vector<Matrix> own;
    if (!globals) {
        own.resize(m.nodes.size());
        NodeGlobals(m, pose, own.data());
        globals = own.data();
    }
    const Skin& s = m.skins[skinIx];
    for (size_t j = 0; j < s.joints.size(); ++j) out[j] = MatrixMultiply(s.inverseBind[j], globals[s.joints[j]]);
    return (int)s.joints.size();
}

} // namespace art

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests: a two-joint skinned triangle with one clip and a texture, written as a .glb at run time ----
#include "unit_helpers.h"
#include <chrono>
#include <cstdio>

namespace {
using art::Fmt;

struct GlbBuilder {
    std::vector<uint8_t> bin;
    std::string views; // bufferView JSON entries
    int viewCount = 0;
    int add(const void* p, size_t n) { // a 4-byte aligned bufferView; returns its index
        while (bin.size() % 4) bin.push_back(0);
        const size_t off = bin.size();
        bin.insert(bin.end(), (const uint8_t*)p, (const uint8_t*)p + n);
        views += std::string(viewCount ? "," : "") + Fmt("{\"buffer\":0,\"byteOffset\":%d,\"byteLength\":%d}", (int)off, (int)n);
        return viewCount++;
    }
    std::vector<uint8_t> glb(const std::string& jsonBody) const {
        std::string json = "{\"asset\":{\"version\":\"2.0\"},\"buffers\":[{\"byteLength\":" + std::to_string(bin.size()) +
                           "}],\"bufferViews\":[" + views + "]," + jsonBody + "}";
        while (json.size() % 4) json += ' ';
        std::vector<uint8_t> b = bin;
        while (b.size() % 4) b.push_back(0);
        std::vector<uint8_t> out;
        auto u32 = [&](uint32_t v) { for (int i = 0; i < 4; ++i) out.push_back((uint8_t)(v >> (8 * i))); };
        u32(0x46546C67); u32(2); u32((uint32_t)(12 + 8 + json.size() + 8 + b.size()));
        u32((uint32_t)json.size()); u32(0x4E4F534A); out.insert(out.end(), json.begin(), json.end());
        u32((uint32_t)b.size()); u32(0x004E4942); out.insert(out.end(), b.begin(), b.end());
        return out;
    }
};

// Joint 0 at the origin, joint 1 at y = 1 (a child); a triangle whose top vertex (0, 2, 0) follows joint 1. Clip
// "stretch" moves joint 1 from y = 1 to y = 2 over 1 s, linearly. Clip "bend" turns joint 1 from 0 to 90 degrees
// about +Z over 1 s while scaling it (1, 2, 1): it pins the scale-rotate-translate order and the quaternion layout.
// texSize: the base colour texture's size; mime: the image's declared type; nearest: the texture's sampler asks
// magFilter NEAREST (9728), as Blender writes for "Closest" interpolation.
std::string WriteTestGlb(const char* name, int texSize, const char* mime = "image/png", bool nearest = false) {
    GlbBuilder g;
    const float pos[9] = {0, 0, 0, 1, 0, 0, 0, 2, 0};
    const uint8_t joints[12] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0};
    const float weights[12] = {1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0};
    const uint16_t idx[3] = {0, 1, 2};
    const float inv[32] = {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, -1, 0, 1};
    const float times[2] = {0, 1};
    const float tvals[6] = {0, 1, 0, 0, 2, 0};
    const float h = sqrtf(0.5f);
    const float rvals[8] = {0, 0, 0, 1, 0, 0, h, h}; // x, y, z, w: identity, then 90 degrees about +Z
    const float svals[6] = {1, 2, 1, 1, 2, 1};
    ::Image img = GenImageColor(texSize, texSize, RED);
    int pngSize = 0;
    unsigned char* png = ExportImageToMemory(img, ".png", &pngSize);
    UnloadImage(img);
    const int vPos = g.add(pos, sizeof pos), vJ = g.add(joints, sizeof joints), vW = g.add(weights, sizeof weights);
    const int vI = g.add(idx, sizeof idx), vInv = g.add(inv, sizeof inv), vT = g.add(times, sizeof times);
    const int vTv = g.add(tvals, sizeof tvals), vPng = g.add(png, (size_t)pngSize);
    const int vR = g.add(rvals, sizeof rvals), vS = g.add(svals, sizeof svals);
    MemFree(png);
    const std::string body = Fmt(
        "\"accessors\":["
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":3,\"type\":\"VEC3\",\"min\":[0,0,0],\"max\":[1,2,0]},"
        "{\"bufferView\":%d,\"componentType\":5121,\"count\":3,\"type\":\"VEC4\"},"
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":3,\"type\":\"VEC4\"},"
        "{\"bufferView\":%d,\"componentType\":5123,\"count\":3,\"type\":\"SCALAR\"},"
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":2,\"type\":\"MAT4\"},"
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":2,\"type\":\"SCALAR\",\"min\":[0],\"max\":[1]},"
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":2,\"type\":\"VEC3\"},"
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":2,\"type\":\"VEC4\"},"
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":2,\"type\":\"VEC3\"}],"
        "\"images\":[{\"bufferView\":%d,\"mimeType\":\"%s\"}],%s"
        "\"materials\":[{\"name\":\"head\",\"pbrMetallicRoughness\":{\"baseColorTexture\":{\"index\":0},\"metallicFactor\":0}}],"
        "\"meshes\":[{\"primitives\":[{\"attributes\":{\"POSITION\":0,\"JOINTS_0\":1,\"WEIGHTS_0\":2},\"indices\":3,\"material\":0}]}],"
        "\"skins\":[{\"joints\":[1,2],\"inverseBindMatrices\":4}],"
        "\"nodes\":[{\"name\":\"body\",\"mesh\":0,\"skin\":0},{\"name\":\"root\",\"children\":[2]},"
        "{\"name\":\"tip\",\"translation\":[0,1,0]}],"
        "\"animations\":[{\"name\":\"stretch\",\"samplers\":[{\"input\":5,\"output\":6}],"
        "\"channels\":[{\"sampler\":0,\"target\":{\"node\":2,\"path\":\"translation\"}}]},"
        "{\"name\":\"bend\",\"samplers\":[{\"input\":5,\"output\":7},{\"input\":5,\"output\":8}],"
        "\"channels\":[{\"sampler\":0,\"target\":{\"node\":2,\"path\":\"rotation\"}},"
        "{\"sampler\":1,\"target\":{\"node\":2,\"path\":\"scale\"}}]}],"
        "\"scenes\":[{\"nodes\":[0,1]}]",
        vPos, vJ, vW, vI, vInv, vT, vTv, vR, vS, vPng, mime,
        nearest ? "\"samplers\":[{\"magFilter\":9728,\"minFilter\":9987}],\"textures\":[{\"source\":0,\"sampler\":0}],"
                : "\"textures\":[{\"source\":0}],");
    const std::vector<uint8_t> bytes = g.glb(body);
    const std::string path = std::string(name) + ".glb";
    FILE* f = fopen(path.c_str(), "wb");
    if (f) { fwrite(bytes.data(), 1, bytes.size(), f); fclose(f); }
    return path;
}

} // namespace

// The fixture for other files' tests (artregistry.cpp).
std::string ArtModelTest_WriteGlb(const char* name, int texSize) { return WriteTestGlb(name, texSize); }

TEST(ArtModel, LoadsSkinnedTexturedGlb) {
    const std::string path = WriteTestGlb("artmodel_test_skinned", 4);
    std::string err;
    auto m = art::LoadArtModel(path, &err);
    remove(path.c_str());
    ASSERT_TRUE(m) << err;
    EXPECT_EQ(m->triangles, 1);
    ASSERT_EQ(m->nodes.size(), 3u);
    for (size_t i = 0; i < m->nodes.size(); ++i) EXPECT_LT(m->nodes[i].parent, (int)i); // parents first
    ASSERT_EQ(m->skins.size(), 1u);
    EXPECT_EQ(m->skins[0].joints.size(), 2u);
    const art::Vertex& top = m->meshes[0][0].vertices[2];
    EXPECT_EQ(top.joints[0], 1);
    EXPECT_EQ(top.weights[0], 255);
    EXPECT_NEAR(top.normal[2], 1.0f, 1e-5f); // computed: the triangle faces +Z
    ASSERT_EQ(m->images.size(), 1u);
    EXPECT_EQ(m->images[0].width, 4);
    EXPECT_TRUE(m->images[0].srgb); // base colour
    EXPECT_FALSE(m->images[0].nearest); // no sampler: linear
    EXPECT_EQ(m->images[0].rgba8[0], 230); // raylib RED = (230, 41, 55)
    EXPECT_EQ(m->materials[0].baseColorImage, 0);
    EXPECT_EQ(m->materials[0].metallic, 0.0f);
    EXPECT_EQ(m->clipIndex("stretch"), 0);
    EXPECT_EQ(m->clipIndex("walk"), -1);
    EXPECT_EQ(m->materialIndex("head"), 0); // the tint looks materials up by name (#2452)
    EXPECT_EQ(m->materials[0].name, "head");
    EXPECT_EQ(m->materialIndex("suit"), -1);
    EXPECT_EQ(m->nodeIndex(m->nodes[1].name), 1);
    EXPECT_EQ(m->nodeIndex("no such joint"), -1);
    EXPECT_FLOAT_EQ(m->clips[0].duration, 1.0f);
    EXPECT_NEAR(m->bounds.max.y, 2.0f, 1e-5f);     // rest pose
    EXPECT_NEAR(m->animBounds.max.y, 3.0f, 1e-4f); // the clip's end lifts the tip by 1 m
}

// Pixel-art tiles (#2550): a NEAREST mag filter in the glTF sampler reaches the image, so ArtDraw uploads it crisp.
TEST(ArtModel, NearestSamplerMarksImage) {
    const std::string path = WriteTestGlb("artmodel_test_nearest", 4, "image/png", true);
    std::string err;
    auto m = art::LoadArtModel(path, &err);
    remove(path.c_str());
    ASSERT_TRUE(m) << err;
    ASSERT_EQ(m->images.size(), 1u);
    EXPECT_TRUE(m->images[0].nearest);
}

TEST(ArtModel, PoseToJointMatrices) {
    const std::string path = WriteTestGlb("artmodel_test_pose", 4);
    std::string err;
    auto m = art::LoadArtModel(path, &err);
    remove(path.c_str());
    ASSERT_TRUE(m) << err;
    art::Pose pose;
    art::RestPose(*m, pose);
    Matrix j[art::kMaxJoints];
    ASSERT_EQ(art::JointMatrices(*m, 0, pose, j), 2);
    const Vector3 tip{0, 2, 0};
    EXPECT_NEAR(Vector3Transform(tip, j[1]).y, 2.0f, 1e-5f); // rest pose: identity skinning
    art::SampleClip(*m, 0, 0.5f, false, pose);
    art::JointMatrices(*m, 0, pose, j);
    EXPECT_NEAR(Vector3Transform(tip, j[1]).y, 2.5f, 1e-5f); // joint 1 at y = 1.5
    art::SampleClip(*m, 0, 1.25f, true, pose);               // wraps to 0.25
    art::JointMatrices(*m, 0, pose, j);
    EXPECT_NEAR(Vector3Transform(tip, j[1]).y, 2.25f, 1e-5f);
    art::Pose rest, blended;
    art::RestPose(*m, rest);
    art::BlendPoses(rest, pose, 0.5f, blended); // tip y: 1 and 1.25 -> 1.125
    const int tipNode = m->skins[0].joints[1];
    EXPECT_NEAR(blended.local[tipNode].t.y, 1.125f, 1e-5f);
    std::vector<Matrix> g(m->nodes.size());
    art::NodeGlobals(*m, pose, g.data());
    EXPECT_NEAR(g[tipNode].m13, 1.25f, 1e-5f); // the tip's model-space translation
}

TEST(ArtModel, RefusesMissingPointerAndOverBudget) {
    std::string err;
    EXPECT_FALSE(art::LoadArtModel("artmodel_test_no_such.glb", &err));
    EXPECT_NE(err.find("no such file"), std::string::npos);

    const char* pointer = "version https://git-lfs.github.com/spec/v1\noid sha256:00\nsize 1234\n";
    FILE* f = fopen("artmodel_test_pointer.glb", "wb");
    ASSERT_TRUE(f);
    fwrite(pointer, 1, strlen(pointer), f);
    fclose(f);
    EXPECT_FALSE(art::LoadArtModel("artmodel_test_pointer.glb", &err));
    remove("artmodel_test_pointer.glb");
    EXPECT_NE(err.find("LFS pointer"), std::string::npos);

    const std::string big = WriteTestGlb("artmodel_test_big", art::kMaxImageSize + 1);
    EXPECT_FALSE(art::LoadArtModel(big, &err));
    remove(big.c_str());
    EXPECT_NE(err.find("over the 512 budget"), std::string::npos) << err;
}

TEST(ArtModel, RotationAndScaleKeys) {
    const std::string path = WriteTestGlb("artmodel_test_bend", 4);
    std::string err;
    auto m = art::LoadArtModel(path, &err);
    remove(path.c_str());
    ASSERT_TRUE(m) << err;
    EXPECT_TRUE(m->warnings.empty());
    const int bend = m->clipIndex("bend");
    ASSERT_EQ(bend, 1);
    art::Pose pose;
    Matrix j[art::kMaxJoints];
    const Vector3 tip{0, 2, 0}; // 1 m above joint 1
    // 45 degrees (slerp halfway): offset (0, 1) scaled to (0, 2), turned to (-1.414, 1.414), then joint 1's (0, 1).
    // Rotating before scaling would give x = -0.707.
    art::RestPose(*m, pose);
    art::SampleClip(*m, bend, 0.5f, false, pose);
    art::JointMatrices(*m, 0, pose, j);
    const Vector3 half = Vector3Transform(tip, j[1]);
    EXPECT_NEAR(half.x, -2.0f * sqrtf(0.5f), 1e-5f);
    EXPECT_NEAR(half.y, 1.0f + 2.0f * sqrtf(0.5f), 1e-5f);
    // 90 degrees: (-2, 1, 0); the clip's bounds hold it.
    art::SampleClip(*m, bend, 1.0f, false, pose);
    art::JointMatrices(*m, 0, pose, j);
    const Vector3 end = Vector3Transform(tip, j[1]);
    EXPECT_NEAR(end.x, -2.0f, 1e-5f);
    EXPECT_NEAR(end.y, 1.0f, 1e-5f);
    EXPECT_NEAR(m->clips[bend].bounds.min.x, -2.0f, 1e-4f);
    EXPECT_NEAR(m->animBounds.min.x, -2.0f, 1e-4f);
}

TEST(ArtModel, RefusesJpeg) {
    // PNG bytes declared as JPEG: refused by the declared type, so the rule holds whether or not the build decodes JPEG.
    const std::string path = WriteTestGlb("artmodel_test_jpeg", 4, "image/jpeg");
    std::string err;
    EXPECT_FALSE(art::LoadArtModel(path, &err));
    remove(path.c_str());
    EXPECT_NE(err.find("not a PNG"), std::string::npos) << err;
}

// A creature-sized rig: a chain of `joints` bones 5 cm apart, `verts` vertices in a column, each weighted to the 4
// nearest bones, and `clips` clips of 2 s with a rotation key per bone at 30 Hz (every bone swings about X).
static std::string WriteRigGlb(const char* name, int joints, int verts, int clips) {
    GlbBuilder g;
    std::vector<float> pos, wts;
    std::vector<uint8_t> jnt;
    std::vector<uint32_t> idx;
    const float height = 0.05f * joints;
    for (int v = 0; v < verts; ++v) {
        const float y = height * v / (verts - 1), a = 6.2832f * (v % 16) / 16.0f;
        pos.insert(pos.end(), {0.3f * cosf(a), y, 0.3f * sinf(a)});
        const int b = std::min((int)(y / 0.05f), joints - 1);
        for (int k = 0; k < 4; ++k) jnt.push_back((uint8_t)std::clamp(b - 1 + k, 0, joints - 1));
        wts.insert(wts.end(), {0.1f, 0.5f, 0.3f, 0.1f});
    }
    for (int v = 0; v + 17 < verts; ++v) idx.insert(idx.end(), {(uint32_t)v, (uint32_t)v + 1, (uint32_t)v + 16});
    std::vector<float> inv;
    for (int k = 0; k < joints; ++k) inv.insert(inv.end(), {1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, -0.05f * k, 0, 1});
    const int keys = 61;
    std::vector<float> times, rot;
    for (int k = 0; k < keys; ++k) {
        times.push_back(2.0f * k / (keys - 1));
        const float half = 0.2f * sinf(3.1416f * k / (keys - 1));
        rot.insert(rot.end(), {sinf(half), 0, 0, cosf(half)});
    }
    const int vPos = g.add(pos.data(), pos.size() * 4), vJ = g.add(jnt.data(), jnt.size());
    const int vW = g.add(wts.data(), wts.size() * 4), vI = g.add(idx.data(), idx.size() * 4);
    const int vInv = g.add(inv.data(), inv.size() * 4), vT = g.add(times.data(), times.size() * 4);
    const int vR = g.add(rot.data(), rot.size() * 4);
    std::string nodes = "{\"name\":\"body\",\"mesh\":0,\"skin\":0}", skinJoints, samplers, anims;
    for (int k = 0; k < joints; ++k) {
        nodes += Fmt(",{\"name\":\"b%d\",\"translation\":[0,%g,0]%s}", k, k ? 0.05 : 0.0,
                     k + 1 < joints ? Fmt(",\"children\":[%d]", k + 2).c_str() : "");
        skinJoints += Fmt("%s%d", k ? "," : "", k + 1);
    }
    for (int c = 0; c < clips; ++c) {
        std::string s, ch;
        for (int k = 0; k < joints; ++k) {
            s += Fmt("%s{\"input\":5,\"output\":6}", k ? "," : "");
            ch += Fmt("%s{\"sampler\":%d,\"target\":{\"node\":%d,\"path\":\"rotation\"}}", k ? "," : "", k, k + 1);
        }
        anims += Fmt("%s{\"name\":\"clip%d\",\"samplers\":[%s],\"channels\":[%s]}", c ? "," : "", c, s.c_str(), ch.c_str());
    }
    const std::string body = Fmt(
        "\"accessors\":["
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":%d,\"type\":\"VEC3\",\"min\":[-0.3,0,-0.3],\"max\":[0.3,%g,0.3]},"
        "{\"bufferView\":%d,\"componentType\":5121,\"count\":%d,\"type\":\"VEC4\"},"
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":%d,\"type\":\"VEC4\"},"
        "{\"bufferView\":%d,\"componentType\":5125,\"count\":%d,\"type\":\"SCALAR\"},"
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":%d,\"type\":\"MAT4\"},"
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":%d,\"type\":\"SCALAR\",\"min\":[0],\"max\":[2]},"
        "{\"bufferView\":%d,\"componentType\":5126,\"count\":%d,\"type\":\"VEC4\"}],"
        "\"meshes\":[{\"primitives\":[{\"attributes\":{\"POSITION\":0,\"JOINTS_0\":1,\"WEIGHTS_0\":2},\"indices\":3}]}],"
        "\"skins\":[{\"joints\":[%s],\"inverseBindMatrices\":4}],\"nodes\":[%s],\"animations\":[%s],"
        "\"scenes\":[{\"nodes\":[0,1]}]",
        vPos, verts, height, vJ, verts, vW, verts, vI, (int)idx.size(), vInv, joints, vT, keys, vR, keys,
        skinJoints.c_str(), nodes.c_str(), anims.c_str());
    const std::vector<uint8_t> bytes = g.glb(body);
    const std::string path = std::string(name) + ".glb";
    FILE* f = fopen(path.c_str(), "wb");
    if (f) { fwrite(bytes.data(), 1, bytes.size(), f); fclose(f); }
    return path;
}

TEST(ArtModel, RigLoadTime) {
    // L&G's review of #2483: the 30 Hz all-vertex bounds sampling must stay well under ~100 ms on a creature rig,
    // else bound per joint. 40 bones, 6000 vertices, 4 clips of 2 s = 244 posed samples. The budget here is loose
    // (unoptimised CI builds, shared runners); the printed time is the number to read.
    const std::string path = WriteRigGlb("artmodel_test_rig", 40, 6000, 4);
    std::string err;
    const auto t0 = std::chrono::steady_clock::now(); // wall-clock: this test measures load time
    auto m = art::LoadArtModel(path, &err);
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    remove(path.c_str());
    ASSERT_TRUE(m) << err;
    EXPECT_EQ(m->skins[0].joints.size(), 40u);
    EXPECT_EQ(m->clips.size(), 4u);
    EXPECT_GT(m->animBounds.max.z, m->bounds.max.z); // the swing moves the column past its rest bounds
    printf("[ ArtModel ] rig load (40 joints, 6000 vertices, 4 x 2 s clips): %.1f ms\n", ms);
    EXPECT_LT(ms, 1000.0);
}

TEST(ArtModel, GenerationIsUniqueAcrossLoads) {
    const std::string path = WriteTestGlb("artmodel_test_gen", 2);
    auto a = art::LoadArtModel(path, nullptr);
    auto b = art::LoadArtModel(path, nullptr);
    remove(path.c_str());
    ASSERT_TRUE(a && b);
    EXPECT_NE(a->generation, b->generation);
}
#endif // RAYLIBGAME_UNIT_TESTS
