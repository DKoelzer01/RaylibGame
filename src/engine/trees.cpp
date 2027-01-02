#include "trees.h"
#include "biomevariants.h"
#include "envflag.h"
#include "gpumem.h"
#include "jobsystem.h"
#include "profiler.h"
#include "scenetarget.h"
#include "worldtypes.h"
#include "world.h"
#include "treeproto.h"

#include <raymath.h>
#include <rlgl.h>
#include "gpucompute.h"
#include "external/glad.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <cstdio>
#include <fstream>
#include <mutex>
#include <random>
#include <sstream>

// Species data (#1995 phase 2): code defaults (every species is complete without the file), then resources/data/trees.txt.
// Bark and leaf tints multiply the shader's bark brown and climate leaf colour.
static void WoodSpeciesDefaults(WoodSpeciesDef d[kWoodSpecies]) {
    for (int i = 0; i < kWoodSpecies; ++i) {
        d[i] = WoodSpeciesDef{};
        d[i].name = kWoodSpeciesNames[i];
        d[i].log = "oak_log";
    }
    d[(int)WoodSpecies::Birch].texture = BarkTexture::Birch;
    d[(int)WoodSpecies::Birch].size = 0.85f;
    d[(int)WoodSpecies::Pine].conifer = d[(int)WoodSpecies::Spruce].conifer = d[(int)WoodSpecies::Krummholz].conifer = true;
    d[(int)WoodSpecies::Pine].texture = d[(int)WoodSpecies::Spruce].texture = d[(int)WoodSpecies::Krummholz].texture = BarkTexture::Plates;
}
bool WoodSpecies_Parse(const std::string& text, WoodSpeciesDef out[kWoodSpecies], std::string* err) {
    std::istringstream in(text);
    std::string line;
    int lineNo = 0, cur = -1;
    auto fail = [&](const std::string& why) { if (err) *err = "trees.txt:" + std::to_string(lineNo) + ": " + why; return false; };
    auto rgb = [&](std::istringstream& ls, Vector3& v) { return (bool)(ls >> v.x >> v.y >> v.z) && v.x >= 0.0f && v.y >= 0.0f && v.z >= 0.0f; };
    while (std::getline(in, line)) {
        ++lineNo;
        if (const size_t h = line.find('#'); h != std::string::npos) line.resize(h);
        std::istringstream ls(line);
        std::string key, extra;
        if (!(ls >> key)) continue;
        if (key == "species") {
            std::string name;
            ls >> name;
            if ((cur = WoodSpeciesByName(name.c_str())) < 0) return fail("unknown species '" + name + "' (woodspecies.h lists them)");
        } else if (cur < 0) {
            return fail("'" + key + "' before any 'species <name>'");
        } else if (key == "log") {
            if (!(ls >> out[cur].log)) return fail("log takes an item name");
        } else if (key == "bark") {
            if (!rgb(ls, out[cur].bark)) return fail("bark takes three numbers >= 0");
        } else if (key == "leaf") {
            if (!rgb(ls, out[cur].leaf)) return fail("leaf takes three numbers >= 0");
        } else if (key == "size") {
            if (!(ls >> out[cur].size) || out[cur].size <= 0.0f) return fail("size takes a number > 0");
        } else if (key == "giant") {
            if (!(ls >> out[cur].giant) || out[cur].giant <= 0.0f) return fail("giant takes a number > 0");
        } else if (key == "texture") {
            static const char* kTex[(int)BarkTexture::Count] = { "furrows", "birch", "plates", "rings", "smooth" };
            std::string t;
            ls >> t;
            int k = -1;
            for (int i = 0; i < (int)BarkTexture::Count; ++i) if (t == kTex[i]) k = i;
            if (k < 0) return fail("texture is one of furrows birch plates rings smooth");
            out[cur].texture = (BarkTexture)k;
        } else {
            return fail("unknown key '" + key + "'");
        }
        if (ls >> extra) return fail("extra '" + extra + "' after " + key);
    }
    return true;
}
const WoodSpeciesDef& WoodSpeciesInfo(WoodSpecies s) {
    static const std::vector<WoodSpeciesDef> defs = [] {
        std::vector<WoodSpeciesDef> d(kWoodSpecies);
        WoodSpeciesDefaults(d.data());
        std::ifstream f("resources/data/trees.txt", std::ios::binary);
        if (!f) { fprintf(stderr, "trees.txt: missing; default species colours\n"); return d; }
        std::stringstream ss;
        ss << f.rdbuf();
        std::vector<WoodSpeciesDef> parsed = d;
        std::string err;
        if (WoodSpecies_Parse(ss.str(), parsed.data(), &err)) return parsed;
        fprintf(stderr, "%s; default species colours\n", err.c_str());
        return d;
    }();
    return defs[std::clamp((int)s, 0, kWoodSpecies - 1)];
}

namespace {

// ---------------------------------------------------------------------------------------------
// Variant geometry: connected rectangular prisms
// ---------------------------------------------------------------------------------------------

struct VariantMesh {
    std::vector<float> pos, nrm;
    std::vector<unsigned char> col;   // r: 255 leaf / 0 bark, g: shade variation
    float trunkRadius = 0.0f, trunkHeight = 0.0f;
    unsigned int vboPos = 0, vboNrm = 0, vboCol = 0;
    int vertexCount = 0;
    float boundRadius = 0.0f;         // max vertex distance from the base (m at scale 1): the GPU view cull (#292)
    float windReach = 0.0f;           // (#5144) as boundRadius, but over every shape and wind lean trees.vs can give it
};
VariantMesh gVariants[kTreeLods][kTreeMeshes]; // [0] near, [1] middle, [2] far (a few prisms)
unsigned char gStoneFlag = 0; // set while building the loose-stone mesh: its vertices draw grey (colour b)
std::once_flag gVariantsOnce;

void Emit(VariantMesh& m, Vector3 p, Vector3 n, bool leaf, unsigned char shade) {
    m.pos.insert(m.pos.end(), { p.x, p.y, p.z });
    m.nrm.insert(m.nrm.end(), { n.x, n.y, n.z });
    m.col.insert(m.col.end(), { (unsigned char)(leaf ? 255 : 0), shade, gStoneFlag, 255 });
}

void Quad(VariantMesh& m, Vector3 a, Vector3 b, Vector3 c, Vector3 d, Vector3 centre, bool leaf, unsigned char shade) {
    Vector3 n = Vector3Normalize(Vector3CrossProduct(Vector3Subtract(b, a), Vector3Subtract(d, a)));
    const Vector3 mid = Vector3Scale(Vector3Add(Vector3Add(a, b), Vector3Add(c, d)), 0.25f);
    if (Vector3DotProduct(n, Vector3Subtract(mid, centre)) < 0.0f) { n = Vector3Negate(n); std::swap(b, d); } // outward, CCW
    Emit(m, a, n, leaf, shade); Emit(m, b, n, leaf, shade); Emit(m, c, n, leaf, shade);
    Emit(m, a, n, leaf, shade); Emit(m, c, n, leaf, shade); Emit(m, d, n, leaf, shade);
}

// A prism from a to b with a square cross-section w0 wide at a, w1 at b, turned by `twist`; flat < 1 squashes the
// section along its second axis (vertical for a near-horizontal a-b: fronds and flat crowns).
void Prism(VariantMesh& m, Vector3 a, Vector3 b, float w0, float w1, float twist, bool leaf, unsigned char shade, float flat = 1.0f) {
    const Vector3 d = Vector3Normalize(Vector3Subtract(b, a));
    const Vector3 ref = fabsf(d.y) < 0.95f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
    Vector3 s = Vector3Normalize(Vector3CrossProduct(d, ref));
    Vector3 t = Vector3CrossProduct(d, s);
    const float c = cosf(twist), sn = sinf(twist);
    const Vector3 s2 = Vector3Add(Vector3Scale(s, c), Vector3Scale(t, sn));
    const Vector3 t2 = Vector3Subtract(Vector3Scale(t, c), Vector3Scale(s, sn));
    s = s2; t = t2;
    const float sx[4] = { 1, -1, -1, 1 }, ty[4] = { 1, 1, -1, -1 };
    Vector3 A[4], B[4];
    for (int k = 0; k < 4; ++k) {
        A[k] = Vector3Add(a, Vector3Add(Vector3Scale(s, sx[k] * w0 * 0.5f), Vector3Scale(t, ty[k] * w0 * 0.5f * flat)));
        B[k] = Vector3Add(b, Vector3Add(Vector3Scale(s, sx[k] * w1 * 0.5f), Vector3Scale(t, ty[k] * w1 * 0.5f * flat)));
    }
    const Vector3 centre = Vector3Scale(Vector3Add(a, b), 0.5f);
    for (int k = 0; k < 4; ++k) Quad(m, A[k], A[(k + 1) % 4], B[(k + 1) % 4], B[k], centre, leaf, shade);
    Quad(m, B[0], B[1], B[2], B[3], centre, leaf, shade); // top
    Quad(m, A[0], A[1], A[2], A[3], centre, leaf, shade); // bottom
}

// (#933 layer 2) Ambient occlusion baked into the vertex colour's alpha (255 = open; trees.fs scales the ambient term
// only). Leaves darken toward the crown's middle (the inner canopy sees little sky) and on their undersides; bark toward
// its foot (the ground's contact) and where it stands under the crown; loose stones at the ground. Analytic, from the
// variant's own geometry: no rays. RAYLIBGAME_FOLIAGE_AO=0: off (all 255).
void BakeFoliageAo(VariantMesh& m, bool stone) {
    static const bool on = !(getenv("RAYLIBGAME_FOLIAGE_AO") && getenv("RAYLIBGAME_FOLIAGE_AO")[0] == '0');
    const size_t nv = m.pos.size() / 3;
    if (!on || nv == 0) return;
    // The crown: the leaf vertices' middle and their reach from it (horizontal and vertical apart: crowns are wide).
    Vector3 c{}; int nl = 0; float top = 0.0f;
    for (size_t i = 0; i < nv; ++i) {
        top = std::max(top, m.pos[3 * i + 1]);
        if (m.col[4 * i] > 127) { c = Vector3Add(c, { m.pos[3 * i], m.pos[3 * i + 1], m.pos[3 * i + 2] }); ++nl; }
    }
    float rh = 0.0f, rv = 0.0f, lowLeaf = 1e9f;
    if (nl > 0) {
        c = Vector3Scale(c, 1.0f / nl);
        for (size_t i = 0; i < nv; ++i) if (m.col[4 * i] > 127) {
            const float dx = m.pos[3 * i] - c.x, dz = m.pos[3 * i + 2] - c.z;
            rh = std::max(rh, sqrtf(dx * dx + dz * dz)); rv = std::max(rv, fabsf(m.pos[3 * i + 1] - c.y));
            lowLeaf = std::min(lowLeaf, m.pos[3 * i + 1]);
        }
    }
    auto ss = [](float a, float b, float x) { const float t = std::clamp((x - a) / (b - a), 0.0f, 1.0f); return t * t * (3.0f - 2.0f * t); };
    for (size_t i = 0; i < nv; ++i) {
        // Near cards store u in alpha and v in g (b=128); baking alpha would destroy u, so leave them alone.
        if (m.col[4 * i] > 127 && m.col[4 * i + 2] == 128) continue;
        const Vector3 p = { m.pos[3 * i], m.pos[3 * i + 1], m.pos[3 * i + 2] };
        const float ny = m.nrm[3 * i + 1];
        float ao = 1.0f;
        if (stone) {
            ao = 0.6f + 0.4f * ss(0.0f, 0.25f, p.y);                                   // the stone's foot against the ground
        } else if (m.col[4 * i] > 127 && nl > 0) {
            const float dx = (p.x - c.x) / std::max(rh, 0.1f), dz = (p.z - c.z) / std::max(rh, 0.1f), dy = (p.y - c.y) / std::max(rv, 0.1f);
            const float d = sqrtf(dx * dx + dy * dy + dz * dz);                          // 0 in the crown's middle, ~1 at its edge
            ao = 0.5f + 0.5f * ss(0.15f, 0.95f, d);
            // A crown's lower half sees less sky than its top (the canopy above it): blocky crowns show only their outer
            // faces (all near the edge, d ~ 1), so this is the part of the AO that reads.
            const float h = std::clamp((p.y - (c.y - rv)) / std::max(2.0f * rv, 0.1f), 0.0f, 1.0f); // 0 bottom .. 1 top
            ao = std::min(ao, 0.6f + 0.4f * ss(0.05f, 0.85f, h));
            if (ny < -0.5f) ao *= 0.78f;                                                 // leaf undersides face the dark ground
        } else {
            ao = 0.55f + 0.45f * ss(-0.2f, 0.9f, p.y);                                   // the trunk's foot
            if (nl > 0 && p.y > lowLeaf - 0.5f) {                                        // bark up in the crown
                const float dx = p.x - c.x, dz = p.z - c.z;
                if (dx * dx + dz * dz < rh * rh) ao *= 0.72f;
            }
        }
        static const float strength = getenv("RAYLIBGAME_FOLIAGE_AO_STRENGTH") ? (float)atof(getenv("RAYLIBGAME_FOLIAGE_AO_STRENGTH")) : 2.0f; // (#933) 2 = the default (user, 2026-11-19); 1 = the first tuning
        ao = std::clamp(1.0f - strength * (1.0f - ao), 0.0f, 1.0f);
        m.col[4 * i + 3] = (unsigned char)std::clamp((int)lroundf(ao * 255.0f), 0, 255);
    }
}

float U(std::mt19937& r) { return std::uniform_real_distribution<float>(0.0f, 1.0f)(r); }
unsigned char Shade(std::mt19937& r) { return (unsigned char)(90 + (int)(U(r) * 140.0f)); }

// Shape knobs per species and size class (#274): height, crown size, trunk thickness, branch count and reach; old
// giants add buttress roots and a second, lower ring of branches.
struct BroadleafShape { float h = 1.0f, crown = 1.0f, trunk = 1.0f; int branches = 0; float reach = 1.0f; bool giant = false; };
struct ConiferShape { float h = 1.0f, width = 1.0f; int layers = 0; float trunk = 1.0f; bool giant = false; float k = 1.0f; }; // k: the class scale (slabs, tip)

// Buttress roots: flared fins from the trunk's foot out along the ground (old-growth giants).
void Buttress(VariantMesh& m, std::mt19937& r, float trunkW, float h) {
    const int n = 4 + (int)(U(r) * 2.0f);
    const float yaw0 = U(r) * 2.0f * PI;
    for (int k = 0; k < n; ++k) {
        const float yaw = yaw0 + k * 2.0f * PI / n + (U(r) - 0.5f) * 0.5f;
        const float out = trunkW * (1.3f + 0.6f * U(r));
        const Vector3 foot = { cosf(yaw) * out, -0.3f, sinf(yaw) * out };
        Prism(m, foot, { cosf(yaw) * trunkW * 0.2f, h * (0.6f + 0.3f * U(r)), sinf(yaw) * trunkW * 0.2f }, trunkW * 0.45f, trunkW * 0.2f, yaw, false, Shade(r));
    }
}

void Broadleaf(VariantMesh& m, unsigned int seed, BroadleafShape sh = {}) {
    std::mt19937 r(seed);
    const float H = (4.2f + 1.6f * U(r)) * sh.h;
    const Vector3 lean = { (U(r) - 0.5f) * 0.6f, 0.0f, (U(r) - 0.5f) * 0.6f };
    auto trunkAt = [&](float y) { const float f = y / H; return Vector3{ lean.x * f * f, y, lean.z * f * f }; };
    // Trunk: three stacked tapering segments, slightly bent.
    const float ys[4] = { -0.4f, H * 0.35f, H * 0.7f, H };
    const float ws[4] = { 0.62f * sh.trunk, 0.45f * sh.trunk, 0.34f * sh.trunk, 0.24f * sh.trunk };
    for (int s = 0; s < 3; ++s) Prism(m, trunkAt(ys[s]), trunkAt(ys[s + 1]), ws[s], ws[s + 1], 0.2f * s, false, Shade(r));
    if (sh.giant) Buttress(m, r, ws[0], H * 0.12f);
    // Branches up and out, each ending in a leaf block; giants add a lower ring, spreading wider.
    for (int tier = 0; tier < (sh.giant ? 2 : 1); ++tier) {
        const int nb = std::max(2, 3 + (int)(U(r) * 3.0f) + sh.branches - tier * 2);
        const float yaw0 = U(r) * 2.0f * PI;
        for (int k = 0; k < nb; ++k) {
            const float y = tier == 0 ? H * (0.5f + 0.4f * U(r)) : H * (0.3f + 0.15f * U(r));
            const float yaw = yaw0 + k * 2.0f * PI / nb + (U(r) - 0.5f) * 0.6f;
            const float el = (tier == 0 ? 35.0f + 25.0f * U(r) : 15.0f + 15.0f * U(r)) * DEG2RAD;
            const float len = (1.5f + 1.3f * U(r)) * sh.reach * (tier ? 1.2f : 1.0f);
            const Vector3 s = trunkAt(y);
            const Vector3 dir = { cosf(el) * cosf(yaw), sinf(el), cosf(el) * sinf(yaw) };
            const Vector3 e = Vector3Add(s, Vector3Scale(dir, len));
            Prism(m, s, e, 0.2f * std::sqrt(sh.trunk), 0.12f * std::sqrt(sh.trunk), U(r), false, Shade(r));
            const float c = (1.7f + 1.1f * U(r)) * sh.crown * (tier ? 0.8f : 1.0f);
            Prism(m, Vector3Subtract(e, { 0, c * 0.4f, 0 }), Vector3Add(e, { 0, c * 0.6f, 0 }), c, c * 0.85f, U(r) * 1.5f, true, Shade(r));
        }
    }
    // Crown.
    const float c = (2.5f + 0.9f * U(r)) * sh.crown;
    const Vector3 top = trunkAt(H);
    Prism(m, Vector3Subtract(top, { 0, 0.9f, 0 }), Vector3Add(top, { 0, c - 0.6f, 0 }), c, c * 0.8f, U(r) * 1.5f, true, Shade(r));
    m.trunkRadius = 0.3f * sh.trunk;
    m.trunkHeight = H;
}

void Conifer(VariantMesh& m, unsigned int seed, ConiferShape sh = {}) {
    std::mt19937 r(seed);
    const float H = (8.5f + 2.0f * U(r)) * sh.h;
    Prism(m, { 0, -0.4f, 0 }, { 0, H, 0 }, 0.5f * sh.trunk, 0.12f * sh.trunk, 0.0f, false, Shade(r));
    if (sh.giant) Buttress(m, r, 0.5f * sh.trunk, H * 0.08f);
    // Stacked leaf slabs, wide at the bottom, turned alternately; old giants keep a bare lower trunk.
    const int n = std::max(3, 6 + (int)(U(r) * 2.0f) + sh.layers);
    const float y0 = sh.giant ? H * 0.28f : std::min(1.6f, H * 0.2f);
    const float slab = 1.5f * sh.k;
    for (int k = 0; k < n; ++k) {
        const float f = (float)k / (n - 1);
        const float y = y0 + f * (H - y0 - 0.6f);
        const float w = (3.8f * (1.0f - f) + 0.8f) * sh.width;
        Prism(m, { 0, y, 0 }, { 0, y + slab, 0 }, w, w * 0.5f, k * 0.785f + U(r) * 0.3f, true, Shade(r));
    }
    Prism(m, { 0, H - 0.2f, 0 }, { 0, H + 0.9f * sh.k, 0 }, 0.7f * sh.k, 0.15f, 0.4f, true, Shade(r));
    m.trunkRadius = 0.25f * sh.trunk;
    m.trunkHeight = H;
}

} // namespace
bool TreeFormsOn() { static const bool on = !(getenv("RAYLIBGAME_TREE_FORMS") && !EnvFlag("RAYLIBGAME_TREE_FORMS")); return on; }
bool TreeProtoOn() { static const bool on = EnvFlag("RAYLIBGAME_TREE_PROTO"); return on; }
unsigned int TreeProtoSeed(int v, int form, bool conifer) { return (conifer ? 2000u : 1000u) + v * 7919u + (unsigned)form * 104729u; }
void FromProto(VariantMesh& out, const TreeProtoMesh& p) { out.pos = p.pos; out.nrm = p.nrm; out.col = p.col; out.trunkRadius = p.trunkRadius; out.trunkHeight = p.trunkHeight; out.vboPos = out.vboNrm = out.vboCol = 0; out.vertexCount = (int)(p.pos.size() / 3); }
// (#4838) A mesh's top above the base and horizontal reach from the axis, at scale 1.
struct TreeExtent { float top = 0.0f, reach = 0.0f; };
TreeExtent MeshExtent(const VariantMesh& m) {
    TreeExtent e;
    for (size_t i = 0; i + 2 < m.pos.size(); i += 3) {
        e.top = std::max(e.top, m.pos[i + 1]);
        e.reach = std::max(e.reach, std::hypot(m.pos[i], m.pos[i + 2]));
    }
    return e;
}
TreeExtent gProtoToday[kTreeMeshes]; // the extents of the meshes the prototype replaced (switch on; for the tests)
// (#4838) Far prototype: a trunk and a closed crown (no leaf cards, so every leaf vertex carries b == 0 and a flat
// shade in g), sized by the fit. Deterministic in seed; the crown's widest ring reaches the fit's reach and its top
// the fit's height, so the far silhouette matches the near and middle meshes.
void ProtoFar(TreeProtoMesh& m, unsigned int seed, bool conifer, const TreeProtoFit& fit) {
    m.pos.clear(); m.nrm.clear(); m.col.clear();
    m.trunkRadius = 0.0f; m.trunkHeight = 0.0f;
    std::mt19937 r(seed);
    const float H = fit.height > 0.0f ? fit.height : (conifer ? 9.0f : 5.0f);
    const float reach = fit.reach > 0.0f ? fit.reach : (conifer ? 4.0f : 3.5f);
    const float trunkW = fit.trunkRadius > 0.0f ? fit.trunkRadius * 2.0f : 0.6f;
    const unsigned char shade = (unsigned char)(100.0f + 55.0f * std::uniform_real_distribution<float>(0.0f, 1.0f)(r));
    auto emit = [&](float x, float y, float z, float nx, float ny, float nz, bool leaf) {
        m.pos.insert(m.pos.end(), { x, y, z });
        m.nrm.insert(m.nrm.end(), { nx, ny, nz });
        m.col.insert(m.col.end(), { (unsigned char)(leaf ? 255 : 0), shade, (unsigned char)0, (unsigned char)255 });
    };
    auto quad = [&](Vector3 a, Vector3 b, Vector3 c, Vector3 d, Vector3 centre, bool leaf) {
        Vector3 n = Vector3Normalize(Vector3CrossProduct(Vector3Subtract(b, a), Vector3Subtract(d, a)));
        const Vector3 mid = Vector3Scale(Vector3Add(Vector3Add(a, b), Vector3Add(c, d)), 0.25f);
        if (Vector3DotProduct(n, Vector3Subtract(mid, centre)) < 0.0f) { n = Vector3Negate(n); std::swap(b, d); }
        emit(a.x, a.y, a.z, n.x, n.y, n.z, leaf); emit(b.x, b.y, b.z, n.x, n.y, n.z, leaf); emit(c.x, c.y, c.z, n.x, n.y, n.z, leaf);
        emit(a.x, a.y, a.z, n.x, n.y, n.z, leaf); emit(c.x, c.y, c.z, n.x, n.y, n.z, leaf); emit(d.x, d.y, d.z, n.x, n.y, n.z, leaf);
    };
    // Trunk: a square prism from below the base to the crown's foot.
    const float crownFoot = conifer ? 0.30f * H : 0.45f * H;
    const float hw = trunkW * 0.5f;
    const Vector3 A[4] = { { -hw, -0.4f, -hw }, { hw, -0.4f, -hw }, { hw, -0.4f, hw }, { -hw, -0.4f, hw } };
    const Vector3 B[4] = { { -hw * 0.5f, crownFoot, -hw * 0.5f }, { hw * 0.5f, crownFoot, -hw * 0.5f }, { hw * 0.5f, crownFoot, hw * 0.5f }, { -hw * 0.5f, crownFoot, hw * 0.5f } };
    const Vector3 centre = { 0.0f, crownFoot * 0.5f, 0.0f };
    for (int k = 0; k < 4; ++k) quad(A[k], A[(k + 1) % 4], B[(k + 1) % 4], B[k], centre, false);
    quad(B[0], B[1], B[2], B[3], centre, false);
    quad(A[0], A[1], A[2], A[3], centre, false);
    // Closed crown: lathe rings from the foot to the top; conifers taper to a point, broadleaves bulge then round off.
    static const float kCone[4][2] = { { 0.0f, 1.0f }, { 0.5f, 0.55f }, { 0.75f, 0.30f }, { 1.0f, 0.03f } };
    static const float kRound[4][2] = { { 0.0f, 0.55f }, { 0.4f, 1.0f }, { 0.75f, 0.75f }, { 1.0f, 0.35f } };
    const float (*prof)[2] = conifer ? kCone : kRound;
    constexpr int S = 8;
    auto at = [&](int k, int s) {
        const float a = 6.2831853f * s / S;
        const float rr = reach * prof[k][1];
        return Vector3{ std::cos(a) * rr, crownFoot + (H - crownFoot) * prof[k][0], std::sin(a) * rr };
    };
    const Vector3 crownCentre = { 0.0f, (crownFoot + H) * 0.5f, 0.0f };
    for (int k = 0; k + 1 < 4; ++k)
        for (int s = 0; s < S; ++s) quad(at(k, s), at(k, s + 1), at(k + 1, s + 1), at(k + 1, s), crownCentre, true);
    for (int end : { 0, 3 }) { // caps: the top ring of a conifer is a point, so it needs no cap
        if (prof[end][1] < 0.02f) continue;
        const Vector3 hub = { 0.0f, crownFoot + (H - crownFoot) * prof[end][0], 0.0f };
        for (int s = 0; s < S; ++s) {
            const Vector3 a = at(end, s), b = at(end, s + 1);
            Vector3 n = Vector3Normalize(Vector3CrossProduct(Vector3Subtract(b, hub), Vector3Subtract(a, hub)));
            if (Vector3DotProduct(n, Vector3Subtract(Vector3Scale(Vector3Add(hub, Vector3Add(a, b)), 1.0f / 3.0f), crownCentre)) < 0.0f) n = Vector3Negate(n);
            emit(hub.x, hub.y, hub.z, n.x, n.y, n.z, true); emit(a.x, a.y, a.z, n.x, n.y, n.z, true); emit(b.x, b.y, b.z, n.x, n.y, n.z, true);
        }
    }
    m.trunkHeight = H;
    m.trunkRadius = trunkW * 0.5f;
}
// (#4838) The prototype's near, middle and far meshes of one variant and form, scaled to today's height, reach and trunk
// radius, so what is drawn matches the plant record, picking and chopping. The trunk record stays today's. `today` may be
// `nearOut`.
void TreeProtoMeshes(const VariantMesh& today, int v, int form, VariantMesh& nearOut, VariantMesh& midOut, VariantMesh& farOut) {
    const bool conifer = WoodSpeciesInfo(SpeciesOfVariant(v)).conifer;
    const unsigned int seed = TreeProtoSeed(v, form, conifer);
    const TreeExtent e = MeshExtent(today);
    const float trunkRadius = today.trunkRadius, trunkHeight = today.trunkHeight;
    const TreeProtoFit fit{ e.top, e.reach, trunkRadius };
    TreeProtoMesh pm;
    ProtoNear(pm, seed, conifer, fit); FromProto(nearOut, pm);
    nearOut.trunkRadius = trunkRadius; nearOut.trunkHeight = trunkHeight; // plant records read lod 0
    ProtoMid(pm, seed, conifer, fit); FromProto(midOut, pm);
    for (size_t i = 0; i + 2 < midOut.col.size(); i += 4) if (midOut.col[i] > 127) midOut.col[i + 2] = 0; // closed crown: no card encoding in the baked colour
    ProtoFar(pm, seed, conifer, fit); FromProto(farOut, pm);
}
namespace {
// ---- #1995: shapes by species and by age, three seeded forms each (RAYLIBGAME_TREE_FORMS=0: the shapes above) ----
// Every species has its own structure (oak spreading and heavy, birch a slender column, maple round and full; pine tall
// with a bare trunk and a few flat whorls, spruce a dense narrow cone) and each size class its own form, not only its
// size: 0 sapling (a stem and a tuft), 1 young (few short branches, a narrow crown), 2 mature (the full form, forked
// branches), 3 old (thick, buttressed, wide and broken crowns with dead limbs). Numbers are GUESSes for playtests.
struct BroadSpecies { float h, crown, trunk, reach, elevLo, elevHi, yLo, yHi; int branches; float blockW, blockH; };
const BroadSpecies kBroadV2[3] = {
    { 1.00f, 1.25f, 1.30f, 1.30f, 15.0f, 38.0f, 0.42f, 0.78f, 2, 1.30f, 0.65f }, // oak: low, wide, flat-topped blocks
    { 1.40f, 0.62f, 0.65f, 0.95f, 45.0f, 65.0f, 0.5f, 0.92f, 1, 0.95f, 0.85f },  // birch: steep twigs up a long bare white stem
    { 1.05f, 1.05f, 1.00f, 0.90f, 32.0f, 55.0f, 0.55f, 0.85f, 1, 1.00f, 0.95f }, // maple: a round cluster
};
void BroadleafV2(VariantMesh& m, unsigned int seed, int sp, int cls) {
    std::mt19937 r(seed);
    const BroadSpecies& p = kBroadV2[sp];
    static const float kH[4] = { 0.4f, 0.8f, 1.15f, 1.6f }, kT[4] = { 0.35f, 0.75f, 1.25f, 2.1f }, kC[4] = { 0.5f, 0.8f, 1.1f, 1.4f };
    const float H = (4.2f + 1.6f * U(r)) * p.h * kH[cls];
    const float trunk = p.trunk * kT[cls];
    const Vector3 lean = { (U(r) - 0.5f) * 0.7f, 0.0f, (U(r) - 0.5f) * 0.7f };
    auto trunkAt = [&](float y) { const float f = y / H; return Vector3{ lean.x * f * f, y, lean.z * f * f }; };
    auto leafBlock = [&](Vector3 at, float c) {
        const float w = c * p.blockW, h = c * p.blockH;
        Prism(m, Vector3Subtract(at, { 0, h * 0.4f, 0 }), Vector3Add(at, { 0, h * 0.6f, 0 }), w, w * 0.85f, U(r) * 1.5f, true, Shade(r));
    };
    m.trunkRadius = 0.3f * trunk;
    m.trunkHeight = H;
    if (cls == 0) { // sapling: one thin stem and a tuft (birch: two)
        Prism(m, { 0, -0.4f, 0 }, trunkAt(H), 0.3f * trunk + 0.06f, 0.06f, 0.0f, false, Shade(r));
        const float c = (1.6f + 0.5f * U(r)) * p.crown * kC[0];
        if (sp == 1) { leafBlock(trunkAt(H * 0.62f), c * 0.8f); leafBlock(trunkAt(H * 0.95f), c * 0.7f); }
        else leafBlock(trunkAt(H * 0.92f), c);
        return;
    }
    const float ys[4] = { -0.4f, H * 0.35f, H * 0.7f, H };
    const float ws[4] = { 0.62f * trunk, 0.45f * trunk, 0.34f * trunk, 0.24f * trunk };
    for (int s = 0; s < 3; ++s) Prism(m, trunkAt(ys[s]), trunkAt(ys[s + 1]), ws[s], ws[s + 1], 0.2f * s, false, Shade(r));
    if (cls == 3) Buttress(m, r, ws[0], H * 0.12f);
    const int nb = std::max(2, 1 + p.branches + cls + (int)(U(r) * 2.0f));
    const float yaw0 = U(r) * 2.0f * PI;
    int dead = cls == 3 ? 1 + (int)(U(r) * 2.0f) : 0; // old trees carry a dead limb or two
    for (int k = 0; k < nb; ++k) {
        const float y = H * (p.yLo + (p.yHi - p.yLo) * (nb > 1 ? (float)k / (nb - 1) : 0.5f) * (0.85f + 0.15f * U(r)));
        const float yaw = yaw0 + k * 2.39996f + (U(r) - 0.5f) * 0.5f; // golden-angle spiral: no two branches line up
        const float el = (p.elevLo + (p.elevHi - p.elevLo) * U(r)) * DEG2RAD;
        const float len = (1.3f + 1.0f * U(r)) * p.reach * (0.6f + 0.25f * cls);
        const Vector3 s = trunkAt(y);
        const Vector3 dir = { cosf(el) * cosf(yaw), sinf(el), cosf(el) * sinf(yaw) };
        const Vector3 e = Vector3Add(s, Vector3Scale(dir, len));
        const float bw = 0.2f * std::sqrt(trunk);
        if (dead > 0 && k < nb - 1 && U(r) < 0.6f) { // bare, thinner, drooping at the tip
            --dead;
            const Vector3 tip = Vector3Add(e, { dir.x * len * 0.3f, -0.4f * len * 0.3f, dir.z * len * 0.3f });
            Prism(m, s, e, bw * 0.8f, bw * 0.5f, U(r), false, Shade(r));
            Prism(m, e, tip, bw * 0.5f, bw * 0.3f, U(r), false, Shade(r));
            continue;
        }
        Prism(m, s, e, bw, bw * 0.6f, U(r), false, Shade(r));
        const float c = (1.4f + 0.9f * U(r)) * p.crown * kC[cls];
        leafBlock(e, c);
        if (cls >= 2 && U(r) < 0.65f) { // a fork: a second, smaller block off the branch's end (two-level structure)
            const float yaw2 = yaw + (U(r) < 0.5f ? -0.9f : 0.9f);
            const Vector3 d2 = { cosf(el * 0.7f) * cosf(yaw2), sinf(el * 0.7f), cosf(el * 0.7f) * sinf(yaw2) };
            const Vector3 e2 = Vector3Add(Vector3Lerp(s, e, 0.6f), Vector3Scale(d2, len * 0.6f));
            Prism(m, Vector3Lerp(s, e, 0.6f), e2, bw * 0.6f, bw * 0.4f, U(r), false, Shade(r));
            leafBlock(e2, c * 0.7f);
        }
    }
    // The crown at the top: oak broad and flat, birch narrow, maple a cluster of three; old crowns are sometimes broken.
    if (cls == 3 && U(r) < 0.35f) return;
    const Vector3 top = trunkAt(H);
    const float c = (2.3f + 0.8f * U(r)) * p.crown * kC[cls];
    if (sp == 2) {
        for (int k = 0; k < 3; ++k) {
            const float a = yaw0 + k * 2.0944f;
            leafBlock(Vector3Add(top, { cosf(a) * c * 0.35f, c * 0.1f * (k - 1), sinf(a) * c * 0.35f }), c * 0.75f);
        }
    } else {
        leafBlock(Vector3Add(top, { 0, c * 0.2f, 0 }), c);
    }
}

struct ConeSpecies { float h, width, trunk, bare; int layers; float droop, offset; };
const ConeSpecies kConeV2[2] = {
    { 1.25f, 0.85f, 0.95f, 0.45f, 4, 0.0f, 0.35f }, // pine: a bare trunk, a few flat, uneven whorls high up
    { 0.95f, 0.95f, 1.00f, 0.08f, 8, 0.3f, 0.06f }, // spruce: dense, narrow, down to the ground
};
void ConiferV2(VariantMesh& m, unsigned int seed, int sp, int cls) {
    std::mt19937 r(seed);
    const ConeSpecies& p = kConeV2[sp];
    static const float kH[4] = { 0.35f, 0.75f, 1.3f, 1.8f }, kW[4] = { 0.45f, 0.8f, 1.15f, 1.35f }, kT[4] = { 0.45f, 0.8f, 1.4f, 2.1f }, kK[4] = { 0.55f, 0.85f, 1.15f, 1.4f };
    static const int kL[4] = { -1, 0, 1, 2 };
    const float H = (8.5f + 2.0f * U(r)) * p.h * kH[cls];
    const float tw = 0.5f * p.trunk * kT[cls];
    Prism(m, { 0, -0.4f, 0 }, { 0, H, 0 }, tw, std::max(0.06f, 0.12f * kT[cls]), 0.0f, false, Shade(r));
    if (cls == 3) Buttress(m, r, tw, H * 0.08f);
    m.trunkRadius = 0.5f * tw;
    m.trunkHeight = H;
    const int n = std::max(3, p.layers + kL[cls] + (int)(U(r) * 2.0f));
    const float bare = cls == 0 ? 0.15f : p.bare + (cls == 3 ? 0.12f : 0.0f);
    const float y0 = H * bare;
    const float slab = 1.5f * kK[cls] * (sp == 0 ? 0.7f : 1.0f);
    int gaps = cls == 3 && sp == 1 ? 1 : 0;
    for (int k = 0; k < n; ++k) {
        const float f = (float)k / (n - 1);
        const float y = y0 + f * (H - y0 - 0.6f);
        float w = (3.8f * (1.0f - f) + 0.8f) * p.width * kW[cls];
        if (sp == 0) w = (2.2f + 1.6f * U(r)) * kW[cls] * (1.0f - 0.5f * f); // pine whorls: about even, irregular
        if (gaps > 0 && k > 0 && k < n - 2 && U(r) < 0.3f) { --gaps; continue; } // a gap where a whorl broke off
        // Off-centre whorls (pine): each on a short branch, so the crown is ragged rather than a stack.
        const float a = U(r) * 2.0f * PI, off = p.offset * w * U(r);
        const Vector3 c = { cosf(a) * off, y, sinf(a) * off };
        if (off > 0.3f) Prism(m, { 0, y - 0.2f, 0 }, c, tw * 0.35f, tw * 0.25f, a, false, Shade(r));
        Prism(m, Vector3Subtract(c, { 0, slab * p.droop, 0 }), Vector3Add(c, { 0, slab, 0 }), w, w * 0.5f, k * 0.785f + U(r) * 0.3f, true, Shade(r));
    }
    if (!(cls == 3 && sp == 0)) // old pines end flat; the rest in a spire
        Prism(m, { 0, H - 0.2f, 0 }, { 0, H + 0.9f * kK[cls], 0 }, 0.7f * kK[cls], 0.15f, 0.4f, true, Shade(r));
}

// ---- #1995 phase 2: species with their own structure (all values GUESS for the playtest) ----
// Each takes the size class (0 sapling .. 3 old) and grows its trunk taller with it (the FormsAndSizeClasses test).
const float kAgeH[4] = { 0.4f, 0.8f, 1.15f, 1.6f }, kAgeT[4] = { 0.35f, 0.75f, 1.25f, 2.1f }, kAgeC[4] = { 0.5f, 0.8f, 1.1f, 1.4f };

// A frond or a drooping leaf spray: up and out from `at`, then arching down; flat blades.
void Frond(VariantMesh& m, std::mt19937& r, Vector3 at, float yaw, float len, float rise, float droop, float w) {
    const Vector3 d = { cosf(yaw), 0.0f, sinf(yaw) };
    const Vector3 mid = Vector3Add(at, { d.x * len * 0.55f, rise, d.z * len * 0.55f });
    const Vector3 tip = Vector3Add(mid, { d.x * len * 0.45f, -droop, d.z * len * 0.45f });
    Prism(m, at, mid, w * 0.6f, w, 0.0f, true, Shade(r), 0.25f);
    Prism(m, mid, tip, w, w * 0.35f, 0.0f, true, Shade(r), 0.25f);
}

// Acacia: a short trunk forking into two or three leaning limbs, a flat, wide umbrella of thin slabs on top.
void AcaciaV2(VariantMesh& m, unsigned int seed, int cls) {
    std::mt19937 r(seed);
    const float H = (4.6f + 1.2f * U(r)) * kAgeH[cls], tw = 0.45f * kAgeT[cls], c = kAgeC[cls];
    m.trunkRadius = 0.5f * tw;
    m.trunkHeight = H;
    const float fork = H * (cls == 0 ? 0.7f : 0.38f + 0.1f * U(r));
    Prism(m, { 0, -0.4f, 0 }, { 0, fork, 0 }, tw, tw * 0.8f, 0.0f, false, Shade(r));
    const int limbs = cls == 0 ? 1 : 2 + (int)(U(r) * (cls >= 2 ? 2.0f : 1.0f));
    const float yaw0 = U(r) * 2.0f * PI;
    for (int k = 0; k < limbs; ++k) {
        const float yaw = yaw0 + k * 2.0f * PI / limbs + (U(r) - 0.5f) * 0.6f;
        const float out = (limbs == 1 ? 0.3f : 1.2f + 1.0f * U(r)) * c * 1.6f;
        const Vector3 top = { cosf(yaw) * out, H * (0.9f + 0.1f * U(r)), sinf(yaw) * out };
        Prism(m, { 0, fork, 0 }, top, tw * 0.7f, tw * 0.4f, U(r), false, Shade(r));
        // Two or three overlapping thin slabs per limb: the flat top.
        const int slabs = 2 + (int)(U(r) * 2.0f);
        for (int s = 0; s < slabs; ++s) {
            const float a = U(r) * 2.0f * PI, o = (0.4f + 0.8f * U(r)) * c;
            const float w = (2.6f + 1.4f * U(r)) * c * 1.4f, y = top.y + 0.2f + 0.25f * U(r);
            const Vector3 at = { top.x + cosf(a) * o, y, top.z + sinf(a) * o };
            Prism(m, at, Vector3Add(at, { 0, 0.45f * std::max(c, 0.6f), 0 }), w, w * 0.9f, U(r) * 1.5f, true, Shade(r));
        }
    }
}

// Kapok: an emergent - a tall straight bare trunk with buttresses, long level limbs only near the top, a broad crown.
void KapokV2(VariantMesh& m, unsigned int seed, int cls) {
    std::mt19937 r(seed);
    const float H = (9.0f + 2.0f * U(r)) * kAgeH[cls], tw = 0.75f * kAgeT[cls], c = kAgeC[cls];
    m.trunkRadius = 0.45f * tw;
    m.trunkHeight = H;
    Prism(m, { 0, -0.4f, 0 }, { 0, H * 0.6f, 0 }, tw, tw * 0.75f, 0.0f, false, Shade(r));
    Prism(m, { 0, H * 0.6f, 0 }, { 0, H, 0 }, tw * 0.75f, tw * 0.45f, 0.3f, false, Shade(r));
    if (cls >= 2) Buttress(m, r, tw * 1.2f, H * (cls == 3 ? 0.16f : 0.1f));
    const int nb = cls == 0 ? 2 : 3 + cls + (int)(U(r) * 2.0f);
    const float yaw0 = U(r) * 2.0f * PI;
    for (int k = 0; k < nb; ++k) {
        const float y = H * (0.8f + 0.18f * U(r)), yaw = yaw0 + k * 2.39996f;
        const float len = (2.0f + 1.5f * U(r)) * c * 1.5f;
        const Vector3 s = { 0, y, 0 }, e = { cosf(yaw) * len, y + len * 0.25f, sinf(yaw) * len };
        Prism(m, s, e, tw * 0.35f, tw * 0.2f, U(r), false, Shade(r));
        const float w = (2.2f + 1.0f * U(r)) * c * 1.3f;
        Prism(m, Vector3Subtract(e, { 0, w * 0.15f, 0 }), Vector3Add(e, { 0, w * 0.35f, 0 }), w, w * 0.85f, U(r) * 1.5f, true, Shade(r));
    }
    const float w = (2.6f + 0.8f * U(r)) * c * 1.3f;
    Prism(m, { 0, H - 0.4f, 0 }, { 0, H + w * 0.45f, 0 }, w, w * 0.8f, U(r), true, Shade(r));
}

// Mangrove: a short trunk standing on arched stilt roots, a low, dense, wide crown.
void MangroveV2(VariantMesh& m, unsigned int seed, int cls) {
    std::mt19937 r(seed);
    const float H = (4.0f + 1.0f * U(r)) * kAgeH[cls], tw = 0.4f * kAgeT[cls], c = kAgeC[cls];
    const float hub = std::max(0.5f, H * 0.3f);
    m.trunkRadius = 0.5f * tw;
    m.trunkHeight = H;
    const int roots = 4 + cls + (int)(U(r) * 3.0f);
    const float yaw0 = U(r) * 2.0f * PI;
    for (int k = 0; k < roots; ++k) { // out and up from the hub, then down into the mud
        const float yaw = yaw0 + k * 2.0f * PI / roots + (U(r) - 0.5f) * 0.5f;
        const float out = (0.9f + 0.9f * U(r)) * (0.5f + 0.5f * cls);
        const Vector3 h0 = { 0, hub * (0.7f + 0.3f * U(r)), 0 };
        const Vector3 knee = { cosf(yaw) * out * 0.55f, hub * 1.05f, sinf(yaw) * out * 0.55f };
        const Vector3 foot = { cosf(yaw) * out, -0.3f, sinf(yaw) * out };
        Prism(m, h0, knee, tw * 0.35f, tw * 0.3f, yaw, false, Shade(r));
        Prism(m, knee, foot, tw * 0.3f, tw * 0.25f, yaw, false, Shade(r));
    }
    Prism(m, { 0, hub * 0.6f, 0 }, { 0, H, 0 }, tw, tw * 0.6f, 0.0f, false, Shade(r));
    const int blocks = 3 + cls + (int)(U(r) * 2.0f);
    for (int k = 0; k < blocks; ++k) {
        const float a = yaw0 + k * 2.39996f, o = (0.6f + 1.2f * U(r)) * c * 1.4f;
        const float w = (1.8f + 1.0f * U(r)) * c * 1.3f;
        const Vector3 at = { cosf(a) * o, H * (0.8f + 0.2f * U(r)), sinf(a) * o };
        if (o > 0.8f) Prism(m, { 0, H * 0.7f, 0 }, at, tw * 0.4f, tw * 0.25f, a, false, Shade(r));
        Prism(m, Vector3Subtract(at, { 0, w * 0.12f, 0 }), Vector3Add(at, { 0, w * 0.22f, 0 }), w * 1.15f, w, U(r) * 1.5f, true, Shade(r)); // flat, spreading layers (a cube read as a box)
    }
}

// Krummholz: wind-stunted conifer - a low trunk bent hard downwind, foliage flagged to the lee side, a dense skirt mat.
void KrummholzV2(VariantMesh& m, unsigned int seed, int cls) {
    std::mt19937 r(seed);
    static const float kKH[4] = { 0.5f, 0.75f, 1.0f, 1.3f };
    const float H = (2.2f + 0.8f * U(r)) * kKH[cls], tw = 0.3f * kAgeT[cls] + 0.05f;
    const float yaw = U(r) * 2.0f * PI, bend = (0.6f + 0.5f * U(r)) * H;
    const Vector3 lee = { cosf(yaw), 0.0f, sinf(yaw) };
    m.trunkRadius = 0.5f * tw;
    m.trunkHeight = H;
    const Vector3 mid = { lee.x * bend * 0.3f, H * 0.55f, lee.z * bend * 0.3f }, top = { lee.x * bend, H, lee.z * bend };
    Prism(m, { 0, -0.4f, 0 }, mid, tw, tw * 0.7f, 0.0f, false, Shade(r));
    Prism(m, mid, top, tw * 0.7f, tw * 0.35f, 0.0f, false, Shade(r));
    // The skirt: low mats spreading downwind along the ground.
    const int mats = 2 + cls;
    for (int k = 0; k < mats; ++k) {
        const float o = (0.3f + 0.5f * k) * (0.6f + 0.3f * cls), side = (U(r) - 0.5f) * 1.2f;
        const Vector3 at = { lee.x * o - lee.z * side, 0.0f, lee.z * o + lee.x * side };
        const float w = (1.1f + 0.6f * U(r)) * (0.6f + 0.25f * cls);
        Prism(m, at, Vector3Add(at, { 0, 0.45f + 0.2f * cls, 0 }), w, w * 0.8f, yaw + U(r), true, Shade(r));
    }
    // Flags: short slabs off the trunk's lee side only.
    const int flags = 1 + cls;
    for (int k = 0; k < flags; ++k) {
        const float f = 0.45f + 0.55f * (flags > 1 ? (float)k / (flags - 1) : 1.0f);
        const Vector3 at = Vector3Add(Vector3Lerp(mid, top, f), { lee.x * 0.4f, 0.0f, lee.z * 0.4f });
        const float w = (0.8f + 0.4f * U(r)) * (0.7f + 0.15f * cls);
        Prism(m, at, Vector3Add(at, { lee.x * w * 0.8f, 0.35f, lee.z * w * 0.8f }), w, w * 0.6f, yaw, true, Shade(r), 0.6f);
    }
}

// Snag: a dead tree - bare grey trunk with a broken, jagged top and a few stubs of branches; no leaves.
void SnagV2(VariantMesh& m, unsigned int seed, int cls) {
    std::mt19937 r(seed);
    const float H = (6.0f + 3.0f * U(r)) * kAgeH[cls], tw = 0.5f * kAgeT[cls];
    m.trunkRadius = 0.5f * tw;
    m.trunkHeight = H;
    const Vector3 lean = { (U(r) - 0.5f) * 0.8f, 0.0f, (U(r) - 0.5f) * 0.8f };
    const Vector3 mid = { lean.x * 0.4f, H * 0.6f, lean.z * 0.4f }, top = { lean.x, H, lean.z };
    Prism(m, { 0, -0.4f, 0 }, mid, tw, tw * 0.75f, 0.0f, false, Shade(r));
    Prism(m, mid, top, tw * 0.75f, tw * 0.5f, 0.2f, false, Shade(r));
    // The break: two or three splinters standing up from the top at odd angles.
    for (int k = 0; k < 2 + (int)(U(r) * 2.0f); ++k) {
        const float a = U(r) * 2.0f * PI, l = (0.4f + 0.6f * U(r)) * kAgeC[cls];
        Prism(m, top, Vector3Add(top, { cosf(a) * tw * 0.3f, l, sinf(a) * tw * 0.3f }), tw * 0.25f, tw * 0.05f, a, false, Shade(r));
    }
    const int stubs = 1 + cls + (int)(U(r) * 2.0f);
    for (int k = 0; k < stubs; ++k) {
        const float y = H * (0.3f + 0.6f * U(r)), a = U(r) * 2.0f * PI, l = (0.6f + 1.2f * U(r)) * kAgeC[cls];
        const Vector3 s = Vector3Lerp({ 0, 0, 0 }, top, y / H);
        Prism(m, { s.x, y, s.z }, { s.x + cosf(a) * l, y + l * (U(r) - 0.3f), s.z + sinf(a) * l }, tw * 0.2f, tw * 0.08f, a, false, Shade(r));
    }
}

// Baobab: a massive bottle trunk, wide in the middle, a few stubby limbs on top with small sparse leaf tufts.
void BaobabV2(VariantMesh& m, unsigned int seed, int cls) {
    std::mt19937 r(seed);
    static const float kBT[4] = { 0.3f, 0.9f, 1.8f, 2.8f };
    const float H = (5.5f + 1.5f * U(r)) * kAgeH[cls], tw = kBT[cls];
    m.trunkRadius = 0.5f * tw;
    m.trunkHeight = H;
    if (cls == 0) { // sapling: a thin, slightly swollen stem and a tuft
        Prism(m, { 0, -0.4f, 0 }, { 0, H, 0 }, 0.25f, 0.1f, 0.0f, false, Shade(r));
        Prism(m, { 0, H - 0.3f, 0 }, { 0, H + 0.5f, 0 }, 1.0f, 0.8f, U(r), true, Shade(r));
        return;
    }
    Prism(m, { 0, -0.4f, 0 }, { 0, H * 0.45f, 0 }, tw, tw * 1.12f, 0.0f, false, Shade(r));
    Prism(m, { 0, H * 0.45f, 0 }, { 0, H * 0.85f, 0 }, tw * 1.12f, tw * 0.65f, 0.4f, false, Shade(r));
    Prism(m, { 0, H * 0.85f, 0 }, { 0, H, 0 }, tw * 0.65f, tw * 0.4f, 0.8f, false, Shade(r));
    const int nb = 3 + cls + (int)(U(r) * 2.0f);
    const float yaw0 = U(r) * 2.0f * PI;
    for (int k = 0; k < nb; ++k) {
        const float yaw = yaw0 + k * 2.0f * PI / nb + (U(r) - 0.5f) * 0.4f;
        const float len = (1.2f + 1.0f * U(r)) * kAgeC[cls] * 1.4f;
        const Vector3 s = { cosf(yaw) * tw * 0.15f, H * 0.95f, sinf(yaw) * tw * 0.15f };
        const Vector3 e = Vector3Add(s, { cosf(yaw) * len, len * (0.4f + 0.4f * U(r)), sinf(yaw) * len });
        Prism(m, s, e, tw * 0.22f, tw * 0.1f, U(r), false, Shade(r));
        const float w = (0.9f + 0.6f * U(r)) * kAgeC[cls] * 1.2f;
        Prism(m, Vector3Subtract(e, { 0, w * 0.3f, 0 }), Vector3Add(e, { 0, w * 0.4f, 0 }), w, w * 0.8f, U(r), true, Shade(r));
    }
}

// Tree fern: a thin dark trunk, a rosette of long arching fronds at the top (young ones have a short stem or none).
void TreeFernV2(VariantMesh& m, unsigned int seed, int cls) {
    std::mt19937 r(seed);
    static const float kFH[4] = { 0.25f, 0.6f, 1.0f, 1.45f };
    const float H = (3.2f + 1.2f * U(r)) * kFH[cls], tw = 0.18f + 0.07f * cls;
    m.trunkRadius = 0.5f * tw;
    m.trunkHeight = H;
    Prism(m, { 0, -0.4f, 0 }, { 0, H, 0 }, tw * 1.3f, tw, 0.0f, false, Shade(r));
    const int n = 6 + (int)(U(r) * 4.0f);
    const float yaw0 = U(r) * 2.0f * PI, len = (1.6f + 0.6f * U(r)) * (0.6f + 0.25f * cls);
    for (int k = 0; k < n; ++k)
        Frond(m, r, { 0, H, 0 }, yaw0 + k * 2.0f * PI / n + (U(r) - 0.5f) * 0.3f, len * (0.85f + 0.3f * U(r)), len * 0.35f, len * 0.5f, 0.45f + 0.1f * cls);
    Prism(m, { 0, H - 0.1f, 0 }, { 0, H + len * 0.3f, 0 }, 0.35f, 0.1f, 0.0f, true, Shade(r)); // the unrolling crozier
}

// Palm: a slender curving ringed trunk, a crown of long drooping fronds.
void PalmV2(VariantMesh& m, unsigned int seed, int cls) {
    std::mt19937 r(seed);
    static const float kPH[4] = { 0.25f, 0.65f, 1.0f, 1.35f };
    const float H = (7.0f + 2.0f * U(r)) * kPH[cls], tw = 0.28f + 0.06f * cls;
    m.trunkRadius = 0.5f * tw;
    m.trunkHeight = H;
    const float yaw = U(r) * 2.0f * PI, curve = (0.08f + 0.12f * U(r)) * H;
    auto at = [&](float f) { return Vector3{ cosf(yaw) * curve * f * f, H * f, sinf(yaw) * curve * f * f }; };
    for (int s = 0; s < 4; ++s) Prism(m, s == 0 ? Vector3{ 0, -0.4f, 0 } : at(s / 4.0f), at((s + 1) / 4.0f), tw * (1.25f - 0.08f * s), tw * (1.17f - 0.08f * s), 0.0f, false, Shade(r));
    const Vector3 top = at(1.0f);
    const int n = 7 + (int)(U(r) * 3.0f);
    const float yaw0 = U(r) * 2.0f * PI, len = (2.6f + 0.8f * U(r)) * (0.45f + 0.25f * cls);
    for (int k = 0; k < n; ++k)
        Frond(m, r, top, yaw0 + k * 2.0f * PI / n + (U(r) - 0.5f) * 0.3f, len * (0.85f + 0.3f * U(r)), len * 0.2f, len * (0.55f + 0.2f * U(r)), 0.55f + 0.1f * cls);
    Prism(m, Vector3Subtract(top, { 0, 0.3f, 0 }), Vector3Add(top, { 0, 0.4f, 0 }), tw * 1.8f, tw * 1.4f, 0.0f, true, Shade(r)); // the crown's heart
}

// Willow: a short stout trunk, limbs arching up and out, each hanging a curtain of long thin leaf strands.
void WillowV2(VariantMesh& m, unsigned int seed, int cls) {
    std::mt19937 r(seed);
    const float H = (4.5f + 1.2f * U(r)) * kAgeH[cls], tw = 0.55f * kAgeT[cls], c = kAgeC[cls];
    m.trunkRadius = 0.5f * tw;
    m.trunkHeight = H;
    const float fork = H * 0.55f;
    Prism(m, { 0, -0.4f, 0 }, { 0, fork, 0 }, tw, tw * 0.8f, 0.0f, false, Shade(r));
    const int limbs = 2 + cls + (int)(U(r) * 2.0f);
    const float yaw0 = U(r) * 2.0f * PI;
    for (int k = 0; k < limbs; ++k) {
        const float yaw = yaw0 + k * 2.0f * PI / limbs + (U(r) - 0.5f) * 0.5f;
        const float out = (1.2f + 0.9f * U(r)) * c * 1.5f;
        const Vector3 e = { cosf(yaw) * out, H * (0.9f + 0.15f * U(r)), sinf(yaw) * out };
        Prism(m, { 0, fork, 0 }, e, tw * 0.55f, tw * 0.3f, U(r), false, Shade(r));
        // A small cap over the limb's end, then 5-8 thin strands hanging from its rim, tips at varied heights.
        const float cw = (1.4f + 0.6f * U(r)) * c;
        Prism(m, Vector3Subtract(e, { 0, 0.2f, 0 }), Vector3Add(e, { 0, cw * 0.5f, 0 }), cw * 1.4f, cw * 1.1f, U(r), true, Shade(r));
        const int strands = 5 + (int)(U(r) * 4.0f);
        for (int s = 0; s < strands; ++s) {
            const float a = U(r) * 2.0f * PI, o = cw * (0.55f + 0.2f * U(r)); // on the cap's rim: a curtain, not a block
            const Vector3 hang = { e.x + cosf(a) * o, e.y, e.z + sinf(a) * o };
            const float low = std::max(0.5f, e.y * (0.2f + 0.35f * U(r)));
            Prism(m, hang, { hang.x + cosf(a) * 0.3f, low, hang.z + sinf(a) * 0.3f }, 0.32f * c + 0.12f, 0.16f * c + 0.08f, a, true, Shade(r));
        }
    }
}

// Bushes (#1995): three kinds - a round shrub, a low spreading mat and an upright clump - in four size classes (phase 3)
// that differ in form, not only in scale: a seedling of one or two lobes; the bush as before; a large bush with more,
// bigger lobes over a few woody stems; a thicket, a wide domed tangle of many lobes on several stems, taller than a man.
struct BushClass { int lobes, lobesRand; float size, spread, lift; int stems; };
constexpr BushClass kBushClass[kSmallFloraClasses] = {
    { 1, 2, 0.5f, 0.45f, 0.6f, 0 },  // small: knee-high, ~0.5 m across
    { 2, 3, 1.0f, 0.9f, 1.0f, 0 },   // medium: as before phase 3 (~1-1.5 m)
    { 4, 3, 1.3f, 1.5f, 1.35f, 2 },  // large: ~2 m across, chest-high
    { 7, 4, 1.55f, 2.6f, 1.7f, 4 },  // extra large: a thicket ~3.5 m across, ~2.5 m tall
};
void BushV2(VariantMesh& m, unsigned int seed, int kind, int cls) {
    std::mt19937 r(seed);
    const BushClass& b = kBushClass[std::clamp(cls, 0, kSmallFloraClasses - 1)];
    const int n = b.lobes + (kind == 1 ? 1 : 0) + (int)(U(r) * b.lobesRand);
    std::vector<Vector3> tops; // lobe centres, for the woody stems
    for (int k = 0; k < n; ++k) {
        float c = (0.7f + 0.6f * U(r)) * b.size, h = c;
        Vector3 o = { (U(r) - 0.5f) * b.spread, (0.15f + 0.4f * U(r)) * b.lift, (U(r) - 0.5f) * b.spread };
        // A dome: the lobes near the middle sit higher (a thicket's crown), the rim ones low.
        o.y += 0.35f * (b.size - 0.5f) * std::max(0.0f, 1.0f - 2.0f * sqrtf(o.x * o.x + o.z * o.z) / std::max(b.spread, 0.1f));
        if (kind == 1) { c *= 1.25f; h = c * 0.45f; o.x *= 1.6f; o.z *= 1.6f; o.y = (0.1f + 0.15f * U(r)) * b.lift; }
        if (kind == 2) { c *= 0.8f; h = c * 1.15f; o.x *= 0.8f; o.z *= 0.8f; o.y = (0.25f + 0.3f * (k % 3)) * std::min(b.lift, 1.15f); } // upright, not a pillar (big ones grow wider, not taller)
        Prism(m, Vector3Subtract(o, { 0, h * 0.45f, 0 }), Vector3Add(o, { 0, h * 0.55f, 0 }), c, c * 0.8f, U(r) * 1.5f, true, Shade(r));
        tops.push_back(o);
    }
    const int stems = b.stems + (kind == 2 ? 1 : 0);
    for (int k = 0; k < stems && k < (int)tops.size(); ++k) { // woody stems from the ground into the lobes
        const Vector3 o = tops[k], foot = { o.x * 0.35f, -0.1f, o.z * 0.35f };
        const float w = 0.05f + 0.05f * b.size;
        Prism(m, foot, { o.x, std::max(0.4f, o.y), o.z }, w, w * 0.6f, U(r), false, Shade(r));
    }
    m.trunkRadius = 0.0f;
    m.trunkHeight = 0.0f;
}

// Loose stones (#1995 phase 3) in four size classes: a scatter of pebbles; two to four lumps a hand or two across (as
// before); a knee-high rock with chips beside it; a boulder taller than a man, a second block leaning on it.
void Stones(VariantMesh& m, unsigned int seed, int cls) {
    std::mt19937 r(seed);
    gStoneFlag = 255;
    auto lump = [&](Vector3 o, float c, float tall, float tilt) {
        const Vector3 lean = { (U(r) - 0.5f) * tilt * c, 0.0f, (U(r) - 0.5f) * tilt * c };
        Prism(m, Vector3Subtract(o, { 0, c * 0.25f, 0 }), Vector3Add(Vector3Add(o, lean), { 0, c * tall, 0 }), c, c * 0.7f, U(r) * 1.5f, false, Shade(r));
    };
    if (cls <= 0) {
        const int n = 3 + (int)(U(r) * 4.0f);
        for (int k = 0; k < n; ++k) lump({ (U(r) - 0.5f) * 0.6f, 0.0f, (U(r) - 0.5f) * 0.6f }, 0.1f + 0.1f * U(r), 0.4f, 0.6f);
    } else if (cls == 1) {
        const int n = 2 + (int)(U(r) * 3.0f);
        for (int k = 0; k < n; ++k) lump({ (U(r) - 0.5f) * 0.8f, 0.0f, (U(r) - 0.5f) * 0.8f }, 0.22f + 0.28f * U(r), 0.45f, 1.2f);
    } else if (cls == 2) {
        const float c = 0.7f + 0.3f * U(r);
        lump({ 0.0f, 0.0f, 0.0f }, c, 0.55f, 0.4f);
        Prism(m, { 0.0f, c * 0.2f, 0.0f }, { 0.05f * c, c * 0.68f, 0.0f }, c * 0.8f, c * 0.45f, U(r) * 1.5f, false, Shade(r)); // a rounded top
        const int chips = 1 + (int)(U(r) * 2.0f);
        for (int k = 0; k < chips; ++k) { const float a = U(r) * 6.283f; lump({ cosf(a) * 0.65f * c, 0.0f, sinf(a) * 0.65f * c }, 0.2f + 0.12f * U(r), 0.45f, 1.0f); }
    } else {
        // A boulder: three stacked blocks (wider in the middle: a rounded mass), turned against each other.
        const float c = 1.6f + 0.5f * U(r);
        Prism(m, { 0.0f, -0.3f, 0.0f }, { 0.0f, c * 0.35f, 0.0f }, c * 0.85f, c, U(r) * 1.5f, false, Shade(r));
        Prism(m, { 0.0f, c * 0.35f, 0.0f }, { 0.08f * c, c * 0.7f, 0.0f }, c, c * 0.7f, U(r) * 1.5f, false, Shade(r));
        Prism(m, { 0.08f * c, c * 0.7f, 0.0f }, { 0.1f * c, c * 0.88f, 0.05f * c }, c * 0.7f, c * 0.35f, U(r) * 1.5f, false, Shade(r));
        const float a = U(r) * 6.283f, c2 = c * (0.5f + 0.15f * U(r)); // the second block, leaning on the first
        lump({ cosf(a) * 0.6f * c, 0.0f, sinf(a) * 0.6f * c }, c2, 0.7f, 0.8f);
        const int chips = 2 + (int)(U(r) * 3.0f);
        for (int k = 0; k < chips; ++k) { const float b = U(r) * 6.283f, d = (0.75f + 0.3f * U(r)) * c; lump({ cosf(b) * d, 0.0f, sinf(b) * d }, 0.15f + 0.2f * U(r), 0.45f, 1.0f); }
    }
    gStoneFlag = 0;
    m.trunkRadius = 0.0f;
    m.trunkHeight = 0.0f;
}

// A triangle facing away from `centre` (Quad's rule, for the lathe's caps).
void Tri(VariantMesh& m, Vector3 a, Vector3 b, Vector3 c, Vector3 centre, bool leaf, unsigned char shade) {
    Vector3 n = Vector3Normalize(Vector3CrossProduct(Vector3Subtract(b, a), Vector3Subtract(c, a)));
    const Vector3 mid = Vector3Scale(Vector3Add(Vector3Add(a, b), c), 1.0f / 3.0f);
    if (Vector3DotProduct(n, Vector3Subtract(mid, centre)) < 0.0f) { n = Vector3Negate(n); std::swap(b, c); }
    Emit(m, a, n, leaf, shade); Emit(m, b, n, leaf, shade); Emit(m, c, n, leaf, shade);
}

// (#1995 phase 4) A six-sided crown turned about the vertical through `c`: rings at heights y0 + (y1 - y0) * prof[k][0]
// with radius R * prof[k][1], capped top and bottom. Six sides read round at a distance where the old four-sided
// blocks read as boxes.
void Lathe(VariantMesh& m, Vector3 c, const float (*prof)[2], int n, float y0, float y1, float R, float twist, bool leaf, unsigned char shade) {
    constexpr int S = 6;
    auto at = [&](int k, int s) {
        const float a = twist + 6.2831853f * s / S, r = R * prof[k][1];
        return Vector3{ c.x + cosf(a) * r, y0 + (y1 - y0) * prof[k][0], c.z + sinf(a) * r };
    };
    const Vector3 centre = { c.x, (y0 + y1) * 0.5f, c.z };
    for (int k = 0; k + 1 < n; ++k)
        for (int s = 0; s < S; ++s) Quad(m, at(k, s), at(k, s + 1), at(k + 1, s + 1), at(k + 1, s), centre, leaf, shade);
    for (int end : { 0, n - 1 }) {
        if (prof[end][1] < 0.02f) continue; // a point: no cap
        const Vector3 hub = { c.x, y0 + (y1 - y0) * prof[end][0], c.z };
        for (int s = 0; s < S; ++s) Tri(m, hub, at(end, s), at(end, s + 1), centre, leaf, shade);
    }
}

// Far meshes (past kTreeNearDistance): the full mesh's silhouette from a trunk and a crown shaped by its kind (#1995
// phase 4; it was one four-sided block for every broadleaf and every bush, so palms, willows and acacias all read as
// boxes). The crown's spread is the 90th percentile of the leaves' distance from its axis, not their bounding box, so a
// few long branches don't blow it up.
void FarFrom(const VariantMesh& full, int v, VariantMesh& m) {
    float lo[3] = { 1e9f, 1e9f, 1e9f }, hi[3] = { -1e9f, -1e9f, -1e9f };
    for (size_t k = 0; k + 2 < full.pos.size(); k += 3)
        if (full.col[(k / 3) * 4] > 128) // leaf vertices: the crown's extent
            for (int a = 0; a < 3; ++a) { lo[a] = std::min(lo[a], full.pos[k + a]); hi[a] = std::max(hi[a], full.pos[k + a]); }
    const unsigned char shade = 160;
    m.trunkRadius = full.trunkRadius;
    m.trunkHeight = full.trunkHeight;
    if (lo[1] > hi[1]) { // leafless (snags): the trunk alone
        Prism(m, { 0, -0.4f, 0 }, { 0, full.trunkHeight, 0 }, full.trunkRadius * 2.0f, full.trunkRadius, 0.0f, false, shade);
        return;
    }
    const Vector3 c = { (lo[0] + hi[0]) * 0.5f, 0.0f, (lo[2] + hi[2]) * 0.5f };
    std::vector<float> spread;
    for (size_t k = 0; k + 2 < full.pos.size(); k += 3)
        if (full.col[(k / 3) * 4] > 128) spread.push_back(sqrtf((full.pos[k] - c.x) * (full.pos[k] - c.x) + (full.pos[k + 2] - c.z) * (full.pos[k + 2] - c.z)));
    std::nth_element(spread.begin(), spread.begin() + spread.size() * 9 / 10, spread.end());
    const float R = std::max(spread[spread.size() * 9 / 10], 0.3f);
    const float H = hi[1] - lo[1];
    const WoodSpecies sp = v < kFirstBush ? SpeciesOfVariant(v) : WoodSpecies::Count;
    const bool fronds = sp == WoodSpecies::Palm || sp == WoodSpecies::TreeFern;
    // The trunk: to the crown's foot, or for fronds to their hub (the crown's top third).
    const float hub = lo[1] + H * 0.7f;
    if (full.trunkHeight > 0.0f) Prism(m, { 0, -0.4f, 0 }, { c.x, fronds ? hub : std::max(lo[1] + 0.3f, 0.3f), c.z }, full.trunkRadius * 2.0f, full.trunkRadius * 1.4f, 0.0f, false, shade);
    if (fronds) {
        // Four flat fronds from the hub (the crown's top), drooping to the crown's foot at its spread.
        for (int k = 0; k < 4; ++k) {
            const float a = 1.5707963f * k + 0.3f;
            const Vector3 tip = { c.x + cosf(a) * R * 1.1f, lo[1] + H * 0.25f, c.z + sinf(a) * R * 1.1f };
            Prism(m, { c.x, std::max(hub, hi[1] - 0.3f), c.z }, tip, R * 0.45f, R * 0.12f, 0.0f, true, shade, 0.2f);
        }
    } else {
        // Crown profiles: { height fraction, radius fraction } from the crown's foot to its top.
        static const float kRound[3][2] = { { 0.0f, 0.55f }, { 0.4f, 1.0f }, { 1.0f, 0.4f } };                       // broadleaf, bushes
        static const float kCone[4][2] = { { 0.0f, 0.95f }, { 0.5f, 0.6f }, { 0.55f, 0.75f }, { 1.0f, 0.03f } };     // conifers: two tiers
        static const float kUmbrella[3][2] = { { 0.0f, 0.55f }, { 0.55f, 1.0f }, { 1.0f, 0.8f } };                   // acacia, baobab
        static const float kWeeping[3][2] = { { 0.0f, 0.85f }, { 0.6f, 1.0f }, { 1.0f, 0.35f } };                    // willow: a dome and its skirt
        if (sp != WoodSpecies::Count && WoodSpeciesInfo(sp).conifer) Lathe(m, c, kCone, 4, lo[1], hi[1], R, 0.4f, true, shade);
        else if (sp == WoodSpecies::Acacia || sp == WoodSpecies::Baobab) Lathe(m, c, kUmbrella, 3, lo[1], hi[1], R, 0.4f, true, shade);
        else if (sp == WoodSpecies::Willow) Lathe(m, c, kWeeping, 3, lo[1], hi[1], R, 0.4f, true, shade);
        else Lathe(m, c, kRound, 3, lo[1], hi[1], R, 0.4f, true, shade);
    }
    // A mesh already about as cheap as this (the small bushes) stands in for itself.
    if (m.pos.size() >= full.pos.size()) { m.pos = full.pos; m.nrm = full.nrm; m.col = full.col; }
}

void BuildVariants() {
    const bool forms = TreeFormsOn();
    for (int mesh = 0; mesh < kTreeMeshes; ++mesh) {
        const int v = VariantOfTreeMesh(mesh), form = mesh % kTreeForms;
        VariantMesh& m = gVariants[0][mesh];
        // The phase-2 species have no pre-#1995 shape: with forms off their form 0 is still their own.
        const bool newSpecies = v < kFirstBush && SpeciesOfVariant(v) >= WoodSpecies::Acacia;
        if (v >= kFirstBush) {
            // The small flora (#1995 phase 3): each kind in its size classes; stones have one form (their scatter varies them).
            const int cls = SmallFloraClassOfVariant(v);
            if (IsStoneVariant(v)) {
                if (form == 0) Stones(m, 4000u + v * 7919u, cls);
                else { m = gVariants[0][TreeMeshOf(v, 0)]; m.vboPos = m.vboNrm = m.vboCol = 0; }
            } else if (forms || form == 0) {
                BushV2(m, 3000u + v * 7919u + (unsigned)form * 104729u, BushKindOfVariant(v), cls);
            } else {
                m = gVariants[0][TreeMeshOf(v, 0)]; m.vboPos = m.vboNrm = m.vboCol = 0;
            }
        } else if (forms || (newSpecies && form == 0)) {
            // #1995: form 0 keeps the variant's old seed; the others are their own trees.
            const unsigned int fs = (unsigned)form * 104729u;
            {
                const int sp = (int)SpeciesOfVariant(v), cls = SizeClassOfVariant(v);
                const unsigned int s2 = 5000u + v * 7919u + fs;
                switch ((WoodSpecies)sp) {
                    case WoodSpecies::Oak: case WoodSpecies::Birch: case WoodSpecies::Maple: BroadleafV2(m, 1000u + v * 7919u + fs, sp, cls); break;
                    case WoodSpecies::Pine: case WoodSpecies::Spruce: ConiferV2(m, 2000u + v * 7919u + fs, sp - (int)WoodSpecies::Pine, cls); break;
                    case WoodSpecies::Acacia: AcaciaV2(m, s2, cls); break;
                    case WoodSpecies::Kapok: KapokV2(m, s2, cls); break;
                    case WoodSpecies::Mangrove: MangroveV2(m, s2, cls); break;
                    case WoodSpecies::Krummholz: KrummholzV2(m, s2, cls); break;
                    case WoodSpecies::Snag: SnagV2(m, s2, cls); break;
                    case WoodSpecies::Baobab: BaobabV2(m, s2, cls); break;
                    case WoodSpecies::TreeFern: TreeFernV2(m, s2, cls); break;
                    case WoodSpecies::Palm: PalmV2(m, s2, cls); break;
                    case WoodSpecies::Willow: WillowV2(m, s2, cls); break;
                    case WoodSpecies::Count: break;
                }
            }
        } else if (form > 0) {
            m = gVariants[0][TreeMeshOf(v, 0)]; // without forms form 0 stands in
            m.vboPos = m.vboNrm = m.vboCol = 0;
        } else {
            // The species' shape (oak broad and heavy, birch tall and slender, maple round and full; pine tall and
            // sparse, spruce dense and broad), then the size class's rules (#274): small = young and thin with few
            // branches; medium = the species as it was; large = taller, thicker, more and longer branches; extra
            // large = old-growth giants with buttress roots, a wide lower ring of branches (broadleaf) or a bare
            // lower trunk (conifers).
            static const BroadleafShape kBroad[3] = { { 1.0f, 1.25f, 1.3f, 2 }, { 1.35f, 0.65f, 0.7f, 0 }, { 1.05f, 1.1f, 1.0f, 1 } };
            static const ConiferShape kCone[2] = { { 1.2f, 0.75f, -1 }, { 0.9f, 1.1f, 2 } };
            const int sp = (int)SpeciesOfVariant(v), cls = SizeClassOfVariant(v);
            if (WoodSpeciesInfo((WoodSpecies)sp).conifer) {
                ConiferShape c = kCone[sp - (int)WoodSpecies::Pine];
                static const float kH[4] = { 0.5f, 1.0f, 1.35f, 1.8f }, kW[4] = { 0.55f, 1.0f, 1.2f, 1.35f }, kT[4] = { 0.6f, 1.0f, 1.4f, 2.1f }, kK[4] = { 0.6f, 1.0f, 1.2f, 1.4f };
                static const int kL[4] = { -3, 0, 2, 5 };
                c.h *= kH[cls]; c.width *= kW[cls]; c.trunk = kT[cls]; c.layers += kL[cls]; c.k = kK[cls]; c.giant = cls == 3;
                Conifer(m, 2000u + v * 7919u, c);
            } else {
                BroadleafShape b = kBroad[sp];
                static const float kH[4] = { 0.55f, 1.0f, 1.3f, 1.75f }, kC[4] = { 0.55f, 1.0f, 1.25f, 1.5f }, kT[4] = { 0.5f, 1.0f, 1.45f, 2.2f }, kR[4] = { 0.6f, 1.0f, 1.25f, 1.6f };
                static const int kB[4] = { -2, 0, 2, 5 };
                b.h *= kH[cls]; b.crown *= kC[cls]; b.trunk *= kT[cls]; b.reach = kR[cls]; b.branches += kB[cls]; b.giant = cls == 3;
                Broadleaf(m, 1000u + v * 7919u, b);
            }
        }
        m.vertexCount = (int)(m.pos.size() / 3);
        if (IsStoneVariant(v)) gVariants[2][mesh] = m; // already a few prisms (and no crown for FarFrom to fit)
        else FarFrom(m, v, gVariants[2][mesh]);        // from today's mesh, also for the prototype variants
        for (int lod = 1; lod < kTreeLods; ++lod) {
            gVariants[lod][mesh].vertexCount = (int)(gVariants[lod][mesh].pos.size() / 3);
            gVariants[lod][mesh].vboPos = gVariants[lod][mesh].vboNrm = gVariants[lod][mesh].vboCol = 0;
        }
        for (int lod = 0; lod < kTreeLods; ++lod) BakeFoliageAo(gVariants[lod][mesh], IsStoneVariant(v));
    }
    // (#4838) Replaced after the loop: every far mesh, and the forms-off copies of form 0, are built from today's meshes.
    if (!TreeProtoOn()) return;
    for (int v = 0; v < kTreeVariants; ++v)
        for (int form = 0; TreeProtoVariant(v) && form < kTreeForms; ++form) {
            const int mesh = TreeMeshOf(v, form);
            gProtoToday[mesh] = MeshExtent(gVariants[0][mesh]);
            TreeProtoMeshes(gVariants[0][mesh], v, form, gVariants[0][mesh], gVariants[1][mesh], gVariants[2][mesh]);
            for (int lod = 0; lod < 3; ++lod) BakeFoliageAo(gVariants[lod][mesh], false);
        }
}
// By mesh id (TreeMeshOf, #1995).
const VariantMesh& Variant(int mesh, int lod = 0) { std::call_once(gVariantsOnce, BuildVariants); return gVariants[lod][mesh]; }
// Each variant's extent at scale 1 (#260 picking): height range along up and horizontal reach from the axis.
struct VariantBounds { float minY = 0.0f, maxY = 1.0f, reach = 0.5f; };
static const VariantBounds& BoundsOf(int v) {
    static VariantBounds b[kTreeVariants];
    static std::once_flag once;
    std::call_once(once, [] {
        for (int k = 0; k < kTreeVariants; ++k) { // over all its forms (#1995)
            VariantBounds vb{ 1e9f, -1e9f, 0.0f };
            for (int form = 0; form < kTreeForms; ++form) {
                const VariantMesh& m = Variant(TreeMeshOf(k, form), 0);
                for (size_t i = 0; i + 2 < m.pos.size(); i += 3) {
                    vb.minY = std::min(vb.minY, m.pos[i + 1]); vb.maxY = std::max(vb.maxY, m.pos[i + 1]);
                    vb.reach = std::max(vb.reach, sqrtf(m.pos[i] * m.pos[i] + m.pos[i + 2] * m.pos[i + 2]));
                }
            }
            if (vb.minY <= vb.maxY) b[k] = vb;
        }
    });
    return b[std::clamp(v, 0, kTreeVariants - 1)];
}

// (#5144) The farthest trees.vs can put any of the mesh's vertices from its base (m at scale 1), at any wind (the culls'
// sphere, #5297). Stretch 1.2 up and 1.08 across, variation lean 0.07 per m of height, leaf flutter 0.06 on both axes, and
// the storm lean 0.05 x 1.2 (clamp) x 1.35 (gust sway) per m of height squared. Change with trees.vs.
float WindReach(const VariantMesh& m) {
    float reach = 0.0f;
    for (size_t k = 0; k + 2 < m.pos.size(); k += 3) {
        const float up = 1.2f * std::max(m.pos[k + 1], 0.0f);
        const float flutter = m.col[k / 3 * 4] / 255.0f * 0.06f * sqrtf(2.0f);
        const float across = 1.08f * std::hypot(m.pos[k], m.pos[k + 2]) + (0.07f + flutter) * up + 0.05f * 1.2f * 1.35f * up * up;
        reach = std::max(reach, std::hypot(across, 1.2f * m.pos[k + 1]));
    }
    return reach;
}

void MeasureCullBounds(VariantMesh& m) {
    for (size_t k = 0; k + 2 < m.pos.size(); k += 3) m.boundRadius = std::max(m.boundRadius, sqrtf(m.pos[k] * m.pos[k] + m.pos[k + 1] * m.pos[k + 1] + m.pos[k + 2] * m.pos[k + 2]));
    m.windReach = WindReach(m);
}

// (#5297) tree_cull.comp's sphere radius (m at scale 1), view and shadow sets alike: a tree leaning in a storm stays in
// while any of it is inside the planes. The first term pads for #1979's stretch (1.2x) and lean (4 degrees) on short meshes.
float CullReach(const VariantMesh& m) { return std::max(m.boundRadius * 1.25f, m.windReach); }

void EnsureVariantGpu() {
    for (int lod = 0; lod < kTreeLods; ++lod)
        for (int mesh = 0; mesh < kTreeMeshes; ++mesh) {
            VariantMesh& m = const_cast<VariantMesh&>(Variant(mesh, lod));
            if (m.vboPos || m.pos.empty()) continue; // empty: the middle level of all but the prototype variants
            GpuMemTag gm265_("trees"); // VRAM accounting (#302)
            m.vboPos = rlLoadVertexBuffer(m.pos.data(), (int)(m.pos.size() * sizeof(float)), false);
            m.vboNrm = rlLoadVertexBuffer(m.nrm.data(), (int)(m.nrm.size() * sizeof(float)), false);
            m.vboCol = rlLoadVertexBuffer(m.col.data(), (int)m.col.size(), false);
            MeasureCullBounds(m);
        }
}

// ---------------------------------------------------------------------------------------------
// Cube-sphere tiles
// ---------------------------------------------------------------------------------------------

const Vector3 kN[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
const Vector3 kU[6] = { { 0, 1, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 0, 0, 1 }, { 1, 0, 0 }, { 1, 0, 0 } };
const Vector3 kV[6] = { { 0, 0, 1 }, { 0, 0, -1 }, { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 } };
constexpr int kCells = 16; // 4 m candidate cells per 64 m tile

int TilesPerFace(float radius) { return std::max(1, (int)ceilf(0.5f * PI * radius / kTreeTileSize)); }

Vector3 FaceDir(int face, float alpha, float beta) {
    return Vector3Normalize(Vector3Add(kN[face], Vector3Add(Vector3Scale(kU[face], tanf(alpha)), Vector3Scale(kV[face], tanf(beta)))));
}

uint32_t Hash(uint32_t x) {
    x ^= x >> 16; x *= 0x7feb352dU;
    x ^= x >> 15; x *= 0x846ca68bU;
    x ^= x >> 16;
    return x;
}
float Unit(uint32_t& s) { s = Hash(s + 0x9e3779b9U); return (s >> 8) * (1.0f / 16777216.0f); }

// Smooth value noise on a 3D lattice (forest patches), two octaves, in [0, 1].
float Lattice(int x, int y, int z, uint32_t seed) {
    return (Hash((uint32_t)x * 73856093U ^ (uint32_t)y * 19349663U ^ (uint32_t)z * 83492791U ^ seed) >> 8) * (1.0f / 16777216.0f);
}
float ValueNoise(Vector3 p, uint32_t seed) {
    const int x0 = (int)floorf(p.x), y0 = (int)floorf(p.y), z0 = (int)floorf(p.z);
    float fx = p.x - x0, fy = p.y - y0, fz = p.z - z0;
    fx = fx * fx * (3 - 2 * fx); fy = fy * fy * (3 - 2 * fy); fz = fz * fz * (3 - 2 * fz);
    auto L = [&](int dx, int dy, int dz) { return Lattice(x0 + dx, y0 + dy, z0 + dz, seed); };
    const float x00 = L(0, 0, 0) + (L(1, 0, 0) - L(0, 0, 0)) * fx, x10 = L(0, 1, 0) + (L(1, 1, 0) - L(0, 1, 0)) * fx;
    const float x01 = L(0, 0, 1) + (L(1, 0, 1) - L(0, 0, 1)) * fx, x11 = L(0, 1, 1) + (L(1, 1, 1) - L(0, 1, 1)) * fx;
    const float y0v = x00 + (x10 - x00) * fy, y1v = x01 + (x11 - x01) * fy;
    return y0v + (y1v - y0v) * fz;
}
float Forest(Vector3 local, uint32_t seed) {
    return 0.65f * ValueNoise(Vector3Scale(local, 1.0f / 700.0f), seed) + 0.35f * ValueNoise(Vector3Scale(local, 1.0f / 230.0f), seed ^ 0x51ed27u);
}
float Smooth(float a, float b, float x) { const float t = std::clamp((x - a) / (b - a), 0.0f, 1.0f); return t * t * (3 - 2 * t); }

// What grows in each biome (Plan 5 B): tree, bush and loose-stone density (multipliers), conifer or
// broadleaf woods, and tree size. Jungles and taiga are dense, savanna and meadows open with lone
// trees, deserts and badlands nearly bare (scrub and stones), tundra a few stunted conifers.
struct BiomeFlora { float trees, bushes, stones; bool cold; float size; float cover = 0.0f; }; // cover: least tree odds anywhere in it (closed canopy)
static BiomeFlora FloraOf(Biome b) {
    switch (b) {
        case Biome::Jungle:   return { 1.5f, 1.4f, 0.8f, false, 1.35f, 0.34f }; // (#893: stones 0.5 -> 0.8)
        case Biome::Savanna:  return { 0.08f, 0.45f, 1.0f, false, 1.15f };
        case Biome::Desert:   return { 0.0f, 0.06f, 2.0f, false, 1.0f };
        case Biome::Badlands: return { 0.02f, 0.12f, 2.5f, false, 0.8f };
        case Biome::Forest:   return { 1.0f, 1.0f, 1.0f, false, 1.0f };
        case Biome::Meadow:   return { 0.07f, 1.3f, 0.8f, false, 1.1f };
        case Biome::Swamp:    return { 0.45f, 1.5f, 0.8f, false, 0.9f };          // (#893: stones 0.3 -> 0.8)
        case Biome::Taiga:    return { 1.35f, 0.6f, 1.0f, true, 1.05f, 0.26f };
        case Biome::Tundra:   return { 0.04f, 0.35f, 1.6f, true, 0.6f };
        case Biome::Alpine:   return { 0.25f, 0.5f, 1.5f, true, 0.8f };
        default:              return { 0.0f, 0.0f, 0.0f, true, 1.0f };   // ocean, polar
    }
}
// A biome variant's flora over its type's (#1978, biomes.txt): density and size multipliers, its own canopy floor.
static_assert(BiomeVariantDef::kSpecies == (int)WoodSpecies::Count, "biomes.txt species names follow WoodSpecies");
static BiomeFlora FloraOf(Biome b, const BiomeVariantDef* v) {
    BiomeFlora f = FloraOf(b);
    if (!v) return f;
    f.trees *= v->trees; f.bushes *= v->bushes; f.stones *= v->stones; f.size *= v->size;
    if (v->cover >= 0.0f) f.cover = v->cover;
    return f;
}
// The densest any variant allows: BuildTile's cheap first cut, so it never rejects a plant a variant would grow.
struct FloraMax { float trees = 0.0f, bushes = 0.0f, stones = 0.0f, cover = 0.0f; };
static const FloraMax& FloraMaxima() {
    static const FloraMax m = [] {
        FloraMax r;
        const BiomeVariantTable& t = BiomeVariants();
        for (const BiomeVariantDef& d : t.defs) {
            const BiomeFlora f = FloraOf(d.type, &d);
            r.trees = std::max(r.trees, f.trees); r.bushes = std::max(r.bushes, f.bushes);
            r.stones = std::max(r.stones, f.stones); r.cover = std::max(r.cover, f.cover);
        }
        const BiomeFlora island = FloraOf(Biome::Forest); // floating islands grow the plain forest
        r.trees = std::max(r.trees, island.trees); r.bushes = std::max(r.bushes, island.bushes); r.stones = std::max(r.stones, island.stones);
        return r;
    }();
    return m;
}

// Chance of a tree in a 4 m cell from the forest field, scaled by the biome's tree factor.
float TreeChanceFromForest(float forest, float biomeTrees) {
    return (0.55f * Smooth(0.48f, 0.72f, forest) + 0.015f) * biomeTrees;
}

// (#1936) A cell's three bands - tree [0, pTree), bush, stone - share one roll in [0, 1). Where trees and bushes
// fill past 1 - pStone, scale both down proportionally so the stone band keeps its share. Pure: no planet, no RNG.
static void ScatterBands(float& pTree, float& pBush, float pStone) {
    if (pTree + pBush > 1.0f - pStone) { const float s = (1.0f - pStone) / (pTree + pBush); pTree *= s; pBush *= s; }
}

uint64_t PlantId(const TreeTileKey& k, int cell) {
    return ((uint64_t)k.face << 56) | ((uint64_t)(k.i & 0xFFFFFF) << 32) | ((uint64_t)(k.j & 0xFFFFFF) << 8) | (uint64_t)(cell & 0xFF);
}
constexpr int kPlantedSteps = 64; // (#4325) a planted tree's cells per tile side: ~1 m
uint64_t PlantedId(const TreeTileKey& k, int sx, int sy) {
    return (1ull << 63) | ((uint64_t)(k.face & 7) << 60) | ((uint64_t)(k.i & 0xFFFFF) << 40) | ((uint64_t)(k.j & 0xFFFFF) << 20) | ((uint64_t)sy << 6) | (uint64_t)sx;
}
TreeTileKey TileOfPlant(uint64_t id) {
    if (IsPlantedId(id)) return { (int)((id >> 60) & 7), (int)((id >> 40) & 0xFFFFF), (int)((id >> 20) & 0xFFFFF) };
    return { (int)(id >> 56), (int)((id >> 32) & 0xFFFFFF), (int)((id >> 8) & 0xFFFFFF) };
}
// The direction at the middle of a planted id's cell.
Vector3 PlantedDir(uint64_t id, float radius) {
    const TreeTileKey k = TileOfPlant(id);
    const float da = 0.5f * PI / TilesPerFace(radius), dc = da / kPlantedSteps;
    return FaceDir(k.face, -0.25f * PI + k.i * da + ((int)(id & 63) + 0.5f) * dc, -0.25f * PI + k.j * da + ((int)((id >> 6) & 63) + 0.5f) * dc);
}
// The edited ground under a direction: a walk down from 3 m above the generated surface to the first solid sample, interpolated
// as the wild plants' is (BuildTile).
bool PlantedGround(const PlanetField& f, const TerrainDeltas& edits, Vector3 dir, Vector3& ground) {
    const float R = f.radius, e = f.elevation(dir);
    auto dens = [&](float hh) { return f.density(Vector3Scale(dir, R + e + hh), &edits, 1.0f); };
    float prevH = 3.0f, prevD = dens(prevH);
    if (prevD >= ISO_LEVEL) return false;
    for (float hh = 2.75f; hh >= -4.0f; hh -= 0.25f) {
        const float d = dens(hh);
        if (d >= ISO_LEVEL) {
            const float t = (ISO_LEVEL - prevD) / std::max(d - prevD, 1e-6f);
            ground = Vector3Scale(dir, R + e + prevH + (hh - prevH) * t);
            return true;
        }
        prevH = hh; prevD = d;
    }
    return false;
}

void BuildTile(const PlanetField& f, const TerrainDeltas& edits, const PlantRemovals& removed, const std::vector<Vector4>& clearings, double now, uint32_t seed, const TreeTileKey& key, TreeTile& out, TreeScatterStats* st = nullptr, const std::vector<PlantedTree>* planted = nullptr) {
    PROFILE_SCOPE("trees: build tile"); // (#1995 phase 4) the cost of a farther tree distance
    const float R = f.radius;
    const int N = TilesPerFace(R);
    const float da = 0.5f * PI / N, dc = da / kCells;
    const float a0 = -0.25f * PI + key.i * da, b0 = -0.25f * PI + key.j * da;
    {
        const Vector3 cd = FaceDir(key.face, a0 + 0.5f * da, b0 + 0.5f * da);
        out.centre = Vector3Scale(cd, R + std::max(0.0f, f.elevation(cd, 16.0f)));
    }
    // A plant exists where the generated world is solid; edits only hide or re-seat it (#3256).
    auto solid = [&](Vector3 p) { return f.density(p, &edits) >= ISO_LEVEL; };
    auto solidG = [&](Vector3 p) { return f.density(p, nullptr) >= ISO_LEVEL; };
    auto di = std::make_shared<TreeTileInstances>();
    for (int ci = 0; ci < kCells; ++ci)
        for (int cj = 0; cj < kCells; ++cj) {
            uint32_t s = Hash(seed ^ Hash((uint32_t)key.face * 2654435761U ^ (uint32_t)(key.i * kCells + ci) * 40503U ^ (uint32_t)(key.j * kCells + cj) * 9973U));
            const float jx = Unit(s), jy = Unit(s), roll = Unit(s), h = Unit(s), sz = Unit(s);
            const Vector3 dir = FaceDir(key.face, a0 + (ci + jx) * dc, b0 + (cj + jy) * dc);
            const float forest = Forest(Vector3Scale(dir, R), seed);
            // First a cheap cut at the densest any biome allows, then the biome's own odds (it needs the
            // height, which is the expensive part).
            const FloraMax& fmax = FloraMaxima();
            const float pTreeMax = std::max(TreeChanceFromForest(forest, fmax.trees), fmax.cover);
            const float pBushBase = 0.05f + 0.3f * Smooth(0.35f, 0.6f, forest);
            const float pStoneBase = 0.025f;                              // loose stones: the first stone tools' stone
            if (roll >= pTreeMax + pBushBase * fmax.bushes + pStoneBase * fmax.stones) continue;
            if (st) ++st->candidates;
            const float lat = fabsf(dir.y);
            if (lat > 0.86f) continue;                                  // polar: nothing grows
            // Floating islands (Plan 5 C) have woods on their tops: the column's ground is the island's top.
            float islandTop = 0.0f;
            const bool onIsland = f.islandTopAt(dir, islandTop);
            const float e = onIsland ? islandTop - R : f.elevation(dir);
            // The variant (#1978), read ~100 m off at random per plant so neighbouring variants' flora cross-fade over
            // ~200 m instead of meeting on a line (its own hash: the cell's draws below stay as they were).
            const BiomeVariantDef* vdef = nullptr;
            int plantVariant = -1; // (#2032) its id, for the leaf tint
            Biome biome = Biome::Forest;
            if (!onIsland) {
                uint32_t sv = Hash(s ^ 0x19780bu);
                const float ox = Unit(sv) * 2.0f - 1.0f, oy = Unit(sv) * 2.0f - 1.0f, k = 100.0f / R;
                const Vector3 u1 = Vector3Normalize(Vector3CrossProduct(dir, fabsf(dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                const Vector3 u2 = Vector3CrossProduct(u1, dir);
                const Vector3 uDir = Vector3Normalize(Vector3Add(dir, Vector3Add(Vector3Scale(u1, ox * k), Vector3Scale(u2, oy * k))));
                const int vid = f.variantAt(dir, e, uDir);
                const BiomeVariantTable& vt = BiomeVariants();
                if (vid >= 0 && vid < (int)vt.defs.size()) { vdef = &vt.defs[vid]; biome = vdef->type; plantVariant = vid; }
                else biome = f.biomeAt(dir, e);
            }
            const BiomeFlora flora = FloraOf(biome, vdef);
            float pTree = std::max(TreeChanceFromForest(forest, flora.trees), flora.cover), pBush = pBushBase * flora.bushes; const float pStone = pStoneBase * flora.stones;
            ScatterBands(pTree, pBush, pStone); // #1936: dense cells scale down so stones keep their share
            if (st) { st->pTree += pTree; st->pBush += pBush; st->pStone += pStone; st->variant = plantVariant; }
            const bool tree = roll < pTree;
            const bool stone = !tree && roll >= pTree + pBush && roll < pTree + pBush + pStone;
            if (!tree && !stone && roll >= pTree + pBush) { if (st) ++st->odds; continue; }
            // (#1995) A variant growing krummholz takes its trees past the tree line, to 1100 m: the stunted band above it.
            const bool krummholzLine = vdef && vdef->species[(int)WoodSpecies::Krummholz] > 0.0f;
            if (!onIsland && (e < 4.0f || e > (tree ? (krummholzLine ? 1100.0f : 900.0f) : stone ? 1300.0f : 1100.0f))) { if (st) ++st->elevation; continue; }   // beach / sea, above the tree line
            Vector3 normal = dir;
            Vector3 ground = Vector3Scale(dir, R + e);
            // The ground walk, on the generated world first (#3256): the counters say why the generated ground has
            // no plant.
            Vector3 groundGen = Vector3Scale(dir, R + e);
            if (onIsland) {
                // The island's real top (hills, terraces): the first solid going down; no trees on its cliffs.
                bool found = false;
                for (float hh = 6.0f; hh > -10.0f && !found; hh -= 0.25f)
                    if (solid(Vector3Scale(dir, R + e + hh))) { ground = Vector3Scale(dir, R + e + hh + 0.1f); found = true; }
                if (!found) { if (st) ++st->noGround; continue; }
                groundGen = ground;
            } else {
                // Slope from the height a few metres away.
                const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(dir, fabsf(dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
                const Vector3 t2 = Vector3CrossProduct(t1, dir);
                const float step = 3.0f, ang = step / (R + e);
                const float e1 = f.elevation(Vector3Normalize(Vector3Add(dir, Vector3Scale(t1, ang))));
                const float e2 = f.elevation(Vector3Normalize(Vector3Add(dir, Vector3Scale(t2, ang))));
                normal = Vector3Normalize(Vector3Subtract(dir, Vector3Add(Vector3Scale(t1, (e1 - e) / step), Vector3Scale(t2, (e2 - e) / step))));
                const float slope = 1.0f - Vector3DotProduct(normal, dir);
                if (slope > (tree ? 0.12f : stone ? 0.3f : 0.2f)) { if (st) ++st->slope; continue; }
                // The drawn surface is the density field (3D band, crags, tors), up to metres off the height map
                // (#34: bushes and stones floated or sank). Walk down from 3 m above it to the first solid sample,
                // at the footprint the finest chunks mesh with, and interpolate the crossing. The generated walk
                // decides existence (#3256); the edited walk below only re-seats the plant.
                auto densG = [&](float hh) { return f.density(Vector3Scale(dir, R + e + hh), nullptr, 1.0f); };
                float prevH = 3.0f, prevD = densG(prevH);
                if (prevD >= ISO_LEVEL) { if (st) ++st->buried; continue; }                    // buried under an overhang or a tor
                bool found = false;
                for (float hh = 2.75f; hh >= -4.0f; hh -= 0.25f) {
                    const float d = densG(hh);
                    if (d >= ISO_LEVEL) {
                        const float t = (ISO_LEVEL - prevD) / std::max(d - prevD, 1e-6f); // air above (prevD < ISO), solid here
                        groundGen = Vector3Scale(dir, R + e + prevH + (hh - prevH) * t);
                        found = true;
                        break;
                    }
                    prevH = hh; prevD = d;
                }
                if (!found) { if (st) ++st->noGround; continue; }
                // Re-seat on the edited surface: a buried or missing cell hides the plant, counted or not.
                auto dens = [&](float hh) { return f.density(Vector3Scale(dir, R + e + hh), &edits, 1.0f); };
                prevH = 3.0f; prevD = dens(prevH);
                if (prevD >= ISO_LEVEL) continue;
                found = false;
                for (float hh = 2.75f; hh >= -4.0f; hh -= 0.25f) {
                    const float d = dens(hh);
                    if (d >= ISO_LEVEL) {
                        const float t = (ISO_LEVEL - prevD) / std::max(d - prevD, 1e-6f); // air above (prevD < ISO), solid here
                        ground = Vector3Scale(dir, R + e + prevH + (hh - prevH) * t);
                        found = true;
                        break;
                    }
                    prevH = hh; prevD = d;
                }
                if (!found) continue;
            }
            // Never under inland water (#189): a pond the fluid simulation took over, a lake or river bed - asked of the
            // generated water itself, not through the bed's material (the strata, #587, put trees in a taken-over pond).
            if (f.inlandWaterNear(dir, 0.0f)) {
                const float w = f.waterElevation(dir, 0.0f);
                if (w != PlanetField::kNoWater && Vector3Length(ground) - R < w + 0.2f) { if (st) ++st->water; continue; }
            }
            const VoxelMaterial m = f.materialLod(Vector3Subtract(ground, Vector3Scale(dir, 0.3f)), 1.0f, 0.0f, normal);
            // Trees and bushes root in turf or soil; loose stones lie on any natural ground but snow and ice (#893: the swamp's clay
            // and mud and the desert's sand had none, though their biomes call for them; the mountaintops stay bare by height).
            // (Krummholz, #1995: a variant growing it roots its trees in the alpine gravel too.)
            const bool rooted = m == VoxelMaterial::Grass || m == VoxelMaterial::Regolith || (tree && krummholzLine && m == VoxelMaterial::Gravel);
            if (stone ? (m == VoxelMaterial::Snow || m == VoxelMaterial::Ice || m == VoxelMaterial::Ore) : !rooted) { if (st) ++st->material; continue; }
            // Solid ground underfoot and open air above, judged on the generated world (#3256: edits cannot create one).
            if (!solidG(Vector3Subtract(groundGen, Vector3Scale(dir, 1.0f))) || !solidG(Vector3Subtract(groundGen, Vector3Scale(dir, 4.0f)))) { if (st) ++st->underfoot; continue; }
            if (solidG(Vector3Add(groundGen, Vector3Scale(dir, 1.5f))) || (tree && solidG(Vector3Add(groundGen, Vector3Scale(dir, 6.0f))))) { if (st) ++st->cramped; continue; }
            // The edits may only hide it: mined out from underfoot, closed in overhead, or a tree's head gone.
            if (!solid(Vector3Subtract(ground, Vector3Scale(dir, 1.0f))) || !solid(Vector3Subtract(ground, Vector3Scale(dir, 4.0f))) ||
                solid(Vector3Add(ground, Vector3Scale(dir, 1.5f))) || (tree && solid(Vector3Add(ground, Vector3Scale(dir, 6.0f))))) continue;
            int v;
            float scale;
            if (tree) {
                // Broadleaf woods (oak, birch, maple) in the temperate band; conifer woods (pine, spruce,
                // birch) from ~40 degrees and up high, mixing at the edge. Each area (a ~400 m noise
                // patch) has a dominant species: 60% of its trees, the other two 20% each.
                const bool high = e > 550.0f + 300.0f * (h - 0.5f);
                const bool cold = flora.cold || high; // conifers in cold biomes and up high (Plan 5 B)
                static const WoodSpecies kWarm[3] = { WoodSpecies::Oak, WoodSpecies::Maple, WoodSpecies::Birch };
                static const WoodSpecies kCold[3] = { WoodSpecies::Pine, WoodSpecies::Spruce, WoodSpecies::Birch };
                const float area = ValueNoise(Vector3Scale(Vector3Scale(dir, R), 1.0f / 400.0f), seed ^ 0x7a3c19u);
                const float pick = Unit(s);
                WoodSpecies sp;
                // (Tropical types keep their own mix up high: the cloud forest's tree ferns, the savanna plateaus' acacias.)
                if (vdef && vdef->hasSpecies() && (flora.cold || !high || biome == Biome::Jungle || biome == Biome::Savanna)) {
                    // The variant's own mix (#1978): its weights, with the area's dominant species (one of the listed,
                    // by the same ~400 m patch) counted double, so stands still form inside the mix.
                    int listed[BiomeVariantDef::kSpecies], n = 0;
                    for (int i = 0; i < BiomeVariantDef::kSpecies; ++i) if (vdef->species[i] > 0.0f) listed[n++] = i;
                    const int dom = listed[std::min(n - 1, (int)(Smooth(0.3f, 0.7f, area) * n))];
                    float w[BiomeVariantDef::kSpecies], total = 0.0f;
                    for (int i = 0; i < BiomeVariantDef::kSpecies; ++i) total += (w[i] = vdef->species[i] * (i == dom && n > 1 ? 2.0f : 1.0f));
                    float at = pick * total;
                    int k = dom;
                    for (int i = 0; i < BiomeVariantDef::kSpecies; ++i) if (w[i] > 0.0f) { k = i; if ((at -= w[i]) < 0.0f) break; }
                    sp = (WoodSpecies)k;
                } else {
                    const int dom = std::min(2, (int)(Smooth(0.3f, 0.7f, area) * 3.0f));
                    const int k = pick < 0.6f ? dom : pick < 0.8f ? (dom + 1) % 3 : (dom + 2) % 3;
                    sp = (cold ? kCold : kWarm)[k];
                }
                // Size class (#274): from the stand's age (a ~250 m noise patch) and the forest's density. Young
                // stands and open ground grow small trees; old dense forest holds the large ones and, rarely, giants.
                const float age = ValueNoise(Vector3Scale(Vector3Scale(dir, R), 1.0f / 250.0f), seed ^ 0x51ed27u);
                const float old = Smooth(0.45f, 0.85f, age) * Smooth(0.35f, 0.8f, forest);
                const float pc = Unit(s);
                const float pXL = 0.12f * old, pL = 0.08f + 0.3f * old, pS = 0.12f + 0.3f * (1.0f - Smooth(0.2f, 0.7f, age));
                const int cls = pc < pXL ? 3 : pc < pXL + pL ? 2 : pc < pXL + pL + pS ? 0 : 1;
                v = (int)sp * kTreeClasses + cls;
                scale = (0.8f + 0.35f * sz + 0.15f * forest) * flora.size; // the class carries the size; a little spread within it
                scale *= WoodSpeciesInfo(sp).size; // (trees.txt: birch slender, kapok emergent)
            } else {
                // (#1995 phase 3) The size class: the biome's and variant's shift, a ~40 m patch (stands of big bushes,
                // a boulder field) and the plant's own draw (its own hash: the cell's draws stay as they were). The class
                // carries the size in its mesh; the scale spreads it a little.
                const SmallFloraSizes sizes = SmallFloraSizesOf(plantVariant, biome);
                const float patch = ValueNoise(Vector3Scale(Vector3Scale(dir, R), 1.0f / 40.0f), seed ^ (stone ? 0x57013eu : 0xb05e5u));
                uint32_t sc = Hash(s ^ 0x1995c3u);
                const int cls = SmallFloraSizeClass(stone ? sizes.stone : sizes.bush, patch, Unit(sc));
                if (stone) {
                    v = kFirstStone + cls;
                    scale = 0.8f + 0.5f * sz;
                } else {
                    // The kind: the variant's shrub weights (biomes.txt), else the three alike, by the plant's hash h.
                    int kind = (int)(h * 3.0f) % 3;
                    if (vdef) {
                        float total = 0.0f;
                        for (float w : vdef->shrubs) total += w;
                        if (total > 0.0f) {
                            float at = h * total;
                            for (int i = 0; i < kBushKinds; ++i) if (vdef->shrubs[i] > 0.0f) { kind = i; if ((at -= vdef->shrubs[i]) < 0.0f) break; }
                        }
                    }
                    v = BushVariant(kind, cls);
                    scale = 0.8f + 0.4f * sz;
                }
            }
            bool cleared = false;
            for (const Vector4& c : clearings) if (Vector3Distance(ground, { c.x, c.y, c.z }) < c.w) { cleared = true; break; }
            if (cleared) continue;
            const uint64_t id = PlantId(key, ci * kCells + cj);
            out.builtAt = now;
            bool young = false; // (#6060) regrowing
            if (auto it = removed.find(id); it != removed.end()) {
                // Chopped / harvested: gone for kRegrowDelay, then a sapling growing to full size.
                const double age = now - it->second - kRegrowDelay;
                if (age < 0.0) { out.regrowing = true; continue; }
                const float growth = (float)std::clamp(age / kRegrowTime, 0.15, 1.0);
                if (growth < 1.0f) out.regrowing = young = true;
                scale *= growth;
            }
            // Sink the base a little; (#1995 phase 3) stones by their size: 0.15 m buried pebbles whole, a boulder sits deeper.
            static const float kStoneSink[kSmallFloraClasses] = { 0.02f, 0.08f, 0.15f, 0.25f };
            const float sink = stone ? kStoneSink[SmallFloraClassOfVariant(v)] : 0.15f;
            const Vector3 p = Vector3Subtract(ground, Vector3Scale(dir, sink));
            // The climate (Plan 5 B) in the up vector's length, packed as for the terrain (trees.vs decodes it).
            const PlanetField::Climate cl = f.climateAt(dir, e);
            const float code = BiomeClimateCode(cl.temp, cl.moist, plantVariant); // from 2: below 1.5 means no climate (#254); the variant for its tint (#2032)
            // #1995: one of the variant's forms, by its own hash (the cell's draws stay as they were); stones have one.
            const int form = TreeFormsOn() && !IsStoneVariant(v) ? (int)(Hash(s ^ 0x1995a5u) % (uint32_t)kTreeForms) : 0;
            const int mesh = TreeMeshOf(v, form);
            di->inst[mesh].insert(di->inst[mesh].end(), { p.x, p.y, p.z, scale, dir.x * code, dir.y * code, dir.z * code, h });
            di->ids[mesh].push_back(id);
            const VariantMesh& vm = Variant(mesh);
            if (vm.trunkRadius > 0.0f) {
                out.trunks.push_back({ p, dir, vm.trunkHeight * scale, vm.trunkRadius * scale });
                out.plants.push_back({ id, p, dir, vm.trunkHeight * scale, vm.trunkRadius * scale, scale, v, young });
            } else {
                // Bushes and stones: height and radius from the class's mesh (#1995 phase 3: a pebble to a 3 m thicket).
                const VariantBounds& vb = BoundsOf(v);
                out.plants.push_back({ id, p, dir, vb.maxY * scale, 0.8f * vb.reach * scale, scale, v });
                // A boulder blocks the way: a trunk to collide with, a little inside its blocks.
                if (stone && SmallFloraClassOfVariant(v) >= kBoulderClass) out.trunks.push_back({ p, dir, vb.maxY * scale, 0.6f * vb.reach * scale });
            }
        }
    // (#4325) Planted trees of this tile (gTreePlants' records): a medium tree of the rolled species at its cell, growing from a
    // sapling over kRegrowTime. Not in `removed`: felling one deletes its record. `clearings` are not applied to them.
    // (#164) A giant record (IsGiantVariant) is the species' extra large tree scaled up, full grown at once.
    if (planted)
        for (const PlantedTree& pt : *planted) {
            const bool giant = IsGiantVariant(pt.variant);
            const int v = giant ? (pt.variant - kGiantVariantBase) * kTreeClasses + kTreeClasses - 1 : pt.variant;
            if (!IsPlantedId(pt.id) || !(TileOfPlant(pt.id) == key) || v < 0 || v >= kFirstBush) continue;
            const Vector3 dir = PlantedDir(pt.id, R);
            Vector3 ground;
            if (!PlantedGround(f, edits, dir, ground)) continue;
            out.builtAt = now;
            const double age = now - pt.plantedAt;
            const float growth = giant ? 1.0f : (float)std::clamp(age / kRegrowTime, 0.15, 1.0);
            if (growth < 1.0f) out.regrowing = true;
            uint32_t hs = Hash((uint32_t)(pt.id ^ (pt.id >> 32)) ^ 0x4325u);
            const float h = Unit(hs), sz = Unit(hs);
            const WoodSpeciesDef& def = WoodSpeciesInfo(SpeciesOfVariant(v));
            const float scale = (0.9f + 0.2f * sz) * def.size * (giant ? def.giant : 1.0f) * growth;
            const Vector3 p = Vector3Subtract(ground, Vector3Scale(dir, 0.15f));
            const float e = f.elevation(dir);
            const int vid = f.variantAt(dir, e, dir);
            const int plantVariant = vid >= 0 && vid < (int)BiomeVariants().defs.size() ? vid : -1;
            const PlanetField::Climate cl = f.climateAt(dir, e);
            const float code = BiomeClimateCode(cl.temp, cl.moist, plantVariant);
            const int form = TreeFormsOn() ? (int)(Hash(hs ^ 0x1995a5u) % (uint32_t)kTreeForms) : 0;
            const int mesh = TreeMeshOf(v, form);
            di->inst[mesh].insert(di->inst[mesh].end(), { p.x, p.y, p.z, scale, dir.x * code, dir.y * code, dir.z * code, h });
            di->ids[mesh].push_back(pt.id);
            const VariantMesh& vm = Variant(mesh);
            out.trunks.push_back({ p, dir, vm.trunkHeight * scale, vm.trunkRadius * scale });
            out.plants.push_back({ pt.id, p, dir, vm.trunkHeight * scale, vm.trunkRadius * scale, scale, v, growth < 1.0f });
        }
    for (int mesh = 0; mesh < kTreeMeshes; ++mesh)
        if (!di->inst[mesh].empty()) di->meshes.push_back((uint16_t)mesh);
    out.draw = std::move(di);
}

} // namespace

// (#4325) True when a stored planted record of the body lies within minDist of `ground`: the records are the plants not yet in
// a built tile. A record has no position, so its spot is its cell's middle direction at `radius`; `ground` is projected to the
// same radius (the cell has no height).
bool PlantedNearStored(uint64_t bodyId, Vector3 ground, float radius, float minDist) {
    const float gl = Vector3Length(ground);
    if (gl < 1.0f) return false;
    const Vector3 at = Vector3Scale(ground, radius / gl);
    for (const PlantedTree& p : gTreePlants.OnBody(bodyId))
        if (Vector3Distance(Vector3Scale(PlantedDir(p.id, radius), radius), at) < minDist) return true;
    return false;
}

TreeTileKey TreeTileOf(Vector3 dir, float radius) {
    int face = 0;
    float best = -1.0f;
    for (int f = 0; f < 6; ++f) { const float d = Vector3DotProduct(dir, kN[f]); if (d > best) { best = d; face = f; } }
    const int N = TilesPerFace(radius);
    const float da = 0.5f * PI / N;
    const float a = atanf(Vector3DotProduct(dir, kU[face]) / best), b = atanf(Vector3DotProduct(dir, kV[face]) / best);
    return { face, std::clamp((int)floorf((a + 0.25f * PI) / da), 0, N - 1), std::clamp((int)floorf((b + 0.25f * PI) / da), 0, N - 1) };
}

bool PlantedLocate(const PlanetField& f, const TerrainDeltas& edits, Vector3 local, uint64_t& id, Vector3& ground) {
    const float len = Vector3Length(local);
    if (len < 1.0f) return false;
    const Vector3 dir = Vector3Scale(local, 1.0f / len);
    const TreeTileKey key = TreeTileOf(dir, f.radius);
    const int N = TilesPerFace(f.radius);
    const float da = 0.5f * PI / N, dc = da / kPlantedSteps;
    const float dn = Vector3DotProduct(dir, kN[key.face]);
    const float a = atanf(Vector3DotProduct(dir, kU[key.face]) / dn) + 0.25f * PI - key.i * da, b = atanf(Vector3DotProduct(dir, kV[key.face]) / dn) + 0.25f * PI - key.j * da;
    id = PlantedId(key, std::clamp((int)floorf(a / dc), 0, kPlantedSteps - 1), std::clamp((int)floorf(b / dc), 0, kPlantedSteps - 1));
    return PlantedGround(f, edits, PlantedDir(id, f.radius), ground);
}

bool Trees_PlantGiant(uint64_t bodyId, const PlanetField& f, const TerrainDeltas& edits, Vector3 local, WoodSpecies species) {
    uint64_t id = 0; Vector3 ground{};
    if ((int)species < 0 || (int)species >= kWoodSpecies || !PlantedLocate(f, edits, local, id, ground)) return false;
    const int variant = kGiantVariantBase + (int)species;
    if (const PlantedTree* have = gTreePlants.Find(bodyId, id)) return have->variant == variant;
    return gTreePlants.Add(bodyId, { id, variant, WorldTime() });
}

Vector3 TreeTileCentreDir(const TreeTileKey& k, float radius) {
    const float da = 0.5f * PI / TilesPerFace(radius);
    return FaceDir(k.face, -0.25f * PI + (k.i + 0.5f) * da, -0.25f * PI + (k.j + 0.5f) * da);
}

// ---------------------------------------------------------------------------------------------
// TreeSystem
// ---------------------------------------------------------------------------------------------

struct TreeSystem::Shared {
    std::mutex mutex;
    std::vector<std::pair<TreeTileKey, TreeTile>> results;
    std::atomic<bool> alive{ true };
};

TreeSystem::TreeSystem(std::shared_ptr<const PlanetField> f, unsigned int s)
    : shared(std::make_shared<Shared>()), field(std::move(f)), seed(s), radius(field->radius), edits(std::make_shared<TerrainDeltas>()),
      removed(std::make_shared<PlantRemovals>()), planted(std::make_shared<std::vector<PlantedTree>>()), clearings(std::make_shared<std::vector<Vector4>>()) {}

// (#2133) A batch rebuild in flight: the tiles' instance blocks as they were when it started (shared, immutable), the
// camera and sun then, and the sorted buffers the job fills. The main thread uploads them once `done` is set. The job
// holds its own reference, so the system may go away while it runs.
struct TreeSystem::BatchWork {
    float nearD = kTreeNearDistance; // (#5604)
    std::atomic<bool> done{ false };
    DVec3 anchor{};
    Vector3 sun{};
    struct Tile { std::shared_ptr<const TreeTileInstances> draw; Vector3 centre; };
    std::vector<Tile> tiles;
    std::vector<float> bufs[kTreeMeshes][kTreeSets][kTreeLods]; // keep their capacity between rebuilds
};

TreeSystem::~TreeSystem() {
    shared->alive = false;
    for (int s = 0; s < kTreeSets; ++s)
        for (int slot = 0; slot < kTreeLods * kTreeMeshes; ++slot) {
            if (vao[s][slot]) rlUnloadVertexArray(vao[s][slot]);
            if (vbo[s][slot]) rlUnloadVertexBuffer(vbo[s][slot]);
        }
    for (int s = 0; s < kTreeSets; ++s) {
        for (int slot = 0; slot < kTreeLods * kTreeMeshes; ++slot) {
            if (culledVao[s][slot]) rlUnloadVertexArray(culledVao[s][slot]);
            if (culledVbo[s][slot]) rlUnloadVertexBuffer(culledVbo[s][slot]);
        }
        for (unsigned int& b : cmdBuf[s]) if (b) glDeleteBuffers(1, &b);
    }
}

// (#3256) An edit that removes the ground under a plant's root makes it fall. True when the generated
// density (nullptr deltas) is solid 1 m and 4 m below the root (p.base - p.up*d, d = 1 m / 4 m) but the
// edited world (&edits) is not at one of them: the plant has lost its footing and must not float.
bool TreeUndermined(const PlanetField& f, const TerrainDeltas& edits, const Plant& p) {
    constexpr float kDepths[2] = { 1.0f, 4.0f }; // m below the root
    for (float d : kDepths) {
        const Vector3 q = Vector3Subtract(p.base, Vector3Scale(p.up, d));
        if (f.density(q, nullptr) >= ISO_LEVEL && f.density(q, &edits) < ISO_LEVEL) return true;
    }
    return false;
}

void TreeSystem::request(const TreeTileKey& key, TreeTile& tile, float priority) {
    const uint32_t version = ++tile.version;
    tile.pending = true;
    auto sh = shared;
    auto fld = field;
    auto ed = edits;
    auto rm = removed;
    auto pl = planted;
    auto cl = clearings;
    const double now = WorldTime();
    const uint32_t sd = seed;
    JobSystem::tagNext(JobTag::Trees);
    WorldJobs().submit(priority, [sh, fld, ed, rm, pl, cl, now, sd, key, version] {
        if (!sh->alive) return;
        TreeTile t;
        t.version = version;
        t.ready = true;
        BuildTile(*fld, *ed, *rm, *cl, now, sd, key, t, nullptr, pl.get());
        std::lock_guard<std::mutex> lock(sh->mutex);
        sh->results.emplace_back(key, std::move(t));
    });
}

void TreeSystem::onEdit(Vector3 c, float r, std::shared_ptr<const TerrainDeltas> snapshot) {
    onEdits({ Vector4{ c.x, c.y, c.z, r } }, std::move(snapshot));
}

void TreeSystem::onEdits(const std::vector<Vector4>& spheres, std::shared_ptr<const TerrainDeltas> snapshot) {
    edits = std::move(snapshot);
    if (spheres.empty()) return;
    // Their bounding sphere first (a structure site's hundreds of cuts lie within a few tiles).
    Vector3 lo = { spheres[0].x, spheres[0].y, spheres[0].z }, hi = lo;
    for (const Vector4& s : spheres) { lo = Vector3Min(lo, { s.x - s.w, s.y - s.w, s.z - s.w }); hi = Vector3Max(hi, { s.x + s.w, s.y + s.w, s.z + s.w }); }
    const Vector3 bc = Vector3Scale(Vector3Add(lo, hi), 0.5f);
    const float br = 0.5f * Vector3Distance(lo, hi);
    // (#3256) An edit that removes the ground under a plant's root makes it fall: collect first (remove
    // mutates the tiles), then remove each and, for a tree with a drop wired, drop its log. Only the tiles the
    // edits can reach are sampled.
    std::vector<Plant> felled;
    for (auto& kv : tiles) {
        const Vector3 tc = kv.second.centre.x != 0.0f || kv.second.centre.y != 0.0f || kv.second.centre.z != 0.0f
                               ? kv.second.centre : Vector3Scale(TreeTileCentreDir(kv.first, radius), radius);
        if (Vector3Distance(tc, bc) >= br + kTreeTileSize) continue;
        for (const Plant& p : kv.second.plants) {
            for (const Vector4& s : spheres)
                if (Vector3Distance(p.base, { s.x, s.y, s.z }) < s.w + 4.0f) { // 4 m: the deepest root probe
                    if (TreeUndermined(*field, *edits, p)) felled.push_back(p);
                    break;
                }
        }
    }
    for (const Plant& p : felled) {
        remove(p.id);
        if (p.tree() && gTreeFelled && fellBody)
            gTreeFelled(*fellBody, p.id, p.base, WoodSpeciesInfo(SpeciesOfVariant(p.variant)).log);
    }
    for (auto& kv : tiles) {
        const Vector3 tc = kv.second.centre.x != 0.0f || kv.second.centre.y != 0.0f || kv.second.centre.z != 0.0f
                               ? kv.second.centre : Vector3Scale(TreeTileCentreDir(kv.first, radius), radius);
        if (Vector3Distance(tc, bc) >= br + kTreeTileSize) continue;
        for (const Vector4& s : spheres)
            if (Vector3Distance(tc, { s.x, s.y, s.z }) < s.w + kTreeTileSize) {
                request(kv.first, kv.second, 0.0f); // the old trees stay until the rebuild arrives
                break;
            }
    }
}

// (#4325) The planted records of this body: a new snapshot when gTreePlants changed (a plant, a felling, a load), and the tiles
// holding a record that was added, removed or altered are rebuilt (the old trees stay until the rebuild arrives).
void TreeSystem::syncPlanted() {
    if (gTreePlants.Revision() == plantedRev) return;
    plantedRev = gTreePlants.Revision();
    auto next = std::make_shared<std::vector<PlantedTree>>(gTreePlants.OnBody(bodyNetId));
    std::vector<uint64_t> changedIds;
    size_t a = 0, b = 0; // both sorted by id
    while (a < planted->size() || b < next->size()) {
        if (b >= next->size() || (a < planted->size() && (*planted)[a].id < (*next)[b].id)) changedIds.push_back((*planted)[a++].id);
        else if (a >= planted->size() || (*next)[b].id < (*planted)[a].id) changedIds.push_back((*next)[b++].id);
        else {
            if ((*planted)[a].variant != (*next)[b].variant || (*planted)[a].plantedAt != (*next)[b].plantedAt) changedIds.push_back((*next)[b].id);
            ++a; ++b;
        }
    }
    planted = next;
    for (uint64_t id : changedIds) {
        auto it = tiles.find(TileOfPlant(id));
        if (it != tiles.end()) request(it->first, it->second, 0.0f);
    }
}

// The regrowing-tile walk visits every loaded tile (~3,500), so it runs once a second of world time; a tile it looks
// for only comes due every 20 s. A clock that went back (a load) scans at once.
static bool TreeGrowScanDue(double now, double& lastScan) {
    if (now >= lastScan && now - lastScan < 1.0) return false;
    lastScan = now;
    return true;
}

void TreeSystem::update(Planetoid& body, Vector3 camLocal) {
    fellBody = &body;
    bodyNetId = body.netId;
    syncPlanted();
    if (body.edits != edits) {
        // Edits replaced without onEdit (a load): rebuild every tile against them.
        edits = body.edits;
        for (auto& kv : tiles) request(kv.first, kv.second, 0.0f);
    }
    {
        std::lock_guard<std::mutex> lock(shared->mutex);
        for (auto& r : shared->results) {
            auto it = tiles.find(r.first);
            if (it == tiles.end() || it->second.version != r.second.version) continue;
            it->second = std::move(r.second);
            batchDirty = true;
        }
        shared->results.clear();
    }
    // Saplings grow: rebuild their tiles every 20 s of world time.
    if (TreeGrowScanDue(WorldTime(), lastGrowScan))
        for (auto& kv : tiles)
            if (kv.second.ready && kv.second.regrowing && !kv.second.pending && WorldTime() - kv.second.builtAt > 20.0) request(kv.first, kv.second, 500.0f);
    // Tiles near the camera (arc distance on the sphere), nothing from high above.
    const float camR = Vector3Length(camLocal);
    const Vector3 camDir = Vector3Scale(camLocal, 1.0f / std::max(camR, 1.0f));
    const float altitude = camR - radius;
    const float range = kTreeDrawDistance + kTreeTileSize;
    // Other interest centres (#318: other players on a server): tiles within kTreeInterestRange of them stay loaded too, for
    // trunk collision and plant picking. Recomputed when the camera or any centre moves 16 m, or the set changes.
    bool interestMoved = interest.size() != lastInterest.size();
    for (size_t k = 0; !interestMoved && k < interest.size(); ++k) interestMoved = Vector3Distance(interest[k], lastInterest[k]) > 16.0f;
    const bool recompute = Vector3Distance(camLocal, lastWantCam) > 16.0f || interestMoved;
    if (recompute) { lastWantCam = camLocal; lastInterest = interest; }
    auto want = [&](Vector3 dir, float within) {
        const int N = TilesPerFace(radius);
        const float da = 0.5f * PI / N;
        const int K = (int)ceilf(within / kTreeTileSize) + 1;
        for (int f = 0; f < 6; ++f) {
            const float dn = Vector3DotProduct(dir, kN[f]);
            if (dn < 0.2f) continue;
            const float a = std::clamp(atanf(Vector3DotProduct(dir, kU[f]) / dn), -0.25f * PI, 0.25f * PI);
            const float b = std::clamp(atanf(Vector3DotProduct(dir, kV[f]) / dn), -0.25f * PI, 0.25f * PI);
            const int ic = (int)floorf((a + 0.25f * PI) / da), jc = (int)floorf((b + 0.25f * PI) / da);
            for (int i = std::max(0, ic - K); i <= std::min(N - 1, ic + K); ++i)
                for (int j = std::max(0, jc - K); j <= std::min(N - 1, jc + K); ++j) {
                    const TreeTileKey key{ f, i, j };
                    const float arc = acosf(std::clamp(Vector3DotProduct(TreeTileCentreDir(key, radius), dir), -1.0f, 1.0f)) * radius;
                    if (arc > within) continue;
                    auto it = tiles.find(key);
                    if (it == tiles.end()) {
                        TreeTile& t = tiles[key];
                        request(key, t, arc);
                    }
                }
        }
    };
    if (recompute && altitude < kTreeDrawDistance + 2000.0f) want(camDir, range);
    if (recompute) for (const Vector3& c : interest) want(Vector3Normalize(c), kTreeInterestRange);
    // Drop tiles well outside every range (hysteresis so the edge doesn't churn).
    for (auto it = tiles.begin(); recompute && it != tiles.end();) {
        const Vector3 tileDir = TreeTileCentreDir(it->first, radius);
        const float arc = acosf(std::clamp(Vector3DotProduct(tileDir, camDir), -1.0f, 1.0f)) * radius;
        bool keep = !(arc > range * 1.25f || altitude > kTreeDrawDistance + 2500.0f);
        for (const Vector3& c : interest)
            keep = keep || acosf(std::clamp(Vector3DotProduct(tileDir, Vector3Normalize(c)), -1.0f, 1.0f)) * radius < kTreeInterestRange * 1.5f;
        if (!keep) { it = tiles.erase(it); batchDirty = true; }
        else ++it;
    }
    const double now = GetTime();
    const bool moved = Vector3Distance(camLocal, Vector3{ (float)anchor.x, (float)anchor.y, (float)anchor.z }) > 40.0f; // keep the near/far split current
    // (#2133) A sort the job finished uploads here; the next starts only after that (the job owns its buffers meanwhile).
    // The first batch waits for its job: a world just loaded draws its trees on its first frame.
    if (batchInFlight && (batchWork->done.load(std::memory_order_acquire) || lastBatch < 0.0)) {
        while (!batchWork->done.load(std::memory_order_acquire)) std::this_thread::yield();
        finishBatch();
    }
    if (!batchInFlight && (batchDirty || moved || batchNear != Trees_NearDistance()) && now - lastBatch > 0.2) {
        const bool first = lastBatch < 0.0;
        startBatch(camLocal);
        if (first) { while (!batchWork->done.load(std::memory_order_acquire)) std::this_thread::yield(); finishBatch(); }
    }
}

int TreeSystem::readyTilesNear(Vector3 local, float range) const {
    const Vector3 dir = Vector3Normalize(local);
    int n = 0;
    for (const auto& kv : tiles)
        if (kv.second.ready && acosf(std::clamp(Vector3DotProduct(TreeTileCentreDir(kv.first, radius), dir), -1.0f, 1.0f)) * radius < range) ++n;
    return n;
}

// RAYLIBGAME_TREE_NEAR=<m>: the switch distance for A/Bs (0: every tree far, to judge the far meshes up close).
float Trees_NearDistance() {
    static const float env = [] { const char* e = getenv("RAYLIBGAME_TREE_NEAR"); return e && *e ? (float)atof(e) : -1.0f; }();
    return env >= 0.0f ? env : gTreeNearDistance;
}

// Sorts every instance into its mesh's, detail level's and shadow set's buffer. A job: reads only `w`.
static void SortBatch(TreeSystem::BatchWork& w) {
    PROFILE_SCOPE("trees: batch sort");
    for (auto& m : w.bufs) for (auto& s : m) for (int lod = 0; lod < kTreeLods; ++lod) s[lod].clear();
    // Set 0: everything drawn (to the draw distance). Sets 1 and 2: the shadow casters for the far (+-200 m) and
    // near (+-32 m) cascades, only the trees within reach of their boxes (with room for long low-sun shadows and
    // the 40 m the camera may move before the next rebuild): the shadow passes drew the whole 2 km forest twice,
    // ~1.3 ms a frame flying, for boxes a few hundred metres across.
    const float setReach[kTreeSets] = { 1e30f, kTreeShadowFarReach, kTreeShadowNearReach };
    const Vector3 sun = w.sun, cam = { (float)w.anchor.x, (float)w.anchor.y, (float)w.anchor.z };
    const bool sunKnown = sun.x != 0.0f || sun.y != 0.0f || sun.z != 0.0f;
    const float nearD = w.nearD;
    // One pass over the tiles (#1995: a pass per mesh walked the tile map 180 times, ~14 ms a rebuild in a dense swamp),
    // over each tile's non-empty meshes only.
    for (const auto& t : w.tiles) {
        const float tileDist = Vector3Distance(t.centre, cam);
        for (uint16_t mesh : t.draw->meshes) {
            const float reach = VariantOfTreeMesh(mesh) < kFirstBush ? kTreeDrawDistance : kBushDrawDistance;
            if (tileDist > reach + kTreeTileSize) continue;
            auto& buf = w.bufs[mesh];
            const bool proto = TreeProtoOn() && TreeProtoVariant(VariantOfTreeMesh(mesh));
            const std::vector<float>& in = t.draw->inst[mesh];
            for (size_t k = 0; k + 7 < in.size(); k += 8) {
                const float x = (float)(in[k] - w.anchor.x), y = (float)(in[k + 1] - w.anchor.y), z = (float)(in[k + 2] - w.anchor.z);
                const float d2 = x * x + y * y + z * z;
                if (d2 > reach * reach) continue;
                const int lod = TreeLodForDistance(d2, nearD, proto);
                const float inst[8] = { x, y, z, in[k + 3], in[k + 4], in[k + 5], in[k + 6], in[k + 7] };
                // Casters: near the sun axis through the camera (the cascades' boxes are centred there and run along it);
                // without a sun direction yet, by distance from the camera.
                const float along = x * sun.x + y * sun.y + z * sun.z;
                const float perp2 = sunKnown ? std::max(0.0f, d2 - along * along) : d2;
                for (int s = 0; s < kTreeSets; ++s)
                    if (s == 0 || perp2 <= setReach[s] * setReach[s]) buf[s][lod].insert(buf[s][lod].end(), inst, inst + 8);
            }
        }
    }
}

// (#2133) The rebuild ran on the main thread: ~3 ms of sorting and ~3.8 ms of GL object churn every 40 m of camera
// movement at 2 km, 13-17 ms at 5 km. Now the main thread takes a snapshot of the tiles' shared instance blocks (a
// pointer copy each) and a job sorts; a later frame's update uploads the result (finishBatch). The batches lag the camera
// by a frame or two, inside the 40 m slack the near/far split and the shadow sets already allow.
void TreeSystem::startBatch(Vector3 camLocal) {
    PROFILE_SCOPE("trees: batch start");
    lastBatch = GetTime();
    batchDirty = false;
    EnsureVariantGpu();
    if (!batchWork) batchWork = std::make_shared<BatchWork>();
    BatchWork& w = *batchWork;
    w.done = false;
    w.anchor = DVec3(camLocal);
    w.sun = shadowSunLocal;
    w.nearD = batchNear = Trees_NearDistance();
    w.tiles.clear();
    const float range = std::max(kTreeDrawDistance, kBushDrawDistance) + kTreeTileSize;
    for (const auto& kv : tiles)
        if (kv.second.ready && Vector3Distance(kv.second.centre, camLocal) <= range) w.tiles.push_back({ kv.second.draw, kv.second.centre });
    auto job = batchWork;
    JobSystem::tagNext(JobTag::Trees);
    WorldJobs().submit(-1.0e9f, [job] { SortBatch(*job); job->done.store(true, std::memory_order_release); }); // ahead of every tile build
    batchInFlight = true;
}

void TreeSystem::finishBatch() {
    PROFILE_SCOPE("trees: batch upload");
    BatchWork& w = *batchWork;
    batchInFlight = false;
    anchor = w.anchor;
    drawnInstances = 0;
    const auto& bufs = w.bufs;
    // (#2133) The buffers and their VAOs live as long as the system: a rebuild refills them in place (orphaned, grown by
    // half when too small) instead of deleting and re-creating up to ~1,700 GL objects, ~3.8 ms a rebuild at 2 km.
    constexpr int stride = 8 * (int)sizeof(float);
    auto makeVao = [](unsigned int buffer, const VariantMesh& m) {
        const unsigned int va = rlLoadVertexArray();
        rlEnableVertexArray(va);
        rlEnableVertexBuffer(m.vboPos); rlSetVertexAttribute(0, 3, RL_FLOAT, false, 0, 0); rlEnableVertexAttribute(0);
        rlEnableVertexBuffer(m.vboNrm); rlSetVertexAttribute(1, 3, RL_FLOAT, false, 0, 0); rlEnableVertexAttribute(1);
        rlEnableVertexBuffer(m.vboCol); rlSetVertexAttribute(2, 4, RL_UNSIGNED_BYTE, true, 0, 0); rlEnableVertexAttribute(2);
        rlEnableVertexBuffer(buffer);
        rlSetVertexAttribute(10, 4, RL_FLOAT, false, stride, 0); rlEnableVertexAttribute(10); rlSetVertexAttributeDivisor(10, 1);
        rlSetVertexAttribute(11, 4, RL_FLOAT, false, stride, 4 * sizeof(float)); rlEnableVertexAttribute(11); rlSetVertexAttributeDivisor(11, 1);
        rlDisableVertexArray();
        rlDisableVertexBuffer();
        return va;
    };
    // Room for n instances in `buffer` (made on first use), then the data if any. True when the buffer is new.
    auto fill = [](unsigned int& buffer, int& capacity, const float* data, int n) {
        const bool made = !buffer;
        if (made) glGenBuffers(1, &buffer);
        glBindBuffer(GL_ARRAY_BUFFER, buffer);
        GpuMemTag gm_("trees"); // VRAM accounting (#302)
        if (n > capacity) capacity = std::max({ n, capacity + capacity / 2, 64 });
        glBufferData(GL_ARRAY_BUFFER, (GLsizeiptr)capacity * stride, nullptr, GL_DYNAMIC_DRAW); // orphan: no stall on the old one
        if (data && n) glBufferSubData(GL_ARRAY_BUFFER, 0, (GLsizeiptr)n * stride, data);
        glBindBuffer(GL_ARRAY_BUFFER, 0);
        return made;
    };
    for (int mesh = 0; mesh < kTreeMeshes; ++mesh) {
        const auto& buf = bufs[mesh];
        for (int s = 0; s < kTreeSets; ++s)
            for (int lod = 0; lod < kTreeLods; ++lod) {
                const int slot = mesh + lod * kTreeMeshes;
                const int n = (int)(buf[s][lod].size() / 8);
                count[s][slot] = n;
                if (!n) continue; // the buffer keeps its old contents; nothing draws it
                if (s == 0) drawnInstances += n;
                const VariantMesh& m = Variant(mesh, lod);
                if (fill(vbo[s][slot], capacity[s][slot], buf[s][lod].data(), n)) vao[s][slot] = makeVao(vbo[s][slot], m);
                // #292: room for the visible instances of this slot (the set's cull writes them, #5144), and a VAO on it.
                if (fill(culledVbo[s][slot], culledCapacity[s][slot], nullptr, n)) culledVao[s][slot] = makeVao(culledVbo[s][slot], m);
            }
    }
}

// #292: the main view's tree culling program (tree_cull.comp), loaded once; off with RAYLIBGAME_TREE_CULL=0.
namespace {
    ComputeProgram gTreeCull;
    int gTreeCullState = 0; // 0 untried, 1 ok, -1 unavailable
    GLint gTcN = -1, gTcCmd = -1, gTcModel = -1, gTcRadius = -1, gTcPlanes = -1;
    GLint gTcHizOn = -1, gTcHizTex = -1, gTcHizSize = -1, gTcHizLevels = -1, gTcPrevVP = -1, gTcPrevModel = -1, gTcCam = -1, gTcHizNear = -1; // (#2141)
    bool TreeCullReady() {
        if (gTreeCullState == 0) {
            const char* e = getenv("RAYLIBGAME_TREE_CULL");
            gTreeCullState = (e && e[0] == '0') || !Compute_Available() || !gTreeCull.load("resources/compute/tree_cull.comp") ? -1 : 1;
            if (gTreeCullState == 1) {
                const GLuint p = gTreeCull.id;
                gTcN = glGetUniformLocation(p, "n"); gTcCmd = glGetUniformLocation(p, "cmdIndex"); gTcModel = glGetUniformLocation(p, "model");
                gTcRadius = glGetUniformLocation(p, "radius"); gTcPlanes = glGetUniformLocation(p, "planes");
                gTcHizOn = glGetUniformLocation(p, "hizOn"); gTcHizTex = glGetUniformLocation(p, "hizTex");
                gTcHizSize = glGetUniformLocation(p, "hizSize"); gTcHizLevels = glGetUniformLocation(p, "hizLevels");
                gTcPrevVP = glGetUniformLocation(p, "prevViewProj"); gTcPrevModel = glGetUniformLocation(p, "prevModel");
                gTcCam = glGetUniformLocation(p, "camPos"); gTcHizNear = glGetUniformLocation(p, "hizNear");
            }
        }
        return gTreeCullState == 1;
    }
}

int TreeSystem::visibleInstances() const {
    if (!cmdBuf[0][cmdCur[0]]) return -1;
    GLuint cmds[kTreeLods * kTreeMeshes][4];
    glBindBuffer(GL_DRAW_INDIRECT_BUFFER, cmdBuf[0][cmdCur[0]]); // the slot the view's last cull wrote
    glGetBufferSubData(GL_DRAW_INDIRECT_BUFFER, 0, sizeof(cmds), cmds);
    glBindBuffer(GL_DRAW_INDIRECT_BUFFER, 0);
    int n = 0;
    for (int slot = 0; slot < kTreeLods * kTreeMeshes; ++slot) if (count[0][slot]) n += (int)cmds[slot][1];
    return n;
}

// (#5144) The shadow caster sets cull on the GPU too, against their cascade's light frustum: casters outside its box or
// past its clip planes were clipped after their vertex work. RAYLIBGAME_TREE_SHADOW_CULL=0: unculled (A/B).
static bool TreeShadowCullOn() { static const bool on = EnvFlagOr("RAYLIBGAME_TREE_SHADOW_CULL", true); return on; }

void TreeSystem::draw(const Planetoid& body, const RenderContext& ctx, int onlyLod, int set) {
    set = std::clamp(set, 0, kTreeSets - 1);
    if (!drawnInstances || !ctx.treeShader) return;
    const Matrix model = body.localModel(anchor, ctx.renderOrigin);
    rlSetUniformMatrix(ctx.treeModelLoc, model);
    const Vector3 c = (body.worldPos - ctx.renderOrigin).toFloat();
    const float occluder[4] = { c.x, c.y, c.z, std::max(0.0f, body.radius - 60.0f) * body.scale };
    rlSetUniform(ctx.treeOccluderLoc, occluder, RL_SHADER_UNIFORM_VEC4, 1);
    // #292: the main view culls on the GPU first (all slots), then draws each slot's visible instances indirectly.
    const bool gpuCull = ctx.frustum && TreeCullReady() && (set == 0 || TreeShadowCullOn());
    if (gpuCull) {
        constexpr int kCmds = kTreeLods * kTreeMeshes;
        GLuint cmds[kCmds][4];
        for (int slot = 0; slot < kCmds; ++slot) {
            const int mesh = slot % kTreeMeshes, lod = slot / kTreeMeshes;
            cmds[slot][0] = (GLuint)Variant(mesh, lod).vertexCount; cmds[slot][1] = 0; cmds[slot][2] = 0; cmds[slot][3] = 0;
        }
        GpuMemTag gm728_("trees"); // VRAM accounting (#302)
        // Two indirect buffers, one per cull: the previous cull's draws may still be queued reading the other, so writing
        // the zeroed commands (and the compute's counts) here never waits on them (Mesa stalled on the single buffer).
        cmdCur[set] ^= 1;
        unsigned int& cmd = cmdBuf[set][cmdCur[set]];
        if (!cmd) glGenBuffers(1, &cmd);
        glBindBuffer(GL_DRAW_INDIRECT_BUFFER, cmd);
        {
            PROFILE_SCOPE("trees: indirect cmds");
            glBufferData(GL_DRAW_INDIRECT_BUFFER, sizeof(cmds), nullptr, GL_DYNAMIC_DRAW); // orphan, as the batch buffers
            glBufferSubData(GL_DRAW_INDIRECT_BUFFER, 0, sizeof(cmds), cmds);
        }
        glBindBuffer(GL_DRAW_INDIRECT_BUFFER, 0);
        glUseProgram(gTreeCull.id);
        glUniformMatrix4fv(gTcModel, 1, GL_FALSE, MatrixToFloat(model));
        glUniform4fv(gTcPlanes, 6, (const float*)ctx.frustum->planes);
        // (#2141) Occlusion against last frame's Hi-Z pyramid (the terrain's, #134), with the placement these instances had
        // in that frame: the model then, moved by how far the anchor has moved since (a batch upload re-anchors them).
        // RAYLIBGAME_TREE_HIZ=0: off (A/Bs).
        static const bool hizAllowed = !(getenv("RAYLIBGAME_TREE_HIZ") && !EnvFlag("RAYLIBGAME_TREE_HIZ"));
        unsigned hizTex = 0; int hizW = 0, hizH = 0, hizLevels = 0; Matrix hizVP{};
        const bool hiz = set == 0 && hizAllowed && hizFrame >= 0 && SceneTarget_HiZFrame() == hizFrame && SceneTarget_HiZ(hizTex, hizW, hizH, hizLevels, hizVP);
        glUniform1i(gTcHizOn, hiz ? 1 : 0);
        constexpr int kHizUnit = 31; // its own unit: 7 (the terrain cull's) holds the near shadow cascade the tree draw samples
        if (hiz) {
            Matrix prev = hizModel;
            const Vector3 d = (anchor - hizAnchor).toFloat();
            prev.m12 += prev.m0 * d.x + prev.m4 * d.y + prev.m8 * d.z;
            prev.m13 += prev.m1 * d.x + prev.m5 * d.y + prev.m9 * d.z;
            prev.m14 += prev.m2 * d.x + prev.m6 * d.y + prev.m10 * d.z;
            glActiveTexture(GL_TEXTURE0 + kHizUnit);
            glBindTexture(GL_TEXTURE_2D, hizTex);
            glActiveTexture(GL_TEXTURE0);
            glUniform1i(gTcHizTex, kHizUnit);
            glUniform2f(gTcHizSize, (float)hizW, (float)hizH);
            glUniform1i(gTcHizLevels, hizLevels);
            glUniformMatrix4fv(gTcPrevVP, 1, GL_FALSE, MatrixToFloat(hizVP));
            glUniformMatrix4fv(gTcPrevModel, 1, GL_FALSE, MatrixToFloat(prev));
            glUniform3f(gTcCam, ctx.cameraPos.x, ctx.cameraPos.y, ctx.cameraPos.z);
            // As the terrain's (#910): last frame's depth was seen from another eye; near trees move most across the screen.
            static const float hizNear = getenv("RAYLIBGAME_HIZ_NEAR") ? (float)atof(getenv("RAYLIBGAME_HIZ_NEAR")) : 64.0f;
            glUniform1f(gTcHizNear, Taa::HiZGuard(hizNear, Vector3Distance(ctx.cameraPos, hizCam))); // (#4842)
        }
        if (set == 0 && hizFrame != SceneTarget_Frame()) { hizModel = model; hizAnchor = anchor; hizCam = ctx.cameraPos; hizFrame = SceneTarget_Frame(); }
        glBindBufferBase(GL_SHADER_STORAGE_BUFFER, 2, cmdBuf[set][cmdCur[set]]);
        for (int slot = 0; slot < kCmds; ++slot) {
            const int mesh = slot % kTreeMeshes, lod = slot / kTreeMeshes;
            if (!count[set][slot] || !culledVbo[set][slot] || (onlyLod >= 0 && lod != onlyLod)) continue;
            glBindBufferBase(GL_SHADER_STORAGE_BUFFER, 0, vbo[set][slot]);
            glBindBufferBase(GL_SHADER_STORAGE_BUFFER, 1, culledVbo[set][slot]);
            glUniform1ui(gTcN, (GLuint)count[set][slot]);
            glUniform1ui(gTcCmd, (GLuint)slot);
            // #745: the far-forest boost grows far trees up to 1.7x in trees.vs; pad the bound to match (RAYLIBGAME_FAR_FOREST=0: off).
            static const float farPad = [] { const char* e = getenv("RAYLIBGAME_FAR_FOREST"); return e && e[0] == '0' ? 1.0f : 1.7f; }(); // on by default (user, 2026-11-19); up to 1.7x
            glUniform1f(gTcRadius, CullReach(Variant(mesh, lod)) * farPad);
            glDispatchCompute((GLuint)((count[set][slot] + 63) / 64), 1, 1);
        }
        glMemoryBarrier(GL_COMMAND_BARRIER_BIT | GL_VERTEX_ATTRIB_ARRAY_BARRIER_BIT);
        if (hiz) { glActiveTexture(GL_TEXTURE0 + kHizUnit); glBindTexture(GL_TEXTURE_2D, 0); glActiveTexture(GL_TEXTURE0); }
        glUseProgram(ctx.treeShader->id);
    }
    for (int slot = 0; slot < kTreeLods * kTreeMeshes; ++slot) {
        if (!count[set][slot]) continue;
        const int mesh = slot % kTreeMeshes, lod = slot / kTreeMeshes, v = VariantOfTreeMesh(mesh);
        if (onlyLod >= 0 && lod != onlyLod) continue;
        const float fade = v < kFirstBush ? kTreeDrawDistance : kBushDrawDistance;
        rlSetUniform(ctx.treeFadeLoc, &fade, RL_SHADER_UNIFORM_FLOAT, 1);
        if (ctx.treeBarkLoc >= 0) {
            const Vector3 one = { 1.0f, 1.0f, 1.0f };
            const Vector3 bark = v < kFirstBush ? WoodSpeciesInfo(SpeciesOfVariant(v)).bark : one;
            const Vector3 leaf = v < kFirstBush ? WoodSpeciesInfo(SpeciesOfVariant(v)).leaf : one;
            rlSetUniform(ctx.treeBarkLoc, &bark, RL_SHADER_UNIFORM_VEC3, 1);
            rlSetUniform(ctx.treeLeafLoc, &leaf, RL_SHADER_UNIFORM_VEC3, 1);
        }
        {   // #1995: which texture (trees.fs foliageKind); locations per program (the shader hot-reloads)
            static unsigned int prog = 0;
            static GLint kindLoc = -1, offLoc = -1;
            if (prog != ctx.treeShader->id) {
                prog = ctx.treeShader->id;
                kindLoc = glGetUniformLocation(prog, "foliageKind");
                offLoc = glGetUniformLocation(prog, "foliageTexOff");
            }
            static const float texOff = getenv("RAYLIBGAME_FOLIAGE_TEX") && !EnvFlag("RAYLIBGAME_FOLIAGE_TEX") ? 1.0f : 0.0f;
            const float kind = v < kFirstBush ? (float)(int)WoodSpeciesInfo(SpeciesOfVariant(v)).texture : IsStoneVariant(v) ? 6.0f : 5.0f; // BarkTexture 0-4
            if (kindLoc >= 0) glUniform1f(kindLoc, kind);
            if (offLoc >= 0) glUniform1f(offLoc, texOff);
        }
        if (gpuCull && culledVao[set][slot]) {
            glBindVertexArray(culledVao[set][slot]);
            glBindBuffer(GL_DRAW_INDIRECT_BUFFER, cmdBuf[set][cmdCur[set]]);
            glDrawArraysIndirect(GL_TRIANGLES, (const void*)(size_t)(slot * 4 * sizeof(GLuint)));
            glBindBuffer(GL_DRAW_INDIRECT_BUFFER, 0);
            glBindVertexArray(0);
        } else {
            rlEnableVertexArray(vao[set][slot]);
            rlDrawVertexArrayInstanced(0, Variant(mesh, lod).vertexCount, count[set][slot]);
            rlDisableVertexArray();
        }
        if (ctx.drawCalls) ++*ctx.drawCalls;
    }
}

// The tile under a body-local direction and its neighbours, across cube-face seams too: sampled a
// little under a tile away in eight directions (the same face's i+-1, j+-1 missed the trees just
// over a seam, so you walked through them and could not chop them).
static void TilesAround(Vector3 dir, float radius, TreeTileKey out[9], int& n) {
    n = 0;
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(dir, fabsf(dir.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, dir);
    const float a = 0.9f * kTreeTileSize / radius;
    for (int di = -1; di <= 1; ++di)
        for (int dj = -1; dj <= 1; ++dj) {
            const TreeTileKey k = TreeTileOf(Vector3Normalize(Vector3Add(dir, Vector3Add(Vector3Scale(t1, di * a), Vector3Scale(t2, dj * a)))), radius);
            bool dup = false;
            for (int m = 0; m < n; ++m) dup |= out[m] == k;
            if (!dup) out[n++] = k;
        }
}

// (#893 tests) The scatter around `dir` as generated (no edits, removals or clearings), counted within `range` m of the
// ground point there: trees, bushes and loose stones. Builds the tiles itself (the tree system need not have them).
void Trees_CountScatter(const PlanetField& f, uint32_t seed, Vector3 dir, float range, int& trees, int& bushes, int& stones, TreeScatterStats* stats) {
    trees = bushes = stones = 0;
    const Vector3 d = Vector3Normalize(dir);
    const Vector3 at = Vector3Scale(d, f.radius + f.elevation(d));
    TreeTileKey keys[9]; int n = 0;
    TilesAround(d, f.radius, keys, n);
    const TerrainDeltas none;
    const PlantRemovals noRemovals;
    const std::vector<Vector4> noClearings;
    for (int k = 0; k < n; ++k) {
        TreeTile t;
        BuildTile(f, none, noRemovals, noClearings, 0.0, seed, keys[k], t, stats);
        for (const Plant& p : t.plants) {
            if (Vector3Distance(p.base, at) > range) continue;
            if (p.stone()) ++stones; else if (p.tree()) ++trees; else ++bushes;
        }
    }
}

void TreeSystem::trunksNear(Vector3 local, float range, std::vector<Trunk>& out) const {
    const float r = Vector3Length(local);
    if (r < 1.0f) return;
    TreeTileKey keys[9];
    int n = 0;
    TilesAround(Vector3Scale(local, 1.0f / r), radius, keys, n);
    for (int m = 0; m < n; ++m) {
        auto it = tiles.find(keys[m]);
        if (it == tiles.end() || !it->second.ready) continue;
        for (const Trunk& t : it->second.trunks)
            if (Vector3Distance(t.base, local) < range + t.height) out.push_back(t);
    }
}

void TreeSystem::plantsNear(Vector3 local, float range, std::vector<Plant>& out) const {
    const float r = Vector3Length(local);
    if (r < 1.0f) return;
    TreeTileKey keys[9];
    int n = 0;
    TilesAround(Vector3Scale(local, 1.0f / r), radius, keys, n);
    for (int m = 0; m < n; ++m) {
        auto it = tiles.find(keys[m]);
        if (it == tiles.end() || !it->second.ready) continue;
        for (const Plant& p : it->second.plants)
            if (Vector3Distance(p.base, local) < range) out.push_back(p);
    }
}

bool TreeSystem::findPlant(uint64_t id, Plant& out) const {
    auto it = tiles.find(TileOfPlant(id));
    if (it == tiles.end() || !it->second.ready) return false;
    for (const Plant& p : it->second.plants) if (p.id == id) { out = p; return true; }
    return false;
}

void TreeSystem::remove(uint64_t id, double when) {
    if (IsPlantedId(id)) {
        // (#4325) A planted tree has no regrowth: felling it deletes its record. The snapshot follows at once, so a build
        // already queued is redone without it.
        // bodyNetId is set by update(): before the first one, the body holding the record is found in the store. A planted id
        // has no body bits, so two bodies could hold the same id and the first match wins: a known limit, not handled here.
        uint64_t owner = bodyNetId;
        if (owner == 0)
            for (const auto& [b, rec] : gTreePlants.All()) if (rec.id == id) { owner = b; break; }
        if (gTreePlants.Remove(owner, id) && bodyNetId != 0) {
            // Only once the snapshot belongs to a body: before the first update() it is the empty one, and the first update()
            // must still read the store (plantedRev stays stale), or the body's other records stay invisible.
            auto left = std::make_shared<std::vector<PlantedTree>>(*planted);
            left->erase(std::remove_if(left->begin(), left->end(), [id](const PlantedTree& p) { return p.id == id; }), left->end());
            planted = left;
            plantedRev = gTreePlants.Revision();
        }
    } else {
        auto next = std::make_shared<PlantRemovals>(*removed);
        (*next)[id] = when >= 0.0 ? when : WorldTime();
        removed = next;
    }
    // Gone at once from the loaded tile (the next rebuild agrees), and its tile starts watching
    // for regrowth.
    auto it = tiles.find(TileOfPlant(id));
    if (it == tiles.end()) return;
    TreeTile& t = it->second;
    // (#3470) The loops read `cur`, not t.draw: replacing t.draw may free the old instances (no batch holds this tile), and
    // the outer loop went on reading their mesh list. An id is in one mesh only, so both loops end at the first hit.
    const auto cur = t.draw;
    [&] {
        for (uint16_t v : cur->meshes) // by mesh (#1995)
            for (size_t k = 0; k < cur->ids[v].size(); ++k)
                if (cur->ids[v][k] == id) {
                    // A new copy (#2133): a batch sort on a job may be reading the old one.
                    auto copy = std::make_shared<TreeTileInstances>(*cur);
                    copy->ids[v].erase(copy->ids[v].begin() + k);
                    copy->inst[v].erase(copy->inst[v].begin() + k * 8, copy->inst[v].begin() + k * 8 + 8);
                    t.draw = std::move(copy);
                    return;
                }
    }();
    t.plants.erase(std::remove_if(t.plants.begin(), t.plants.end(), [id](const Plant& p) { return p.id == id; }), t.plants.end());
    t.trunks.clear();
    for (const Plant& p : t.plants) if (p.tree()) t.trunks.push_back({ p.base, p.up, p.height, p.radius });
    if (!IsPlantedId(id)) t.regrowing = true;
    batchDirty = true;
    // A rebuild already queued was built with the old removals: it would bring the plant back (and,
    // not regrowing, keep it). Re-request so that result is dropped (stale version) for a fresh one.
    if (t.pending) request(it->first, t, 0.0f);
}

void TreeSystem::mergeRemovals(const std::vector<std::pair<uint64_t, double>>& list) {
    if (list.size() <= 8) { for (const auto& [id, t] : list) remove(id, t); return; }
    PlantRemovals next(*removed);
    for (const auto& [id, t] : list) next[id] = t;
    setRemovals(next);
}

void TreeSystem::setRemovals(const PlantRemovals& r) {
    removed = std::make_shared<PlantRemovals>(r);
    for (auto& kv : tiles) request(kv.first, kv.second, 0.0f);
}

bool TreeSystem::raycast(Vector3 o, Vector3 d, float maxDistance, PlantHit& best) const {
    const float r = Vector3Length(o);
    if (r < 1.0f) return false;
    TreeTileKey keys[9];
    int nk = 0;
    TilesAround(Vector3Scale(o, 1.0f / r), radius, keys, nk);
    bool found = false;
    best.distance = maxDistance;
    for (int m = 0; m < nk; ++m) {
            auto it = tiles.find(keys[m]);
            if (it == tiles.end() || !it->second.ready) continue;
            for (const Plant& p : it->second.plants) {
                if (!p.tree()) {
                    // Bushes and stones (#260): a vertical cylinder fitted to the variant's mesh (its height range and
                    // horizontal reach, at the plant's scale). The fixed capsule picked stones in the air above them and
                    // missed bush edges and tops.
                    const VariantBounds& vb = BoundsOf(p.variant);
                    const float R = vb.reach * p.scale * 0.85f, y0 = vb.minY * p.scale, y1 = vb.maxY * p.scale;
                    const Vector3 w = Vector3Subtract(o, p.base);
                    const float oy = Vector3DotProduct(w, p.up), dy = Vector3DotProduct(d, p.up);
                    const Vector3 oh = Vector3Subtract(w, Vector3Scale(p.up, oy)), dh = Vector3Subtract(d, Vector3Scale(p.up, dy));
                    float tIn = 0.0f, tOut = maxDistance;
                    const float a = Vector3DotProduct(dh, dh), b = Vector3DotProduct(oh, dh), c = Vector3DotProduct(oh, oh) - R * R;
                    if (a < 1e-8f) { if (c > 0.0f) continue; }                 // straight up/down: inside the circle or not
                    else {
                        const float disc = b * b - a * c;
                        if (disc < 0.0f) continue;
                        const float sq = sqrtf(disc);
                        tIn = std::max(tIn, (-b - sq) / a); tOut = std::min(tOut, (-b + sq) / a);
                    }
                    if (fabsf(dy) < 1e-8f) { if (oy < y0 || oy > y1) continue; }
                    else {
                        float ta = (y0 - oy) / dy, tb = (y1 - oy) / dy;
                        if (ta > tb) std::swap(ta, tb);
                        tIn = std::max(tIn, ta); tOut = std::min(tOut, tb);
                    }
                    if (tIn > tOut) continue;
                    if (tIn < best.distance) { best.distance = tIn; best.plant = p; found = true; }
                    continue;
                }
                // Closest approach between the ray and the plant's axis segment (trunk / bush core).
                const float pick = p.tree() ? std::max(p.radius, 0.35f) : p.radius;
                const Vector3 a = p.tree() ? p.base : Vector3Add(p.base, Vector3Scale(p.up, 0.2f * p.scale));
                const float len = p.tree() ? p.height * 0.8f : 0.6f * p.scale;
                const Vector3 w = Vector3Subtract(o, a);
                const float b = Vector3DotProduct(d, p.up), dd = Vector3DotProduct(d, w), e = Vector3DotProduct(p.up, w);
                const float den = 1.0f - b * b;
                float t = den > 1e-6f ? (b * e - dd) / den : 0.0f;          // along the ray
                t = std::clamp(t, 0.0f, maxDistance);
                const float s = std::clamp(e + b * t, 0.0f, len);           // along the axis
                const Vector3 pr = Vector3Add(o, Vector3Scale(d, t)), pa = Vector3Add(a, Vector3Scale(p.up, s));
                if (Vector3Distance(pr, pa) > pick) continue;
                if (t < best.distance) { best.distance = t; best.plant = p; found = true; }
            }
        }
    return found;
}

static float TreeCanopyImpl(Vector3 dir, float radius, float elevation, unsigned int seed, const PlanetField* field, const float* known) {
    const float lat = fabsf(dir.y);
    if (lat > 0.86f || elevation < 4.0f || elevation > 900.0f) return 0.0f;
    const float edge = std::min(Smooth(4.0f, 12.0f, elevation), 1.0f - Smooth(800.0f, 900.0f, elevation));
    // The biome's tree factor (Plan 5 B); without a field, the old latitude rule.
    BiomeFlora fl{};
    if (field) { // the variant's flora (#1978), as BuildTile (without its border dither)
        const int vid = known ? field->variantAtKnown(dir, elevation, PlanetField::Climate{ known[0], known[1] }, known[2]) : field->variantAt(dir, elevation);
        const BiomeVariantTable& vt = BiomeVariants();
        fl = vid >= 0 && vid < (int)vt.defs.size() ? FloraOf(vt.defs[vid].type, &vt.defs[vid]) : FloraOf(field->biomeAt(dir, elevation));
    }
    if (field && fl.cover > 0.0f) return std::max(Smooth(0.04f, 0.3f, fl.cover), Smooth(0.04f, 0.3f, TreeChanceFromForest(Forest(Vector3Scale(dir, radius), seed), fl.trees))) * edge;
    const float trees = field ? fl.trees : (lat < 0.6f ? 1.3f - 0.3f * Smooth(0.2f, 0.4f, lat) : 1.0f - 0.55f * (lat - 0.6f) / 0.26f);
    return Smooth(0.04f, 0.3f, TreeChanceFromForest(Forest(Vector3Scale(dir, radius), seed), trees)) * edge; // forest presence
}

float TreeCanopy(Vector3 dir, float radius, float elevation, unsigned int seed, const PlanetField* field) { return TreeCanopyImpl(dir, radius, elevation, seed, field, nullptr); }

float TreeCanopy(Vector3 dir, float radius, float elevation, unsigned int seed, const PlanetField* field, float temp, float moist, float jitter) {
    const float known[3] = { temp, moist, jitter };
    return TreeCanopyImpl(dir, radius, elevation, seed, field, known);
}

// (#1856 M20) Whether a clearing reaches a tile: built or not - one still building has no centre yet (its key's is used),
// and its build captured the clearings as they were (it must be asked again, or its trees grow inside the new one).
bool TreeClearingReaches(const TreeTileKey& key, const TreeTile& tile, float planetRadius, Vector3 c, float r) {
    const bool hasCentre = tile.centre.x != 0.0f || tile.centre.y != 0.0f || tile.centre.z != 0.0f;
    const Vector3 centre = hasCentre ? tile.centre : Vector3Scale(TreeTileCentreDir(key, planetRadius), planetRadius);
    return Vector3Distance(centre, c) < r + kTreeTileSize;
}

void TreeSystem::addClearing(Vector3 c, float r) {
    for (const Vector4& h : *clearings) if (h.x == c.x && h.y == c.y && h.z == c.z && h.w == r) return; // (#5697) asked again
    auto next = std::make_shared<std::vector<Vector4>>(*clearings);
    next->push_back({ c.x, c.y, c.z, r });
    clearings = next;
    for (auto& kv : tiles)
        if (TreeClearingReaches(kv.first, kv.second, radius, c, r)) request(kv.first, kv.second, 0.0f);
}

void TreeSystem::removeClearing(Vector3 c, float r) {
    auto next = std::make_shared<std::vector<Vector4>>(*clearings);
    const auto end = std::remove_if(next->begin(), next->end(), [&](const Vector4& h) { return h.x == c.x && h.y == c.y && h.z == c.z && h.w == r; });
    if (end == next->end()) return;
    next->erase(end, next->end());
    clearings = next;
    for (auto& kv : tiles)
        if (TreeClearingReaches(kv.first, kv.second, radius, c, r)) request(kv.first, kv.second, 0.0f);
}

bool TreeSystem::nearestPlant(Vector3 local, float range, bool tree, Plant& out, bool stone, int sizeClass) const {
    float best = range;
    bool found = false;
    for (const auto& kv : tiles) {
        if (!kv.second.ready || Vector3Distance(kv.second.centre, local) > range + kTreeTileSize) continue;
        for (const Plant& p : kv.second.plants) {
            if (p.tree() != tree || p.stone() != stone || (sizeClass >= 0 && (!p.tree() || SizeClassOfVariant(p.variant) != sizeClass))) continue;
            const float d = Vector3Distance(p.base, local);
            if (d < best) { best = d; out = p; found = true; }
        }
    }
    return found;
}

void TreeSystem::speciesCounts(Vector3 local, float range, int out[(int)WoodSpecies::Count], int* classes) const {
    for (int s = 0; s < (int)WoodSpecies::Count; ++s) out[s] = 0;
    if (classes) for (int c = 0; c < kTreeClasses; ++c) classes[c] = 0;
    for (const auto& kv : tiles) {
        const TreeTile& t = kv.second;
        if (!t.ready) continue;
        for (int mesh = 0; mesh < kFirstBush * kTreeForms; ++mesh) { const int v = VariantOfTreeMesh(mesh); const auto& in = t.draw->inst[mesh];
            for (size_t k = 0; k + 7 < in.size(); k += 8)
                if (Vector3Distance({ in[k], in[k + 1], in[k + 2] }, local) < range) { ++out[(int)SpeciesOfVariant(v)]; if (classes) ++classes[SizeClassOfVariant(v)]; } }
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
// (#1856 M20) A clearing reaches a tile still building (no centre yet: its key's is used), not only built ones.
TEST(Trees, GrowScanRunsOncePerWorldSecond) {
    double last = -1e30;
    int scans = 0;
    for (int frame = 0; frame < 600; ++frame) scans += TreeGrowScanDue(100.0 + frame / 60.0, last) ? 1 : 0; // 10 s at 60 fps
    EXPECT_GE(scans, 9); // (frame times do not land exactly on whole seconds)
    EXPECT_LE(scans, 10);
    EXPECT_TRUE(TreeGrowScanDue(5.0, last)); // the clock went back (a load)
    EXPECT_FALSE(TreeGrowScanDue(5.5, last));
}

TEST(Trees, ClearingReachesATileStillBuilding) {
    const float R = 60000.0f;
    const TreeTileKey key{ 0, 5, 5 };
    const Vector3 at = Vector3Scale(TreeTileCentreDir(key, R), R);
    TreeTile building; // ready false, centre zero: its first build is pending
    EXPECT_TRUE(TreeClearingReaches(key, building, R, Vector3Add(at, { 10.0f, 0.0f, 0.0f }), 20.0f));
    EXPECT_FALSE(TreeClearingReaches(key, building, R, Vector3Scale(at, -1.0f), 20.0f)); // the far side of the planet
    TreeTile built; built.ready = true; built.centre = at;
    EXPECT_TRUE(TreeClearingReaches(key, built, R, at, 5.0f));
}

// (#1936) A dense cell scales trees and bushes down so the stone band keeps its share; a sparse cell is unchanged.
TEST(Trees, ScatterKeepsStoneShare) {
    float pT = 0.9f, pB = 0.3f; // dense jungle odds, pTree + pBush > 1 - pStone
    const float pS = 0.05f;
    ScatterBands(pT, pB, pS);
    EXPECT_LE(pT + pB + pS, 1.0f + 1e-6f); // the bands now fit the roll
    EXPECT_GT(pT, 0.0f); EXPECT_GT(pB, 0.0f);
    EXPECT_NEAR(pT / pB, 3.0f, 1e-4f);     // proportional: tree:bush ratio kept
    float sT = 0.2f, sB = 0.1f;            // sparse: unchanged
    ScatterBands(sT, sB, pS);
    EXPECT_FLOAT_EQ(sT, 0.2f); EXPECT_FLOAT_EQ(sB, 0.1f);
    float bT = 0.6f, bB = 0.35f;           // boundary, exactly 1 - pStone: unchanged
    ScatterBands(bT, bB, pS);
    EXPECT_FLOAT_EQ(bT, 0.6f); EXPECT_FLOAT_EQ(bB, 0.35f);
}

// (#3256) Plant existence is the generated world's: a rock mined away re-seats the tile but never adds a plant.
TEST(Trees, EditedBuildNeverAddsAPlant) {
    PlanetField f(42u, 60000.0f, false);
    const TerrainDeltas none;
    // Pinned (#3256): a tile key and a rock point ~2 m above its ground, inside a tor or a boulder.
    const TreeTileKey key{ 0, 1, 0 };
    const Vector3 rock{ 36092.9453f, -32598.9902f, -35677.2031f };
    const PlantRemovals noRemovals;
    const std::vector<Vector4> noClearings;
    TreeTile before, after;
    TreeScatterStats stats;
    BuildTile(f, none, noRemovals, noClearings, 0.0, 42u, key, before, &stats);
    EXPECT_GT(stats.candidates, 0); // the tile has candidates the generated world rejects
    TerrainDeltasBuilder b(none);
    TerrainEdit carve{}; carve.carve = true; carve.center = rock; carve.radius = 6.0f;
    b.apply(carve, f);
    const auto carved = b.finish();
    EXPECT_LT(f.density(rock, carved.get(), 1.0f), ISO_LEVEL); // the carve leaves air where the rock stood
    BuildTile(f, *carved, noRemovals, noClearings, 0.0, 42u, key, after);
    for (const Plant& p : after.plants) {
        bool known = false;
        for (const Plant& q : before.plants) known |= q.id == p.id;
        EXPECT_TRUE(known) << "mining the rock must not make a plant appear (#3256): id " << p.id;
    }
}

// (#1995) Every mesh is built; a variant's forms are different trees; each species grows with its size class (sapling <
// young < mature < old, mean over the forms); trees have a trunk to collide with and chop, bushes none.
TEST(Trees, FormsAndSizeClasses) {
    if (!TreeFormsOn()) GTEST_SKIP() << "RAYLIBGAME_TREE_FORMS=0";
    for (int mesh = 0; mesh < kTreeMeshes; ++mesh) {
        EXPECT_GT(Variant(mesh, 0).vertexCount, 0) << mesh;
        EXPECT_GT(Variant(mesh, 2).vertexCount, 0) << mesh;
    }
    for (int v = 0; v < kTreeVariants; ++v) {
        if (IsStoneVariant(v)) continue;
        const VariantMesh &a = Variant(TreeMeshOf(v, 0)), &b = Variant(TreeMeshOf(v, 1)), &c = Variant(TreeMeshOf(v, 2));
        EXPECT_TRUE(a.pos != b.pos && b.pos != c.pos && a.pos != c.pos) << "variant " << v << ": forms are clones";
        if (v < kFirstBush) { EXPECT_GT(a.trunkRadius, 0.0f) << v; EXPECT_GT(a.trunkHeight, 0.5f) << v; }
        else EXPECT_EQ(a.trunkRadius, 0.0f) << v;
    }
    for (int sp = 0; sp < (int)WoodSpecies::Count; ++sp) {
        float prev = 0.0f;
        for (int cls = 0; cls < kTreeClasses; ++cls) {
            float h = 0.0f;
            for (int form = 0; form < kTreeForms; ++form) h += Variant(TreeMeshOf(sp * kTreeClasses + cls, form)).trunkHeight / kTreeForms;
            EXPECT_GT(h, prev) << WoodSpeciesInfo((WoodSpecies)sp).name << " class " << cls;
            prev = h;
        }
    }
}

// (#4838) Near and far are built for every mesh, the middle level only for the prototype variants with the switch on;
// pos/nrm/col agree with vertexCount.
TEST(Trees, MiddleAndFarLodsBuilt) {
    for (int mesh = 0; mesh < kTreeMeshes; ++mesh) {
        EXPECT_GT(Variant(mesh, 0).vertexCount, 0) << mesh;
        EXPECT_EQ(Variant(mesh, 1).vertexCount > 0, TreeProtoOn() && TreeProtoVariant(VariantOfTreeMesh(mesh))) << mesh;
        EXPECT_GT(Variant(mesh, 2).vertexCount, 0) << mesh;
        for (int lod = 0; lod < kTreeLods; ++lod) {
            const VariantMesh& m = Variant(mesh, lod);
            EXPECT_EQ(m.vertexCount, (int)(m.pos.size() / 3)) << "mesh " << mesh << " lod " << lod;
            EXPECT_EQ(m.pos.size(), m.nrm.size()) << "mesh " << mesh << " lod " << lod;
            EXPECT_EQ(m.col.size(), (size_t)m.vertexCount * 4) << "mesh " << mesh << " lod " << lod;
        }
    }
}

// (#4838) The LOD pick at its boundaries, and which variants the prototype replaces.
TEST(Trees, ProtoLodPickAndVariants) {
    const float n = kTreeProtoNearDistance * kTreeProtoNearDistance, f = kTreeNearDistance * kTreeNearDistance;
    EXPECT_EQ(n, 150.0f * 150.0f);
    EXPECT_EQ(f, 400.0f * 400.0f);
    auto pick = [](float d2, bool proto) { return TreeLodForDistance(d2, kTreeNearDistance, proto); };
    EXPECT_EQ(pick(n - 1.0f, true), 0);
    EXPECT_EQ(pick(n, true), 1);
    EXPECT_EQ(pick(f - 1.0f, true), 1);
    EXPECT_EQ(pick(f, true), 2);
    // Switch off (or another variant): full inside the near distance, far from it on, as before.
    EXPECT_EQ(pick(n - 1.0f, false), 0);
    EXPECT_EQ(pick(n, false), 0);
    EXPECT_EQ(pick(f - 1.0f, false), 0);
    EXPECT_EQ(pick(f, false), 2);
    // A near distance under 150 m (the setting, RAYLIBGAME_TREE_NEAR=0) wins: no middle level.
    EXPECT_EQ(TreeLodForDistance(99.0f * 99.0f, 100.0f, true), 0);
    EXPECT_EQ(TreeLodForDistance(100.0f * 100.0f, 100.0f, true), 2);
    EXPECT_EQ(TreeLodForDistance(0.0f, 0.0f, true), 2);
    for (int v = 0; v < kTreeVariants; ++v) EXPECT_EQ(TreeProtoVariant(v), v == 2 || v == 14) << v;
}

// (#4838) The prototype's near and middle meshes stand as tall and reach as far as today's mesh of the same variant and form
// (within 3%), with today's trunk record, inside the triangle budgets; today's far mesh is kept.
TEST(Trees, ProtoMatchesTodaysSize) {
    for (int v : { 2, 14 })
        for (int form = 0; form < kTreeForms; ++form) {
            const int mesh = TreeMeshOf(v, form);
            VariantMesh nearMesh = Variant(mesh, 0), midMesh = Variant(mesh, 1), farMesh = Variant(mesh, 2);
            TreeExtent today = gProtoToday[mesh];
            if (!TreeProtoOn()) {
                today = MeshExtent(Variant(mesh, 0));
                TreeProtoMeshes(Variant(mesh, 0), v, form, nearMesh, midMesh, farMesh);
            }
            ASSERT_GT(today.top, 0.0f);
            EXPECT_EQ(nearMesh.trunkRadius, Variant(mesh, 0).trunkRadius);
            EXPECT_EQ(nearMesh.trunkHeight, Variant(mesh, 0).trunkHeight);
            auto check = [&](const char* name, const VariantMesh& m, float tol) {
                const TreeExtent e = MeshExtent(m);
                printf("v%d form%d %-10s tris %4zu top %5.2f reach %5.2f (today %5.2f %5.2f)\n", v, form, name, m.pos.size() / 9, e.top, e.reach, today.top, today.reach);
                EXPECT_NEAR(e.top, today.top, tol * today.top) << name << " v" << v << " form " << form;
                EXPECT_NEAR(e.reach, today.reach, tol * today.reach) << name << " v" << v << " form " << form;
            };
            check("proto-near", nearMesh, 0.03f);
            check("proto-mid", midMesh, 0.03f);
            check("proto-far", farMesh, 0.03f);
            EXPECT_LE(nearMesh.pos.size() / 9, 600u);
            EXPECT_LE(midMesh.pos.size() / 9, 150u);
            EXPECT_LE(farMesh.pos.size() / 9, 150u);
        }
}

// (#1995 phase 4) Every far mesh stands in for its full mesh: cheap (at most 180 vertices, and no more than the
// full mesh), as tall as it (top within 15%), and no wider (reach within 115%: fronds and lathes overshoot the 90th
// percentile a little).
TEST(Trees, FarMeshesFitTheirTree) {
    auto extent = [](const VariantMesh& m, float& top, float& reach) {
        top = -1e9f; reach = 0.0f;
        for (size_t i = 0; i + 2 < m.pos.size(); i += 3) {
            top = std::max(top, m.pos[i + 1]);
            reach = std::max(reach, sqrtf(m.pos[i] * m.pos[i] + m.pos[i + 2] * m.pos[i + 2]));
        }
    };
    for (int mesh = 0; mesh < kTreeMeshes; ++mesh) {
        const int v = VariantOfTreeMesh(mesh);
        if (IsStoneVariant(v)) continue; // the stones' far mesh is their full one
        const VariantMesh &full = Variant(mesh, 0), &far = Variant(mesh, 2);
        float fullTop, fullReach, farTop, farReach;
        extent(full, fullTop, fullReach);
        extent(far, farTop, farReach);
        EXPECT_LE(far.vertexCount, 180) << "mesh " << mesh;
        EXPECT_LE(far.vertexCount, full.vertexCount) << "mesh " << mesh;
        EXPECT_NEAR(farTop, fullTop, 0.15f * fullTop) << "mesh " << mesh;
        EXPECT_LE(farReach, 1.25f * fullReach) << "mesh " << mesh;
    }
}

// (#1995 phase 3) The small flora's size classes grow (height and reach, over the forms) for every bush kind and the
// stones; a boulder stands taller than a man; a positive shift moves the mix to the big classes; biomes.txt's keys parse.
TEST(Trees, SmallFloraSizeClasses) {
    auto extent = [](int v, float& top, float& reach) {
        top = reach = 0.0f;
        for (int form = 0; form < kTreeForms; ++form) {
            const VariantMesh& m = Variant(TreeMeshOf(v, form));
            for (size_t i = 0; i + 2 < m.pos.size(); i += 3) {
                top = std::max(top, m.pos[i + 1]);
                reach = std::max(reach, sqrtf(m.pos[i] * m.pos[i] + m.pos[i + 2] * m.pos[i + 2]));
            }
        }
    };
    for (int kind = 0; kind <= kBushKinds; ++kind) { // kBushKinds: the stones
        float prevTop = 0.0f, prevReach = 0.0f;
        for (int cls = 0; cls < kSmallFloraClasses; ++cls) {
            const int v = kind < kBushKinds ? BushVariant(kind, cls) : kFirstStone + cls;
            EXPECT_EQ(kind < kBushKinds ? !IsStoneVariant(v) : IsStoneVariant(v), true) << v;
            EXPECT_EQ(SmallFloraClassOfVariant(v), cls) << v;
            float top, reach;
            extent(v, top, reach);
            EXPECT_GT(top, prevTop) << "kind " << kind << " class " << cls;
            EXPECT_GT(reach, prevReach) << "kind " << kind << " class " << cls;
            prevTop = top; prevReach = reach;
        }
        if (kind == kBushKinds) EXPECT_GT(prevTop, 1.9f) << "a boulder is taller than a man";
    }
    auto share = [](float shift, int cls) {
        int n = 0;
        for (int i = 0; i < 1000; ++i) n += SmallFloraSizeClass(shift, 0.5f, (i + 0.5f) / 1000.0f) == cls;
        return n / 1000.0f;
    };
    EXPECT_NEAR(share(0.0f, 1), 0.42f, 0.03f);
    EXPECT_GT(share(1.0f, 3), 2.0f * share(0.0f, 3));
    EXPECT_GT(share(-1.0f, 0), share(0.0f, 0));
    BiomeVariantTable t;
    std::string err;
    std::string all;
    for (int b = 0; b < (int)Biome::Count; ++b) { std::string n = BiomeName((Biome)b); for (char& ch : n) ch = (char)tolower((unsigned char)ch); all += "variant " + n + ".base\n"; }
    ASSERT_TRUE(BiomeVariants_Parse(all + "variant forest.thicket\n  sizes 0.8 - -0.5\n  shrubs 1 0 2\n", t, &err)) << err;
    const BiomeVariantDef& d = t.defs[t.find("forest.thicket")];
    EXPECT_FLOAT_EQ(d.bushSize, 0.8f); EXPECT_FLOAT_EQ(d.stoneSize, 0.0f); EXPECT_FLOAT_EQ(d.grassSize, -0.5f);
    EXPECT_FLOAT_EQ(d.shrubs[2], 2.0f);
    EXPECT_FALSE(BiomeVariants_Parse(all + "variant forest.x\n  sizes 1 2\n", t, &err));
    EXPECT_FALSE(BiomeVariants_Parse(all + "variant forest.x\n  shrubs 0 0 0\n", t, &err));
    EXPECT_FALSE(BiomeVariants_Parse(all + "variant forest.x\n  sizes 3 0 0\n", t, &err));
}

// (#1995 phase 2) trees.txt parses and names every species; bad lines are errors; each species' log is a real item name.
TEST(Trees, SpeciesDataFile) {
    std::ifstream f("resources/data/trees.txt", std::ios::binary);
    ASSERT_TRUE(f) << "resources/data/trees.txt (tests run from the repo root)";
    std::stringstream ss;
    ss << f.rdbuf();
    WoodSpeciesDef d[kWoodSpecies];
    WoodSpeciesDefaults(d);
    std::string err;
    ASSERT_TRUE(WoodSpecies_Parse(ss.str(), d, &err)) << err;
    for (int i = 0; i < kWoodSpecies; ++i) {
        EXPECT_EQ(d[i].name, kWoodSpeciesNames[i]);
        EXPECT_NE(ss.str().find("species " + d[i].name), std::string::npos) << d[i].name << " has no block";
        EXPECT_EQ(d[i].log.substr(d[i].log.size() - 4), "_log") << d[i].name;
    }
    EXPECT_EQ(d[(int)WoodSpecies::Birch].texture, BarkTexture::Birch);
    EXPECT_EQ(d[(int)WoodSpecies::Palm].texture, BarkTexture::Rings);
    EXPECT_FALSE(WoodSpecies_Parse("species fungus\n", d, &err));
    EXPECT_FALSE(WoodSpecies_Parse("log oak_log\n", d, &err));                  // before any species
    EXPECT_FALSE(WoodSpecies_Parse("species oak\n  bark 1 1\n", d, &err));      // two numbers
    EXPECT_FALSE(WoodSpecies_Parse("species oak\n  texture bumpy\n", d, &err));
    EXPECT_FALSE(WoodSpecies_Parse("species oak\n  size 1 2\n", d, &err));      // extra
    EXPECT_FALSE(WoodSpecies_Parse("species oak\n  giant 0\n", d, &err));
    EXPECT_NE(err.find("trees.txt:2"), std::string::npos) << err;
    EXPECT_TRUE(WoodSpecies_Parse("species oak\n  giant 3\n", d, &err)) << err;
    EXPECT_EQ(d[(int)WoodSpecies::Oak].giant, 3.0f);
}

// (#3256) An edit that removes the ground under a plant's root makes it fall: TreeUndermined is false
// on the generated world and true once a carve leaves air at one of the two root depths.
TEST(Trees, EditsThatDigOutARootUndermineThePlant) {
    PlanetField f(42u, 60000.0f, false);
    const TerrainDeltas none;
    const float R = f.radius;
    // A direction whose ground point is generated-solid 1 m and 4 m below it.
    Vector3 dir{ 0, 0, 0 };
    Vector3 base{ 0, 0, 0 };
    bool found = false;
    for (int i = 0; i < 360 && !found; ++i)
        for (int j = 0; j < 180 && !found; ++j) {
            const float a = -PI + (i + 0.5f) * (2.0f * PI / 360.0f);
            const float b = -0.5f * PI + (j + 0.5f) * (PI / 180.0f);
            const Vector3 d = { cosf(b) * cosf(a), sinf(b), cosf(b) * sinf(a) };
            const Vector3 bs = Vector3Scale(d, R + f.elevation(d));
            if (f.density(Vector3Subtract(bs, Vector3Scale(d, 1.0f)), nullptr) >= ISO_LEVEL &&
                f.density(Vector3Subtract(bs, Vector3Scale(d, 4.0f)), nullptr) >= ISO_LEVEL) {
                dir = d; base = bs; found = true;
            }
        }
    ASSERT_TRUE(found) << "no solid-root direction on this planet";
    Plant p{}; p.base = base; p.up = dir; p.variant = 0;
    EXPECT_FALSE(TreeUndermined(f, none, p));
    TerrainDeltasBuilder b(none);
    TerrainEdit e{}; e.carve = true; e.radius = 3.0f;
    e.center = Vector3Subtract(base, Vector3Scale(dir, 2.5f));
    b.apply(e, f);
    EXPECT_TRUE(TreeUndermined(f, *b.finish(), p));
}
// (#4325 S2) A planted tree's id names its tile and 1 m cell; the tile rebuild merges the record and grows the tree from a
// sapling (0.15) to full size over kRegrowTime; no record, no tree; a record on another tile is not drawn here.
TEST(Trees, PlantedRecordGrowsInItsTile) {
    PlanetField f(42u, 60000.0f, false);
    const TerrainDeltas none;
    const float R = f.radius;
    Vector3 at{ 0, 0, 0 }, dirAt{ 0, 0, 0 };
    uint64_t id = 0; Vector3 ground{};
    bool found = false;
    for (int i = 0; i < 360 && !found; ++i)
        for (int j = 0; j < 180 && !found; ++j) {
            const float a = -PI + (i + 0.5f) * (2.0f * PI / 360.0f);
            const float b = -0.5f * PI + (j + 0.5f) * (PI / 180.0f);
            const Vector3 d = { cosf(b) * cosf(a), sinf(b), cosf(b) * sinf(a) };
            if (f.elevation(d) < 20.0f) continue;
            const Vector3 p = Vector3Scale(d, R + f.elevation(d));
            if (PlantedLocate(f, none, p, id, ground)) { at = p; dirAt = d; found = true; }
        }
    ASSERT_TRUE(found) << "no land with ground on this planet";
    EXPECT_TRUE(IsPlantedId(id));
    const TreeTileKey key = TreeTileOf(dirAt, R);
    EXPECT_TRUE(TileOfPlant(id) == key) << "the id names the tile the spot is in";
    EXPECT_LT(Vector3Distance(ground, at), 6.0f); // the cell's ground is within a few metres of the point
    uint64_t again = 0; Vector3 g2{};
    EXPECT_TRUE(PlantedLocate(f, none, ground, again, g2) && again == id) << "a point on the ground lands in the same cell";
    const PlantRemovals noRemovals;
    const std::vector<Vector4> noClearings;
    const int variant = (int)WoodSpecies::Oak * kTreeClasses + 1;
    const std::vector<PlantedTree> recs = { { id, variant, 0.0 } };
    auto planted = [&](double now, const std::vector<PlantedTree>* r, float& scale, bool& regrowing) {
        TreeTile t;
        BuildTile(f, none, noRemovals, noClearings, now, 42u, key, t, nullptr, r);
        regrowing = t.regrowing;
        for (const Plant& p : t.plants) if (p.id == id) { scale = p.scale; return true; }
        return false;
    };
    float s0 = 0, s1 = 0, s2 = 0, s3 = 0; bool r0 = false, r1 = false, r2 = false, r3 = false;
    EXPECT_FALSE(planted(600.0, nullptr, s0, r0)) << "no record, no tree";
    ASSERT_TRUE(planted(0.0, &recs, s0, r0));
    ASSERT_TRUE(planted(600.0, &recs, s1, r1));
    ASSERT_TRUE(planted(1200.0, &recs, s2, r2));
    ASSERT_TRUE(planted(5000.0, &recs, s3, r3));
    EXPECT_NEAR(s1 / s0, 0.5f / 0.15f, 1e-3f) << "half grown after kRegrowTime / 2";
    EXPECT_NEAR(s2, s3, 1e-5f) << "full size from kRegrowTime on";
    EXPECT_NEAR(s1 / s2, 0.5f, 1e-3f);
    EXPECT_TRUE(r0 && r1) << "growing: the tile is rebuilt now and then";
    EXPECT_FALSE(r2 || r3) << "grown: it stops";
    Plant fullP{};
    {
        TreeTile t; BuildTile(f, none, noRemovals, noClearings, 5000.0, 42u, key, t, nullptr, &recs);
        for (const Plant& p : t.plants) if (p.id == id) fullP = p;
        EXPECT_TRUE(fullP.tree());
        EXPECT_EQ(SpeciesOfVariant(fullP.variant), WoodSpecies::Oak);
        EXPECT_LT(Vector3Distance(fullP.base, ground), 0.5f);
    }
    std::vector<PlantedTree> other = { { id ^ (1ull << 20), variant, 0.0 } }; // another tile's j: not this tile's
    EXPECT_FALSE(planted(5000.0, &other, s0, r0));
}

// (#164) A giant is stored as an ordinary planted record, stands full grown at its species' scale times `giant`, and a
// clearing over it removes the wild plants but not it.
TEST(Trees, GiantStandsFullGrownInsideAClearing) {
    PlanetField f(42u, 60000.0f, false);
    const TerrainDeltas none;
    const float R = f.radius;
    Vector3 at{}, ground{};
    uint64_t id = 0;
    bool found = false;
    for (int i = 0; i < 360 && !found; ++i) {
        const float a = -PI + (i + 0.5f) * (2.0f * PI / 360.0f);
        const Vector3 d = { cosf(a), 0.0f, sinf(a) };
        if (f.elevation(d) < 20.0f) continue;
        at = Vector3Scale(d, R + f.elevation(d));
        found = PlantedLocate(f, none, at, id, ground);
    }
    ASSERT_TRUE(found);
    TreePlants_Reset();
    EXPECT_FALSE(Trees_PlantGiant(7, f, none, Vector3{ 0, 0, 0 }, WoodSpecies::Oak));
    ASSERT_TRUE(Trees_PlantGiant(7, f, none, at, WoodSpecies::Oak));
    EXPECT_TRUE(Trees_PlantGiant(7, f, none, at, WoodSpecies::Oak)) << "the same giant again";
    EXPECT_FALSE(Trees_PlantGiant(7, f, none, at, WoodSpecies::Pine)) << "the cell is taken";
    ASSERT_EQ(gTreePlants.Count(), 1u);
    const std::vector<PlantedTree> recs = gTreePlants.OnBody(7);
    EXPECT_EQ(recs[0].id, id);
    EXPECT_TRUE(IsGiantVariant(recs[0].variant));
    const std::vector<Vector4> clearing = { { ground.x, ground.y, ground.z, 200.0f } };
    TreeTile t;
    BuildTile(f, none, PlantRemovals{}, clearing, recs[0].plantedAt, 42u, TreeTileOf(Vector3Normalize(at), R), t, nullptr, &recs);
    ASSERT_EQ(t.plants.size(), 1u) << "the clearing took every wild plant and left the giant";
    const Plant& p = t.plants[0];
    EXPECT_EQ(p.id, id);
    EXPECT_EQ(p.variant, (int)WoodSpecies::Oak * kTreeClasses + kTreeClasses - 1);
    const WoodSpeciesDef& oak = WoodSpeciesInfo(WoodSpecies::Oak);
    EXPECT_GE(p.scale, 0.9f * oak.size * oak.giant);
    EXPECT_LE(p.scale, 1.1f * oak.size * oak.giant);
    EXPECT_FALSE(t.regrowing) << "full grown at once";
    ASSERT_EQ(t.trunks.size(), 1u);
    printf("giant oak: height %.1f m, trunk radius %.2f m, %.0f chop size\n", p.height, p.radius, p.chopSize());
    TreePlants_Reset();
}

// (#4325) The spacing check sees stored records, not just built tiles.
TEST(Trees, PlantedSpacingRefusesCloseSecondPlant) {
    PlanetField f(42u, 60000.0f, false);
    const TerrainDeltas none;
    const float R = f.radius;
    uint64_t id = 0; Vector3 ground{};
    bool found = false;
    for (int i = 0; i < 360 && !found; ++i) {
        const float a = -PI + (i + 0.5f) * (2.0f * PI / 360.0f);
        const Vector3 d = { cosf(a), 0.0f, sinf(a) };
        if (f.elevation(d) < 20.0f) continue;
        found = PlantedLocate(f, none, Vector3Scale(d, R + f.elevation(d)), id, ground);
    }
    ASSERT_TRUE(found);
    TreePlants_Reset();
    EXPECT_FALSE(PlantedNearStored(7, ground, R, 3.0f)) << "no record, no refusal";
    ASSERT_TRUE(gTreePlants.Add(7, { id, 1, 0.0 }));
    EXPECT_TRUE(PlantedNearStored(7, ground, R, 3.0f)) << "the spot itself";
    const Vector3 up = Vector3Normalize(ground);
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, { 0, 1, 0 }));
    EXPECT_TRUE(PlantedNearStored(7, Vector3Add(ground, side), R, 3.0f)) << "1 m away";
    EXPECT_FALSE(PlantedNearStored(7, Vector3Add(ground, Vector3Scale(side, 10.0f)), R, 3.0f)) << "10 m away";
    EXPECT_FALSE(PlantedNearStored(8, ground, R, 3.0f)) << "another body's record";
    TreePlants_Reset();
}
// Test-only access to TreeSystem's private snapshot state (the usual member-pointer trick).
namespace {
template <class Tag, auto M> struct TreeRob { friend constexpr auto TreeGet(Tag) { return M; } };
struct TreePlantedTag { friend constexpr auto TreeGet(TreePlantedTag); };
struct TreeSyncTag { friend constexpr auto TreeGet(TreeSyncTag); };
struct TreeBodyTag { friend constexpr auto TreeGet(TreeBodyTag); };
template struct TreeRob<TreePlantedTag, &TreeSystem::planted>;
template struct TreeRob<TreeSyncTag, &TreeSystem::syncPlanted>;
template struct TreeRob<TreeBodyTag, &TreeSystem::bodyNetId>;
}
// (#4325) Felling a planted tree before the system's first update still deletes its record, and the first update still sees
// the body's other records.
TEST(Trees, PlantedRemoveBeforeFirstUpdate) {
    TreePlants_Reset();
    const uint64_t a = (1ull << 63) | 12345ull, b = (1ull << 63) | 23456ull;
    ASSERT_TRUE(gTreePlants.Add(9, { a, 1, 0.0 }));
    ASSERT_TRUE(gTreePlants.Add(9, { b, 1, 0.0 }));
    TreeSystem ts(std::make_shared<PlanetField>(42u, 60000.0f, false), 42u);
    ts.remove(a, 0.0);
    EXPECT_EQ(gTreePlants.OnBody(9).size(), 1u);
    (ts.*TreeGet(TreeBodyTag())) = 9; // what update() does first
    (ts.*TreeGet(TreeSyncTag()))();
    const auto& snap = ts.*TreeGet(TreePlantedTag());
    ASSERT_EQ(snap->size(), 1u) << "the record that stayed is read by the first update";
    EXPECT_EQ((*snap)[0].id, b);
    TreePlants_Reset();
}

// (#4325 S2) The store's revision moves with every change, so the tree system re-reads it.
TEST(Trees, PlantStoreRevisionMoves) {
    TreePlantStore st;
    const uint64_t r0 = st.Revision();
    st.Add(1, { 5, 1, 0.0 });
    const uint64_t r1 = st.Revision();
    EXPECT_GT(r1, r0);
    st.Remove(1, 5);
    EXPECT_GT(st.Revision(), r1);
    EXPECT_FALSE(st.Remove(1, 5));
}

// (#5144, #5297) Every mesh's cull sphere (view and shadow) holds its vertices as trees.vs moves them (mirrored here) in any wind.
TEST(Trees, WindReachHoldsTheLeaningTree) {
    std::mt19937 rng(5144u);
    std::uniform_real_distribution<float> u(0.0f, 1.0f);
    float tallest = 0.0f, radius = 0.0f, reach = 0.0f;
    for (int lod = 0; lod < kTreeLods; ++lod)
        for (int mesh = 0; mesh < kTreeMeshes; ++mesh) {
            const VariantMesh& m = Variant(mesh, lod);
            if (m.pos.empty()) continue;
            VariantMesh measured = m; // as EnsureVariantGpu does, without the GL buffers
            MeasureCullBounds(measured);
            const float bound = CullReach(measured);
            float worst = 0.0f, r = 0.0f, h = 0.0f;
            for (size_t k = 0; k + 2 < m.pos.size(); k += 3) {
                const Vector3 p = { m.pos[k], m.pos[k + 1], m.pos[k + 2] };
                r = std::max(r, Vector3Length(p)); h = std::max(h, p.y);
                const float sy = u(rng) < 0.5f ? 1.2f : 0.85f + 0.35f * u(rng), sxz = 0.92f + 0.16f * u(rng);
                const Vector3 v = { p.x * sxz, p.y * sy, p.z * sxz };
                const float y = std::max(v.y, 0.0f), leaf = m.col[k / 3 * 4] / 255.0f;
                const float time = 3600.0f * u(rng), id = u(rng), speed = 80.0f * u(rng);
                const float la = 2.0f * PI * u(rng), wa = u(rng) < 0.5f ? atan2f(v.z, v.x) : 2.0f * PI * u(rng);
                const float amp = std::min(0.02f + 0.004f * speed, 0.06f);
                const float lean = 0.05f * std::clamp((speed - 8.0f) / 12.0f, 0.0f, 1.2f) * (1.0f + 0.35f * sinf(time * 1.2f + id * 9.0f));
                const Vector3 q = { v.x + 0.07f * cosf(la) * y + sinf(time * 0.9f + id * 30.0f) * amp * y * leaf + cosf(wa) * lean * y * y,
                                    v.y,
                                    v.z + 0.07f * sinf(la) * y + sinf(time * 0.7f + id * 17.0f) * amp * y * leaf + sinf(wa) * lean * y * y };
                worst = std::max(worst, Vector3Length(q));
            }
            EXPECT_LE(worst, bound * 1.0001f) << "mesh " << mesh << " lod " << lod;
            if (h > tallest) { tallest = h; radius = r; reach = measured.windReach; }
        }
    printf("tallest tree mesh %.2f m: bound radius %.2f m, view pad %.2f m, wind reach %.2f m\n", tallest, radius, radius * 1.25f, reach);
}

// (#4897) The canopy with the mesher's climate and jitter in hand is bit-identical to the one that reads them itself.
TEST(Trees, CanopyWithKnownClimateIsBitIdentical) {
    PlanetField f(42u, 60000.0f, false);
    uint32_t h = 12345u;
    auto rnd = [&h]() { h = h * 1664525u + 1013904223u; return (float)(h >> 8) / 16777216.0f; };
    int nonZero = 0;
    for (int i = 0; i < 4000; ++i) {
        const Vector3 dir = Vector3Normalize({ rnd() * 2.0f - 1.0f, (rnd() * 2.0f - 1.0f) * 0.85f, rnd() * 2.0f - 1.0f });
        const float elev = 2.0f + rnd() * 898.0f;
        const PlanetField::Climate cl = f.climateAt(dir, elev);
        const float j = f.biomeJitterAt(dir);
        const float a = TreeCanopy(dir, f.radius, elev, 7u, &f);
        const float b = TreeCanopy(dir, f.radius, elev, 7u, &f, cl.temp, cl.moist, j);
        EXPECT_EQ(memcmp(&a, &b, sizeof a), 0) << i;
        EXPECT_EQ(f.variantAt(dir, elev), f.variantAtKnown(dir, elev, cl, j)) << i;
        const Vector3 u = Vector3Normalize(Vector3Add(dir, { 0.0004f, -0.0003f, 0.0002f }));
        EXPECT_EQ(f.variantAt(dir, elev, u, cl), f.variantAt(dir, elev, u, cl, j)) << i;
        nonZero += a > 0.0f;
    }
    EXPECT_GT(nonZero, 100); // the sweep reaches forests
}

TEST(Trees, ProtoBakeKeepsNearUvAndMidLegacy) {
    const int mesh = TreeMeshOf(2, 0);
    VariantMesh near, mid, far;
    TreeProtoMeshes(Variant(mesh, 0), 2, 0, near, mid, far);
    const std::vector<unsigned char> nearColBefore = near.col, midColBefore = mid.col, farColBefore = far.col;
    BakeFoliageAo(near, false);
    BakeFoliageAo(mid, false);
    BakeFoliageAo(far, false);
    bool nearNonCardDarkened = false, midDarkened = false, farDarkened = false;
    for (size_t i = 0; i + 3 < near.col.size(); i += 4) {
        if (near.col[i] > 127 && near.col[i + 2] == 128) {
            EXPECT_EQ(near.col[i + 3], nearColBefore[i + 3]); // u survives the bake
            EXPECT_EQ(near.col[i + 1], nearColBefore[i + 1]); // v survives the bake
        } else if (near.col[i + 3] < 255) {
            nearNonCardDarkened = true;
        }
    }
    for (size_t i = 0; i + 3 < mid.col.size(); i += 4) {
        if (mid.col[i] > 127) { // leaf vertex: closed crown, no card encoding; the flat shade survives the bake
            EXPECT_EQ(mid.col[i + 2], 0);
            EXPECT_EQ(mid.col[i + 1], midColBefore[i + 1]);
        }
        if (mid.col[i + 3] < 255) midDarkened = true;
    }
    for (size_t i = 0; i + 3 < far.col.size(); i += 4) {
        if (far.col[i] > 127) { // leaf vertex: closed crown, no card encoding; the flat shade survives the bake
            EXPECT_EQ(far.col[i + 2], 0);
            EXPECT_EQ(far.col[i + 1], farColBefore[i + 1]);
        }
        if (far.col[i + 3] < 255) farDarkened = true;
    }
    EXPECT_TRUE(nearNonCardDarkened);
    EXPECT_TRUE(midDarkened);
    EXPECT_TRUE(farDarkened);
}
#endif
