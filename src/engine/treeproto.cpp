#include "treeproto.h"
#include <algorithm>
#include <cmath>
#include <random>

namespace {

struct Vec3 { float x, y, z; };

Vec3 operator+(Vec3 a, Vec3 b) { return { a.x + b.x, a.y + b.y, a.z + b.z }; }
Vec3 operator-(Vec3 a, Vec3 b) { return { a.x - b.x, a.y - b.y, a.z - b.z }; }
Vec3 operator*(Vec3 a, float s) { return { a.x * s, a.y * s, a.z * s }; }

Vec3 cross(Vec3 a, Vec3 b) { return { a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x }; }
float dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
Vec3 normalize(Vec3 a) { const float l = std::sqrt(dot(a, a)); return l > 0.0f ? a * (1.0f / l) : a; }

// Uniform float in [0,1) from the fixed-order RNG: determinism depends on draw order.
float U(std::mt19937& r) { return std::uniform_real_distribution<float>(0.0f, 1.0f)(r); }

void Emit(TreeProtoMesh& m, Vec3 p, Vec3 n, bool leaf, unsigned char shade, bool card) {
    m.pos.insert(m.pos.end(), { p.x, p.y, p.z });
    m.nrm.insert(m.nrm.end(), { n.x, n.y, n.z });
    m.col.insert(m.col.end(), { (unsigned char)(leaf ? 255 : 0), shade, (unsigned char)(card ? 96 : 0), 255 }); // card b=96: ProtoMid only; near cards keep b=128 via EmitCard
}

// One quad as two triangles, normal flipped so it faces away from centre.
void Quad(TreeProtoMesh& m, Vec3 a, Vec3 b, Vec3 c, Vec3 d, Vec3 centre, bool leaf, unsigned char shade, bool card) {
    Vec3 n = normalize(cross(b - a, d - a));
    const Vec3 mid = (a + b + c + d) * 0.25f;
    if (dot(n, mid - centre) < 0.0f) { n = n * -1.0f; std::swap(b, d); } // outward, CCW
    Emit(m, a, n, leaf, shade, card); Emit(m, b, n, leaf, shade, card); Emit(m, c, n, leaf, shade, card);
    Emit(m, a, n, leaf, shade, card); Emit(m, c, n, leaf, shade, card); Emit(m, d, n, leaf, shade, card);
}

constexpr size_t kPrismVerts = 36; // 6 quads

// Square tapered prism from a to b (w0 at a, w1 at b), turned by `twist`; bark.
void Prism(TreeProtoMesh& m, Vec3 a, Vec3 b, float w0, float w1, float twist, unsigned char shade) {
    const Vec3 d = normalize(b - a);
    const Vec3 ref = std::fabs(d.y) >= 0.95f ? Vec3{ 1, 0, 0 } : Vec3{ 0, 1, 0 };
    Vec3 s = normalize(cross(d, ref));
    Vec3 t = cross(d, s);
    const float c = std::cos(twist), sn = std::sin(twist);
    const Vec3 s2 = s * c + t * sn;
    const Vec3 t2 = t * c - s * sn;
    s = s2; t = t2;
    const float sx[4] = { 1, -1, -1, 1 }, ty[4] = { 1, 1, -1, -1 };
    Vec3 A[4], B[4];
    for (int k = 0; k < 4; ++k) {
        A[k] = a + s * (sx[k] * w0 * 0.5f) + t * (ty[k] * w0 * 0.5f);
        B[k] = b + s * (sx[k] * w1 * 0.5f) + t * (ty[k] * w1 * 0.5f);
    }
    const Vec3 centre = (a + b) * 0.5f;
    for (int k = 0; k < 4; ++k) Quad(m, A[k], A[(k + 1) % 4], B[(k + 1) % 4], B[k], centre, false, shade, false);
    Quad(m, B[0], B[1], B[2], B[3], centre, false, shade, false); // top
    Quad(m, A[0], A[1], A[2], A[3], centre, false, shade, false); // bottom
}

// Vertical leaf billboard, both windings: trees draw (and cast shadows) with backface culling, so one side of the card is kept
// from any view and from any sun direction, each with its own normal.
void LeafCard(TreeProtoMesh& m, Vec3 centre, float yaw, float hw, float hh, unsigned char shade) {
    const Vec3 dir{ std::cos(yaw), 0.0f, std::sin(yaw) };
    const Vec3 up{ 0.0f, 1.0f, 0.0f };
    const Vec3 a = centre - dir * hw - up * hh, b = centre + dir * hw - up * hh;
    const Vec3 c = centre + dir * hw + up * hh, d = centre - dir * hw + up * hh;
    const Vec3 n = normalize(cross(b - a, d - a));
    for (const Vec3& p : { a, b, c, a, c, d }) Emit(m, p, n, true, shade, true);
    for (const Vec3& p : { a, c, b, a, d, c }) Emit(m, p, n * -1.0f, true, shade, true);
}

// Near-only card: writes the shader-mask encoding in col (g = v, b = card flag, a = u) instead of a flat shade.
void EmitCard(TreeProtoMesh& m, Vec3 p, Vec3 n, float u, float v) {
    m.pos.insert(m.pos.end(), { p.x, p.y, p.z });
    m.nrm.insert(m.nrm.end(), { n.x, n.y, n.z });
    m.col.insert(m.col.end(), { (unsigned char)255, (unsigned char)(v * 255.0f), (unsigned char)128, (unsigned char)(u * 255.0f) });
}

// Near broadleaf card: tilted and turned, with the normal bent outward from the crown's middle so it
// keeps a y component from most angles; tilt sign follows height above the crown middle (top cards +y,
// bottom -y); both windings carry their corner's mask encoding.
void LeafCardNear(TreeProtoMesh& m, std::mt19937& r, Vec3 centre, float yaw, float hw, float hh, unsigned char shade, Vec3 crownMid) {
    (void)shade; // mask encoding replaces the flat shade in col
    const float yawEff = yaw + (U(r) * 1.2f - 0.6f);
    float tilt = 0.35f + 0.3f * U(r); // rad
    (void)U(r); // keep the draw sequence stable; sign now comes from height
    if (centre.y >= crownMid.y) tilt = -std::fabs(tilt); else tilt = std::fabs(tilt);
    const Vec3 dir{ std::cos(yawEff), 0.0f, std::sin(yawEff) };
    // Tilt the up axis toward the horizontal axis perpendicular to dir (the plane normal's axis): rotating
    // toward dir itself would keep the normal horizontal, so this is what gives the normal a y component.
    const Vec3 perp{ -dir.z, 0.0f, dir.x };
    const Vec3 up = normalize(Vec3{ 0.0f, 1.0f, 0.0f } * std::cos(tilt) + perp * std::sin(tilt));
    const Vec3 a = centre - dir * hw - up * hh, b = centre + dir * hw - up * hh;
    const Vec3 c = centre + dir * hw + up * hh, d = centre - dir * hw + up * hh;
    const Vec3 planeNormal = normalize(cross(b - a, d - a));
    Vec3 diff = centre - crownMid;
    Vec3 outward = (std::sqrt(dot(diff, diff)) < 0.1f) ? Vec3{0.0f, 1.0f, 0.0f} : normalize(diff);
    const Vec3 n = normalize(planeNormal * 0.75f + outward * 0.25f);
    auto enc = [](float off, float half) { return 0.02f + 0.96f * ((off + half) / (2.0f * half)); };
    const float ua = enc(-hw, hw), ub = enc(hw, hw), va = enc(-hh, hh), vc = enc(hh, hh);
    EmitCard(m, a, n, ua, va); EmitCard(m, b, n, ub, va); EmitCard(m, c, n, ub, vc);
    EmitCard(m, a, n, ua, va); EmitCard(m, c, n, ub, vc); EmitCard(m, d, n, ua, vc);
    EmitCard(m, a, n * -1.0f, ua, va); EmitCard(m, c, n * -1.0f, ub, vc); EmitCard(m, b, n * -1.0f, ub, va);
    EmitCard(m, a, n * -1.0f, ua, va); EmitCard(m, d, n * -1.0f, ua, vc); EmitCard(m, c, n * -1.0f, ub, vc);
}

struct Plan { float H, reach, trunkW; unsigned char shade; };

// Drawn in this fixed order; every leaf vertex uses this one shade.
Plan MakePlan(std::mt19937& r, bool conifer) {
    Plan p;
    p.H = conifer ? 8.5f + 2.0f * U(r) : 4.2f + 1.6f * U(r);
    p.reach = conifer ? 3.5f + 1.0f * U(r) : 3.0f + 1.0f * U(r);
    p.trunkW = conifer ? 0.5f + 0.2f * U(r) : 0.6f + 0.3f * U(r);
    p.shade = (unsigned char)(100.0f + 55.0f * U(r));
    return p;
}

// Rescale the built mesh to the target height and horizontal reach (the fit's, else the plan's), give the trunk (the first
// trunkVerts vertices) the fit's radius, and record the trunk size. Normals take the inverse scale.
void Normalize(TreeProtoMesh& m, const Plan& plan, const TreeProtoFit& fit, size_t trunkVerts) {
    float top = 0.0f, mr = 0.0f;
    for (size_t i = 0; i + 2 < m.pos.size(); i += 3) {
        top = std::max(top, m.pos[i + 1]);
        mr = std::max(mr, std::hypot(m.pos[i], m.pos[i + 2]));
    }
    if (top <= 0.0f || mr <= 0.0f) return;
    const float height = fit.height > 0.0f ? fit.height : plan.H;
    const float sy = height / top, sxz = (fit.reach > 0.0f ? fit.reach : plan.reach) / mr;
    const float trunk = fit.trunkRadius > 0.0f ? fit.trunkRadius / (plan.trunkW * 0.5f * sxz) : 1.0f;
    for (size_t i = 0; i + 2 < m.pos.size(); i += 3) {
        const float sh = i / 3 < trunkVerts ? sxz * trunk : sxz;
        m.pos[i] *= sh;
        m.pos[i + 1] *= sy;
        m.pos[i + 2] *= sh;
        const Vec3 n = normalize(Vec3{ m.nrm[i] / sh, m.nrm[i + 1] / sy, m.nrm[i + 2] / sh });
        m.nrm[i] = n.x; m.nrm[i + 1] = n.y; m.nrm[i + 2] = n.z;
    }
    m.trunkHeight = height;
    m.trunkRadius = plan.trunkW * 0.5f * sxz * trunk;
}

// Recursive broadleaf branch; child yaw/pitch offsets spread the crown.
void Branch(TreeProtoMesh& m, std::mt19937& r, unsigned char shade, Vec3 start, Vec3 dir, float len, float width, int depth, Vec3 crownMid) {
    const Vec3 end = start + dir * len;
    Prism(m, start, end, width, width * 0.6f, U(r), shade);
    if (depth == 0) {
        const float yaw0 = std::atan2(dir.z, dir.x);
        for (float off : {0.0f, 2.1f, 4.2f}) LeafCardNear(m, r, end, yaw0 + off, 0.55f, 0.65f, shade, crownMid);
    } else {
        const float yaw = std::atan2(dir.z, dir.x);
        const float pitch = std::asin(std::max(-1.0f, std::min(1.0f, dir.y)));
        for (int k = 0; k < 2; ++k) {
            const float cyaw = yaw + (k == 0 ? 0.6f : -0.6f);
            const float cpitch = pitch + (k == 0 ? 0.25f : -0.25f);
            const Vec3 cdir = normalize(Vec3{ std::cos(cpitch) * std::cos(cyaw), std::sin(cpitch), std::cos(cpitch) * std::sin(cyaw) });
            Branch(m, r, shade, end, cdir, len * 0.65f, width * 0.6f, depth - 1, crownMid);
        }
    }
    if (depth == 1) {
        const float yaw1 = std::atan2(dir.z, dir.x);
        LeafCardNear(m, r, end, yaw1, 0.5f, 0.6f, shade, crownMid);
    }
}

} // namespace

void ProtoNear(TreeProtoMesh& m, unsigned int seed, bool conifer, const TreeProtoFit& fit) {
    m.pos.clear(); m.nrm.clear(); m.col.clear();
    m.trunkRadius = 0.0f; m.trunkHeight = 0.0f;
    std::mt19937 r(seed);
    const Plan plan = MakePlan(r, conifer);
    const float H = plan.H;
    const Vec3 crownMid{ 0.0f, 0.65f * H, 0.0f };
    if (conifer) {
        // Cone of tiered branches: lowest tier at 0.32H leaves the bottom third of the trunk bare,
        // and reach shrinks ~7x from bottom to top so the crown narrows toward the tip.
        Prism(m, { 0.0f, -0.4f, 0.0f }, { 0.0f, 0.92f * H, 0.0f }, plan.trunkW, 0.12f, 0.0f, plan.shade);
        for (int k = 0; k < 12; ++k) {
            const float f = static_cast<float>(k) / 11.0f;
            const float y = H * (0.32f + 0.58f * f);
            const float yaw = U(r) * 2.0f * 3.14159265f;
            const float reach = plan.reach * (0.5f * (1.0f - 0.85f * f) + 0.06f);
            const Vec3 end{ std::cos(yaw) * reach, y + 0.25f, std::sin(yaw) * reach };
            const Vec3 opp{ -end.x, end.y, -end.z };
            Prism(m, { 0.0f, y, 0.0f }, end, 0.18f, 0.1f, 0.0f, plan.shade);
            const float hw = reach * 0.55f;
            LeafCardNear(m, r, end, yaw, hw, 0.65f, plan.shade, crownMid);
            LeafCardNear(m, r, end, yaw + 3.14159265f / 2.0f, hw, 0.65f, plan.shade, crownMid);
            LeafCardNear(m, r, opp, yaw, hw, 0.65f, plan.shade, crownMid);
            LeafCardNear(m, r, opp, yaw + 3.14159265f / 2.0f, hw, 0.65f, plan.shade, crownMid);
        }
        Prism(m, { 0.0f, 0.9f * H, 0.0f }, { 0.0f, H, 0.0f }, 0.3f, 0.05f, 0.0f, plan.shade);
    } else {
        Prism(m, { 0.0f, -0.4f, 0.0f }, { 0.0f, 0.35f * H, 0.0f }, plan.trunkW, 0.7f * plan.trunkW, 0.0f, plan.shade);
        Prism(m, { 0.0f, 0.35f * H, 0.0f }, { 0.0f, 0.7f * H, 0.0f }, 0.7f * plan.trunkW, 0.5f * plan.trunkW, 0.0f, plan.shade);
        Prism(m, { 0.0f, 0.7f * H, 0.0f }, { 0.0f, H, 0.0f }, 0.5f * plan.trunkW, 0.35f * plan.trunkW, 0.0f, plan.shade);
        for (int i = 0; i < 4; ++i) {
            const float yaw = static_cast<float>(i) * 3.14159265f / 2.0f + U(r) * 0.4f;
            const float elev = 0.6f + 0.3f * U(r);
            const Vec3 dir = normalize(Vec3{ std::cos(elev) * std::cos(yaw), std::sin(elev), std::cos(elev) * std::sin(yaw) });
            Branch(m, r, plan.shade, { 0.0f, H * (0.45f + 0.12f * i), 0.0f }, dir, 0.45f * plan.reach, 0.22f, 2, crownMid);
        }
    }
    Normalize(m, plan, fit, (conifer ? 1 : 3) * kPrismVerts);
}

// Closed low-poly crown: radial envelope of the near crown, built as stacked
// octagonal rings with caps, so it is watertight from every angle.
void ProtoFar(TreeProtoMesh& m, unsigned int seed, bool conifer, const TreeProtoFit& fit) {
    m.pos.clear(); m.nrm.clear(); m.col.clear();
    m.trunkRadius = 0.0f; m.trunkHeight = 0.0f;
    std::mt19937 r(seed);
    const Plan plan = MakePlan(r, conifer);
    TreeProtoMesh tmp;
    ProtoNear(tmp, seed, conifer, {});
    float minY = 1e30f, maxY = -1e30f;
    for (size_t v = 0; v < tmp.pos.size() / 3; ++v) {
        if (tmp.col[4 * v] == 255 && tmp.col[4 * v + 2] == 128) {
            minY = std::min(minY, tmp.pos[3 * v + 1]);
            maxY = std::max(maxY, tmp.pos[3 * v + 1]);
        }
    }
    Prism(m, { 0.0f, -0.4f, 0.0f }, { 0.0f, 0.9f * plan.H, 0.0f }, plan.trunkW, 0.12f, 0.0f, plan.shade);
    if (maxY <= minY) { Normalize(m, plan, fit, kPrismVerts); return; }
    // Max radius per y-band x angle sector: the crown envelope, sampled from the near mesh.
    float cell[6][8] = {};
    bool has[6][8] = {};
    for (size_t v = 0; v < tmp.pos.size() / 3; ++v) {
        if (tmp.col[4 * v] != 255 || tmp.col[4 * v + 2] != 128) continue;
        const float x = tmp.pos[3 * v], y = tmp.pos[3 * v + 1], z = tmp.pos[3 * v + 2];
        int band = static_cast<int>((y - minY) / (maxY - minY) * 6.0f);
        band = std::max(0, std::min(5, band));
        float ang = std::atan2(z, x);
        if (ang < 0.0f) ang += 2.0f * 3.14159265f;
        int sector = static_cast<int>(ang / (3.14159265f / 4.0f));
        sector = std::max(0, std::min(7, sector));
        const float rad = std::hypot(x, z);
        if (!has[band][sector] || rad > cell[band][sector]) { cell[band][sector] = rad; has[band][sector] = true; }
    }
    for (int s = 0; s < 8; ++s) for (int i = 0; i < 6; ++i) {
        if (has[i][s]) continue;
        int src = -1;
        for (int j = i - 1; j >= 0; --j) if (has[j][s]) { src = j; break; } // below first
        if (src < 0) for (int j = i + 1; j < 6; ++j) if (has[j][s]) { src = j; break; } // then above
        cell[i][s] = src >= 0 ? cell[src][s] : 0.0f;
    }
    Vec3 ring[6][8];
    for (int i = 0; i < 6; ++i) for (int s = 0; s < 8; ++s) {
        const float ang = (s + 0.5f) * 3.14159265f / 4.0f;
        ring[i][s] = { std::cos(ang) * cell[i][s], minY + (i + 0.5f) / 6.0f * (maxY - minY), std::sin(ang) * cell[i][s] };
    }
    const Vec3 centre{ 0.0f, 0.65f * plan.H, 0.0f };
    for (int i = 0; i < 5; ++i) for (int s = 0; s < 8; ++s)
        Quad(m, ring[i][s], ring[i][(s + 1) % 8], ring[i + 1][(s + 1) % 8], ring[i + 1][s], centre, true, plan.shade, false);
    auto Tri = [&](Vec3 a, Vec3 b, Vec3 c) {
        Vec3 n = normalize(cross(b - a, c - a));
        const Vec3 mid = (a + b + c) * (1.0f / 3.0f);
        if (dot(n, mid - centre) < 0.0f) { std::swap(b, c); n = n * -1.0f; } // geometric normal must point outward
        Emit(m, a, n, true, plan.shade, false); Emit(m, b, n, true, plan.shade, false); Emit(m, c, n, true, plan.shade, false);
    };
    for (int s = 0; s < 8; ++s) Tri({ 0.0f, maxY, 0.0f }, ring[5][s], ring[5][(s + 1) % 8]);
    for (int s = 0; s < 8; ++s) Tri({ 0.0f, minY, 0.0f }, ring[0][(s + 1) % 8], ring[0][s]);
    Normalize(m, plan, fit, kPrismVerts);
    if (fit.height > 0.0f) for (size_t i = 0; i + 2 < m.col.size(); i += 4) if (m.col[i] > 127) { m.col[i + 1] = 128; m.col[i + 2] = 32; }
}

void ProtoMid(TreeProtoMesh& m, unsigned int seed, bool conifer, const TreeProtoFit& fit) {
    ProtoFar(m, seed, conifer, fit);
    for (size_t i = 0; i + 2 < m.col.size(); i += 4) if (m.col[i] > 127) m.col[i + 2] = 0; // reset the far marker: mid keeps the bake
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
size_t Tris(const TreeProtoMesh& m) { return m.pos.size() / 9; } // 3 floats/vertex, 3 vertices/triangle
float Top(const TreeProtoMesh& m) {
    float t = 0.0f;
    for (size_t i = 1; i < m.pos.size(); i += 3) t = std::max(t, m.pos[i]);
    return t;
}
float Reach(const TreeProtoMesh& m) {
    float r = 0.0f;
    for (size_t i = 0; i + 2 < m.pos.size(); i += 3) r = std::max(r, std::hypot(m.pos[i], m.pos[i + 2]));
    return r;
}
float AvgShade(const TreeProtoMesh& m) {
    double s = 0.0; size_t n = 0;
    for (size_t i = 0; i + 1 < m.col.size(); i += 4) if (m.col[i] == 255) { s += m.col[i + 1]; ++n; }
    return n ? static_cast<float>(s / static_cast<double>(n)) : 0.0f;
}
float AvgBarkShade(const TreeProtoMesh& m) {
    double s = 0.0; size_t n = 0;
    for (size_t i = 0; i + 1 < m.col.size(); i += 4) if (m.col[i] == 0) { s += m.col[i + 1]; ++n; }
    return n ? static_cast<float>(s / static_cast<double>(n)) : 0.0f;
}
size_t CardVerts(const TreeProtoMesh& m) {
    size_t n = 0;
    for (size_t i = 0; i + 2 < m.col.size(); i += 4) if (m.col[i] == 255 && (m.col[i + 2] == 128 || m.col[i + 2] == 96)) ++n;
    return n;
}
} // namespace

TEST(TreeProto, NearConifer) {
    TreeProtoMesh m; ProtoNear(m, 42, true);
    EXPECT_GT(Tris(m), 0u); EXPECT_LE(Tris(m), 600u);
    EXPECT_GT(m.trunkRadius, 0.0f); EXPECT_GT(m.trunkHeight, 0.0f);
    EXPECT_GT(CardVerts(m), 0u);
}
TEST(TreeProto, NearBroadleaf) {
    TreeProtoMesh m; ProtoNear(m, 43, false);
    EXPECT_GT(Tris(m), 0u); EXPECT_LE(Tris(m), 600u);
    EXPECT_GT(m.trunkRadius, 0.0f); EXPECT_GT(m.trunkHeight, 0.0f);
    EXPECT_GT(CardVerts(m), 0u);
}
TEST(TreeProto, NearCrownsDense) {
    TreeProtoMesh oak; ProtoNear(oak, 43, false);
    EXPECT_LE(Tris(oak), 600u);
    EXPECT_GE(CardVerts(oak), 672u); // 56 near cards: 3 per depth-0 end, 1 per depth-1 end
    TreeProtoMesh pine; ProtoNear(pine, 42, true);
    EXPECT_LE(Tris(pine), 600u);
    EXPECT_GE(CardVerts(pine), 576u); // 48 cards: 4 per tier, both sides of the trunk
}
TEST(TreeProto, PineConeShape) {
    TreeProtoMesh m; ProtoNear(m, 42, true);
    const float top = Top(m);
    float lowest = 1e30f, rLow = 0.0f, rHigh = 0.0f;
    for (size_t v = 0; v < m.pos.size() / 3; ++v) {
        if (m.col[4 * v] != 255) continue; // leaf vertices only
        const float y = m.pos[3 * v + 1];
        lowest = std::min(lowest, y);
        const float rad = std::hypot(m.pos[3 * v], m.pos[3 * v + 2]);
        if (y < 0.4f * top) rLow = std::max(rLow, rad);
        if (y > 0.7f * top) rHigh = std::max(rHigh, rad);
    }
    EXPECT_GT(lowest, 0.15f * top); // bare bottom third
    EXPECT_GT(rLow, 1.5f * rHigh); // cone narrows toward the top
    EXPECT_LE(Tris(m), 600u);
}
TEST(TreeProto, CardsTilted) {
    TreeProtoMesh m; ProtoNear(m, 43, false);
    size_t cards = 0, tilted = 0;
    for (size_t v = 0; v < m.pos.size() / 3; ++v) {
        if (m.col[4 * v + 2] != 128) continue;
        ++cards;
        if (std::fabs(m.nrm[3 * v + 1]) > 0.2f) ++tilted;
    }
    EXPECT_GT(cards, 0u);
    EXPECT_GE((float)tilted / (float)cards, 0.8f);
    EXPECT_LE(Tris(m), 600u);
}
TEST(TreeProto, CardClassSurvivesAoOverwrite) {
    // Mirrors the trees.vs b-byte rule: near iff b in (112, 144], legacy iff b in [64, 192) but not near.
    auto classify = [](const TreeProtoMesh& m) {
        size_t nearCount = 0, legacyCount = 0;
        for (size_t i = 0; i + 2 < m.col.size(); i += 4) {
            if (m.col[i] != 255) continue; // leaf vertices only
            const int b = m.col[i + 2];
            if (b > 112 && b <= 144) ++nearCount;
            else if (b >= 64 && b < 192) ++legacyCount;
        }
        return std::make_pair(nearCount, legacyCount);
    };
    TreeProtoMesh near, mid;
    ProtoNear(near, 43, false);
    ProtoMid(mid, 43, false);
    for (size_t i = 0; i + 2 < near.col.size(); i += 4)
        if (near.col[i] == 255) EXPECT_EQ(near.col[i + 2], 128) << "near leaf vertex " << i / 4;
    for (size_t i = 0; i + 2 < mid.col.size(); i += 4)
        if (mid.col[i] == 255) EXPECT_EQ(mid.col[i + 2], 0) << "mid leaf vertex " << i / 4;
    const auto nearBefore = classify(near), midBefore = classify(mid);
    EXPECT_GT(nearBefore.first, 0u); EXPECT_EQ(nearBefore.second, 0u);
    EXPECT_EQ(midBefore.first, 0u); EXPECT_EQ(midBefore.second, 0u);
    // Simulate the AO bake overwriting every vertex's alpha byte.
    TreeProtoMesh nearBaked = near, midBaked = mid;
    for (size_t i = 3; i < nearBaked.col.size(); i += 4) nearBaked.col[i] = 0;
    for (size_t i = 3; i < midBaked.col.size(); i += 4) midBaked.col[i] = 0;
    EXPECT_EQ(classify(nearBaked), nearBefore);
    EXPECT_EQ(classify(midBaked), midBefore);
    EXPECT_EQ(classify(midBaked).first, 0u); // no mid vertex classifies as near
}
TEST(TreeProto, MidBudgets) {
    for (unsigned seed : {44u, 45u}) for (bool c : {true, false}) {
        TreeProtoMesh m; ProtoMid(m, seed, c);
        EXPECT_LE(Tris(m), 150u) << "seed " << seed;
        size_t leafVerts = 0;
        for (size_t i = 0; i < m.col.size(); i += 4) if (m.col[i] == 255) ++leafVerts;
        EXPECT_GT(leafVerts, 0u);
        EXPECT_GT(m.trunkRadius, 0.0f); EXPECT_GT(m.trunkHeight, 0.0f);
    }
}
TEST(TreeProto, CardHoleCoverageAcrossScales) {
    // Mirrors the card cutout in trees.fs / tree_depth.fs, including the coarsening selection: the cell
    // is the 12.5 cm base times a power of two, doubled while below the pixel footprint. (The shader
    // itself cannot be unit-tested; this pins the rule it implements.)
    auto selectCell = [](float footprint) {
        float cell = 0.125f;
        while (cell < footprint) cell *= 2.0f;
        return cell;
    };
    auto hash = [](int x, int y, int z) {
        unsigned h = (unsigned)x * 73856093u ^ (unsigned)y * 19349663u ^ (unsigned)z * 83492791u;
        h = (h ^ (h >> 13u)) * 1274126177u;
        return float((h ^ (h >> 16u)) >> 8u) / 16777216.0f;
    };
    for (float footprint : {0.01f, 0.05f, 0.124f, 0.125f, 0.126f, 0.2f, 0.25f, 0.3f, 0.9f, 1.0f, 1.7f, 3.3f, 5.0f, 6.0f}) {
        float cell = selectCell(footprint);
        EXPECT_GE(cell, footprint) << "footprint " << footprint;
        if (footprint <= 0.125f) EXPECT_EQ(cell, 0.125f) << "footprint " << footprint; // close range unchanged
        else EXPECT_LT(cell * 0.5f, footprint) << "footprint " << footprint; // not over-coarsened
        float ratio = cell / 0.125f; // must be a power of two
        EXPECT_EQ(ratio, std::floor(ratio)) << "cell " << cell;
        EXPECT_EQ(ratio, std::pow(2.0f, std::round(std::log2(ratio)))) << "cell " << cell;
    }
    // Hole share at every coarsened scale the selection above can pick. Sample mesh-space points
    // (3 subpoints per axis inside each selected cell, so several fall in different 12.5 cm base
    // cells) over 64x64x16 selected cells, and quantise each point by the selected cell exactly
    // as the shaders do: foliageHash(floor(point / cell) + 11) < 0.18. Quantising by the base
    // cell instead would still give ~18% holes, but points in one selected cell would disagree.
    auto isHole = [&](float px, float py, float pz, float cell) {
        return hash((int)std::floor(px / cell) + 11, (int)std::floor(py / cell) + 11,
                    (int)std::floor(pz / cell) + 11) < 0.18f;
    };
    for (float cell : {0.125f, 0.25f, 0.5f, 1.0f, 2.0f, 4.0f, 8.0f}) {
        int holes = 0, total = 0;
        for (int cx = 0; cx < 64; ++cx) for (int cy = 0; cy < 64; ++cy) for (int cz = 0; cz < 16; ++cz)
            for (int sx = 0; sx < 3; ++sx) for (int sy = 0; sy < 3; ++sy) for (int sz = 0; sz < 3; ++sz) {
                ++total;
                if (isHole((cx + (sx + 0.5f) / 3.0f) * cell, (cy + (sy + 0.5f) / 3.0f) * cell,
                           (cz + (sz + 0.5f) / 3.0f) * cell, cell)) ++holes;
            }
        EXPECT_NEAR((float)holes / (float)total, 0.18f, 0.02f) << "cell " << cell;
        // Two points in the same selected cell must get the same answer.
        for (int cx = 0; cx < 64; cx += 7) for (int cy = 0; cy < 64; cy += 7) for (int cz = 0; cz < 16; cz += 3) {
            bool first = isHole((cx + 1.0f / 6.0f) * cell, (cy + 1.0f / 6.0f) * cell, (cz + 1.0f / 6.0f) * cell, cell);
            for (int sx = 0; sx < 3; ++sx) for (int sy = 0; sy < 3; ++sy) for (int sz = 0; sz < 3; ++sz)
                EXPECT_EQ(isHole((cx + (sx + 0.5f) / 3.0f) * cell, (cy + (sy + 0.5f) / 3.0f) * cell,
                                 (cz + (sz + 0.5f) / 3.0f) * cell, cell), first)
                    << "cell " << cell << " at " << cx << "," << cy << "," << cz;
        }
    }
}
TEST(TreeProto, CardEdgeMaskIrregular) {
    // Mirrors the card-edge rule in trees.fs / tree_depth.fs: uv = (fragAo, fragShade), discard when
    // edge < 0.06 + 0.12 * hash(floor(uv * 6), 7). The shader itself cannot be unit-tested; this pins it.
    auto hash = [](int x, int y, int z) {
        unsigned h = (unsigned)x * 73856093u ^ (unsigned)y * 19349663u ^ (unsigned)z * 83492791u;
        h = (h ^ (h >> 13u)) * 1274126177u;
        return float((h ^ (h >> 16u)) >> 8u) / 16777216.0f;
    };
    auto isDiscarded = [&](float u, float v) {
        float edge = std::min(std::min(u, 1.0f - u), std::min(v, 1.0f - v));
        float seg = hash((int)std::floor(u * 6.0f), (int)std::floor(v * 6.0f), 7);
        return edge < 0.06f + 0.12f * seg;
    };
    int nearEdgeTotal = 0, nearEdgeDiscarded = 0, midTotal = 0, midDiscarded = 0;
    for (int i = 0; i < 48; ++i) for (int j = 0; j < 48; ++j) {
        float u = (i + 0.5f) / 48.0f, v = (j + 0.5f) / 48.0f;
        float edge = std::min(std::min(u, 1.0f - u), std::min(v, 1.0f - v));
        bool discarded = isDiscarded(u, v);
        if (edge < 0.06f) { ++nearEdgeTotal; if (discarded) ++nearEdgeDiscarded; }
        if (edge >= 0.12f && edge < 0.18f) { ++midTotal; if (discarded) ++midDiscarded; }
        if (edge >= 0.18f) EXPECT_FALSE(discarded) << "u " << u << " v " << v;
    }
    EXPECT_GE((float)nearEdgeDiscarded / (float)nearEdgeTotal, 0.4f);
    EXPECT_LE((float)midDiscarded / (float)midTotal, 0.6f);
}
TEST(TreeProto, CrownMiddleNormals) {
    for (auto tc : {std::pair<unsigned, bool>{43, false}, {42, true}}) {
        TreeProtoMesh m; ProtoNear(m, tc.first, tc.second);
        const float top = Top(m);
        double topSum = 0.0, botSum = 0.0; size_t topN = 0, botN = 0;
        for (size_t v = 0; v < m.pos.size() / 3; ++v) {
            if (m.col[4 * v + 2] != 128) continue;
            if (v % 12 >= 6) continue; // front face only: back faces negate the normal
            const float y = m.pos[3 * v + 1];
            if (y > 0.75f * top) { topSum += m.nrm[3 * v + 1]; ++topN; }
            else if (y < 0.45f * top) { botSum += m.nrm[3 * v + 1]; ++botN; }
        }
        ASSERT_GT(topN, 0u);
        ASSERT_GT(botN, 0u);
        EXPECT_GT(topSum / topN - botSum / botN, 0.1f);
    }
}
TEST(TreeProto, MidMatchesNear) {
    for (unsigned seed : {46u, 47u}) for (bool c : {true, false}) {
        TreeProtoMesh near, mid; ProtoNear(near, seed, c); ProtoMid(mid, seed, c);
        EXPECT_LE(std::fabs(Top(mid) - Top(near)), 0.15f * Top(near));
        EXPECT_LE(std::fabs(Reach(mid) - Reach(near)), 0.25f * Reach(near));
        EXPECT_EQ(AvgShade(mid), AvgBarkShade(near));
    }
}
TEST(TreeProto, CardsMarked) {
    for (bool c : {true, false}) {
        for (int which = 0; which < 2; ++which) {
            TreeProtoMesh m; if (which == 0) ProtoNear(m, 48, c); else ProtoMid(m, 48, c);
            bool any = false;
            for (size_t i = 0; i + 2 < m.col.size(); i += 4) if (m.col[i] == 255) { EXPECT_EQ(m.col[i + 2], which == 0 ? 128 : 0); any = true; }
            EXPECT_TRUE(any);
        }
    }
}
// Every card triangle has a twin with the other winding and the opposite normal, so backface culling keeps one of the two.
TEST(TreeProto, CardsHaveBothSides) {
    for (bool c : {true, false}) {
        TreeProtoMesh m; ProtoNear(m, 48, c);
        std::vector<size_t> cards;
        for (size_t v = 0; v < m.pos.size() / 3; v += 3) if (m.col[4 * v + 2] == 96 || m.col[4 * v + 2] == 128) cards.push_back(v);
        ASSERT_FALSE(cards.empty());
        auto p = [&](size_t v) { return Vec3{ m.pos[3 * v], m.pos[3 * v + 1], m.pos[3 * v + 2] }; };
        auto face = [&](size_t v) { return normalize(cross(p(v + 1) - p(v), p(v + 2) - p(v))); };
        for (size_t v : cards) {
            const Vec3 n = face(v), stored{ m.nrm[3 * v], m.nrm[3 * v + 1], m.nrm[3 * v + 2] };
            EXPECT_GT(dot(n, stored), 0.9f);
            bool twin = false;
            for (size_t w : cards) {
                const Vec3 gap = (p(v) + p(v + 1) + p(v + 2)) - (p(w) + p(w + 1) + p(w + 2));
                twin = twin || (w != v && dot(gap, gap) < 1e-6f && dot(n, face(w)) < -0.9f);
            }
            EXPECT_TRUE(twin) << "card triangle at vertex " << v;
        }
        // Mid (far) crown is closed geometry, not cards.
        TreeProtoMesh mid; ProtoMid(mid, 48, c);
        for (size_t i = 0; i + 2 < mid.col.size(); i += 4)
            if (mid.col[i] == 255) EXPECT_TRUE(mid.col[i + 2] != 96 && mid.col[i + 2] != 128) << "mid leaf vertex " << i / 4;
    }
}
TEST(TreeProto, FarCrownMatchesNear) {
    auto bary = [](Vec3 p, Vec3 a, Vec3 b, Vec3 c, float& u, float& v) {
        const Vec3 v0 = b - a, v1 = c - a, v2 = p - a;
        const float d00 = dot(v0, v0), d01 = dot(v0, v1), d11 = dot(v1, v1);
        const float d20 = dot(v2, v0), d21 = dot(v2, v1);
        const float den = d00 * d11 - d01 * d01;
        if (std::fabs(den) < 1e-12f) return false;
        v = (d11 * d20 - d01 * d21) / den;
        u = (d00 * d21 - d01 * d20) / den;
        return u >= 0.0f && v >= 0.0f && u + v <= 1.0f;
    };
    for (unsigned seed : {46u, 47u}) for (bool c : {true, false}) {
        TreeProtoMesh near, far; ProtoNear(near, seed, c); ProtoFar(far, seed, c);
        EXPECT_LE(Tris(far), 150u) << "seed " << seed;
        // 48x48 grid over near leaf (b==128) x/y bounds; far coverage of near-covered cells.
        float minX = 1e30f, maxX = -1e30f, minY = 1e30f, maxY = -1e30f;
        for (size_t v = 0; v < near.pos.size() / 3; ++v)
            if (near.col[4 * v] == 255 && near.col[4 * v + 2] == 128) {
                minX = std::min(minX, near.pos[3 * v]); maxX = std::max(maxX, near.pos[3 * v]);
                minY = std::min(minY, near.pos[3 * v + 1]); maxY = std::max(maxY, near.pos[3 * v + 1]);
            }
        // Barycentric coverage in the xy projection.
        auto covers2 = [&bary](const TreeProtoMesh& m, bool (*test)(const TreeProtoMesh&, size_t), float x, float y) {
            // Project triangle onto xy; use barycentric on projected points.
            for (size_t v = 0; v + 2 < m.pos.size() / 3; v += 3) {
                if (!test(m, v)) continue;
                const Vec3 a{ m.pos[3 * v], m.pos[3 * v + 1], 0.0f },
                           b{ m.pos[3 * v + 3], m.pos[3 * v + 4], 0.0f },
                           cc{ m.pos[3 * v + 6], m.pos[3 * v + 7], 0.0f };
                float u, w;
                if (bary({ x, y, 0.0f }, a, b, cc, u, w)) return true;
            }
            return false;
        };
        int nearCovered = 0, both = 0;
        for (int gy = 0; gy < 48; ++gy) for (int gx = 0; gx < 48; ++gx) {
            const float x = minX + (gx + 0.5f) / 48.0f * (maxX - minX);
            const float y = minY + (gy + 0.5f) / 48.0f * (maxY - minY);
            if (!covers2(near, [](const TreeProtoMesh& m, size_t v) { return m.col[4 * v] == 255 && m.col[4 * v + 2] == 128; }, x, y)) continue;
            ++nearCovered;
            if (covers2(far, [](const TreeProtoMesh& m, size_t v) { return m.col[4 * v] == 255; }, x, y)) ++both;
        }
        ASSERT_GT(nearCovered, 0);
        EXPECT_GE((float)both / (float)nearCovered, 0.80f) << "seed " << seed;
        EXPECT_LE(std::fabs(AvgShade(far) - AvgBarkShade(near)), 0.10f * AvgBarkShade(near)) << "seed " << seed;
        bool anyLeaf = false;
        for (size_t i = 0; i + 2 < far.col.size(); i += 4) if (far.col[i] == 255) {
            anyLeaf = true;
            EXPECT_TRUE(far.col[i + 2] != 96 && far.col[i + 2] != 128) << "far leaf vertex " << i / 4;
        }
        EXPECT_TRUE(anyLeaf);
    }
}
TEST(TreeProto, FitsAskedSize) {
    const TreeProtoFit fit{ 12.0f, 4.0f, 0.4f };
    for (bool c : {true, false}) for (int which = 0; which < 2; ++which) {
        TreeProtoMesh m; if (which == 0) ProtoNear(m, 51, c, fit); else ProtoMid(m, 51, c, fit);
        EXPECT_NEAR(Top(m), fit.height, 0.01f);
        EXPECT_NEAR(Reach(m), fit.reach, 0.01f);
        EXPECT_NEAR(m.trunkRadius, fit.trunkRadius, 0.001f);
        float foot = 0.0f; // the trunk is the first prism: its lowest corners are half a side from the axis on each of two axes
        for (size_t i = 0; i < 3 * kPrismVerts; i += 3) if (m.pos[i + 1] < 0.0f) foot = std::max(foot, std::hypot(m.pos[i], m.pos[i + 2]));
        EXPECT_NEAR(foot, fit.trunkRadius * std::sqrt(2.0f), 0.005f);
        for (size_t i = 0; i + 2 < m.nrm.size(); i += 3)
            EXPECT_NEAR(std::hypot(std::hypot(m.nrm[i], m.nrm[i + 1]), m.nrm[i + 2]), 1.0f, 0.001f);
    }
}
TEST(TreeProto, Deterministic) {
    TreeProtoMesh a, b, c;
    ProtoNear(a, 49, true); ProtoNear(b, 49, true); ProtoNear(c, 50, true);
    EXPECT_EQ(a.pos, b.pos); EXPECT_EQ(a.col, b.col);
    EXPECT_NE(a.pos, c.pos);
}
#endif
