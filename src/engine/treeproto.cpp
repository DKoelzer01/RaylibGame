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
    m.col.insert(m.col.end(), { (unsigned char)(leaf ? 255 : 0), shade, (unsigned char)(card ? 128 : 0), 255 });
}

// One quad as two triangles, normal flipped so it faces away from centre.
void Quad(TreeProtoMesh& m, Vec3 a, Vec3 b, Vec3 c, Vec3 d, Vec3 centre, bool leaf, unsigned char shade, bool card) {
    Vec3 n = normalize(cross(b - a, d - a));
    const Vec3 mid = (a + b + c + d) * 0.25f;
    if (dot(n, mid - centre) < 0.0f) { n = n * -1.0f; std::swap(b, d); } // outward, CCW
    Emit(m, a, n, leaf, shade, card); Emit(m, b, n, leaf, shade, card); Emit(m, c, n, leaf, shade, card);
    Emit(m, a, n, leaf, shade, card); Emit(m, c, n, leaf, shade, card); Emit(m, d, n, leaf, shade, card);
}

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

// Vertical leaf billboard quad facing away from the trunk axis.
void LeafCard(TreeProtoMesh& m, Vec3 centre, float yaw, float hw, float hh, unsigned char shade) {
    const Vec3 dir{ std::cos(yaw), 0.0f, std::sin(yaw) };
    const Vec3 up{ 0.0f, 1.0f, 0.0f };
    Quad(m, centre - dir * hw - up * hh, centre + dir * hw - up * hh, centre + dir * hw + up * hh,
         centre - dir * hw + up * hh, { 0.0f, centre.y, 0.0f }, true, shade, true);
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

// Rescale the built mesh to the plan's height and horizontal reach, and record trunk size.
void Normalize(TreeProtoMesh& m, const Plan& plan) {
    float top = 0.0f, mr = 0.0f;
    for (size_t i = 0; i + 2 < m.pos.size(); i += 3) {
        top = std::max(top, m.pos[i + 1]);
        mr = std::max(mr, std::hypot(m.pos[i], m.pos[i + 2]));
    }
    if (top <= 0.0f || mr <= 0.0f) return;
    const float sy = plan.H / top, sxz = plan.reach / mr;
    for (size_t i = 0; i + 2 < m.pos.size(); i += 3) {
        m.pos[i] *= sxz;
        m.pos[i + 1] *= sy;
        m.pos[i + 2] *= sxz;
    }
    m.trunkHeight = plan.H;
    m.trunkRadius = plan.trunkW * 0.5f * sxz;
}

} // namespace

void ProtoMid(TreeProtoMesh& m, unsigned int seed, bool conifer) {
    m.pos.clear(); m.nrm.clear(); m.col.clear();
    m.trunkRadius = 0.0f; m.trunkHeight = 0.0f;
    std::mt19937 r(seed);
    const Plan plan = MakePlan(r, conifer);
    const float H = plan.H;
    Prism(m, { 0.0f, -0.4f, 0.0f }, { 0.0f, 0.9f * H, 0.0f }, plan.trunkW, 0.12f, 0.0f, plan.shade);
    // Golden-angle branches, each capped with a leaf card.
    for (int i = 0; i < 5; ++i) {
        const float y = H * (0.3f + 0.13f * i);
        const float yaw = i * 2.39996f + U(r) * 0.3f;
        const Vec3 end{ std::cos(yaw) * 0.8f * plan.reach, y + 0.5f, std::sin(yaw) * 0.8f * plan.reach };
        Prism(m, { 0.0f, y, 0.0f }, end, 0.2f, 0.1f, yaw, plan.shade);
        LeafCard(m, end, yaw, 0.42f * plan.reach, 1.1f, plan.shade);
        if (i == 0 || i == 2 || i == 4) LeafCard(m, end, yaw + 3.14159265f / 2.0f, 0.42f * plan.reach, 1.1f, plan.shade);
    }
    Normalize(m, plan);
}
