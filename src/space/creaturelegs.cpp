#include "creaturelegs.h"

#include "artmodel.h"
#include "legik.h"
#include "voxel.h"
#include "worldtypes.h"

#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <unordered_map>
#include <vector>

// (#3088) See creaturelegs.h.
namespace legs {
namespace {

struct LegState {
    DVec3 plant;                // a planted foot's ground point (body-local)
    bool planted = false;
    float startH = 0.0f;        // a swing: the ground height it lifted from, and the one it lands on (animal frame, m)
    float landH = 0.0f;
    DVec3 neutralAt;            // standing: where the neutral ground under the hip was probed, and its height
    Vector3 neutralF{};
    float neutralH = 0.0f;
    bool neutralValid = false;
};

struct State {
    bool init = false;
    double clock = 0.0;
    float lastGait = 0.0f, phase = 0.0f, moveW = 0.0f, activeW = 0.0f;
    float pitch = 0.0f, roll = 0.0f, lift = 0.0f;
    DVec3 lastAt;
    uint64_t seen = 0;
    LegState leg[kMaxLegs];
    Result cached;
};

std::unordered_map<uint64_t, State> states;
uint64_t frameNo = 0;
Stats statsNow, statsLast;

float Lerp(float a, float b, float t) { return a + (b - a) * t; }
float Smooth(float t) { t = std::clamp(t, 0.0f, 1.0f); return t * t * (3.0f - 2.0f * t); }

// The ground under body-local point p, as a height (m) along p's up relative to p: searched from p up or down to
// `range`, the crossing refined by bisection (5-9 density samples). False: no crossing in reach.
bool ProbeGround(const Planetoid& body, Vector3 p, float range, float& h) {
    ++statsNow.probes;
    const Vector3 up = Vector3Normalize(p);
    auto dens = [&](float o) { return body.densityAt(Vector3Add(p, Vector3Scale(up, o))); };
    const float step = std::max(0.1f, range * 0.25f);
    float solidO, airO;
    if (dens(0.0f) >= ISO_LEVEL) { // inside the ground: up to the air
        float o = step;
        while (o <= range + 1e-4f && dens(o) >= ISO_LEVEL) o += step;
        if (o > range + 1e-4f) return false;
        airO = o; solidO = o - step;
    } else {                       // in the air: down to the ground
        float o = -step;
        while (o >= -range - 1e-4f && dens(o) < ISO_LEVEL) o -= step;
        if (o < -range - 1e-4f) return false;
        solidO = o; airO = o + step;
    }
    for (int i = 0; i < 3; ++i) {
        const float mid = 0.5f * (solidO + airO);
        if (dens(mid) >= ISO_LEVEL) solidO = mid; else airO = mid;
    }
    h = 0.5f * (solidO + airO);
    return true;
}

// Animal frame (before the age scale) <-> body-local.
DVec3 ToLocal(const Input& in, Vector3 a) {
    const Vector3 d = Vector3Scale(Vector3Add(Vector3Add(Vector3Scale(in.r, a.x), Vector3Scale(in.u, a.y)), Vector3Scale(in.f, a.z)), in.k);
    return in.at + d;
}
Vector3 ToAnimal(const Input& in, const DVec3& p) {
    const Vector3 d = (p - in.at).toFloat();
    const float ik = 1.0f / std::max(in.k, 0.05f);
    return { Vector3DotProduct(d, in.r) * ik, Vector3DotProduct(d, in.u) * ik, Vector3DotProduct(d, in.f) * ik };
}
// The ground height (animal frame, m) under animal-frame point (x, z): probed within `range` (animal metres) of y = 0.
float GroundAt(const Input& in, float x, float z, float range) {
    float h = 0.0f;
    const DVec3 p = ToLocal(in, { x, 0.0f, z });
    if (!ProbeGround(*in.body, p.toFloat(), range * in.k, h)) return 0.0f;
    return h / std::max(in.k, 0.05f);
}

} // namespace

void Solve(uint64_t id, const Layout& L, const Input& in, Result& out) {
    const auto t0 = std::chrono::steady_clock::now();
    State& s = states[id];
    s.seen = frameNo;
    if (s.init && s.clock == in.clock) { out = s.cached; return; }
    ++statsNow.solves;
    const bool reset = !s.init || (in.at - s.lastAt).length() > 2.0; // first seen, or a teleport
    const float dt = reset ? 0.0f : (float)std::clamp(in.clock - s.clock, 0.0, 0.1);
    float dg = in.gait - s.lastGait;
    if (reset || dg < 0.0f || dg > 4.0f * PI) dg = 0.0f;
    s.init = true; s.clock = in.clock; s.lastGait = in.gait; s.lastAt = in.at;
    const int n = std::min(L.n, kMaxLegs);

    // The gait for this speed: 0 at the walk speed, 1 at the run speed.
    const float run = in.speed <= in.walk ? 0.0f : std::clamp((in.speed - in.walk) / std::max(0.1f, in.run - in.walk), 0.0f, 1.0f);
    float duty = 0.6f, offset[kMaxLegs] = {};
    if (n == 4) {
        const legik::Gait g = legik::QuadGait(run);
        duty = g.duty;
        for (int i = 0; i < 4; ++i) offset[i] = g.offset[(L.row[i] == 0 ? 2 : 0) + (L.side[i] > 0 ? 1 : 0)];
    } else if (n == 2) {
        duty = Lerp(0.62f, 0.38f, run);
        for (int i = 0; i < 2; ++i) offset[i] = L.side[i] > 0 ? 0.5f : 0.0f;
    } else if (n == 6) { // alternating tripods: front and back of one side with the middle of the other
        duty = Lerp(0.55f, 0.45f, run);
        for (int i = 0; i < 6; ++i) offset[i] = ((L.side[i] > 0) != (L.row[i] == 1)) ? 0.5f : 0.0f;
    } else {
        for (int i = 0; i < n; ++i) offset[i] = (float)i / std::max(n, 1);
    }

    // Leg sizes: the standing hip height over the foot (mean), the stance sweep S and the stride per cycle.
    float standH = 0.0f, hipY = 0.0f, sole = 0.0f, reachMin = 1e9f;
    for (int i = 0; i < n; ++i) {
        const float reach = L.upper[i] + L.lower[i];
        standH += L.crouch * sqrtf(std::max(0.0f, reach * reach - L.out[i] * L.out[i]));
        hipY += L.hip[i].y; sole += L.sole[i];
        reachMin = std::min(reachMin, reach);
    }
    if (n > 0) { standH /= n; hipY /= n; sole /= n; }
    const float sweep = Lerp(20.0f, 30.0f, run) * DEG2RAD;               // GUESS: the leg's angle each side of upright
    const float S = 2.0f * standH * tanf(sweep);
    const float stride = std::max(0.05f, S / duty);                       // animal metres per cycle
    const float dist = dg / (2.0f * PI) * in.simCycle / std::max(in.k, 0.05f);
    s.phase += dist / stride;
    s.phase -= floorf(s.phase);
    const float liftH = standH * Lerp(0.16f, 0.28f, run);
    const float drop = std::max(0.0f, hipY - sole - standH);              // the code models stand on straight legs: sink a bit

    // Moving and active weights, eased (game time).
    const float moving = in.speed > 0.05f ? 1.0f : 0.0f;
    s.moveW = reset ? moving : s.moveW + (moving - s.moveW) * std::min(1.0f, dt / 0.25f);
    s.activeW = reset ? (in.active ? 1.0f : 0.0f) : s.activeW + ((in.active ? 1.0f : 0.0f) - s.activeW) * std::min(1.0f, dt / 0.3f);
    const bool near = in.near && in.body && in.active;
    const float range = standH * 0.9f + 0.1f;                             // how far up or down a foot looks for the ground

    Vector3 foot[kMaxLegs];
    for (int i = 0; i < n; ++i) {
        LegState& g = s.leg[i];
        const float p = s.phase + offset[i];
        const float pf = p - floorf(p);
        const legik::StridePhase st = legik::StrideCycle(pf, duty);
        const Vector3 neutral = { L.hip[i].x + L.out[i], L.sole[i], L.hip[i].z };
        Vector3 cyc = { neutral.x, neutral.y + st.lift * liftH, neutral.z + st.along * S };
        if (!near) { // far: the flat cycle
            g.planted = false; g.neutralValid = false;
            foot[i] = Vector3Lerp(neutral, cyc, s.moveW);
            continue;
        }
        Vector3 moveT = cyc, standT = neutral;
        if (s.moveW > 0.01f) {
            if (st.planted) {
                bool plant = !g.planted || reset;
                if (!plant) { // locked; re-plant when it has drifted far from where the cycle wants it (a sharp turn)
                    const Vector3 cur = ToAnimal(in, g.plant);
                    if (hypotf(cur.x - cyc.x, cur.z - cyc.z) > 0.5f * reachMin) plant = true;
                }
                if (plant) {
                    const float h = GroundAt(in, cyc.x, cyc.z, range);
                    g.plant = ToLocal(in, { cyc.x, h + L.sole[i], cyc.z });
                    g.planted = true;
                }
                moveT = ToAnimal(in, g.plant);
            } else {
                if (g.planted || reset) { // lift-off: probe where it will land (body travel until its stance begins)
                    g.startH = g.planted ? ToAnimal(in, g.plant).y - L.sole[i] : 0.0f;
                    g.planted = false;
                    const float zLand = neutral.z + 0.5f * S + (1.0f - pf) * stride;
                    g.landH = GroundAt(in, neutral.x, zLand, range);
                }
                moveT.y += Lerp(g.startH, g.landH, Smooth(st.t));
            }
        } else {
            g.planted = false;
        }
        if (s.moveW < 0.99f) { // standing (or slowing): the ground under the hip, probed again when the body moved or turned
            if (!g.neutralValid || (in.at - g.neutralAt).length() > 0.15 * in.k || Vector3DotProduct(in.f, g.neutralF) < 0.985f) {
                g.neutralH = GroundAt(in, neutral.x, neutral.z, range);
                g.neutralAt = in.at; g.neutralF = in.f; g.neutralValid = true;
            }
            standT.y += g.neutralH;
        } else {
            g.neutralValid = false;
        }
        foot[i] = Vector3Lerp(standT, moveT, s.moveW);
    }

    // The body: pitched and rolled to the feet's ground (front rows against back, one side against the other), lowered
    // half the mean so no foot hangs. Clamped (GUESS: 23 and 14 degrees), eased over 0.15 s.
    float pT = 0.0f, rT = 0.0f, lT = 0.0f;
    if (near && n >= 2) {
        float hF = 0, hB = 0, zF = 0, zB = 0, hR = 0, hL = 0, xR = 0, xL = 0, hSum = 0; int cF = 0, cB = 0, cR = 0, cL = 0;
        int lastRow = 0;
        for (int i = 0; i < n; ++i) lastRow = std::max(lastRow, L.row[i]);
        for (int i = 0; i < n; ++i) {
            const float h = foot[i].y - L.sole[i] - (s.moveW > 0.01f && !s.leg[i].planted ? (foot[i].y - L.sole[i]) - Lerp(s.leg[i].startH, s.leg[i].landH, 0.5f) : 0.0f);
            hSum += h;
            if (lastRow > 0 && L.row[i] == 0) { hF += h; zF += foot[i].z; ++cF; }
            if (lastRow > 0 && L.row[i] == lastRow) { hB += h; zB += foot[i].z; ++cB; }
            if (L.side[i] > 0) { hR += h; xR += foot[i].x; ++cR; } else { hL += h; xL += foot[i].x; ++cL; }
        }
        if (cF && cB && zF / cF - zB / cB > 0.05f) pT = atan2f(hF / cF - hB / cB, zF / cF - zB / cB);
        if (cR && cL && fabsf(xR / cR - xL / cL) > 0.05f) rT = atan2f(hR / cR - hL / cL, xR / cR - xL / cL) * (n == 2 ? 0.3f : 1.0f);
        lT = std::clamp(0.5f * hSum / n, -0.5f * standH, 0.25f * standH);
        pT = std::clamp(pT, -0.4f, 0.4f);
        rT = std::clamp(rT, -0.25f, 0.25f);
    }
    const float e = reset ? 1.0f : std::min(1.0f, dt / 0.15f);
    s.pitch += (pT - s.pitch) * e; s.roll += (rT - s.roll) * e; s.lift += (lT - s.lift) * e;
    const float c = hipY;
    const Matrix figure = MatrixMultiply(MatrixMultiply(MatrixTranslate(0.0f, -c, 0.0f), MatrixMultiply(MatrixRotateX(-s.pitch), MatrixRotateZ(s.roll))),
                                         MatrixTranslate(0.0f, c + s.lift - drop * s.activeW, 0.0f));
    const Matrix inv = MatrixInvert(figure);
    out.weight = s.activeW;
    out.figure = figure;
    out.run = run;
    for (int i = 0; i < n; ++i) out.foot[i] = Vector3Transform(foot[i], inv);
    s.cached = out;
    statsNow.ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

// ---- .glb rigs ----
namespace {
struct RigInfo {
    bool ok = false;
    Matrix placement{};
    int up[kMaxLegs]{}, lo[kMaxLegs]{};
    Vector3 footLocal[kMaxLegs]{};   // the foot point in the lower bone's frame (where its axis met the ground at rest)
    float upLen[kMaxLegs]{}, loLen[kMaxLegs]{};
    Layout L;
};
std::unordered_map<uint64_t, RigInfo> rigs; // by model generation

bool SameMatrix(const Matrix& a, const Matrix& b) { return memcmp(&a, &b, sizeof(Matrix)) == 0; }
bool StartsWith(const std::string& s, const char* p) { return s.rfind(p, 0) == 0; }

const RigInfo& Rig(const art::ArtModel& m, const Matrix& placement) {
    RigInfo& ri = rigs[m.generation];
    if (ri.L.n > 0 || ri.ok) { if (SameMatrix(ri.placement, placement)) return ri; }
    ri = RigInfo{};
    ri.placement = placement;
    art::Pose rest;
    art::RestPose(m, rest);
    std::vector<Matrix> G(m.nodes.size());
    art::NodeGlobals(m, rest, G.data());
    auto pos = [&](int i) { return Vector3{ G[i].m12, G[i].m13, G[i].m14 }; };
    const Vector3 o = Vector3Transform({ 0, 0, 0 }, placement);
    const float scale = Vector3Length(Vector3Subtract(Vector3Transform({ 1, 0, 0 }, placement), o));
    int n = 0;
    for (int i = 0; i < (int)m.nodes.size() && n < kMaxLegs; ++i) {
        if (!StartsWith(m.nodes[i].name, "shin")) continue;
        const int parent = m.nodes[i].parent;
        if (parent < 0 || !(StartsWith(m.nodes[parent].name, "leg") || StartsWith(m.nodes[parent].name, "thigh"))) continue;
        const Vector3 hip = pos(parent), knee = pos(i), footRest = { knee.x, 0.0f, knee.z };
        if (knee.y <= 1e-3f || hip.y <= knee.y) continue; // not a leg hanging down
        ri.up[n] = parent; ri.lo[n] = i;
        ri.footLocal[n] = Vector3Transform(footRest, MatrixInvert(G[i]));
        ri.upLen[n] = Vector3Distance(hip, knee);
        ri.loLen[n] = Vector3Distance(knee, footRest);
        Layout& L = ri.L;
        L.hip[n] = Vector3Transform(hip, placement);
        L.upper[n] = ri.upLen[n] * scale; L.lower[n] = ri.loLen[n] * scale;
        L.sole[n] = std::max(0.0f, Vector3Transform(footRest, placement).y);
        L.out[n] = 0.0f;
        L.pole[n] = { 0, 0, 1 };      // the rigs' knees bend forward (art-sources quadruped_build.py, the avatar)
        L.side[n] = L.hip[n].x > 0.0f ? 1 : -1;
        L.crouch = 0.97f;             // the rigs stand on their feet already: a slight bend only
        ++n;
    }
    ri.L.n = n;
    for (int i = 0; i < n; ++i) { // rows: rank by z among the legs on the same side (0 = front)
        int rank = 0;
        for (int j = 0; j < n; ++j) if (j != i && ri.L.side[j] == ri.L.side[i] && ri.L.hip[j].z > ri.L.hip[i].z + 1e-4f) ++rank;
        ri.L.row[i] = rank;
    }
    ri.ok = n > 0;
    return ri;
}
} // namespace

bool RigLayout(const art::ArtModel& m, const Matrix& placement, Layout& out) {
    const RigInfo& ri = Rig(m, placement);
    if (!ri.ok) return false;
    out = ri.L;
    return true;
}

void ApplyToRig(const art::ArtModel& m, const Matrix& placement, const Result& r, art::Pose& pose) {
    if (r.weight <= 0.01f) return;
    const auto t0 = std::chrono::steady_clock::now();
    const RigInfo& ri = Rig(m, placement);
    if (!ri.ok || pose.local.size() != m.nodes.size()) return;
    static std::vector<Matrix> G;
    G.resize(m.nodes.size());
    art::NodeGlobals(m, pose, G.data());
    const Matrix pinv = MatrixInvert(placement);
    const Vector3 o = Vector3Transform({ 0, 0, 0 }, pinv);
    auto pos = [&](int i) { return Vector3{ G[i].m12, G[i].m13, G[i].m14 }; };
    auto rot = [&](int i) { return i >= 0 ? QuaternionNormalize(QuaternionFromMatrix(G[i])) : QuaternionIdentity(); };
    // Turn node `i` by world (model-space) rotation q about its joint: local' = P^-1 q P local (P its parent's rotation).
    auto turn = [&](int i, Quaternion P, Quaternion q) {
        Quaternion& lr = pose.local[i].r;
        lr = QuaternionNormalize(QuaternionMultiply(QuaternionMultiply(QuaternionMultiply(QuaternionInvert(P), q), P), lr));
    };
    for (int i = 0; i < ri.L.n; ++i) {
        const int up = ri.up[i], lo = ri.lo[i];
        const Vector3 hip = pos(up), knee = pos(lo), foot = Vector3Transform(ri.footLocal[i], G[lo]);
        Vector3 target = Vector3Transform(r.foot[i], pinv);
        target = Vector3Lerp(foot, target, std::min(r.weight, 1.0f));
        const Vector3 pole = Vector3Normalize(Vector3Subtract(Vector3Transform(ri.L.pole[i], pinv), o));
        const legik::TwoBone sb = legik::SolveTwoBone(hip, target, ri.upLen[i], ri.loLen[i], pole);
        const Vector3 a0 = Vector3Subtract(knee, hip), a1 = Vector3Subtract(sb.knee, hip);
        if (Vector3Length(a0) < 1e-5f || Vector3Length(a1) < 1e-5f) continue;
        const Quaternion qU = QuaternionFromVector3ToVector3(Vector3Normalize(a0), Vector3Normalize(a1));
        const Quaternion Pu = rot(m.nodes[up].parent), Gu = rot(up);
        turn(up, Pu, qU);
        const Vector3 b0 = Vector3RotateByQuaternion(Vector3Subtract(foot, knee), qU), b1 = Vector3Subtract(sb.foot, sb.knee);
        if (Vector3Length(b0) < 1e-5f || Vector3Length(b1) < 1e-5f) continue;
        const Quaternion qW = QuaternionFromVector3ToVector3(Vector3Normalize(b0), Vector3Normalize(b1));
        turn(lo, QuaternionNormalize(QuaternionMultiply(qU, Gu)), qW);
    }
    statsNow.ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

void EndFrame() {
    ++frameNo;
    statsLast = statsNow;
    statsNow = Stats{};
    if (frameNo % 120 == 0)
        for (auto it = states.begin(); it != states.end();) it = it->second.seen + 600 < frameNo ? states.erase(it) : std::next(it);
}

Stats LastFrameStats() { return statsLast; }

} // namespace legs
