#include "devriver.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>

namespace {
constexpr float kUpLen = 10.0f;    // m upstream of the lip the crest profile shapes the bed (fading over the upper half)
constexpr float kDownLen = 12.0f;  // m past the face's foot, the same
constexpr float kWing = 25.0f;     // m beside the lip the ground is shaped (the cliff's shoulders)
constexpr float kRiser = 0.6f;     // m, a vertical riser's run

float Smooth(float a, float b, float x) {
    const float t = std::clamp((x - a) / (b - a), 0.0f, 1.0f);
    return t * t * (3.0f - 2.0f * t);
}
Vector3 Dir(float latDeg, float lonDeg) {
    const float la = latDeg * DEG2RAD, lo = lonDeg * DEG2RAD;
    return { cosf(la) * cosf(lo), sinf(la), cosf(la) * sinf(lo) };
}
// The fall's own coordinates of a direction: u across the river, s downstream (m).
void Local(const DevRiver::Fall& f, float R, Vector3 dir, float& u, float& s) {
    const Vector3 p = Vector3Scale(Vector3Subtract(dir, f.centre), R);
    u = Vector3DotProduct(p, f.right);
    s = Vector3DotProduct(p, f.down);
}
// The lip's position and crest at u (held past the ends).
void LipAt(const DevRiver::Fall& f, float u, float& s, float& crest) {
    size_t i = 1;
    while (i + 1 < f.lip.size() && f.lip[i].u < u) ++i;
    const auto& a = f.lip[i - 1];
    const auto& b = f.lip[i];
    const float t = std::clamp((u - a.u) / std::max(0.01f, b.u - a.u), 0.0f, 1.0f);
    s = a.s + (b.s - a.s) * t;
    crest = a.crest + (b.crest - a.crest) * t;
}
// The face d m past the lip: fell = the share of the drop the bed has come down, water = the share the water standing
// there has (on a riser: the ledge below it). Returns the face's whole length.
float Profile(const DevRiver::Fall& f, float d, float& fell, float& water) {
    const float drop = f.top - f.foot;
    const float slope = std::tan(std::clamp(f.slopeDeg, 10.0f, 85.0f) * DEG2RAD);
    float pos = 0.0f, acc = 0.0f;
    fell = d < 0.0f ? 0.0f : 1.0f;
    water = d < 0.0f ? 0.0f : 1.0f;
    for (size_t i = 0; i <= f.tiers.size(); ++i) {
        const float share = i < f.tiers.size() ? std::min(f.tiers[i].share, 1.0f - acc) : 1.0f - acc;
        const float run = f.face == DevRiver::Face::Slide ? std::max(kRiser, share * drop / slope) : kRiser;
        if (d >= pos && d < pos + run) { fell = acc + share * (d - pos) / run; water = acc + share; }
        acc += share;
        pos += run;
        if (i < f.tiers.size()) {
            if (d >= pos && d < pos + f.tiers[i].run) fell = water = acc;
            pos += f.tiers[i].run;
        }
    }
    return pos;
}
}

std::unique_ptr<DevRiver> DevRiver::Load(const std::string& path, float radius) {
    std::ifstream in(path);
    if (!in) { fprintf(stderr, "devriver: cannot read %s\n", path.c_str()); return nullptr; }
    auto out = std::make_unique<DevRiver>();
    out->R = radius;
    std::string line;
    int rows = 0, lineNo = 0;
    while (std::getline(in, line)) {
        ++lineNo;
        std::istringstream s(line);
        std::string k;
        if (!(s >> k) || k[0] == '#') continue;
        bool ok = true;
        if (rows > 0) { // a grid row
            const int row = out->ny - rows;
            std::string v = k;
            for (int i = 0; i < out->nx && ok; ++i) {
                if (i > 0) ok = static_cast<bool>(s >> v);
                if (ok && v != "x") { out->delta[row * out->nx + i] = std::strtof(v.c_str(), nullptr); out->mask[row * out->nx + i] = 1.0f; }
            }
            --rows;
        } else if (k == "drop") {
            for (int id; s >> id;) out->drop.push_back(id);
        } else if (k == "link") {
            float aLat, aLon, bLat, bLon;
            Link l{};
            ok = static_cast<bool>(s >> aLat >> aLon >> l.la >> l.wa >> l.da >> bLat >> bLon >> l.lb >> l.wb >> l.db);
            l.a = Dir(aLat, aLon);
            l.b = Dir(bLat, bLon);
            out->links.push_back(l);
        } else if (k == "fall") {
            Fall f;
            std::string face;
            ok = static_cast<bool>(s >> f.top >> f.foot >> face >> f.slopeDeg) && f.top > f.foot;
            f.face = face == "slide" ? Face::Slide : face == "undercut" ? Face::Undercut : Face::Vertical;
            out->falls.push_back(f);
        } else if (k == "lip" || k == "tier" || k == "pool" || k == "boulder") {
            ok = !out->falls.empty();
            if (!ok) {}
            else if (k == "lip") {
                float la, lo, crest;
                ok = static_cast<bool>(s >> la >> lo >> crest);
                out->falls.back().lip.push_back({ Dir(la, lo), crest, 0.0f, 0.0f });
            } else if (k == "tier") {
                Tier t{};
                ok = static_cast<bool>(s >> t.share >> t.run);
                out->falls.back().tiers.push_back(t);
            } else if (k == "pool") {
                Fall& f = out->falls.back();
                ok = static_cast<bool>(s >> f.poolDown >> f.poolSide >> f.poolA >> f.poolB >> f.poolDepth);
            } else {
                Boulder b{};
                ok = static_cast<bool>(s >> b.down >> b.side >> b.radius >> b.height);
                out->falls.back().boulders.push_back(b);
            }
        } else if (k == "rock") {
            float la, lo;
            Rock r{};
            ok = static_cast<bool>(s >> la >> lo >> r.radius >> r.height) && r.radius > 0.0f && r.radius < 16.0f;
            r.dir = Dir(la, lo);
            out->rocks.push_back(r);
        } else if (k == "coast") {
            ok = static_cast<bool>(s >> out->coastTop >> out->coastGamma);
        } else if (k == "valleycut") {
            std::string v;
            s >> v;
            out->valleyCutOff = v == "off";
        } else if (k == "grid") {
            ok = static_cast<bool>(s >> out->lat0 >> out->lon0 >> out->gridCell >> out->nx >> out->ny) && out->nx > 1 && out->ny > 1 && out->gridCell > 0.0f;
            if (ok) {
                out->delta.assign((size_t)out->nx * out->ny, 0.0f);
                out->mask.assign((size_t)out->nx * out->ny, 0.0f);
                rows = out->ny;
            }
        } else if (k == "view") {
            View v;
            ok = static_cast<bool>(s >> v.name >> v.eyeLat >> v.eyeLon >> v.eyeAlt >> v.atLat >> v.atLon >> v.atAlt);
            out->views.push_back(v);
        } else ok = false;
        if (!ok) { fprintf(stderr, "devriver: %s line %d: %s\n", path.c_str(), lineNo, line.c_str()); return nullptr; }
    }
    if (rows > 0 || !out->finish()) { fprintf(stderr, "devriver: %s: incomplete grid or a fall without two lip points\n", path.c_str()); return nullptr; }
    printf("devriver: %s: %zu links replace %zu, %zu falls, grid %dx%d\n", path.c_str(), out->links.size(), out->drop.size(), out->falls.size(), out->nx, out->ny);
    return out;
}

bool DevRiver::finish() {
    for (Fall& f : falls) {
        if (f.lip.size() < 2) return false;
        const Vector3 a = f.lip.front().dir, b = f.lip.back().dir;
        f.centre = Vector3Normalize(Vector3Add(a, b));
        const Vector3 chord = Vector3Subtract(b, a);
        f.right = Vector3Normalize(Vector3Subtract(chord, Vector3Scale(f.centre, Vector3DotProduct(chord, f.centre))));
        f.down = Vector3Normalize(Vector3CrossProduct(f.right, f.centre)); // lat/lon: across x up is downstream (as waterfalls.cpp)
        float lowest = 0.0f;
        for (LipPoint& p : f.lip) { Local(f, R, p.dir, p.u, p.s); lowest = std::min(lowest, p.crest); }
        std::stable_sort(f.lip.begin(), f.lip.end(), [](const LipPoint& x, const LipPoint& y) { return x.u < y.u; });
        f.uMin = f.lip.front().u;
        f.uMax = f.lip.back().u;
        f.bedDepth = std::max(0.8f, -lowest);
        float fell, water;
        f.faceLen = Profile(f, 0.0f, fell, water);
    }
    // Where a fall holds its foot level (past the face, the pool), no link may lie lower: water() overrides the network there,
    // so a step starting inside ended as a vertical jump at the override's edge. The mesher drops steep generated water
    // (voxel.cpp, #613), which left two sheets with torn edges and a dry strip between them (#2516). The step moves downstream.
    for (const Fall& f : falls)
        for (Link& l : links) {
            float lv = 0.0f;
            if (l.la < f.foot && water(l.a, lv) && lv == f.foot) l.la = lv;
            if (l.lb < f.foot && water(l.b, lv) && lv == f.foot) l.lb = lv;
        }
    for (int i = 0; i < (int)rocks.size(); ++i) {
        const Vector3 p = Vector3Scale(rocks[i].dir, R);
        const float e = 1.5f * rocks[i].radius;
        std::vector<uint64_t> keys; // every cell the rock's box touches
        for (int c = 0; c < 8; ++c) keys.push_back(RockCell(p.x + (c & 1 ? e : -e), p.y + (c & 2 ? e : -e), p.z + (c & 4 ? e : -e)));
        std::sort(keys.begin(), keys.end());
        keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
        for (uint64_t k : keys) rockCells[k].push_back(i);
    }
    buildSheets();
    return true;
}

void DevRiver::ground(Vector3 dir, float& h, float& cutOff) const {
    cutOff = 0.0f;
    if (delta.empty()) return;
    const float north = (asinf(std::clamp(dir.y, -1.0f, 1.0f)) - lat0 * DEG2RAD) * R;
    float dLon = atan2f(dir.z, dir.x) - lon0 * DEG2RAD;
    if (dLon > PI) dLon -= 2.0f * PI;
    if (dLon < -PI) dLon += 2.0f * PI;
    const float x = dLon * cosf(lat0 * DEG2RAD) * R / gridCell, y = north / gridCell;
    if (x < 0.0f || y < 0.0f || x >= (float)(nx - 1) || y >= (float)(ny - 1)) return;
    const int i = (int)x, j = (int)y;
    const float fx = x - i, fy = y - j;
    auto bi = [&](const std::vector<float>& g) {
        return Lerp(Lerp(g[j * nx + i], g[j * nx + i + 1], fx), Lerp(g[(j + 1) * nx + i], g[(j + 1) * nx + i + 1], fx), fy);
    };
    if (valleyCutOff) cutOff = bi(mask);
    const float d = bi(delta);
    if (d != 0.0f && h > 0.0f) h = std::max(h + d, std::min(h, 0.3f));
    if (coastTop > 0.0f && h > 0.0f && h < coastTop) h = Lerp(h, std::max(coastTop * std::pow(h / coastTop, coastGamma), std::min(h, 0.3f)), bi(mask));
}

uint64_t DevRiver::RockCell(float x, float y, float z) const {
    auto q = [](float v) { return (uint64_t)(uint32_t)((int)std::floor(v / 32.0f) + (1 << 20)); };
    return q(x) << 42 | q(y) << 21 | q(z);
}

float DevRiver::shape(Vector3 dir, float h, float natural) const {
    if (!rocks.empty()) {
        const Vector3 p = Vector3Scale(dir, R);
        const auto it = rockCells.find(RockCell(p.x, p.y, p.z));
        if (it != rockCells.end()) {
            float lift = 0.0f;
            for (int i : it->second) {
                const Rock& r = rocks[i];
                const float q = Vector3Distance(dir, r.dir) * R / r.radius;
                if (q < 1.0f) lift = std::max(lift, r.height * std::sqrt(std::sqrt(1.0f - q * q)));
            }
            h += lift;
        }
    }
    for (const Fall& f : falls) {
        const float span = std::max(-f.uMin, f.uMax) + kWing + f.faceLen + kDownLen + kUpLen + 20.0f;
        if (Vector3DotProduct(dir, f.centre) < 1.0f - 0.5f * (span / R) * (span / R) - 1e-6f) continue;
        float u, s, sLip, crest;
        Local(f, R, dir, u, s);
        if (Vector3Distance(dir, f.centre) * R > span) continue;
        LipAt(f, u, sLip, crest);
        const float d = s - sLip;
        const float out = std::max({ 0.0f, f.uMin - u, u - f.uMax }); // m beside the lip
        if (d < -kUpLen || d > f.faceLen + kDownLen || out > kWing) continue;
        const float w = d < 0.0f ? Smooth(-kUpLen, -0.5f * kUpLen, d) : 1.0f - Smooth(f.faceLen + 0.5f * kDownLen, f.faceLen + kDownLen, d);
        float fell, water;
        Profile(f, d, fell, water);
        const float drop = f.top - f.foot;
        if (out <= 0.0f) {
            const float bed = f.top - drop * fell + Lerp(crest, -f.bedDepth, fell);
            h = Lerp(h, bed, w);
        } else {
            const float side = w * (1.0f - Smooth(0.6f * kWing, kWing, out));
            const float rock = f.top - drop * fell + 0.3f;
            if (d < 0.0f) { // the shoulders above the lip: back up toward the ground before the rivers' cuts
                const float want = std::min(natural, f.top + 0.3f + 0.6f * std::min(out, 6.0f));
                if (h < want) h = Lerp(h, want, side);
            } else {
                const float limit = rock + 1.2f * out;
                if (h > limit) h = Lerp(h, limit, side);
            }
        }
        if (f.poolDepth > 0.0f && d > 0.0f) {
            const float a = (d - f.poolDown) / f.poolA, b = (u - f.poolSide) / f.poolB, r2 = a * a + b * b;
            if (r2 < 1.0f && d >= f.faceLen - kRiser) h = std::min(h, f.foot - 0.3f - f.poolDepth * (1.0f - r2));
        }
        for (const Boulder& r : f.boulders) {
            const float x = d - r.down, y = u - r.side, q = std::sqrt(x * x + y * y);
            if (q >= 1.45f * r.radius) continue;
            const float ang = std::atan2(y, x), phase = 7.3f * r.down + 3.1f * r.side; // each its own outline
            const float rad = r.radius * (1.0f + 0.22f * std::sin(3.0f * ang + phase) + 0.14f * std::sin(5.0f * ang - 2.0f * phase));
            if (q < rad) h += r.height * std::sqrt(std::sqrt(1.0f - (q / rad) * (q / rad))) * (1.0f + 0.12f * x / rad);
        }
    }
    return h;
}

bool DevRiver::water(Vector3 dir, float& level) const {
    for (const Fall& f : falls) {
        const float span = std::max(-f.uMin, f.uMax) + f.faceLen + kDownLen + kUpLen + 20.0f;
        if (Vector3Distance(dir, f.centre) * R > span) continue;
        float u, s, sLip, crest;
        Local(f, R, dir, u, s);
        LipAt(f, u, sLip, crest);
        const float d = s - sLip;
        if (d > 0.0f && f.poolDepth > 0.0f) {
            const float a = (d - f.poolDown) / f.poolA, b = (u - f.poolSide) / f.poolB;
            if (a * a + b * b < 1.0f && d >= f.faceLen - kRiser) { level = f.foot; return true; }
        }
        if (u < f.uMin || u > f.uMax || d < -kUpLen || d > f.faceLen + kDownLen) continue;
        float fell, share;
        Profile(f, d, fell, share);
        level = f.top - (f.top - f.foot) * share;
        return true;
    }
    return false;
}

void DevRiver::buildSheets() {
    constexpr float kStep = 0.4f;    // m between columns across the lip
    constexpr int kRows = 12;        // down each riser
    for (const Fall& f : falls) {
        Sheet sh;
        const float drop = f.top - f.foot;
        sh.centre = DVec3(f.centre) * (double)(R + f.top - 0.5f * drop);
        sh.down = f.down;
        sh.size = std::max(f.uMax - f.uMin, drop) + f.faceLen;
        float fullest = 0.01f;
        for (const LipPoint& p : f.lip) fullest = std::max(fullest, -p.crest);
        const int cols = std::max(1, (int)std::ceil((f.uMax - f.uMin) / kStep));
        // Each riser: from its lip d0 at the level of the water above to the level below it.
        float d0 = 0.0f, acc = 0.0f;
        for (size_t i = 0; i <= f.tiers.size(); ++i) {
            const float share = i < f.tiers.size() ? std::min(f.tiers[i].share, 1.0f - acc) : 1.0f - acc;
            const float run = f.face == Face::Slide ? std::max(kRiser, share * drop / std::tan(std::clamp(f.slopeDeg, 10.0f, 85.0f) * DEG2RAD)) : kRiser;
            auto point = [&](float u, float t) {
                float sLip, crest;
                LipAt(f, u, sLip, crest);
                // How deep the water passes here: the lip's own crest; on a lower ledge the same, less sharply.
                const float depth = std::max(0.0f, -crest);
                const float flow = std::pow(depth / fullest, 1.5f); // the water split: flow ~ (stage - crest)^1.5
                const float z = f.top - drop * (acc + share * t) + 0.05f * (1.0f - t);
                // A slide lies on its face; a free fall leaves the lip and arcs out, clear of the riser.
                const float outRun = f.face == Face::Slide ? run * t + 0.35f : -0.3f + (kRiser + 0.4f + 0.5f * std::sqrt(depth)) * std::sqrt(t);
                const float s = sLip + d0 + outRun;
                const Vector3 dirPt = Vector3Normalize(Vector3Add(f.centre, Vector3Scale(Vector3Add(Vector3Scale(f.right, u), Vector3Scale(f.down, s)), 1.0f / R)));
                const float alpha = depth <= 0.02f ? 0.0f : 0.35f + 0.65f * std::sqrt(flow);
                return SheetVertex{ DVec3(dirPt) * (double)(R + z), (u - f.uMin) / std::max(0.1f, f.uMax - f.uMin), drop * (acc + share * t), acc + share * t, alpha };
            };
            for (int c = 0; i == 0 && c < cols; ++c) { // the river's last metres, up to the sheet: no gap before the lip
                const float u0 = f.uMin + (f.uMax - f.uMin) * c / cols, u1 = f.uMin + (f.uMax - f.uMin) * (c + 1) / cols;
                auto apron = [&](float u, float back) {
                    SheetVertex v = point(u, 0.0f);
                    float sLip, crest;
                    LipAt(f, u, sLip, crest);
                    const Vector3 d = Vector3Normalize(Vector3Add(f.centre, Vector3Scale(Vector3Add(Vector3Scale(f.right, u), Vector3Scale(f.down, sLip - 0.3f - back)), 1.0f / R)));
                    v.pos = DVec3(d) * (double)(R + f.top + 0.05f);
                    return v;
                };
                const SheetVertex q[4] = { apron(u0, 3.0f), apron(u1, 3.0f), apron(u1, 0.0f), apron(u0, 0.0f) };
                if (q[2].alpha <= 0.0f && q[3].alpha <= 0.0f) continue;
                for (int k : { 0, 1, 2, 0, 2, 3 }) sh.verts.push_back(q[k]);
            }
            for (int c = 0; c < cols; ++c) {
                const float u0 = f.uMin + (f.uMax - f.uMin) * c / cols, u1 = f.uMin + (f.uMax - f.uMin) * (c + 1) / cols;
                for (int r = 0; r < kRows; ++r) {
                    const float t0 = (float)r / kRows, t1 = (float)(r + 1) / kRows;
                    const SheetVertex q[4] = { point(u0, t0), point(u1, t0), point(u1, t1), point(u0, t1) };
                    if (q[0].alpha <= 0.0f && q[1].alpha <= 0.0f) continue;
                    for (int k : { 0, 1, 2, 0, 2, 3 }) sh.verts.push_back(q[k]);
                }
            }
            acc += share;
            d0 += run + (i < f.tiers.size() ? f.tiers[i].run : 0.0f);
        }
        sheets.push_back(std::move(sh));
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <filesystem>
#include <gtest/gtest.h>

// The patch writer's frame (tools/devpatch/make_patch.py): flowing north, the lip's right end is at the greater longitude.
TEST(DevRiver, FallFacesDownstreamOfItsLip) {
    const std::string path = (std::filesystem::temp_directory_path() / "devriver_fall_frame.patch").string();
    std::ofstream(path) << "fall 20 10 vertical 85\nlip 0 -0.01 -0.5\nlip 0 0.01 -0.5\n";
    const auto d = DevRiver::Load(path, 60000.0f);
    std::filesystem::remove(path);
    ASSERT_TRUE(d);
    float north = 0.0f, south = 0.0f;
    ASSERT_TRUE(d->water(Dir(0.005f, 0.0f), north));
    ASSERT_TRUE(d->water(Dir(-0.005f, 0.0f), south));
    EXPECT_FLOAT_EQ(north, 10.0f);
    EXPECT_FLOAT_EQ(south, 20.0f);
}

TEST(DevRiver, LinksHoldTheFootLevelWhereTheFallDoes) {
    const std::string path = (std::filesystem::temp_directory_path() / "devriver_fall_foot.patch").string();
    // Flowing north: a step 4..6 m past the lip (inside the fall's apron), one 31 m past it, and the upper river.
    std::ofstream(path) << "fall 20 10 vertical 85\nlip 0 -0.01 -0.5\nlip 0 0.01 -0.5\n"
                           "link 0.004 0 10 5 1 0.006 0 8.8 5 1\n"
                           "link 0.03 0 8.8 5 1 0.032 0 7.6 5 1\n"
                           "link -0.03 0 20 5 1 -0.004 0 20 5 1\n";
    const auto d = DevRiver::Load(path, 60000.0f);
    std::filesystem::remove(path);
    ASSERT_TRUE(d);
    ASSERT_EQ(d->links.size(), 3u);
    EXPECT_FLOAT_EQ(d->links[0].la, 10.0f);
    EXPECT_FLOAT_EQ(d->links[0].lb, 10.0f);
    EXPECT_FLOAT_EQ(d->links[1].la, 8.8f);
    EXPECT_FLOAT_EQ(d->links[1].lb, 7.6f);
    EXPECT_FLOAT_EQ(d->links[2].lb, 20.0f);
}
#endif
