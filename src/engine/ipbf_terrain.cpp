#include "ipbf_terrain.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>

namespace Ipbf {

float Heightfield::height(float x, float y, float* hx, float* hy) const {
    if (nx <= 0 || ny <= 0) { if (hx) *hx = 0; if (hy) *hy = 0; return 0.f; }
    const float u = std::clamp((x - x0) / cell, 0.f, (float)std::max(nx - 1, 0)),
                v = std::clamp((y - y0) / cell, 0.f, (float)std::max(ny - 1, 0));
    const int i = std::min((int)u, std::max(nx - 2, 0)), j = std::min((int)v, std::max(ny - 2, 0));
    const int i1 = std::min(i + 1, nx - 1), j1 = std::min(j + 1, ny - 1);
    const float fu = u - i, fv = v - j;
    const float a = h[(size_t)j * nx + i], b = h[(size_t)j * nx + i1], c = h[(size_t)j1 * nx + i], d = h[(size_t)j1 * nx + i1];
    if (hx) *hx = ((b - a) * (1 - fv) + (d - c) * fv) / cell;
    if (hy) *hy = ((c - a) * (1 - fu) + (d - b) * fu) / cell;
    return (a * (1 - fu) + b * fu) * (1 - fv) + (c * (1 - fu) + d * fu) * fv;
}

std::function<float(Vec3, Vec3*)> MakeHeightfieldSdf(const Heightfield& hf) {
    return [hf](Vec3 p, Vec3* n) {
        float hx = 0, hy = 0;
        const float h = hf.height(p.x, p.y, &hx, &hy);
        const float inv = 1.f / std::sqrt(1.f + hx * hx + hy * hy);
        *n = Vec3{ -hx * inv, -hy * inv, inv };
        return (p.z - h) * inv;
    };
}

ContactGapStats GapStats(std::vector<float> g, float spacing) {
    ContactGapStats s;
    s.columns = (int)g.size();
    if (g.empty()) return s;
    std::sort(g.begin(), g.end());
    s.median = g[g.size() / 2];
    s.p95 = g[std::min(g.size() - 1, (size_t)std::ceil(0.95 * (double)g.size()) - 1)];
    s.max = g.back();
    int over = 0;
    for (float x : g) over += x > spacing;
    s.overOne = (float)over / (float)g.size();
    return s;
}

ContactGapStats ContactGap(const std::vector<Vec3>& pos, const std::function<float(Vec3, Vec3*)>& sdf, float colSize,
                           float xMin, float xMax, float zMax, float spacing) {
    std::map<std::pair<int, int>, float> low; // ordered: the same result on any machine
    for (const Vec3& p : pos) {
        if (p.x < xMin || p.x >= xMax || p.z >= zMax) continue;
        Vec3 n;
        const float d = sdf(p, &n);
        const auto key = std::make_pair((int)std::floor(p.x / colSize), (int)std::floor(p.y / colSize));
        auto it = low.find(key);
        if (it == low.end()) low.emplace(key, d);
        else it->second = std::min(it->second, d);
    }
    std::vector<float> g;
    g.reserve(low.size());
    for (const auto& kv : low) g.push_back(kv.second);
    return GapStats(std::move(g), spacing);
}

} // namespace Ipbf

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

namespace {
using namespace Ipbf;
TEST(IpbfTerrain, PlaneSdfExact) {
    Heightfield hf;
    hf.nx = 5; hf.ny = 5; hf.cell = 1.f;
    for (int j = 0; j < 5; ++j)
        for (int i = 0; i < 5; ++i) hf.h.push_back(0.5f * i); // slope 0.5 along x
    const auto sdf = MakeHeightfieldSdf(hf);
    Vec3 n;
    const float d = sdf({ 2.f, 2.f, 2.f }, &n); // h = 1, so 1 m above along z; distance 1 / sqrt(1.25)
    EXPECT_NEAR(d, 1.f / std::sqrt(1.25f), 1e-5f);
    EXPECT_NEAR(n.x, -0.5f / std::sqrt(1.25f), 1e-5f);
    EXPECT_NEAR(n.z, 1.f / std::sqrt(1.25f), 1e-5f);
    const ContactGapStats s = GapStats({ 0.1f, 0.2f, 0.3f, 0.4f, 2.f }, 0.25f);
    EXPECT_FLOAT_EQ(s.median, 0.3f);
    EXPECT_FLOAT_EQ(s.max, 2.f);
    EXPECT_FLOAT_EQ(s.overOne, 0.6f);
}
} // namespace
#endif
