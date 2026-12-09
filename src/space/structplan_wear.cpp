// (#3244 E12 C32) Wear: monotone keyed removal by role, durability and height; design note §5.1
// wall-line parts (wall, trim, window, door) follow a smooth top profile (C33)
#include "structplan.h"
#include "decor.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <string>
#include <tuple>
#include <vector>

namespace {

uint32_t fmix32(uint32_t h) {
    h ^= h >> 16;
    h *= 0x85ebca6bu;
    h ^= h >> 13;
    h *= 0xc2b2ae35u;
    h ^= h >> 16;
    return h;
}

uint32_t Hash(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdull; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ull; x ^= x >> 33;
    return (uint32_t)x;
}

// (C33) The wall-top profile needs a value that varies slowly along a wall line, so it is drawn from a lattice of
// hashed corners (one lattice step per 3 bu = 6 cells) instead of the per-part draw u, which would pit the wall.
float Lattice(unsigned seed, int ix, int iz) {
    uint32_t h = Hash((uint64_t)seed * 0x9e3779b97f4a7c15ull ^ 0x5157ull);
    for (int key : { ix, iz })
        h = fmix32(h ^ ((uint32_t)key * 0x9e3779b1u));
    return (h >> 8) * (1.0f / 16777216.0f); // 0..1
}

// (C33) Bilinear value noise over the lattice, smoothstep-eased: 0..1.
float ValueNoise(unsigned seed, float x, float z) {
    const int ix = (int)std::floor(x), iz = (int)std::floor(z);
    const float fx = x - ix, fz = z - iz;
    const float tx = fx * fx * (3.f - 2.f * fx);
    const float tz = fz * fz * (3.f - 2.f * fz);
    const float a = Lattice(seed, ix, iz), b = Lattice(seed, ix + 1, iz);
    const float c = Lattice(seed, ix, iz + 1), d = Lattice(seed, ix + 1, iz + 1);
    return (a + (b - a) * tx) + ((c + (d - c) * tx) - (a + (b - a) * tx)) * tz;
}

float WearRate(SpRole role) {
    switch (role) {
        case SpRole::Wall: return 0.8f;
        case SpRole::Plinth: return 0.25f;
        case SpRole::Trim: return 0.8f;
        case SpRole::Window: return 1.5f;
        case SpRole::Door: return 2.0f;
        case SpRole::Floor: return 1.0f;
        case SpRole::Roof: return 1.4f;
        case SpRole::Column: return 0.5f;
    }
    return 1.0f;
}

std::string WearItem(const Part& p) {
    if (p.type == PartType::Decor || p.type == PartType::DecorTall) {
        const DecorEntry* e = Decor_Get(p.material);
        return e ? e->item : "stone_brick";
    }
    if (p.material < BuildMaterialCount()) return GetBuildMaterial(p.material).item;
    return "stone_brick";
}

} // namespace

void StructPlan_Wear(SpBuilt& out, const SiteBrief& brief, unsigned seed) {
    const float w = std::clamp(brief.wear, 0.f, 1.f);
    if (w <= 0.f) return;

    if (out.parts.empty()) return;

    int topY = 1;
    for (const Part& p : out.parts) topY = std::max(topY, p.origin.y + 1);
    auto rise = [topY](const Part& p) { return (p.origin.y + 0.5f) / (float)topY; };

    std::vector<Part> keptParts;
    std::vector<SpRole> keptRoles;
    keptParts.reserve(out.parts.size());
    keptRoles.reserve(out.roles.size());

    for (size_t i = 0; i < out.parts.size(); ++i) {
        const Part& p = out.parts[i];
        const SpRole role = out.roles[i];

        const float height = 0.35f + 1.3f * rise(p);
        const float rate = WearRate(role);
        const std::string item = WearItem(p);
        // building_wear.txt is 0..1 (glass 0.1, plaster 0.2, stone 0.9); the design note §5.1 rule wants 0.4..2+
        // (glass 0.4, plaster 0.6, stone 1.5): map it there (GUESS scale; at 0..1 w 0.4 left only plinths).
        const float d = 0.4f + 1.6f * StructWear_Durability(item, brief.culture);

        const float f = std::clamp(w * rate / d * height, 0.f, 1.f);

        bool drop = false;
        if (role == SpRole::Wall || role == SpRole::Trim || role == SpRole::Window || role == SpRole::Door) {
            // (C33) The wall line is cut by one smooth top profile: s grows with w (monotone), and the noise over the
            // wall-column lattice (3 bu a step) makes the cut follow the wall instead of pitting it part by part.
            const float s = w * rate / d;
            const int bx = p.origin.x >= 0 ? p.origin.x / 2 : (p.origin.x - 1) / 2;
            const int bz = p.origin.z >= 0 ? p.origin.z / 2 : (p.origin.z - 1) / 2;
            const float n = ValueNoise(seed, bx / 3.0f, bz / 3.0f); // 0..1
            drop = (1.0f - rise(p)) < s * (0.4f + 0.8f * n);
        } else {
            // Chain each key through the mixer so (1,2,3) and (3,2,1) draw different numbers.
            uint32_t h = Hash((uint64_t)seed * 0x9e3779b97f4a7c15ull);
            for (int key : { p.origin.x, p.origin.y, p.origin.z, (int)p.type })
                h = fmix32(h ^ ((uint32_t)key * 0x9e3779b1u));
            const float u = (h >> 8) * (1.0f / 16777216.0f);
            drop = u < f;
        }

        if (!drop) {
            keptParts.push_back(p);
            keptRoles.push_back(role);
        }
    }

    out.parts.swap(keptParts);
    out.roles.swap(keptRoles);

    if (!out.parts.empty()) {
        std::map<std::tuple<int, int, int>, std::vector<int>> owners;
        std::vector<std::vector<std::tuple<int, int, int>>> cellsOf(out.parts.size());
        for (int i = 0; i < (int)out.parts.size(); ++i) {
            std::vector<std::pair<Int3, CellShape>> footprint;
            Plot::Footprint(out.parts[i], footprint);
            for (const auto& cell : footprint) {
                owners[{ cell.first.x, cell.first.y, cell.first.z }].push_back(i);
                cellsOf[i].push_back({ cell.first.x, cell.first.y, cell.first.z });
            }
        }

        std::vector<bool> supported(out.parts.size(), false);
        std::vector<int> queue;
        for (int i = 0; i < (int)out.parts.size(); ++i)
            for (const auto& c : cellsOf[i])
                if (std::get<1>(c) == 0) { supported[i] = true; queue.push_back(i); break; }
        static const int kStep[6][3] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };
        for (size_t head = 0; head < queue.size(); ++head) {
            for (const auto& c : cellsOf[queue[head]])
                for (const auto& s : kStep) {
                    auto found = owners.find({ std::get<0>(c) + s[0], std::get<1>(c) + s[1], std::get<2>(c) + s[2] });
                    if (found == owners.end()) continue;
                    for (int partIndex : found->second)
                        if (!supported[partIndex]) { supported[partIndex] = true; queue.push_back(partIndex); }
                }
        }

        std::vector<Part> kept;
        std::vector<SpRole> keptRoles;
        kept.reserve(out.parts.size());
        keptRoles.reserve(out.roles.size());
        for (int i = 0; i < (int)out.parts.size(); ++i) {
            if (supported[i]) {
                kept.push_back(out.parts[i]);
                keptRoles.push_back(out.roles[i]);
            } else {
                ++out.repaired;
            }
        }
        out.parts.swap(kept);
        out.roles.swap(keptRoles);
    }
}
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <set>
#include <tuple>
#include <vector>

TEST(StructWear, MonotoneSweep) {
    for (unsigned seed = 1; seed <= 10; ++seed) {
        SiteBrief brief;
        brief.building = "hall";
        brief.culture = "medieval";
        brief.size = "medium";
        brief.storeys = 2;

        std::set<std::tuple<int, int, int, int, int>> prevKeys;
        std::set<std::tuple<int, int, int, int, int>> keys0;
        std::set<std::tuple<int, int, int, int, int>> keys80;
        bool first = true;

        for (float w : { 0.f, 0.2f, 0.4f, 0.6f, 0.8f, 1.0f }) {
            brief.wear = w;
            SpBuilt out;
            std::vector<SpIssue> iss;
            ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, iss));
            ASSERT_EQ(out.roles.size(), out.parts.size());

            std::set<std::tuple<int, int, int, int, int>> keys;
            for (size_t i = 0; i < out.parts.size(); ++i) {
                keys.insert(std::make_tuple((int)out.parts[i].type,
                                           out.parts[i].origin.x,
                                           out.parts[i].origin.y,
                                           out.parts[i].origin.z,
                                           (int)out.parts[i].orient));
            }

            if (w == 0.f) keys0 = keys;
            if (w == 0.8f) keys80 = keys;

            if (!first) {
                for (auto k : keys) {
                    if (prevKeys.find(k) == prevKeys.end()) {
                        ADD_FAILURE() << "seed " << seed << " w " << w << " key not in previous set";
                    }
                }
            }
            prevKeys = keys;
            first = false;
        }

        ASSERT_LT(keys80.size(), keys0.size());
    }
}

// (C33) A wall column that survives wear keeps its lower blocks: the profile lowers the top, it never pits the wall.
TEST(StructWear, WallColumnsHaveNoGaps) {
    bool sawPartialColumn = false;

    for (unsigned seed = 1; seed <= 10; ++seed) {
        SiteBrief brief;
        brief.building = "hall";
        brief.culture = "medieval";
        brief.size = "medium";
        brief.storeys = 2;

        std::map<std::pair<int, int>, std::vector<int>> cols0, colsHalf;
        for (float w : { 0.f, 0.5f }) {
            brief.wear = w;
            SpBuilt out;
            std::vector<SpIssue> iss;
            ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, iss));

            auto& cols = w == 0.f ? cols0 : colsHalf;
            for (size_t i = 0; i < out.parts.size(); ++i) {
                if (out.roles[i] != SpRole::Wall || out.parts[i].type != PartType::Block) continue;
                cols[{ out.parts[i].origin.x, out.parts[i].origin.z }].push_back(out.parts[i].origin.y);
            }
        }
        for (auto& kv : cols0) std::sort(kv.second.begin(), kv.second.end());
        for (auto& kv : colsHalf) std::sort(kv.second.begin(), kv.second.end());

        for (const auto& kv : cols0) {
            const auto kept = colsHalf.find(kv.first);
            const size_t m = kept == colsHalf.end() ? 0 : kept->second.size();
            if (m > kv.second.size()) {
                ADD_FAILURE() << "seed " << seed << " column " << kv.first.first << "," << kv.first.second
                              << " has a gap";
                continue;
            }
            for (size_t i = 0; i < m; ++i)
                if (kept->second[i] != kv.second[i]) {
                    ADD_FAILURE() << "seed " << seed << " column " << kv.first.first << "," << kv.first.second
                                  << " has a gap";
                    break;
                }
            if (m > 0 && m < kv.second.size()) sawPartialColumn = true;
        }
    }

    EXPECT_TRUE(sawPartialColumn);
}
#endif // RAYLIBGAME_UNIT_TESTS
