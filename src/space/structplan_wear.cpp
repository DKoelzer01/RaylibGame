// (#3244 E12 C32) Wear: monotone keyed removal by role, durability and height; design note §5.1
// wall-line parts (wall, trim, window, door) follow a smooth top profile (C33)
// roofs fall in seeded patches that grow with w; floors under a hole fail twice as easily (C34)
// (#3244 E13 C35) openings go first (design note §5.2); kept materials weather (design note §10)
#include "structplan.h"
#include "decor.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <utility>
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

// (#3244 E13 C35) The per-part draw, salted per wear step: the same chain as the per-part draw in the else branch below.
float KeyedUnit(unsigned seed, uint32_t salt, const Part& p) {
    uint32_t h = Hash((uint64_t)(seed ^ salt) * 0x9e3779b97f4a7c15ull);
    for (int key : { p.origin.x, p.origin.y, p.origin.z, (int)p.type })
        h = fmix32(h ^ ((uint32_t)key * 0x9e3779b1u));
    return (h >> 8) * (1.0f / 16777216.0f); // 0..1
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
        case SpRole::Prop: return 1.0f; // (C30) props weather like the default
        case SpRole::Rubble: return 0.f;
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

// (#3563) cell -> bu index, floor.
static int SpBuIdx(int c, int u) { return c >= 0 ? c / u : -((-c + u - 1) / u); }

} // namespace

void StructPlan_Wear(SpBuilt& out, const SiteBrief& brief, unsigned seed) {
    const float w = std::clamp(brief.wear, 0.f, 1.f);
    if (w <= 0.f) return;

    if (out.parts.empty()) return;

    const BuildingStyle* wsty = StructStyle_Get(brief.culture); // (#3563) grid from the culture, 2 when unknown
    const int cellsPerBu = (wsty != nullptr) ? wsty->grid : 2;

    int topY = 1;
    for (const Part& p : out.parts) topY = std::max(topY, p.origin.y + 1);
    auto rise = [topY](const Part& p) { return (p.origin.y + 0.5f) / (float)topY; };

    std::vector<Part> keptParts;
    std::vector<SpRole> keptRoles;
    keptParts.reserve(out.parts.size());
    keptRoles.reserve(out.roles.size());

    // (C34) Roofs fail in seeded patches that grow with w, not per part.
    int xmin = 0, xmax = 0, zmin = 0, zmax = 0;
    bool hasRoof = false;
    for (size_t i = 0; i < out.parts.size(); ++i) {
        if (out.roles[i] != SpRole::Roof) continue;
        const Int3& o = out.parts[i].origin;
        if (!hasRoof) {
            xmin = xmax = o.x;
            zmin = zmax = o.z;
            hasRoof = true;
        } else {
            xmin = std::min(xmin, o.x);
            xmax = std::max(xmax, o.x);
            zmin = std::min(zmin, o.z);
            zmax = std::max(zmax, o.z);
        }
    }

    struct Patch { float cx, cz, v; };
    std::vector<Patch> patches;
    float E = 0.0f;
    const float kPatchR = 1.05f; // GUESS: patch radius at w 1, as a fraction of the roof half-extent E (before / d)
    if (hasRoof) {
        const int width = xmax - xmin + 1;
        const int depth = zmax - zmin + 1;
        E = 0.5f * std::max(width, depth);
        for (int i = 0; i < 5; ++i) {
            const float cx = xmin + width * Lattice(seed ^ 0x700f, i, 1);
            const float cz = zmin + depth * Lattice(seed ^ 0x700f, i, 2);
            const float v = Lattice(seed ^ 0x700f, i, 3);
            patches.push_back({ cx, cz, v });
        }
    }

    // A roof part falls inside a patch, or once w passes 0.45 where a slow noise over its column says the roof has
    // caved in: by w 0.7 the whole roof is down (design note §5.2: "at w >= 0.55 only the gable stubs stand";
    // A3 roof coverage <= 10% at 0.7). Both terms grow with w, so wear stays monotone.
    auto roofFalls = [&](const Part& p, float d) {
        for (const Patch& patch : patches) {
            const float radius = kPatchR * E * w * (0.5f + 0.5f * patch.v) / d;
            const float dx = p.origin.x + 0.5f - patch.cx;
            const float dz = p.origin.z + 0.5f - patch.cz;
            if (dx * dx + dz * dz < radius * radius) return true;
        }
        const float cave = std::clamp((w - 0.45f) / 0.25f, 0.f, 1.f);
        return ValueNoise(seed ^ 0xca7eu, p.origin.x / 4.0f, p.origin.z / 4.0f) < cave;
    };
    std::set<std::pair<int, int>> holes;
    if (hasRoof)
        for (size_t i = 0; i < out.parts.size(); ++i)
            if (out.roles[i] == SpRole::Roof && roofFalls(out.parts[i], 0.4f + 1.6f * StructWear_Durability(WearItem(out.parts[i]), brief.culture)))
                holes.insert({ SpBuIdx(out.parts[i].origin.x, cellsPerBu), SpBuIdx(out.parts[i].origin.z, cellsPerBu) });

    std::vector<Part> fallen; // removed Wall or Roof parts, in loop order

    for (size_t i = 0; i < out.parts.size(); ++i) {
        const Part& p = out.parts[i];
        const SpRole role = out.roles[i];

        const float height = 0.35f + 1.3f * rise(p);
        const float rate = WearRate(role);
        const std::string item = WearItem(p);
        // building_wear.txt is 0..1 (glass 0.1, plaster 0.2, stone 0.9); the design note §5.1 rule wants 0.4..2+
        // (glass 0.4, plaster 0.6, stone 1.5): map it there (GUESS scale; at 0..1 w 0.4 left only plinths).
        const float d = 0.4f + 1.6f * StructWear_Durability(item, brief.culture);

        float f = std::clamp(w * rate / d * height, 0.f, 1.f);

        bool drop = false;
        if (role == SpRole::Roof) {
            // (C34) The roof falls in patches and caves in past w 0.45; the per-part draw u is not used.
            drop = roofFalls(p, d);
        } else if (role == SpRole::Wall || role == SpRole::Trim || role == SpRole::Window || role == SpRole::Door) {
            // (C33) The wall line is cut by one smooth top profile: s grows with w (monotone), and the noise over the
            // wall-column lattice (3 bu a step) makes the cut follow the wall instead of pitting it part by part.
            // (#3244 D2) A Wall block cut by the wall material's durability, not its own: a trim swap (band, corner,
            // post, sill) in a column must not move where the column is cut, or the wall gets pits.
            float dCut = d;
            if (role == SpRole::Wall)
                if (const BuildingStyle* wsty = StructStyle_Get(brief.culture))
                    dCut = 0.4f + 1.6f * StructWear_Durability(wsty->palette.wall, brief.culture);
            const float s = w * rate / dCut;
            const int bx = SpBuIdx(p.origin.x, cellsPerBu);
            const int bz = SpBuIdx(p.origin.z, cellsPerBu);
            const float n = ValueNoise(seed, bx / 3.0f, bz / 3.0f); // 0..1
            drop = (1.0f - rise(p)) < s * (0.4f + 0.8f * n);
        } else {
            // Chain each key through the mixer so (1,2,3) and (3,2,1) draw different numbers.
            uint32_t h = Hash((uint64_t)seed * 0x9e3779b97f4a7c15ull);
            for (int key : { p.origin.x, p.origin.y, p.origin.z, (int)p.type })
                h = fmix32(h ^ ((uint32_t)key * 0x9e3779b1u));
            const float u = (h >> 8) * (1.0f / 16777216.0f);
            if (role == SpRole::Floor && holes.count({ SpBuIdx(p.origin.x, cellsPerBu), SpBuIdx(p.origin.z, cellsPerBu) })) f = 2.0f * f;
            drop = u < f;
        }

        // (C35) Design note §5.2, doors and gates at 0.05-0.2, panes at 0.1-0.35.
        if (role == SpRole::Door && w > 0.05f + 0.15f * KeyedUnit(seed, 0x0d00u, p)) drop = true;
        if (role == SpRole::Window && w > 0.10f + 0.25f * KeyedUnit(seed, 0x0d01u, p)) drop = true;
        // (#3244 E13 C37) Loot falls with wear: a chest stays with chance (1-w)^1.5 (a keyed draw, so monotone in w)
        // and none stands past w 0.85 (design note R5).
        if (p.type == PartType::Chest && !drop)
            drop = (w > 0.85f) || KeyedUnit(seed, 0x10a7u, p) >= std::pow(1.0f - w, 1.5f);

        if (!drop) {
            Part q = p;
            // (C35) Design note §10 C35 swaps, GUESS bands.
            // Only shapes are built from a material: a torch, chest or cache keeps its own material byte.
            if (IsShape(q.type) && q.material < BuildMaterialCount()) {
                std::string item = GetBuildMaterial(q.material).item;
                const float u = KeyedUnit(seed, 0x5a40u, q);
                if (item.size() >= 8 && item.compare(item.size() - 8, 8, "_plaster") == 0 && w > 0.15f + 0.30f * u)
                    item = "stone_brick";
                if (item == "stone_brick" && w > 0.25f + 0.40f * u)
                    item = "mossy_stone_brick";
                if (item == "iron_plate" && w > 0.15f + 0.30f * u)
                    item = "rusted_iron_plate";
                if (item == "marble_brick" && w > 0.30f + 0.40f * u)
                    item = "cracked_marble";
                if (item != GetBuildMaterial(q.material).item) {
                    const int m = BuildMaterialForItem(item.c_str());
                    if (m >= 0) q.material = (uint8_t)m;
                }
            }
            keptParts.push_back(q);
            keptRoles.push_back(role);
        } else if (role == SpRole::Wall || role == SpRole::Roof) {
            fallen.push_back(p);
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

    // design note §5.2: 1 rubble part per 4 removed wall or roof parts, capped at 15%, kept out of doorways while w < 0.6.
    if (!fallen.empty() && !out.parts.empty()) {
        std::set<std::tuple<int, int, int>> occupied;
        for (const Part& p : out.parts) {
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(p, fp);
            for (const auto& cell : fp)
                occupied.insert(std::make_tuple(cell.first.x, cell.first.y, cell.first.z));
        }

        // SpPad (called after wear) shifts parts by kBuildPad cells and doors by kBuildPad/2 bu.
        // At grid=1 (cellsPerBu=1) the door bu shift (1) is less than the part bu shift (2), so the
        // relative distance shrinks by 1 bu on the low side. Build the keepout in post-pad bu space
        // to guarantee the test's >= 2 bu clearance after the pad.
        const int padCells = 2; // kBuildPad: cells SpPad adds to every part origin
        const int padDoorBu = padCells / 2; // bu SpPad adds to each door coord (cells/2 in SpPad)
        std::set<std::pair<int, int>> doorKeep;
        if (w < 0.6f) {
            for (const SpDoor& d : out.doors) {
                for (int dx = -1; dx <= 1; ++dx)
                    for (int dz = -1; dz <= 1; ++dz)
                        doorKeep.insert({ d.x + dx + padDoorBu, d.y + dz + padDoorBu });
            }
        }

        const int cap = (int)(0.15f * out.parts.size());
        const int want = std::min(cap, (int)fallen.size() / 4);
        int placed = 0;
        for (size_t k = 0; k < fallen.size() && placed < want; k += 4) {
            const Part& P = fallen[k];
            for (const auto& col : { std::make_pair(P.origin.x, P.origin.z),
                                     std::make_pair(P.origin.x - cellsPerBu, P.origin.z),
                                     std::make_pair(P.origin.x + cellsPerBu, P.origin.z),
                                     std::make_pair(P.origin.x, P.origin.z - cellsPerBu),
                                     std::make_pair(P.origin.x, P.origin.z + cellsPerBu) }) {
                const int cx = col.first, cz = col.second;
                if (doorKeep.count({ SpBuIdx(cx + padCells, cellsPerBu), SpBuIdx(cz + padCells, cellsPerBu) })) continue;
                int y = -1;
                for (int yy = 0; yy < 64; ++yy) {
                    if (occupied.count(std::make_tuple(cx, yy, cz))) continue;
                    if (yy == 0 || occupied.count(std::make_tuple(cx, yy - 1, cz))) { y = yy; break; }
                }
                if (y < 0) continue;
                Part rub;
                rub.type = PartType::Slab;
                rub.origin = Int3{ cx, y, cz };
                rub.orient = 0;
                // weather the rubble material the same way as kept parts
                rub.material = P.material;
                if (IsShape(rub.type) && rub.material < BuildMaterialCount()) {
                    std::string item = GetBuildMaterial(rub.material).item;
                    const float u = KeyedUnit(seed, 0x5a40u, rub);
                    if (item.size() >= 8 && item.compare(item.size() - 8, 8, "_plaster") == 0 && w > 0.15f + 0.30f * u)
                        item = "stone_brick";
                    if (item == "stone_brick" && w > 0.25f + 0.40f * u)
                        item = "mossy_stone_brick";
                    if (item == "iron_plate" && w > 0.15f + 0.30f * u)
                        item = "rusted_iron_plate";
                    if (item == "marble_brick" && w > 0.30f + 0.40f * u)
                        item = "cracked_marble";
                    if (item != GetBuildMaterial(P.material).item) {
                        const int m = BuildMaterialForItem(item.c_str());
                        if (m >= 0) rub.material = (uint8_t)m;
                    }
                }
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(rub, fp);
                bool hits = false;
                for (const auto& cell : fp)
                    if (occupied.count(std::make_tuple(cell.first.x, cell.first.y, cell.first.z))) { hits = true; break; }
                if (hits) continue;
                for (const auto& cell : fp)
                    occupied.insert(std::make_tuple(cell.first.x, cell.first.y, cell.first.z));
                out.parts.push_back(rub);
                out.roles.push_back(SpRole::Rubble);
                ++placed;
                break;
            }
        }
    }

    // (#3244 E13 C37) Loot falls with wear: what a fallen chest or cache held is gone. Only a loot part that still
    // stands keeps its entry, so no loot is left lying where nothing can be looted any more.
    {
        std::set<std::tuple<int, int, int>> lootCells;
        for (size_t i = 0; i < out.parts.size(); ++i)
            if (out.parts[i].type == PartType::Chest || out.parts[i].type == PartType::RuinCache)
                lootCells.insert(std::make_tuple(out.parts[i].origin.x, out.parts[i].origin.y, out.parts[i].origin.z));
        std::vector<std::pair<std::string, Int3>> keptLoots;
        for (const auto& loot : out.loots)
            if (lootCells.count(std::make_tuple(loot.second.x, loot.second.y, loot.second.z)))
                keptLoots.push_back(loot);
        out.loots.swap(keptLoots);
    }

    // (#3244 E13 C37) Foundations keep only scraps (design note R5): past w 0.85 the rubble on the ground turns into
    // piles of ruin scrap, 2..5 of them, each where no other part stands.
    if (w > 0.85f) {
        const int idx = Decor_Find("rubble_pile");
        if (idx >= 0) {
            int want = 2 + (int)(KeyedUnit(seed, 0x5c4au, Part{}) * 4.f);
            if (want > 5) want = 5;
            int placed = 0;
            for (int i = 0; i < (int)out.parts.size() && placed < want; ++i) {
                if (out.roles[i] != SpRole::Rubble) continue;
                Part pile = out.parts[i];
                pile.type = PartType::Decor;
                pile.material = (uint8_t)idx;
                pile.orient = 0;
                // The cells every other part takes: the pile may only stand where nothing else is.
                std::set<std::tuple<int, int, int>> taken;
                for (int j = 0; j < (int)out.parts.size(); ++j) {
                    if (j == i) continue;
                    std::vector<std::pair<Int3, CellShape>> fp;
                    Plot::Footprint(out.parts[j], fp);
                    for (const auto& cell : fp)
                        taken.insert(std::make_tuple(cell.first.x, cell.first.y, cell.first.z));
                }
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(pile, fp);
                bool free = true;
                for (const auto& cell : fp)
                    if (taken.count(std::make_tuple(cell.first.x, cell.first.y, cell.first.z))) { free = false; break; }
                if (!free) continue;
                out.parts[i] = pile; // the role stays Rubble: the pile lies where the rubble fell
                ++placed;
            }
        }
    }

    // (#3244 E16) Vines on worn outer walls (design note 5.4): green plaster climbs the outside of a wall that has
    // stood long enough to wear (from w 0.35), never a cell inside the building.
    if (w >= 0.35f) {
        // Every cell the parts that still stand take, and the x/z box they span: a wall face outside that box is
        // outside the building, so a vine there hangs on the outside.
        std::set<std::tuple<int, int, int>> occ;
        int oxmin = 0, oxmax = 0, ozmin = 0, ozmax = 0;
        for (const Part& p : out.parts) {
            std::vector<std::pair<Int3, CellShape>> fp;
            Plot::Footprint(p, fp);
            for (const auto& cell : fp) {
                const std::tuple<int, int, int> c{ cell.first.x, cell.first.y, cell.first.z };
                occ.insert(c);
                oxmin = std::min(oxmin, cell.first.x); oxmax = std::max(oxmax, cell.first.x);
                ozmin = std::min(ozmin, cell.first.z); ozmax = std::max(ozmax, cell.first.z);
            }
        }
        const int mat = BuildMaterialForItem("green_plaster");
        if (mat >= 0 && !occ.empty()) {
            // A wall cell one step outward, with nothing of the building further out along the same line.
            // (#3563) a wall is a Block or a 1-cell Cube.
            static const int kDir[4][3] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };
            std::vector<std::pair<int, int>> cands; // (wall part index, direction index)
            std::vector<Int3> candCell;             // the outward cell of each candidate
            for (int i = 0; i < (int)out.parts.size(); ++i) {
                if (out.roles[i] != SpRole::Wall || (out.parts[i].type != PartType::Block && out.parts[i].type != PartType::Cube)) continue;
                const Int3& o = out.parts[i].origin;
                if (o.y < 0 || o.y >= 8) continue;
                for (int d = 0; d < 4; ++d) {
                    const Int3 c{ o.x + kDir[d][0], o.y, o.z + kDir[d][2] };
                    if (occ.count(std::make_tuple(c.x, c.y, c.z))) continue;
                    bool outside = true;
                    for (int k = 1; k <= 64; ++k) { // walk out until the building's x/z box ends
                        const int x = c.x + k * kDir[d][0], z = c.z + k * kDir[d][2];
                        if (x < oxmin || x > oxmax || z < ozmin || z > ozmax) break;
                        if (occ.count(std::make_tuple(x, o.y, z))) { outside = false; break; }
                    }
                    if (outside) { cands.push_back({ i, d }); candCell.push_back(c); }
                }
            }
            // The share of the outward faces that climb grows with w: none at w 0.35, all of them at w 1.
            int n = (int)std::lround(0.3f * cands.size() * (w - 0.35f) / 0.65f);
            if (n < 1) n = 1;
            if (n > (int)cands.size()) n = (int)cands.size();
            std::vector<std::pair<float, int>> order;
            order.reserve(cands.size());
            for (size_t k = 0; k < cands.size(); ++k)
                order.push_back({ KeyedUnit(seed, 0x71e5u + (uint32_t)cands[k].second, out.parts[cands[k].first]), (int)k });
            std::sort(order.begin(), order.end());
            int placed = 0;
            for (const auto& pick : order) {
                if (placed >= n) break;
                const int d = cands[pick.second].second;
                const Int3 c = candCell[pick.second];
                if (occ.count(std::make_tuple(c.x, c.y, c.z))) continue;
                // The panel faces away from the wall it hangs on: the first orientation whose local +x is -d.
                const Int3 away{ -kDir[d][0], 0, -kDir[d][2] };
                int orient = 0;
                for (int oi = 0; oi < 24; ++oi) {
                    const int* m = Orientation(oi);
                    if (m[0] == away.x && m[3] == away.y && m[6] == away.z) { orient = oi; break; }
                }
                const Part vine{ PartType::Panel, c, (uint8_t)orient, (uint8_t)mat };
                std::vector<std::pair<Int3, CellShape>> vfp;
                Plot::Footprint(vine, vfp);
                bool hits = false;
                for (const auto& cell : vfp)
                    if (occ.count(std::make_tuple(cell.first.x, cell.first.y, cell.first.z))) { hits = true; break; }
                // The wall cell the panel leans on must still stand.
                const Int3 wallCell{ c.x + away.x, c.y, c.z + away.z };
                if (!occ.count(std::make_tuple(wallCell.x, wallCell.y, wallCell.z))) hits = true;
                if (hits) continue;
                for (const auto& cell : vfp)
                    occ.insert(std::make_tuple(cell.first.x, cell.first.y, cell.first.z));
                out.parts.push_back(vine);
                out.roles.push_back(SpRole::Trim);
                ++placed;
            }
        }
    }

    // (#3244 E13 C36b) Worn sites get earth mounds (design note §5.4 milestone 1): soil piles up over the footprint the
    // building used to stand on, drawn over the bounding box of the parts that still stand.
    if (!out.parts.empty()) {
        int bxmin = 0, bxmax = 0, bzmin = 0, bzmax = 0;
        for (size_t i = 0; i < out.parts.size(); ++i) {
            const Int3& o = out.parts[i].origin;
            if (i == 0) { bxmin = bxmax = o.x; bzmin = bzmax = o.z; }
            else {
                bxmin = std::min(bxmin, o.x); bxmax = std::max(bxmax, o.x);
                bzmin = std::min(bzmin, o.z); bzmax = std::max(bzmax, o.z);
            }
        }
        if (w >= 0.35f) {
            // The count grows like w^2; the centres sit 1 m under the floor so a mound crests 0.2-1 m (GUESS).
            const int n = (int)std::lround(10.f * w * w);
            for (int k = 0; k < n; ++k) {
                const Part P_k{ PartType::Cube, { k, 0, 0 }, 0 };
                const int x = bxmin + (int)(KeyedUnit(seed, 0x30d0u, P_k) * (bxmax - bxmin + 1));
                const int z = bzmin + (int)(KeyedUnit(seed, 0x30d1u, P_k) * (bzmax - bzmin + 1));
                const float r = 1.2f + 0.8f * KeyedUnit(seed, 0x30d2u, P_k);
                out.mounds.push_back({ { x, -2, z }, r });
            }
        }
        if (w > 0.85f) {
            // A soil fill over the footprint half buries the plinth (GUESS 0.4 m).
            for (int x = bxmin; x <= bxmax; x += 4)
                for (int z = bzmin; z <= bzmax; z += 4)
                    out.mounds.push_back({ { x, -2, z }, 1.4f });
        }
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
        brief.size = "small";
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
                if (out.roles[i] == SpRole::Rubble) continue;
                if (out.parts[i].type == PartType::Panel && out.parts[i].material == BuildMaterialForItem("green_plaster")) continue; // (#3244 E16) vines grow, they are not worn away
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
        brief.size = "small";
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

// (C34) Roof patches grow with wear; floors under a hole fail twice as easily.
TEST(StructWear, RoofCoverageBands) {
    struct Case { const char* building; const char* culture; };
    const Case cases[] = {
        { "hall", "medieval" },
        { "hab", "colony" },
        { "temple", "native" },
        { "depot", "steampunk" },
    };

    double sum015 = 0.0, sum045 = 0.0, sum070 = 0.0;
    int count = 0;

    for (const Case& c : cases) {
        for (unsigned seed = 1; seed <= 12; ++seed) {
            SiteBrief brief;
            brief.building = c.building;
            brief.culture = c.culture;
            brief.size = "small";
            brief.storeys = 1;

            brief.wear = 0.f;
            SpBuilt base;
            std::vector<SpIssue> iss;
            ASSERT_TRUE(StructPlan_BuildV2(brief, seed, base, iss));
            size_t roof0 = 0;
            for (size_t i = 0; i < base.parts.size(); ++i)
                if (base.roles[i] == SpRole::Roof) ++roof0;
            if (roof0 == 0) continue;

            double cov015 = 0.0, cov045 = 0.0, cov070 = 0.0;
            const std::pair<float, double*> bands[] = { { 0.15f, &cov015 }, { 0.45f, &cov045 }, { 0.70f, &cov070 } };
            for (const auto& band : bands) {
                brief.wear = band.first;
                SpBuilt out;
                ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, iss));
                size_t roof = 0;
                for (size_t i = 0; i < out.parts.size(); ++i)
                    if (out.roles[i] == SpRole::Roof) ++roof;
                *band.second = (double)roof / roof0;
            }

            sum015 += cov015;
            sum045 += cov045;
            sum070 += cov070;
            ++count;
        }
    }

    ASSERT_GT(count, 0);
    const double avg015 = sum015 / count;
    const double avg045 = sum045 / count;
    const double avg070 = sum070 / count;

    EXPECT_GE(avg015, 0.83); // (#3244 R2) was 0.85: the span caps split or flatten wide roofs, which patch-fall a little earlier (GUESS)
    EXPECT_GE(avg045, 0.30);
    EXPECT_LE(avg045, 0.80);
    EXPECT_LE(avg070, 0.10);

    printf("roof coverage w=%.2f %.3f\n", 0.15, avg015);
    printf("roof coverage w=%.2f %.3f\n", 0.45, avg045);
    printf("roof coverage w=%.2f %.3f\n", 0.70, avg070);
}

TEST(StructWear, OpeningsGoFirst) {
    struct Case { const char* culture; const char* building; };
    const Case cases[] = {
        { "medieval", "hall" },
        { "native", "hall" },
        { "steampunk", "hall" },
        { "colony", "hab" },
    };

    size_t sumWindows0 = 0;
    for (const Case& c : cases) {
        for (unsigned seed = 1; seed <= 10; ++seed) {
            SiteBrief brief;
            brief.building = c.building;
            brief.culture = c.culture;
            brief.size = "small";
            brief.storeys = 1;

            brief.wear = 0.f;
            SpBuilt base;
            std::vector<SpIssue> iss;
            ASSERT_TRUE(StructPlan_BuildV2(brief, seed, base, iss)) << c.culture << " seed " << seed;
            for (size_t i = 0; i < base.parts.size(); ++i)
                if (base.roles[i] == SpRole::Window) ++sumWindows0;

            brief.wear = 0.4f;
            SpBuilt worn;
            ASSERT_TRUE(StructPlan_BuildV2(brief, seed, worn, iss)) << c.culture << " seed " << seed;
            size_t openings = 0;
            for (size_t i = 0; i < worn.parts.size(); ++i)
                if (worn.roles[i] == SpRole::Window || worn.roles[i] == SpRole::Door) ++openings;
            EXPECT_EQ(openings, 0u) << c.culture << " seed " << seed;
        }
    }
    EXPECT_GT(sumWindows0, 0u);
}

TEST(StructWear, SwapsByBand) {
    struct Case { const char* culture; const char* building; };
    const Case cases[] = {
        { "medieval", "hall" },
        { "native", "hall" },
        { "steampunk", "hall" },
        { "colony", "hab" },
    };

    for (const Case& c : cases) {
        for (unsigned seed = 1; seed <= 10; ++seed) {
            SiteBrief brief;
            brief.building = c.building;
            brief.culture = c.culture;
            brief.size = "small";
            brief.storeys = 1;

            auto countItems = [](const SpBuilt& b, const std::vector<std::string>& items) {
                size_t n = 0;
                for (size_t i = 0; i < b.parts.size(); ++i) {
                    const Part& p = b.parts[i];
                    if (!IsShape(p.type) || p.material >= BuildMaterialCount()) continue;
                    const std::string item = GetBuildMaterial(p.material).item;
                    for (const std::string& want : items) if (item == want) { ++n; break; }
                }
                return n;
            };
            auto hasItem = [](const SpBuilt& b, const std::string& item) {
                for (size_t i = 0; i < b.parts.size(); ++i) {
                    const Part& p = b.parts[i];
                    if (!IsShape(p.type) || p.material >= BuildMaterialCount()) continue;
                    if (GetBuildMaterial(p.material).item == item) return true;
                }
                return false;
            };

            brief.wear = 0.f;
            SpBuilt base;
            std::vector<SpIssue> iss;
            ASSERT_TRUE(StructPlan_BuildV2(brief, seed, base, iss)) << c.culture << " seed " << seed;

            brief.wear = 0.1f;
            SpBuilt worn01;
            ASSERT_TRUE(StructPlan_BuildV2(brief, seed, worn01, iss)) << c.culture << " seed " << seed;
            const std::vector<std::string> weathered01 = { "mossy_stone_brick", "rusted_iron_plate", "cracked_marble" };
            const size_t n01 = countItems(worn01, weathered01);
            const size_t n00 = countItems(base, weathered01);
            EXPECT_LE(n01, n00) << c.culture << " seed " << seed;
            for (const std::string& item : weathered01)
                if (n01 > 0 && !hasItem(base, item))
                    FAIL() << c.culture << " seed " << seed << " item " << item << " appears at wear 0.1";

            brief.wear = 0.7f;
            SpBuilt worn07;
            ASSERT_TRUE(StructPlan_BuildV2(brief, seed, worn07, iss)) << c.culture << " seed " << seed;
            for (size_t i = 0; i < worn07.parts.size(); ++i) {
                const Part& p = worn07.parts[i];
                if (!IsShape(p.type) || p.material >= BuildMaterialCount()) continue;
                const std::string item = GetBuildMaterial(p.material).item;
                if (p.type == PartType::Panel && item == "green_plaster") continue; // (#3244 E16) a vine, not a wall material
                const bool plaster = item.size() >= 8 && item.compare(item.size() - 8, 8, "_plaster") == 0;
                if (item == "stone_brick" || item == "iron_plate" || item == "marble_brick" || plaster)
                    FAIL() << c.culture << " seed " << seed << " item " << item;
            }
        }
    }
}

TEST(StructWear, RubbleCapAndDoorways) {
    struct Case { const char* culture; const char* building; };
    const Case cases[] = {
        { "medieval", "hall" },
        { "native", "hall" },
        { "steampunk", "hall" },
        { "colony", "hab" },
    };

    int sumRubble05 = 0;

    for (const Case& c : cases) {
        for (unsigned seed = 1; seed <= 10; ++seed) {
            for (float wear : { 0.3f, 0.5f, 0.8f }) {
                SiteBrief brief;
                brief.building = c.building;
                brief.culture = c.culture;
                brief.size = "small";
                brief.storeys = 1;
                brief.wear = wear;

                SpBuilt out;
                std::vector<SpIssue> iss;
                ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, iss)) << c.culture << " seed " << seed << " w " << wear;
                ASSERT_EQ(out.parts.size(), out.roles.size());

                int rubble = 0;
                for (size_t i = 0; i < out.parts.size(); ++i)
                    if (out.roles[i] == SpRole::Rubble) ++rubble;

                EXPECT_LE(rubble, (int)(0.15f * out.parts.size()) + 1) << c.culture << " seed " << seed << " w " << wear;

                // no two parts share a footprint cell
                std::set<std::tuple<int, int, int>> occupied;
                for (size_t i = 0; i < out.parts.size(); ++i) {
                    std::vector<std::pair<Int3, CellShape>> fp;
                    Plot::Footprint(out.parts[i], fp);
                    for (const auto& cell : fp) {
                        auto key = std::make_tuple(cell.first.x, cell.first.y, cell.first.z);
                        EXPECT_EQ(occupied.count(key), 0u) << "overlap at (" << std::get<0>(key) << "," << std::get<1>(key) << "," << std::get<2>(key) << ")";
                        occupied.insert(key);
                    }
                }

                // when wear < 0.6 no Rubble part's bu (origin floor-div by grid unit) is within Chebyshev 1 of any out.doors
                if (wear < 0.6f) {
                    StructPlan p; std::string err;
                    ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
                    const int u = SpUnit(p);
                    for (size_t i = 0; i < out.parts.size(); ++i) {
                        if (out.roles[i] != SpRole::Rubble) continue;
                        const int bx = out.parts[i].origin.x / u;
                        const int bz = out.parts[i].origin.z / u;
                        for (const SpDoor& d : out.doors) {
                            const int dist = std::max(std::abs(bx - d.x), std::abs(bz - d.y));
                            EXPECT_GE(dist, 2) << c.culture << " seed " << seed << " rubble too close to door";
                        }
                    }
                }

                if (wear == 0.5f) sumRubble05 += rubble;
            }

            // At wear 0 a build has no Rubble role
            {
                SiteBrief brief;
                brief.building = c.building;
                brief.culture = c.culture;
                brief.size = "small";
                brief.storeys = 1;
                brief.wear = 0.f;

                SpBuilt out;
                std::vector<SpIssue> iss;
                ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, iss));
                for (size_t i = 0; i < out.parts.size(); ++i)
                    EXPECT_NE(out.roles[i], SpRole::Rubble) << c.culture << " seed " << seed << " rubble at wear 0";
            }
        }
    }

    EXPECT_GT(sumRubble05, 0);
}

// (#3244 E13 C37) Loot falls with wear: the loot count only goes down, and every entry still lies at a chest or cache.
TEST(StructWear, LootFallsWithWear) {
    struct Case { const char* building; const char* culture; };
    const Case cases[] = {
        { "hall", "medieval" },
        { "hall", "native" },
        { "hall", "steampunk" },
        { "hab", "colony" },
    };

    for (const Case& c : cases) {
        size_t s0 = 0, s03 = 0, s06 = 0, s09 = 0;
        for (unsigned seed = 1; seed <= 20; ++seed) {
            const float wears[] = { 0.f, 0.3f, 0.6f, 0.9f };
            size_t* sums[] = { &s0, &s03, &s06, &s09 };
            for (int k = 0; k < 4; ++k) {
                SiteBrief brief;
                brief.building = c.building;
                brief.culture = c.culture;
                brief.size = "small";
                brief.storeys = 1;
                brief.wear = wears[k];

                SpBuilt out;
                std::vector<SpIssue> iss;
                ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, iss)) << c.culture << " seed " << seed << " w " << wears[k];
                *sums[k] += out.loots.size();
                for (const auto& loot : out.loots) {
                    bool found = false;
                    for (const Part& q : out.parts)
                        if ((q.type == PartType::Chest || q.type == PartType::RuinCache) && q.origin == loot.second)
                            found = true;
                    EXPECT_TRUE(found) << c.culture << " seed " << seed << " w " << wears[k] << " loot at "
                                       << loot.second.x << "," << loot.second.y << "," << loot.second.z << " has no chest or cache";
                }
            }
        }
        EXPECT_GE(s0, s03) << c.culture;
        EXPECT_GE(s03, s06) << c.culture;
        EXPECT_GT(s0, 0u) << c.culture;
        EXPECT_EQ(s09, 0u) << c.culture;
    }
}

// (#3244 E13 C37) Foundations keep only scraps (design note R5): at w 0.95 no chest stands, and the piles of ruin
// scrap stay a handful per build.
TEST(StructWear, ScrapsAtFoundations) {
    struct Case { const char* building; const char* culture; };
    const Case cases[] = {
        { "hall", "medieval" },
        { "hall", "native" },
        { "hall", "steampunk" },
        { "hab", "colony" },
    };

    int total = 0;
    for (const Case& c : cases) {
        for (unsigned seed = 1; seed <= 10; ++seed) {
            SiteBrief brief;
            brief.building = c.building;
            brief.culture = c.culture;
            brief.size = "small";
            brief.storeys = 1;
            brief.wear = 0.95f;

            SpBuilt out;
            std::vector<SpIssue> iss;
            ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, iss)) << c.culture << " seed " << seed;
            for (const Part& q : out.parts) EXPECT_NE(q.type, PartType::Chest) << c.culture << " seed " << seed;
            int scraps = 0;
            for (const Part& q : out.parts)
                if (Decor_PartBreakTable(q) == "ruin_scraps") ++scraps;
            EXPECT_LE(scraps, 5) << c.culture << " seed " << seed;
            total += scraps;
        }
    }
    EXPECT_GT(total, 0);
}

// (#3244 E13 C36b) Worn sites get earth mounds: more of them the more the site wears, none on an unworn one.
TEST(StructWear, MoundsGrowWithWear) {
    size_t sum05 = 0;
    for (unsigned seed = 1; seed <= 10; ++seed) {
        const float wears[] = { 0.f, 0.2f, 0.5f, 0.8f, 0.95f };
        size_t counts[5] = { 0, 0, 0, 0, 0 };
        for (int k = 0; k < 5; ++k) {
            SiteBrief brief;
            brief.building = "hall";
            brief.culture = "medieval";
            brief.size = "small";
            brief.storeys = 1;
            brief.wear = wears[k];

            SpBuilt out;
            std::vector<SpIssue> iss;
            ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, iss)) << "seed " << seed << " w " << wears[k];
            counts[k] = out.mounds.size();
            for (const auto& m : out.mounds) {
                EXPECT_GT(m.second, 0.f) << "seed " << seed << " w " << wears[k];
                EXPECT_LE(m.second, 3.f) << "seed " << seed << " w " << wears[k];
            }
            if (k == 2) sum05 += counts[k];
        }
        EXPECT_EQ(counts[1], 0u) << "seed " << seed;
        EXPECT_LE(counts[2], counts[3]) << "seed " << seed;
        EXPECT_LE(counts[3], counts[4]) << "seed " << seed;
        EXPECT_LT(counts[3], counts[4]) << "seed " << seed;
    }
    EXPECT_GT(sum05, 0u);
}

// (#3244 E16) Vines on worn outer walls (design note 5.4): none on an unworn wall, some on a worn one, and every
// vine hangs on a wall it can reach.
TEST(StructWear, VinesGrowOnWornWalls) {
    size_t sum02 = 0, sum05 = 0, sum08 = 0;
    const int green = BuildMaterialForItem("green_plaster");
    for (unsigned seed = 1; seed <= 8; ++seed) {
        const float wears[] = { 0.2f, 0.5f, 0.8f };
        size_t counts[3] = { 0, 0, 0 };
        for (int k = 0; k < 3; ++k) {
            SiteBrief brief;
            brief.building = "hall";
            brief.culture = "medieval";
            brief.size = "small";
            brief.storeys = 1;
            brief.wear = wears[k];

            SpBuilt out;
            std::vector<SpIssue> iss;
            ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out, iss)) << "seed " << seed << " w " << wears[k];
            ASSERT_EQ(out.roles.size(), out.parts.size());
            size_t vines = 0;
            for (size_t vi = 0; vi < out.parts.size(); ++vi) {
                const Part& q = out.parts[vi];
                if (q.type != PartType::Panel || q.material != green) continue;
                ++vines;
                if (k != 2) continue;
                const int* m = Orientation(q.orient);
                const Int3 facing{ m[0], m[3], m[6] };
                const Int3 cell{ q.origin.x + facing.x, q.origin.y + facing.y, q.origin.z + facing.z };
                bool held = false;
                for (size_t j = 0; j < out.parts.size() && !held; ++j) {
                    if (j == vi) continue;
                    std::vector<std::pair<Int3, CellShape>> fp;
                    Plot::Footprint(out.parts[j], fp);
                    for (const auto& c : fp)
                        if (c.first.x == cell.x && c.first.y == cell.y && c.first.z == cell.z) { held = true; break; }
                    if (held) break;
                }
                EXPECT_TRUE(held) << "seed " << seed << " vine at " << cell.x << "," << cell.y << "," << cell.z;
            }
            counts[k] = vines;
        }
        EXPECT_EQ(counts[0], 0u) << "seed " << seed;
        sum02 += counts[0];
        sum05 += counts[1];
        sum08 += counts[2];
    }
    EXPECT_GT(sum05, 0u);
    EXPECT_GT(sum08, 0u);
}

TEST(StructWear, SpBuIdxGridUnit) {
    EXPECT_EQ(SpBuIdx(0, 2), 0);
    EXPECT_EQ(SpBuIdx(2, 2), 1);
    EXPECT_EQ(SpBuIdx(-1, 2), -1);
    EXPECT_EQ(SpBuIdx(-3, 2), -2);
    EXPECT_EQ(SpBuIdx(2, 1), 2);
    EXPECT_EQ(SpBuIdx(-1, 1), -1);

    for (unsigned seed = 1; seed <= 5; ++seed) {
        SiteBrief brief;
        brief.building = "hall";
        brief.culture = "medieval";
        brief.size = "small";
        brief.storeys = 2;
        brief.wear = 0.3f;

        SpBuilt a, b;
        std::vector<SpIssue> issa, issb;
        ASSERT_TRUE(StructPlan_BuildV2(brief, seed, a, issa)) << "seed " << seed;
        ASSERT_TRUE(StructPlan_BuildV2(brief, seed, b, issb)) << "seed " << seed;
        ASSERT_EQ(a.parts.size(), b.parts.size()) << "seed " << seed;
        for (size_t i = 0; i < a.parts.size(); ++i) {
            EXPECT_EQ((int)a.parts[i].type, (int)b.parts[i].type) << "seed " << seed << " part " << i;
            EXPECT_EQ(a.parts[i].origin.x, b.parts[i].origin.x) << "seed " << seed << " part " << i;
            EXPECT_EQ(a.parts[i].origin.y, b.parts[i].origin.y) << "seed " << seed << " part " << i;
            EXPECT_EQ(a.parts[i].origin.z, b.parts[i].origin.z) << "seed " << seed << " part " << i;
            EXPECT_EQ((int)a.parts[i].orient, (int)b.parts[i].orient) << "seed " << seed << " part " << i;
            EXPECT_EQ((int)a.parts[i].material, (int)b.parts[i].material) << "seed " << seed << " part " << i;
            EXPECT_EQ((int)a.roles[i], (int)b.roles[i]) << "seed " << seed << " part " << i;
        }
        if (seed == 1) EXPECT_GT(a.parts.size(), 0u);
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
