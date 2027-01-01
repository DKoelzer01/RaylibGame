#include "bakedpreview.h"
#include "stack/rock_detail.h"
#include "utils/logger.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>

std::string gBakedPreviewPath;
std::string gBakedPreviewAt = "valley";
bool gBakedPreviewNoTrees = false;
bool gBakedPreviewRockDetail = getenv("RAYLIBGAME_ROCK_DETAIL") && getenv("RAYLIBGAME_ROCK_DETAIL")[0] == '1';
int gBakedPreviewRockBroken = 0;

namespace {
constexpr float kSeaFloor = -40.0f; // beyond the baked land
// Stack x is east, y is north at the spawn axis (latitude 35 degrees: a temperate climate for the plants).
const Vector3 kUp = { 0.81915204f, 0.57357644f, 0.0f };
const Vector3 kNorth = { -0.57357644f, 0.81915204f, 0.0f };
const Vector3 kEast = { 0.0f, 0.0f, -1.0f };
uint64_t BrickKey(int x, int y, int z) {
    return (uint64_t)(uint32_t)x << 40 ^ (uint64_t)(uint32_t)y << 16 ^ (uint64_t)(uint16_t)z;
}
float CatmullRom(float a, float b, float c, float d, float t) {
    return b + 0.5f * t * (c - a + t * (2.0f * a - 5.0f * b + 4.0f * c - d + t * (3.0f * (b - c) + d - a)));
}
}

Vector3 BakedPreview::SpawnAxis() { return kUp; }

std::shared_ptr<const BakedPreview> BakedPreview::Load(const std::string& path, std::string& error) {
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) { error = "cannot open " + path; return nullptr; }
    auto out = std::make_shared<BakedPreview>();
    bool ok = true;
    auto get = [&](void* p, size_t size) { if (size && ok) ok = fread(p, 1, size, f) == size; };
    bakedfile::Header& h = out->head;
    get(&h, sizeof h);
    if (ok && (h.magic != bakedfile::kMagic || h.version != bakedfile::kVersion)) { error = "not a preview file of version " + std::to_string(bakedfile::kVersion); ok = false; }
    auto sane = [](int64_t n, int64_t most) { return n >= 0 && n <= most; };
    if (ok && !(sane(h.seqSteps, 256) && h.seqSteps > 0 && sane(h.seqTall, 4096) && h.seqTall > 0 && sane(h.grids, 8) && h.grids > 0 && sane(h.gaps, 1 << 24) && sane(h.segments, 1 << 16) && sane(h.points, 256) && sane(h.bricks, 1 << 17))) ok = false;
    if (ok) {
        out->beds.resize((size_t)h.seqSteps * h.seqTall);
        get(out->beds.data(), out->beds.size());
        out->grids.resize(h.grids);
    }
    for (Grid& g : out->grids) {
        get(&g.g, sizeof g.g);
        if (!ok || g.g.w < 2 || g.g.h < 2 || g.g.w > 8192 || g.g.h > 8192 || g.g.cell < 1) { ok = false; break; }
        const size_t n = (size_t)g.g.w * g.g.h;
        g.h.resize(n); g.water.resize(n); g.bed.resize(n); g.seq.resize(n); g.massive.resize(n);
        get(g.h.data(), n * 4); get(g.water.data(), n * 4); get(g.bed.data(), n * 4);
        get(g.seq.data(), n); get(g.massive.data(), n);
    }
    if (ok) {
        const Grid& fine = out->grids.back();
        out->gapLo.assign(fine.h.size(), 0); out->gapHi.assign(fine.h.size(), 0);
        for (int k = 0; ok && k < h.gaps; ++k) {
            bakedfile::Gap gap{};
            get(&gap, sizeof gap);
            if (!ok || gap.i < 0 || gap.j < 0 || gap.i >= fine.g.w || gap.j >= fine.g.h) { ok = false; break; }
            out->gapLo[(size_t)gap.j * fine.g.w + gap.i] = gap.lo; out->gapHi[(size_t)gap.j * fine.g.w + gap.i] = gap.hi;
        }
        out->segments.resize(h.segments); get(out->segments.data(), out->segments.size() * sizeof(bakedfile::Segment));
        out->points.resize(h.points); get(out->points.data(), out->points.size() * sizeof(bakedfile::Point));
        out->bricks.resize(h.bricks); get(out->bricks.data(), out->bricks.size() * sizeof(bakedfile::Brick));
    }
    fclose(f);
    if (!ok) { if (error.empty()) error = path + " is cut short or damaged"; return nullptr; }
    for (bakedfile::Point& p : out->points) p.name[sizeof p.name - 1] = 0;
    for (size_t k = 0; k < out->bricks.size(); ++k) {
        const bakedfile::Brick& br = out->bricks[k];
        out->brickAt.emplace(BrickKey(br.x, br.y, br.z), (uint32_t)k);
        const double side = 8 * bakedfile::kBrickStep, x0 = br.x * side - side, y0 = br.y * side - side, x1 = br.x * side + side, y1 = br.y * side + side;
        if (out->tube[2] < out->tube[0]) { out->tube[0] = x0; out->tube[1] = y0; out->tube[2] = x1; out->tube[3] = y1; }
        out->tube[0] = std::min(out->tube[0], x0); out->tube[1] = std::min(out->tube[1], y0); out->tube[2] = std::max(out->tube[2], x1); out->tube[3] = std::max(out->tube[3], y1);
    }
    out->minH = kSeaFloor; out->maxH = 0;
    for (const Grid& g : out->grids)
        for (int32_t v : g.h) { out->minH = std::min(out->minH, v * 0.001f); out->maxH = std::max(out->maxH, v * 0.001f); }
    return out;
}

BakedPreview::~BakedPreview() {
    // printf, not the logger: the last holder of the file can be a static (the map's view), destroyed at exit after the
    // logger's own statics - logging from here was a segfault at game exit.
    if (head.grids > 0) printf("Preview: closed: runtime terrain generation calls on the preview world: %llu\n", (unsigned long long)generatorCalls.load());
}

void BakedPreview::toStack(Vector3 dir, float radius, double& x, double& y) const {
    const double up = (double)dir.x * kUp.x + (double)dir.y * kUp.y + (double)dir.z * kUp.z;
    const double e = (double)dir.x * kEast.x + (double)dir.y * kEast.y + (double)dir.z * kEast.z;
    const double n = (double)dir.x * kNorth.x + (double)dir.y * kNorth.y + (double)dir.z * kNorth.z;
    const double side = std::sqrt(e * e + n * n);
    const double arc = side > 1e-12 ? std::atan2(side, up) * radius / side : 0.0;
    x = head.originX + e * arc;
    y = head.originY + n * arc;
}

Vector3 BakedPreview::toDir(double x, double y, float radius) const {
    const double e = x - head.originX, n = y - head.originY, rho = std::sqrt(e * e + n * n);
    if (rho < 1e-6) return kUp;
    const double a = rho / radius, c = std::cos(a), s = std::sin(a) / rho;
    return Vector3Normalize({ (float)(c * kUp.x + s * (e * kEast.x + n * kNorth.x)), (float)(c * kUp.y + s * (e * kEast.y + n * kNorth.y)),
                              (float)(c * kUp.z + s * (e * kEast.z + n * kNorth.z)) });
}

float BakedPreview::heightIn(const Grid& g, double x, double y) const {
    const double fx = std::clamp((x - g.g.x0) / g.g.cell, 0.0, g.g.w - 1.001), fy = std::clamp((y - g.g.y0) / g.g.cell, 0.0, g.g.h - 1.001);
    const int i = (int)fx, j = (int)fy;
    const float tx = (float)(fx - i), ty = (float)(fy - j);
    float row[4];
    for (int b = 0; b < 4; ++b) {
        const int32_t* r = &g.h[(size_t)std::clamp(j + b - 1, 0, g.g.h - 1) * g.g.w];
        row[b] = CatmullRom(r[std::max(i - 1, 0)] * 0.001f, r[i] * 0.001f, r[i + 1] * 0.001f, r[std::min(i + 2, g.g.w - 1)] * 0.001f, tx);
    }
    return CatmullRom(row[0], row[1], row[2], row[3], ty);
}

float BakedPreview::edgeShare(const bakedfile::Grid& g, double x, double y) {
    const double in = std::min({ x - g.x0, y - g.y0, g.x0 + (double)(g.w - 1) * g.cell - x, g.y0 + (double)(g.h - 1) * g.cell - y });
    if (in <= 0.0) return 0.0f;
    const float t = (float)std::min(1.0, in / (25.0 * g.cell));
    return t * t * (3.0f - 2.0f * t);
}

// The finest grid, faded into the coarser ones over its outer 25 nodes so that levels meet without a step.
float BakedPreview::heightAt(double x, double y) const {
    float v = kSeaFloor;
    for (size_t k = 0; k < grids.size(); ++k) {
        const float w = edgeShare(grids[k].g, x, y);
        if (w <= 0.0f) continue;
        v = w >= 1.0f ? heightIn(grids[k], x, y) : v + (heightIn(grids[k], x, y) - v) * w;
    }
    return v;
}

const BakedPreview::Grid& BakedPreview::finest(double x, double y) const {
    for (size_t k = grids.size(); k-- > 1;) {
        const bakedfile::Grid& g = grids[k].g;
        if (x >= g.x0 && y >= g.y0 && x <= g.x0 + (double)(g.w - 1) * g.cell && y <= g.y0 + (double)(g.h - 1) * g.cell) return grids[k];
    }
    return grids.front();
}

float BakedPreview::ground(Vector3 dir, float radius) const {
    double x, y;
    toStack(dir, radius, x, y);
    return heightAt(x, y);
}

namespace {
constexpr int kRockAmplitude = 500; // mm (the frozen rule)
// The detail's share by footprint, permille: full to 1 m, none from 2 m.
int DetailLod(float footprint) { return (int)std::lround(std::clamp(2.0f - footprint, 0.0f, 1.0f) * 1000.0f); }
}

struct BakedPreview::DetailSample { int type, step, br, weight, fade; int64_t x, y, z, bed; };

int BakedPreview::rockWeight(const Grid& g, int i, int j) const {
    for (int v = -1; v <= 1; ++v)
        for (int u = -1; u <= 1; ++u)
            if (!rockMarked(g, i + u, j + v)) return 0;
    return 1;
}

// Per grid: the node weights (1 or 0) bilinear between the four nodes round the point, times the grid's share and the
// footprint's. The coarsest grid takes what the finer ones leave.
template <class Node, class Emit> void BakedPreview::detailSamples(double x, double y, float z, float v, int lod, Node&& node, Emit&& emit) const {
    if (lod <= 0 || !(std::fabs(v) < 2.0f)) return;
    double left = 1.0;
    for (size_t k = grids.size(); k-- > 0 && left > 0.0;) {
        const Grid& g = grids[k];
        const double share = k ? left * edgeShare(g.g, x, y) : left;
        if (share <= 0.0) continue;
        left -= share;
        const double fx = (x - g.g.x0) / g.g.cell, fy = (y - g.g.y0) / g.g.cell;
        if (!(fx >= 0 && fy >= 0 && fx < g.g.w - 1 && fy < g.g.h - 1)) continue;
        const int i = (int)fx, j = (int)fy;
        const double tx = fx - i, ty = fy - j;
        const double w = (node(g, i, j) * (1 - tx) + node(g, i + 1, j) * tx) * (1 - ty)
                       + (node(g, i, j + 1) * (1 - tx) + node(g, i + 1, j + 1) * tx) * ty;
        const int weight = (int)std::lround(w * share * lod);
        if (weight <= 0) continue;
        const size_t c = (size_t)j * g.g.w + i, near = (size_t)std::lround(fy) * g.g.w + std::lround(fx);
        const int64_t bed = (int64_t)std::llround((g.bed[c] * (1 - tx) + g.bed[c + 1] * tx) * (1 - ty)
            + (g.bed[c + g.g.w] * (1 - tx) + g.bed[c + g.g.w + 1] * tx) * ty);
        emit(DetailSample{ g.massive[near] < 0 ? -1 : g.massive[near] - 1, // (the file's: the game's RockType, the stack's + 1)
            std::min<int>(g.seq[near], stack::Sequences::STEPS - 1), gBakedPreviewRockBroken, weight,
            stack::FadePermille(std::llround(v * 1000.0)), std::llround(x * 1000.0), std::llround(y * 1000.0),
            std::llround((double)z * 1000.0), bed });
    }
}

bool BakedPreview::rockNear(Vector3 p, float radius) const {
    const float d = sqrtf(p.x * p.x + p.y * p.y + p.z * p.z);
    if (d < 1.0f) return false;
    double x, y;
    toStack({ p.x / d, p.y / d, p.z / d }, radius, x, y);
    bool any = false; // (whatever the height: digging asks below the surface)
    detailSamples(x, y, d - radius, 0.0f, 1000, [&](const Grid& g, int i, int j) { return rockWeight(g, i, j); }, [&](const DetailSample&) { any = true; });
    return any;
}

// The rock detail here is the plain rule, solidBlock's the block evaluator: the same bits (Stack.RockDetailV2BlockBitEqual).
float BakedPreview::solid(Vector3 p, float radius, float footprint) const {
    const float d = sqrtf(p.x * p.x + p.y * p.y + p.z * p.z);
    if (d < 1.0f) return radius;
    double x, y;
    toStack({ p.x / d, p.y / d, p.z / d }, radius, x, y);
    const float z = d - radius;
    float v = heightAt(x, y) - z;
    if (v < -4.0f) return v;
    int offset = 0; // mm
    bool any = false;
    detailSamples(x, y, z, v, DetailLod(footprint), [&](const Grid& g, int i, int j) { return rockWeight(g, i, j); }, [&](const DetailSample& s) {
        const int detail = s.type < 0 ? stack::Beds2(s.step, s.x, s.y, s.z - s.bed) : stack::Massive2(s.x, s.y, s.z, s.type, s.br);
        offset += stack::DetailOffset(kRockAmplitude, detail, s.weight, s.fade);
        any = true;
    });
    if (any) v += offset * 0.001f;
    return cut(x, y, z, v);
}

float BakedPreview::cut(double x, double y, float z, float v) const {
    // layer 7's cavities: each column's signed distance into [lo, hi), blended between the four columns round the point
    const Grid& fine = grids.back();
    const double fx = (x - fine.g.x0) / fine.g.cell, fy = (y - fine.g.y0) / fine.g.cell;
    if (fx >= 0 && fy >= 0 && fx < fine.g.w - 1 && fy < fine.g.h - 1) {
        const int i = (int)fx, j = (int)fy;
        const float tx = (float)(fx - i), ty = (float)(fy - j);
        float in[4];
        bool any = false;
        for (int c = 0; c < 4; ++c) {
            const size_t k = (size_t)(j + (c >> 1)) * fine.g.w + i + (c & 1);
            if (gapHi[k] > gapLo[k]) { any = true; in[c] = std::min(z - gapLo[k] * 0.001f, gapHi[k] * 0.001f - z); }
            else in[c] = -1.0f;
        }
        if (any) v = std::min(v, -((in[0] * (1 - tx) + in[1] * tx) * (1 - ty) + (in[2] * (1 - tx) + in[3] * tx) * ty));
    }
    // the passage and the loose rock at its mouth: the bake's 0.5 m bricks
    if (x >= tube[0] && y >= tube[1] && x <= tube[2] && y <= tube[3]) {
        float air, rockIn;
        bricksAt(x, y, z, air, rockIn);
        v = std::max(std::min(v, -air), rockIn);
    }
    return v;
}

void BakedPreview::bricksAt(double x, double y, double z, float& air, float& solid) const {
    const double fx = x / bakedfile::kBrickStep, fy = y / bakedfile::kBrickStep, fz = z / bakedfile::kBrickStep;
    const int i = (int)std::floor(fx), j = (int)std::floor(fy), k = (int)std::floor(fz);
    const float tx = (float)(fx - i), ty = (float)(fy - j), tz = (float)(fz - k);
    const bakedfile::Brick* last = nullptr;
    air = solid = 0.0f;
    for (int c = 0; c < 8; ++c) {
        const int u = i + (c & 1), v = j + ((c >> 1) & 1), w = k + (c >> 2);
        const int bx = u >> 3, by = v >> 3, bz = w >> 3;
        if (!last || last->x != bx || last->y != by || last->z != bz) {
            const auto it = brickAt.find(BrickKey(bx, by, bz));
            last = it == brickAt.end() ? nullptr : &bricks[it->second];
        }
        const size_t at = (size_t)(((w & 7) * 8 + (v & 7)) * 8 + (u & 7));
        const float share = ((c & 1) ? tx : 1 - tx) * ((c >> 1) & 1 ? ty : 1 - ty) * ((c >> 2) ? tz : 1 - tz);
        air += share * (last ? last->air[at] : -127);
        solid += share * (last ? last->solid[at] : -127);
    }
    air /= 16.0f; solid /= 16.0f;
}

// The mask of layers_detail.h (slope over 0.7 over 3 nodes, on a hard bed), worked out from the file: it stores none.
bool BakedPreview::rockMarked(const Grid& g, int i, int j) const {
    const int w = g.g.w;
    if (i < 3 || j < 3 || i >= w - 3 || j >= g.g.h - 3) return false;
    const size_t c = (size_t)j * w + i;
    const int32_t h = g.h[c];
    if (h <= 0 || g.water[c] != bakedfile::kNoLevel) return false;
    const int64_t fx = std::max({ 0, h - g.h[c - 3], h - g.h[c + 3] });
    const int64_t fy = std::max({ 0, h - g.h[c - 3 * (size_t)w], h - g.h[c + 3 * (size_t)w] });
    const int64_t need = (int64_t)700 * 3 * g.g.cell;
    if (fx * fx + fy * fy <= need * need) return false;
    if (g.massive[c] >= 0) return true;
    const int64_t tall = (int64_t)stack::Sequences::TALL * 1000, at = (int64_t)h - g.bed[c];
    const int s = std::min<int>(g.seq[c], stack::Sequences::STEPS - 1);
    return stack::Beds().hard[s][(at - stack::FloorDiv(at, tall) * tall) / 1000] > stack::WEAK_HARD;
}

int BakedPreview::solidBlock(Vector3 o, float stride, int S, float fp, float radius, float top, float* out) const {
    const int lod = DetailLod(fp);
    struct Sample : DetailSample { int at; double sx, sy; float height; };
    std::vector<Sample> band;
    // rockWeight is looked up once per node and block (a window per grid: two take turns near a border).
    struct Window { const Grid* g = nullptr; int i0 = 0, j0 = 0; int8_t mark[32][32]; } windows[3];
    auto node = [&](const Grid& g, int i, int j) {
        Window& win = windows[(size_t)(&g - grids.data()) % 3];
        if (win.g != &g) { win.g = &g; win.i0 = i - 16; win.j0 = j - 16; std::memset(win.mark, -1, sizeof win.mark); }
        const int a = i - win.i0, b = j - win.j0;
        if (a < 0 || b < 0 || a >= 32 || b >= 32) return rockWeight(g, i, j);
        if (win.mark[b][a] < 0) win.mark[b][a] = (int8_t)rockWeight(g, i, j);
        return (int)win.mark[b][a];
    };
    int at = 0;
    for (int kz = 0; kz < S; ++kz)
        for (int ky = 0; ky < S; ++ky)
            for (int kx = 0; kx < S; ++kx, ++at) {
                const Vector3 p = { o.x + kx * stride, o.y + ky * stride, o.z + kz * stride };
                const float d = sqrtf(p.x * p.x + p.y * p.y + p.z * p.z);
                if (d > radius + top + 4.0f) { out[at] = radius + top - d; continue; }
                if (d < 1.0f) { out[at] = radius; continue; }
                double x, y;
                toStack({ p.x / d, p.y / d, p.z / d }, radius, x, y);
                const float z = d - radius;
                const float h = heightAt(x, y);
                const float v = h - z;
                out[at] = v;
                if (v < -4.0f) continue;
                const size_t before = band.size();
                detailSamples(x, y, z, v, lod, node, [&](const DetailSample& found) { band.push_back({ found, at, x, y, z }); });
                if (band.size() != before) continue; // cut() after the detail
                out[at] = cut(x, y, z, v);
            }
    if (band.empty()) return 0;
    // One block for the evaluator: the box of the massive samples, and the box of the bedded ones (their z over the bed).
    struct Box {
        int64_t lo[3] = { INT64_MAX, INT64_MAX, INT64_MAX }, hi[3] = { INT64_MIN, INT64_MIN, INT64_MIN };
        void add(int64_t x, int64_t y, int64_t z) {
            const int64_t p[3] = { x, y, z };
            for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], p[k]); hi[k] = std::max(hi[k], p[k]); }
        }
    } massive, beds;
    int type = -1;
    bool big = false, small = false;
    for (const Sample& s : band) {
        if (s.type < 0) { beds.add(s.x, s.y, s.z - s.bed); continue; }
        massive.add(s.x, s.y, s.z); type = s.type; big = big || s.br < 1000; small = small || s.br > 0;
    }
    auto ev = std::make_unique<stack::Detail2Block>();
    if (type >= 0) ev->begin(massive.lo[0], massive.hi[0], massive.lo[1], massive.hi[1], massive.lo[2], massive.hi[2], type, big, small);
    if (beds.lo[0] <= beds.hi[0]) ev->beds43.fill(beds.lo[0], beds.hi[0], beds.lo[1], beds.hi[1], beds.lo[2] * 3, beds.hi[2] * 3, 6000, 43, 1000);
    int offset = 0, worked = 0; // mm of the sample in hand (its grids' entries follow each other); samples done
    for (size_t n = 0; n < band.size(); ++n) {
        const Sample& s = band[n];
        int detail;
        if (s.type < 0) {
            const int64_t z = s.z - s.bed;
            detail = ev->beds(s.step, s.x, s.y, z, ev->shift(s.x, s.y));
        } else {
            if (s.type != ev->type) { ev->type = s.type; for (auto& size : ev->s) { size.z0 = 1; size.z1 = 0; } }
            detail = ev->massive(s.x, s.y, s.z, s.br);
        }
        offset += stack::DetailOffset(kRockAmplitude, detail, s.weight, s.fade);
        if (n + 1 < band.size() && band[n + 1].at == s.at) continue;
        out[s.at] = cut(s.sx, s.sy, s.height, out[s.at] + offset * 0.001f);
        offset = 0;
        ++worked;
    }
    return worked;
}

// Between the four nodes round the point, over those that hold water.
bool BakedPreview::water(Vector3 dir, float radius, float& level) const {
    double x, y;
    toStack(dir, radius, x, y);
    const Grid& g = finest(x, y);
    const double fx = (x - g.g.x0) / g.g.cell, fy = (y - g.g.y0) / g.g.cell;
    if (fx < 0 || fy < 0 || fx >= g.g.w - 1 || fy >= g.g.h - 1) return false;
    const int i = (int)fx, j = (int)fy;
    const float tx = (float)(fx - i), ty = (float)(fy - j);
    double sum = 0, weight = 0;
    for (int c = 0; c < 4; ++c) {
        const int32_t v = g.water[(size_t)(j + (c >> 1)) * g.g.w + i + (c & 1)];
        if (v == bakedfile::kNoLevel) continue;
        const double w = ((c & 1) ? tx : 1 - tx) * ((c >> 1) ? ty : 1 - ty) + 1e-6;
        sum += w * v; weight += w;
    }
    if (weight <= 0) return false;
    level = (float)(sum / weight * 0.001);
    return true;
}

bool BakedPreview::waterNear(Vector3 dir, float radius, float extent) const {
    double x, y;
    toStack(dir, radius, x, y);
    const Grid& g = finest(x, y);
    const int reach = (int)std::ceil(extent / g.g.cell);
    const int i = (int)std::lround((x - g.g.x0) / g.g.cell), j = (int)std::lround((y - g.g.y0) / g.g.cell);
    const int step = std::max(1, reach / 8); // wide queries need only know that there is some
    for (int v = std::max(0, j - reach); v <= std::min(g.g.h - 1, j + reach); v += step)
        for (int u = std::max(0, i - reach); u <= std::min(g.g.w - 1, i + reach); u += step)
            if (g.water[(size_t)v * g.g.w + u] != bakedfile::kNoLevel) return true;
    return false;
}

int BakedPreview::rock(Vector3 dir, float radius, float z) const {
    double x, y;
    toStack(dir, radius, x, y);
    const Grid& g = finest(x, y);
    const int i = std::clamp((int)std::lround((x - g.g.x0) / g.g.cell), 0, g.g.w - 1), j = std::clamp((int)std::lround((y - g.g.y0) / g.g.cell), 0, g.g.h - 1);
    const size_t k = (size_t)j * g.g.w + i;
    if (g.massive[k] >= 0) return g.massive[k];
    const int64_t tall = (int64_t)head.seqTall * 1000;
    int64_t at = (int64_t)(z * 1000.0f) - g.bed[k];
    at = ((at % tall) + tall) % tall;
    return beds[(size_t)std::min<int>(g.seq[k], head.seqSteps - 1) * head.seqTall + (size_t)(at / 1000)];
}

bool BakedPreview::nearEntrance(Vector3 dir, float radius) const {
    double x, y;
    toStack(dir, radius, x, y);
    for (size_t k = 0; k < segments.size() && k < 6; ++k) // (segments of 4 m, from the entrance)
        if (std::hypot(x - segments[k].bx, y - segments[k].by) < 40.0) return true;
    return false;
}

const bakedfile::Point* BakedPreview::point(const char* name) const {
    for (const bakedfile::Point& p : points)
        if (!strcmp(p.name, name)) return &p;
    return nullptr;
}
