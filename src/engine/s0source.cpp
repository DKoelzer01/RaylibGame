#include "s0source.h"
#include "rivers.h"
#include "terraindeltas.h"
#include "voxel.h"

#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>

namespace s0source {
namespace {

using s0sites::kChunk;

constexpr size_t kCacheChunks = 256;     // about 30 MB
constexpr float kFitStepM = 32.0f;       // FitRegion's ground samples
constexpr float kUnderM = 8.0f;          // layers kept under the lowest sample (carved beds, pools)
constexpr float kOverM = 24.0f;          // and over the highest (the 3D band's hills, water)
constexpr float kPoolReachM = 96.0f;     // falls looked for round a chunk's middle: half its diagonal and a pool

// The direction of frame coordinates (x, y) m from the region's anchor (s0terrain's own mapping).
Vector3 DirAt(const Region& r, float x, float y, float radius) {
    return Vector3Normalize(Vector3Add(r.frame.up, Vector3Add(Vector3Scale(r.frame.east, x / radius), Vector3Scale(r.frame.north, y / radius))));
}

// Frame coordinates of dir, m from the anchor. False: on the far side of the body.
bool FrameXY(const Region& r, Vector3 dir, float radius, float& x, float& y) {
    const float up = Vector3DotProduct(dir, r.frame.up);
    if (up < 0.5f) return false;
    x = Vector3DotProduct(dir, r.frame.east) / up * radius;
    y = Vector3DotProduct(dir, r.frame.north) / up * radius;
    return true;
}

// The natural river's facts at dir, on columns within its half width. False: none there.
bool RiverAt(const RiverNetwork& net, Vector3 dir, RiverNetwork::Hit& hit) {
    const RiverNetwork::NaturalScope natural;
    float level, outside;
    if (net.lakeAt(dir, level, outside) && outside < RiverNetwork::kLakeMargin) return false;
    hit = net.nearest(dir, 60.0f);
    return hit.found && hit.dist <= hit.halfWidth;
}

} // namespace

Source::Source(std::shared_ptr<const PlanetField> f, std::shared_ptr<const TerrainDeltas> d, const Region& r)
    : field(std::move(f)), deltas(std::move(d)), reg(r), heads(field->rivers()->headDirs()) {}

s0sites::Config Region::config() const {
    s0sites::Config c;
    c.regionNx = nx;
    c.regionNy = ny;
    c.layers = layers;
    return c;
}

Region FitRegion(const PlanetField& field, Vector3 dir, int nx, int ny) {
    Region r;
    r.frame = s0terrain::FrameAt(dir);
    r.nx = nx;
    r.ny = ny;
    float lo = 1e9f, hi = -1e9f;
    for (float y = -0.5f * (float)ny; y <= 0.5f * (float)ny; y += kFitStepM)
        for (float x = -0.5f * (float)nx; x <= 0.5f * (float)nx; x += kFitStepM) {
            const float e = field.elevation(DirAt(r, x, y, field.radius), 0.0f);
            lo = std::min(lo, e);
            hi = std::max(hi, e);
        }
    r.floorM = std::floor(lo - kUnderM);
    // too tall for the layers: keep the anchor's height in the lower middle (rivers run down, hills stand up)
    if (hi + kOverM - r.floorM > (float)kMaxLayers)
        r.floorM = std::max(r.floorM, std::floor(field.elevation(r.frame.up, 0.0f) - 0.375f * (float)kMaxLayers));
    const int want = ((int)std::ceil(hi + kOverM - r.floorM) + 15) / 16 * 16;
    r.layers = std::min(want, kMaxLayers);
    r.clipped = want > kMaxLayers;
    r.reliefM = hi - lo;
    return r;
}

Vector3 ColumnDir(const Region& r, int i, int j, float radius) {
    return DirAt(r, (float)(i - r.nx / 2) + 0.5f, (float)(j - r.ny / 2) + 0.5f, radius);
}

bool ColumnOf(const Region& r, Vector3 dir, float radius, int& i, int& j) {
    float x, y;
    if (!FrameXY(r, dir, radius, x, y)) return false;
    i = (int)std::floor(x) + r.nx / 2;
    j = (int)std::floor(y) + r.ny / 2;
    return i >= 0 && j >= 0 && i < r.nx && j < r.ny;
}

double NaturalDischargeM3s(const PlanetField& field, Vector3 dir) {
    const RiverNetwork* net = field.rivers();
    RiverNetwork::Hit hit;
    if (!net || !RiverAt(*net, dir, hit)) return 0.0;
    return 1e-9 * (double)s0sites::RiverMm3s((int32_t)std::lround(2000.0f * hit.halfWidth), (int32_t)std::lround(1e6f * hit.depth));
}

std::shared_ptr<Source> Make(std::shared_ptr<const PlanetField> field, std::shared_ptr<const TerrainDeltas> deltas,
                             const Region& region, std::string* why) {
    auto no = [why](const char* s) { if (why) *why = s; return std::shared_ptr<Source>(); };
    if (!field || field->moon || field->sandbox) return no("no water on this body");
    if (s0terrain::Enabled()) return no("RAYLIBGAME_WATER_S0 cuts the test spot's basin into this ground");
    if (!field->rivers()) return no("no river network");
    if (region.nx < kChunk || region.ny < kChunk || region.layers < 1) return no("region too small");
    return std::shared_ptr<Source>(new Source(std::move(field), std::move(deltas), region));
}

uint64_t Stamp(std::shared_ptr<const PlanetField> field, const Region& region) {
    std::string why;
    const std::shared_ptr<Source> bare = Make(field, nullptr, region, &why);
    if (!bare) return 0;
    uint64_t h = 0xcbf29ce484222325ull;
    auto mix = [&h](uint64_t v) { for (int k = 0; k < 8; ++k) h = (h ^ (uint8_t)(v >> (8 * k))) * 0x100000001b3ull; };
    mix(kGroundVersion);
    mix(field->erosionHash());
    auto t0 = std::chrono::steady_clock::now(); // measurement only
    mix(field->rivers()->contentHash());
    printf("COSTSTAMP rivers %.0f ms\n", std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
    t0 = std::chrono::steady_clock::now();
    mix((uint64_t)std::llround((double)region.floorM * 1000.0));
    mix((uint64_t)region.layers);
    std::vector<s0sites::Column> col((size_t)s0sites::kChunk * s0sites::kChunk);
    for (const int q : { 0, 1, 2, 3 }) { // at the quarter points
        bare->chunk((q % 2 ? 3 : 1) * region.nx / (4 * s0sites::kChunk), (q / 2 ? 3 : 1) * region.ny / (4 * s0sites::kChunk), col.data());
        for (const s0sites::Column& c : col)
            for (const int64_t v : { c.bedUm, (int64_t)c.depthUm, (int64_t)c.roofK0, (int64_t)c.roofK1, c.riverMm3s, (int64_t)c.flow,
                                     (int64_t)c.cross, (int64_t)c.widthMm, (int64_t)c.carvedUm, (int64_t)c.slopeE6, (int64_t)c.head })
                mix((uint64_t)v);
    }
    printf("COSTSTAMP chunks %.0f ms\n", std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
    return h;
}

std::shared_ptr<const Source::Cols> Source::sample(int cx, int cy, const TerrainDeltas* d, int& pool, int& clipped) const {
    const float R = field->radius;
    s0terrain::Rect rect;
    rect.frame = reg.frame;
    rect.i0 = cx * kChunk - reg.nx / 2;
    rect.j0 = cy * kChunk - reg.ny / 2;
    rect.nx = rect.ny = kChunk;
    rect.floorM = reg.floorM;
    rect.nz = reg.layers;
    s0terrain::Table t;
    std::string why;
    auto out = std::make_shared<Cols>();
    out->col.resize((size_t)kChunk * kChunk);
    if (!s0terrain::SampleGround(*field, d, rect, t, &why)) return out; // Make has ruled the reasons out
    std::vector<s0sites::Column>& col = out->col;
    const RiverNetwork& net = *field->rivers();
    const int64_t topUm = (int64_t)t.nz * 1000000;
    for (int j = 0; j < kChunk; ++j)
        for (int i = 0; i < kChunk; ++i) {
            const size_t q = (size_t)j * kChunk + i;
            s0sites::Column& c = col[q];
            c.bedUm = t.bedUm[q];
            c.depthUm = t.riverUm[q] + t.lakeUm[q];
            if (t.naturalUm[q] != t.bedUm[q]) {
                c.cutUm = (int32_t)(t.naturalUm[q] - t.bedUm[q]);
                c.naturalDepthUm = t.naturalDepthUm[q];
            }
            if (c.bedUm >= topUm) ++clipped;
            // the first run of rock above the bed's own layer (a cave roof, a bridge, a build)
            int k = s0terrain::FirstRoofK(c.bedUm);
            while (k < t.nz && !t.rock.solid(i, j, k)) ++k;
            if (k < t.nz) {
                c.roofK0 = (int16_t)k;
                while (k < t.nz && t.rock.solid(i, j, k)) ++k;
                c.roofK1 = (int16_t)k;
            }
            const Vector3 dir = t.columnDir(i, j, R);
            // further runs (stacked tunnels, a build over a roof), kept only where an edit is in the column (#5863)
            const size_t had = out->more.size();
            while (k < t.nz) {
                while (k < t.nz && !t.rock.solid(i, j, k)) ++k;
                if (k == t.nz) break;
                const int k0 = k;
                while (k < t.nz && t.rock.solid(i, j, k)) ++k;
                out->more.push_back({ (int32_t)q, (int16_t)k0, (int16_t)k });
            }
            if (out->more.size() > had) {
                bool edited = false;
                for (int a = (int)(c.bedUm / 1000000); d && !edited && a < t.nz; ++a)
                    edited = d->sample(Vector3Scale(dir, R + t.floorM + (float)a + 0.5f)) != 0.0f;
                if (!edited) out->more.resize(had);
            }
            RiverNetwork::Hit hit;
            if (t.lakeUm[q] || !RiverAt(net, dir, hit)) continue;
            const float e = Vector3DotProduct(hit.down, reg.frame.east), n = Vector3DotProduct(hit.down, reg.frame.north);
            c.flow = std::fabs(e) >= std::fabs(n) ? (e > 0.0f ? s0sites::Flow::East : s0sites::Flow::West)
                                                  : (n > 0.0f ? s0sites::Flow::North : s0sites::Flow::South);
            // a direction over 0.25 off the major axis (about 15 degrees) also counts at the window's edges
            if (std::min(std::fabs(e), std::fabs(n)) > 0.25f)
                c.cross = std::fabs(e) >= std::fabs(n) ? (n > 0.0f ? s0sites::Flow::North : s0sites::Flow::South)
                                                       : (e > 0.0f ? s0sites::Flow::East : s0sites::Flow::West);
            c.widthMm = (int32_t)std::lround(2000.0f * hit.halfWidth);
            c.carvedUm = (int32_t)std::lround(1e6f * hit.depth);
            c.slopeE6 = (int32_t)std::lround(1e6f * hit.slope);
            c.riverMm3s = s0sites::RiverMm3s(c.widthMm, c.carvedUm);
        }
    // (#6008) The column each stream starts in (columnDir inverted, so one column holds it)
    const s0terrain::Frame& fr = reg.frame;
    for (const Vector3& h : heads) {
        const float up = Vector3DotProduct(h, fr.up);
        if (up < 0.9f) continue;
        const int i = (int)std::floor(R * Vector3DotProduct(h, fr.east) / up) - rect.i0;
        const int j = (int)std::floor(R * Vector3DotProduct(h, fr.north) / up) - rect.j0;
        if (i >= 0 && j >= 0 && i < kChunk && j < kChunk) col[(size_t)j * kChunk + i].head = true;
    }
    // Plunge pools from the fall record: a dry column in a pool's bowl, under the lower water, starts filled to it. The
    // bowl is centred 0.6 of its radius past the lip (RiverNetwork::Fall).
    const Vector3 mid = t.columnDir(kChunk / 2, kChunk / 2, R);
    net.forEachFallNear(mid, kPoolReachM, [&](const RiverNetwork::Fall& f) {
        if (f.poolRadius <= 0.0f) return;
        const Vector3 lip = Vector3Scale(f.lip, R), centre = Vector3Add(lip, Vector3Scale(f.down, 0.6f * f.poolRadius));
        const int64_t levelUm = std::min<int64_t>(std::llround((double)(f.top - f.drop - reg.floorM) * 1e6), topUm);
        for (int j = 0; j < kChunk; ++j)
            for (int i = 0; i < kChunk; ++i) {
                s0sites::Column& c = col[(size_t)j * kChunk + i];
                const bool fill = c.depthUm <= 0 && c.bedUm < levelUm, natural = c.naturalDepthUm == 0 && c.bedUm + c.cutUm < levelUm;
                if (!fill && !natural) continue;
                const Vector3 p = Vector3Scale(t.columnDir(i, j, R), R);
                if (Vector3Distance(p, centre) >= f.poolRadius || Vector3DotProduct(Vector3Subtract(p, lip), f.down) < 0.0f) continue;
                if (natural) c.naturalDepthUm = (int32_t)std::min<int64_t>(levelUm - c.bedUm - c.cutUm, INT32_MAX);
                if (!fill) continue;
                c.depthUm = (int32_t)std::min<int64_t>(levelUm - c.bedUm, INT32_MAX);
                ++pool;
            }
    });
    return out;
}

void Source::chunk(int cx, int cy, s0sites::Column* out) const {
    std::vector<s0sites::ExtraRock> more;
    chunkRock(cx, cy, out, more);
}

void Source::chunkRock(int cx, int cy, s0sites::Column* out, std::vector<s0sites::ExtraRock>& more) const {
    const std::pair<int, int> key{ cx, cy };
    std::shared_ptr<const Cols> cols;
    std::shared_ptr<const TerrainDeltas> d;
    uint64_t was = 0;
    {
        std::lock_guard<std::mutex> lock(mx);
        auto it = cache.find(key);
        if (it != cache.end()) {
            it->second.used = ++clock;
            cols = it->second.cols;
            ++st.hits;
        }
        d = deltas;
        was = epoch;
    }
    if (!cols) { // two threads may sample one chunk: the same columns
        const auto start = std::chrono::steady_clock::now();
        int pool = 0, clipped = 0;
        cols = sample(cx, cy, d.get(), pool, clipped);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
        std::lock_guard<std::mutex> lock(mx);
        ++st.built;
        st.buildMs += ms;
        st.maxMs = std::max(st.maxMs, ms);
        st.poolColumns += pool;
        st.clippedColumns += clipped;
        if (was == epoch) {
            cache[key] = { cols, ++clock };
            if (cache.size() > kCacheChunks)
                cache.erase(std::min_element(cache.begin(), cache.end(), [](const auto& a, const auto& b) { return a.second.used < b.second.used; }));
        }
    }
    std::copy(cols->col.begin(), cols->col.end(), out);
    more = cols->more;
}

void Source::setDeltas(std::shared_ptr<const TerrainDeltas> next) {
    std::lock_guard<std::mutex> lock(mx);
    // the delta chunks that differ between the two snapshots (unchanged ones are shared)
    std::vector<TerrainDeltas::Key> changed;
    auto diff = [&changed](const TerrainDeltas* a, const TerrainDeltas* b) {
        if (!a) return;
        for (const auto& [k, c] : a->chunks) {
            if (!b) { changed.push_back(k); continue; }
            const auto it = b->chunks.find(k);
            if (it == b->chunks.end() || it->second != c) changed.push_back(k);
        }
    };
    diff(next.get(), deltas.get());
    diff(deltas.get(), next.get());
    deltas = std::move(next);
    if (changed.empty()) return;
    ++epoch;
    const float R = field->radius, side = (float)kDeltaChunk * kVoxelSize;
    for (TerrainDeltas::Key k : changed) {
        int x, y, z;
        TerrainDeltas::Unpack(k, x, y, z);
        float x0 = 1e9f, y0 = 1e9f, x1 = -1e9f, y1 = -1e9f;
        for (int n = 0; n < 8; ++n) { // its corners, a lattice step out (trilinear sampling)
            auto at = [&](int c, int bit) { return (float)(c + bit) * side + (bit ? kVoxelSize : -kVoxelSize); };
            float fx, fy;
            if (!FrameXY(reg, Vector3Normalize({ at(x, n & 1), at(y, (n >> 1) & 1), at(z, n >> 2) }), R, fx, fy)) continue;
            x0 = std::min(x0, fx); x1 = std::max(x1, fx);
            y0 = std::min(y0, fy); y1 = std::max(y1, fy);
        }
        for (auto it = cache.begin(); it != cache.end();) {
            const float cx0 = (float)(it->first.first * kChunk - reg.nx / 2), cy0 = (float)(it->first.second * kChunk - reg.ny / 2);
            if (x1 >= cx0 && x0 <= cx0 + (float)kChunk && y1 >= cy0 && y0 <= cy0 + (float)kChunk) it = cache.erase(it);
            else ++it;
        }
    }
}

Stats Source::stats() const {
    std::lock_guard<std::mutex> lock(mx);
    return st;
}

} // namespace s0source
