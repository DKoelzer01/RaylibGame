#include "s0terrain.h"
#include "envflag.h"
#include "rivers.h"
#include "terraindeltas.h"
#include "voxel.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#endif

namespace s0terrain {
namespace {

// The box centre: census link 331417 (19.502417, 91.405640), 69 m west and 1 m north, so the fall's lip stands 16 m
// east of the middle with 48 m of river above it and 80 m of basin and outflow below.
constexpr float kCandLat = 19.502417f, kCandLon = 91.405640f, kShiftE = -69.0f, kShiftN = 1.0f;
constexpr float kLipX = 16.0f;                  // box m: the lip
constexpr float kBasinX = kLipX - kBasinR;      // the basin's middle: its waterline reaches the lip's foot
constexpr float kBankSlope = 0.5f;              // m up per m out of the shore: walkable
constexpr float kSourceX = 62.5f;               // box m: the source columns (one in from the east edge)
constexpr double kChannelShare = 0.25;          // m^3/s per m of river width, as a released reach is fed (fluid.cpp, #432)

struct Axes { Vector3 c, e, n; };
Axes CandAxes() {
    const float la = kCandLat * DEG2RAD, lo = kCandLon * DEG2RAD;
    const Vector3 c = { cosf(la) * cosf(lo), sinf(la), cosf(la) * sinf(lo) };
    const Vector3 e = Vector3Normalize(Vector3CrossProduct(c, { 0, 1, 0 }));
    return { c, e, Vector3CrossProduct(e, c) };
}
Axes BoxAxes(float radius) {
    const Axes a = CandAxes();
    const Vector3 c = Vector3Normalize(Vector3Add(a.c, Vector3Add(Vector3Scale(a.e, kShiftE / radius), Vector3Scale(a.n, kShiftN / radius))));
    const Vector3 e = Vector3Normalize(Vector3CrossProduct(c, { 0, 1, 0 }));
    return { c, e, Vector3CrossProduct(e, c) };
}

// The cap the basin puts on the ground at box coordinates (x, y).
float Cap(float x, float y) {
    const float r = std::hypot(x - kBasinX, y);
    if (r >= kBasinR) return kLakeLevelM + kBankSlope * (r - kBasinR);
    return kLakeLevelM - kLakeDepthM * (1.0f - (r / kBasinR) * (r / kBasinR));
}

constexpr float kDigSearchM = 64.0f; // how far under the generated ground a dug bed is looked for

// Fills out.rock, out.bedUm and the box (out.nx, ny, i0, j0, the axes and R set). nz > 0: floorM and nz as given; else
// both from the ground and the water levels.
void Fill(const PlanetField& field, const TerrainDeltas* deltas, Table& out, float floorM, int nz,
          const std::vector<float>& waterLevel, bool countVoids) {
    const int nx = out.nx, ny = out.ny;
    const float R = field.radius;
    struct Col { float elev, top, bed; };
    std::vector<Col> cols((size_t)nx * ny);
    bool edited = false;
    // The solid at altitude alt of column direction d, whose generated top ground is top.
    auto solidAt = [&](Vector3 d, float elev, float top, float alt) {
        const Vector3 p = Vector3Scale(d, R + alt);
        const float delta = edited ? deltas->sample(p) : 0.0f;
        if (delta == 0.0f && alt <= top) return true;
        float base = alt <= top ? std::max(field.densityNoCaves(p, R + alt, elev, nullptr), ISO_LEVEL + DENSITY_GRADIENT * (top - alt))
                                : field.densityInColumn(p, R + alt, elev, 0.0f, nullptr);
        return base + delta >= ISO_LEVEL;
    };
    // The top ground: the highest solid without the caves (the 3D band's hills and shelves rise over elev).
    Vector3 lo3{ 1e9f, 1e9f, 1e9f }, hi3{ -1e9f, -1e9f, -1e9f };
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const Vector3 d = out.columnDir(i, j, R);
            Col& col = cols[(size_t)j * nx + i];
            col.elev = field.elevation(d, 0.0f);
            PlanetField::Column3D c3 = field.terrain3DColumn(d, col.elev);
            c3.river = field.riverChannel(d);
            auto ground = [&](float alt) { return field.densityNoCaves(Vector3Scale(d, R + alt), R + alt, col.elev, &c3) >= ISO_LEVEL; };
            const bool band = c3.mask > 0.0f;
            const float step = band ? 1.5f : 0.5f;
            float hi = col.elev + (band ? 48.0f : 3.0f), lo = hi;
            while (lo > col.elev - 32.0f && !ground(lo)) { hi = lo; lo -= step; }
            for (int k = 0; k < 8; ++k) { const float m = 0.5f * (lo + hi); (ground(m) ? lo : hi) = m; }
            col.top = col.bed = lo;
            const Vector3 p = Vector3Scale(d, R + lo);
            lo3 = Vector3Min(lo3, p); hi3 = Vector3Max(hi3, p);
        }
    if (deltas && !deltas->empty()) {
        std::vector<std::pair<TerrainDeltas::Key, const DeltaChunk*>> near;
        deltas->chunksIn(Vector3SubtractValue(lo3, kDigSearchM), Vector3AddValue(hi3, kDigSearchM), near);
        edited = !near.empty();
    }
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const Vector3 d = out.columnDir(i, j, R);
            Col& col = cols[(size_t)j * nx + i];
            if (edited) { // dug or placed: the bed is the top of the lowest run of solid, so a built roof or bridge stays a roof
                float a = col.top - kDigSearchM;
                while (a < col.top + kDigSearchM && solidAt(d, col.elev, col.top, a)) a += 0.5f;
                float under = a - 0.5f, over = a;
                for (int k = 0; k < 8; ++k) { const float m = 0.5f * (under + over); (solidAt(d, col.elev, col.top, m) ? under : over) = m; }
                col.bed = under;
            }
            if (!countVoids) continue;
            // A cave, shaft or undercut under the top: the field has air somewhere in the 32 m below it.
            for (float a = col.top - 1.0f; a > col.top - 32.0f; a -= 2.0f)
                if (field.densityInColumn(Vector3Scale(d, R + a), R + a, col.elev, 0.0f, nullptr) < ISO_LEVEL) { ++out.filledColumns; break; }
        }
    if (nz <= 0) {
        float lowest = 1e9f, highest = -1e9f;
        for (size_t q = 0; q < cols.size(); ++q) {
            lowest = std::min(lowest, cols[q].bed);
            highest = std::max({ highest, cols[q].bed, waterLevel[q] });
        }
        floorM = std::floor(lowest) - 2.0f;
        nz = (int)std::ceil(highest - floorM) + 8;
    }
    out.floorM = floorM;
    out.nz = nz;
    out.origin = Vector3Add(Vector3Scale(out.up, R + floorM),
                            Vector3Add(Vector3Scale(out.east, (float)out.i0), Vector3Scale(out.north, (float)out.j0)));
    out.rock = swe::Terrain3(nx, ny, nz);
    out.bedUm.assign((size_t)nx * ny, 0);
    out.lakeUm.assign((size_t)nx * ny, 0);
    out.riverUm.assign((size_t)nx * ny, 0);
    out.sourceMm3s.assign((size_t)nx * ny, 0);
    const int64_t topUm = (int64_t)nz * 1000000;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const size_t q = (size_t)j * nx + i;
            const Col& col = cols[q];
            const Vector3 d = out.columnDir(i, j, R);
            const int64_t um = std::clamp<int64_t>(std::llround((double)(col.bed - floorM) * 1e6), 0, topUm);
            out.bedUm[q] = swe::SnapBedUm(um, 1000000);
            const int ground = (int)(out.bedUm[q] / 1000000);
            // Over the top ground only boulders and builds are left: 16 m of it, or the whole box where edited.
            const float upTo = edited ? 1e9f : col.top + 16.0f;
            for (int k = 0; k < nz; ++k) {
                const float alt = floorM + (float)k + 0.5f;
                out.rock.set(i, j, k, k < ground || (k > ground && alt < upTo && solidAt(d, col.elev, col.top, alt)));
            }
            out.rock.setBedUm(i, j, out.bedUm[q]); // last: the part of a layer is dropped by a later set() that moves the ground
        }
}

// The plunge pools' water from the fall record: a column in a pool (inside its radius, past the lip) that
// waterSourceAt left dry gets the lower water's level. Returns those columns.
std::vector<size_t> PlungePools(const PlanetField& field, const Table& t, std::vector<float>& level, std::vector<uint8_t>& kind) {
    std::vector<size_t> added;
    const RiverNetwork* net = field.rivers();
    if (!net) return added;
    const float R = field.radius;
    constexpr int kTile = 64;
    constexpr float kReach = 90.0f; // a tile's half diagonal (45 m) and the farthest a pool reaches from its lip (40 m)
    for (int tj = 0; tj < t.ny; tj += kTile)
        for (int ti = 0; ti < t.nx; ti += kTile)
            net->forEachFallNear(t.columnDir(ti + kTile / 2, tj + kTile / 2, R), kReach, [&](const RiverNetwork::Fall& f) {
                if (f.poolRadius <= 0.0f) return;
                const Vector3 lip = Vector3Scale(f.lip, R), centre = Vector3Add(lip, Vector3Scale(f.down, 0.6f * f.poolRadius));
                for (int j = tj; j < std::min(tj + kTile, t.ny); ++j)
                    for (int i = ti; i < std::min(ti + kTile, t.nx); ++i) {
                        const size_t q = (size_t)j * t.nx + i;
                        if (kind[q]) continue;
                        const Vector3 p = Vector3Scale(t.columnDir(i, j, R), R);
                        if (Vector3Distance(p, centre) >= f.poolRadius || Vector3DotProduct(Vector3Subtract(p, lip), f.down) < 0.0f) continue;
                        kind[q] = 1;
                        level[q] = f.top - f.drop;
                        added.push_back(q);
                    }
            });
    return added;
}

// The rivers crossing the edges: sources where one flows in, an open side where one flows out.
void Crossings(const PlanetField& field, const SourceRule& rule, Table& out) {
    const RiverNetwork* net = field.rivers();
    if (!net) return;
    const int nx = out.nx, ny = out.ny;
    const float R = field.radius;
    for (int s = 0; s < 4; ++s) {
        const swe::Side side = (swe::Side)s;
        const bool we = side == swe::West || side == swe::East;
        const int len = we ? ny : nx;
        const Vector3 inward = side == swe::West ? out.east : side == swe::East ? Vector3Negate(out.east)
                             : side == swe::South ? out.north : Vector3Negate(out.north);
        std::vector<int> run;
        RiverNetwork::Hit best;
        auto close = [&]() {
            if (run.empty()) return;
            const float dot = Vector3DotProduct(best.down, inward);
            if (std::fabs(dot) > 0.25f) { // else it runs along the edge
                Reach r;
                r.side = side; r.inflow = dot > 0.0f; r.piece = best.piece; r.columns = run;
                int64_t low = INT64_MAX;
                for (int q : run) low = std::min(low, out.bedUm[q]);
                r.channel.widthM = 2.0f * best.halfWidth;
                r.channel.depthM = std::max(0.0f, best.level - out.floorM - (float)((double)low * 1e-6));
                r.channel.slope = best.slope;
                if (r.inflow) {
                    std::vector<int> deep;
                    for (int q : run) if (out.bedUm[q] <= low + 500000) deep.push_back(q);
                    const double flow = rule ? rule(r.channel) : PlaceholderDischarge(r.channel);
                    const int64_t each = (int64_t)std::llround(flow * 1e9) / (int64_t)deep.size();
                    for (int q : deep) { out.sourceMm3s[q] += each; out.dischargeMm3s += each; r.mm3s += each; }
                }
                out.reaches.push_back(std::move(r));
            }
            run.clear();
        };
        for (int t = 0; t < len; ++t) {
            const int i = we ? (side == swe::West ? 1 : nx - 2) : t, j = we ? t : (side == swe::South ? 1 : ny - 2);
            const int q = j * nx + i;
            const RiverNetwork::Hit hit = net->nearest(out.columnDir(i, j, R), 60.0f);
            if (!hit.found || hit.dist > hit.halfWidth || out.lakeUm[q]) { close(); continue; }
            if (run.empty() || hit.dist < best.dist) best = hit;
            run.push_back(q);
        }
        close();
    }
    // Outlets. Config has one edge type per side, so an opened side's other edge columns are walled in the input.
    for (int s = 0; s < 4; ++s) {
        std::vector<char> open;
        for (const Reach& r : out.reaches) {
            if (r.inflow || r.side != s) continue;
            const bool we = s == swe::West || s == swe::East;
            if (open.empty()) open.assign(we ? ny : nx, 0);
            for (int q : r.columns) open[we ? q / nx : q % nx] = 1;
            out.edge[s] = swe::Edge::ManningOutflow;
            out.edgeSlopeE6[s] = std::max(out.edgeSlopeE6[s], (int)std::lround(std::clamp(r.channel.slope, 0.001f, 0.1f) * 1e6f));
        }
        for (int t = 0; t < (int)open.size(); ++t) {
            if (open[t]) continue;
            const int i = s == swe::West ? 0 : s == swe::East ? nx - 1 : t, j = s == swe::South ? 0 : s == swe::North ? ny - 1 : t;
            const size_t q = (size_t)j * nx + i;
            for (int k = 0; k < out.nz; ++k) out.rock.set(i, j, k, true);
            out.bedUm[q] = (int64_t)out.nz * 1000000;
            out.lakeUm[q] = out.riverUm[q] = 0;
            ++out.walledColumns;
        }
    }
}

} // namespace

double PlaceholderDischarge(const Channel& c) { return kChannelShare * c.widthM; }

Frame FrameAt(Vector3 dir) {
    Frame f;
    f.up = Vector3Normalize(dir);
    const Vector3 pole = std::fabs(f.up.y) < 0.999f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
    f.east = Vector3Normalize(Vector3CrossProduct(f.up, pole));
    f.north = Vector3CrossProduct(f.east, f.up);
    return f;
}

Rect Centred(Vector3 dir, int nx, int ny) {
    Rect r;
    r.frame = FrameAt(dir);
    r.i0 = -nx / 2; r.j0 = -ny / 2; r.nx = nx; r.ny = ny;
    return r;
}

bool SampleGround(const PlanetField& field, const TerrainDeltas* deltas, const Rect& rect, Table& out, std::string* why) {
    auto no = [why](const char* s) { if (why) *why = s; return false; };
    if (field.moon || field.sandbox) return no("no water on this body");
    if (rect.nx < 4 || rect.ny < 4) return no("rectangle too small");
    out = Table{};
    out.nx = rect.nx; out.ny = rect.ny; out.i0 = rect.i0; out.j0 = rect.j0;
    out.up = rect.frame.up; out.east = rect.frame.east; out.north = rect.frame.north;
    const float R = field.radius;
    // The water first: its levels set an unfixed box's top.
    std::vector<float> level((size_t)out.nx * out.ny, -1e9f);
    std::vector<uint8_t> kind((size_t)out.nx * out.ny, 0);
    for (int j = 0; j < out.ny; ++j)
        for (int i = 0; i < out.nx; ++i) {
            const PlanetField::WaterSource ws = field.waterSourceAt(out.columnDir(i, j, R));
            if (ws.kind) { level[(size_t)j * out.nx + i] = ws.level; kind[(size_t)j * out.nx + i] = (uint8_t)ws.kind; }
        }
    const std::vector<size_t> pools = PlungePools(field, out, level, kind);
    Fill(field, deltas, out, rect.floorM, rect.nz, level, rect.countVoids);
    const int64_t topUm = (int64_t)out.nz * 1000000;
    for (size_t q = 0; q < level.size(); ++q) {
        if (!kind[q]) continue;
        const int64_t um = std::min<int64_t>(std::llround((double)(level[q] - out.floorM) * 1e6), topUm) - out.bedUm[q];
        if (um > 0) (kind[q] == 1 ? out.riverUm : out.lakeUm)[q] = (int32_t)um;
    }
    for (size_t q : pools) out.poolColumns += out.riverUm[q] > 0;
    return true;
}

void AddRivers(const PlanetField& field, const SourceRule& rule, Table& window) { Crossings(field, rule, window); }

bool Sample(const PlanetField& field, const TerrainDeltas* deltas, const Rect& rect, const SourceRule& rule, Table& out, std::string* why) {
    if (!SampleGround(field, deltas, rect, out, why)) return false;
    AddRivers(field, rule, out);
    return true;
}

bool Enabled() {
    static const bool on = EnvFlag("RAYLIBGAME_WATER_S0");
    return on;
}

Vector3 DirAt(float x, float y, float radius) {
    const Axes a = BoxAxes(radius);
    return Vector3Normalize(Vector3Add(a.c, Vector3Add(Vector3Scale(a.e, x / radius), Vector3Scale(a.n, y / radius))));
}

namespace {
// The box's floor, m above sea level.
float FloorM() { return std::floor(kLakeLevelM - kLakeDepthM - 2.0f); }
} // namespace

float Prepared(Vector3 dir, float radius) {
    const Axes a = BoxAxes(radius);
    const float up = Vector3DotProduct(dir, a.c);
    if (up < 0.9f) return 0.0f;
    const float x = Vector3DotProduct(dir, a.e) / up * radius, y = Vector3DotProduct(dir, a.n) / up * radius;
    const float out = std::max(std::fabs(x), std::fabs(y)) - kHalfM;
    return std::clamp(1.0f - out / kPrepFadeM, 0.0f, 1.0f);
}

float Ground(Vector3 dir, float radius, float h) {
    const Axes c = CandAxes();
    if (Vector3DotProduct(dir, c.c) < 1.0f - 0.5f * (200.0f / radius) * (200.0f / radius)) return h; // over 200 m off
    const Axes a = BoxAxes(radius);
    const Vector3 p = Vector3Subtract(Vector3Scale(dir, 1.0f / Vector3DotProduct(dir, a.c)), a.c);
    const float x = Vector3DotProduct(p, a.e) * radius, y = Vector3DotProduct(p, a.n) * radius;
    // Only below the lip: the fall's face and the river above it stay as generated. 0 at 1 m above the lip, 1 from it on.
    const float w = std::clamp(kLipX + 1.0f - x, 0.0f, 1.0f);
    if (w <= 0.0f) return h;
    const float cap = Cap(x, y);
    return cap < h ? h + (cap - h) * w : h;
}

Vector3 Table::columnDir(int i, int j, float radius) const {
    const float x = (float)(i0 + i) + 0.5f, y = (float)(j0 + j) + 0.5f;
    return Vector3Normalize(Vector3Add(up, Vector3Add(Vector3Scale(east, x / radius), Vector3Scale(north, y / radius))));
}

bool Build(const PlanetField& field, const TerrainDeltas* deltas, Spot& out, std::string* why) {
    auto no = [why](const char* s) { if (why) *why = s; return false; };
    if (field.terrainSeed() != kFieldSeed || field.moon || field.sandbox) return no("not the spot's planet");
    const RiverNetwork* net = field.rivers();
    if (!net) return no("no river network");
    const float R = field.radius;
    const Axes a = BoxAxes(R);
    out = Spot{};
    out.east = a.e; out.north = a.n; out.up = a.c;
    out.i0 = -out.nx / 2; out.j0 = -out.ny / 2;
    // The fall, where the box expects it.
    const Vector3 lipDir = DirAt(kLipX, 0.0f, R);
    RiverNetwork::Fall fall;
    bool found = false;
    net->forEachFallNear(lipDir, 8.0f, [&](const RiverNetwork::Fall& f) { if (!found || f.drop > fall.drop) { fall = f; found = true; } });
    if (!found) return no("no river fall at the spot");
    out.fallDropM = fall.drop;

    const int nx = out.nx, ny = out.ny;
    out.floorM = FloorM();
    out.nz = kNz;
    out.origin = Vector3Subtract(Vector3Scale(a.c, R + out.floorM),
                                 Vector3Add(Vector3Scale(a.e, 0.5f * (float)nx), Vector3Scale(a.n, 0.5f * (float)ny)));
    out.rock = swe::Terrain3(nx, ny, out.nz);
    out.bedUm.assign((size_t)nx * ny, 0);
    out.lakeUm.assign((size_t)nx * ny, 0);
    out.sourceMm3s.assign((size_t)nx * ny, 0);
    out.riverUm.assign((size_t)nx * ny, 0);
    const bool edited = deltas && !deltas->empty();
    const int64_t topUm = (int64_t)out.nz * 1000000;
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const Vector3 d = out.columnDir(i, j, R);
            const float elev = field.elevation(d, 0.0f);
            auto solidAt = [&](float alt) {
                const Vector3 p = Vector3Scale(d, R + alt);
                const float base = field.densityInColumn(p, R + alt, elev, 0.0f, nullptr);
                return (edited ? base + deltas->sample(p) : base) >= ISO_LEVEL;
            };
            // The bed is where the density (the ground the mesh is made of: noise, rock features and edits on top of
            // elevation()) first opens going up, from under the generated surface.
            float lo = std::max(out.floorM, elev - 8.0f);
            while (lo > out.floorM && !solidAt(lo)) lo = std::max(out.floorM, lo - 2.0f);
            float hi = lo;
            while (hi < out.floorM + (float)out.nz && solidAt(hi)) { lo = hi; hi += 0.25f; }
            for (int k = 0; k < 10; ++k) { const float m = 0.5f * (lo + hi); (solidAt(m) ? lo : hi) = m; }
            const float bed = lo;
            const int64_t um = std::clamp<int64_t>(std::llround((double)(bed - out.floorM) * 1e6), 0, topUm);
            const size_t q = (size_t)j * nx + i;
            out.bedUm[q] = swe::SnapBedUm(um, 1000000);
            const int ground = (int)(out.bedUm[q] / 1000000);
            for (int k = 0; k < out.nz; ++k)
                out.rock.set(i, j, k, k < ground || (k > ground && solidAt(out.floorM + (float)k + 0.5f)));
        }

    // The lake: every column under the level that joins the basin's middle, inside its waterline circle.
    const int64_t levelUm = (int64_t)std::llround((double)(kLakeLevelM - out.floorM) * 1e6);
    std::vector<int> open;
    auto wet = [&](int i, int j) {
        if (i < 0 || j < 0 || i >= nx || j >= ny) return;
        const size_t q = (size_t)j * nx + i;
        const float x = (float)i + 0.5f - 0.5f * (float)nx, y = (float)j + 0.5f - 0.5f * (float)ny;
        if (out.lakeUm[q] || out.bedUm[q] >= levelUm || std::hypot(x - kBasinX, y) > kBasinR + 1.0f) return;
        out.lakeUm[q] = (int32_t)(levelUm - out.bedUm[q]);
        open.push_back((int)q);
    };
    wet((int)std::floor(kBasinX) + nx / 2, ny / 2);
    while (!open.empty()) {
        const int q = open.back(); open.pop_back();
        wet(q % nx + 1, q / nx); wet(q % nx - 1, q / nx); wet(q % nx, q / nx + 1); wet(q % nx, q / nx - 1);
    }

    // The river in, spread over the channel's columns near the east edge; out through the west edge.
    const int si = (int)std::floor(kSourceX) + nx / 2;
    int64_t low = topUm;
    for (int j = ny / 2 - 10; j < ny / 2 + 10; ++j) low = std::min(low, out.bedUm[(size_t)j * nx + si]);
    std::vector<size_t> channel;
    for (int j = ny / 2 - 10; j < ny / 2 + 10; ++j)
        if (out.bedUm[(size_t)j * nx + si] <= low + 500000) channel.push_back((size_t)j * nx + si);
    const double q = kChannelShare * 2.0 * fall.halfWidth; // m^3/s
    const int64_t each = (int64_t)std::llround(q * 1e9) / (int64_t)channel.size();
    for (size_t c : channel) { out.sourceMm3s[c] = each; out.dischargeMm3s += each; }
    out.edge[swe::West] = swe::Edge::ManningOutflow;
    out.edgeSlopeE6[swe::West] = 20000;

    auto at = [&](float x, float y, float alt) { return Vector3Scale(DirAt(x, y, R), R + alt); };
    out.lip = at(kLipX, 0.0f, fall.top);
    out.lakeCentre = at(kBasinX, 0.0f, kLakeLevelM);
    out.bank = out.lakeCentre;
    for (int j = ny / 2; j < ny; ++j) { // the first dry ground north of the lake's middle
        const int i = (int)std::floor(kBasinX) + nx / 2;
        const float alt = out.floorM + (float)((double)out.bedUm[(size_t)j * nx + i] * 1e-6);
        if (alt < kLakeLevelM + 0.4f) continue;
        out.bank = at(kBasinX, (float)j + 0.5f - 0.5f * (float)ny, alt);
        break;
    }
    return true;
}

} // namespace s0terrain

#ifdef RAYLIBGAME_UNIT_TESTS
TEST(S0Terrain, GroundOnlyLowersAndOnlyAtTheSpot) {
    const float R = 60000.0f, H = 640.0f;
    using s0terrain::DirAt;
    for (float x = -64.0f; x <= 64.0f; x += 4.0f)
        for (float y = -64.0f; y <= 64.0f; y += 4.0f) {
            const float g = s0terrain::Ground(DirAt(x, y, R), R, H);
            EXPECT_LE(g, H);
            EXPECT_GE(g, s0terrain::kLakeLevelM - s0terrain::kLakeDepthM - 0.01f);
            if (x >= 18.0f) EXPECT_EQ(g, H) << x << " " << y; // above the fall
            EXPECT_EQ(s0terrain::Ground(DirAt(x, y, R), R, 600.0f), 600.0f); // lower ground is never raised
        }
    EXPECT_NEAR(s0terrain::Ground(DirAt(-2.0f, 0.0f, R), R, H), s0terrain::kLakeLevelM - s0terrain::kLakeDepthM, 0.05f);
    EXPECT_EQ(s0terrain::Ground(DirAt(300.0f, 0.0f, R), R, H), H);
    EXPECT_EQ(s0terrain::Ground(Vector3{ 0.0f, -1.0f, 0.0f }, R, H), H);
}


TEST(S0Terrain, PreparedOverTheBoxAndNowhereFarFromIt) {
    const float R = 60000.0f;
    using s0terrain::DirAt;
    using s0terrain::Prepared;
    EXPECT_EQ(Prepared(DirAt(0.0f, 0.0f, R), R), 1.0f);
    EXPECT_EQ(Prepared(DirAt(63.0f, -63.0f, R), R), 1.0f);
    EXPECT_NEAR(Prepared(DirAt(70.0f, 0.0f, R), R), 0.5f, 0.05f);
    EXPECT_EQ(Prepared(DirAt(90.0f, 0.0f, R), R), 0.0f);
    EXPECT_EQ(Prepared(Vector3{ 0.0f, -1.0f, 0.0f }, R), 0.0f);
}
#endif
