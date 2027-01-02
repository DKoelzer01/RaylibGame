#include "s0terrain.h"
#include "detmath.h"
#include "envflag.h"
#include "jobsystem.h"
#include "rivers.h"
#include "terraindeltas.h"
#include "voxel.h"
#include "world.h"

#include <raymath.h>
#include <algorithm>
#include <atomic>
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
    // (#5827) det and sqrtf, not libm's cosf/sinf/hypot: the switch-on ground must be the same bits on every platform.
    const Vector3 c = { det::Cosf(la) * det::Cosf(lo), det::Sinf(la), det::Cosf(la) * det::Sinf(lo) };
    const Vector3 e = Vector3Normalize(Vector3CrossProduct(c, { 0, 1, 0 }));
    return { c, e, Vector3CrossProduct(e, c) };
}
Axes BoxAxes(float radius) {
    const Axes a = CandAxes();
    const Vector3 c = Vector3Normalize(Vector3Add(a.c, Vector3Add(Vector3Scale(a.e, kShiftE / radius), Vector3Scale(a.n, kShiftN / radius))));
    const Vector3 e = Vector3Normalize(Vector3CrossProduct(c, { 0, 1, 0 }));
    return { c, e, Vector3CrossProduct(e, c) };
}

float Len(float x, float y) { return std::sqrt(x * x + y * y); }

// The cap the basin puts on the ground at box coordinates (x, y).
float Cap(float x, float y) {
    const float r = Len(x - kBasinX, y);
    if (r >= kBasinR) return kLakeLevelM + kBankSlope * (r - kBasinR);
    return kLakeLevelM - kLakeDepthM * (1.0f - (r / kBasinR) * (r / kBasinR));
}

constexpr float kDigSearchM = 64.0f; // how far under the generated ground a dug bed is looked for

// The direction of frame coordinates (x, y) m from the anchor.
Vector3 DirOf(const Table& t, float x, float y, float radius) {
    return Vector3Normalize(Vector3Add(t.up, Vector3Add(Vector3Scale(t.east, x / radius), Vector3Scale(t.north, y / radius))));
}

// fn(j) for every row j < ny, on js (null: WorldJobs()) and the caller, on `threads` threads at most (0: all), never above 8
// (63 threads built slower than 7). Rows must write disjoint data. Background priority: must not keep WorldIdle() false.
void Rows(int ny, JobSystem* js, int threads, const std::function<void(int)>& fn) {
    JobSystem& pool = js ? *js : WorldJobs();
    const int parts = std::min({ threads > 0 ? threads : (int)pool.threadCount() + 1, 8, ny });
    std::atomic<int> nextRow{ 0 };
    ParallelParts(pool, parts, [&](int) {
        for (int j; (j = nextRow.fetch_add(1)) < ny;) fn(j);
    }, kBackgroundPriority, JobTag::Other);
}

// (#6500) Is layer k, over the column's own ground layer, roof rock? solidAt(h): rock at h metres over the floor.
// The quarter points, not only the centre: a slab >= 0.5 m in the layer covers one of them. A thicker roof that only
// reaches into the layer (its top over, its bottom under) does not make it one: the next layer's centre holds that
// roof, and counting it would raise the bed by up to a layer. The ground layer is never a roof layer, so rock reaching
// up from it counts. A slab over a layer boundary that covers no centre counts once: in the lower layer if it reaches
// that layer's 0.75 point over the ground layer, else in the upper one (2.8-3.4 is layer 3's).
template <class Solid> bool RoofLayer(const Solid& solidAt, int k, int ground) {
    const float z = (float)k;
    const bool low = solidAt(z + 0.25f), high = solidAt(z + 0.75f);
    if (!low && !high) return false;
    if (solidAt(z + 0.5f)) return true;
    return (low && (k - 1 <= ground || !(solidAt(z) && solidAt(z - 0.25f)))) || (high && !(solidAt(z + 1.0f) && solidAt(z + 1.5f)));
}

// Fills out.rock, out.bedUm and the box (out.nx, ny, i0, j0, the axes and R set). nz > 0: floorM and nz as given; else
// both from the ground and the water levels.
void Fill(const PlanetField& field, const TerrainDeltas* deltas, Table& out, float floorM, int nz,
          const std::vector<float>& waterLevel, const std::vector<float>& elev, bool countVoids, JobSystem* js, int threads) {
    const int nx = out.nx, ny = out.ny;
    const float R = field.radius;
    // capped: rock already where the top scan starts. dugTop, carved: a dug column's top as the mesh has it (#6353).
    struct Col { float elev, top, bed; bool capped; float dugTop = 0.0f; bool carved = false; };
    std::vector<Col> cols((size_t)nx * ny);
    const bool dug = deltas && !deltas->empty();
    // The solid at altitude alt of column direction d, whose generated top ground is top.
    // mesh: on the mesh's surface instead of elev's (a dug column, #6353: elev's left a sill the dig had removed).
    auto solidAt = [&](Vector3 d, float elev, float top, float alt, bool mesh) {
        const Vector3 p = Vector3Scale(d, R + alt);
        const float delta = dug ? deltas->sample(p) : 0.0f;
        if (delta == 0.0f && alt <= top) return true;
        if (delta == 0.0f) return field.densityOnMesh(p, R + alt, true) >= ISO_LEVEL; // unedited: the mesh's surface, caves off
        float base = mesh ? field.densityOnMesh(p, R + alt, alt > top)
                   : alt <= top ? field.densityNoCaves(p, R + alt, elev, nullptr) : field.densityInColumn(p, R + alt, elev, 0.0f, nullptr);
        // Fill-under-top, non-mesh only: air under the top (an alcove) is filled on the generated pass, but on the
        // mesh pass it is left as the mesh has it, so a dug thin air gap reads its floor. Ground that is already
        // solid keeps its own density, the one a dig's delta was made against: raised to the top's, it outweighed
        // the carve under a rock (fluid/u-bend-s0, seed 7).
        if (!mesh && alt <= top && base < ISO_LEVEL) base = ISO_LEVEL + DENSITY_GRADIENT * (top - alt);
        return base + delta >= ISO_LEVEL;
    };
    // The top ground: the highest solid without the caves (the 3D band's hills and shelves rise over elev).
    Rows(ny, js, threads, [&](int j) {
        const RiverNetwork::NaturalScope natural; // per thread
        for (int i = 0; i < nx; ++i) {
            const Vector3 d = out.columnDir(i, j, R);
            Col& col = cols[(size_t)j * nx + i];
            col.elev = elev[(size_t)j * nx + i];
            PlanetField::Column3D c3 = field.terrain3DColumn(d, col.elev);
            c3.river = field.riverChannel(d);
            auto ground = [&](float alt) { return field.densityOnMesh(Vector3Scale(d, R + alt), R + alt, false) >= ISO_LEVEL; };
            const bool band = c3.mask > 0.0f;
            const float step = band ? 1.5f : 0.5f;
            float hi = col.elev + (band ? 48.0f : 3.0f), lo = hi;
            col.capped = ground(hi);
            while (lo > col.elev - 32.0f && !ground(lo)) { hi = lo; lo -= step; }
            for (int k = 0; k < 8; ++k) { const float m = 0.5f * (lo + hi); (ground(m) ? lo : hi) = m; }
            col.top = col.bed = lo;
        }
    });
    // Only skips work: with no delta chunk in reach of the bed search, no column of the rectangle would be touched. What a
    // column holds must not depend on the rectangle that asks for it, so nothing else reads this.
    bool nearEdits = false;
    if (dug) {
        Vector3 lo3{ 1e9f, 1e9f, 1e9f }, hi3{ -1e9f, -1e9f, -1e9f };
        for (int j = 0; j < ny; ++j)
            for (int i = 0; i < nx; ++i) {
                const Vector3 p = Vector3Scale(out.columnDir(i, j, R), R + cols[(size_t)j * nx + i].top);
                lo3 = Vector3Min(lo3, p); hi3 = Vector3Max(hi3, p);
            }
        std::vector<std::pair<TerrainDeltas::Key, const DeltaChunk*>> near;
        deltas->chunksIn(Vector3SubtractValue(lo3, kDigSearchM), Vector3AddValue(hi3, kDigSearchM), near);
        nearEdits = !near.empty();
    }
    std::atomic<int> filled{ 0 };
    std::vector<char> touchedGrid((size_t)nx * ny, 0); // (#6351) which columns' own probes met an edit
    Rows(ny, js, threads, [&](int j) {
        const RiverNetwork::NaturalScope natural;
        for (int i = 0; i < nx; ++i) {
            const Vector3 d = out.columnDir(i, j, R);
            Col& col = cols[(size_t)j * nx + i];
            if (nearEdits) { // dug or placed: the bed is the top of the lowest run of solid, so a built roof or bridge stays a roof
                // A rock over the scan's start: top is only where the scan began. A dug column needs the rock's own top, for a
                // floor cut above that start; an unedited one keeps what it has (old saves).
                float top = col.top;
                if (col.capped) {
                    auto rock = [&](float alt) { return field.densityNoCaves(Vector3Scale(d, R + alt), R + alt, col.elev, nullptr) >= ISO_LEVEL; };
                    float over = top + 0.5f;
                    while (over < col.elev + 48.0f && rock(over)) over += 0.5f;
                    float under = over - 0.5f;
                    for (int k = 0; k < 8; ++k) { const float m = 0.5f * (under + over); (rock(m) ? under : over) = m; }
                    top = under;
                }
                bool touched = false; // this column's own probes met an edit; else its bed stays the generated top
                bool carved = false, mesh = false;
                float ground = top;
                auto bedSolid = [&](float alt) {
                    const float delta = deltas->sample(Vector3Scale(d, R + alt));
                    if (delta == 0.0f) return alt <= ground; // no rubble or islands on the top
                    touched = true;
                    carved = carved || delta < 0.0f;
                    return solidAt(d, col.elev, ground, alt, mesh);
                };
                auto search = [&] {
                    const float step = mesh ? 0.25f : 0.5f;
                    float a = col.top - kDigSearchM;
                    while (a < col.top + kDigSearchM && bedSolid(a)) a += step;
                    float under = a - step, over = a;
                    for (int k = 0; k < 8; ++k) { const float m = 0.5f * (under + over); (bedSolid(m) ? under : over) = m; }
                    return under;
                };
                float bed = search();
                if (carved) { // (#6353) a dug column again, on the mesh's surface, from its own top
                    auto rock = [&](float alt) { return field.densityOnMesh(Vector3Scale(d, R + alt), R + alt, false) >= ISO_LEVEL; };
                    float over = top + 3.0f;
                    while (over < top + 48.0f && rock(over)) over += 0.5f;
                    float under = over - 0.5f;
                    while (under > top - 32.0f && !rock(under)) { over = under; under -= 0.5f; }
                    for (int k = 0; k < 8; ++k) { const float m = 0.5f * (under + over); (rock(m) ? under : over) = m; }
                    ground = col.dugTop = under;
                    mesh = col.carved = true;
                    bed = search();
                }
                touchedGrid[(size_t)j * nx + i] = touched;
                if (touched) { col.bed = bed; col.top = top; }
            }
            if (!countVoids) continue;
            // A cave, shaft or undercut under the top: the field has air somewhere in the 32 m below it.
            for (float a = col.top - 1.0f; a > col.top - 32.0f; a -= 2.0f)
                if (field.densityInColumn(Vector3Scale(d, R + a), R + a, col.elev, 0.0f, nullptr) < ISO_LEVEL) { ++filled; break; }
        }
    });
    // (#6351) The ring beside an edit: an untouched capped column next to a touched one reads the scan start as its
    // top, about 4 m under the rock's own top, and water dug beside it runs into the false band. Same rock search as
    // the edited columns; with no delta of its own, its bed is that top.
    if (nearEdits)
        Rows(ny, js, threads, [&](int j) {
            const RiverNetwork::NaturalScope natural;
            for (int i = 0; i < nx; ++i) {
                Col& col = cols[(size_t)j * nx + i];
                if (!col.capped || touchedGrid[(size_t)j * nx + i]) continue;
                bool beside = false;
                for (int dj = -1; dj <= 1 && !beside; ++dj)
                    for (int di = -1; di <= 1; ++di)
                        if ((di || dj) && i + di >= 0 && i + di < nx && j + dj >= 0 && j + dj < ny
                                && touchedGrid[(size_t)(j + dj) * nx + (i + di)]) beside = true;
                if (!beside) continue;
                const Vector3 d = out.columnDir(i, j, R);
                auto rock = [&](float alt) { return field.densityOnMesh(Vector3Scale(d, R + alt), R + alt, false) >= ISO_LEVEL; };
                float over = col.top + 0.5f;
                while (over < col.elev + 48.0f && rock(over)) over += 0.5f;
                float under = over - 0.5f;
                for (int k = 0; k < 8; ++k) { const float m = 0.5f * (under + over); (rock(m) ? under : over) = m; }
                col.top = col.bed = under;
            }
        });
    out.filledColumns += filled;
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
    // The box's middle where columnDir puts it, its corner half the box back along the axes (as Build's box).
    const Vector3 mid = DirOf(out, (float)out.i0 + 0.5f * (float)nx, (float)out.j0 + 0.5f * (float)ny, R);
    out.origin = Vector3Subtract(Vector3Scale(mid, R + floorM),
                                 Vector3Add(Vector3Scale(out.east, 0.5f * (float)nx), Vector3Scale(out.north, 0.5f * (float)ny)));
    out.rock = swe::Terrain3(nx, ny, nz);
    out.bedUm.assign((size_t)nx * ny, 0);
    out.naturalUm.assign((size_t)nx * ny, 0);
    out.underSea.assign((size_t)nx * ny, 0);
    out.naturalDepthUm.assign((size_t)nx * ny, 0);
    out.lakeUm.assign((size_t)nx * ny, 0);
    out.riverUm.assign((size_t)nx * ny, 0);
    out.sourceMm3s.assign((size_t)nx * ny, 0);
    const int64_t topUm = (int64_t)nz * 1000000;
    Rows(ny, js, threads, [&](int j) { // one byte a rock cell: rows are disjoint
        const RiverNetwork::NaturalScope natural;
        for (int i = 0; i < nx; ++i) {
            const size_t q = (size_t)j * nx + i;
            const Col& col = cols[q];
            const Vector3 d = out.columnDir(i, j, R);
            // no lower clamp: a bed below the floor keeps its true (negative) height
            auto snapped = [&](float alt) { return swe::SnapBedUm(std::min<int64_t>(std::llround((double)(alt - floorM) * 1e6), topUm), 1000000); };
            out.bedUm[q] = snapped(col.bed);
            out.naturalUm[q] = snapped(col.top);
            out.underSea[q] = col.bed < 0.0f;
            const int ground = (int)(out.bedUm[q] / 1000000);
            // Over the top ground only boulders and builds are left: 16 m of it, and higher up what was placed.
            auto layer = [&](float alt) {
                if (alt >= col.top + 16.0f && !(dug && deltas->sample(Vector3Scale(d, R + alt)) > 0.0f)) return false;
                return solidAt(d, col.elev, col.carved ? col.dugTop : col.top, alt, col.carved);
            };
            for (int k = 0; k < nz; ++k) {
                out.rock.set(i, j, k, k < ground || (k > ground && RoofLayer([&](float h) { return layer(floorM + h); }, k, ground)));
            }
        }
    });
    // Last: the part of a layer is dropped by a later set() that moves the ground. Serial: the first part allocates.
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) out.rock.setBedUm(i, j, out.bedUm[(size_t)j * nx + i]);
}

// The rivers crossing the edges: sources where one flows in, an open side where one flows out. The columns one in from
// the edges are walked as one loop, each once, so a crossing at a corner is one reach on one side, and no source lands
// on the outer ring, which an opened side walls.
void Crossings(const PlanetField& field, const SourceRule& rule, Table& out) {
    const RiverNetwork* net = field.rivers();
    if (!net) return;
    const int nx = out.nx, ny = out.ny;
    const float R = field.radius;
    const Vector3 inward[4] = { out.east, Vector3Negate(out.east), out.north, Vector3Negate(out.north) }; // by swe::Side
    static_assert(swe::West == 0 && swe::East == 1 && swe::South == 2 && swe::North == 3);
    auto onSide = [&](int q, int s) {
        const int i = q % nx, j = q / nx;
        return s == swe::West ? i == 1 : s == swe::East ? i == nx - 2 : s == swe::South ? j == 1 : j == ny - 2;
    };
    std::vector<int> ring;
    for (int i = 1; i <= nx - 2; ++i) ring.push_back(nx + i);
    for (int j = 2; j <= ny - 2; ++j) ring.push_back(j * nx + nx - 2);
    for (int i = nx - 3; i >= 1; --i) ring.push_back((ny - 2) * nx + i);
    for (int j = ny - 3; j >= 2; --j) ring.push_back(j * nx + 1);
    std::vector<RiverNetwork::Hit> hits;
    std::vector<char> wet;
    for (int q : ring) {
        const RiverNetwork::Hit hit = net->nearest(out.columnDir(q % nx, q / nx, R), 60.0f);
        hits.push_back(hit);
        wet.push_back(hit.found && hit.dist <= hit.halfWidth && !out.lakeUm[q]);
    }
    std::vector<int> run;
    RiverNetwork::Hit best;
    int flows = 0; // the run's direction: 1 in, -1 out, 0 along the edge so far
    auto close = [&]() {
        if (run.empty()) return;
        int side = -1;
        float dot = 0.0f;
        for (int s = 0; s < 4; ++s) {
            const float d = Vector3DotProduct(best.down, inward[s]);
            if (std::fabs(d) > std::fabs(dot) && std::any_of(run.begin(), run.end(), [&](int q) { return onSide(q, s); })) { side = s; dot = d; }
        }
        if (std::fabs(dot) > 0.25f) { // else it runs along the edge
            Reach r;
            r.side = (swe::Side)side; r.inflow = dot > 0.0f; r.piece = best.piece;
            int64_t low = INT64_MAX;
            for (int q : run)
                if (onSide(q, side)) { r.columns.push_back(q); low = std::min(low, out.bedUm[q]); }
            r.channel.widthM = 2.0f * best.halfWidth;
            r.channel.depthM = std::max(0.0f, best.level - out.floorM - (float)((double)low * 1e-6));
            r.channel.slope = best.slope;
            if (r.inflow) {
                std::vector<int> deep;
                for (int q : r.columns) if (out.bedUm[q] <= low + 500000) deep.push_back(q);
                const double flow = rule ? rule(r.channel) : PlaceholderDischarge(r.channel);
                const int64_t each = (int64_t)std::llround(flow * 1e9) / (int64_t)deep.size();
                for (int q : deep) { out.sourceMm3s[q] += each; out.dischargeMm3s += each; r.mm3s += each; }
            }
            out.reaches.push_back(std::move(r));
        }
        run.clear();
        flows = 0;
    };
    const int len = (int)ring.size();
    int start = 0; // a dry column, so that no crossing is cut in two where the loop closes
    while (start < len && wet[start]) ++start;
    for (int k = 0; k < len; ++k) {
        const int t = (start + k) % len, q = ring[t];
        if (!wet[t]) { close(); continue; }
        const RiverNetwork::Hit& hit = hits[t];
        float dot = 0.0f;
        for (int s = 0; s < 4; ++s) {
            const float d = Vector3DotProduct(hit.down, inward[s]);
            if (onSide(q, s) && std::fabs(d) > std::fabs(dot)) dot = d;
        }
        const int way = dot > 0.25f ? 1 : dot < -0.25f ? -1 : 0;
        if (way * flows < 0) close(); // in and out side by side (a river cutting a corner) are two crossings
        if (way) flows = way;
        if (run.empty() || hit.dist < best.dist) best = hit;
        run.push_back(q);
    }
    close();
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

bool SampleGround(const PlanetField& field, const TerrainDeltas* deltas, const Rect& rect, Table& out, std::string* why, JobSystem* js, int threads) {
    auto no = [why](const char* s) { if (why) *why = s; return false; };
    if (field.moon || field.sandbox) return no("no water on this body");
    if (rect.nx < 4 || rect.ny < 4) return no("rectangle too small");
    // (#6351) A column's touched flag depends only on probes along its own line, and the ring pass looks one cell out
    // in every direction, so a bed depends on the sampled rectangle only through touched neighbours one cell outside
    // it. Sample one cell past every edge when floorM and nz are given (as every caller does), so edge columns see
    // their real 3x3 neighbourhood, then crop the margin away below. nz <= 0 derives floorM and nz from the ground,
    // so leave the rectangle alone there.
    Rect work = rect;
    const bool margin = work.nz > 0;
    if (margin) { work.i0 -= 1; work.j0 -= 1; work.nx += 2; work.ny += 2; }
    out = Table{};
    out.nx = work.nx; out.ny = work.ny; out.i0 = work.i0; out.j0 = work.j0;
    out.up = rect.frame.up; out.east = rect.frame.east; out.north = rect.frame.north;
    const float R = field.radius;
    const RiverNetwork::NaturalScope natural; // the generated water: a dam's or a release's flow override is not read
    // The water first: its levels set an unfixed box's top. A fall's plunge pool is in it: nearest() reports the lower
    // water out to the pool's rim (the fall record's radius).
    std::vector<float> level((size_t)out.nx * out.ny, -1e9f);
    std::vector<uint8_t> kind((size_t)out.nx * out.ny, 0);
    std::vector<float> elev(level.size()); // the generated surface, for the sea here and the ground in Fill
    out.river.assign(level.size(), RiverColumn{});
    const RiverNetwork* net = field.rivers();
    Rows(out.ny, js, threads, [&](int j) {
        const RiverNetwork::NaturalScope rows; // per thread
        for (int i = 0; i < out.nx; ++i) {
            const size_t q = (size_t)j * out.nx + i;
            const Vector3 d = out.columnDir(i, j, R);
            elev[q] = field.elevation(d, 0.0f);
            const PlanetField::WaterSource ws = field.waterSourceAt(d);
            // The sea has no source of its own: generated ground under sea level holds still water up to it (a lake's kind),
            // unless a higher water stands there (#5987).
            if ((!ws.kind || ws.level < 0.0f) && elev[q] < 0.0f) { level[q] = 0.0f; kind[q] = 2; continue; }
            if (!ws.kind) continue; // no source: not within a river's half width either (a river's reaches 1.05 of it)
            level[q] = ws.level; kind[q] = (uint8_t)ws.kind;
            float lake, outside;
            if (!net || (net->lakeAt(d, lake, outside) && outside < RiverNetwork::kLakeMargin)) continue;
            const RiverNetwork::Hit hit = net->nearest(d, 60.0f);
            if (!hit.found || hit.dist > hit.halfWidth) continue;
            out.river[q] = { Vector3DotProduct(hit.down, out.east), Vector3DotProduct(hit.down, out.north), 2.0f * hit.halfWidth, hit.depth, hit.slope };
        }
    });
    Fill(field, deltas, out, rect.floorM, rect.nz, level, elev, rect.countVoids, js, threads);
    const int64_t topUm = (int64_t)out.nz * 1000000;
    for (size_t q = 0; q < level.size(); ++q) {
        if (!kind[q]) continue;
        const int64_t surf = std::min<int64_t>(std::llround((double)(level[q] - out.floorM) * 1e6), topUm), um = surf - out.bedUm[q];
        out.naturalDepthUm[q] = (int32_t)std::max<int64_t>(0, surf - out.naturalUm[q]);
        if (um > 0) (kind[q] == 1 ? out.riverUm : out.lakeUm)[q] = (int32_t)um;
    }
    if (margin) {
        // Crop the 1-cell margin away, dropping the first and last row and column of every table. filledColumns
        // stays as counted over the expanded box.
        auto crop = [&](std::vector<int64_t>& v) {
            std::vector<int64_t> c;
            for (int j = 1; j < out.ny - 1; ++j)
                for (int i = 1; i < out.nx - 1; ++i) c.push_back(v[(size_t)j * out.nx + i]);
            v = std::move(c);
        };
        auto crop32 = [&](std::vector<int32_t>& v) {
            std::vector<int32_t> c;
            for (int j = 1; j < out.ny - 1; ++j)
                for (int i = 1; i < out.nx - 1; ++i) c.push_back(v[(size_t)j * out.nx + i]);
            v = std::move(c);
        };
        auto cropU8 = [&](std::vector<uint8_t>& v) {
            std::vector<uint8_t> c;
            for (int j = 1; j < out.ny - 1; ++j)
                for (int i = 1; i < out.nx - 1; ++i) c.push_back(v[(size_t)j * out.nx + i]);
            v = std::move(c);
        };
        crop(out.bedUm); crop(out.naturalUm); crop(out.sourceMm3s);
        crop32(out.naturalDepthUm); crop32(out.lakeUm); crop32(out.riverUm);
        cropU8(out.underSea);
        std::vector<RiverColumn> river;
        for (int j = 1; j < out.ny - 1; ++j)
            for (int i = 1; i < out.nx - 1; ++i) river.push_back(out.river[(size_t)j * out.nx + i]);
        out.river = std::move(river);
        swe::Terrain3 rock(out.nx - 2, out.ny - 2, out.nz);
        for (int j = 0; j < out.ny - 2; ++j)
            for (int i = 0; i < out.nx - 2; ++i)
                for (int k = 0; k < out.nz; ++k) rock.set(i, j, k, out.rock.solid(i + 1, j + 1, k));
        out.rock = std::move(rock);
        out.i0 += 1; out.j0 += 1; out.nx -= 2; out.ny -= 2;
        // The box's middle where columnDir puts it, its corner half the box back along the axes (as Fill).
        const Vector3 mid = DirOf(out, (float)out.i0 + 0.5f * (float)out.nx, (float)out.j0 + 0.5f * (float)out.ny, R);
        out.origin = Vector3Subtract(Vector3Scale(mid, R + out.floorM),
                                     Vector3Add(Vector3Scale(out.east, 0.5f * (float)out.nx), Vector3Scale(out.north, 0.5f * (float)out.ny)));
    }
    return true;
}

void AddRivers(const PlanetField& field, const SourceRule& rule, Table& window) {
    const RiverNetwork::NaturalScope natural;
    Crossings(field, rule, window);
}

bool Sample(const PlanetField& field, const TerrainDeltas* deltas, const Rect& rect, const SourceRule& rule, Table& out, std::string* why) {
    if (!SampleGround(field, deltas, rect, out, why)) return false;
    AddRivers(field, rule, out);
    return true;
}

bool Enabled() {
    static const bool on = EnvFlag("RAYLIBGAME_WATER_S0_SPOT");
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

std::string JoinRefusal(const std::string& worldgen, bool on) {
    const bool server = ("\n" + worldgen).find(std::string("\n") + kJoinLine) != std::string::npos;
    if (server == on) return std::string();
    return server ? "the server has the S0 water test on: start the game with RAYLIBGAME_WATER_S0_SPOT=1"
                  : "the server has the S0 water test off: start the game without RAYLIBGAME_WATER_S0_SPOT";
}

Vector3 Table::columnDir(int i, int j, float radius) const {
    return DirOf(*this, (float)(i0 + i) + 0.5f, (float)(j0 + j) + 0.5f, radius);
}

swe::SolidSpan RoofSpan(int k, int64_t um) {
    // a span under a quarter cell over the ground would be merged into it (swe::GroundTopUm): the opening stays
    return { std::max((int64_t)k * 1000000, um + 250000), (int64_t)(k + 1) * 1000000 };
}

std::vector<swe::SolidSpan> ColumnSpans(const Table& t, int i, int j) {
    constexpr int64_t kLayerUm = 1000000;
    const int64_t bed = t.bedUm[(size_t)j * t.nx + i];
    std::vector<swe::SolidSpan> solid{ { 0, bed } };
    for (int k = FirstRoofK(bed); k < t.nz; ++k)
        if (t.rock.solid(i, j, k)) solid.push_back({ k * kLayerUm, (k + 1) * kLayerUm });
    return solid;
}

std::vector<swe::SolidSpan> ScanColumn(const PlanetField& field, const TerrainDeltas* deltas, Vector3 d, float floorM, int nz) {
    const float R = field.radius;
    const bool edited = deltas && !deltas->empty();
    const float elev = field.elevation(d, 0.0f);
    auto solidAt = [&](float alt) {
        const Vector3 p = Vector3Scale(d, R + alt);
        const float base = field.densityOnMesh(p, R + alt, true);
        return (edited ? base + deltas->sample(p) : base) >= ISO_LEVEL;
    };
    // The bed is where the mesh's density (densityOnMesh, edits on top) first opens going up; elevation() only sets
    // where the scan starts.
    float lo = std::max(floorM, elev - 8.0f);
    // A tunnel dug wholly below that: the lowest opening an edit made, looked for a metre apart down to the box floor.
    // Only edited points are asked for their density, so an unedited column costs a few delta lookups.
    if (edited)
        for (float a = floorM + 0.5f; a < lo; a += 1.0f)
            if (deltas->sample(Vector3Scale(d, R + a)) != 0.0f && !solidAt(a)) { lo = std::max(floorM, a - 1.0f); break; }
    while (lo > floorM && !solidAt(lo)) lo = std::max(floorM, lo - 2.0f);
    float hi = lo;
    while (hi < floorM + (float)nz && solidAt(hi)) { lo = hi; hi += 0.25f; }
    for (int k = 0; k < 10; ++k) { const float m = 0.5f * (lo + hi); (solidAt(m) ? lo : hi) = m; }
    const int64_t um = std::clamp<int64_t>(std::llround((double)(lo - floorM) * 1e6), 0, (int64_t)nz * 1000000);
    std::vector<swe::SolidSpan> solid{ { 0, um } }; // not snapped: the drawn ground is this height
    const int ground = (int)(swe::SnapBedUm(um, 1000000) / 1000000);
    for (int k = ground + 1; k < nz; ++k) {
        if (RoofLayer([&](float h) { return solidAt(floorM + h); }, k, ground)) solid.push_back(RoofSpan(k, um));
    }
    return solid;
}

bool Build(const PlanetField& field, const TerrainDeltas* deltas, Spot& out, std::string* why, JobSystem* js, int threads) {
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
    out.groundUm.assign((size_t)nx * ny, 0);
    out.lakeUm.assign((size_t)nx * ny, 0);
    out.sourceMm3s.assign((size_t)nx * ny, 0);
    out.riverUm.assign((size_t)nx * ny, 0);
    // One column. It writes only its own bed, ground and rock bytes, so rows can run in any order on any thread.
    auto column = [&](int i, int j) {
        const std::vector<swe::SolidSpan> solid = ScanColumn(field, deltas, out.columnDir(i, j, R), out.floorM, out.nz);
        const size_t q = (size_t)j * nx + i;
        out.groundUm[q] = solid[0].z1Um;
        out.bedUm[q] = swe::SnapBedUm(solid[0].z1Um, 1000000);
        for (int k = 0; k < (int)(out.bedUm[q] / 1000000); ++k) out.rock.set(i, j, k, true);
        for (size_t s = 1; s < solid.size(); ++s) out.rock.set(i, j, (int)(solid[s].z0Um / 1000000), true);
    };
    JobSystem& pool = js ? *js : WorldJobs();
    std::atomic<int> nextRow{ 0 };
    // 8 at most: 63 threads built slower than 7
    const int parts = std::min({ threads > 0 ? threads : (int)pool.threadCount() + 1, 8, ny });
    ParallelParts(pool, parts, [&](int) {
        for (int j; (j = nextRow.fetch_add(1)) < ny;)
            for (int i = 0; i < nx; ++i) column(i, j);
    }, kBackgroundPriority, JobTag::Other); // background: the in-game build must not keep WorldIdle() false

    // The lake: every column under the level that joins the basin's middle, inside its waterline circle.
    const int64_t levelUm = (int64_t)std::llround((double)(kLakeLevelM - out.floorM) * 1e6);
    std::vector<int> open;
    auto wet = [&](int i, int j) {
        if (i < 0 || j < 0 || i >= nx || j >= ny) return;
        const size_t q = (size_t)j * nx + i;
        const float x = (float)i + 0.5f - 0.5f * (float)nx, y = (float)j + 0.5f - 0.5f * (float)ny;
        if (out.lakeUm[q] || out.bedUm[q] >= levelUm || Len(x - kBasinX, y) > kBasinR + 1.0f) return;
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
    const int64_t topUm = (int64_t)out.nz * 1000000;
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


TEST(S0Terrain, ScanColumnGivesTheUnsnappedGround) {
    PlanetField f(42u, 16000.0f, false);
    int snapMoves = 0;
    for (int n = 0; n < 64; ++n) {
        const Vector3 d = s0terrain::DirAt(3.0f * (float)(n % 8), 3.0f * (float)(n / 8), f.radius);
        const float elev = f.elevation(d, 0.0f), floorM = std::floor(elev) - 12.0f;
        const std::vector<swe::SolidSpan> solid = s0terrain::ScanColumn(f, nullptr, d, floorM, 32);
        const int64_t um = solid[0].z1Um;
        if (um <= 0 || um >= 32000000) continue;
        snapMoves += swe::SnapBedUm(um, 1000000) != um;
        const float top = floorM + (float)((double)um * 1e-6);
        auto solidAt = [&](float alt) {
            return f.densityOnMesh(Vector3Scale(d, f.radius + alt), f.radius + alt, true) >= ISO_LEVEL;
        };
        EXPECT_TRUE(solidAt(top - 0.02f)) << n;
        EXPECT_FALSE(solidAt(top + 0.02f)) << n;
    }
    EXPECT_GT(snapMoves, 0) << "no column where snapping would move the height";
}

TEST(S0Terrain, ScanColumnMatchesTheMeshGround) {
    PlanetField f(9u, 16000.0f, false);
    auto crossing = [](const auto& pred, float floorM, float elev) {
        float lo = std::max(floorM, elev - 8.0f);
        while (lo > floorM && !pred(lo)) lo = std::max(floorM, lo - 2.0f);
        float hi = lo;
        while (hi < floorM + 32.0f && pred(hi)) { lo = hi; hi += 0.25f; }
        for (int k = 0; k < 10; ++k) { const float m = 0.5f * (lo + hi); (pred(m) ? lo : hi) = m; }
        return lo;
    };
    int checked = 0;
    for (int n = 0; n < 4096 && checked < 3; ++n) {
        const Vector3 d = s0terrain::DirAt(25.0f * (float)(n % 64) - 800.0f, 25.0f * (float)(n / 64) - 800.0f, f.radius);
        const float elev = f.elevation(d, 0.0f), floorM = std::floor(elev) - 12.0f;
        const float meshTop = crossing([&](float alt) {
            return f.densityOnMesh(Vector3Scale(d, f.radius + alt), f.radius + alt, true) >= ISO_LEVEL;
        }, floorM, elev);
        const float rawTop = crossing([&](float alt) {
            return f.densityInColumn(Vector3Scale(d, f.radius + alt), f.radius + alt, elev, 0.0f, nullptr) >= ISO_LEVEL;
        }, floorM, elev);
        if (std::abs(meshTop - rawTop) <= 0.1f) continue;
        const auto solid = s0terrain::ScanColumn(f, nullptr, d, floorM, 32);
        ASSERT_FALSE(solid.empty()) << n;
        EXPECT_NEAR(floorM + (float)((double)solid[0].z1Um * 1e-6), meshTop, 0.05f) << n;
        ++checked;
    }
    EXPECT_GT(checked, 0) << "no column where the mesh and raw crossings differ by over 0.1 m";
}

TEST(S0Terrain, ThinSlabStraddlingALayerBoundaryCountsAsRoof) {
    PlanetField f(42u, 16000.0f, false);
    const Vector3 d = s0terrain::DirAt(0.0f, 0.0f, f.radius);
    const float floorAlt = f.elevation(d, 0.0f) - 4.0f;
    const float floorM = floorAlt - 0.05f;
    const s0terrain::Frame fr = s0terrain::FrameAt(d);
    auto carve = [&](TerrainDeltasBuilder& b, float a0, float a1) {
        TerrainEdit e{};
        e.center = Vector3Scale(d, f.radius + 0.5f * (a0 + a1));
        e.carve = true; e.box = true; e.half = { 2.0f, 2.0f, 0.5f * (a1 - a0) };
        e.ax = fr.east; e.ay = fr.north; e.az = d;
        e.radius = Vector3Length(e.half);
        b.apply(e, f);
    };
    { // A 0.6 m slab at relative 1.6-2.2 m covers neither centre (1.5, 2.5).
        TerrainDeltasBuilder b(TerrainDeltas{});
        carve(b, floorAlt, floorAlt + 1.55f);
        carve(b, floorAlt + 2.15f, floorAlt + 6.0f);
        const auto deltas = b.finish();
        const std::vector<swe::SolidSpan> solid = s0terrain::ScanColumn(f, deltas.get(), d, floorM, 16);
        bool layer1 = false;
        for (const swe::SolidSpan& s : solid) layer1 = layer1 || (s.z0Um >= 1000000 && s.z0Um < 2000000);
        EXPECT_TRUE(layer1) << "no layer-1 span for the thin slab";
    }
    { // Control: cap the slab away from 1.5 m up; a real hole still floods, no low roof span.
        TerrainDeltasBuilder b(TerrainDeltas{});
        carve(b, floorAlt + 1.5f, floorAlt + 6.0f);
        const auto deltas = b.finish();
        const std::vector<swe::SolidSpan> solid = s0terrain::ScanColumn(f, deltas.get(), d, floorM, 16);
        ASSERT_FALSE(solid.empty());
        for (size_t s = 1; s < solid.size(); ++s) EXPECT_GE(solid[s].z0Um, 6000000) << "unexpected low roof span";
    }
}

// (#6500) Which layers a slab makes: a thick roof's tail is none, a slab over a boundary with no centre is one.
TEST(S0Terrain, ASlabIsOneRoofLayerAndATailIsNone) {
    auto layers = [](float from, float to, int ground = 0) {
        std::vector<int> out;
        for (int k = ground + 1; k < 8; ++k)
            if (s0terrain::RoofLayer([&](float h) { return h >= from && h <= to; }, k, ground)) out.push_back(k);
        return out;
    };
    EXPECT_EQ(layers(1.6f, 2.2f), std::vector<int>({ 1 })); // over the boundary at 2
    EXPECT_EQ(layers(1.55f, 2.45f), std::vector<int>({ 1 }));
    EXPECT_EQ(layers(3.1f, 3.4f), std::vector<int>({ 3 }));
    EXPECT_EQ(layers(3.0f, 4.4f), std::vector<int>({ 3 })); // the top reaches into layer 4
    EXPECT_EQ(layers(2.6f, 4.0f), std::vector<int>({ 3 })); // the bottom reaches into layer 2
    EXPECT_EQ(layers(2.7f, 3.4f, 2), std::vector<int>({ 3 })); // layer 2 is the ground's (bed 2.1): 3 must hold it
}

TEST(S0Terrain, BedBelowTheRaisedFloorStaysNegative) {
    PlanetField f(42u, 16000.0f, false);
    s0terrain::Rect rect;
    rect.frame = s0terrain::FrameAt(Vector3{ 0.0f, 1.0f, 0.0f });
    rect.i0 = rect.j0 = -4;
    rect.nx = rect.ny = 8;
    rect.floorM = std::floor(f.elevation(Vector3{ 0.0f, 1.0f, 0.0f }, 0.0f)) + 5.0f; // 5 m over the ground
    rect.nz = 16;
    s0terrain::Table t;
    std::string why;
    ASSERT_TRUE(s0terrain::SampleGround(f, nullptr, rect, t, &why)) << why;
    EXPECT_LT(t.bedUm[(size_t)4 * 8 + 4], 0); // the true bed, below the raised floor
    EXPECT_GT(t.bedUm[(size_t)4 * 8 + 4], -10000000);
}

namespace {
Vector3 OffBy(const PlanetField& f, const s0terrain::Frame& a, Vector3 from, float x, float y) {
    return Vector3Normalize(Vector3Add(from, Vector3Add(Vector3Scale(a.east, x / f.radius), Vector3Scale(a.north, y / f.radius))));
}
// A column of f on level ground (as fluid/u-bend-s0 digs) where rock stands from elevation() + 3 m to over m above it
// and the 3D band does nothing, so the top scan of SampleGround starts inside the rock. col: the column's middle, 0.5 m
// east and north of the anchor of fr. False: none found.
bool RockOverTheScan(const PlanetField& f, float over, s0terrain::Frame& fr, Vector3& col) {
    const s0terrain::Frame base = s0terrain::FrameAt(Vector3{ 0.0f, 1.0f, 0.0f });
    auto rock = [&](Vector3 d, float elev, float h) {
        return f.densityNoCaves(Vector3Scale(d, f.radius + elev + h), f.radius + elev + h, elev, nullptr) >= ISO_LEVEL;
    };
    for (int j = 0; j < 1500; ++j)
        for (int i = 0; i < 1500; ++i) {
            const Vector3 d = OffBy(f, base, base.up, (float)i, (float)j);
            const float elev = f.elevation(d, 0.0f);
            if (elev < 8.0f || !rock(d, elev, over) || f.terrain3DColumn(d, elev).mask > 0.0f) continue;
            fr = s0terrain::FrameAt(OffBy(f, base, d, -0.5f, -0.5f));
            col = OffBy(f, fr, fr.up, 0.5f, 0.5f);
            const float at = f.elevation(col, 0.0f);
            bool filled = true;
            for (float h = 3.0f; h <= over; h += 0.5f) filled = filled && rock(col, at, h);
            if (!filled) continue;
            float lo = at, hi = at;
            for (int k = 0; k < 9; ++k) {
                const float h = f.elevation(OffBy(f, fr, col, 2.0f * (float)(k % 3 - 1), 2.0f * (float)(k / 3 - 1)), 0.0f);
                lo = std::min(lo, h); hi = std::max(hi, h);
            }
            if (hi - lo < 0.6f) return true;
        }
    return false;
}

// 4 x 4 columns round col, with (1, 1) on it.
s0terrain::Rect RectAt(const s0terrain::Frame& fr, float elev) {
    s0terrain::Rect rect;
    rect.frame = fr;
    rect.i0 = rect.j0 = -1;
    rect.nx = rect.ny = 4;
    rect.floorM = std::floor(elev) - 16.0f;
    rect.nz = 48;
    return rect;
}

// The deltas of a box of half x half m dug round col from altitude a0 to a1.
std::shared_ptr<const TerrainDeltas> Dug(const PlanetField& f, const s0terrain::Frame& fr, Vector3 col, float half, float a0, float a1) {
    TerrainEdit e{};
    e.center = Vector3Scale(col, f.radius + 0.5f * (a0 + a1));
    e.carve = true; e.box = true; e.half = { half, half, 0.5f * (a1 - a0) };
    e.ax = fr.east; e.ay = fr.north; e.az = col;
    e.radius = Vector3Length(e.half);
    TerrainDeltasBuilder b(TerrainDeltas{});
    b.apply(e, f);
    return b.finish();
}

// The bed of column (1, 1), m of altitude.
float BedAt(const s0terrain::Table& t) { return t.floorM + (float)((double)t.bedUm[(size_t)1 * 4 + 1] * 1e-6); }
} // namespace

// A dig under such a rock reads the floor it was dug to, open or under a roof. The top was taken as elevation + 3 m, and
// the density boosted up to it outweighed the carve: the bed read 3 m over the ground.
TEST(S0Terrain, DigUnderARockOverTheScanReadsItsFloor) {
    const PlanetField f(7u, 16000.0f, false);
    s0terrain::Frame fr;
    Vector3 col{};
    ASSERT_TRUE(RockOverTheScan(f, 3.0f, fr, col));
    const float elev = f.elevation(col, 0.0f), floorAlt = elev - 4.0f;
    const s0terrain::Rect rect = RectAt(fr, elev);
    for (const float topAlt : { elev + 8.0f, floorAlt + 1.0f }) { // a shaft open to the sky; a tunnel under an undug rock roof
        const auto deltas = Dug(f, fr, col, 2.0f, floorAlt, topAlt);
        s0terrain::Table t;
        std::string why;
        ASSERT_TRUE(s0terrain::SampleGround(f, deltas.get(), rect, t, &why)) << why;
        EXPECT_NEAR(BedAt(t), floorAlt, 0.3f) << "dug up to " << topAlt - elev << " m over the ground";
        if (topAlt > elev) continue;
        const int roofK = (int)std::floor(floorAlt + 2.0f - rect.floorM); // the layer 1 m over the tunnel
        EXPECT_TRUE(t.rock.solid(1, 1, roofK));
        EXPECT_FALSE(t.rock.solid(1, 1, roofK - 2)); // the tunnel itself
    }
}

// A floor cut into the rock more than 3 m above the ground, over where the top scan starts.
TEST(S0Terrain, FloorDugIntoARockAboveTheScanIsTheBed) {
    const PlanetField f(7u, 16000.0f, false);
    s0terrain::Frame fr;
    Vector3 col{};
    ASSERT_TRUE(RockOverTheScan(f, 4.5f, fr, col));
    const float elev = f.elevation(col, 0.0f), floorAlt = elev + 3.6f;
    const auto deltas = Dug(f, fr, col, 2.0f, floorAlt, elev + 12.0f);
    s0terrain::Table t;
    std::string why;
    ASSERT_TRUE(s0terrain::SampleGround(f, deltas.get(), RectAt(fr, elev), t, &why)) << why;
    EXPECT_NEAR(BedAt(t), floorAlt, 0.3f);
}

// A dig beside a rock leaves the rock's column as it was.
TEST(S0Terrain, AnUndugRockColumnIsUnchanged) {
    const PlanetField f(7u, 16000.0f, false);
    s0terrain::Frame fr;
    Vector3 col{};
    ASSERT_TRUE(RockOverTheScan(f, 3.0f, fr, col));
    const float elev = f.elevation(col, 0.0f);
    const s0terrain::Rect rect = RectAt(fr, elev);
    const auto deltas = Dug(f, fr, OffBy(f, fr, col, 8.0f, 0.0f), 1.0f, elev - 3.0f, elev + 1.0f);
    s0terrain::Table with, without;
    std::string why;
    ASSERT_TRUE(s0terrain::SampleGround(f, deltas.get(), rect, with, &why)) << why;
    ASSERT_TRUE(s0terrain::SampleGround(f, nullptr, rect, without, &why)) << why;
    EXPECT_EQ(with.bedUm, without.bedUm);
    for (int k = 0; k < rect.nz; ++k) EXPECT_EQ(with.rock.solid(1, 1, k), without.rock.solid(1, 1, k)) << k;
}

// (#6351) The ring beside a dig reads the rock's own top, not the scan start: at 200 dug spots per seed, no capped
// ring column is over 0.5 m off. (Before the cure: 32 over 1 m, worst 5.50 m, 8 with an open layer in the false band.)
TEST(S0Terrain, RingColumnsBesideADigReadTheTrueTop) {
    for (const uint32_t seed : { 42u, 7u, 1234u }) {
        const PlanetField f(seed, 16000.0f, false);
        const s0terrain::Frame base = s0terrain::FrameAt(Vector3{ 0.0f, 1.0f, 0.0f });
        auto rockAt = [&](Vector3 d, float elev, float h) {
            return f.densityNoCaves(Vector3Scale(d, f.radius + elev + h), f.radius + elev + h, elev, nullptr) >= ISO_LEVEL;
        };
        std::vector<std::pair<int, int>> spots;
        for (int j = 0; j < 1500 && spots.size() < 200; ++j)
            for (int i = 0; i < 1500 && spots.size() < 200; ++i) {
                const Vector3 d = OffBy(f, base, base.up, (float)i, (float)j);
                const float elev = f.elevation(d, 0.0f);
                if (elev < 8.0f || !rockAt(d, elev, 4.5f) || f.terrain3DColumn(d, elev).mask > 0.0f) continue;
                bool near = false;
                for (const auto& p : spots) if (std::abs(p.first - i) <= 8 && std::abs(p.second - j) <= 8) near = true;
                if (!near) spots.push_back({ i, j });
            }
        int capped = 0, over1 = 0, over05 = 0, openBand = 0;
        float worst = 0.0f;
        for (const auto& [i, j] : spots) {
            const Vector3 d = OffBy(f, base, base.up, (float)i, (float)j);
            s0terrain::Frame fr = s0terrain::FrameAt(OffBy(f, base, d, -0.5f, -0.5f));
            const Vector3 col = OffBy(f, fr, fr.up, 0.5f, 0.5f);
            const float elev = f.elevation(col, 0.0f);
            const auto deltas = Dug(f, fr, col, 0.4f, elev - 3.0f, elev + 1.0f);
            s0terrain::Table t;
            std::string why;
            if (!s0terrain::SampleGround(f, deltas.get(), RectAt(fr, elev), t, &why)) continue;
            for (int dj = 0; dj < 3; ++dj)
                for (int di = 0; di < 3; ++di) {
                    if (di == 1 && dj == 1) continue; // the dug column itself
                    const Vector3 rd = t.columnDir(di, dj, f.radius);
                    const float re = f.elevation(rd, 0.0f);
                    if (!rockAt(rd, re, 3.0f)) continue; // not capped: the scan found its ground
                    ++capped;
                    float trueTop = re + 3.0f;
                    auto solidAt = [&](float alt) {
                        return f.densityNoCaves(Vector3Scale(rd, f.radius + alt), f.radius + alt, re, nullptr) >= ISO_LEVEL;
                    };
                    while (trueTop < re + 48.0f && solidAt(trueTop + 0.25f)) trueTop += 0.25f;
                    const float readTop = t.floorM + (float)((double)t.naturalUm[(size_t)dj * 4 + di] * 1e-6);
                    const float diff = trueTop - readTop;
                    worst = std::max(worst, diff);
                    if (diff > 1.0f) {
                        ++over1;
                        // The false band: layers over the read bed up to the true top. Open ones would let dug
                        // water run into rock that is really there.
                        const float readBed = t.floorM + (float)((double)t.bedUm[(size_t)dj * 4 + di] * 1e-6);
                        for (int k = 0; k < t.nz; ++k)
                            if (t.floorM + (float)k > readBed && t.floorM + (float)k <= trueTop && !t.rock.solid(di, dj, k)) { ++openBand; break; }
                    }
                    if (diff > 0.5f) ++over05;
                }
        }
        printf("6351 seed %u: spots %zu, capped ring columns %d, over 1 m %d, over 0.5 m %d, worst %.2f m, open false band %d\n",
               seed, spots.size(), capped, over1, over05, (double)worst, openBand);
        EXPECT_EQ(over05, 0) << "seed " << seed << ": " << over05 << " ring columns over 0.5 m off, worst " << worst << " m";
    }
}

// A 4x4 block rescan must match a large sample at every shared column: with no 1-cell margin a block's edge
// columns miss the touched neighbours across the block edge that the large sample sees.
TEST(S0Terrain, BlockRescansMatchLargeSample) {
    for (const uint32_t seed : { 42u, 7u, 1234u }) {
        const PlanetField f(seed, 16000.0f, false);
        const s0terrain::Frame base = s0terrain::FrameAt(Vector3{ 0.0f, 1.0f, 0.0f });
        auto rockAt = [&](Vector3 d, float elev, float h) {
            return f.densityNoCaves(Vector3Scale(d, f.radius + elev + h), f.radius + elev + h, elev, nullptr) >= ISO_LEVEL;
        };
        std::vector<std::pair<int, int>> spots;
        for (int j = 0; j < 1500 && spots.size() < 100; ++j)
            for (int i = 0; i < 1500 && spots.size() < 100; ++i) {
                const Vector3 d = OffBy(f, base, base.up, (float)i, (float)j);
                const float elev = f.elevation(d, 0.0f);
                if (elev < 8.0f || !rockAt(d, elev, 4.5f) || f.terrain3DColumn(d, elev).mask > 0.0f) continue;
                bool near = false;
                for (const auto& p : spots) if (std::abs(p.first - i) <= 8 && std::abs(p.second - j) <= 8) near = true;
                if (!near) spots.push_back({ i, j });
            }
        int differing = 0;
        auto check = [&](const std::pair<int, int>& spot, int cx, int cy) {
            const Vector3 d = OffBy(f, base, base.up, (float)spot.first, (float)spot.second);
            const s0terrain::Frame fr = s0terrain::FrameAt(OffBy(f, base, d, -6.5f, -6.5f));
            const Vector3 col = OffBy(f, fr, fr.up, (float)cx + 0.5f, (float)cy + 0.5f);
            const float elev = f.elevation(col, 0.0f);
            const auto deltas = Dug(f, fr, col, 0.4f, elev - 3.0f, elev + 1.0f);
            auto makeRect = [&](int i0, int j0, int nx, int ny) {
                s0terrain::Rect rect;
                rect.frame = fr; rect.i0 = i0; rect.j0 = j0; rect.nx = nx; rect.ny = ny;
                rect.floorM = std::floor(elev) - 16.0f; rect.nz = 48;
                return rect;
            };
            s0terrain::Table large;
            std::string why;
            if (!s0terrain::SampleGround(f, deltas.get(), makeRect(-6, -6, 13, 13), large, &why)) return;
            for (const int bi0 : { -6, -2, 2, 6 })
                for (const int bj0 : { -6, -2, 2, 6 }) {
                    s0terrain::Table block;
                    if (!s0terrain::SampleGround(f, deltas.get(), makeRect(bi0, bj0, 4, 4), block, &why)) continue;
                    for (int bj = 0; bj < 4; ++bj)
                        for (int bi = 0; bi < 4; ++bi) {
                            const int ax = bi0 + bi, ay = bj0 + bj;
                            if (ax < -6 || ax >= 7 || ay < -6 || ay >= 7) continue;
                            const size_t lq = (size_t)(ay + 6) * 13 + (ax + 6), bq = (size_t)bj * 4 + bi;
                            bool diff = block.bedUm[bq] != large.bedUm[lq] || block.naturalUm[bq] != large.naturalUm[lq];
                            for (int k = 0; !diff && k < 48; ++k) diff = block.rock.solid(bi, bj, k) != large.rock.solid(ax + 6, ay + 6, k);
                            if (diff) ++differing;
                        }
                }
        };
        for (const auto& spot : spots) check(spot, 2, 2); // a 4x4 tile corner
        if (!spots.empty()) { check(spots.front(), -6, -6); check(spots.front(), 6, 2); } // window corner and window edge
        printf("block rescans seed %u: spots %zu, differing %d\n", seed, spots.size(), differing);
        EXPECT_EQ(differing, 0) << "seed " << seed << ": " << differing << " columns differ from the large sample";
    }
}

// (#6353) Where elevation() stands over the surface the mesh interpolates (a step in the ground), a dug column's bed is
// the floor of the mesh's density and the deltas, not a sill of elevation()'s ground.
TEST(S0Terrain, DugBedIsTheMeshFloor) {
    const PlanetField f(7u, 16000.0f, false);
    const s0terrain::Frame base = s0terrain::FrameAt(Vector3{ 0.0f, 1.0f, 0.0f });
    s0terrain::Frame fr;
    Vector3 col{};
    float elev = 0.0f;
    bool found = false;
    for (int j = 0; j < 1500 && !found; ++j)
        for (int i = 0; i < 1500 && !found; ++i) {
            const Vector3 d = OffBy(f, base, base.up, (float)i, (float)j);
            fr = s0terrain::FrameAt(OffBy(f, base, d, -0.5f, -0.5f));
            col = OffBy(f, fr, fr.up, 0.5f, 0.5f);
            elev = f.elevation(col, 0.0f);
            found = elev > 8.0f && f.baseDensity(Vector3Scale(col, f.radius + elev - 0.8f)) < ISO_LEVEL &&
                    f.terrain3DColumn(col, elev).mask == 0.0f;
        }
    ASSERT_TRUE(found);
    const auto deltas = Dug(f, fr, col, 2.0f, elev - 1.6f, elev + 4.0f);
    auto solid = [&](float alt) {
        const Vector3 p = Vector3Scale(col, f.radius + alt);
        return f.baseDensity(p) + deltas->sample(p) >= ISO_LEVEL;
    };
    float lo = elev - 8.0f;
    while (lo < elev + 4.0f && solid(lo + 0.05f)) lo += 0.05f;
    s0terrain::Table t;
    std::string why;
    ASSERT_TRUE(s0terrain::SampleGround(f, deltas.get(), RectAt(fr, elev), t, &why)) << why;
    EXPECT_NEAR(BedAt(t), lo, 0.1f) << "elevation " << elev;
}

TEST(S0Terrain, DugThinAirGapReadsItsFloor) {
    const PlanetField f(7u, 16000.0f, false);
    const s0terrain::Frame base = s0terrain::FrameAt(Vector3{ 0.0f, 1.0f, 0.0f });
    int tested = 0;
    for (int j = 0; j < 1500 && tested < 8; ++j)
        for (int i = 0; i < 1500 && tested < 8; ++i) {
            const Vector3 d = OffBy(f, base, base.up, (float)i, (float)j);
            s0terrain::Frame fr = s0terrain::FrameAt(OffBy(f, base, d, -0.5f, -0.5f));
            Vector3 col = OffBy(f, fr, fr.up, 0.5f, 0.5f);
            const float elev = f.elevation(col, 0.0f);
            if (elev <= 8.0f || f.terrain3DColumn(col, elev).mask != 0.0f) continue;
            auto solid = [&](float alt) { return f.baseDensity(Vector3Scale(col, f.radius + alt)) >= ISO_LEVEL; };
            bool deep = true;
            for (float h = elev - 4.0f; h <= elev - 2.6f; h += 0.25f) deep = deep && solid(h);
            if (!deep || !solid(elev - 2.0f)) continue; // solid ground below and above the slice
            const auto deltas = Dug(f, fr, col, 2.0f, elev - 2.6f, elev - 2.3f); // a 0.3 m air gap in solid ground
            s0terrain::Table t;
            std::string why;
            ASSERT_TRUE(s0terrain::SampleGround(f, deltas.get(), RectAt(fr, elev), t, &why)) << why;
            EXPECT_NEAR(BedAt(t), elev - 2.6f, 0.1f) << "spot " << i << "," << j << " elev " << elev;
            ++tested;
        }
    EXPECT_GE(tested, 8) << "found only " << tested << " thin-gap spots";
}

TEST(S0Terrain, FillThinSlabStraddlingALayerBoundaryCountsAsRoofLayer) {
    const PlanetField f(42u, 16000.0f, false);
    const Vector3 d = s0terrain::DirAt(0.0f, 0.0f, f.radius);
    const s0terrain::Frame fr = s0terrain::FrameAt(OffBy(f, s0terrain::FrameAt(d), d, -0.5f, -0.5f));
    const Vector3 col = OffBy(f, fr, fr.up, 0.5f, 0.5f);
    const float elev = f.elevation(col, 0.0f);
    const s0terrain::Rect rect = RectAt(fr, elev);
    const float base = rect.floorM + 5.0f; // an integer layer boundary, ~11 m under the generated ground
    auto carve = [&](TerrainDeltasBuilder& b, float a0, float a1) {
        TerrainEdit e{};
        e.center = Vector3Scale(col, f.radius + 0.5f * (a0 + a1));
        e.carve = true; e.box = true; e.half = { 2.0f, 2.0f, 0.5f * (a1 - a0) };
        e.ax = fr.east; e.ay = fr.north; e.az = col;
        e.radius = Vector3Length(e.half);
        b.apply(e, f);
    };
    { // A 0.6 m slab at 6.6-7.15 m over the floor: layer 6's 0.75 quarter point is in it, its centre (6.5) is carved away.
        TerrainDeltasBuilder b(TerrainDeltas{});
        carve(b, base, base + 1.55f);
        carve(b, base + 2.15f, base + 6.0f);
        const auto deltas = b.finish();
        s0terrain::Table t;
        std::string why;
        ASSERT_TRUE(s0terrain::SampleGround(f, deltas.get(), rect, t, &why)) << why;
        EXPECT_TRUE(t.rock.solid(1, 1, 6)) << "Fill missed the thin slab in layer 6";
        EXPECT_FALSE(t.rock.solid(1, 1, 7));
    }
    { // Control: carve the slab away too; layer 6 has no solid quarter point.
        TerrainDeltasBuilder b(TerrainDeltas{});
        carve(b, base + 1.5f, base + 6.0f);
        const auto deltas = b.finish();
        s0terrain::Table t;
        std::string why;
        ASSERT_TRUE(s0terrain::SampleGround(f, deltas.get(), rect, t, &why)) << why;
        EXPECT_FALSE(t.rock.solid(1, 1, 6));
    }
}

TEST(S0Terrain, RoofScanOfABedBelowTheFloor) {
    s0terrain::Table t;
    t.nx = t.ny = 1;
    t.nz = 8;
    t.rock = swe::Terrain3(1, 1, 8);
    t.rock.set(0, 0, 3, true);
    t.bedUm = { -10000000 };
    EXPECT_EQ(s0terrain::FirstRoofK(t.bedUm[0]), 1);
    const std::vector<swe::SolidSpan> s = s0terrain::ColumnSpans(t, 0, 0);
    ASSERT_EQ(s.size(), 2u);
    EXPECT_EQ(s[0].z1Um, -10000000);
    EXPECT_EQ(s[1].z0Um, 3000000);
    EXPECT_EQ(s[1].z1Um, 4000000);
}

TEST(S0Terrain, RoofCloseOverTheGroundKeepsTheOpening) {
    const int64_t um = 2800000; // snaps to a bed of 2.75 m: the roof layer at 3 starts under a quarter cell over um
    const std::vector<swe::SolidSpan> solid{ { 0, um }, s0terrain::RoofSpan(3, um) };
    const swe::RockRuns r = swe::RunsOf(solid, 32, 1000000);
    EXPECT_EQ(r.runs, (std::vector<int32_t>{ 0, 2, 3, 4 }));
    EXPECT_EQ(r.share, 750000);
    std::vector<swe::SolidSpan> drawn = solid;
    EXPECT_EQ(swe::GroundTopUm(drawn, 32, 1000000), um);
}

TEST(S0Terrain, JoinRefusedWhenTheSwitchesDiffer) {
    const std::string off = "ocean 0\nmountains 1\n", on = off + s0terrain::kJoinLine;
    EXPECT_TRUE(s0terrain::JoinRefusal(off, false).empty());
    EXPECT_TRUE(s0terrain::JoinRefusal(on, true).empty());
    EXPECT_FALSE(s0terrain::JoinRefusal(on, false).empty());
    EXPECT_FALSE(s0terrain::JoinRefusal(off, true).empty());
    EXPECT_TRUE(s0terrain::JoinRefusal(s0terrain::kJoinLine, true).empty());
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

TEST(S0Terrain, UneditedBankBedMatchesTheMeshGround) {
    const PlanetField f(1234u, 16000.0f, false);
    const RiverNetwork* net = f.rivers();
    ASSERT_NE(net, nullptr);
    std::vector<Vector3> dirs;
    std::vector<float> levels;
    net->longestPath(5.0f, dirs, levels);
    ASSERT_GT((int)dirs.size(), 6);
    auto meshGround = [&](Vector3 d, float elev) {
        auto ground = [&](float alt) { return f.densityOnMesh(Vector3Scale(d, f.radius + alt), f.radius + alt, false) >= ISO_LEVEL; };
        const bool band = f.terrain3DColumn(d, elev).mask > 0.0f;
        const float step = band ? 1.5f : 0.5f;
        float hi = elev + (band ? 48.0f : 3.0f), lo = hi;
        while (lo > elev - 32.0f && !ground(lo)) { hi = lo; lo -= step; }
        for (int k = 0; k < 8; ++k) { const float m = 0.5f * (lo + hi); (ground(m) ? lo : hi) = m; }
        return lo;
    };
    const RiverNetwork::NaturalScope natural;
    int counted = 0, bad = 0;
    for (const int at : { (int)dirs.size() / 6, (int)dirs.size() / 2, (int)(5 * dirs.size() / 6) }) {
        s0terrain::Table t;
        std::string why;
        ASSERT_TRUE(s0terrain::SampleGround(f, nullptr, s0terrain::Centred(dirs[at], 96, 96), t, &why)) << why;
        for (int j = 0; j < t.ny; ++j)
            for (int i = 0; i < t.nx; ++i) {
                const Vector3 d = t.columnDir(i, j, f.radius);
                const RiverNetwork::Hit hit = net->nearest(d, 60.0f);
                if (!hit.found || hit.dist <= hit.halfWidth || hit.dist > hit.halfWidth + 10.0f) continue;
                ++counted;
                const float bed = t.floorM + (float)((double)t.bedUm[(size_t)j * t.nx + i] * 1e-6);
                if (std::abs(bed - meshGround(d, f.elevation(d, 0.0f))) > 0.5f) ++bad;
            }
    }
    printf("7013: bank columns %d, over 0.5 m from the mesh ground %d\n", counted, bad);
    EXPECT_GE(counted, 200);
    EXPECT_LE(bad * 100, counted); // at most 1 percent
}

TEST(S0Terrain, UneditedBedVsMeshGroundByClass) {
    // Measuring only (#6970, throwaway): per unedited column, the S0 bed minus the mesh ground, by column class.
    struct Agg {
        int n = 0, over025 = 0, over05 = 0, over1 = 0, above = 0, below = 0;
        double maxAbs = 0.0, maxDiff = 0.0, maxLat = 0.0, maxLon = 0.0;
    };
    struct Split { int surf = 0, rubble = 0, acClose = 0, allAcOver05 = 0, noCross = 0; double maxBc = 0.0, maxBcLat = 0.0, maxBcLon = 0.0; };
    const char* kNames[4] = { "lake", "river bed", "river bank", "other" };
    auto printAgg = [&](unsigned seed, const Agg& a, int cls) {
        printf("seed %u %s n=%d over0.25=%d (%.1f%%) over0.5=%d (%.1f%%) over1=%d (%.1f%%) above=%d below=%d max=%.3f at lat %.4f lon %.4f\n",
               seed, kNames[cls], a.n, a.over025, a.n ? 100.0 * a.over025 / a.n : 0.0,
               a.over05, a.n ? 100.0 * a.over05 / a.n : 0.0,
               a.over1, a.n ? 100.0 * a.over1 / a.n : 0.0, a.above, a.below, a.maxDiff, a.maxLat, a.maxLon);
    };
    int totalCount = 0;
    auto measureRect = [&](const PlanetField& f, unsigned seed, Vector3 anchor, Agg agg[4], Split split[4]) -> int {
        (void)seed;
        const s0terrain::Rect rect = s0terrain::Centred(anchor, 96, 96); // nz=0: floor and nz from the ground
        s0terrain::Table t;
        std::string why;
        if (!s0terrain::SampleGround(f, nullptr, rect, t, &why)) { ADD_FAILURE() << why; return 0; }
        const RiverNetwork* net = f.rivers();
        int excluded = 0;
        for (int j = 0; j < t.ny; ++j)
            for (int i = 0; i < t.nx; ++i) {
                const size_t q = (size_t)j * t.nx + i;
                const Vector3 d = t.columnDir(i, j, f.radius);
                const double bed = t.floorM + (double)t.bedUm[q] * 1e-6; // the snapped bed S0 uses
                const float elev = f.elevation(d, 0.0f);
                bool cave = false;
                for (float a = (float)bed - 1.0f; a > (float)bed - 32.0f; a -= 2.0f)
                    if (f.densityInColumn(Vector3Scale(d, f.radius + a), f.radius + a, elev, 0.0f, nullptr) < ISO_LEVEL) { cave = true; break; }
                if (cave) { ++excluded; continue; }
                const bool band = f.terrain3DColumn(d, elev).mask > 0.0f;
                auto findGround = [&](bool caves, float& loOut) {
                    auto ground = [&](float alt) { return f.densityOnMesh(Vector3Scale(d, f.radius + alt), f.radius + alt, caves) >= ISO_LEVEL; };
                    float hi = elev + (band ? 48.0f : 3.0f), lo = hi;
                    const float step = band ? 1.5f : 0.5f;
                    while (lo > elev - 32.0f && !ground(lo)) { hi = lo; lo -= step; }
                    for (int k = 0; k < 8; ++k) { const float m = 0.5f * (lo + hi); (ground(m) ? lo : hi) = m; }
                    loOut = lo; return ground(lo);
                };
                float loB = 0.0f; (void)findGround(false, loB);
                float loC = 0.0f; const bool cFound = findGround(true, loC);
                const double diff = bed - (double)loB; // S0 bed minus mesh ground
                int cls = 3;
                {
                    const RiverNetwork::NaturalScope natural;
                    float level = 0.0f, outside = 0.0f;
                    int id = -1;
                    if (net && net->lakeAt(d, level, outside, id) && outside < RiverNetwork::kLakeMargin) cls = 0;
                    else if (net) {
                        const RiverNetwork::Hit hit = net->nearest(d, 60.0f);
                        if (hit.found && hit.dist <= hit.halfWidth) cls = 1;
                        else if (hit.found && hit.halfWidth < hit.dist && hit.dist <= hit.halfWidth + 10.0f) cls = 2;
                    }
                }
                Agg& a = agg[cls];
                ++a.n; ++totalCount;
                if (std::fabs(diff) > 0.25) ++a.over025;
                if (std::fabs(diff) > 0.5) ++a.over05;
                if (std::fabs(diff) > 1.0) ++a.over1;
                if (diff > 0.0) ++a.above;
                if (diff < 0.0) ++a.below;
                if (std::fabs(diff) > a.maxAbs) {
                    a.maxAbs = std::fabs(diff); a.maxDiff = diff;
                    a.maxLat = std::asin(d.y) * RAD2DEG;
                    a.maxLon = std::atan2(d.z, d.x) * RAD2DEG;
                }
                Split& s = split[cls];
                if (!cFound) { ++s.noCross; }
                else {
                    if (std::fabs(bed - (double)loC) > 0.5) ++s.allAcOver05;
                    if (std::fabs((double)loB - (double)loC) > s.maxBc) {
                        s.maxBc = std::fabs((double)loB - (double)loC);
                        s.maxBcLat = std::asin(d.y) * RAD2DEG;
                        s.maxBcLon = std::atan2(d.z, d.x) * RAD2DEG;
                    }
                    if (std::fabs(diff) > 0.5) {
                        if (std::fabs((double)loB - (double)loC) <= 0.5) ++s.surf;
                        else if (std::fabs(bed - (double)loC) <= 0.5) ++s.acClose;
                        else ++s.rubble;
                    }
                }
            }
        return excluded;
    };
    struct SeedResult { unsigned seed; Agg agg[4]; Split split[4]; int excluded = 0; };
    std::vector<SeedResult> results;
    for (unsigned seed : { 42u, 7u, 1234u }) {
        const PlanetField f(seed, 16000.0f, false);
        const RiverNetwork* net = f.rivers();
        ASSERT_TRUE(net);
        std::vector<Vector3> dirs; std::vector<float> levels;
        net->longestPath(5.0f, dirs, levels);
        ASSERT_GE(dirs.size(), 3u);
        SeedResult r; r.seed = seed;
        r.excluded += measureRect(f, seed, dirs[dirs.size() / 6], r.agg, r.split);
        r.excluded += measureRect(f, seed, dirs[dirs.size() / 2], r.agg, r.split);
        r.excluded += measureRect(f, seed, dirs[5 * dirs.size() / 6], r.agg, r.split);
        bool found = false; Vector3 lakeDir{}; int bestCells = -1;
        for (int id = 0; id < net->lakeCount(); ++id) {
            const RiverNetwork::LakeInfo& info = net->lakeInfo(id);
            if (info.cells > bestCells) { bestCells = info.cells; lakeDir = info.dir; found = true; }
        }
        ASSERT_TRUE(found);
        r.excluded += measureRect(f, seed, lakeDir, r.agg, r.split);
        results.push_back(r);
    }
    { // Seed 9u: the single named spot, 96x96.
        const PlanetField f(9u, 16000.0f, false);
        const double lat = -74.6565, lon = -37.3872;
        const double la = lat * DEG2RAD, lo = lon * DEG2RAD;
        const Vector3 d{ (float)(std::cos(la) * std::cos(lo)), (float)std::sin(la), (float)(std::cos(la) * std::sin(lo)) };
        SeedResult r; r.seed = 9u;
        r.excluded += measureRect(f, 9u, d, r.agg, r.split);
        results.push_back(r);
    }
    for (const SeedResult& r : results)
        for (int cls = 0; cls < 4; ++cls) printAgg(r.seed, r.agg[cls], cls);
    for (const SeedResult& r : results)
        printf("seed %u excluded cave/void: %d\n", r.seed, r.excluded);
    for (const SeedResult& r : results) {
        if (r.seed == 42u || r.seed == 7u || r.seed == 1234u) {
            EXPECT_GE(r.agg[1].n, 200);
            EXPECT_GE(r.agg[2].n, 200);
        }
    }
    EXPECT_GE(totalCount, 1);
    for (const SeedResult& r : results)
        for (int cls = 0; cls < 4; ++cls) {
            const Split& s = r.split[cls];
            printf("split seed %u %s surf=%d rubble=%d acClose=%d noCross=%d allAcOver05=%d maxBc=%.3f at lat %.4f lon %.4f\n",
                   r.seed, kNames[cls], s.surf, s.rubble, s.acClose, s.noCross, s.allAcOver05, s.maxBc, s.maxBcLat, s.maxBcLon);
        }
    { // Seed-9 probe: unbaked (resample) vs baked (game-way, bakeErosion first).
        const double lat = -74.6565, lon = -37.3872;
        const double la = lat * DEG2RAD, lo = lon * DEG2RAD;
        const Vector3 d{ (float)(std::cos(la) * std::cos(lo)), (float)std::sin(la), (float)(std::cos(la) * std::sin(lo)) };
        auto probe = [&](const PlanetField& f, bool baked) {
            const RiverNetwork* net = f.rivers();
            printf("split seed9 %s radius=%.1f net=%s\n", baked ? "baked" : "unbaked", f.radius, net ? "yes" : "no");
            const s0terrain::Rect rect = s0terrain::Centred(d, 96, 96);
            s0terrain::Table t2;
            std::string why2;
            ASSERT_TRUE(s0terrain::SampleGround(f, nullptr, rect, t2, &why2)) << why2;
            const Vector3 pts[5] = { d, t2.columnDir(0, 0, f.radius), t2.columnDir(47, 47, f.radius), t2.columnDir(48, 48, f.radius), t2.columnDir(95, 95, f.radius) };
            for (const Vector3& p : pts) {
                float level = 0.0f, outside = 0.0f; int id = -1;
                int lakeAt = 0, found = 0; float dist = 1e30f, halfWidth = 0.0f;
                if (net) {
                    const RiverNetwork::Hit hit = net->nearest(p, 60.0f);
                    found = hit.found ? 1 : 0; dist = hit.dist; halfWidth = hit.halfWidth;
                    lakeAt = net->lakeAt(p, level, outside, id) ? 1 : 0;
                }
                printf("split seed9 %s point [found=%d dist=%.2f halfWidth=%.2f lakeAt=%d outside=%.2f]\n",
                       baked ? "baked" : "unbaked", found, dist, halfWidth, lakeAt, outside);
            }
        };
        { const PlanetField f(9u, 16000.0f, false); probe(f, false); }
        { PlanetField f2(9u, 16000.0f, false); f2.bakeErosion(""); probe(f2, true); }
    }
}

TEST(S0Terrain, DiagRubbleOverTheTop7013) {
    // Throwaway (#7013 review): unedited points over the S0 bed that are solid with caves=true and air with caves=false.
    for (const uint32_t seed : { 42u, 7u, 1234u }) {
        const PlanetField f(seed, 16000.0f, false);
        const RiverNetwork* net = f.rivers();
        ASSERT_TRUE(net);
        std::vector<Vector3> dirs; std::vector<float> levels;
        net->longestPath(5.0f, dirs, levels);
        int cols = 0, hit = 0; float tallest = 0.0f; double lat = 0.0, lon = 0.0;
        for (int n = 0; n < 24; ++n) {
            s0terrain::Table t;
            std::string why;
            ASSERT_TRUE(s0terrain::SampleGround(f, nullptr, s0terrain::Centred(dirs[(size_t)(2 * n + 1) * dirs.size() / 48], 96, 96), t, &why)) << why;
            const RiverNetwork::NaturalScope natural;
            for (int j = 0; j < t.ny; ++j)
                for (int i = 0; i < t.nx; ++i) {
                    const Vector3 d = t.columnDir(i, j, f.radius);
                    const float bed = t.floorM + (float)((double)t.bedUm[(size_t)j * t.nx + i] * 1e-6);
                    ++cols;
                    float high = 0.0f;
                    for (float a = bed + 0.75f; a < bed + 16.0f; a += 0.5f) {
                        const Vector3 p = Vector3Scale(d, f.radius + a);
                        if (f.densityOnMesh(p, f.radius + a, false) < ISO_LEVEL && f.densityOnMesh(p, f.radius + a, true) >= ISO_LEVEL) high = a - bed;
                    }
                    if (high <= 0.0f) continue;
                    ++hit;
                    if (high > tallest) { tallest = high; lat = std::asin(d.y) * RAD2DEG; lon = std::atan2(d.z, d.x) * RAD2DEG; }
                }
        }
        printf("rubble seed %u: columns %d, with caves-only solid over the bed %d, highest %.2f m at lat %.4f lon %.4f\n", seed, cols, hit, tallest, lat, lon);
    }
}

TEST(S0Terrain, DiagRubbleInTheTable7013) {
    // Throwaway (#7013 review): layers over the bed whose centre only the caves-on density (rubble) fills.
    const PlanetField f(1234u, 16000.0f, false);
    const RiverNetwork* net = f.rivers();
    ASSERT_TRUE(net);
    std::vector<Vector3> dirs; std::vector<float> levels;
    net->longestPath(5.0f, dirs, levels);
    int layers = 0, open = 0;
    for (int n = 0; n < 24; ++n) {
        s0terrain::Table t;
        std::string why;
        ASSERT_TRUE(s0terrain::SampleGround(f, nullptr, s0terrain::Centred(dirs[(size_t)(2 * n + 1) * dirs.size() / 48], 96, 96), t, &why)) << why;
        const RiverNetwork::NaturalScope natural;
        for (int j = 0; j < t.ny; ++j)
            for (int i = 0; i < t.nx; ++i) {
                const Vector3 d = t.columnDir(i, j, f.radius);
                const float bed = t.floorM + (float)((double)t.bedUm[(size_t)j * t.nx + i] * 1e-6);
                for (int k = (int)std::floor(bed - t.floorM) + 1; k < t.nz && t.floorM + k < bed + 16.0f; ++k) {
                    const float a = t.floorM + (float)k + 0.5f;
                    const Vector3 p = Vector3Scale(d, f.radius + a);
                    if (f.densityOnMesh(p, f.radius + a, false) >= ISO_LEVEL || f.densityOnMesh(p, f.radius + a, true) < ISO_LEVEL) continue;
                    ++layers;
                    if (!t.rock.solid(i, j, k)) ++open;
                }
            }
    }
    printf("rubble table seed 1234: layers solid on the mesh by rubble only %d, open in S0's rock %d\n", layers, open);
}
#endif
