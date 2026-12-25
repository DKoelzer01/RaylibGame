#include "s0spot.h"
#include "s0parts.h"
#include "jobsystem.h"
#include "net.h"
#include "rivers.h"
#include "s0terrain.h"
#include "scene.h"
#include "voxel.h"
#include "world.h"

#include <raymath.h>
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <deque>
#include <string>
#include <utility>
#include <vector>

namespace s0spot {
namespace {

constexpr float kG = 9.81f;
constexpr float kDropStepM = 1.0f;  // water this far under the lip's bed is a drop, not a slope
constexpr float kDropQ = 0.05f;     // m^2/s
constexpr float kTrickleOnQ = 0.002f;  // m^2/s: a trickle is listed from here
constexpr float kTrickleOffQ = 0.001f; // and stays listed down to here
constexpr int kLogTicks = 400;      // 10 s

std::unique_ptr<Spot> gSpot;
uint64_t gBody = 0;
bool gTried = false; // one build per world

// A build on its way. The job and gPend share it; a dropped one is let go of and the job's result dies with it.
struct Pending {
    std::unique_ptr<Spot> spot;
    std::string why;
    uint64_t body = 0;
    std::atomic<bool> done{ false };
};
std::shared_ptr<Pending> gPend;

// (#5863) terrain edits on their way to the water
constexpr float kEditMarginM = 2.0f;  // a stroke changes the density up to a lattice step past its radius
std::vector<Vector4> gStrokes;        // centre, radius: noted, not yet turned into columns
std::deque<std::pair<int64_t, std::shared_ptr<ScanBatch>>> gBatches; // (tick to send at, batch), oldest first
std::vector<int> gShut;               // to send again at tick gShutAt
int64_t gShutAt = 0;
std::vector<uint8_t> gTries;          // per column: sends that left an opening shut since its last stroke
SendStats gSend;

void DropColumns() { gBatches.clear(); gShut.clear(); gTries.clear(); }
s0parts::Tracker gParts; // (#5863) placed blocks and parts on their way to the water; empty without a spot

double MsSince(std::chrono::steady_clock::time_point t) {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t).count();
}

// One column of a 3D box: its supported water (the snapshot's Column) and, with cells, its cells and falling stretches.
void BoxColumn(const swe::Cells& c, int ci, int cj, int i, int j, float cellM, s0snap::Column& col,
               s0snap::Cell* cells, int stride, std::vector<s0snap::Air>& air) {
    float depth = 0, mx = 0, my = 0, surf = NAN;
    bool open = false; // the stretch of falling water being built is the last of air
    // the columns alone need no layer over the water (topK: no cell of the row at or over it holds any)
    const int top = cells ? c.nz() : std::min(c.nz(), c.topK(cj));
    for (int k = 0; k < top; ++k) {
        s0snap::Cell none;
        s0snap::Cell& e = cells ? cells[(size_t)k * stride] : none;
        e = s0snap::Cell{}; // the buffer holds an earlier tick's
        if (c.solid(ci, cj, k)) { e.flags = s0snap::kCellSolid; open = false; continue; }
        e.shareM = c.shareUm(ci, cj, k) * 1e-6f;
        e.fillM = std::max(0, std::min(c.fillUm(ci, cj, k), c.openUm(ci, cj, k))) * 1e-6f;
        const bool sup = c.supported(ci, cj, k);
        if (sup) e.flags = s0snap::kCellSupported;
        if (e.fillM <= 0) { open = false; continue; }
        e.velX = (float)(c.velE9(ci, cj, k, 0) * 1e-9);
        e.velY = (float)(c.velE9(ci, cj, k, 1) * 1e-9);
        e.velZ = (float)(c.velE9(ci, cj, k, 2) * 1e-9);
        const float floor = c.cellFloorUm(ci, cj, k) * 1e-6f;
        if (sup) {
            open = false;
            depth += e.fillM;
            mx += e.fillM * e.velX;
            my += e.fillM * e.velY;
            surf = floor + e.fillM;
        } else if (!cells) {
            continue;
        } else if (open) {
            air.back().topM = floor + e.fillM;
            air.back().waterM += e.fillM;
        } else {
            air.push_back({ (uint16_t)i, (uint16_t)j, floor + e.fillM, (float)k * cellM, e.fillM, std::max(0.0f, -e.velZ) });
            open = true;
        }
    }
    col.depthM = depth;
    col.surfM = surf;
    col.velX = depth > 0 ? mx / depth : 0.0f;
    col.velY = depth > 0 ? my / depth : 0.0f;
}

} // namespace

// The faces with water going over a step. 2D faces take the solver's discharge; a face of a 3D box takes the lip
// column's velocity times its depth. The foot values are computed from the heights in both (kDropFootEstimated).
// (#6033) Under kDropQ a lip goes to s.trickle, on the band's thresholds.
void ListDrops(const swe::Grid* g, s0snap::Snapshot& s, TrickleBand* band, int originX, int originY) {
    static const int di[4] = { -1, 1, 0, 0 }, dj[4] = { 0, 0, -1, 1 }; // s0snap::Face
    std::vector<uint8_t> was;
    if (band) {
        was.swap(band->on);
        band->on.assign((size_t)s.nx * s.ny, 0);
    }
    for (int j = 0; j < s.ny; ++j)
        for (int i = 0; i < s.nx; ++i) {
            const s0snap::Column& a = s.at(i, j);
            if (!(a.depthM > 0)) continue;
            for (int f = 0; f < 4; ++f) {
                const int li = i + di[f], lj = j + dj[f];
                if (li < 0 || lj < 0 || li >= s.nx || lj >= s.ny) continue;
                const s0snap::Column& b = s.at(li, lj);
                const float land = b.depthM > 0 ? b.surfM : b.bedM;
                float sill = a.bedM, width = s.cellM, offset = 0; // (#6092) at parts: their top, or the gap between them
                int64_t sillUm = 0;
                uint16_t open = 0xffff;
                if (!s.cut.empty() && a.box < 0 && b.box < 0 &&
                    g->openFace(f < s0snap::kSouth ? 0 : 1, std::max(i, li), std::max(j, lj), g->surfaceUm(i, j), sillUm, open)) {
                    sill = std::max(sill, (float)sillUm * 1e-6f);
                    int n = 0, sum = 0;
                    for (int k = 0; k < 16; ++k)
                        if (open >> k & 1) { ++n; sum += 2 * k - 15; }
                    width = s.cellM * (float)n / 16;
                    offset = s.cellM * (float)sum / (float)(32 * n);
                }
                const float lipDepth = a.surfM - sill;
                if (sill - land <= kDropStepM || !(lipDepth > 0)) continue;
                const float out = (f == s0snap::kEast || f == s0snap::kNorth) ? 1.0f : -1.0f;
                const bool alongX = f < s0snap::kSouth;
                float q;
                if (a.box < 0 && b.box < 0) {
                    const int64_t e9 = alongX ? g->qxE9(std::max(i, li), j) : g->qyE9(i, std::max(j, lj));
                    q = out * (float)(e9 * 1e-9) * s.cellM / width; // the solver's is per metre of the whole face
                } else q = out * (alongX ? a.velX : a.velY) * a.depthM;
                const bool trickle = q < kDropQ;
                if (trickle) {
                    // the bits of this column a call ago, found by its place on the planet (the window moves)
                    bool wasOn = false;
                    if (band) {
                        const int wi = i + originX - band->originX, wj = j + originY - band->originY;
                        if (wi >= 0 && wj >= 0 && wi < band->nx && wj < band->ny)
                            wasOn = (was[(size_t)wj * band->nx + wi] >> f) & 1;
                    }
                    if (!(q >= (wasOn ? kTrickleOffQ : kTrickleOnQ))) continue;
                }
                if (band) band->on[(size_t)j * s.nx + i] |= (uint8_t)(1 << f);
                s0snap::Drop d;
                d.i = (uint16_t)i; d.j = (uint16_t)j; d.li = (uint16_t)li; d.lj = (uint16_t)lj;
                d.face = (uint8_t)f;
                d.flags = s0snap::kDropFootEstimated | (a.box >= 0 || b.box >= 0 ? s0snap::kDropFrom3D : 0) |
                          (b.depthM > 0 ? s0snap::kDropOnWater : 0);
                d.lipBedM = sill;
                d.lipDepthM = sill > a.bedM ? lipDepth : a.depthM;
                d.widthM = width;
                d.offsetM = offset;
                d.q = q;
                d.lipSpeed = q / d.lipDepthM;
                d.landM = land;
                d.footSpeed = std::sqrt(d.lipSpeed * d.lipSpeed + 2 * kG * (a.surfM - land));
                (trickle ? s.trickle : s.drop).push_back(d);
            }
        }
    if (band) { band->nx = s.nx; band->ny = s.ny; band->originX = originX; band->originY = originY; }
}


Spot::Spot(Inputs inputs, JobSystem* js) : in(std::move(inputs)) {
    swe::Config c2;
    c2.nx = in.rock.nx;
    c2.ny = in.rock.ny;
    c2.tileSize = 16;
    for (int s = 0; s < 4; ++s) { c2.edge[s] = in.edge[s]; c2.edgeSlopeE6[s] = in.edgeSlopeE6[s]; }
    // (#5334) the solver's beds are the true ones, set on the rock before the Hybrid takes its copy
    for (int j = 0; j < c2.ny; ++j)
        for (int i = 0; i < c2.nx; ++i) in.rock.setBedUm(i, j, in.bedUm[(size_t)j * c2.nx + i]);
    auto t0 = std::chrono::steady_clock::now();
    auto lap = [&t0] { const double d = MsSince(t0); t0 = std::chrono::steady_clock::now(); return d; };
    h = std::make_unique<swe::Hybrid>(c2, swe::Config3{}, in.rock, in.tier);
    ground = h->terrain();
    h->setJobs(js);
    ms.hybrid = lap();
    for (int j = 0; j < c2.ny; ++j)
        for (int i = 0; i < c2.nx; ++i) {
            const size_t q = (size_t)j * c2.nx + i;
            // the bed kept can be up to 12.5 cm off the one given (SnapBedUm): keep the lake's LEVEL, so it starts at rest
            if (in.lakeUm[q] > 0)
                h->setDepthUm(i, j, (int32_t)std::max<int64_t>(0, in.bedUm[q] + in.lakeUm[q] - h->bedUm(i, j)));
            if (in.sourceMm3s[q] != 0) h->setSourceMm3s(i, j, in.sourceMm3s[q]);
        }
    ms.fill = lap();
    h->evaluate();
    ms.evaluate = lap();
    Publish();
    prev = snap;
    ms.publish = lap();
}

void FillSnapshot(const swe::Hybrid& w, int nz, s0snap::Snapshot& s, bool detail, TrickleBand* band, int originX,
                  int originY) {
    const swe::Grid& g = w.g;
    s.tick = w.tickNo();
    s.nx = g.nx();
    s.ny = g.ny();
    s.nz = nz;
    s.cellM = g.config().cellMm * 1e-3f;
    s.col.resize((size_t)s.nx * s.ny);
    for (s0snap::Column& col : s.col) col = s0snap::Column{};
    s.cut.clear();
    s.air.clear();
    s.drop.clear();
    s.trickle.clear();
    s.box.resize((size_t)w.boxCount());
    for (int b = 0; b < w.boxCount(); ++b) {
        const swe::Cells& c = *w.cells(b);
        s0snap::Box3& box = s.box[(size_t)b];
        box.x0 = w.boxX(b); box.y0 = w.boxY(b);
        box.nx = c.nx(); box.ny = c.ny(); box.nz = c.nz();
        if (detail) box.cells.resize((size_t)box.nx * box.ny * box.nz); // every cell is written below
        else box.cells.clear();
        for (int j = box.y0; j < box.y0 + box.ny; ++j)
            for (int i = box.x0; i < box.x0 + box.nx; ++i) s.col[(size_t)j * s.nx + i].box = (int16_t)b;
    }
    for (int j = 0; j < s.ny; ++j)
        for (int i = 0; i < s.nx; ++i) {
            s0snap::Column& col = s.col[(size_t)j * s.nx + i];
            col.bedM = w.bedUm(i, j) * 1e-6f;
            if (const int lid = w.terrain().lidK(i, j); lid < w.terrain().nz) col.lidM = (float)lid * s.cellM; // (#2089)
            const int b = col.box;
            if (b < 0) {
                col.depthM = g.depthUm(i, j) * 1e-6f;
                if (col.depthM > 0) {
                    if (const int64_t deep = g.surfaceUm(i, j) - g.bedUm(i, j); deep != g.depthUm(i, j)) col.depthM = deep * 1e-6f; // (#6092) not its volume
                    col.surfM = col.bedM + col.depthM;
                    col.velX = g.velXMmS(i, j) * 1e-3f;
                    col.velY = g.velYMmS(i, j) * 1e-3f;
                }
                if (g.isCut(i, j)) {
                    const swe::Cut cut = g.cut(i, j);
                    s.cut.push_back({ (uint16_t)i, (uint16_t)j, cut.topUm * 1e-6f, cut.mask });
                }
                continue;
            }
            s0snap::Box3& box = s.box[(size_t)b];
            const int ci = i - box.x0, cj = j - box.y0;
            BoxColumn(*w.cells(b), ci, cj, i, j, s.cellM, col,
                      detail ? &box.cells[(size_t)cj * box.nx + ci] : nullptr, box.nx * box.ny, s.air);
        }
    if (detail) ListDrops(&g, s, band, originX, originY);
    else if (band) *band = TrickleBand{};
}

void Spot::Publish() {
    std::swap(prev, snap);
    FillSnapshot(*h, in.rock.nz, snap, true, &band);
}

void Spot::Tick() {
    h->tick();
    Publish();
}

int Spot::Advance(double simS, const std::function<void()>& beforeTick) {
    const double tickS = 0.025; // s0snap::kTickS, exact in double
    owedS += simS;
    int n = 0;
    for (; owedS >= tickS - 1e-9 && n < kMaxTicksPerFrame; ++n, owedS -= tickS) {
        if (beforeTick) beforeTick();
        Tick();
    }
    if (owedS >= tickS - 1e-9) owedS = 0; // over the cap: the backlog is dropped
    return n;
}

bool Spot::Place(Vector3 local, float& x, float& y, float& z) const {
    const float along = Vector3DotProduct(local, in.up);
    if (along <= 0) return false;
    x = Vector3DotProduct(local, in.east) / along * in.radius / snap.cellM + 0.5f * (float)snap.nx;
    y = Vector3DotProduct(local, in.north) / along * in.radius / snap.cellM + 0.5f * (float)snap.ny;
    if (!(x >= 0 && y >= 0 && x < (float)snap.nx && y < (float)snap.ny)) return false;
    z = Vector3Length(local) - in.floorRadius;
    return z >= 0;
}

void ReachColumns(const swe::Hybrid& w, float x, float y, float z, float reachM, float cellM, std::vector<Reachable>& out) {
    out.clear();
    if (!(reachM > 0)) return;
    const int nx = w.g.nx(), ny = w.g.ny();
    const float r = std::min(reachM / cellM, (float)(nx + ny)); // columns
    const int64_t lowUm = std::llround(((double)z - reachM) * 1e6), highUm = std::llround(((double)z + reachM) * 1e6);
    for (int j = std::max(0, (int)(y - r - 1)); j <= std::min(ny - 1, (int)(y + r + 1)); ++j)
        for (int i = std::max(0, (int)(x - r - 1)); i <= std::min(nx - 1, (int)(x + r + 1)); ++i) {
            const float dx = (float)i + 0.5f - x, dy = (float)j + 0.5f - y, d2 = dx * dx + dy * dy;
            if (d2 > r * r || w.bedUm(i, j) >= highUm) continue;
            const int64_t um = w.columnWaterAboveUm(i, j, lowUm);
            if (um > 0) out.push_back({ d2, j, i, um });
        }
    std::sort(out.begin(), out.end(), [](const Reachable& a, const Reachable& b) {
        return a.d2 != b.d2 ? a.d2 < b.d2 : a.j != b.j ? a.j < b.j : a.i < b.i;
    });
}

bool Spot::Reach(Vector3 local, float reachM, std::vector<Reachable>& out) const {
    out.clear();
    float x, y, z;
    if (!Place(local, x, y, z)) return false;
    ReachColumns(*h, x, y, z, reachM, snap.cellM, out);
    return true;
}

int64_t Spot::Take(Vector3 local, float reachM, int64_t wantUm) {
    std::vector<Reachable> cols;
    if (!Reach(local, reachM, cols)) return kNotS0;
    int64_t got = 0;
    for (const Reachable& c : cols) got += h->takeUm(c.i, c.j, std::min(wantUm - got, c.um)); // 0 or less asked: nothing
    return got;
}

int64_t Spot::Takeable(Vector3 local, float reachM) const {
    std::vector<Reachable> cols;
    if (!Reach(local, reachM, cols)) return kNotS0;
    int64_t um = 0;
    for (const Reachable& c : cols) um += c.um;
    return um;
}

int64_t Spot::Pour(Vector3 local, int64_t um) {
    float x, y, z;
    return Place(local, x, y, z) ? h->pourUm((int)x, (int)y, um) : kNotS0;
}

swe::ColumnsDone Spot::SetColumns(swe::RockOf what, const std::vector<swe::ColumnRock>& cols) {
    std::vector<swe::ColumnRock> all;
    for (const swe::ColumnRock& c : cols) {
        if (c.i < 0 || c.j < 0 || c.i >= ground.nx || c.j >= ground.ny) continue;
        edits.set(what, c);
        // the drawn ground follows the terrain (not the parts), at its true height as at build
        if (what == swe::RockOf::Ground && !in.groundUm.empty()) {
            std::vector<swe::SolidSpan> solid = c.solid;
            in.groundUm[(size_t)c.j * ground.nx + c.i] = swe::GroundTopUm(solid, ground.nz, ground.cellUm);
        }
        all.push_back(edits.column(c.i, c.j, ground.spans(c.i, c.j)));
    }
    return h->setColumns(all);
}

bool Spot::PointAt(Vector3 local, int64_t& xUm, int64_t& yUm, int64_t& zUm) const {
    const float along = Vector3DotProduct(local, in.up);
    if (along <= 0) return false;
    xUm = std::llround((double)(Vector3DotProduct(local, in.east) / along * in.radius / snap.cellM + 0.5f * (float)snap.nx) * 1e6);
    yUm = std::llround((double)(Vector3DotProduct(local, in.north) / along * in.radius / snap.cellM + 0.5f * (float)snap.ny) * 1e6);
    zUm = std::llround((double)(Vector3Length(local) - in.floorRadius) * 1e6);
    return zUm >= 0;
}

bool Spot::ColumnAt(Vector3 local, int& i, int& j, int64_t& zUm) const {
    float x, y, z;
    if (!Place(local, x, y, z)) return false;
    i = (int)x;
    j = (int)y;
    zUm = std::llround((double)z * 1e6);
    return true;
}

void Spot::ColumnsNear(Vector3 local, float reachM, std::vector<int>& out) const {
    const float along = Vector3DotProduct(local, in.up), h = Vector3Length(local) - in.floorRadius;
    if (along <= 0 || h - reachM > (float)in.rock.nz || h + reachM < 0) return;
    const float x = Vector3DotProduct(local, in.east) / along * in.radius + 0.5f * (float)snap.nx;
    const float y = Vector3DotProduct(local, in.north) / along * in.radius + 0.5f * (float)snap.ny;
    if (!(x > -reachM && y > -reachM && x < (float)snap.nx + reachM && y < (float)snap.ny + reachM)) return;
    for (int j = std::max(0, (int)(y - reachM)); j <= std::min(snap.ny - 1, (int)(y + reachM)); ++j)
        for (int i = std::max(0, (int)(x - reachM)); i <= std::min(snap.nx - 1, (int)(x + reachM)); ++i) {
            const float dx = (float)i + 0.5f - x, dy = (float)j + 0.5f - y;
            if (dx * dx + dy * dy <= reachM * reachM) out.push_back(j * snap.nx + i);
        }
}

Vector3 Spot::ColumnDir(int i, int j) const { // as s0terrain::Table::columnDir for a box centred on up
    const float x = (float)(i - snap.nx / 2) + 0.5f, y = (float)(j - snap.ny / 2) + 0.5f;
    return Vector3Normalize(Vector3Add(in.up, Vector3Add(Vector3Scale(in.east, x / in.radius), Vector3Scale(in.north, y / in.radius))));
}

bool Spot::At(Vector3 local, Sample& out) const {
    float x, y, z;
    if (!Place(local, x, y, z)) return false;
    const s0snap::Column& c = snap.at((int)x, (int)y);
    out = Sample{};
    out.surfM = c.surfM;
    if (const s0snap::CutColumn* cut = snap.cutAt((int)x, (int)y); cut && !cut->wet(x - std::floor(x), y - std::floor(y), c.surfM))
        out.surfM = NAN; // (#6092) the dry side of a wall that crosses the column
    out.bedM = c.bedM;
    out.heightM = z;
    out.underwater = c.depthM > 0 && z < out.surfM && z >= c.bedM;
    if (out.underwater) out.velocity = Vector3Add(Vector3Scale(in.east, c.velX), Vector3Scale(in.north, c.velY));
    return true;
}

ScanBatch::ScanBatch(std::vector<int> columns, int nx, std::function<swe::ColumnRock(int)> scan)
    : q(std::move(columns)), nx(nx), scan(std::move(scan)), out(q.size()) {}

void ScanBatch::Run() {
    for (size_t k; (k = next.fetch_add(1)) < q.size();) {
        out[k] = scan((int)k);
        done.fetch_add(1, std::memory_order_release);
    }
}

std::vector<swe::ColumnRock> ScanBatch::Take() {
    Run(); // no job started (every worker busy, or dropped by clearQueued): here
    SpinWaitBackoff([this] { return done.load(std::memory_order_acquire) == q.size(); });
    return std::move(out);
}

void StartBuild(uint64_t bodyId, Maker make, JobSystem& js) {
    gTried = true;
    gStrokes.clear(); // the build reads the edits of this moment; later strokes wait for the spot
    gPend = std::make_shared<Pending>();
    gPend->body = bodyId;
    // background: a build of many seconds must not keep WorldIdle() false (foregroundIdle)
    js.submit(1.0f, [p = gPend, make = std::move(make)] {
        p->spot = make(p->why);
        p->done.store(true);
    }, true);
}

void Poll() {
    if (!gPend) return;
    if (!gPend->done.load()) {
        // a job dropped unrun (JobSystem::clearQueued) let go of its Pending: build again
        if (gPend.use_count() == 1 && !gPend->done.load()) { gPend.reset(); gTried = false; }
        return;
    }
    const std::shared_ptr<Pending> p = std::move(gPend);
    if (!p->spot) { printf("s0: no spot: %s\n", p->why.c_str()); return; }
    Install(std::move(p->spot), p->body);
    printf("s0: spot in, %lld um of water\n", (long long)gSpot->water().totalUm());
}

bool Building() { return gPend != nullptr; }

void Frame(Scene& world, double simS) {
    if (!s0terrain::Enabled() || gNetRole != NetRole::Offline) return;
    if (!gSpot && !gTried) {
        for (auto& obj : world.objects) {
            auto* p = dynamic_cast<Planetoid*>(obj.get());
            if (!p) continue;
            std::shared_ptr<const PlanetField> pf = std::dynamic_pointer_cast<const PlanetField>(p->field);
            if (!pf || pf->terrainSeed() != s0terrain::kFieldSeed) continue;
            // The job owns what it reads: the field (immutable, shared with the chunk workers; rivers() is call_once) and
            // the edits snapshot of this moment (immutable; an edit makes a new one).
            JobSystem& js = WorldJobs();
            StartBuild(p->id, [pf, edits = p->edits, &js](std::string& why) -> std::unique_ptr<Spot> {
                auto t0 = std::chrono::steady_clock::now();
                pf->rivers();
                const double riversMs = MsSince(t0);
                t0 = std::chrono::steady_clock::now();
                s0terrain::Spot t;
                // half the pool at most: a helper holds its worker to the last row, and chunks still have to stream
                const int threads = std::max(1, (int)js.threadCount() / 2);
                if (!s0terrain::Build(*pf, edits.get(), t, &why, &js, threads)) return nullptr;
                const double terrainMs = MsSince(t0);
                Inputs in;
                in.radius = pf->radius;
                in.floorRadius = pf->radius + t.floorM;
                in.east = t.east; in.north = t.north; in.up = t.up;
                in.rock = std::move(t.rock);
                in.bedUm = std::move(t.bedUm);
                in.groundUm = std::move(t.groundUm);
                in.lakeUm = std::move(t.lakeUm);
                in.sourceMm3s = std::move(t.sourceMm3s);
                for (int s = 0; s < 4; ++s) { in.edge[s] = t.edge[s]; in.edgeSlopeE6[s] = t.edgeSlopeE6[s]; }
                auto spot = std::make_unique<Spot>(std::move(in), &js);
                const Spot::BuildMs& b = spot->buildMs();
                printf("s0: spot built on a worker: rivers %.0f ms, terrain %.0f ms, hybrid %.0f ms, fill %.0f ms, "
                       "evaluate %.0f ms, snapshot %.0f ms\n",
                       riversMs, terrainMs, b.hybrid, b.fill, b.evaluate, b.publish);
                return spot;
            }, js);
            break;
        }
    }
    Poll();
    Step(world, simS);
}

void Step(Scene& world, double simS) {
    if (!gSpot) return;
    const Planetoid* body = nullptr;
    for (auto& obj : world.objects)
        if (auto* p = dynamic_cast<Planetoid*>(obj.get()); p && p->id == gBody) {
            body = p;
            break;
        }
    const int64_t before = gSpot->water().tickNo();
    gSpot->Advance(simS, [body] {
        if (body) {
            SendParts(*body);
            if (!gStrokes.empty() || !gBatches.empty() || !gShut.empty()) SendEditedColumns(*body);
        }
    });
    const swe::Hybrid& h = gSpot->water();
    if (h.tickNo() / kLogTicks != before / kLogTicks)
        printf("s0: tick %lld, mass error %lld um, hash %016llx, %d 3D boxes\n", (long long)h.tickNo(),
               (long long)h.massErrorUm(), (unsigned long long)h.stateHash(), h.boxCount());
}

void Reset() {
    gPend.reset();
    gSpot.reset();
    gBody = 0;
    gTried = false;
    gStrokes.clear();
    DropColumns();
    gParts.Clear();
}

void Install(std::unique_ptr<Spot> spot, uint64_t bodyId) {
    gPend.reset();
    gSpot = std::move(spot);
    gBody = bodyId;
    DropColumns();
    gParts.Clear();
}

const Spot* Active() { return gSpot.get(); }

bool Query(const Planetoid& body, Vector3 local, Sample& out) {
    return gSpot && body.id == gBody && gSpot->At(local, out);
}

int64_t Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm) {
    return gSpot && body.id == gBody && gNetRole == NetRole::Offline ? gSpot->Take(local, reachM, wantUm) : kNotS0;
}

int64_t Takeable(const Planetoid& body, Vector3 local, float reachM) {
    return gSpot && body.id == gBody && gNetRole == NetRole::Offline ? gSpot->Takeable(local, reachM) : kNotS0;
}

int64_t Pour(const Planetoid& body, Vector3 local, int64_t um) {
    return gSpot && body.id == gBody && gNetRole == NetRole::Offline ? gSpot->Pour(local, um) : kNotS0;
}

swe::ColumnsDone SetColumns(const Planetoid& body, swe::RockOf what, const std::vector<swe::ColumnRock>& cols) {
    return gSpot && body.id == gBody && gNetRole == NetRole::Offline ? gSpot->SetColumns(what, cols) : swe::ColumnsDone{};
}

bool ColumnAt(const Planetoid& body, Vector3 local, int& i, int& j, int64_t& zUm) {
    return gSpot && body.id == gBody && gSpot->ColumnAt(local, i, j, zUm);
}

void TerrainEdited(const Planetoid& body, const TerrainEdit* edits, size_t count) {
    const bool mine = gSpot ? body.id == gBody : gPend && body.id == gPend->body;
    if (!mine || gNetRole != NetRole::Offline) return; // switch off: there is never a spot or a build
    for (size_t e = 0; e < count; ++e)
        if (!edits[e].till) gStrokes.push_back({ edits[e].center.x, edits[e].center.y, edits[e].center.z, edits[e].radius });
}

swe::ColumnsDone SendEditedColumns(const Planetoid& body, JobSystem* js) {
    const std::shared_ptr<const PlanetField> field = std::dynamic_pointer_cast<const PlanetField>(body.field);
    if (!gSpot || body.id != gBody || gNetRole != NetRole::Offline || !field) return {};
    const Inputs& in = gSpot->inputs();
    const int nx = in.rock.nx;
    const size_t columns = (size_t)nx * in.rock.ny;
    std::vector<int> near;
    for (const Vector4& s : gStrokes) gSpot->ColumnsNear({ s.x, s.y, s.z }, s.w + kEditMarginM, near);
    gStrokes.clear();
    gTries.resize(columns, 0);
    for (int q : near) gTries[(size_t)q] = 0; // new ground: the refusal can have changed
    const int64_t tick = gSpot->water().tickNo();
    if (!gShut.empty() && tick >= gShutAt) {
        near.insert(near.end(), gShut.begin(), gShut.end());
        gShut.clear();
    }
    std::vector<uint8_t> seen(columns, 0);
    near.erase(std::remove_if(near.begin(), near.end(), [&](int q) { return std::exchange(seen[(size_t)q], 1) != 0; }), near.end());
    if (!near.empty()) {
        std::vector<Vector3> dirs;
        for (int q : near) dirs.push_back(gSpot->ColumnDir(q % nx, q / nx));
        // The jobs own all they read: the field and this moment's edits (both immutable) and copies of the rest.
        auto batch = std::make_shared<ScanBatch>(near, nx,
            [field, edits = body.edits, dirs = std::move(dirs), floorM = in.floorRadius - in.radius, nz = in.rock.nz, near, nx](int k) {
                const RiverNetwork::NaturalScope natural; // a flow that changes mid-scan is not read
                return swe::ColumnRock{ near[(size_t)k] % nx, near[(size_t)k] / nx,
                                        s0terrain::ScanColumn(*field, edits.get(), dirs[(size_t)k], floorM, nz) };
            });
        gBatches.push_back({ tick + kEditTicks, batch });
        JobSystem& pool = js ? *js : WorldJobs();
        const int jobs = std::clamp((int)pool.threadCount() / 2, 1, 4);
        for (int n = 0; n < jobs; ++n) pool.submit(0.0f, [batch] { batch->Run(); }, true);
    }
    swe::ColumnsDone all;
    while (!gBatches.empty() && tick >= gBatches.front().first) {
        const auto t0 = std::chrono::steady_clock::now(); // wall-clock: timing metric
        const std::vector<swe::ColumnRock> cols = gBatches.front().second->Take();
        gBatches.pop_front();
        const auto t1 = std::chrono::steady_clock::now(); // wall-clock: timing metric
        const swe::ColumnsDone done = SetColumns(body, swe::RockOf::Ground, cols);
        gSend = { (int)cols.size(), std::chrono::duration<double, std::milli>(t1 - t0).count(), MsSince(t1) };
        all.changed += done.changed;
        all.movedUm += done.movedUm;
        all.lostUm += done.lostUm;
        all.shut += done.shut;
        int given = 0;
        for (int q : done.shutColumns) {
            const int tries = ++gTries[(size_t)q];
            if (tries > kShutRetries) { ++given; continue; }
            if (gShut.empty()) gShutAt = tick + ((int64_t)kShutRetryTicks << (tries - 1));
            gShut.push_back(q);
        }
        if (given) printf("s0: %d edited columns not sent again, an opening stays shut until the next edit there\n", given);
    }
    return all;
}

int WaitingColumns() {
    size_t n = 0;
    for (const auto& b : gBatches) n += b.second->size();
    return (int)n;
}
SendStats LastSend() { return gSend; }

swe::ColumnsDone SendParts(const Planetoid& body) {
    if (!gSpot || body.id != gBody || gNetRole != NetRole::Offline) return {};
    s0parts::Ground ground; // (#6092)
    ground.nx = gSpot->snapshot().nx;
    ground.ny = gSpot->snapshot().ny;
    ground.point = [](Vector3 l, int64_t& x, int64_t& y, int64_t& z) { return gSpot->PointAt(l, x, y, z); };
    gParts.Read(body.plots.get(), [](Vector3 l, int& i, int& j, int64_t& z) { return gSpot->ColumnAt(l, i, j, z); },
                kPartCellsPerTick, &ground);
    const std::vector<swe::ColumnRock> cols = gParts.Next(kPartColumnsPerTick);
    return cols.empty() ? swe::ColumnsDone{} : SetColumns(body, swe::RockOf::Parts, cols);
}

bool Underwater(Scene& world, Vector3 renderPoint) {
    if (!gSpot) return false;
    Planetoid* p = NearestPlanetoid(world, renderPoint);
    Sample s;
    return p && Query(*p, p->toLocal(renderPoint), s) && s.underwater;
}

} // namespace s0spot

#ifdef RAYLIBGAME_UNIT_TESTS
#include "terraindeltas.h"
#include <gtest/gtest.h>
#include <filesystem>
#include <thread>

namespace {
constexpr float kR = 60000.0f, kFloor = 60600.0f;

// 48 x 48 x 8 on the planet's +Y: ground 5 m, a basin with its bed at 1.5 m filled to 3 m (columns 4..19 x 16..31),
// and a channel with its bed at 1 m along rows 38..40, fed at its east end and open at the west edge.
s0spot::Inputs TestInputs() {
    s0spot::Inputs in;
    in.radius = kR;
    in.floorRadius = kFloor;
    in.east = { 1, 0, 0 }; in.north = { 0, 0, -1 }; in.up = { 0, 1, 0 };
    in.rock = swe::Terrain3(48, 48, 8);
    in.bedUm.assign(48 * 48, 5000000);
    in.lakeUm.assign(48 * 48, 0);
    in.sourceMm3s.assign(48 * 48, 0);
    for (int j = 0; j < 48; ++j)
        for (int i = 0; i < 48; ++i) {
            const size_t q = (size_t)j * 48 + i;
            if (i >= 4 && i < 20 && j >= 16 && j < 32) { in.bedUm[q] = 1500000; in.lakeUm[q] = 1500000; }
            if (j >= 38 && j <= 40 && i <= 44) in.bedUm[q] = 1000000;
            if (j >= 38 && j <= 40 && i == 44) in.sourceMm3s[q] = 500000000; // 0.5 m^3/s
            for (int k = 0; k < (int)(in.bedUm[q] / 1000000); ++k) in.rock.set(i, j, k, true);
        }
    in.edge[swe::West] = swe::Edge::ManningOutflow;
    in.edgeSlopeE6[swe::West] = 20000;
    return in;
}

// the body-local point over the middle of column (i, j), z metres above the box floor
Vector3 Over(int i, int j, float z) {
    const Vector3 d = Vector3Normalize({ (i + 0.5f - 24) / kR, 1.0f, -(j + 0.5f - 24) / kR });
    return Vector3Scale(d, kFloor + z);
}
} // namespace

TEST(S0Spot, OneWaterLevelInTheLakeAndNowhereElse) {
    s0spot::Spot spot(TestInputs());
    for (int t = 0; t < 40; ++t) spot.Tick();
    s0spot::Sample s;
    ASSERT_TRUE(spot.At(Over(10, 24, 2.5f), s));
    EXPECT_TRUE(s.underwater);
    EXPECT_NEAR(s.surfM, 3.0f, 0.01f);
    EXPECT_FLOAT_EQ(s.bedM, 1.5f); // the bed given, not the whole metre under it
    EXPECT_EQ(spot.water().columnWaterUm(10, 24), 1500000);
    ASSERT_TRUE(spot.At(Over(10, 24, 1.25f), s));
    EXPECT_FALSE(s.underwater) << "in the ground";
    EXPECT_NEAR(spot.snapshot().at(10, 24).surfM, s.surfM, 1e-6f);
    ASSERT_TRUE(spot.At(Over(10, 24, 3.1f), s));
    EXPECT_FALSE(s.underwater);
    ASSERT_TRUE(spot.At(Over(30, 8, 5.5f), s)); // dry bank
    EXPECT_FALSE(s.underwater);
    EXPECT_FALSE(spot.At(Over(60, 24, 2.0f), s)); // outside the box
    EXPECT_FALSE(spot.At(Over(10, 24, -1.0f), s)); // under its floor
    EXPECT_EQ(spot.water().massErrorUm(), 0);
}

// SnapBedUm moves a bed that would leave under a quarter of its cell open: the lake's level stays, its depth gives.
TEST(S0Spot, TheBedKeptNotTheBedGivenSetsTheDepth) {
    s0spot::Inputs in = TestInputs();
    const size_t q = (size_t)24 * 48 + 12;
    in.bedUm[q] = 1950000;
    in.lakeUm[q] = 1050000;
    const int64_t kept = swe::SnapBedUm(in.bedUm[q], 1000000);
    ASSERT_NE(kept, in.bedUm[q]);
    s0spot::Spot spot(std::move(in));
    EXPECT_EQ(spot.water().bedUm(12, 24), kept);
    EXPECT_EQ(spot.water().columnWaterUm(12, 24), 3000000 - kept);
    EXPECT_FLOAT_EQ(spot.snapshot().at(12, 24).bedM, (float)kept * 1e-6f);
    EXPECT_NEAR(spot.snapshot().at(12, 24).surfM, 3.0f, 0.001f);
}

// (#6033) Two columns of a 3D box, whose face flow is the lip's velocity times its depth: q set exactly.
TEST(S0Spot, ATrickleIsListedOnTheBandAndNeverInDrop) {
    s0snap::Snapshot s;
    s.nx = 2;
    s.ny = 1;
    s.col.resize(2);
    s0snap::Column& a = s.col[0];
    a.bedM = 5.0f;
    a.depthM = 0.01f;
    a.surfM = 5.01f;
    a.box = s.col[1].box = 0;
    s0spot::TrickleBand band;
    int originX = 0;
    const auto list = [&](float q, s0spot::TrickleBand* b) {
        s.col[0].velX = q / 0.01f;
        s.drop.clear();
        s.trickle.clear();
        s0spot::ListDrops(nullptr, s, b, originX, 0);
        return std::make_pair(s.drop.size(), s.trickle.size());
    };
    const auto none = std::make_pair((size_t)0, (size_t)0), trickle = std::make_pair((size_t)0, (size_t)1),
               drop = std::make_pair((size_t)1, (size_t)0);
    EXPECT_EQ(list(0.0015f, &band), none) << "not on yet";
    EXPECT_EQ(list(0.0025f, &band), trickle);
    EXPECT_EQ(list(0.0015f, &band), trickle) << "stays on in the band";
    EXPECT_EQ(list(0.0015f, nullptr), none) << "no band: the on flow";
    EXPECT_EQ(list(0.0008f, &band), none);
    EXPECT_EQ(list(0.0015f, &band), none) << "off until the on flow again";
    EXPECT_EQ(list(0.1f, &band), drop);
    EXPECT_EQ(list(0.0015f, &band), trickle) << "from a drop down into the band";
    s.nx = 3; // the window moves: the lip is now column 1 of the same place
    s.col.insert(s.col.begin(), s0snap::Column{});
    originX = -1;
    s.col[1].velX = 0.15f;
    s.trickle.clear();
    s0spot::ListDrops(nullptr, s, &band, originX, 0);
    ASSERT_EQ(s.trickle.size(), 1u);
    EXPECT_EQ(s.trickle[0].i, 1);
}

TEST(S0Spot, TheRiverFlowsWest) {
    s0spot::Spot spot(TestInputs());
    for (int t = 0; t < 400; ++t) spot.Tick();
    s0spot::Sample s;
    ASSERT_TRUE(spot.At(Over(30, 39, 1.001f), s));
    EXPECT_TRUE(s.underwater);
    EXPECT_LT(s.velocity.x, -0.05f);
    EXPECT_EQ(spot.snapshot().tick, 400);
    EXPECT_EQ(spot.previous().tick, 399);
    EXPECT_EQ(spot.water().massErrorUm(), 0);
}

TEST(S0Spot, ALateFrameRunsAtMostTheCap) {
    s0spot::Spot spot(TestInputs());
    EXPECT_EQ(spot.Advance(0.0), 0);
    EXPECT_EQ(spot.Advance(0.025), 1);
    EXPECT_EQ(spot.Advance(10.0), s0spot::kMaxTicksPerFrame);
    EXPECT_EQ(spot.Advance(0.0), 0); // the backlog is gone
    int n = 0;
    for (int f = 0; f < 60; ++f) n += spot.Advance(1.0 / 60);
    EXPECT_NEAR(n, 40, 1);
}

TEST(S0Spot, PartsLandPerTickNotPerFrame) {
    auto owned = std::make_unique<Planetoid>("spot", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, kR);
    Planetoid& body = *owned;
    s0spot::Install(std::make_unique<s0spot::Spot>(TestInputs()), body.id);
    body.plots = std::make_unique<PlotSet>();
    Plot* pl = body.plots->createAt(1, Over(24, 24, 5.0f));
    ASSERT_NE(pl, nullptr);
    ASSERT_GE(pl->place(Part{ PartType::Cube, Int3{ 0, 0, 0 }, 0, 0 }), 0);
    int i = -1, j = -1;
    int64_t z = 0;
    ASSERT_TRUE(s0spot::Active()->ColumnAt(Over(24, 24, 5.25f), i, j, z));
    auto cut = [&] { return s0spot::Active()->water().g.cut(i, j); };
    EXPECT_EQ(s0spot::Active()->water().bedUm(i, j), 5000000);
    Scene* worldPtr = new Scene(Scene::NoGpu{}); // never destroyed: ~Scene unloads GPU objects
    Scene& world = *worldPtr;
    world.objects.push_back(std::move(owned));
    for (int f = 0; f < 3; ++f) {
        s0spot::Step(world, 0.0);
        EXPECT_EQ(s0spot::Active()->water().tickNo(), 0);
        EXPECT_TRUE(cut() == swe::Cut{}) << "no tick: the part has not landed";
    }
    s0spot::Step(world, 0.025);
    EXPECT_EQ(s0spot::Active()->water().tickNo(), 1);
    // (#6092) one 0.5 m block does not fill its column: it cuts it, up to the block's top
    EXPECT_NEAR(cut().topUm, 5500000, 10000) << "one tick: one 0.5 m cell over the 5.0 m plot";
    s0spot::Reset();
}

TEST(S0Spot, TakeReachesTheNearColumnsAndNoDeeper) {
    s0spot::Spot spot(TestInputs()); // the lake: level 3 m, columns 4..19 x 16..31
    const swe::Hybrid& w = spot.water();
    const int64_t tot = w.totalUm();
    const int64_t full = w.columnWaterUm(10, 24);
    ASSERT_GE(full, 1500000);
    // 0.5 m over the lake with 1.2 m of reach: 5 columns within it, each giving its top 0.7 m, the middle one first
    EXPECT_EQ(spot.Take(Over(10, 24, 3.5f), 1.2f, 100000), 100000);
    EXPECT_EQ(w.columnWaterUm(10, 24), full - 100000);
    EXPECT_EQ(w.columnWaterUm(10, 23), full);
    const uint64_t hash = w.stateHash();
    const int64_t could = spot.Takeable(Over(10, 24, 3.5f), 1.2f);
    EXPECT_EQ(w.stateHash(), hash) << "asking removes nothing";
    const int64_t rest = spot.Take(Over(10, 24, 3.5f), 1.2f, 100 * s0spot::kUmPerM3);
    EXPECT_EQ(could, rest) << "what Take then removes";
    EXPECT_EQ(spot.Takeable(Over(10, 24, 3.5f), 1.2f), 0);
    EXPECT_EQ(spot.Takeable(Over(14, 20, 7.0f), 2.5f), 0);
    EXPECT_EQ(spot.Takeable(Over(60, 24, 2.0f), 2.5f), s0spot::kNotS0);
    EXPECT_NEAR((double)rest, 5 * 700000 - 100000, 5 * 10000); // floats at 60 km: 4 mm
    EXPECT_NEAR((double)w.columnWaterUm(9, 24), (double)full - 700000, 10000);
    EXPECT_EQ(w.columnWaterUm(9, 23), full) << "1.41 m away";
    EXPECT_EQ(spot.Take(Over(10, 24, 3.5f), 1.2f, 1000), 0) << "nothing left in reach";
    EXPECT_EQ(spot.Take(Over(14, 20, 7.0f), 2.5f, 1000), 0) << "a pump on a tower";
    EXPECT_EQ(spot.Take(Over(30, 8, 5.5f), 2.5f, 1000), 0) << "dry ground is S0's, and dry";
    EXPECT_EQ(spot.Take(Over(14, 20, 2.0f), 1.2f, -1), 0);
    EXPECT_EQ(spot.Take(Over(60, 24, 2.0f), 2.5f, 1000), s0spot::kNotS0);
    EXPECT_EQ(w.totalUm(), tot - 100000 - rest);
    EXPECT_EQ(w.massErrorUm(), 0);
}

TEST(S0Spot, PourGoesUnderThePointAndTheWaterRemembers) {
    s0spot::Spot spot(TestInputs());
    const swe::Hybrid& w = spot.water();
    const int64_t tot = w.totalUm();
    EXPECT_EQ(spot.Pour(Over(30, 8, 9.0f), s0spot::kUmPerM3), s0spot::kUmPerM3); // dry ground, bed 5 m
    EXPECT_EQ(w.columnWaterUm(30, 8), s0spot::kUmPerM3);
    EXPECT_EQ(spot.Pour(Over(30, 8, 9.0f), 100 * s0spot::kUmPerM3), 2 * s0spot::kUmPerM3) << "full to the box's top";
    EXPECT_EQ(spot.Pour(Over(10, 24, 3.5f), 250000), 250000);
    EXPECT_EQ(spot.Pour(Over(60, 24, 2.0f), 1000), s0spot::kNotS0);
    EXPECT_EQ(w.totalUm(), tot + 3250000);
    spot.Tick();
    s0spot::Sample s;
    ASSERT_GE(w.boxAt(10, 24), 0) << "the 3 m heap on dry ground made a 3D box this tick, the lake in it";
    ASSERT_TRUE(spot.At(Over(10, 24, 2.0f), s));
    EXPECT_GT(s.surfM, 3.0f) << "seen after the tick, and a box just made has a surface";
    EXPECT_TRUE(s.underwater);
    for (int t = 0; t < 40; ++t) spot.Tick();
    EXPECT_EQ(w.massErrorUm(), 0);
    EXPECT_EQ(w.worstLedgerUm(), 0);
}

// A dam placed as a part across the channel, the ground dug beside the lake, the dam taken away.
TEST(S0Spot, ColumnsChangeUnderTheWater) {
    s0spot::Spot spot(TestInputs());
    const swe::Hybrid& w = spot.water();
    for (int t = 0; t < 200; ++t) spot.Tick();
    int i = 0, j = 0;
    int64_t z = 0;
    ASSERT_TRUE(spot.ColumnAt(Over(20, 24, 5.0f), i, j, z));
    EXPECT_EQ(i, 20);
    EXPECT_EQ(j, 24);
    EXPECT_NEAR((double)z, 5e6, 20000);
    EXPECT_FALSE(spot.ColumnAt(Over(60, 24, 5.0f), i, j, z));
    std::vector<swe::ColumnRock> dam, gone;
    for (int r = 38; r <= 40; ++r) { dam.push_back({ 24, r, { { 1000000, 4000000 } } }); gone.push_back({ 24, r, {} }); }
    const int64_t tot = w.totalUm();
    EXPECT_EQ(spot.SetColumns(swe::RockOf::Parts, dam).changed, 3);
    EXPECT_EQ(spot.SetColumns(swe::RockOf::Ground, { { 20, 24, { { 0, 1500000 } } } }).changed, 1);
    EXPECT_EQ(w.totalUm(), tot);
    for (int t = 0; t < 800; ++t) spot.Tick();
    EXPECT_FLOAT_EQ(spot.snapshot().at(24, 39).bedM, 4.0f);
    EXPECT_GT(w.columnWaterUm(28, 39), w.columnWaterUm(20, 39) + 100000);
    EXPECT_GT(w.columnWaterUm(20, 24), 1000000) << "the lake took the dug column";
    EXPECT_EQ(spot.SetColumns(swe::RockOf::Parts, gone).changed, 3);
    EXPECT_EQ(w.bedUm(24, 39), 1000000);
    for (int t = 0; t < 40; ++t) spot.Tick();
    EXPECT_EQ(w.massErrorUm(), 0);
    EXPECT_EQ(w.worstLedgerUm(), 0);
}

// (#6066) Every column is scanned once, whatever share of them the jobs took before Take, and in the order given.
TEST(S0Spot, AScanBatchGivesEveryColumnOnceInOrder) {
    for (const bool job : { false, true }) {
        SCOPED_TRACE(job);
        std::vector<int> qs;
        for (int q = 0; q < 200; ++q) qs.push_back(199 - q);
        std::atomic<int> scans{ 0 };
        auto batch = std::make_shared<s0spot::ScanBatch>(qs, 48, [&](int k) {
            ++scans;
            return swe::ColumnRock{ k, 0, {} };
        });
        std::thread worker;
        if (job) worker = std::thread([batch] { batch->Run(); });
        const std::vector<swe::ColumnRock> cols = batch->Take();
        if (worker.joinable()) worker.join();
        ASSERT_EQ(cols.size(), qs.size());
        EXPECT_EQ(scans.load(), 200);
        for (int k = 0; k < 200; ++k) EXPECT_EQ(cols[(size_t)k].i, k);
    }
}

TEST(S0Spot, TheDrawnGroundFollowsADig) {
    s0spot::Inputs in = TestInputs();
    in.groundUm = in.bedUm;
    for (int64_t& um : in.groundUm) um += 40000; // drawn a little off the solver's bed
    std::vector<int64_t> want = in.groundUm;
    s0spot::Spot spot(std::move(in));
    const size_t q = 24 * 48 + 30;
    EXPECT_EQ(spot.SetColumns(swe::RockOf::Ground, { { 30, 24, { { 0, 3900000 } } }, { 48, 0, {} } }).changed, 1);
    want[q] = 3900000; // the height given, not the solver's SnapBedUm of it
    EXPECT_EQ(spot.inputs().groundUm, want);
    EXPECT_EQ(spot.water().bedUm(30, 24), swe::SnapBedUm(3900000, 1000000));
    spot.SetColumns(swe::RockOf::Parts, { { 30, 24, { { 0, 6000000 } } } }); // a part is not ground
    EXPECT_EQ(spot.inputs().groundUm, want);
}

TEST(S0Spot, TheGameAsksOnlyItsOwnBody) {
    Planetoid a("s0a", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, kR);
    Planetoid b("s0b", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, kR);
    s0spot::Sample s;
    EXPECT_FALSE(s0spot::Query(a, Over(10, 24, 2.5f), s)); // no spot
    s0spot::Install(std::make_unique<s0spot::Spot>(TestInputs()), a.id);
    EXPECT_TRUE(s0spot::Query(a, Over(10, 24, 2.5f), s));
    EXPECT_TRUE(s.underwater);
    EXPECT_FALSE(s0spot::Query(b, Over(10, 24, 2.5f), s));
    EXPECT_EQ(s0spot::Take(a, Over(10, 24, 2.5f), 1.5f, 1000), 1000);
    EXPECT_EQ(s0spot::Pour(a, Over(10, 24, 2.5f), 1000), 1000);
    EXPECT_EQ(s0spot::Take(b, Over(10, 24, 2.5f), 1.5f, 1000), s0spot::kNotS0);
    EXPECT_EQ(s0spot::Pour(b, Over(10, 24, 2.5f), 1000), s0spot::kNotS0);
    EXPECT_GT(s0spot::Takeable(a, Over(10, 24, 2.5f), 1.5f), 1000);
    EXPECT_EQ(s0spot::Takeable(b, Over(10, 24, 2.5f), 1.5f), s0spot::kNotS0);
    s0spot::Reset();
    EXPECT_EQ(s0spot::Take(a, Over(10, 24, 2.5f), 1.5f, 1000), s0spot::kNotS0);
    EXPECT_EQ(s0spot::Pour(a, Over(10, 24, 2.5f), 1000), s0spot::kNotS0);
    EXPECT_FALSE(s0spot::Query(a, Over(10, 24, 2.5f), s));
}

// The build on a worker: nothing is seen until Poll swaps the finished spot in.
TEST(S0Spot, ABuildOnAWorkerIsNotSeenUntilTheSwap) {
    Planetoid a("s0a", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, kR);
    s0spot::Reset();
    JobSystem js(1); // one worker, busy with the build: its parts' helpers are still queued at the check below
    std::atomic<bool> release{ false }, built{ false };
    s0spot::StartBuild(a.id, [&](std::string&) {
        auto spot = std::make_unique<s0spot::Spot>(TestInputs(), &js);
        built.store(true);
        while (!release.load()) std::this_thread::yield();
        return spot;
    }, js);
    while (!built.load()) std::this_thread::yield();
    EXPECT_TRUE(js.foregroundIdle()) << "the world does not wait for the build";
    s0spot::Poll();
    s0spot::Sample s;
    EXPECT_EQ(s0spot::Active(), nullptr);
    EXPECT_FALSE(s0spot::Query(a, Over(10, 24, 2.5f), s)) << "the old water answers";
    EXPECT_EQ(s0spot::Take(a, Over(10, 24, 2.5f), 1.5f, 1000), s0spot::kNotS0);
    release.store(true);
    while (!s0spot::Active()) s0spot::Poll();
    EXPECT_TRUE(s0spot::Query(a, Over(10, 24, 2.5f), s));
    EXPECT_TRUE(s.underwater);
    // built with the pool or without it, the same water
    EXPECT_EQ(s0spot::Active()->water().stateHash(), s0spot::Spot(TestInputs()).water().stateHash());
    s0spot::Reset();
}

TEST(S0Spot, AResetDropsTheRunningBuild) {
    s0spot::Reset();
    std::atomic<bool> release{ false }, started{ false };
    {
        JobSystem js(1);
        s0spot::StartBuild(7, [&](std::string&) {
            started.store(true);
            while (!release.load()) std::this_thread::yield();
            return std::make_unique<s0spot::Spot>(TestInputs());
        }, js);
        while (!started.load()) std::this_thread::yield();
        s0spot::Reset(); // the world goes while the job runs
        EXPECT_FALSE(s0spot::Building());
        release.store(true);
    } // the pool's end waits for the job
    s0spot::Poll();
    EXPECT_EQ(s0spot::Active(), nullptr);
}

TEST(S0Spot, ADroppedBuildJobLeavesNoSpotWaiting) {
    s0spot::Reset();
    JobSystem js(1);
    std::atomic<bool> release{ false }, started{ false };
    js.submit(0.0f, [&] { started.store(true); while (!release.load()) std::this_thread::yield(); });
    while (!started.load()) std::this_thread::yield();
    bool ran = false;
    s0spot::StartBuild(7, [&](std::string&) { ran = true; return std::unique_ptr<s0spot::Spot>(); }, js);
    EXPECT_TRUE(s0spot::Building());
    js.clearQueued();
    release.store(true);
    s0spot::Poll();
    EXPECT_FALSE(s0spot::Building()) << "the dropped build is not waited for";
    s0spot::StartBuild(7, [](std::string&) { return std::make_unique<s0spot::Spot>(TestInputs()); }, js);
    while (!s0spot::Active()) s0spot::Poll();
    EXPECT_FALSE(ran);
    s0spot::Reset();
}

namespace {
// (#5863) A body with a planet's ground, and a box round its +Y: the solver's ground flat 10 m over the floor under 4 m
// of water, the planet's own about 8 m over it.
struct DugSpot {
    Planetoid body{ "s0d", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, 16000.0f };
    std::shared_ptr<const PlanetField> field = std::make_shared<PlanetField>(42u, 16000.0f, false);
    float floorM = std::floor(field->elevation({ 0, 1, 0 }, 0.0f)) - 8.0f;

    DugSpot() { body.field = field; }
    s0spot::Inputs inputs() const {
        s0spot::Inputs in = TestInputs();
        in.radius = field->radius;
        in.floorRadius = field->radius + floorM;
        in.rock = swe::Terrain3(48, 48, 16);
        in.bedUm.assign(48 * 48, 10000000);
        in.groundUm = in.bedUm;
        in.lakeUm.assign(48 * 48, 4000000);
        in.sourceMm3s.assign(48 * 48, 0);
        for (int j = 0; j < 48; ++j)
            for (int i = 0; i < 48; ++i)
                for (int k = 0; k < 10; ++k) in.rock.set(i, j, k, true);
        return in;
    }
    void dig(float heightM, float radius) { // at the box's middle, and tell the spot
        const Vector3 at = Vector3Scale(s0spot::Active()->ColumnDir(24, 24), field->radius + floorM + heightM);
        TerrainDeltasBuilder b(*body.edits);
        TerrainEdit e{ at, radius, 0.0f };
        e.carve = true;
        b.apply(e, *field);
        body.edits = b.finish();
        s0spot::TerrainEdited(body, &e, 1);
    }
    int64_t scannedUm(int i, int j) const {
        return s0terrain::ScanColumn(*field, body.edits.get(), s0spot::Active()->ColumnDir(i, j), floorM, 16)[0].z1Um;
    }
};
} // namespace

// (#6066) A stroke's columns reach the water in one send, kEditTicks ticks after it, the ground as it was when the scan
// began; a later stroke follows in its own send. Reset and Install drop what waits.
TEST(S0Spot, AnEditReachesTheWaterAtAFixedTick) {
    static_assert(s0spot::kEditTicks <= 10); // 0.25 s
    DugSpot d;
    s0spot::Install(std::make_unique<s0spot::Spot>(d.inputs()), d.body.id);
    const size_t q = 24 * 48 + 24;
    d.dig(8.0f, 2.0f);
    EXPECT_EQ(s0spot::SendEditedColumns(d.body).changed, 0);
    EXPECT_GT(s0spot::WaitingColumns(), 0);
    s0spot::Reset();
    EXPECT_EQ(s0spot::WaitingColumns(), 0);
    s0spot::Install(std::make_unique<s0spot::Spot>(d.inputs()), d.body.id);
    d.dig(8.0f, 2.0f);
    s0spot::SendEditedColumns(d.body);
    s0spot::Install(std::make_unique<s0spot::Spot>(d.inputs()), d.body.id);
    EXPECT_EQ(s0spot::WaitingColumns(), 0);

    s0spot::Spot& spot = const_cast<s0spot::Spot&>(*s0spot::Active());
    d.dig(8.0f, 2.0f);
    const int64_t first = d.scannedUm(24, 24);
    int64_t second = 0, arrived1 = -1, arrived2 = -1;
    for (int t = 0; t <= s0spot::kEditTicks + 3; ++t) {
        if (t == 3) {
            d.dig(6.0f, 2.0f);
            second = d.scannedUm(24, 24);
            ASSERT_LT(second, first);
        }
        s0spot::SendEditedColumns(d.body);
        const int64_t um = spot.inputs().groundUm[q];
        if (um == first && arrived1 < 0) arrived1 = spot.water().tickNo();
        if (um == second && arrived2 < 0) arrived2 = spot.water().tickNo();
        spot.Tick();
    }
    EXPECT_EQ(arrived1, s0spot::kEditTicks);
    EXPECT_EQ(arrived2, 3 + s0spot::kEditTicks);
    EXPECT_EQ(s0spot::WaitingColumns(), 0);
    s0spot::Reset();
}

// (#5863) An opening left shut is sent again after a wait that doubles, kShutRetries times, then no more.
TEST(S0Spot, AShutOpeningIsSentAgainAndThenGivenUp) {
    DugSpot d;
    s0spot::Inputs in = d.inputs();
    in.tier.maxCells3 = 1; // no room for a 3D box
    s0spot::Install(std::make_unique<s0spot::Spot>(std::move(in)), d.body.id);
    s0spot::Spot& spot = const_cast<s0spot::Spot&>(*s0spot::Active());
    d.dig(4.0f, 2.0f); // a cave under the ground, under the water
    std::vector<int64_t> at; // the ticks of the sends that left an opening shut
    int lastShut = 0;
    for (int n = 0; n < 4000; ++n) {
        const int shut = s0spot::SendEditedColumns(d.body).shut;
        if (shut > 0 && (at.empty() || spot.water().tickNo() > at.back())) {
            if (!at.empty()) { EXPECT_EQ(s0spot::LastSend().columns, lastShut) << "only the shut ones again"; }
            lastShut = shut;
            at.push_back(spot.water().tickNo());
        }
        spot.Tick();
    }
    ASSERT_EQ(at.size(), 1u + s0spot::kShutRetries);
    for (int t = 0; t < s0spot::kShutRetries; ++t) EXPECT_GE(at[t + 1] - at[t], (int64_t)s0spot::kShutRetryTicks << t);
    EXPECT_EQ(s0spot::WaitingColumns(), 0);
    s0spot::Reset();
}

// (#5863) The rock is not saved with the water: after a load the first build reads the saved edits, and gives the columns
// the water saw before the save.
TEST(S0Spot, TheBuildAfterALoadHasTheColumnsSeenBeforeTheSave) {
    constexpr float R = 16000.0f;
    constexpr int N = 32, NZ = 32;
    s0spot::Reset();
    auto field = std::make_shared<PlanetField>(42u, R, false);
    Planetoid p("s0load", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, R);
    p.field = field;
    const Vector3 up{ 0, 1, 0 }, east{ 1, 0, 0 }, north{ 0, 0, -1 };
    const float floorM = std::floor(field->elevation(up, 0.0f)) - 16.0f;
    auto dir = [&](int i, int j) {
        return Vector3Normalize(Vector3Add(up, Vector3Add(Vector3Scale(east, (float)(i - N / 2 + 0.5f) / R),
                                                          Vector3Scale(north, (float)(j - N / 2 + 0.5f) / R))));
    };
    // the box as s0terrain::Build fills it
    auto build = [&](const TerrainDeltas* deltas) {
        s0spot::Inputs in;
        in.radius = R;
        in.floorRadius = R + floorM;
        in.east = east; in.north = north; in.up = up;
        in.rock = swe::Terrain3(N, N, NZ);
        in.bedUm.assign(N * N, 0);
        in.lakeUm.assign(N * N, 0);
        in.sourceMm3s.assign(N * N, 0);
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) {
                const auto solid = s0terrain::ScanColumn(*field, deltas, dir(i, j), floorM, NZ);
                const int64_t bed = swe::SnapBedUm(solid[0].z1Um, 1000000);
                in.bedUm[(size_t)j * N + i] = bed;
                for (int k = 0; k < (int)(bed / 1000000); ++k) in.rock.set(i, j, k, true);
                for (size_t s = 1; s < solid.size(); ++s) in.rock.set(i, j, (int)(solid[s].z0Um / 1000000), true);
            }
        return std::make_unique<s0spot::Spot>(std::move(in));
    };
    struct Columns {
        std::vector<int64_t> bed;
        std::vector<bool> rock;
        bool operator==(const Columns& o) const { return bed == o.bed && rock == o.rock; }
    };
    auto seen = [&] {
        const swe::Hybrid& w = s0spot::Active()->water();
        Columns c;
        for (int j = 0; j < N; ++j)
            for (int i = 0; i < N; ++i) {
                c.bed.push_back(w.bedUm(i, j));
                for (int k = 0; k < NZ; ++k) c.rock.push_back(w.terrain().solid(i, j, k));
            }
        return c;
    };

    s0spot::Install(build(nullptr), p.id);
    const Columns natural = seen();
    // a trench, a dam, and a tunnel 12 m down, through the game's edit path
    std::vector<TerrainEdit> edits;
    auto stroke = [&](int i, int j, float overM, bool carve) {
        TerrainEdit e{};
        const Vector3 d = dir(i, j);
        e.center = Vector3Scale(d, R + field->elevation(d, 0.0f) + overM);
        e.radius = 2.5f;
        e.carve = carve;
        e.fill = !carve;
        edits.push_back(e);
    };
    for (int i = 4; i <= 20; i += 2) stroke(i, 8, -1.0f, true);
    for (int j = 14; j <= 26; j += 2) stroke(24, j, 1.0f, false);
    stroke(8, 22, -12.0f, true);
    ApplyTerrainEdits(p, edits.data(), edits.size());
    int shut = 0;
    s0spot::Spot& spot = const_cast<s0spot::Spot&>(*s0spot::Active());
    do {
        shut += s0spot::SendEditedColumns(p).shut;
        spot.Tick();
    } while (s0spot::WaitingColumns() > 0);
    ASSERT_EQ(shut, 0);
    const Columns before = seen();
    ASSERT_FALSE(before == natural);

    const std::filesystem::path tmp = std::filesystem::temp_directory_path() / ("s0load-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(tmp);
    std::unordered_set<TerrainDeltas::Key> dirty;
    bool allDirty = true;
    std::string savedTo;
    EXPECT_GT(SaveRegionsFor(*p.edits, dirty, allDirty, savedTo, 0, tmp.string()), 0);
    s0spot::Reset(); // as LoadWorldSave: the spot goes, the saved edits come back, then a build
    p.edits = LoadRegionsFor(0, tmp.string(), p.edits->strokes);
    std::filesystem::remove_all(tmp);
    s0spot::Install(build(p.edits.get()), p.id);
    EXPECT_TRUE(seen() == before);
    s0spot::Reset();
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
#include "s0world.h"
// THROWAWAY probe (task 2089): what a pour under a roof does today, and what two candidate tests say. Never merge.
namespace {
struct RoofProbe {
    static constexpr int N = 32, NZ = 96;
    Planetoid body{ "roofprobe", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, 16000.0f };
    std::shared_ptr<const PlanetField> field = std::make_shared<PlanetField>(42u, 16000.0f, false);
    RoofProbe() { body.field = field; }
    float R() const { return field->radius; }
    float Elev(Vector3 d) const { return field->elevation(d, 0.0f); }
    static Vector3 Off(Vector3 c, const s0terrain::Frame& f, float x, float y, float R) {
        (void)c;
        return Vector3Normalize(Vector3Add(f.up, Vector3Add(Vector3Scale(f.east, x / R), Vector3Scale(f.north, y / R))));
    }
    bool Solid(Vector3 d, float alt) const { // the ground the player sees: caves and edits in it
        const Vector3 p = Vector3Scale(d, R() + alt);
        float v = field->densityInColumn(p, R() + alt, Elev(d), 0.0f, nullptr);
        if (body.edits && !body.edits->empty()) v += body.edits->sample(p);
        return v >= ISO_LEVEL;
    }
    // the first floor at or under alt `from` (NAN: none within 40 m)
    float Floor(Vector3 d, float from) const {
        if (Solid(d, from)) return NAN;
        for (float a = from; a > from - 40.0f; a -= 0.1f)
            if (Solid(d, a)) return a + 0.05f;
        return NAN;
    }
    float Ceil(Vector3 d, float from) const { // the first rock over from, within 48 m (NAN: open sky)
        for (float a = from; a < from + 48.0f; a += 0.25f)
            if (Solid(d, a)) return a;
        return NAN;
    }
    void Edit(Vector3 d, float alt, float radius, bool carve) {
        TerrainDeltasBuilder b(*body.edits);
        TerrainEdit e{ Vector3Scale(d, R() + alt), radius, 0.0f };
        e.carve = carve;
        e.fill = !carve;
        b.apply(e, *field);
        body.edits = b.finish();
    }
    void Clear() { body.edits = std::make_shared<const TerrainDeltas>(); }
    // Pours 1 m^3 at (x, y) metres from the frame's anchor, altitude alt, into a freshly sampled box, and prints a row.
    void Pour(const char* name, const s0terrain::Frame& f, float x, float y, float alt, bool print = true) {
        const Vector3 d = Off(f.up, f, x, y, R());
        s0terrain::Rect rect;
        rect.frame = f;
        rect.i0 = rect.j0 = -N / 2;
        rect.nx = rect.ny = N;
        rect.floorM = std::floor(Elev(f.up)) - 48.0f;
        rect.nz = NZ;
        s0terrain::Table t;
        std::string why;
        ASSERT_TRUE(s0terrain::SampleGround(*field, body.edits.get(), rect, t, &why, nullptr, 1)) << why;
        s0spot::Inputs in;
        in.radius = R();
        in.floorRadius = R() + t.floorM;
        in.east = f.east; in.north = f.north; in.up = f.up;
        in.rock = t.rock;
        in.bedUm = t.bedUm;
        in.lakeUm.assign(N * N, 0);
        in.sourceMm3s.assign(N * N, 0);
        s0spot::Spot spot(std::move(in));
        const int i = (int)std::floor(x + N * 0.5f), j = (int)std::floor(y + N * 0.5f);
        const float z = alt - t.floorM;
        const float bed = (float)((double)spot.water().bedUm(i, j) * 1e-6);
        const int lid = spot.water().terrain().lidK(i, j);
        const int64_t put = spot.Pour(Vector3Scale(d, R() + alt), 1'000'000);
        for (int n = 0; n < 1; ++n) spot.Tick();
        const float ceil = Ceil(d, alt);
        const char* today = put <= 0 ? "refused/lost" : bed > z + 0.5f ? "ABOVE the pour point" : (lid < NZ && z > (float)lid) ? "BELOW a roof" : "where poured";
        const bool a = z < bed, b = z < bed - 0.5f, c = z < bed - 1.0f;
        const bool over = lid < NZ && z >= (float)lid + 0.5f;
        const char* rule = z < bed - 1.0f ? "REFUSE under" : over ? "REFUSE over" : "accept";
        if (print)
            printf("PROBE | %-44s | point %.2f bed %.2f lid %s%.0f | real ceiling %s%.1f | put %.2f | today %-20s | zbed s0 %d s0.5 %d s1 %d | z>=lid+0.5 %d | RULE %s | bed-z %+.1f\n",
                   name, z, bed, lid < NZ ? "" : "none ", lid < NZ ? (float)lid : 0.0f, std::isnan(ceil) ? "open " : "", std::isnan(ceil) ? 0.0f : ceil - t.floorM,
                   (double)put * 1e-6, today, a, b, c, over, rule, bed - z), fflush(stdout);
    }
};
} // namespace

TEST(RoofProbe, Cases) {
    RoofProbe p;
    // a flat, dry site and a steep one: search over directions
    Vector3 flat{}, hill{};
    bool gotFlat = false, gotHill = false;
    for (int n = 0; n < 4000 && !(gotFlat && gotHill); ++n) {
        const Vector3 d = Vector3Normalize({ std::cos(n * 0.7f) * 0.3f, 1.0f, std::sin(n * 1.3f) * 0.3f + n * 0.00005f });
        const float e = p.Elev(d);
        if (e < 5.0f) continue;
        const s0terrain::Frame f = s0terrain::FrameAt(d);
        float lo = e, hi = e;
        for (int y = -6; y <= 6; y += 3)
            for (int x = -6; x <= 6; x += 3) {
                const float h = p.Elev(RoofProbe::Off(d, f, (float)x, (float)y, p.R()));
                lo = std::min(lo, h); hi = std::max(hi, h);
            }
        if (!gotFlat && hi - lo < 1.0f) { flat = d; gotFlat = true; }
        if (!gotHill && p.Elev(RoofProbe::Off(d, f, 16.0f, 0.0f, p.R())) - e > 6.0f && hi - lo < 6.0f) { hill = d; gotHill = true; }
    }
    ASSERT_TRUE(gotFlat && gotHill);
    auto at = [&](const s0terrain::Frame& f, float x, float y) { return RoofProbe::Off(f.up, f, x, y, p.R()); };
    { // open ground
        const s0terrain::Frame f = s0terrain::FrameAt(flat);
        const float fl = p.Floor(at(f, 0.5f, 0.5f), p.Elev(flat) + 10.0f);
        p.Pour("open flat ground", f, 0.5f, 0.5f, fl + 0.6f);
        // dug room: sphere 3 m, its top 7 m under the ground
        const float c = fl - 10.0f;
        for (float x = -1.5f; x <= 1.5f; x += 1.5f) p.Edit(at(f, x, 0.0f), c, 3.0f, true);
        p.Pour("dug room, middle", f, 0.5f, 0.5f, p.Floor(at(f, 0.5f, 0.5f), c) + 0.6f);
        p.Pour("dug room, near the wall (2.6 m north)", f, 0.5f, 2.6f, p.Floor(at(f, 0.5f, 2.6f), c) + 0.6f);
        p.Pour("on the ground above the dug room", f, 0.5f, 0.5f, fl + 0.6f);
        p.Clear();
        for (float a = fl; a > fl - 8.0f; a -= 1.0f) p.Edit(at(f, 0.5f, 0.5f), a, 1.5f, true);
        p.Pour("dug shaft open to sky, at its floor", f, 0.5f, 0.5f, p.Floor(at(f, 0.5f, 0.5f), fl - 4.0f) + 0.6f);
        p.Clear();
        // placed roof 3 m up over 7 x 7 m
        for (float x = -3.0f; x <= 3.0f; x += 1.0f)
            for (float y = -3.0f; y <= 3.0f; y += 1.0f) p.Edit(at(f, x + 0.5f, y + 0.5f), fl + 4.0f, 1.1f, false);
        p.Pour("placed roof: under it", f, 0.5f, 0.5f, fl + 0.6f);
        p.Pour("placed roof: on top of it", f, 0.5f, 0.5f, p.Floor(at(f, 0.5f, 0.5f), fl + 9.0f) + 0.6f);
        p.Clear();
    }
    { // tunnel under a hill: floor level with the mouth, east into the rise
        const s0terrain::Frame f = s0terrain::FrameAt(hill);
        const float g0 = p.Elev(hill);
        for (float x = 0.0f; x <= 20.0f; x += 1.0f) p.Edit(at(f, x - 4.0f, 0.5f), g0 + 0.5f, 2.0f, true);
        for (float x : { 0.5f, 4.5f, 8.5f, 12.5f }) {
            const float fl = p.Floor(at(f, x, 0.5f), g0 + 0.5f);
            char n[64];
            snprintf(n, sizeof n, "dug tunnel x %+.1f (cover %.1f m)", x, p.Elev(at(f, x, 0.5f)) - g0);
            p.Pour(n, f, x, 0.5f, fl + 0.6f);
            snprintf(n, sizeof n, "dug tunnel x %+.1f, at its side (1.6 m)", x);
            const float s = p.Floor(at(f, x, 2.1f), g0 + 0.5f);
            if (!std::isnan(s)) p.Pour(n, f, x, 2.1f, s + 0.6f);
        }
        const float top = p.Floor(at(f, 12.5f, 0.5f), p.Elev(at(f, 12.5f, 0.5f)) + 6.0f);
        p.Pour("on the hill above the dug tunnel", f, 12.5f, 0.5f, top + 0.6f);
        p.Clear();
    }
}

// Natural overhangs and caves of the home planet, found by scanning; then a dug entrance into a cave.
TEST(RoofProbe, Natural) {
    RoofProbe p;
    const RiverNetwork* net = p.field->rivers();
    ASSERT_TRUE(net);
    int overhangs = 0, caves = 0, scanned = 0, riverOver = 0;
    for (int n = 0; n < 20000 && (overhangs < 6 || caves < 2 || riverOver < 3); ++n) {
        const float u = std::fmod(n * 0.6180339f, 1.0f) * 2.0f - 1.0f, a = n * 2.399963f, r = std::sqrt(1.0f - u * u);
        Vector3 d{ r * std::cos(a), u, r * std::sin(a) };
        const float e = p.Elev(d);
        if (e < 3.0f) continue;
        const RiverNetwork::Hit hit = net->nearest(d, 60.0f);
        const bool river = hit.piece >= 0;
        if (++scanned % 500 == 0) { printf("PROBE ... scanned %d (overhangs %d caves %d)\n", scanned, overhangs, caves); fflush(stdout); }
        // from above: air under solid
        float top = NAN, under = NAN, floorA = NAN;
        for (float alt = e + 45.0f; alt > e - 30.0f; alt -= 0.5f) {
            const bool s = p.Solid(d, alt);
            if (std::isnan(top)) { if (s) top = alt; }
            else if (std::isnan(under)) { if (!s) under = alt; }
            else if (s) { floorA = alt; break; }
        }
        if (std::isnan(floorA) || under - floorA < 2.0f || top - under < 1.0f) continue;
        const Vector3 pt = Vector3Scale(d, p.R() + floorA + 1.0f);
        const bool isCave = p.field->densityNoCaves(pt, p.R() + floorA + 1.0f, e, nullptr) >= ISO_LEVEL;
        const s0terrain::Frame f = s0terrain::FrameAt(d);
        d = RoofProbe::Off(d, f, 0.5f, 0.5f, p.R()); // the column's middle
        const float fl = p.Floor(d, floorA + 1.0f);
        if (!std::isnan(fl) && std::isnan(p.Ceil(d, fl + 0.6f))) continue;
        if (std::isnan(fl)) continue;
        char name[96];
        if (!isCave && (overhangs < 6 || (river && riverOver < 3))) {
            snprintf(name, sizeof name, "natural overhang%s (roof %.1f m, air %.1f m)", river ? " by a river" : "", top - under, under - floorA);
            p.Pour(name, f, 0.5f, 0.5f, fl + 0.6f);
            ++overhangs; riverOver += river;
        } else if (isCave && caves < 2 && top - under >= 3.0f) {
            ++caves;
            snprintf(name, sizeof name, "natural cave %d (roof %.1f m)", caves, top - under);
            p.Pour(name, f, 0.5f, 0.5f, fl + 0.6f);
            // a dug entrance: a shaft 4 m east, from the sky to the cave floor's height, and a passage to the column
            for (float alt = top + 1.0f; alt > fl + 1.0f; alt -= 1.0f) p.Edit(RoofProbe::Off(f.up, f, 4.5f, 0.5f, p.R()), alt, 1.6f, true);
            for (float x = 4.0f; x >= 1.5f; x -= 0.5f) p.Edit(RoofProbe::Off(f.up, f, x + 0.5f, 0.5f, p.R()), fl + 1.5f, 1.6f, true);
            snprintf(name, sizeof name, "cave %d with dug entrance: cave floor", caves);
            p.Pour(name, f, 0.5f, 0.5f, fl + 0.6f);
            snprintf(name, sizeof name, "cave %d with dug entrance: foot of the shaft", caves);
            const float s = p.Floor(RoofProbe::Off(f.up, f, 4.5f, 0.5f, p.R()), fl + 2.0f);
            if (!std::isnan(s)) p.Pour(name, f, 4.5f, 0.5f, s + 0.6f);
            p.Clear();
            // a shaft straight down through the cave's roof
            for (float alt = top + 1.0f; alt > under - 1.0f; alt -= 1.0f) p.Edit(d, alt, 1.6f, true);
            snprintf(name, sizeof name, "cave %d, roof dug out over the point: cave floor", caves);
            p.Pour(name, f, 0.5f, 0.5f, fl + 0.6f);
            p.Clear();
        }
    }
    fflush(stdout);
    printf("PROBE scanned %d columns: overhangs %d (river %d), caves %d\n", scanned, overhangs, riverOver, caves);
}

// False refusals on natural open ground: the pour point is the bucket's (floor + 0.6) anywhere in a column.
TEST(RoofProbe, OpenGroundSlopes) {
    RoofProbe p;
    int total = 0, refused[4] = {}, steepN = 0, steepRef[4] = {}, after = 0, afterSteep = 0, moved = 0;
    for (int site = 0, n = 0; site < 12 && n < 4000; ++n) {
        const float u = std::fmod(n * 0.6180339f, 1.0f) * 2.0f - 1.0f, a = n * 2.399963f, r = std::sqrt(1.0f - u * u);
        Vector3 c{ r * std::cos(a), u, r * std::sin(a) };
        if (p.Elev(c) < 8.0f) continue;
        ++site;
        const s0terrain::Frame f = s0terrain::FrameAt(c);
        s0terrain::Rect rect;
        rect.frame = f;
        rect.i0 = rect.j0 = -8;
        rect.nx = rect.ny = 16;
        rect.floorM = std::floor(p.Elev(c)) - 48.0f;
        rect.nz = 128;
        s0terrain::Table t;
        std::string why;
        ASSERT_TRUE(s0terrain::SampleGround(*p.field, nullptr, rect, t, &why, nullptr, 1)) << why;
        for (int j = 2; j < 14; j += 2)
            for (int i = 2; i < 14; i += 2) {
                const float bed = (float)((double)t.bedUm[(size_t)j * 16 + i] * 1e-6);
                const float dzx = (float)((double)(t.bedUm[(size_t)j * 16 + i + 1] - t.bedUm[(size_t)j * 16 + i - 1]) * 0.5e-6);
                const float dzy = (float)((double)(t.bedUm[(size_t)(j + 1) * 16 + i] - t.bedUm[(size_t)(j - 1) * 16 + i]) * 0.5e-6);
                const bool steep = dzx * dzx + dzy * dzy > 1.0f; // over 45 degrees
                for (float fy : { 0.05f, 0.5f, 0.95f })
                    for (float fx : { 0.05f, 0.5f, 0.95f }) {
                        const Vector3 d = RoofProbe::Off(c, f, (float)(i - 8) + fx, (float)(j - 8) + fy, p.R());
                        const float g = p.Floor(d, t.floorM + bed + 6.0f);
                        if (std::isnan(g) || !std::isnan(p.Ceil(d, g + 0.6f))) continue; // open to the sky only
                        const float z = g + 0.6f - t.floorM;
                        ++total; steepN += steep;
                        {
                            auto column = [&](int ci, int cj, s0world::PourColumn& out) {
                                if (ci < 0 || cj < 0 || ci >= 16 || cj >= 16) return false;
                                const int lid = t.rock.lidK(ci, cj);
                                out = { (float)((double)t.bedUm[(size_t)cj * 16 + ci] * 1e-6), lid < t.rock.nz ? (float)lid : INFINITY };
                                return true;
                            };
                            const Vector3 from = Vector3Scale(d, p.R() + t.floorM + z);
                            auto clear = [&](int ci, int cj, float zt) {
                                const Vector3 to = Vector3Scale(RoofProbe::Off(c, f, (float)(ci - 8) + 0.5f, (float)(cj - 8) + 0.5f, p.R()), p.R() + t.floorM + zt);
                                const int n = std::max(1, (int)std::ceil(Vector3Distance(from, to) / 0.2f));
                                for (int k = 1; k <= n; ++k) {
                                    const Vector3 q = Vector3Lerp(from, to, (float)k / (float)n);
                                    if (p.Solid(Vector3Normalize(q), Vector3Length(q) - p.R())) return false;
                                }
                                return true;
                            };
                            int oi = 0, oj = 0;
                            if (!s0world::PickPourColumn((float)i + fx, (float)j + fy, z, column, clear, oi, oj)) { ++after; afterSteep += steep; }
                            else moved += oi != i || oj != j;
                        }
                        const float slack[4] = { 0.0f, 0.5f, 1.0f, 1.5f };
                        for (int k = 0; k < 4; ++k)
                            if (z < bed - slack[k]) { ++refused[k]; steepRef[k] += steep; }
                    }
            }
    }
    printf("PROBE open ground 3x3: %d refused of %d (%d steep), %d moved to a neighbour\n", after, total, afterSteep, moved);
    printf("PROBE open ground slack 1.5: %d refused (%d steep)\n", refused[3], steepRef[3]);
    printf("PROBE open ground: %d points (%d on >45 deg); z < bed refuses %d, z < bed-0.5 %d, z < bed-1 %d; of those steep %d %d %d\n",
           total, steepN, refused[0], refused[1], refused[2], steepRef[0], steepRef[1], steepRef[2]);
}
#endif
