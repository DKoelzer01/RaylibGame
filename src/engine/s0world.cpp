#include "s0world.h"
#include "envflag.h"
#include "fluid.h"
#include "waterfield.h"
#include "jobsystem.h"
#include "net.h"
#include "s0terrain.h"
#include "voxel.h"
#include "world.h"

#include <raymath.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <map>
#include <type_traits>
#include <utility>

namespace s0world {
namespace {

constexpr double kTickS = 0.025; // s0snap::kTickS, exact in double

// (#5804) The depth cap counts water under a window's floor (Site::countedUm) and takes and pours loaded columns itself.
// Until that is in s0sites, both are answered here: nothing is counted, and take and pour go to the window.
template <class S, class = void> struct HasCounted : std::false_type {};
template <class S> struct HasCounted<S, std::void_t<decltype(std::declval<const S&>().countedUm(0, 0))>> : std::true_type {};
template <class S> int64_t CountedUm(const S& s, int i, int j) {
    if constexpr (HasCounted<S>::value) return s.countedUm(i, j);
    else return 0;
}

int64_t SiteTake(s0sites::Site& s, int i, int j, int64_t um) {
    const int64_t got = s.takeUm(i, j, um);
    if (got >= 0 || !s.loaded(i, j)) return std::max<int64_t>(0, got);
    // Site has no mutable window: the Hybrid counts the take as an edit, which Site::ledger() reads, so mass stays exact
    return const_cast<swe::Hybrid*>(s.window())->takeUm(i - s.originX(), j - s.originY(), um);
}

int64_t SitePour(s0sites::Site& s, int i, int j, int64_t um) {
    const int64_t put = s.pourUm(i, j, um);
    if (put >= 0 || !s.loaded(i, j)) return std::max<int64_t>(0, put);
    return const_cast<swe::Hybrid*>(s.window())->pourUm(i - s.originX(), j - s.originY(), um);
}

} // namespace

Anchor AnchorAt(Vector3 local, float radius) {
    Anchor a;
    a.radius = radius;
    const s0terrain::Frame f = s0terrain::FrameAt(local); // the source's axes (s0source), so its columns are not mirrored
    a.up = f.up;
    a.east = f.east;
    a.north = f.north;
    return a;
}

// A region on its way. The job and pend share it; a dropped one is let go of and the job's result dies with it.
struct World::Pending {
    Job job;
    Region region;
    Anchor anchor;
    std::string why;
    uint64_t body = 0;
    Vector3 at{};
    bool ok = false;
    std::atomic<bool> done{ false };
};

World::World(Maker m, JobSystem* js) : make(std::move(m)), jobs(js) {}
World::~World() = default;

bool World::Place(const Own& r, Vector3 local, Point& out) {
    const float along = Vector3DotProduct(local, r.anchor.up);
    if (along <= 0) return false;
    out.x = Vector3DotProduct(local, r.anchor.east) / along * r.anchor.radius + 0.5f * (float)r.cfg.regionNx;
    out.y = Vector3DotProduct(local, r.anchor.north) / along * r.anchor.radius + 0.5f * (float)r.cfg.regionNy;
    out.z = Vector3Length(local) - r.floorRadius;
    return true;
}

// The player's region stays while the player is over it. Another one is taken only well inside (half a window, or a
// quarter of a small region), so that two that overlap do not take turns.
bool World::Choose(const Planetoid& body, Vector3 local, float radius) {
    auto over = [&](const Own& r, bool well) {
        Point p;
        if (r.body != body.id || r.anchor.radius != radius || !Place(r, local, p)) return false;
        const float mx = well ? (float)std::min(r.cfg.window / 2, r.cfg.regionNx / 4) : 0.0f;
        const float my = well ? (float)std::min(r.cfg.window / 2, r.cfg.regionNy / 4) : 0.0f;
        return p.x >= mx && p.y >= my && p.x < (float)r.cfg.regionNx - mx && p.y < (float)r.cfg.regionNy - my;
    };
    if (cur && over(*cur, false)) return true;
    cur = nullptr;
    for (auto& r : all)
        if (over(*r, true)) { cur = r.get(); break; }
    return cur != nullptr;
}

void World::StartRegion(const Planetoid& body, Vector3 local, float radius) {
    if (pend || !make) return;
    if (failed && failedBody == body.id && Vector3Distance(local, failedAt) < kRetryM) return;
    auto p = std::make_shared<Pending>();
    p->anchor = AnchorAt(local, radius);
    p->body = body.id;
    p->at = local;
    p->job = make(body, p->anchor);
    pend = p;
    if (!p->job) {
        p->why = "no source for this body";
        p->done.store(true);
    } else if (!jobs) {
        p->ok = p->job(p->region, p->why);
        p->done.store(true);
    } else {
        // background priority class for this job only: the site's own builds do count against WorldIdle()
        jobs->submit(1.0f, [p] {
            p->ok = p->job(p->region, p->why);
            p->done.store(true);
        }, true);
    }
}

void World::Poll() {
    if (!pend) return;
    if (!pend->done.load()) {
        // a job dropped unrun (JobSystem::clearQueued) let go of its Pending: make it again
        if (pend.use_count() == 1 && !pend->done.load()) pend.reset();
        return;
    }
    const std::shared_ptr<Pending> p = std::move(pend);
    const s0sites::Config& c = p->region.cfg;
    if (!p->ok || !p->region.source) {
        printf("s0: no water round here: %s\n", p->why.c_str());
        failed = true;
        failedBody = p->body;
        failedAt = p->at;
        return;
    }
    auto r = std::make_unique<Own>();
    r->body = p->body;
    r->anchor = p->anchor;
    r->floorRadius = p->region.floorRadius;
    r->cfg = c;
    r->source = p->region.source;
    static uint64_t serial = 0;
    r->tag = ++serial;
    r->site = std::make_unique<s0sites::Site>(c, p->region.source, jobs);
    all.push_back(std::move(r));
    failed = false;
}

void World::Publish(Own& r) {
    std::swap(r.prev, r.snap);
    s0spot::FillSnapshot(*r.site->window(), r.cfg.layers, r.snap, r.detailed);
}

void World::Refill(Own& r) {
    r.detailed = detail;
    s0spot::FillSnapshot(*r.site->window(), r.cfg.layers, r.snap, r.detailed);
    r.prev = r.snap;
}

// A new window is in: what has water, and both snapshots of it (prev must share the origin).
void World::Swapped(Own& r) {
    const s0sites::Site& s = *r.site;
    const swe::Hybrid& w = *s.window();
    r.seen = &w;
    r.seenX = s.originX();
    r.seenY = s.originY();
    const int W = r.cfg.window;
    r.s0 = s.sourceRateMm3s() > 0;
    for (int y = 0; y < W; y += 16)
        for (int x = 0; x < W; x += 16) {
            const uint32_t key = ((uint32_t)((r.seenY + y) / 16) << 16) | (uint32_t)((r.seenX + x) / 16);
            bool wet = r.wetTiles.count(key) != 0;
            for (int j = y; j < y + 16 && !wet; ++j)
                for (int i = x; i < x + 16 && !wet; ++i)
                    wet = w.columnWaterUm(i, j) > 0 || CountedUm(s, r.seenX + i, r.seenY + j) > 0;
            if (!wet) continue;
            r.wetTiles.insert(key);
            r.s0 = true;
        }
    Refill(r);
}

int World::Step(const Planetoid& body, Vector3 local, double simS) {
    if (gNetRole != NetRole::Offline) return 0;
    Poll();
    const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
    if (!pf) { cur = nullptr; return 0; }
    const bool near = Vector3Length(local) < pf->radius + pf->maxElevation + kCeilingM;
    if (!Choose(body, local, pf->radius)) {
        if (!near) return 0;
        StartRegion(body, local, pf->radius);
        if (!jobs) Poll();
        if (!Choose(body, local, pf->radius)) return 0;
    }
    Own& r = *cur;
    Point p{};
    Place(r, local, p);
    const int px = (int)std::floor(p.x), py = (int)std::floor(p.y);
    if (near) r.site->update(px, py);
    const swe::Hybrid* w = r.site->window();
    if (!w) return 0;
    if (w != r.seen || r.site->originX() != r.seenX || r.site->originY() != r.seenY) Swapped(r);
    else if (r.detailed != detail) Refill(r);
    r.covered = near && r.site->covers(px, py);

    r.owedS += simS;
    int n = 0;
    for (; r.owedS >= kTickS - 1e-9 && n < kMaxTicksPerFrame; ++n, r.owedS -= kTickS) {
        r.site->tick();
        Publish(r);
    }
    if (r.owedS >= kTickS - 1e-9) r.owedS = 0; // over the cap: the backlog is dropped
    return n;
}

World::Own* World::At(const Planetoid& body, Vector3 local, Point& out) const {
    if (gNetRole != NetRole::Offline || !cur || cur->body != body.id || !cur->s0 || !cur->covered) return nullptr;
    Own& r = *cur;
    // a window swapped in by this frame's update but not yet seen has no snapshot: Step sees it before anyone asks
    if (!Place(r, local, out) || !(out.z >= 0 && out.z < (float)r.cfg.layers)) return nullptr;
    if (!(out.x >= 0 && out.y >= 0) || !r.site->loaded((int)out.x, (int)out.y)) return nullptr;
    out.x -= (float)r.seenX;
    out.y -= (float)r.seenY;
    return &r;
}

bool World::Query(const Planetoid& body, Vector3 local, s0spot::Sample& out) const {
    Point p;
    const Own* r = At(body, local, p);
    if (!r) return false;
    const int i = (int)p.x, j = (int)p.y;
    const s0snap::Column& c = r->snap.at(i, j);
    const float counted = (float)CountedUm(*r->site, r->seenX + i, r->seenY + j) * 1e-6f;
    out = s0spot::Sample{};
    out.bedM = c.bedM - counted; // the true bed: counted water lies under the window's floor
    out.surfM = c.depthM > 0 ? c.surfM : counted > 0 ? c.bedM : NAN;
    out.heightM = p.z;
    out.underwater = p.z < out.surfM && p.z >= out.bedM; // false for a dry column (NaN)
    if (out.underwater && p.z >= c.bedM)
        out.velocity = Vector3Add(Vector3Scale(r->anchor.east, c.velX), Vector3Scale(r->anchor.north, c.velY));
    return true;
}

int64_t World::Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm) {
    Point p;
    Own* r = At(body, local, p);
    if (!r) return s0spot::kNotS0;
    std::vector<s0spot::Reachable> cols;
    s0spot::ReachColumns(*r->site->window(), p.x, p.y, p.z, reachM, r->snap.cellM, cols);
    int64_t got = 0;
    for (const s0spot::Reachable& c : cols) {
        const int64_t want = std::min(wantUm - got, c.um);
        if (want > 0) got += SiteTake(*r->site, r->seenX + c.i, r->seenY + c.j, want);
    }
    return got;
}

int64_t World::Takeable(const Planetoid& body, Vector3 local, float reachM) const {
    Point p;
    const Own* r = At(body, local, p);
    if (!r) return s0spot::kNotS0;
    std::vector<s0spot::Reachable> cols;
    s0spot::ReachColumns(*r->site->window(), p.x, p.y, p.z, reachM, r->snap.cellM, cols);
    int64_t um = 0;
    for (const s0spot::Reachable& c : cols) um += c.um;
    return um;
}

int64_t World::Pour(const Planetoid& body, Vector3 local, int64_t um) {
    Point p;
    Own* r = At(body, local, p);
    if (!r) return s0spot::kNotS0;
    return um > 0 ? SitePour(*r->site, r->seenX + (int)p.x, r->seenY + (int)p.y, um) : 0;
}

View World::view() const {
    View v;
    if (!cur || !cur->seen) return v;
    v.now = &cur->snap;
    v.prev = &cur->prev;
    v.originX = cur->seenX;
    v.originY = cur->seenY;
    v.anchor = cur->anchor;
    v.regionNx = cur->cfg.regionNx;
    v.regionNy = cur->cfg.regionNy;
    v.floorRadius = cur->floorRadius;
    return v;
}

bool World::Covering(const Planetoid& body, Cover& out) const {
    if (gNetRole != NetRole::Offline || !cur || cur->body != body.id || !cur->s0 || !cur->covered || !cur->seen) return false;
    const Own& r = *cur;
    out = { r.anchor, r.floorRadius, r.cfg.layers, r.cfg.regionNx, r.cfg.regionNy,
            std::max(0, r.seenX + 1), std::max(0, r.seenY + 1),
            std::min(r.cfg.regionNx, r.seenX + r.cfg.window - 1), std::min(r.cfg.regionNy, r.seenY + r.cfg.window - 1) };
    return true;
}

std::function<int(Vector3)> World::NewColumns(const Planetoid& body, uint64_t& tag) {
    Cover now;
    if (!Covering(body, now)) { handedTag = 0; return {}; }
    const Cover was = handedTag == cur->tag ? handed : Cover{};
    if (handedTag == cur->tag && was.x0 == now.x0 && was.y0 == now.y0 && was.x1 == now.x1 && was.y1 == now.y1) return {};
    handedTag = tag = cur->tag;
    handed = now;
    // the source's chunks are read where the old sim has water, and kept for the next cell
    auto chunks = std::make_shared<std::map<std::pair<int, int>, std::vector<s0sites::Column>>>();
    return [now, was, chunks, source = cur->source](Vector3 local) {
        const float along = Vector3DotProduct(local, now.anchor.up);
        if (along <= 0) return -1;
        const float z = Vector3Length(local) - now.floorRadius;
        const float x = Vector3DotProduct(local, now.anchor.east) / along * now.anchor.radius + 0.5f * (float)now.regionNx;
        const float y = Vector3DotProduct(local, now.anchor.north) / along * now.anchor.radius + 0.5f * (float)now.regionNy;
        if (!(z >= 0 && z < (float)now.layers && x >= (float)now.x0 && y >= (float)now.y0 && x < (float)now.x1 && y < (float)now.y1)) return -1;
        const int i = (int)x, j = (int)y;
        if (i >= was.x0 && i < was.x1 && j >= was.y0 && j < was.y1) return -1; // covered before: handed over then
        std::vector<s0sites::Column>& c = (*chunks)[{ i / s0sites::kChunk, j / s0sites::kChunk }];
        if (c.empty()) {
            c.resize((size_t)s0sites::kChunk * s0sites::kChunk);
            source->chunk(i / s0sites::kChunk, j / s0sites::kChunk, c.data());
        }
        if (c[(size_t)(j % s0sites::kChunk) * s0sites::kChunk + i % s0sites::kChunk].depthUm > 0) return -1;
        return j * now.regionNx + i;
    };
}

int64_t World::Receive(uint64_t tag, int key, double um) {
    for (auto& r : all) {
        if (r->tag != tag || !r->site->window()) continue;
        const int i = key % r->cfg.regionNx, j = key / r->cfg.regionNx;
        if (!r->site->loaded(i, j)) return 0;
        const double exact = um + r->carryUm;
        const int64_t want = (int64_t)exact;
        r->carryUm = exact - (double)want;
        return want > 0 ? SitePour(*r->site, i, j, want) : 0;
    }
    return 0;
}

const s0sites::Site* World::site() const { return cur ? cur->site.get() : nullptr; }

// ---- Game glue ----
namespace {
Maker gMaker;
std::unique_ptr<World> gWorld;
bool gDrawn = false;

// The old sim's water into the window (s0world.h): asks for the newly covered columns, pours what came back.
void HandOver(const Planetoid& body) {
    const double unitM3 = (double)WaterField::CellVolume() / 255.0;
    for (const Fluid::Handed& h : Fluid::TakeHandedOver()) {
        const double um = h.units * unitM3 * (double)s0spot::kUmPerM3;
        const int64_t put = gWorld->Receive(h.tag, h.column, um);
        // what the column had no room for (or a region gone since) goes back to the old sim, to the whole unit
        const long long back = std::llround((um - (double)put) / (unitM3 * (double)s0spot::kUmPerM3));
        if (back > 0)
            if (Planetoid* p = Planetoid::find(h.body)) Fluid::Pour(*p, h.at, (float)((back + 0.5) * unitM3));
    }
    uint64_t tag = 0;
    if (auto column = gWorld->NewColumns(body, tag)) Fluid::HandOver(body.id, tag, std::move(column));
}
} // namespace

void SetMaker(Maker make) {
    gMaker = std::move(make);
    gWorld.reset();
}

// Its own switch: s0terrain::Enabled() is the test spot's (RAYLIBGAME_WATER_S0_SPOT once #5894 is in).
static bool Enabled() {
    static const bool on = EnvFlag("RAYLIBGAME_WATER_S0");
    return on;
}

void Frame(const Planetoid* body, Vector3 local, double simS) {
    if (!body || !gMaker || !Enabled() || gNetRole != NetRole::Offline) return;
    if (!gWorld) gWorld = std::make_unique<World>(gMaker, &WorldJobs());
    gWorld->SetDetail(gDrawn);
    gWorld->Step(*body, local, simS);
    if (gDrawn) HandOver(*body);
}

void Reset() { gWorld.reset(); }

const World* Active() { return gWorld.get(); }

void SetDrawn(bool on) { gDrawn = on; }

bool CoverNow(const Planetoid& body, Cover& out) { return gDrawn && gWorld && gWorld->Covering(body, out); }

bool Query(const Planetoid& body, Vector3 local, s0spot::Sample& out) {
    return s0spot::Query(body, local, out) || (gWorld && gWorld->Query(body, local, out));
}

int64_t Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm) {
    const int64_t spot = s0spot::Take(body, local, reachM, wantUm);
    return spot != s0spot::kNotS0 || !gWorld ? spot : gWorld->Take(body, local, reachM, wantUm);
}

int64_t Takeable(const Planetoid& body, Vector3 local, float reachM) {
    const int64_t spot = s0spot::Takeable(body, local, reachM);
    return spot != s0spot::kNotS0 || !gWorld ? spot : gWorld->Takeable(body, local, reachM);
}

int64_t Pour(const Planetoid& body, Vector3 local, int64_t um) {
    const int64_t spot = s0spot::Pour(body, local, um);
    return spot != s0spot::kNotS0 || !gWorld ? spot : gWorld->Pour(body, local, um);
}

bool Underwater(Scene& world, Vector3 renderPoint) {
    if (s0spot::Underwater(world, renderPoint)) return true;
    if (!gWorld) return false;
    Planetoid* p = NearestPlanetoid(world, renderPoint);
    s0spot::Sample s;
    return p && s0world::Query(*p, p->toLocal(renderPoint), s) && s.underwater;
}

} // namespace s0world

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <thread>

namespace {

using s0sites::Column;
constexpr float kR = 60000.0f, kFloor = 60000.0f;
constexpr int kRegion = 512, kMid = kRegion / 2; // the player of the first region stands at column (kMid, kMid)

struct FnSource : s0sites::ColumnSource {
    std::function<Column(int, int)> f;
    explicit FnSource(std::function<Column(int, int)> fn) : f(std::move(fn)) {}
    void chunk(int cx, int cy, Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) out[j * s0sites::kChunk + i] = f(cx * s0sites::kChunk + i, cy * s0sites::kChunk + j);
    }
};

// ground 5 m over the floor; a lake with its bed at 2 m and 2 m of water over 20 x 20 columns round the middle
Column Lake(int i, int j) {
    Column c;
    const bool lake = i >= kMid - 10 && i < kMid + 10 && j >= kMid - 10 && j < kMid + 10;
    c.bedUm = lake ? 2000000 : 5000000;
    c.depthUm = lake ? 2000000 : 0;
    return c;
}

s0world::Maker MakerOf(std::function<Column(int, int)> fn, int* made = nullptr) {
    return [fn, made](const Planetoid&, const s0world::Anchor&) -> s0world::Job {
        if (made) ++*made;
        return [fn](s0world::Region& r, std::string&) {
            r.source = std::make_shared<FnSource>(fn);
            r.cfg.regionNx = r.cfg.regionNy = kRegion;
            r.cfg.layers = 16;
            r.cfg.window = 64;
            r.cfg.moveAt = 16;
            r.floorRadius = kFloor;
            return true;
        };
    };
}

// the body-local point over the middle of column (i, j) of the region anchored on +Y, z metres above its floor
Vector3 Over(int i, int j, float z) {
    const s0world::Anchor a = s0world::AnchorAt({ 0, 1, 0 }, kR);
    const Vector3 d = Vector3Add(Vector3Scale(a.up, kR), Vector3Add(Vector3Scale(a.east, (float)(i - kMid) + 0.5f),
                                                                    Vector3Scale(a.north, (float)(j - kMid) + 0.5f)));
    return Vector3Scale(Vector3Normalize(d), kFloor + z);
}
// where the player stands: exactly at the anchor first
Vector3 Player(int i, float z = 6.0f) { return i == kMid ? Vector3{ 0, kFloor + z, 0 } : Over(i, kMid, z); }

// a body with a planet's ground field (the constructor's own is an asteroid's, which S0 leaves to the old water)
struct HomeBody {
    Planetoid p;
    explicit HomeBody(const char* name = "s0w") : p(name, DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, kR) {
        p.field = std::make_shared<PlanetField>(42u, kR, false);
    }
};

} // namespace

// The planet's source (s0source) lays its columns out on s0terrain's axes; other axes here would mirror its ground.
TEST(S0World, TheAnchorsAxesAreTheSources) {
    const Vector3 dirs[] = { { 0, 1, 0 }, { 0, -1, 0 }, { 1, 0, 0 }, { 0, 0, -1 }, { 0.3f, 0.5f, 0.8f }, { 0.3f, 0.93f, -0.2f } };
    for (const Vector3& d : dirs) {
        const s0world::Anchor a = s0world::AnchorAt(Vector3Scale(d, kR), kR);
        const s0terrain::Frame f = s0terrain::FrameAt(d);
        EXPECT_NEAR(Vector3DotProduct(a.east, f.east), 1.0f, 1e-5f) << d.x << " " << d.y << " " << d.z;
        EXPECT_NEAR(Vector3DotProduct(a.north, f.north), 1.0f, 1e-5f) << d.x << " " << d.y << " " << d.z;
    }
}

// An asymmetric site: water only 10 to 20 columns east of the anchor, asked for on the source's own axes.
TEST(S0World, AnEasternPondIsEastOnTheSourcesAxes) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf([](int i, int j) {
        const bool pond = i >= kMid + 10 && i < kMid + 20 && j >= kMid - 3 && j < kMid + 3;
        Column c;
        c.bedUm = pond ? 2000000 : 5000000;
        c.depthUm = pond ? 2000000 : 0;
        return c;
    }));
    w.Step(a, Player(kMid), 0.0);
    const s0terrain::Frame f = s0terrain::FrameAt({ 0, 1, 0 });
    auto at = [&](float east) {
        const Vector3 d = Vector3Add(Vector3Scale(f.up, kR), Vector3Add(Vector3Scale(f.east, east), Vector3Scale(f.north, 0.5f)));
        return Vector3Scale(Vector3Normalize(d), kFloor + 3.0f);
    };
    s0spot::Sample s;
    ASSERT_TRUE(w.Query(a, at(15.5f), s));
    EXPECT_TRUE(s.underwater) << "the pond";
    EXPECT_FALSE(w.Query(a, at(-15.5f), s) && s.underwater) << "its mirror image is ground";
}

TEST(S0World, TheGameQueriesAnswerFromTheWindow) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    EXPECT_EQ(w.view().now, nullptr);
    w.Step(a, Player(kMid), 0.0);
    ASSERT_NE(w.view().now, nullptr);
    s0spot::Sample s;
    ASSERT_TRUE(w.Query(a, Over(kMid, kMid, 3.0f), s));
    EXPECT_TRUE(s.underwater);
    EXPECT_NEAR(s.surfM, 4.0f, 0.01f);
    ASSERT_TRUE(w.Query(a, Over(kMid, kMid, 4.5f), s));
    EXPECT_FALSE(s.underwater);
    ASSERT_TRUE(w.Query(a, Over(kMid + 20, kMid, 5.5f), s)) << "dry land of a window with water is S0's";
    EXPECT_FALSE(s.underwater);
    EXPECT_FALSE(w.Query(a, Over(kMid + 100, kMid, 3.0f), s)) << "outside the window";
    EXPECT_FALSE(w.Query(a, Over(kMid, kMid, -1.0f), s)) << "under the floor";
    EXPECT_FALSE(w.Query(a, Over(kMid, kMid, 20.0f), s)) << "over the top";
    HomeBody tb("s0other");
    Planetoid& b = tb.p;
    EXPECT_FALSE(w.Query(b, Over(kMid, kMid, 3.0f), s));
    EXPECT_EQ(w.Take(a, Over(kMid + 100, kMid, 3.0f), 2.5f, 1000), s0spot::kNotS0);
    EXPECT_EQ(w.Pour(a, Over(kMid + 100, kMid, 3.0f), 1000), s0spot::kNotS0);
}

TEST(S0World, TakeAndPourAreExact) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    ASSERT_NE(w.site(), nullptr);
    const s0sites::Site& site = *w.site();
    const int64_t had = site.totalUm();
    const Vector3 intake = Over(kMid, kMid, 4.5f);
    const int64_t could = w.Takeable(a, intake, 1.5f);
    EXPECT_GT(could, 3 * s0spot::kUmPerM3);
    EXPECT_EQ(w.Take(a, intake, 1.5f, 3 * s0spot::kUmPerM3), 3 * s0spot::kUmPerM3);
    EXPECT_EQ(site.totalUm(), had - 3 * s0spot::kUmPerM3);
    EXPECT_EQ(w.Pour(a, intake, 3 * s0spot::kUmPerM3), 3 * s0spot::kUmPerM3);
    EXPECT_EQ(site.totalUm(), had);
    EXPECT_EQ(w.Take(a, Over(kMid + 20, kMid, 5.5f), 1.5f, 1000), 0) << "dry ground is S0's, and dry";
    for (int t = 0; t < 20; ++t) w.Step(a, Player(kMid), 0.025);
    EXPECT_EQ(site.massErrorUm(), 0);
}

TEST(S0World, ALateFrameRunsAtMostTheCapAndPublishesEveryTick) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    EXPECT_EQ(w.Step(a, Player(kMid), 0.0), 0);
    ASSERT_NE(w.view().now, nullptr);
    EXPECT_EQ(w.Step(a, Player(kMid), 0.025), 1);
    EXPECT_EQ(w.Step(a, Player(kMid), 10.0), s0world::kMaxTicksPerFrame);
    EXPECT_EQ(w.Step(a, Player(kMid), 0.0), 0); // the backlog is gone
    EXPECT_EQ(w.view().now->tick, 3);
    EXPECT_EQ(w.view().prev->tick, 2);
}

TEST(S0World, TheWindowFollowsThePlayerAndADrainedLakeStaysS0s) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    ASSERT_NE(w.site(), nullptr);
    const s0sites::Site& site = *w.site();
    const int ox = w.view().originX;
    // empty the lake
    for (int j = kMid - 10; j < kMid + 10; ++j)
        for (int i = kMid - 10; i < kMid + 10; ++i) w.Take(a, Over(i, j, 3.0f), 1.5f, 100 * s0spot::kUmPerM3);
    ASSERT_EQ(site.totalUm(), 0);
    for (int x = kMid; x <= kMid + 120; x += 4) w.Step(a, Player(x), 0.025);
    EXPECT_GT(site.moves(), 2);
    EXPECT_NE(w.view().originX, ox);
    EXPECT_EQ(w.view().originX, site.originX());
    s0spot::Sample s;
    EXPECT_FALSE(w.Query(a, Player(kMid + 120), s)) << "this window never had water: the old water's";
    for (int x = kMid + 120; x >= kMid; x -= 4) w.Step(a, Player(x), 0.025);
    ASSERT_TRUE(w.Query(a, Over(kMid, kMid, 3.0f), s)) << "a drained lake is not the old water's again";
    EXPECT_FALSE(s.underwater);
    EXPECT_EQ(site.massErrorUm(), 0);
}

TEST(S0World, AWindowWithNoWaterIsTheOldWaters) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf([](int, int) { Column c; c.bedUm = 5000000; return c; }));
    w.Step(a, Player(kMid), 0.0);
    s0spot::Sample s;
    EXPECT_FALSE(w.Query(a, Player(kMid, 5.5f), s));
    EXPECT_EQ(w.Pour(a, Player(kMid, 5.5f), 1000), s0spot::kNotS0);
}

TEST(S0World, FastTravelFallsBackAndAFarPlayerGetsANewRegion) {
    HomeBody ta;
    Planetoid& a = ta.p;
    int made = 0;
    s0world::World w(MakerOf(Lake, &made));
    w.Step(a, Player(kMid), 0.0);
    const s0sites::Site* first = w.site();
    w.Step(a, Player(kMid, 20000.0f), 0.0); // high over the planet: nothing moves, the old water answers
    s0spot::Sample s;
    EXPECT_FALSE(w.Query(a, Over(kMid, kMid, 3.0f), s));
    w.Step(a, Over(kMid + 2000, kMid, 6.0f), 0.0); // far past the region
    EXPECT_EQ(made, 2);
    EXPECT_EQ(w.regions(), 2);
    EXPECT_NE(w.site(), first);
    w.Step(a, Player(kMid), 0.0);
    EXPECT_EQ(made, 2) << "back in the first region, with its water";
    EXPECT_EQ(w.site(), first);
    EXPECT_TRUE(w.Query(a, Over(kMid, kMid, 3.0f), s));
}

TEST(S0World, ARefusedRegionIsNotAskedForEveryFrame) {
    HomeBody ta;
    Planetoid& a = ta.p;
    int made = 0;
    s0world::World w([&](const Planetoid&, const s0world::Anchor&) -> s0world::Job { ++made; return nullptr; });
    for (int f = 0; f < 10; ++f) w.Step(a, Player(kMid), 0.025);
    EXPECT_EQ(made, 1);
    w.Step(a, Over(kMid + 600, kMid, 6.0f), 0.025);
    EXPECT_EQ(made, 2);
}

TEST(S0World, OnWorkersTheOldWaterAnswersUntilTheWindowIsIn) {
    HomeBody ta;
    Planetoid& a = ta.p;
    JobSystem js(2);
    s0world::World w(MakerOf(Lake), &js);
    s0spot::Sample s;
    EXPECT_FALSE(w.Query(a, Over(kMid, kMid, 3.0f), s));
    while (!w.view().now) { w.Step(a, Player(kMid), 0.0); std::this_thread::yield(); }
    EXPECT_TRUE(w.Query(a, Over(kMid, kMid, 3.0f), s));
    EXPECT_TRUE(s.underwater);
}

// A river 6 columns wide flowing west, 5 mm/m, over a 6 m step at column kMid into a pool: 1.5 m^3/s at 0.26 m depth.
Column FallRiver(int i, int j) {
    auto bed = [](int x) { return x >= kMid ? 9000000ll + (x - kMid) * 5000 : std::max(500000ll, 3000000ll + (x - kMid) * 5000); };
    Column c;
    if (j < kMid - 3 || j >= kMid + 3) { c.bedUm = bed(i) + 2000000; return c; }
    const bool pool = i >= kMid - 12 && i < kMid;
    c.bedUm = pool ? bed(kMid - 13) - 1000000 : bed(i);
    c.depthUm = pool ? 1260000 : 260000;
    c.flow = s0sites::Flow::West;
    c.widthMm = 6000;
    c.carvedUm = 2000000;
    c.slopeE6 = 5000;
    return c;
}

// m^3/s westward over the lip, and how many of the river's six lip columns have water
double LipFlow(const s0sites::Site& s, int& wet) {
    const swe::Hybrid& w = *s.window();
    double q = 0;
    wet = 0;
    for (int j = kMid - 3; j < kMid + 3; ++j) {
        const int x = kMid - s.originX(), y = j - s.originY(), b = w.boxAt(x, y);
        wet += w.columnWaterUm(x, y) > 0;
        if (b < 0) { q -= (double)(w.g.qxE9(x, y) + w.g.qxE9(x + 1, y)) * 0.5e-9; continue; }
        for (int k = 0; k < w.cells(b)->nz(); ++k) q -= (double)w.cells(b)->momentum(x - w.boxX(b), y - w.boxY(b), k, 0) * 1e-15;
    }
    return q;
}

// Planner 8235: a new window starts from the river's steady state (Site loads the generated depth and starts the flow), so
// the fall runs at the swap. The flow over the lip is printed as it goes, for how far from steady it starts.
TEST(S0World, ANewWindowsFallRunsFromTheSwap) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(FallRiver));
    w.Step(a, Player(kMid, 12.0f), 0.0);
    ASSERT_NE(w.site(), nullptr);
    const s0sites::Site& site = *w.site();
    int wet = 0;
    LipFlow(site, wet);
    EXPECT_EQ(wet, 6) << "the lip is wet over the river's width at the swap";
    EXPECT_GT(site.sourceRateMm3s(), 0);
    int tick = 0;
    for (int until : { 1, 40, 200, 400, 1200, 2400 }) {
        for (; tick < until; ++tick) w.Step(a, Player(kMid, 12.0f), 0.025);
        const double q = LipFlow(site, wet);
        std::printf("s0world fall: tick %d: %.3f m^3/s over the lip (source %.3f), %d of 6 lip columns wet, %zu drops\n", tick,
                    q, (double)site.sourceRateMm3s() * 1e-9, wet, w.view().now->drop.size());
        EXPECT_EQ(wet, 6) << tick;
        if (until >= 40) {
            EXPECT_GT(q, 0.75) << tick; // half the discharge
            EXPECT_FALSE(w.view().now->drop.empty()) << tick;
        }
    }
    EXPECT_EQ(site.massErrorUm(), 0);
}

// The hand-over from the old water: cover only once there is a window with water round the player, the columns it asks
// the old sim for are the covered and generated dry ones, each once, and what comes back goes in to the um.
TEST(S0World, TheOldWaterIsCoveredOnlyWhileTheWindowAnswers) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    s0world::Cover c;
    uint64_t tag = 0;
    EXPECT_FALSE(w.Covering(a, c)) << "no window yet: the old water stays";
    EXPECT_FALSE(w.NewColumns(a, tag));
    w.Step(a, Player(kMid), 0.0);
    ASSERT_TRUE(w.Covering(a, c)) << "covered from the step that brings the window in";
    EXPECT_EQ(c.x0, w.view().originX + 1);
    EXPECT_EQ(c.x1, w.view().originX + 63);
    const auto first = w.NewColumns(a, tag);
    ASSERT_TRUE(first);
    EXPECT_EQ(first(Over(kMid + 20, kMid, 5.5f)), kMid * kRegion + kMid + 20) << "dry ground: moves";
    EXPECT_EQ(first(Over(kMid, kMid, 3.0f)), -1) << "a generated lake's column: the old sim keeps it, hidden";
    EXPECT_EQ(first(Over(kMid + 100, kMid, 5.5f)), -1) << "outside the window";
    EXPECT_EQ(first(Over(kMid + 20, kMid, -1.0f)), -1) << "under the floor";
    EXPECT_EQ(first(Over(kMid + 20, kMid, 20.0f)), -1) << "over the top";
    EXPECT_FALSE(w.NewColumns(a, tag)) << "nothing new";

    const int64_t had = w.site()->totalUm();
    const int key = first(Over(kMid + 20, kMid, 5.5f));
    int64_t put = 0;
    for (int n = 0; n < 4; ++n) put += w.Receive(tag, key, 61.25); // fractions of a um are carried, not dropped
    EXPECT_EQ(put, 245);
    EXPECT_EQ(w.site()->totalUm(), had + 245);
    EXPECT_EQ(w.Receive(tag + 1000, key, 61.0), 0) << "no such region: the caller's to put back";
    EXPECT_EQ(w.Receive(tag, kMid * kRegion + kMid + 200, 61.0), 0) << "a column not loaded";

    for (int x = kMid; x <= kMid + 24; x += 4) w.Step(a, Player(x), 0.025);
    ASSERT_GT(w.view().originX, kMid - 32);
    const auto next = w.NewColumns(a, tag);
    ASSERT_TRUE(next);
    EXPECT_EQ(next(Over(kMid + 20, kMid, 5.5f)), -1) << "covered before";
    EXPECT_GE(next(Over(w.view().originX + 61, kMid, 5.5f)), 0) << "the columns the move brought in";

    w.Step(a, Player(kMid, 20000.0f), 0.0); // dropped: the old water is back
    EXPECT_FALSE(w.Covering(a, c));
    EXPECT_FALSE(w.NewColumns(a, tag));
    w.Step(a, Player(kMid), 0.0);
    ASSERT_TRUE(w.Covering(a, c));
    const auto again = w.NewColumns(a, tag);
    ASSERT_TRUE(again) << "covered again: what the old sim got meanwhile moves in";
    EXPECT_GE(again(Over(kMid + 20, kMid, 5.5f)), 0);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

// The snapshot without detail, into a buffer used tick after tick, against one built from nothing with all of it: every
// column, over pumps, pours that make 3D boxes, a dig and a window move. And the water is the same whichever is published.
TEST(S0World, TheLeanSnapshotIsTheFullOnesColumns) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World lean(MakerOf(Lake)), full(MakerOf(Lake));
    lean.SetDetail(false);
    s0snap::Snapshot again; // the full form into a buffer used before
    int boxes = 0, drops = 0, moved = 0;
    for (int t = 0; t < 120; ++t) {
        const int x = kMid + std::max(0, t - 60); // walks off after a second and a half: the window moves
        for (s0world::World* w : { &lean, &full }) {
            if (t > 0 && t % 7 == 0) w->Take(a, Over(kMid, kMid, 4.5f), 1.5f, 2 * s0spot::kUmPerM3);
            if (t % 11 == 3) w->Pour(a, Over(kMid + 14, kMid, 9.0f), 4 * s0spot::kUmPerM3);
            if (t == 30) { // a dig beside the lake, under the water's feet
                auto* h = const_cast<swe::Hybrid*>(w->site()->window());
                std::vector<swe::ColumnRock> dug;
                for (int i = kMid + 10; i < kMid + 18; ++i)
                    dug.push_back({ i - w->site()->originX(), kMid - w->site()->originY(), { { 0, 1000000 } } });
                ASSERT_GT(h->setColumns(dug).changed, 0);
            }
            w->Step(a, Player(x), 0.025);
        }
        ASSERT_NE(lean.site(), nullptr);
        const swe::Hybrid& water = *lean.site()->window();
        ASSERT_EQ(water.stateHash(), full.site()->window()->stateHash()) << t;
        s0snap::Snapshot fresh;
        s0spot::FillSnapshot(water, 16, fresh);
        s0spot::FillSnapshot(water, 16, again);
        const s0snap::Snapshot& got = *lean.view().now;
        ASSERT_EQ(got.tick, fresh.tick) << t;
        ASSERT_EQ(got.col.size(), fresh.col.size());
        auto same = [](float p, float q) { return p == q || (std::isnan(p) && std::isnan(q)); };
        for (const s0snap::Snapshot* s : { &got, (const s0snap::Snapshot*)&again, full.view().now }) {
            int off = 0;
            for (size_t q = 0; q < fresh.col.size(); ++q) {
                const s0snap::Column &p = s->col[q], &f = fresh.col[q];
                off += !(p.box == f.box && same(p.bedM, f.bedM) && same(p.surfM, f.surfM) && p.depthM == f.depthM &&
                         p.velX == f.velX && p.velY == f.velY);
            }
            ASSERT_EQ(off, 0) << "tick " << t;
            ASSERT_EQ(s->box.size(), fresh.box.size()) << t;
        }
        EXPECT_TRUE(got.air.empty() && got.drop.empty());
        for (const s0snap::Box3& b : got.box) EXPECT_TRUE(b.cells.empty());
        for (size_t b = 0; b < fresh.box.size(); ++b) {
            ASSERT_EQ(again.box[b].cells.size(), fresh.box[b].cells.size());
            int off = 0;
            for (size_t q = 0; q < fresh.box[b].cells.size(); ++q) {
                const s0snap::Cell &p = again.box[b].cells[q], &f = fresh.box[b].cells[q];
                off += !(p.fillM == f.fillM && p.shareM == f.shareM && p.velX == f.velX && p.velY == f.velY &&
                         p.velZ == f.velZ && p.flags == f.flags);
            }
            ASSERT_EQ(off, 0) << "tick " << t << " box " << b;
        }
        ASSERT_EQ(again.air.size(), fresh.air.size()) << t;
        ASSERT_EQ(again.drop.size(), fresh.drop.size()) << t;
        boxes += !fresh.box.empty();
        drops += !fresh.drop.empty();
        moved = lean.site()->moves();
    }
    EXPECT_GT(boxes, 0) << "no 3D box: nothing tested of them";
    EXPECT_GT(moved, 0);
    std::printf("s0world lean: %d ticks with boxes, %d with drops, %d window moves\n", boxes, drops, moved);
    // a drawer arrives: detail is there after the next step, without a tick
    lean.SetDetail(true);
    lean.Step(a, Player(kMid + 59), 0.0);
    ASSERT_EQ(lean.view().now->box.size(), full.view().now->box.size());
    for (const s0snap::Box3& b : lean.view().now->box) EXPECT_EQ(b.cells.size(), (size_t)b.nx * b.ny * b.nz);
}

TEST(S0World, OfflineOnly) {
    HomeBody ta;
    Planetoid& a = ta.p;
    int made = 0;
    s0world::World w(MakerOf(Lake, &made));
    const NetRole was = gNetRole;
    gNetRole = NetRole::Host;
    w.Step(a, Player(kMid), 0.025);
    gNetRole = was;
    EXPECT_EQ(made, 0);
    w.Step(a, Player(kMid), 0.0);
    gNetRole = NetRole::Host;
    s0spot::Sample s;
    EXPECT_FALSE(w.Query(a, Over(kMid, kMid, 3.0f), s));
    EXPECT_EQ(w.Take(a, Over(kMid, kMid, 4.5f), 1.5f, 1000), s0spot::kNotS0);
    gNetRole = was;
}
#endif
