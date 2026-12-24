#include "s0world.h"
#include "envflag.h"
#include "fluid.h"
#include "s0parts.h"
#include "waterfield.h"
#include "jobsystem.h"
#include "net.h"
#include "profiler.h"
#include "s0source.h"
#include "s0terrain.h"
#include "terraindeltas.h"
#include "utils/logger.h"
#include "voxel.h"
#include "world.h"

#include <raymath.h>
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <deque>
#include <map>
#include <thread>
#include <utility>

namespace s0world {
namespace {

constexpr double kTickS = 0.025; // s0snap::kTickS, exact in double
constexpr int kBlock = 4;           // (#5863) columns a side of one rescan: s0terrain's smallest rectangle
constexpr float kEditMarginM = 2.0f; // a stroke changes the density up to a lattice step past its radius
constexpr int kPartCells = 2000, kPartColumns = 8; // (#5863) a Step's budget for placed parts, as the spot's
constexpr int kPartColumnsFirst = 2000;            // before a region's first window: nothing there to push water in
// Lower than this under a column's bed is the old sim's (cave water). The slack keeps the old water lying on the ground,
// where the old voxel ground and the column's one bed differ, S0's.
constexpr float kBedSlackM = 0.5f;

bool Covers(const s0sites::Config& c, int ox, int oy, int px, int py) { // Site::covers for a published window
    const int W = c.window, m = W / 8;
    auto in = [&](int p, int o, int n) { return p >= o + (o > 0 ? m : 0) && p < o + W - (o + W < n ? m : 0); };
    return in(px, ox, c.regionNx) && in(py, oy, c.regionNy);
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

uint64_t Saved::key() const { return 0x53305741544552ull; } // the regions carry their body and seed

void Saved::io(s0save::Io& io) {
    auto v3 = [&](Vector3& v) { io.value(v.x); io.value(v.y); io.value(v.z); };
    regions.resize(io.count(regions.size(), 64));
    for (Stored& s : regions) {
        io.value(s.body); io.value(s.seed);
        v3(s.anchor.up); v3(s.anchor.east); v3(s.anchor.north); io.value(s.anchor.radius);
        io.value(s.regionNx); io.value(s.regionNy); io.value(s.current); io.value(s.um);
        io.list(s.words); io.list(s.wet);
    }
    refused.resize(io.count(refused.size(), 28));
    for (Back& b : refused) { io.value(b.body); v3(b.at); io.value(b.um); }
}

int64_t Saved::totalUm() const {
    int64_t um = 0;
    for (const Stored& s : regions) um += s.um;
    for (const Back& b : refused) um += b.um;
    return um;
}

uint64_t Saved::stateHash() const {
    std::vector<uint8_t> words;
    s0save::Io out(words);
    const_cast<Saved*>(this)->io(out); // saving changes nothing
    uint64_t h = 0xcbf29ce484222325ull;
    for (const uint8_t b : words) h = (h ^ b) * 0x100000001b3ull;
    return h;
}

// Applied in this order within a step, then by `who`: the same whatever order the calls came in.
struct World::Command {
    enum Kind : uint8_t { Edit, Return, Unhand, Receive, Pour, Tip, Scoop, Take };
    Kind kind = Edit;
    uint64_t who = 0;              // Receive: the column's key
    float x = 0, y = 0, z = 0;     // region columns and metres above the floor
    float reach = 0;
    int64_t um = 0;
    uint64_t body = 0;             // Receive: where the old water goes back to
    Vector3 at{};
    swe::RockOf what{};
    std::vector<swe::ColumnRock> cols;
};

// um: Take, Scoop: what was removed; Tip: what went in (all or 0); Pour, Return, Receive: what was NOT accepted, of sent
// (Unhand: 0).
struct World::Result {
    int kind = 0;
    uint64_t who = 0, body = 0;
    Vector3 at{};
    int64_t um = 0, sent = 0;
};

struct World::Shot {
    bool has = false;      // a window
    bool s0 = false;       // with water
    bool building = false; // another one on its way; this one runs until the swap
    bool stalled = false;  // this step skipped a tick to wait for a late build
    int ox = 0, oy = 0;
    uint64_t generation = 0;
    uint64_t ran = 0;      // window ticks run so far, over every window: held water expires by these
    s0snap::Snapshot water;
    std::vector<uint8_t> loaded;  // window * window
    std::vector<int64_t> counted; // window * window: um under the window's floors
    std::vector<int64_t> ground;  // window * window: Site::groundUm; empty without detail
    std::vector<Result> results;  // of the commands applied since the last snapshot
    struct Out { int i = 0, j = 0; int64_t units = 0; float zM = NAN; }; // (#6047) zM: the true bed; NaN: outside the window
    std::vector<Out> handed;      // the site's outbox, collected at this snapshot
};

// Runs inside the step (or on the main thread through withIdleSim). Owns all it reads.
struct World::Sim {
    using Command = World::Command;
    using Snapshot = World::Shot;

    s0sites::Config cfg;
    std::unique_ptr<s0sites::Site> site;
    int px = 0, py = 0;     // the player's column
    bool near = false, detail = true;
    bool ticked = false;    // this step ran tick()
    bool stalled = false;   // a late build made this step's window wait (Site::overdue)
    std::set<uint32_t> wetTiles; // 16 x 16 columns that ever had water: a drained lake stays S0's, and dry
    const swe::Hybrid* seen = nullptr;
    int seenX = 0, seenY = 0;
    s0spot::TrickleBand band; // of the snapshots this publishes
    bool s0 = false;
    int builds = -1;          // the site's moves() + rebuilds() at `generation`
    uint64_t generation = 0;
    uint64_t ran = 0;         // the window's own tickNo starts at 0 again after a move with no overlap
    std::vector<Result> results;

    void update() {
        if (near || site->building()) site->update(px, py);
    }

    void apply(const Command& c) {
        Result res{ (int)c.kind, c.who, c.body, c.at, 0, c.um };
        if (c.kind == Command::Pour || c.kind == Command::Return) res.at = { c.x, c.y, 0 }; // region columns
        const int i = (int)c.x, j = (int)c.y;
        switch (c.kind) {
        case Command::Edit: site->setColumns(c.what, c.cols); return;
        case Command::Unhand: // (#6047) c.um is whole packets
            site->returnHandOff({ i, j, c.um / s0sites::kHandUm * s0sites::kHandUnits });
            res.um = 0;
            break;
        case Command::Return:
        case Command::Receive:
        case Command::Pour: res.um = c.um - std::max<int64_t>(0, site->pourUm(i, j, c.um)); break;
        case Command::Tip: {
            const int64_t put = std::max<int64_t>(0, site->pourUm(i, j, c.um));
            if (put < c.um && put > 0) site->takeUm(i, j, put);
            res.um = put < c.um ? 0 : c.um;
            break;
        }
        case Command::Scoop:
        case Command::Take: {
            const swe::Hybrid* w = site->window();
            if (!w) break;
            const int ox = site->originX(), oy = site->originY();
            std::vector<s0spot::Reachable> cols;
            s0spot::ReachColumns(*w, c.x - (float)ox, c.y - (float)oy, c.z, c.reach, w->g.config().cellMm * 1e-3f, cols);
            if (c.kind == Command::Scoop) {
                int64_t could = 0;
                for (const s0spot::Reachable& r : cols) could += r.um;
                if (could < c.um) break;
            }
            for (const s0spot::Reachable& r : cols) {
                const int64_t want = std::min(c.um - res.um, r.um);
                if (want > 0) res.um += std::max<int64_t>(0, site->takeUm(ox + r.i, oy + r.j, want));
            }
            break;
        }
        }
        results.push_back(res);
    }

    void tick(JobSystem&) { // the Site has its pool already
        PROFILE_SCOPE("s0: tick");
        ticked = true;
        update();
        const bool did = site->tick(); // none while overdue
        stalled |= site->window() && !did;
        ran += did;
    }

    // A new window is in: does it have water
    void swapped() {
        const s0sites::Site& s = *site;
        const swe::Hybrid& w = *s.window();
        seen = &w;
        seenX = s.originX();
        seenY = s.originY();
        const int W = cfg.window;
        s0 = s.sourceRateMm3s() > 0;
        for (int y = 0; y < W; y += 16)
            for (int x = 0; x < W; x += 16) {
                const uint32_t key = ((uint32_t)((seenY + y) / 16) << 16) | (uint32_t)((seenX + x) / 16);
                bool wet = wetTiles.count(key) != 0;
                for (int j = y; j < y + 16 && !wet; ++j)
                    for (int i = x; i < x + 16 && !wet; ++i)
                        wet = w.columnWaterUm(i, j) > 0 || s.countedUm(seenX + i, seenY + j) > 0;
                if (!wet) continue;
                wetTiles.insert(key);
                s0 = true;
            }
    }

    void snapshot(Shot& out) {
        PROFILE_SCOPE("s0: snapshot");
        if (!ticked) update(); // a step of no ticks: the first window, or the one being built
        out.stalled = stalled;
        out.ran = ran;
        ticked = stalled = false;
        const s0sites::Site& s = *site;
        const swe::Hybrid* w = s.window();
        out.building = s.building();
        out.has = w != nullptr;
        out.results.swap(results);
        results.clear();
        out.handed.clear();
        if (!w) {
            out.s0 = false;
            return;
        }
        if (w != seen || s.originX() != seenX || s.originY() != seenY) swapped();
        if (s.moves() + s.rebuilds() != builds) {
            static std::atomic<uint64_t> serial{ 0 }; // over all regions and Worlds
            builds = s.moves() + s.rebuilds();
            generation = ++serial;
        }
        out.generation = generation;
        out.s0 = s0;
        out.ox = seenX;
        out.oy = seenY;
        s0spot::FillSnapshot(*w, cfg.layers, out.water, detail, &band, seenX, seenY);
        const int W = cfg.window;
        out.loaded.resize((size_t)W * W);
        out.counted.resize((size_t)W * W);
        out.ground.resize(detail ? (size_t)W * W : 0);
        for (int j = 0; j < W; ++j)
            for (int i = 0; i < W; ++i) {
                out.loaded[(size_t)j * W + i] = s.loaded(seenX + i, seenY + j);
                out.counted[(size_t)j * W + i] = s.countedUm(seenX + i, seenY + j);
                if (detail) out.ground[(size_t)j * W + i] = s.groundUm(seenX + i, seenY + j);
            }
        for (const s0sites::HandOff& h : site->takeHandOff()) { // (#6047)
            const int i = h.i - seenX, j = h.j - seenY;
            const bool in = i >= 0 && j >= 0 && i < W && j < W && out.loaded[(size_t)j * W + i];
            out.handed.push_back({ h.i, h.j, h.units, in ? out.water.at(i, j).bedM - (float)out.counted[(size_t)j * W + i] * 1e-6f : NAN });
        }
    }
};

struct World::Own {
    struct Back { int64_t um = 0; int x = 0, y = 0; }; // a refused pour and its column
    struct Hand { // water taken for a Take or a Scoop
        int64_t held = 0;
        bool waiting = false;
        float x = 0, y = 0, z = 0;
        uint64_t used = 0; // the tick of the last call
    };
    uint64_t body = 0;
    uint64_t netId = 0; // the body's, for the save
    uint32_t seed = 0;
    Anchor anchor;
    float floorRadius = 0;
    s0sites::Config cfg;
    std::shared_ptr<const s0sites::ColumnSource> source;
    std::unique_ptr<s0async::StepRunner<Sim>> run;
    s0parts::Tracker parts; // (#5863) placed blocks and parts on their way to the site
    bool primed = false;    // they are all in: the first window may be asked for
    uint64_t tag = 0;
    int64_t outUm = 0;  // (#6047) placed in the old sim at the window's edge and not come back
    std::set<std::pair<int, int>> outAt; // the columns it was placed in
    uint64_t backAt = 0; // the window tick of the next look for water that ran back
    std::vector<uint8_t> had; // (#6079) regionNx * regionNy: in the loaded save, or covered since
    double carryUm = 0; // fraction of a um of the old water not yet poured
    double owedS = 0;
    int px = 0, py = 0;
    bool near = false, inflight = false, detailed = true;
    std::vector<Command> edits;
    std::deque<std::pair<int, int>> dirty; // (#5863) blocks to rescan, oldest first: (column / kBlock) east, north
    std::map<std::pair<int, uint64_t>, Command> queued; // one a kind and `who`
    std::map<std::pair<int, uint64_t>, Hand> hands;     // (Command::Take or Scoop, who)
    std::map<uint64_t, Back> returned;                  // refused pours, by who
    struct Tipped { bool done = false; int64_t um = 0, sent = 0; int x = 0, y = 0; }; // a Tip: um went in, of sent
    std::map<uint64_t, Tipped> tips;                    // by who, until the bucket asks
    int64_t pouring = 0;                                // um of pour commands queued or in flight

    const Shot* pub = nullptr; // the runner's latest(), a plain read for queries
    const Shot* shot() const { return pub; }
    void queuePour(Command::Kind kind, uint64_t who, float x, float y, int64_t um, uint64_t back = 0, Vector3 at = {}) {
        Command& c = queued[{ kind, who }];
        c.kind = kind; c.who = who; c.x = x; c.y = y; c.um += um; c.body = back; c.at = at;
        pouring += um;
    }
};

// A region on its way. The job and pend share it; a dropped one is let go of and the job's result dies with it.
struct World::Pending {
    Job job;
    Region region;
    Anchor anchor;
    std::string why;
    uint64_t body = 0;
    uint64_t netId = 0;
    uint32_t seed = 0;
    std::unique_ptr<Stored> from; // a saved region on its way back (a copy: kept holds it until the site has the water)
    Vector3 at{};
    bool ok = false;
    std::atomic<bool> done{ false };
};

World::World(Maker m, JobSystem* js) : make(std::move(m)), jobs(js) {
    if (!jobs) own = std::make_unique<JobSystem>(1);
}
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

// The one the player was in at the save first; any of this body's that holds `local`, to its edge.
int World::Kept(const Planetoid& body, Vector3 local, float radius) const {
    int found = -1;
    for (size_t k = 0; k < kept.regions.size(); ++k) {
        const Stored& s = kept.regions[k];
        if (s.body != body.netId || s.seed != body.seed || s.anchor.radius != radius) continue;
        const float along = Vector3DotProduct(local, s.anchor.up);
        if (along <= 0) continue;
        const float x = Vector3DotProduct(local, s.anchor.east) / along * radius + 0.5f * (float)s.regionNx;
        const float y = Vector3DotProduct(local, s.anchor.north) / along * radius + 0.5f * (float)s.regionNy;
        if (!(x >= 0 && y >= 0 && x < (float)s.regionNx && y < (float)s.regionNy)) continue;
        if (s.current) return (int)k;
        if (found < 0) found = (int)k;
    }
    return found;
}

void World::StartRegion(const Planetoid& body, Vector3 local, float radius) {
    if (pend || !make) return;
    if (failed && failedBody == body.id && Vector3Distance(local, failedAt) < kRetryM) return;
    auto p = std::make_shared<Pending>();
    early.clear(); // the job reads the edits of this moment
    const int k = Kept(body, local, radius);
    if (k >= 0) p->from = std::make_unique<Stored>(kept.regions[(size_t)k]);
    p->anchor = p->from ? p->from->anchor : AnchorAt(local, radius);
    p->body = body.id;
    p->netId = body.netId;
    p->seed = body.seed;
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
    r->netId = p->netId;
    r->seed = p->seed;
    r->anchor = p->anchor;
    r->floorRadius = p->region.floorRadius;
    r->cfg = c;
    r->source = p->region.source;
    static uint64_t serial = 0;
    r->tag = ++serial;
    auto sim = std::make_unique<Sim>();
    sim->cfg = c;
    sim->site = std::make_unique<s0sites::Site>(c, p->region.source, jobs);
    r->had.assign((size_t)c.regionNx * c.regionNy, 0);
    if (const Stored* from = p->from.get()) { // the water before the first update()
        s0save::Io io(from->words.data(), from->words.size());
        if (c.regionNx == from->regionNx && c.regionNy == from->regionNy) sim->site->saveIo(io);
        else io.fail();
        if (io.ok() && io.remaining() == 0 && sim->site->savedTotalUm() == from->um) {
            sim->wetTiles.insert(from->wet.begin(), from->wet.end());
            r->had = sim->site->storedColumns(); // before the first update()
        } else {
            printf("s0: a saved region does not fit, it fills as new (%lld um lost)\n", (long long)from->um);
            sim->site = std::make_unique<s0sites::Site>(c, p->region.source, jobs);
        }
        const auto it = std::find_if(kept.regions.begin(), kept.regions.end(), [&](const Stored& s) {
            return s.body == from->body && s.seed == from->seed && Vector3Equals(s.anchor.up, from->anchor.up);
        });
        if (it != kept.regions.end()) kept.regions.erase(it);
        if (!cur) cur = r.get(); // it stays the player's up to its edge, as before the save; one taken meanwhile keeps them
    }
    r->run = std::make_unique<s0async::StepRunner<Sim>>(jobs ? *jobs : *own, std::move(sim));
    for (const Stroke& s : early)
        if (s.body == r->body) Mark(*r, s.at, s.radius);
    early.clear();
    all.push_back(std::move(r));
    failed = false;
}

// (#5863) What was placed or removed since the last call, as this region's columns: at most maxColumns of them.
std::vector<swe::ColumnRock> World::PartColumns(const Planetoid& body, Own& r, int maxColumns) {
    PROFILE_SCOPE("s0: placed parts");
    r.parts.Read(body.plots.get(), [&r](Vector3 l, int& i, int& j, int64_t& zUm) {
        Point p;
        if (!Place(r, l, p) || !(p.x >= 0 && p.y >= 0 && p.x < (float)r.cfg.regionNx && p.y < (float)r.cfg.regionNy &&
                                 p.z >= 0 && p.z < (float)r.cfg.layers)) return false;
        i = (int)p.x;
        j = (int)p.y;
        zUm = std::llround((double)p.z * 1e6);
        return true;
    }, kPartCells);
    return r.parts.Next(maxColumns);
}

void World::CancelBucket(const Own* keep) {
    for (auto& r : all) {
        if (r.get() == keep) continue;
        for (auto it = r->queued.begin(); it != r->queued.end();) {
            const auto [kind, who] = it->first;
            if (kind == Command::Scoop) r->hands[it->first].waiting = false; // answers 0: nothing taken
            else if (kind == Command::Tip) r->tips[who].done = true;          // answers 0: refused
            else { ++it; continue; }
            it = r->queued.erase(it);
        }
    }
}

void World::Submit(Own& r, int ticks) {
    const bool building = r.shot() && r.shot()->building;
    r.run->withIdleSim([&](Sim& sim) {
        // pinned swaps: a build on its way stays where it was asked from, and swaps in even if left behind. Else the site
        // needs the player as he is, to hold at the window's edge and to drop a build left behind
        if (!building || !r.cfg.pinSwap) {
            sim.px = r.px;
            sim.py = r.py;
            sim.near = r.near;
        }
        sim.detail = detail;
    });
    r.detailed = detail;
    std::vector<s0async::StepRunner<Sim>::Stamped> cmds;
    if (ticks > 0) { // commands apply before a tick
        const uint64_t at = r.run->nextTick();
        for (Command& c : r.edits) cmds.push_back({ at, std::move(c) });
        for (auto& [key, c] : r.queued) cmds.push_back({ at, std::move(c) });
        r.edits.clear();
        r.queued.clear();
    }
    r.run->submit(ticks, std::move(cmds));
    r.inflight = true;
}

void World::Collect(Own& r, bool wait) {
    if (!r.inflight) return;
    if (wait) r.run->wait();
    else if (!r.run->poll()) return;
    r.inflight = false;
    r.pub = r.run->latest();
    if (r.pub->stalled) ++nBehind;
    Results(r, r.pub->results);
    std::map<std::pair<int, int>, std::vector<s0sites::Column>> chunks; // for columns outside the window
    for (const Shot::Out& o : r.pub->handed) { // (#6047)
        float z = o.zM;
        if (!std::isfinite(z)) { // outside the window: the source's ground
            std::vector<s0sites::Column>& chunk = chunks[{ o.i / s0sites::kChunk, o.j / s0sites::kChunk }];
            if (chunk.empty()) {
                chunk.resize((size_t)s0sites::kChunk * s0sites::kChunk);
                r.source->chunk(o.i / s0sites::kChunk, o.j / s0sites::kChunk, chunk.data());
            }
            z = (float)chunk[(size_t)(o.j % s0sites::kChunk) * s0sites::kChunk + o.i % s0sites::kChunk].bedUm * 1e-6f;
        }
        const Anchor& a = r.anchor;
        const Vector3 dir = Vector3Add(Vector3Scale(a.up, a.radius),
                                       Vector3Add(Vector3Scale(a.east, (float)o.i + 0.5f - 0.5f * (float)r.cfg.regionNx),
                                                  Vector3Scale(a.north, (float)o.j + 0.5f - 0.5f * (float)r.cfg.regionNy)));
        flights[++lastTicket] = { r.tag, r.body, o.i, o.j, Vector3Scale(Vector3Normalize(dir), r.floorRadius + z), o.units };
    }
    // water nobody came for goes back where it was taken
    const uint64_t now = r.pub->ran; // window ticks: a late build must not expire anything
    for (auto it = r.hands.begin(); it != r.hands.end();) {
        Own::Hand& h = it->second;
        if (h.waiting || now - h.used <= kExpireTicks) { ++it; continue; }
        if (h.held > 0) r.queuePour(Command::Return, it->first.second, h.x, h.y, h.held);
        it = r.hands.erase(it);
    }
}

// Waits for the step in flight and, with steps of no ticks, for the first window. A later build is not waited for: until
// the swap the old window is the site's state.
void World::Settle(Own& r) {
    Collect(r, true);
    while (r.shot() && r.shot()->building && !r.shot()->has) {
        Submit(r, 0);
        Collect(r, true);
        std::this_thread::yield(); // the build is another job
    }
}

void World::Wait() {
    for (auto& r : all) Settle(*r);
}

void World::Flush(const std::function<void(Own&, Sim&)>& fn) {
    for (auto& r : all) {
        // a first window takes minutes to settle and holds no water yet: a save does not wait for it
        Collect(*r, true);
        if (r->shot() && r->shot()->has) Settle(*r);
        if (gOwedWater) gOwedWater(*this); // queued in its region before that region's commands are applied below
        for (auto& [key, h] : r->hands)
            if (h.held > 0) r->queuePour(Command::Return, key.second, h.x, h.y, h.held);
        r->hands.clear(); // a take or scoop not applied yet is dropped: its caller asks again
        // applied at once: a save must not move the sim clock
        r->run->withIdleSim([&](Sim& sim) {
            for (const Command& c : r->edits) sim.apply(c);
            for (const auto& [key, c] : r->queued)
                if (c.kind != Command::Take && c.kind != Command::Scoop) sim.apply(c);
            r->edits.clear();
            r->queued.clear();
            Results(*r, sim.results);
            sim.results.clear();
            // (#6047) collected from the outbox and not taken for the old sim yet: the save holds it in the outbox
            for (auto it = flights.begin(); it != flights.end();) {
                const Flight& f = it->second;
                if (f.tag != r->tag || f.taken) { ++it; continue; }
                sim.site->returnHandOff({ f.i, f.j, f.units });
                it = flights.erase(it);
            }
            // a refused or cancelled tip the bucket has not heard of yet: the save has the empty bucket, so the water is
            // written like a refused pour, and the bucket hears that it went in
            for (auto& [who, t] : r->tips) {
                if (t.um >= t.sent) continue;
                Own::Back& b = r->returned[who];
                b.um += t.sent;
                b.x = t.x;
                b.y = t.y;
                t.um = t.sent;
            }
            // refused pours go into the nearest columns that take them: the save holds only the sites
            for (auto it = r->returned.begin(); it != r->returned.end();) {
                Own::Back& b = it->second;
                for (int d = 0; d < r->cfg.window && b.um > 0; ++d)
                    for (int j = -d; j <= d && b.um > 0; ++j)
                        for (int i = -d; i <= d && b.um > 0; i += std::abs(j) == d ? 1 : 2 * d)
                            b.um -= std::max<int64_t>(0, sim.site->pourUm(b.x + i, b.y + j, b.um));
                if (b.um > 0) ++it; else it = r->returned.erase(it);
            }
            fn(*r, sim);
        });
    }
}

void World::ForSave(const std::function<void(uint64_t, s0sites::Site&)>& fn) {
    Flush([&](Own& r, Sim& sim) { fn(r.body, *sim.site); });
}

void World::Save(Saved& out) {
    out.regions = kept.regions;
    out.refused = kept.refused;
    for (Stored& s : out.regions)
        if (cur) s.current = 0;
    Flush([&](Own& r, Sim& sim) {
        Stored s;
        s.body = r.netId;
        s.seed = r.seed;
        s.anchor = r.anchor;
        s.regionNx = r.cfg.regionNx;
        s.regionNy = r.cfg.regionNy;
        s.current = &r == cur;
        s0save::Io io(s.words);
        sim.site->saveIo(io);
        s.um = sim.site->savedTotalUm();
        s.wet.assign(sim.wetTiles.begin(), sim.wetTiles.end());
        out.regions.push_back(std::move(s));
    });
    for (const Refused& f : refused) // (a body gone since takes its water with it)
        if (const Planetoid* p = Planetoid::find(f.body)) out.refused.push_back({ p->netId, f.at, f.um });
}

void World::Restore(Saved in) {
    if (all.empty() && !pend) kept = std::move(in);
}

void World::Results(Own& r, const std::vector<Result>& results) {
    for (const Result& res : results) {
        switch (res.kind) {
        case Command::Take:
        case Command::Scoop: {
            Own::Hand& h = r.hands[{ res.kind, res.who }];
            h.held += res.um;
            h.waiting = false;
            break;
        }
        case Command::Tip: {
            Own::Tipped& t = r.tips[res.who];
            t.done = true;
            t.um = res.um;
            break;
        }
        case Command::Return:
        case Command::Pour:
            r.pouring -= res.sent;
            if (res.um > 0) {
                Own::Back& b = r.returned[res.who];
                b.um += res.um;
                b.x = (int)res.at.x;
                b.y = (int)res.at.y;
            }
            break;
        case Command::Receive:
            r.pouring -= res.sent;
            if (res.um > 0) refused.push_back({ res.body, res.at, res.um });
            break;
        case Command::Unhand: r.pouring -= res.sent; break;
        }
    }
}

void World::Leave() {
    cur = nullptr;
    CancelBucket(nullptr);
}

bool World::GiveBack(uint64_t body, Vector3 at, int64_t um) {
    static uint64_t serial = 1ull << 63; // a `who` of its own: no pump's or bucket's
    for (auto& r : all) {
        Point p;
        if (r->body != body || !Place(*r, at, p) || !(p.x >= 0 && p.y >= 0 && p.x < (float)r->cfg.regionNx && p.y < (float)r->cfg.regionNy)) continue;
        Collect(*r, true);
        bool has = false; // of overlapping regions, one that holds the column
        r->run->withIdleSim([&](Sim& sim) { has = sim.site->pourUm((int)p.x, (int)p.y, 0) >= 0; });
        if (!has) continue;
        r->queuePour(Command::Return, ++serial, p.x, p.y, um);
        return true;
    }
    return false;
}

int World::Step(const Planetoid& body, Vector3 local, double simS) {
    if (gNetRole != NetRole::Offline) return 0;
    Poll();
    for (auto& r : all) Collect(*r, false);
    for (auto it = kept.refused.begin(); it != kept.refused.end();) { // its body has a runtime id again
        if (it->body != body.netId) { ++it; continue; }
        refused.push_back({ body.id, it->at, it->um });
        it = kept.refused.erase(it);
    }
    const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
    if (!pf) { Leave(); return 0; }
    ScanEdited(body, *pf);
    const bool near = Vector3Length(local) < pf->radius + pf->maxElevation + kCeilingM;
    if (!Choose(body, local, pf->radius)) {
        CancelBucket(nullptr);
        if (!near) return 0;
        StartRegion(body, local, pf->radius);
        if (!jobs) Poll();
        if (!Choose(body, local, pf->radius)) return 0;
    }
    CancelBucket(cur); // only the player's region steps: a bucket queued elsewhere would wait for ever
    Own& r = *cur;
    Point p{};
    Place(r, local, p);
    r.px = (int)std::floor(p.x);
    r.py = (int)std::floor(p.y);
    r.near = near;
    // Before the first window: the site has every part when the source's ground, or a loaded save's water, arrives in it.
    if (!r.primed) {
        const std::vector<swe::ColumnRock> cols = PartColumns(body, r, kPartColumnsFirst);
        if (!cols.empty()) r.run->withIdleSim([&](Sim& sim) { sim.site->setColumns(swe::RockOf::Parts, cols); });
        if (!r.parts.Idle()) return 0;
        r.primed = true;
    }

    const Shot* s = r.shot();
    const bool has = s && s->has, building = s && s->building;
    r.owedS += simS;
    const int due = (int)std::min((r.owedS + 1e-9) / kTickS, 1e6);
    if (r.inflight) { // the worker is behind: nothing is queued, the water's time slows
        if (due > 0 && has) ++nBehind;
        r.owedS = std::min(r.owedS, kMaxTicksPerFrame * kTickS);
        return 0;
    }
    // no tick before the first window; without a pool the build is inside the tick
    const int n = has || !jobs ? std::min(due, kMaxTicksPerFrame) : 0;
    r.owedS -= n * kTickS;
    if (r.owedS >= kTickS - 1e-9) r.owedS = 0; // over the cap or not ticking: the backlog is dropped
    if (n > 0 || !has || r.detailed != detail) {
        if (n > 0) { // commands go in with a tick
            std::vector<swe::ColumnRock> cols = PartColumns(body, r, kPartColumns);
            if (!cols.empty()) {
                Command c;
                c.what = swe::RockOf::Parts;
                c.cols = std::move(cols);
                r.edits.push_back(std::move(c));
            }
        }
        Submit(r, n);
        if (!jobs) Collect(r, true);
    }
    return n;
}

World::Own* World::At(const Planetoid& body, Vector3 local, Point& out) const {
    if (gNetRole != NetRole::Offline || !cur || cur->body != body.id) return nullptr;
    Own& r = *cur;
    const Shot* s = r.shot();
    if (!s || !s->has || !s->s0 || !r.near || !Covers(r.cfg, s->ox, s->oy, r.px, r.py)) return nullptr;
    if (!Place(r, local, out) || !(out.z >= 0 && out.z < (float)r.cfg.layers)) return nullptr;
    if (!(out.x >= 0 && out.y >= 0)) return nullptr;
    const int i = (int)out.x - s->ox, j = (int)out.y - s->oy, W = r.cfg.window;
    if (i < 0 || j < 0 || i >= W || j >= W || !s->loaded[(size_t)j * W + i]) return nullptr;
    return &r;
}

bool World::Query(const Planetoid& body, Vector3 local, s0spot::Sample& out) const {
    Point p;
    const Own* r = At(body, local, p);
    if (!r) return false;
    const Shot& s = *r->shot();
    const int i = (int)p.x - s.ox, j = (int)p.y - s.oy;
    const s0snap::Column& c = s.water.at(i, j);
    const float counted = (float)s.counted[(size_t)j * r->cfg.window + i] * 1e-6f;
    out = s0spot::Sample{};
    out.bedM = c.bedM - counted; // the true bed: counted water lies under the window's floor
    out.surfM = c.depthM > 0 ? c.surfM : counted > 0 ? c.bedM : NAN;
    if (p.z < out.bedM - kBedSlackM) return false; // S0 has no layers below its bed yet
    out.heightM = p.z;
    out.underwater = p.z < out.surfM && p.z >= out.bedM; // false for a dry column (NaN)
    if (out.underwater && p.z >= c.bedM)
        out.velocity = Vector3Add(Vector3Scale(r->anchor.east, c.velX), Vector3Scale(r->anchor.north, c.velY));
    return true;
}

int64_t World::Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm, uint64_t who) {
    Point p;
    Own* r = At(body, local, p);
    if (!r) return s0spot::kNotS0;
    Own::Hand& h = r->hands[{ Command::Take, who }];
    const int64_t got = std::clamp<int64_t>(wantUm, 0, h.held);
    h.held -= got;
    h.x = p.x; h.y = p.y; h.z = p.z;
    h.used = r->shot()->ran;
    if (!h.waiting && wantUm > h.held) {
        Command c;
        c.kind = Command::Take; c.who = who; c.x = p.x; c.y = p.y; c.z = p.z; c.reach = reachM;
        c.um = wantUm - h.held;
        r->queued[{ Command::Take, who }] = c;
        h.waiting = true;
    }
    return got;
}

int64_t World::Scoop(const Planetoid& body, Vector3 local, float reachM, int64_t um, uint64_t who) {
    for (auto& r : all) { // decided or on its way: wherever the player has gone since
        const auto it = r->hands.find({ Command::Scoop, who });
        if (it == r->hands.end()) continue;
        if (it->second.waiting) return kPending;
        const int64_t got = it->second.held;
        r->hands.erase(it);
        return got;
    }
    Point p;
    Own* r = At(body, local, p);
    if (!r) return s0spot::kNotS0;
    Own::Hand& h = r->hands[{ Command::Scoop, who }];
    h.x = p.x; h.y = p.y; h.z = p.z;
    h.used = r->shot()->ran;
    h.waiting = true;
    Command c;
    c.kind = Command::Scoop; c.who = who; c.x = p.x; c.y = p.y; c.z = p.z; c.reach = reachM; c.um = um;
    r->queued[{ Command::Scoop, who }] = c;
    return kPending;
}

int64_t World::Pour(const Planetoid& body, Vector3 local, int64_t um, uint64_t who) {
    Point p;
    Own* r = At(body, local, p);
    if (!r) return s0spot::kNotS0;
    if (um <= 0) return 0;
    r->queuePour(Command::Pour, who, p.x, p.y, um);
    int64_t back = 0;
    if (const auto it = r->returned.find(who); it != r->returned.end()) {
        back = std::min(it->second.um, um);
        if ((it->second.um -= back) == 0) r->returned.erase(it);
    }
    return um - back;
}

int64_t World::Tip(const Planetoid& body, Vector3 local, int64_t um, uint64_t who) {
    for (auto& r : all) {
        const auto it = r->tips.find(who);
        if (it == r->tips.end()) continue;
        if (!it->second.done) return kPending;
        const int64_t put = it->second.um;
        r->tips.erase(it);
        return put;
    }
    Point p;
    Own* r = At(body, local, p);
    if (!r) return s0spot::kNotS0;
    Command c;
    c.kind = Command::Tip; c.who = who; c.x = p.x; c.y = p.y; c.um = um;
    r->queued[{ Command::Tip, who }] = c;
    r->tips[who] = { false, 0, um, (int)p.x, (int)p.y };
    return kPending;
}

void World::SetColumns(const Planetoid& body, swe::RockOf what, const std::vector<swe::ColumnRock>& cols) {
    if (gNetRole != NetRole::Offline || !cur || cur->body != body.id || cols.empty()) return;
    Command c;
    c.what = what;
    c.cols = cols;
    cur->edits.push_back(std::move(c));
}

void World::Mark(Own& r, Vector3 local, float radius) {
    Point p;
    const float reach = radius + kEditMarginM;
    if (!Place(r, local, p) || p.z - reach > (float)r.cfg.layers || p.z + reach < 0) return;
    const int nx = r.cfg.regionNx / kBlock, ny = r.cfg.regionNy / kBlock;
    auto block = [](float v) { return (int)std::floor(v / (float)kBlock); };
    if (!(p.x + reach >= 0 && p.y + reach >= 0 && p.x - reach < (float)r.cfg.regionNx && p.y - reach < (float)r.cfg.regionNy)) return;
    for (int by = std::max(0, block(p.y - reach)); by <= std::min(ny - 1, block(p.y + reach)); ++by)
        for (int bx = std::max(0, block(p.x - reach)); bx <= std::min(nx - 1, block(p.x + reach)); ++bx) {
            const std::pair<int, int> b{ bx, by };
            if (std::find(r.dirty.begin(), r.dirty.end(), b) == r.dirty.end()) r.dirty.push_back(b);
        }
}

void World::TerrainEdited(const Planetoid& body, Vector3 local, float radius) {
    if (gNetRole != NetRole::Offline) return;
    for (auto& r : all)
        if (r->body == body.id) Mark(*r, local, radius);
    if (pend && pend->body == body.id) early.push_back({ body.id, local, radius });
}

int World::waitingBlocks() const {
    int n = 0;
    for (const auto& r : all) n += (int)r->dirty.size();
    return n;
}

// The player's region first. One block a Step, also while a step is in flight: a slow worker then gets more blocks in one
// tick, so which tick gets a block can depend on the pool (single player only).
void World::ScanEdited(const Planetoid& body, const PlanetField& field) {
    Own* r = cur && cur->body == body.id && !cur->dirty.empty() ? cur : nullptr;
    for (auto& o : all)
        if (!r && o->body == body.id && !o->dirty.empty()) r = o.get();
    if (!r) return;
    PROFILE_SCOPE("s0: edited columns");
    const auto [bx, by] = r->dirty.front();
    r->dirty.pop_front();
    s0terrain::Rect rect;
    rect.frame = { r->anchor.up, r->anchor.east, r->anchor.north };
    rect.i0 = bx * kBlock - r->cfg.regionNx / 2;
    rect.j0 = by * kBlock - r->cfg.regionNy / 2;
    rect.nx = rect.ny = kBlock;
    rect.floorM = r->floorRadius - field.radius;
    rect.nz = r->cfg.layers;
    s0terrain::Table t;
    std::string why;
    if (!s0terrain::SampleGround(field, body.edits.get(), rect, t, &why, nullptr, 1)) return;
    constexpr int64_t kLayerUm = 1000000;
    Command c;
    c.what = swe::RockOf::Ground;
    for (int j = 0; j < kBlock; ++j)
        for (int i = 0; i < kBlock; ++i) {
            const int64_t bed = t.bedUm[(size_t)j * kBlock + i];
            swe::ColumnRock col{ bx * kBlock + i, by * kBlock + j, { { 0, bed } } };
            for (int k = (int)(bed / kLayerUm) + 1; k < t.nz; ++k)
                if (t.rock.solid(i, j, k)) col.solid.push_back({ k * kLayerUm, (k + 1) * kLayerUm });
            c.cols.push_back(std::move(col));
        }
    r->edits.push_back(std::move(c));
}

int64_t World::heldUm() const {
    int64_t um = 0;
    for (const auto& r : all) {
        um += r->pouring;
        for (const auto& [key, h] : r->hands) um += h.held;
        for (const auto& [who, back] : r->returned) um += back.um;
    }
    for (const Refused& f : refused) um += f.um;
    for (const Saved::Back& b : kept.refused) um += b.um;
    for (const auto& [ticket, f] : flights) um += f.units / s0sites::kHandUnits * s0sites::kHandUm;
    return um;
}

std::vector<Refused> World::TakeRefused() { return std::exchange(refused, {}); }

View World::view() const {
    View v;
    if (!cur || !cur->shot() || !cur->shot()->has) return v;
    const Shot& s = *cur->shot();
    const Shot* before = cur->run->previous();
    v.now = &s.water;
    v.prev = before && before->has && before->ox == s.ox && before->oy == s.oy && before->generation == s.generation ? &before->water : &s.water;
    v.originX = s.ox;
    v.originY = s.oy;
    v.anchor = cur->anchor;
    v.regionNx = cur->cfg.regionNx;
    v.regionNy = cur->cfg.regionNy;
    v.floorRadius = cur->floorRadius;
    v.window = cur->cfg.window;
    v.layers = cur->cfg.layers;
    v.generation = s.generation;
    v.loaded = &s.loaded;
    v.counted = &s.counted;
    v.groundUm = &s.ground;
    return v;
}

bool World::Covering(const Planetoid& body, Cover& out) const {
    if (gNetRole != NetRole::Offline || !cur || cur->body != body.id) return false;
    const Own& r = *cur;
    const Shot* s = r.shot();
    if (!s || !s->has || !s->s0 || !r.near || !Covers(r.cfg, s->ox, s->oy, r.px, r.py)) return false;
    out = { r.anchor, r.floorRadius, r.cfg.layers, r.cfg.regionNx, r.cfg.regionNy,
            std::max(0, s->ox + 1), std::max(0, s->oy + 1),
            std::min(r.cfg.regionNx, s->ox + r.cfg.window - 1), std::min(r.cfg.regionNy, s->oy + r.cfg.window - 1) };
    return true;
}

std::function<int(Vector3)> World::NewColumns(const Planetoid& body, uint64_t& tag) {
    Cover now;
    if (!Covering(body, now)) { handedTag = 0; return {}; }
    const Cover was = handedTag == cur->tag ? handed : Cover{};
    if (handedTag == cur->tag && was.x0 == now.x0 && was.y0 == now.y0 && was.x1 == now.x1 && was.y1 == now.y1) return {};
    handedTag = tag = cur->tag;
    handed = now;
    return Columns(now, was, nullptr);
}

std::function<int(Vector3)> World::Columns(const Cover& now, const Cover& was, std::shared_ptr<const std::set<int>> only) const {
    const Shot& s = *cur->shot();
    const int W = cur->cfg.window, ox = s.ox, oy = s.oy;
    auto beds = std::make_shared<std::vector<float>>((size_t)W * W); // the true beds, edits in (Query's)
    auto held = std::make_shared<std::vector<uint8_t>>((size_t)W * W); // (#6079) S0's copy is the truth there
    for (int j = 0; j < W; ++j)
        for (int i = 0; i < W; ++i) {
            const size_t q = (size_t)j * W + i;
            (*beds)[q] = s.water.at(i, j).bedM - (float)s.counted[q] * 1e-6f;
            const int x = ox + i, y = oy + j;
            (*held)[q] = s.water.at(i, j).depthM > 0 || s.counted[q] > 0;
            if (x < 0 || y < 0 || x >= now.regionNx || y >= now.regionNy) continue;
            uint8_t& had = cur->had[(size_t)y * now.regionNx + x];
            (*held)[q] |= had;
            if (x >= now.x0 && y >= now.y0 && x < now.x1 && y < now.y1) had = 1; // covered from here on
        }
    // the source's chunks are read where the old sim has water, and kept for the next cell
    auto chunks = std::make_shared<std::map<std::pair<int, int>, std::vector<s0sites::Column>>>();
    return [now, was, only, chunks, beds, held, W, ox, oy, source = cur->source](Vector3 local) {
        const float along = Vector3DotProduct(local, now.anchor.up);
        if (along <= 0) return -1;
        const float z = Vector3Length(local) - now.floorRadius;
        const float x = Vector3DotProduct(local, now.anchor.east) / along * now.anchor.radius + 0.5f * (float)now.regionNx;
        const float y = Vector3DotProduct(local, now.anchor.north) / along * now.anchor.radius + 0.5f * (float)now.regionNy;
        if (!(z >= 0 && z < (float)now.layers && x >= (float)now.x0 && y >= (float)now.y0 && x < (float)now.x1 && y < (float)now.y1)) return -1;
        const int i = (int)x, j = (int)y;
        if (i >= was.x0 && i < was.x1 && j >= was.y0 && j < was.y1) return -1; // covered before: handed over then
        if (only && !only->count(j * now.regionNx + i)) return -1;
        if (z < (*beds)[(size_t)(j - oy) * W + (i - ox)] - kBedSlackM) return -1; // cave water stays: Query asks the old sim
        std::vector<s0sites::Column>& c = (*chunks)[{ i / s0sites::kChunk, j / s0sites::kChunk }];
        if (c.empty()) {
            c.resize((size_t)s0sites::kChunk * s0sites::kChunk);
            source->chunk(i / s0sites::kChunk, j / s0sites::kChunk, c.data());
        }
        if (c[(size_t)(j % s0sites::kChunk) * s0sites::kChunk + i % s0sites::kChunk].depthUm > 0) return -1;
        const int key = j * now.regionNx + i;
        // (#6047) not for a run-back (`only`): those columns are covered already, their copy went when they were covered
        return !only && (*held)[(size_t)(j - oy) * W + (i - ox)] ? key | kOldCopy : key;
    };
}

void World::Unhand(Own& r, const Flight& f, int64_t units) {
    const int64_t um = units / s0sites::kHandUnits * s0sites::kHandUm;
    if (um > 0) r.queuePour(Command::Unhand, (uint64_t)(f.j * r.cfg.regionNx + f.i), (float)f.i, (float)f.j, um);
}

std::vector<Outflow> World::TakeOutflow() {
    std::vector<Outflow> out;
    for (auto it = flights.begin(); it != flights.end();) {
        Flight& f = it->second;
        if (f.taken) { ++it; continue; }
        Cover now;
        const Planetoid* body = Planetoid::find(f.body);
        if (body && Covering(*body, now) && cur->tag == f.tag && f.i >= now.x0 && f.i < now.x1 && f.j >= now.y0 && f.j < now.y1) {
            // the window moved over it: S0's again (what it has no room for goes to the old water)
            cur->queuePour(Command::Receive, (uint64_t)(f.j * cur->cfg.regionNx + f.i), (float)f.i, (float)f.j,
                           f.units / s0sites::kHandUnits * s0sites::kHandUm, f.body, f.at);
            it = flights.erase(it);
            continue;
        }
        f.taken = true;
        out.push_back({ it->first, f.body, f.at, f.units });
        ++it;
    }
    return out;
}

void World::Delivered(uint64_t ticket, int64_t units) {
    if (ticket == backTicket) { backTicket = 0; return; }
    const auto it = flights.find(ticket);
    if (it == flights.end()) return;
    const Flight f = it->second;
    flights.erase(it);
    units = std::clamp<int64_t>(units, 0, f.units);
    for (auto& r : all) {
        if (r->tag != f.tag) continue;
        Unhand(*r, f, f.units - units);
        if (units > 0) {
            r->outUm += units / s0sites::kHandUnits * s0sites::kHandUm;
            r->outAt.insert({ f.i, f.j });
        }
    }
}

BackFlow World::NewBackFlow(const Planetoid& body) {
    BackFlow out;
    Cover now;
    if (backTicket || !Covering(body, now)) return out;
    Own& r = *cur;
    const uint64_t ran = r.shot()->ran;
    if (r.outUm < s0sites::kHandUm || ran < r.backAt) return out;
    r.backAt = ran + kBackTicks;
    auto near = std::make_shared<std::set<int>>();
    for (const auto& [i, j] : r.outAt)
        for (int y = std::max(now.y0, j - kBackBand); y < std::min(now.y1, j + kBackBand + 1); ++y)
            for (int x = std::max(now.x0, i - kBackBand); x < std::min(now.x1, i + kBackBand + 1); ++x) near->insert(y * now.regionNx + x);
    if (near->empty()) return out;
    out.tag = r.tag;
    out.ticket = backTicket = ++lastTicket;
    out.units = r.outUm / s0sites::kHandUm * s0sites::kHandUnits;
    out.column = Columns(now, Cover{}, std::move(near));
    return out;
}

int64_t World::Receive(uint64_t tag, int key, double um, uint64_t body, Vector3 at) {
    if (key & kOldCopy) {
        const int64_t whole = (int64_t)std::ceil(um); // all of it dealt with: nothing goes back to the old sim
        // (#6047) flood water the old sim holds is no copy: taken on up to what was delivered and has not come back
        for (auto& r : all) {
            if (r->tag != tag || r->outUm <= 0) continue;
            const int64_t real = std::min(whole, r->outUm);
            return whole - real + Receive(tag, key & ~kOldCopy, (double)real, body, at);
        }
        return whole;
    }
    for (auto& r : all) {
        const Shot* s = r->shot();
        if (r->tag != tag || !s || !s->has) continue;
        const int i = key % r->cfg.regionNx, j = key / r->cfg.regionNx, W = r->cfg.window;
        if (i < s->ox || j < s->oy || i >= s->ox + W || j >= s->oy + W || !s->loaded[(size_t)(j - s->oy) * W + (i - s->ox)]) return 0;
        const double exact = um + r->carryUm;
        const int64_t want = (int64_t)exact;
        r->carryUm = exact - (double)want;
        if (want > 0) r->queuePour(Command::Receive, (uint64_t)key, (float)i, (float)j, want, body, at);
        r->outUm = std::max<int64_t>(0, r->outUm - want); // (#6047) old water come back, by either way
        return want;
    }
    return 0;
}

const s0sites::Site* World::site() const {
    const s0sites::Site* out = nullptr;
    if (cur) cur->run->withIdleSim([&](Sim& sim) { out = sim.site.get(); });
    return out;
}

// ---- Game glue ----
namespace {
Maker gMaker;
std::unique_ptr<World> gWorld;
bool gDrawn = false;
bool gWorldSetting = false; // the world in play (SetWorldSetting)

// (#5739) The sidecar, s0save::gHost. A loaded file waits here for the World; without one (S0 off) the file stays.
std::unique_ptr<Saved> gLoaded;

s0save::Site* SaveCurrent() {
    static Saved out;
    if (!gWorld) return nullptr;
    out = Saved{};
    // (#6047) Fluid::Save has run: what the old sim placed or gave up is in it or queued here; what is still queued there
    // is not, so it goes back to S0
    for (const Fluid::Delivery& d : Fluid::CancelDeliveries()) gWorld->Delivered(d.ticket, d.units);
    for (const Fluid::Delivery& d : Fluid::TakeDelivered()) gWorld->Delivered(d.ticket, d.units);
    const double unitUm = (double)WaterField::CellVolume() / 255.0 * (double)s0spot::kUmPerM3;
    for (const Fluid::Handed& h : Fluid::TakeHandedOver()) {
        const double um = h.units * unitUm;
        const int64_t left = std::llround(um - (double)gWorld->Receive(h.tag, h.column, um, h.body, h.at));
        if (left > 0) gWorld->GiveBack(h.body, h.at, left);
    }
    gWorld->Save(out);
    return out.regions.empty() && out.refused.empty() ? nullptr : &out;
}
void SaveLoaded() {
    gLoaded = std::make_unique<Saved>();
    const std::string path = s0save::PathFor(WorldSavePath());
    const s0save::Result res = s0save::Load(path, *gLoaded);
    if (res == s0save::Result::Ok) return;
    if (res != s0save::Result::NoFile) LOG_ERROR("World", "%s: the S0 water was refused, it fills as new\n", path.c_str());
    gLoaded.reset();
}
void SaveUnloaded() {
    gWorld.reset();
    gLoaded.reset();
}
const bool gHooked = [] {
    s0save::gHost = { SaveCurrent, SaveLoaded, SaveUnloaded };
    return true;
}();

// (#6047) Flood water from the window's edge into the old sim, and the acks of what it placed.
void Outflows() {
    for (const Fluid::Delivery& d : Fluid::TakeDelivered()) gWorld->Delivered(d.ticket, d.units);
    for (const s0world::Outflow& o : gWorld->TakeOutflow()) {
        if (Planetoid::find(o.body)) Fluid::Deliver(o.body, o.ticket, o.at, o.units, (int)s0sites::kHandUnits);
        else gWorld->Delivered(o.ticket, 0);
    }
}

// The old sim's water into the window (s0world.h): asks for the newly covered columns, pours what came back.
void HandOver(const Planetoid& body) {
    const double unitM3 = (double)WaterField::CellVolume() / 255.0;
    // what a column had no room for (or a region gone since) goes back to the old sim, to the whole unit
    auto giveBack = [&](uint64_t id, Vector3 at, double um) {
        const long long back = std::llround(um / (unitM3 * (double)s0spot::kUmPerM3));
        if (back > 0)
            if (Planetoid* p = Planetoid::find(id)) Fluid::Pour(*p, at, (float)((back + 0.5) * unitM3));
    };
    for (const Refused& f : gWorld->TakeRefused()) giveBack(f.body, f.at, (double)f.um);
    for (const Fluid::Handed& h : Fluid::TakeHandedOver()) {
        const double um = h.units * unitM3 * (double)s0spot::kUmPerM3;
        giveBack(h.body, h.at, um - (double)gWorld->Receive(h.tag, h.column, um, h.body, h.at));
    }
    if (BackFlow back = gWorld->NewBackFlow(body); back.column)
        Fluid::HandOver(body.id, back.tag, std::move(back.column), (int)s0sites::kHandUnits, back.units, back.ticket);
    uint64_t tag = 0;
    if (auto column = gWorld->NewColumns(body, tag)) Fluid::HandOver(body.id, tag, std::move(column));
}
} // namespace

Maker PlanetMaker() {
    return [](const Planetoid& body, const Anchor& a) -> Job {
        auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field); // main thread: take what the job reads
        if (!pf || pf->moon || pf->sandbox) return {};
        return [pf, edits = body.edits, a](Region& out, std::string& why) {
            // the anchor's axes are s0terrain::FrameAt's (AnchorAt), which FitRegion takes from the same direction
            const s0source::Region reg = s0source::FitRegion(*pf, a.up, kPlanetRegion, kPlanetRegion);
            out.source = s0source::Make(pf, edits, reg, &why);
            out.cfg = reg.config();
            // (#6047) flood water at the window's edge goes to the old water; its packet is exact in 0.25 m cells only
            out.cfg.handOff = WaterField::CellSize() == 0.25f;
            out.floorRadius = pf->radius + reg.floorM;
            return out.source != nullptr;
        };
    };
}

void SetMaker(Maker make) {
    gMaker = std::move(make);
    gWorld.reset();
}

void SetWorldSetting(bool on) { gWorldSetting = on; }
bool WorldSetting() { return gWorldSetting; }
// Its own switch: s0terrain::Enabled() is the test spot's (RAYLIBGAME_WATER_S0_SPOT once #5894 is in).
bool Enabled() { return EnvFlagOr("RAYLIBGAME_WATER_S0", gWorldSetting); }

void Frame(const Planetoid* body, Vector3 local, double simS) {
    if (!body && gWorld) gWorld->Leave();
    if (!body || !gMaker || !Enabled() || gNetRole != NetRole::Offline) return;
    PROFILE_SCOPE("s0: main");
    if (!gWorld) {
        gWorld = std::make_unique<World>(gMaker, &WorldJobs());
        if (gLoaded) gWorld->Restore(std::move(*gLoaded));
        gLoaded.reset();
    }
    gWorld->SetDetail(gDrawn);
    gWorld->Step(*body, local, simS);
    Outflows(); // before HandOver: an ack seen has its handed-over water in the queue
    if (gDrawn) HandOver(*body);
    Profiler_Counter("s0 behind", (double)gWorld->behind());
}

void TerrainEdited(const Planetoid& body, const TerrainEdit* edits, size_t count) {
    if (!gWorld) return; // switch off or no source
    for (size_t e = 0; e < count; ++e)
        if (!edits[e].till) gWorld->TerrainEdited(body, edits[e].center, edits[e].radius);
}

void Reset() { gWorld.reset(); }

const World* Active() { return gWorld.get(); }

void SetDrawn(bool on) { gDrawn = on; }

bool CoverNow(const Planetoid& body, Cover& out) { return gDrawn && gWorld && gWorld->Covering(body, out); }

bool Query(const Planetoid& body, Vector3 local, s0spot::Sample& out) {
    return s0spot::Query(body, local, out) || (gWorld && gWorld->Query(body, local, out));
}

int64_t Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm, uint64_t who) {
    const int64_t spot = s0spot::Take(body, local, reachM, wantUm);
    return spot != s0spot::kNotS0 || !gWorld ? spot : gWorld->Take(body, local, reachM, wantUm, who);
}

int64_t Pour(const Planetoid& body, Vector3 local, int64_t um, uint64_t who) {
    const int64_t spot = s0spot::Pour(body, local, um);
    return spot != s0spot::kNotS0 || !gWorld ? spot : gWorld->Pour(body, local, um, who);
}

int64_t Scoop(const Planetoid& body, Vector3 local, float reachM, int64_t um, uint64_t who) {
    // Decided before taking: a short take could not go back where it came from (one column, maybe full or roofed).
    const int64_t could = s0spot::Takeable(body, local, reachM);
    if (could != s0spot::kNotS0) return could < um ? 0 : s0spot::Take(body, local, reachM, um);
    return gWorld ? gWorld->Scoop(body, local, reachM, um, who) : s0spot::kNotS0;
}

int64_t Tip(const Planetoid& body, Vector3 local, int64_t um, uint64_t who) {
    const int64_t added = s0spot::Pour(body, local, um);
    if (added == s0spot::kNotS0) return gWorld ? gWorld->Tip(body, local, um, who) : s0spot::kNotS0;
    if (added >= um) return added;
    // taken back: all the depth, nearest first, so the column just poured into gives it back
    if (added > 0) s0spot::Take(body, local, 1000.0f, added);
    return 0;
}

void Wait() { if (gWorld) gWorld->Wait(); }

void ForSave(const std::function<void(uint64_t, s0sites::Site&)>& fn) { if (gWorld) gWorld->ForSave(fn); }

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
#include <filesystem>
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

s0world::Maker MakerOf(std::function<Column(int, int)> fn, int* made = nullptr, int layers = 16, int swapTicks = 0, bool pinSwap = false) {
    return [fn, made, layers, swapTicks, pinSwap](const Planetoid&, const s0world::Anchor&) -> s0world::Job {
        if (made) ++*made;
        return [fn, layers, swapTicks, pinSwap](s0world::Region& r, std::string&) {
            r.source = std::make_shared<FnSource>(fn);
            r.cfg.regionNx = r.cfg.regionNy = kRegion;
            r.cfg.layers = layers;
            r.cfg.window = 64;
            r.cfg.moveAt = 16;
            r.cfg.swapTicks = swapTicks; // 0: a move is in as soon as it is built
            r.cfg.pinSwap = pinSwap;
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

// one step and its result in: what a taker sees "one step later"
int Lockstep(s0world::World& w, const Planetoid& a, Vector3 player, double simS = 0.025) {
    const int n = w.Step(a, player, simS);
    w.Wait();
    return n;
}

// a body with a planet's ground field (the constructor's own is an asteroid's, which S0 leaves to the old water)
struct HomeBody {
    Planetoid p;
    explicit HomeBody(const char* name = "s0w", unsigned seed = 42u) : p(name, DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, seed, kR) {
        p.field = std::make_shared<PlanetField>(seed, kR, false);
    }
};

} // namespace

TEST(S0World, ThePlanetMakerGivesTheRegionItsFitAndNothingOnAMoon) {
    HomeBody ta;
    Planetoid& a = ta.p;
    const s0world::Maker make = s0world::PlanetMaker();
    const s0world::Anchor at = s0world::AnchorAt(Vector3{ 0, kR, 0 }, kR);
    const s0world::Job job = make(a, at);
    ASSERT_TRUE((bool)job);
    s0world::Region got;
    std::string why;
    ASSERT_TRUE(job(got, why)) << why;
    const auto pf = std::dynamic_pointer_cast<const PlanetField>(a.field);
    const s0source::Region fit = s0source::FitRegion(*pf, at.up, s0world::kPlanetRegion, s0world::kPlanetRegion);
    EXPECT_EQ(got.cfg.regionNx, s0world::kPlanetRegion);
    EXPECT_EQ(got.cfg.layers, fit.layers);
    EXPECT_FLOAT_EQ(got.floorRadius, pf->radius + fit.floorM);

    a.field = std::make_shared<PlanetField>(42u, kR, true);
    EXPECT_FALSE((bool)make(a, at)) << "a moon";
}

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
    EXPECT_EQ(w.Take(a, Over(kMid + 100, kMid, 3.0f), 2.5f, 1000, 1), s0spot::kNotS0);
    EXPECT_EQ(w.Pour(a, Over(kMid + 100, kMid, 3.0f), 1000, 1), s0spot::kNotS0);
    EXPECT_EQ(w.Scoop(a, Over(kMid + 100, kMid, 3.0f), 1.5f, 1000, 1), s0spot::kNotS0);
    EXPECT_EQ(w.Tip(a, Over(kMid + 100, kMid, 3.0f), 1000, 1), s0spot::kNotS0);
}

TEST(S0World, ATakeArrivesOneStepLaterAndAPourIsExact) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    ASSERT_NE(w.site(), nullptr);
    const s0sites::Site& site = *w.site();
    const int64_t had = site.totalUm(), m3 = s0spot::kUmPerM3;
    const Vector3 intake = Over(kMid, kMid, 4.5f);
    for (int i = 0; i < 5; ++i) EXPECT_EQ(w.Take(a, intake, 1.5f, 3 * m3, 7), 0) << "asked, not there yet";
    EXPECT_EQ(site.totalUm(), had) << "nothing touches the window between steps";
    Lockstep(w, a, Player(kMid));
    EXPECT_EQ(site.totalUm(), had - 3 * m3) << "one request, however often asked";
    EXPECT_EQ(w.heldUm(), 3 * m3);
    EXPECT_EQ(w.Take(a, intake, 1.5f, 3 * m3, 7), 3 * m3);
    EXPECT_EQ(w.Pour(a, intake, 3 * m3, 8), 3 * m3);
    Lockstep(w, a, Player(kMid)); // the pour and the second take
    EXPECT_EQ(site.totalUm() + w.heldUm(), had);
    EXPECT_EQ(w.Take(a, intake, 1.5f, 3 * m3, 7), 3 * m3) << "a fixed rate keeps its rate";
    EXPECT_EQ(w.Take(a, Over(kMid + 20, kMid, 5.5f), 1.5f, 1000, 9), 0);
    for (int t = 0; t < 20; ++t) Lockstep(w, a, Player(kMid));
    EXPECT_EQ(w.Take(a, Over(kMid + 20, kMid, 5.5f), 1.5f, 1000, 9), 0) << "dry ground is S0's, and dry";
    EXPECT_EQ(site.massErrorUm(), 0);
}

TEST(S0World, TheSameWaterIsNotTakenTwiceAndTheOrderIsFixed) {
    for (const bool lowFirst : { false, true }) {
        HomeBody ta;
        Planetoid& a = ta.p;
        s0world::World w(MakerOf(Lake));
        w.Step(a, Player(kMid), 0.0);
        const s0sites::Site& site = *w.site();
        const int64_t had = site.totalUm(), all = 100 * s0spot::kUmPerM3;
        const Vector3 intake = Over(kMid, kMid, 4.5f);
        for (const uint64_t who : lowFirst ? std::vector<uint64_t>{ 1, 2 } : std::vector<uint64_t>{ 2, 1 }) w.Take(a, intake, 1.5f, all, who);
        Lockstep(w, a, Player(kMid));
        const int64_t gone = had - site.totalUm();
        ASSERT_GT(gone, 0);
        ASSERT_LT(gone, all) << "the reach holds less than one of them asks";
        EXPECT_EQ(w.heldUm(), gone);
        EXPECT_EQ(w.Take(a, intake, 1.5f, all, 1), gone) << "the lower id first, whatever order they asked in";
        EXPECT_EQ(w.Take(a, intake, 1.5f, all, 2), 0);
    }
}

TEST(S0World, WaterTheColumnRefusesComesBackToThePourer) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    const int64_t had = w.site()->totalUm(), m3 = s0spot::kUmPerM3;
    const Vector3 at = Over(kMid, kMid, 4.5f);
    EXPECT_EQ(w.Pour(a, at, 3000 * m3, 5), 3000 * m3) << "accepted at once";
    Lockstep(w, a, Player(kMid));
    const int64_t refused = w.heldUm();
    ASSERT_GT(refused, 100 * m3) << "a column holds INT32_MAX um";
    EXPECT_EQ(w.site()->totalUm(), had + 3000 * m3 - refused);
    EXPECT_EQ(w.Pour(a, at, 100 * m3, 6), 100 * m3) << "another pourer's is not handed back to it";
    EXPECT_EQ(w.Pour(a, at, 100 * m3, 5), 0) << "handed back: nothing of this pour left the caller";
    Lockstep(w, a, Player(kMid));
    // what left the callers: 3000 + 100 + 0 m^3
    EXPECT_EQ(w.site()->totalUm() + w.heldUm(), had + 3100 * m3);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

TEST(S0World, TheBucketIsAllOrNothing) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    const int64_t had = w.site()->totalUm(), m3 = s0spot::kUmPerM3;
    const Vector3 lake = Over(kMid, kMid, 4.5f), dry = Over(kMid + 20, kMid, 5.5f);
    EXPECT_EQ(w.Scoop(a, lake, 1.5f, m3, 1), s0world::kPending);
    EXPECT_EQ(w.Scoop(a, lake, 1.5f, m3, 1), s0world::kPending);
    Lockstep(w, a, Player(kMid));
    EXPECT_EQ(w.Scoop(a, lake, 1.5f, m3, 1), m3);
    EXPECT_EQ(w.site()->totalUm(), had - m3);
    EXPECT_EQ(w.Tip(a, lake, m3, 1), s0world::kPending);
    Lockstep(w, a, Player(kMid));
    EXPECT_EQ(w.Tip(a, lake, m3, 1), m3);
    EXPECT_EQ(w.site()->totalUm(), had);
    EXPECT_EQ(w.Scoop(a, dry, 1.5f, m3, 1), s0world::kPending);
    Lockstep(w, a, Player(kMid));
    EXPECT_EQ(w.Scoop(a, dry, 1.5f, m3, 1), 0);
    EXPECT_EQ(w.Tip(a, lake, 3000 * m3, 1), s0world::kPending);
    Lockstep(w, a, Player(kMid));
    EXPECT_EQ(w.Tip(a, lake, 3000 * m3, 1), 0) << "not all of it fits: none goes in";
    EXPECT_EQ(w.site()->totalUm(), had);
    EXPECT_EQ(w.heldUm(), 0);
}

TEST(S0World, WaterNobodyCollectsGoesBackAndASaveFindsItAll) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    const int64_t had = w.site()->totalUm(), m3 = s0spot::kUmPerM3;
    const Vector3 intake = Over(kMid, kMid, 4.5f);
    w.Take(a, intake, 1.5f, 2 * m3, 3);
    Lockstep(w, a, Player(kMid));
    EXPECT_EQ(w.site()->totalUm(), had - 2 * m3);
    for (int t = 0; t < (int)s0world::kExpireTicks; ++t) Lockstep(w, a, Player(kMid), 0.05);
    EXPECT_EQ(w.heldUm(), 0);
    EXPECT_EQ(w.site()->totalUm(), had);

    w.Take(a, intake, 1.5f, 2 * m3, 3);
    Lockstep(w, a, Player(kMid));
    w.Pour(a, intake, 5 * m3, 4);     // queued
    w.Take(a, intake, 1.5f, m3, 11);  // queued: dropped
    int sites = 0;
    w.ForSave([&](uint64_t body, s0sites::Site& site) {
        ++sites;
        EXPECT_EQ(body, a.id);
        EXPECT_EQ(site.totalUm(), had + 5 * m3);
    });
    EXPECT_EQ(sites, 1);
    EXPECT_EQ(w.heldUm(), 0);
}

TEST(S0World, LeavingTheRegionCancelsAQueuedBucket) {
    for (const bool noGround : { false, true }) {
        HomeBody ta;
        Planetoid& a = ta.p;
        s0world::World w(MakerOf(Lake));
        w.Step(a, Player(kMid), 0.0);
        const s0sites::Site* first = w.site();
        const int64_t had = first->totalUm(), m3 = s0spot::kUmPerM3;
        const Vector3 lake = Over(kMid, kMid, 4.5f);
        EXPECT_EQ(w.Scoop(a, lake, 1.5f, m3, 1), s0world::kPending);
        EXPECT_EQ(w.Tip(a, lake, m3, 2), s0world::kPending);
        if (noGround) w.Leave();
        else w.Step(a, Over(kMid + 2000, kMid, 6.0f), 0.025); // another region, before either was submitted
        EXPECT_EQ(w.Scoop(a, lake, 1.5f, m3, 1), 0);
        EXPECT_EQ(w.Tip(a, lake, m3, 2), 0);
        Lockstep(w, a, Player(kMid));
        EXPECT_EQ(first->totalUm(), had) << noGround;
        EXPECT_EQ(w.heldUm(), 0) << noGround;
    }
}

TEST(S0World, ASaveWritesARefusedPourBack) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    const int64_t had = w.site()->totalUm(), m3 = s0spot::kUmPerM3;
    w.Pour(a, Over(kMid, kMid, 4.5f), 3000 * m3, 5); // more than one column holds
    Lockstep(w, a, Player(kMid));
    ASSERT_GT(w.heldUm(), 0);
    w.ForSave([&](uint64_t, s0sites::Site& site) { EXPECT_EQ(site.totalUm(), had + 3000 * m3); });
    EXPECT_EQ(w.heldUm(), 0);
}

TEST(S0World, ASaveSettlesAPendingTip) {
    enum Case { Queued, Stepped, Cancelled };
    for (const Case how : { Queued, Stepped, Cancelled }) {
        HomeBody ta;
        Planetoid& a = ta.p;
        s0world::World w(MakerOf(Lake));
        w.Step(a, Player(kMid), 0.0);
        const int64_t had = w.site()->totalUm(), m3 = s0spot::kUmPerM3;
        const Vector3 at = Over(kMid, kMid, 4.5f);
        const int64_t poured = how == Cancelled ? 0 : 3000 * m3; // fills the column first: the tip is refused
        if (poured) w.Pour(a, at, poured, 5);
        EXPECT_EQ(w.Tip(a, at, m3, 1), s0world::kPending);
        if (how == Stepped) Lockstep(w, a, Player(kMid));
        if (how == Cancelled) w.Leave();
        w.ForSave([&](uint64_t, s0sites::Site& site) { EXPECT_EQ(site.totalUm(), had + poured + m3) << how; });
        EXPECT_EQ(w.heldUm(), 0) << how;
        EXPECT_EQ(w.Tip(a, at, m3, 1), m3) << how; // the bucket stays empty
    }
}

namespace {

// (#5863) The planet's own ground, as s0source reads it: SampleGround over the region's frame, with the edits given here.
struct PlanetSource : s0sites::ColumnSource {
    std::shared_ptr<const PlanetField> field;
    std::shared_ptr<const TerrainDeltas> deltas;
    s0terrain::Rect rect;
    void chunk(int cx, int cy, Column* out) const override {
        s0terrain::Rect r = rect;
        r.i0 = cx * s0sites::kChunk - kRegion / 2;
        r.j0 = cy * s0sites::kChunk - kRegion / 2;
        s0terrain::Table t;
        std::string why;
        ASSERT_TRUE(s0terrain::SampleGround(*field, deltas.get(), r, t, &why, nullptr, 1)) << why;
        for (int q = 0; q < s0sites::kChunk * s0sites::kChunk; ++q) {
            out[q] = Column{};
            out[q].bedUm = t.bedUm[(size_t)q];
        }
    }
};

s0world::Maker PlanetMaker() {
    return [](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
        auto src = std::make_shared<PlanetSource>();
        src->field = std::dynamic_pointer_cast<const PlanetField>(body.field);
        src->deltas = body.edits;
        src->rect.frame = { a.up, a.east, a.north };
        src->rect.nx = src->rect.ny = s0sites::kChunk;
        src->rect.floorM = std::floor(src->field->elevation(a.up, 0.0f) - 32.0f);
        src->rect.nz = 64;
        return [src](s0world::Region& r, std::string&) {
            r.source = src;
            r.cfg.regionNx = r.cfg.regionNy = kRegion;
            r.cfg.layers = src->rect.nz;
            r.cfg.window = 64;
            r.cfg.moveAt = 16;
            r.floorRadius = src->field->radius + src->rect.floorM;
            return true;
        };
    };
}

// the body-local point on the generated surface over column (i, j)
Vector3 Ground(const Planetoid& a, int i, int j) {
    const Vector3 d = Vector3Normalize(Over(i, j, 0));
    const auto pf = std::dynamic_pointer_cast<const PlanetField>(a.field);
    return Vector3Scale(d, pf->radius + pf->elevation(d, 0.0f));
}

void Dig(Planetoid& a, Vector3 at, float radius) {
    TerrainDeltasBuilder b(a.edits ? *a.edits : TerrainDeltas{});
    TerrainEdit e{ at, radius, 0.0f };
    e.carve = true;
    b.apply(e, *a.field);
    a.edits = b.finish();
}

float Bed(const s0world::World& w, int i, int j) {
    const s0world::View v = w.view();
    return v.now->at(i - v.originX, j - v.originY).bedM;
}

} // namespace

// (#5863) A dig reaches the live window, and a part of the region the window has not been over yet, whose source was made
// before the dig.
TEST(S0World, ADigReachesTheWindowAndTheStripsBuiltLater) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(PlanetMaker());
    const Vector3 start = Player(kMid, 32.0f);
    w.Step(a, start, 0.0);
    Lockstep(w, a, start);
    ASSERT_NE(w.view().now, nullptr);
    const int near = kMid + 8, far = kMid + 80;
    ASSERT_LT(near - w.view().originX, 64);
    ASSERT_GE(far - w.view().originX, 64);
    const float was = Bed(w, near, kMid);
    Dig(a, Ground(a, near, kMid), 3.0f);
    w.TerrainEdited(a, Ground(a, near, kMid), 3.0f);
    Dig(a, Ground(a, far, kMid), 3.0f);
    w.TerrainEdited(a, Ground(a, far, kMid), 3.0f);
    EXPECT_GT(w.waitingBlocks(), 0);
    for (int n = 0; n < 200 && w.waitingBlocks() > 0; ++n) Lockstep(w, a, start);
    ASSERT_EQ(w.waitingBlocks(), 0);
    Lockstep(w, a, start);
    EXPECT_LT(Bed(w, near, kMid), was - 1.5f);
    const Vector3 there = Player(kMid + 64, 32.0f);
    for (int n = 0; n < 200 && far - w.view().originX >= 56; ++n) Lockstep(w, a, there);
    ASSERT_LT(far - w.view().originX, 64);
    s0world::World old(PlanetMaker()); // made after both digs: what the ground is now
    old.Step(a, start, 0.0);
    for (int n = 0; n < 200 && (!old.view().now || far - old.view().originX >= 56); ++n) Lockstep(old, a, there);
    EXPECT_NEAR(Bed(w, far, kMid), Bed(old, far, kMid), 0.01f);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

// (#5863) A stroke made while the region is still being built is in it once it is.
TEST(S0World, ADigDuringTheBuildIsNotLost) {
    HomeBody ta;
    Planetoid& a = ta.p;
    JobSystem js(1);
    s0world::World w(PlanetMaker(), &js);
    const Vector3 start = Player(kMid, 32.0f);
    w.Step(a, start, 0.0);
    ASSERT_TRUE(w.making());
    Dig(a, Ground(a, kMid + 8, kMid), 3.0f);
    w.TerrainEdited(a, Ground(a, kMid + 8, kMid), 3.0f);
    for (int n = 0; n < 4000 && (!w.view().now || w.waitingBlocks() > 0); ++n) {
        Lockstep(w, a, start);
        std::this_thread::yield();
    }
    ASSERT_NE(w.view().now, nullptr);
    ASSERT_EQ(w.waitingBlocks(), 0);
    Lockstep(w, a, start);
    const Vector3 d = Vector3Normalize(Over(kMid + 8, kMid, 0));
    const auto pf = std::dynamic_pointer_cast<const PlanetField>(a.field);
    const float floorM = std::floor(pf->elevation(s0world::AnchorAt(start, kR).up, 0.0f) - 32.0f);
    EXPECT_LT(Bed(w, kMid + 8, kMid), pf->elevation(d, 0.0f) - floorM - 1.5f);
}

// The same ticks, positions and calls: the same water, with one worker or many, through window builds and moves.
TEST(S0World, TheResultDoesNotDependOnTheWorkerCount) {
    auto run = [](unsigned threads, double simS) {
        HomeBody ta;
        Planetoid& a = ta.p;
        JobSystem js(threads);
        s0world::World w(MakerOf(Lake, nullptr, 16, 40, true), &js);
        while (!w.view().now) { Lockstep(w, a, Player(kMid), 0.0); std::this_thread::yield(); }
        const int64_t m3 = s0spot::kUmPerM3;
        std::vector<uint64_t> hashes;
        for (int t = 0; t < 80; ++t) {
            w.Take(a, Over(kMid, kMid, 4.5f), 1.5f, 2 * m3, 2);
            w.Take(a, Over(kMid, kMid, 4.5f), 1.5f, 2 * m3, 1);
            if (t % 11 == 3) w.Pour(a, Over(kMid + 4, kMid, 9.0f), 4 * m3, 3);
            if (t == 20) {
                std::vector<swe::ColumnRock> dug;
                for (int i = kMid + 10; i < kMid + 18; ++i) dug.push_back({ i, kMid, { { 0, 1000000 } } });
                w.SetColumns(a, swe::RockOf::Ground, dug);
            }
            Lockstep(w, a, Player(kMid + std::min(t, 60)), simS);
            const s0sites::Site& s = *w.site();
            hashes.push_back(s.window()->stateHash() ^ (s.savedHash() * 31) ^ (uint64_t)w.heldUm());
            EXPECT_EQ(s.massErrorUm(), 0) << t;
        }
        EXPECT_GT(w.site()->moves(), 0);
        return hashes;
    };
    for (const double simS : { 0.025, 0.05 }) {
        const auto one = run(1, simS), many = run(8, simS);
        ASSERT_EQ(one.size(), many.size());
        for (size_t t = 0; t < one.size(); ++t) ASSERT_EQ(one[t], many[t]) << "tick " << t << ", " << simS;
    }
}

TEST(S0World, ASaveDoesNotWaitForTheFirstWindow) {
    struct Held : s0sites::ColumnSource {
        mutable std::atomic<bool> hold{ true }, asked{ false };
        void chunk(int cx, int cy, Column* out) const override {
            asked = true;
            while (hold) std::this_thread::yield();
            FnSource(Lake).chunk(cx, cy, out);
        }
    };
    HomeBody ta;
    Planetoid& a = ta.p;
    JobSystem js(2);
    auto source = std::make_shared<Held>();
    s0world::World w([source](const Planetoid&, const s0world::Anchor&) -> s0world::Job {
        return [source](s0world::Region& r, std::string&) {
            r.source = source;
            r.cfg.regionNx = r.cfg.regionNy = kRegion;
            r.cfg.layers = 16;
            r.floorRadius = kFloor;
            return true;
        };
    }, &js);
    // not until site() answers: with the workers held, a step queued behind them keeps it null for good
    while (!source->asked) { w.Step(a, Player(kMid), 0.0); std::this_thread::yield(); }
    // without the save going past the build, this releases it after 20 s and the expectation fails
    std::atomic<bool> saved{ false };
    std::thread release([&] {
        for (int t = 0; t < 2000 && !saved; ++t) std::this_thread::sleep_for(std::chrono::milliseconds(10));
        source->hold = false;
    });
    s0world::Saved out;
    w.Save(out);
    EXPECT_TRUE(source->hold) << "the save waited for the window";
    saved = true;
    release.join();
    ASSERT_EQ(out.regions.size(), 1u) << "the region's place is kept";
    EXPECT_EQ(out.regions[0].um, 0);
}

// (#4176) A window built while the old one runs swaps at a fixed window tick: the same water at every tick with 1, 4 or 8
// workers, and with a build so slow that the water has to wait for it.
TEST(S0World, TheSwapDoesNotDependOnThePoolOrTheBuildTime) {
    // a straight river west along six columns; the player walks up it, so each move settles a strip
    const auto river = [](int i, int j) {
        Column c;
        c.bedUm = 9000000ll + (i - kMid) * 5000;
        if (j < kMid - 3 || j >= kMid + 3) { c.bedUm += 2000000; return c; }
        c.depthUm = 260000;
        c.flow = s0sites::Flow::West;
        c.widthMm = 6000;
        c.carvedUm = 2000000;
        c.slopeE6 = 5000;
        c.riverMm3s = s0sites::InflowMm3s(6000, 260000, 5000);
        return c;
    };
    auto run = [&river](unsigned threads, int slowMs, bool moving) {
        HomeBody ta;
        Planetoid& a = ta.p;
        JobSystem js(threads);
        s0world::World w(MakerOf([slowMs, moving, river](int i, int j) {
            if (slowMs && i % 64 == 0 && j % 64 == 0) std::this_thread::sleep_for(std::chrono::milliseconds(slowMs));
            return moving ? river(i, j) : Lake(i, j);
        }, nullptr, 16, 40, true), &js); // pinned: the swap at the same tick in every run
        const float z = moving ? 9.3f : 4.5f, above = moving ? 11.0f : 9.0f;
        while (!w.view().now) { Lockstep(w, a, Player(kMid), 0.0); std::this_thread::yield(); }
        const int64_t m3 = s0spot::kUmPerM3;
        std::vector<uint64_t> hashes;
        uint64_t seen = ~0ull;
        const uint64_t first = w.view().now->tick; // a river's first window has its settling ticks behind it
        while (hashes.size() < 120) {
            const uint64_t t = w.view().now->tick - first;
            if (t != seen) { // by the window's tick, however many steps it took
                seen = t;
                const s0sites::Site& s = *w.site();
                hashes.push_back(s.window()->stateHash() ^ (s.savedHash() * 31) ^ (uint64_t)w.heldUm() ^ (uint64_t)s.originX());
                EXPECT_EQ(s.massErrorUm(), 0) << t;
                w.Take(a, Over(kMid, kMid, z), 1.5f, 2 * m3, 1);
                if (t % 11 == 3) w.Pour(a, Over(kMid + 4, kMid, above), 4 * m3, 3);
                if (t == 30) w.SetColumns(a, swe::RockOf::Ground, { { kMid + 10, moving ? kMid - 5 : kMid, { { 0, 1000000 } } } });
            }
            Lockstep(w, a, Player(kMid + (int)std::min<uint64_t>(t, 60)));
            std::this_thread::yield();
        }
        EXPECT_GT(w.site()->moves(), 0);
        EXPECT_EQ(w.site()->unsteadyBuilds(), 0);
        if (moving) EXPECT_GT(w.site()->lastSettleTicks(), 0) << "the strip was settled";
        if (slowMs) EXPECT_GT(w.behind(), 0u);
        return hashes;
    };
    for (const bool moving : { false, true }) {
        const auto one = run(1, 0, moving);
        for (const auto& [threads, slowMs] : { std::pair<unsigned, int>{ 4, 0 }, { 8, 0 }, { 4, 200 } }) {
            const auto other = run(threads, slowMs, moving);
            ASSERT_EQ(one.size(), other.size());
            for (size_t t = 0; t < one.size(); ++t)
                ASSERT_EQ(one[t], other[t]) << (moving ? "river" : "lake") << ", tick " << t << ", " << threads << " workers, " << slowMs << " ms";
        }
    }
}

// Held water expires by window ticks: a late build expires nothing, nor does a move with no overlap, after which the
// window's own tick starts at 0 again.
TEST(S0World, HeldWaterDoesNotExpireAtAMove) {
    HomeBody ta;
    Planetoid& a = ta.p;
    JobSystem js(2);
    auto hold = std::make_shared<std::atomic<bool>>(false);
    s0world::World w(MakerOf([hold](int i, int j) {
        while (hold->load()) std::this_thread::yield();
        return Lake(i, j);
    }, nullptr, 16, 40), &js);
    while (!w.view().now) { Lockstep(w, a, Player(kMid), 0.0); std::this_thread::yield(); }
    const int64_t had = w.site()->totalUm(), m3 = s0spot::kUmPerM3;
    for (int t = 0; t < 100; ++t) Lockstep(w, a, Player(kMid));
    w.Take(a, Over(kMid, kMid, 4.5f), 1.5f, 2 * m3, 3);
    Lockstep(w, a, Player(kMid));
    ASSERT_EQ(w.heldUm(), 2 * m3);
    hold->store(true);
    for (int t = 0; t < (int)s0world::kExpireTicks + 50; ++t) Lockstep(w, a, Player(kMid + 150));
    EXPECT_EQ(w.site()->moves(), 0);
    EXPECT_EQ(w.heldUm(), 2 * m3) << "a late build";
    hold->store(false);
    while (w.site()->moves() == 0) { Lockstep(w, a, Player(kMid + 150)); std::this_thread::yield(); }
    Lockstep(w, a, Player(kMid + 150));
    EXPECT_EQ(w.heldUm(), 2 * m3) << "a move with no overlap";
    for (int t = 0; t < (int)s0world::kExpireTicks + 2; ++t) Lockstep(w, a, Player(kMid + 150));
    EXPECT_EQ(w.heldUm(), 0);
    EXPECT_EQ(w.site()->totalUm(), had);
}

// A save beside a build takes the old window's water and does not wait for the swap.
TEST(S0World, ASaveBesideABuildDoesNotWaitForTheSwap) {
    HomeBody ta;
    Planetoid& a = ta.p;
    JobSystem js(2);
    auto hold = std::make_shared<std::atomic<bool>>(false);
    s0world::World w(MakerOf([hold](int i, int j) {
        while (hold->load()) std::this_thread::yield();
        return Lake(i, j);
    }, nullptr, 16, 40, true), &js);
    while (!w.view().now) { Lockstep(w, a, Player(kMid), 0.0); std::this_thread::yield(); }
    const int64_t had = w.site()->totalUm();
    hold->store(true);
    for (int t = 0; t < 60; ++t) Lockstep(w, a, Player(kMid + 20));
    EXPECT_TRUE(w.site()->building());
    EXPECT_EQ(w.view().now->tick, 40) << "held at the swap tick";
    s0world::Saved out;
    w.Save(out);
    EXPECT_EQ(out.totalUm(), had);
    hold->store(false);
    while (w.site()->moves() == 0) { Lockstep(w, a, Player(kMid + 20)); std::this_thread::yield(); }
    EXPECT_EQ(w.site()->totalUm(), had);
}

// (#5655) In the game a late build does not stop the water: it runs on past the swap tick, and holds only while the player is
// past the old window's edge.
TEST(S0World, ALateBuildHoldsTheWaterOnlyAtTheEdge) {
    HomeBody ta;
    Planetoid& a = ta.p;
    JobSystem js(2);
    auto hold = std::make_shared<std::atomic<bool>>(false);
    s0world::World w(MakerOf([hold](int i, int j) {
        while (hold->load()) std::this_thread::yield();
        return Lake(i, j);
    }, nullptr, 16, 40), &js);
    while (!w.view().now) { Lockstep(w, a, Player(kMid), 0.0); std::this_thread::yield(); }
    const int64_t had = w.site()->totalUm();
    hold->store(true);
    for (int t = 0; t < 60; ++t) Lockstep(w, a, Player(kMid + 20));
    EXPECT_TRUE(w.site()->building());
    EXPECT_EQ(w.view().now->tick, 60) << "past the swap tick";
    EXPECT_EQ(w.behind(), 0u);
    for (int t = 0; t < 10; ++t) Lockstep(w, a, Player(kMid + 30)); // the building window does not freeze the position
    EXPECT_EQ(w.view().now->tick, 60) << "held at the edge";
    EXPECT_GT(w.behind(), 0u);
    for (int t = 0; t < 10; ++t) Lockstep(w, a, Player(kMid + 20));
    EXPECT_EQ(w.view().now->tick, 70);
    hold->store(false);
    while (w.site()->moves() == 0) { Lockstep(w, a, Player(kMid + 20)); std::this_thread::yield(); }
    EXPECT_EQ(w.site()->totalUm(), had);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

TEST(S0World, AWorkerBehindSlowsTheWaterAndQueuesNothing) {
    HomeBody ta;
    Planetoid& a = ta.p;
    JobSystem js(1);
    s0world::World w(MakerOf(Lake), &js);
    while (!w.view().now) { Lockstep(w, a, Player(kMid), 0.0); std::this_thread::yield(); }
    const int64_t had = w.site()->totalUm();
    const uint64_t behind = w.behind();
    std::atomic<bool> hold{ true }, held{ false };
    js.submit(-1.0f, [&] { held = true; while (hold) std::this_thread::yield(); });
    while (!held) std::this_thread::yield();
    EXPECT_EQ(w.Step(a, Player(kMid), 0.025), 1);
    for (int f = 0; f < 20; ++f) {
        EXPECT_EQ(w.Step(a, Player(kMid), 0.025), 0);
        EXPECT_LE(js.queued(), 1u);
        EXPECT_EQ(w.site(), nullptr) << "a step in flight: the site is not the main thread's";
        s0spot::Sample s;
        EXPECT_TRUE(w.Query(a, Over(kMid, kMid, 3.0f), s)) << "answered from the last snapshot";
    }
    EXPECT_EQ(w.behind(), behind + 20);
    EXPECT_EQ(w.view().now->tick, 0);
    hold = false;
    w.Wait();
    EXPECT_EQ(w.Step(a, Player(kMid), 0.0), s0world::kMaxTicksPerFrame) << "the rest of the backlog is gone";
    w.Wait();
    EXPECT_EQ(w.view().now->tick, 1 + s0world::kMaxTicksPerFrame);
    EXPECT_EQ(w.site()->totalUm(), had);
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
    EXPECT_EQ(w.view().now->tick, 1 + s0world::kMaxTicksPerFrame);
    EXPECT_EQ(w.view().prev->tick, 1) << "the snapshot before: one a step";
}

TEST(S0World, SlowFramesDropNothing) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    int ran = 0;
    for (int f = 0; f < 20; ++f) ran += w.Step(a, Player(kMid), 0.055); // 1.1 s
    EXPECT_EQ(ran, 44);
    EXPECT_EQ(w.view().now->tick, 44);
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
        for (int i = kMid - 10; i < kMid + 10; ++i) w.Take(a, Over(i, j, 3.0f), 1.5f, 100 * s0spot::kUmPerM3, (uint64_t)j * kRegion + i);
    Lockstep(w, a, Player(kMid));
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
    EXPECT_EQ(w.Pour(a, Player(kMid, 5.5f), 1000, 1), s0spot::kNotS0);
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
    c.riverMm3s = s0sites::InflowMm3s(6000, 260000, 5000);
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

// (#5985) The fields a drawer of the window reads.
TEST(S0World, TheViewHasTheDrawnGroundWithEdits) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf([](int i, int j) { Column c = Lake(i, j); c.bedUm += 40000; return c; })); // off the solver's steps
    EXPECT_EQ(w.view().groundUm, nullptr);
    w.Step(a, Player(kMid), 0.0);
    auto at = [&](int i, int j) { const s0world::View v = w.view(); return (*v.groundUm)[(size_t)(j - v.originY) * 64 + (i - v.originX)]; };
    ASSERT_NE(w.view().groundUm, nullptr);
    ASSERT_EQ(w.view().groundUm->size(), 64u * 64u);
    EXPECT_EQ(at(kMid + 20, kMid), 5040000);
    EXPECT_EQ(at(kMid, kMid), 2040000);
    w.SetColumns(a, swe::RockOf::Ground, { { kMid + 20, kMid, { { 0, 3300000 } } } });
    w.SetColumns(a, swe::RockOf::Parts, { { kMid + 22, kMid, { { 5000000, 7000000 } } } });
    Lockstep(w, a, Player(kMid));
    EXPECT_EQ(at(kMid + 20, kMid), 3300000) << "a dig";
    EXPECT_EQ(at(kMid + 22, kMid), 5040000) << "a part is not ground";
    w.SetDetail(false);
    Lockstep(w, a, Player(kMid));
    EXPECT_TRUE(w.view().groundUm->empty());
}

TEST(S0World, TheViewSaysWhichColumnsAreLoaded) {
    HomeBody ta;
    Planetoid& a = ta.p;
    // a river flowing west, and a pond against the window's west edge (region column kMid - 32), north of the river
    s0world::World w(MakerOf([](int i, int j) {
        Column c;
        const bool river = j >= kMid - 2 && j < kMid + 4;
        c.bedUm = river ? 4000000 : 6000000;
        if (i >= kMid - 32 && i < kMid - 28 && j >= kMid + 10 && j < kMid + 14) {
            c.bedUm = 5500000;
            c.depthUm = 500000;
        }
        if (!river) return c;
        c.depthUm = 500000;
        c.flow = s0sites::Flow::West;
        c.widthMm = 6000;
        c.carvedUm = 2000000;
        c.slopeE6 = 5000;
        c.riverMm3s = s0sites::InflowMm3s(6000, 500000, 5000); // none: no source, so no outlet and no walls
        return c;
    }));
    EXPECT_EQ(w.view().loaded, nullptr);
    w.Step(a, Player(kMid), 0.0);
    const s0world::View v = w.view();
    ASSERT_NE(v.loaded, nullptr);
    ASSERT_EQ(v.loaded->size(), 64u * 64u);
    ASSERT_EQ(v.originX, kMid - 32);
    ASSERT_EQ(v.originY, kMid - 32);
    ASSERT_GT(w.site()->sourceRateMm3s(), 0);
    int off = 0, walls = 0, wrong = 0;
    for (int j = 0; j < 64; ++j)
        for (int i = 0; i < 64; ++i) {
            const bool is = (*v.loaded)[(size_t)j * 64 + i] != 0;
            off += is != w.site()->loaded(v.originX + i, v.originY + j);
            walls += !is;
            // on the outlet's side: the two corners and the water the river does not leave by; dry ground is open
            const int y = v.originY + j;
            const bool wall = i == 0 && (j == 0 || j == 63 || (y >= kMid + 10 && y < kMid + 14));
            wrong += is == wall;
        }
    EXPECT_EQ(off, 0);
    EXPECT_GT(walls, 0) << "beside the river on the open side";
    EXPECT_EQ(walls, 6);
    EXPECT_EQ(wrong, 0);
}

TEST(S0World, TheViewHasTheCountedWater) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf([](int i, int j) { // a lake 40 m deep: over the window's 30 m cap
        Column c;
        const bool lake = i >= kMid - 4 && i < kMid + 4 && j >= kMid - 4 && j < kMid + 4;
        c.bedUm = lake ? 2000000 : 45000000;
        c.depthUm = lake ? 40000000 : 0;
        return c;
    }, nullptr, 64));
    EXPECT_EQ(w.view().counted, nullptr);
    w.Step(a, Player(kMid, 50.0f), 0.0);
    const s0world::View v = w.view();
    ASSERT_NE(v.counted, nullptr);
    const size_t q = (size_t)(kMid - v.originY) * 64 + (kMid - v.originX);
    EXPECT_GT((*v.counted)[q], 0);
    EXPECT_EQ((*v.counted)[q], w.site()->countedUm(kMid, kMid));
    EXPECT_EQ((*v.counted)[0], 0);
}

TEST(S0World, TheViewHasTheWindowsSizeAndGeneration) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    EXPECT_EQ(w.view().window, 0);
    EXPECT_EQ(w.view().layers, 0);
    EXPECT_EQ(w.view().generation, 0u);
    w.Step(a, Player(kMid), 0.0);
    EXPECT_EQ(w.view().window, 64);
    EXPECT_EQ(w.view().layers, 16);
    const uint64_t first = w.view().generation;
    EXPECT_NE(first, 0u);
    Lockstep(w, a, Player(kMid));
    EXPECT_EQ(w.view().generation, first) << "a tick of the same window";
    for (int x = kMid; x <= kMid + 24; x += 4) Lockstep(w, a, Player(x));
    ASSERT_GT(w.site()->moves(), 0);
    EXPECT_NE(w.view().generation, first) << "moved";
    s0world::World other(MakerOf(Lake));
    other.Step(a, Player(kMid), 0.0);
    EXPECT_NE(other.view().generation, first) << "another world's window";
}

// (#6047) Flood water at the window's edge and the old sim, here a um counter: exact whatever it takes, saves included.
s0world::Maker FloodMaker() {
    return [make = MakerOf(Lake)](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
        return [job = make(body, a)](s0world::Region& r, std::string& why) {
            if (!job(r, why)) return false;
            r.cfg.handOff = true;
            return true;
        };
    };
}

int64_t UmOf(int64_t units) { return units / s0sites::kHandUnits * s0sites::kHandUm; }

// pours into ten columns of the window's east ring; returns the water the sites then hold, less what evaporates after
int64_t PourAtTheEdge(s0world::World& w) {
    const int i = w.view().originX + 63, j = w.view().originY + 20;
    int64_t all = 0;
    w.ForSave([&](uint64_t, s0sites::Site& s) {
        for (int y = j; y < j + 10; ++y) EXPECT_EQ(s.pourUm(i, y, 500000), 500000);
        all = s.totalUm() + s.ledger().evaporated;
    });
    return all;
}

TEST(S0World, FloodWaterAtTheEdgeGoesToTheOldWaterExactly) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(FloodMaker());
    w.Step(a, Player(kMid), 0.0);
    const int edge = w.view().originX + 63;
    const int64_t all = PourAtTheEdge(w);
    int64_t old = 0;
    int n = 0;
    const auto exact = [&] {
        EXPECT_EQ(w.site()->massErrorUm(), 0);
        EXPECT_EQ(w.site()->totalUm() + w.site()->ledger().evaporated + w.heldUm() + old, all);
    };
    for (int t = 0; t < 200; ++t) {
        Lockstep(w, a, Player(kMid));
        for (const s0world::Outflow& o : w.TakeOutflow()) {
            EXPECT_EQ(o.units % s0sites::kHandUnits, 0);
            EXPECT_EQ(o.body, a.id);
            exact(); // on its way
            // the old sim takes none, a part, or all
            const int64_t placed = n % 3 == 0 ? 0 : n % 3 == 1 ? o.units / s0sites::kHandUnits / 2 * s0sites::kHandUnits : o.units;
            ++n;
            w.Delivered(o.ticket, placed);
            old += UmOf(placed);
        }
        exact();
    }
    ASSERT_GT(old, 0);
    for (int j = w.view().originY + 20; j < w.view().originY + 30; ++j) EXPECT_LT(w.site()->waterUm(edge, j), s0sites::kHandUm) << j;
}

TEST(S0World, ASaveHoldsFloodWaterNotYetInTheOldWater) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(FloodMaker());
    w.Step(a, Player(kMid), 0.0);
    const int64_t all = PourAtTheEdge(w);
    Lockstep(w, a, Player(kMid));
    ASSERT_GT(w.heldUm(), 0) << "collected, not taken for the old sim";
    s0world::Saved saved;
    w.Save(saved);
    EXPECT_EQ(w.heldUm(), 0);
    EXPECT_EQ(saved.totalUm() + w.site()->ledger().evaporated, all);
    EXPECT_GT(w.site()->outboxUm(), 0);
    // loaded, it is offered again
    const int64_t had = saved.totalUm();
    s0world::World again(FloodMaker());
    again.Restore(saved);
    again.Step(a, Player(kMid), 0.0);
    int64_t old = 0;
    for (int t = 0; t < 3; ++t) {
        Lockstep(again, a, Player(kMid));
        for (const s0world::Outflow& o : again.TakeOutflow()) {
            again.Delivered(o.ticket, o.units);
            old += UmOf(o.units);
        }
    }
    EXPECT_GT(old, 0);
    EXPECT_EQ(again.site()->massErrorUm(), 0);
    EXPECT_LE(again.site()->totalUm() + again.heldUm() + old, had);
    EXPECT_GE(again.site()->totalUm() + again.heldUm() + old, had - (all - had) - 1000000) << "evaporation aside";
}

TEST(S0World, FloodWaterAWindowMoveCoversStaysS0s) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(FloodMaker());
    w.Step(a, Player(kMid), 0.0);
    const int edge = w.view().originX + 63;
    const int64_t all = PourAtTheEdge(w);
    Lockstep(w, a, Player(kMid));
    ASSERT_GT(w.heldUm(), 0);
    for (int x = kMid; x <= kMid + 24; x += 4) Lockstep(w, a, Player(x)); // nothing taken while the window moves over it
    ASSERT_GT(w.site()->moves(), 0);
    int64_t old = 0;
    s0world::Cover c;
    ASSERT_TRUE(w.Covering(a, c));
    ASSERT_LT(edge, c.x1) << "the old edge is inside the window now";
    for (const s0world::Outflow& o : w.TakeOutflow()) {
        const Vector3 there = Over(edge, w.view().originY + 25, 5.0f);
        EXPECT_GT(Vector3Distance(o.at, there), 5.0f) << "a covered column is not handed to the old sim";
        w.Delivered(o.ticket, o.units);
        old += UmOf(o.units);
    }
    Lockstep(w, a, Player(kMid + 24));
    EXPECT_EQ(w.site()->massErrorUm(), 0);
    EXPECT_EQ(w.site()->totalUm() + w.site()->ledger().evaporated + w.heldUm() + old, all);
}

// (#6047 with #6079) A column S0 had before holds a copy in the old sim, but flood water delivered there is not one.
TEST(S0World, DeliveredWaterOverAColumnS0HadIsNotDroppedAsACopy) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(FloodMaker());
    w.Step(a, Player(kMid), 0.0);
    uint64_t tag = 0;
    const auto first = w.NewColumns(a, tag); // covered from here on
    ASSERT_TRUE((bool)first);
    const int copy = first(Over(kMid + 20, kMid, 5.5f));
    PourAtTheEdge(w);
    Lockstep(w, a, Player(kMid));
    int64_t um = 0;
    for (const s0world::Outflow& o : w.TakeOutflow()) {
        w.Delivered(o.ticket, o.units);
        um += UmOf(o.units);
    }
    ASSERT_GT(um, 0);
    const int64_t had = w.site()->totalUm() + w.heldUm();
    EXPECT_EQ(w.Receive(tag, copy | s0world::kOldCopy, (double)(um + 1000)), um + 1000) << "all dealt with";
    EXPECT_EQ(w.site()->totalUm() + w.heldUm(), had + um) << "up to what was delivered comes in, the rest was a copy";
    EXPECT_EQ(w.Receive(tag, copy | s0world::kOldCopy, 1000.0), 1000);
    EXPECT_EQ(w.site()->totalUm() + w.heldUm(), had + um) << "nothing left out there: a copy";
}

TEST(S0World, OldWaterRunningBackNearADeliveryIsTakenNoMoreThanWasDelivered) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(FloodMaker());
    w.Step(a, Player(kMid), 0.0);
    const int edge = w.view().originX + 63, row = w.view().originY + 20;
    PourAtTheEdge(w);
    EXPECT_FALSE(w.NewBackFlow(a).column) << "nothing delivered yet";
    Lockstep(w, a, Player(kMid));
    int64_t units = 0;
    for (const s0world::Outflow& o : w.TakeOutflow()) {
        w.Delivered(o.ticket, o.units);
        units += o.units;
    }
    ASSERT_GT(units, 0);
    for (int t = 0; t < 50; ++t) Lockstep(w, a, Player(kMid));
    const s0world::BackFlow back = w.NewBackFlow(a);
    ASSERT_TRUE((bool)back.column);
    EXPECT_GE(back.units, units);
    EXPECT_EQ(back.column(Over(edge - 3, row, 5.5f)), row * kRegion + edge - 3) << "covered, near the delivery";
    EXPECT_EQ(back.column(Over(edge, row, 5.5f)), -1) << "the ring is the old sim's";
    EXPECT_EQ(back.column(Over(edge - 30, row, 5.5f)), -1) << "far from any delivery";
    for (int t = 0; t < 50; ++t) Lockstep(w, a, Player(kMid));
    EXPECT_FALSE(w.NewBackFlow(a).column) << "one at a time";
    w.Delivered(back.ticket, back.units);
    // all of it comes back: nothing more may be taken
    const int64_t um = UmOf(back.units);
    EXPECT_EQ(w.Receive(back.tag, row * kRegion + edge - 3, (double)um), um);
    for (int t = 0; t < 50; ++t) Lockstep(w, a, Player(kMid));
    for (const s0world::Outflow& o : w.TakeOutflow()) w.Delivered(o.ticket, 0);
    EXPECT_FALSE(w.NewBackFlow(a).column);
}

// Below S0's bed the old sim answers (its cave water), and its water there is not moved into the window.
TEST(S0World, BelowTheBedIsTheOldWaters) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake)); // beds: 2 m in the lake, 5 m round it
    w.Step(a, Player(kMid), 0.0);
    s0spot::Sample s;
    ASSERT_TRUE(w.Query(a, Over(kMid, kMid, 1.8f), s)) << "on the bed: still S0's";
    EXPECT_FALSE(w.Query(a, Over(kMid, kMid, 1.0f), s));
    EXPECT_FALSE(w.Query(a, Over(kMid + 20, kMid, 3.0f), s)) << "a cave under dry land";
    uint64_t tag = 0;
    const auto column = w.NewColumns(a, tag);
    ASSERT_TRUE((bool)column);
    EXPECT_GE(column(Over(kMid + 20, kMid, 5.5f)), 0);
    EXPECT_EQ(column(Over(kMid + 20, kMid, 3.0f)), -1) << "cave water stays in the old sim";
}

namespace {
void Reload(s0world::World& from, s0world::World& to, const char* name);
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
    EXPECT_EQ(w.site()->totalUm(), had) << "at the next step";
    EXPECT_EQ(w.heldUm(), 245);
    Lockstep(w, a, Player(kMid));
    EXPECT_EQ(w.site()->totalUm(), had + 245);
    EXPECT_TRUE(w.TakeRefused().empty());
    EXPECT_EQ(w.Receive(tag + 1000, key, 61.0), 0) << "no such region: the caller's to put back";
    EXPECT_EQ(w.Receive(tag, kMid * kRegion + kMid + 200, 61.0), 0) << "a column not loaded";

    for (int x = kMid; x <= kMid + 24; x += 4) w.Step(a, Player(x), 0.025);
    ASSERT_GT(w.view().originX, kMid - 32);
    const auto next = w.NewColumns(a, tag);
    ASSERT_TRUE(next);
    EXPECT_EQ(next(Over(kMid + 20, kMid, 5.5f)), -1) << "covered before";
    const int brought = next(Over(w.view().originX + 61, kMid, 5.5f));
    EXPECT_GE(brought, 0) << "the columns the move brought in";
    EXPECT_EQ(brought & s0world::kOldCopy, 0) << "new to S0: it gets the old water";

    w.Step(a, Player(kMid, 20000.0f), 0.0); // dropped: the old water is back
    EXPECT_FALSE(w.Covering(a, c));
    EXPECT_FALSE(w.NewColumns(a, tag));
    w.Step(a, Player(kMid), 0.0);
    ASSERT_TRUE(w.Covering(a, c));
    const auto again = w.NewColumns(a, tag);
    ASSERT_TRUE(again) << "covered again: the old sim is asked again";
    EXPECT_EQ(again(Over(kMid + 20, kMid, 5.5f)), key | s0world::kOldCopy) << "(#6079) covered this session: dropped";
    EXPECT_EQ(w.site()->massErrorUm(), 0);

    s0world::World loaded(MakerOf(Lake)); // (#6079) a dry column in the save is S0's too; one never saved is not
    Reload(w, loaded, "s0world-handover.s0");
    loaded.Step(a, Player(kMid), 0.0);
    const auto after = loaded.NewColumns(a, tag);
    ASSERT_TRUE(after);
    EXPECT_EQ(after(Over(kMid + 20, kMid, 5.5f)), key | s0world::kOldCopy);
    for (int x = kMid; x <= kMid + 60; x += 4) loaded.Step(a, Player(x), 0.025);
    const auto beyond = loaded.NewColumns(a, tag);
    ASSERT_TRUE(beyond);
    const int unsaved = beyond(Over(loaded.view().originX + 61, kMid, 5.5f));
    EXPECT_GE(unsaved, 0);
    EXPECT_EQ(unsaved & s0world::kOldCopy, 0) << "never in the save: it gets the old water";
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
            if (t > 0 && t % 7 == 0) w->Take(a, Over(kMid, kMid, 4.5f), 1.5f, 2 * s0spot::kUmPerM3, 1);
            if (t % 11 == 3) w->Pour(a, Over(kMid + 14, kMid, 9.0f), 4 * s0spot::kUmPerM3, 2);
            if (t == 30) { // a dig beside the lake, under the water's feet
                std::vector<swe::ColumnRock> dug;
                for (int i = kMid + 10; i < kMid + 18; ++i) dug.push_back({ i, kMid, { { 0, 1000000 } } });
                w->SetColumns(a, swe::RockOf::Ground, dug);
            }
            w->Step(a, Player(x), 0.025);
        }
        ASSERT_NE(lean.site(), nullptr);
        if (t == 30) { // the dig is on the live window
            EXPECT_NEAR(lean.view().now->at(kMid + 12 - lean.view().originX, kMid - lean.view().originY).bedM, 1.0f, 0.01f);
        }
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

namespace {

// the sidecar file there and back, into a new World
void Reload(s0world::World& from, s0world::World& to, const char* name) {
    const std::string path = (std::filesystem::temp_directory_path() / name).string();
    s0world::Saved out, in;
    from.Save(out);
    ASSERT_TRUE(s0save::Save(path, out));
    ASSERT_EQ(s0save::Load(path, in), s0save::Result::Ok);
    EXPECT_EQ(in.totalUm(), out.totalUm());
    std::filesystem::remove(path);
    to.Restore(std::move(in));
}

// the lake, and a pit dug beside it (the source shows it after a load, as body->edits do)
Column LakeAndPit(int i, int j) {
    Column c = Lake(i, j);
    if (i >= kMid + 16 && i < kMid + 20 && j >= kMid && j < kMid + 4) c.bedUm = 1000000;
    return c;
}

std::vector<int64_t> Columns(const s0sites::Site& s) {
    std::vector<int64_t> um;
    for (int j = kMid - 32; j < kMid + 32; ++j)
        for (int i = kMid - 32; i < kMid + 32; ++i) um.push_back(s.waterUm(i, j));
    return um;
}

} // namespace

// (#5739) Dig, fill, save, load: the same water in the same columns.
TEST(S0World, ADugAndFilledPitLoadsColumnForColumn) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    const int64_t had = w.site()->totalUm(), m3 = s0spot::kUmPerM3;
    std::vector<swe::ColumnRock> dug;
    for (int j = kMid; j < kMid + 4; ++j)
        for (int i = kMid + 16; i < kMid + 20; ++i) dug.push_back({ i, j, { { 0, 1000000 } } });
    w.SetColumns(a, swe::RockOf::Ground, dug);
    Lockstep(w, a, Player(kMid));
    w.Pour(a, Over(kMid + 17, kMid + 1, 4.0f), 20 * m3, 5);
    for (int t = 0; t < 40; ++t) Lockstep(w, a, Player(kMid));
    s0world::World again(MakerOf(LakeAndPit));
    Reload(w, again, "s0world-pit.s0");
    const std::vector<int64_t> before = Columns(*w.site());
    EXPECT_GT(w.site()->waterUm(kMid + 17, kMid + 1), 0) << "the pit holds water";
    again.Step(a, Player(kMid), 0.0);
    ASSERT_NE(again.site(), nullptr);
    EXPECT_EQ(Columns(*again.site()), before);
    EXPECT_EQ(again.site()->totalUm(), had + 20 * m3);
    EXPECT_EQ(again.site()->massErrorUm(), 0);
}

namespace {

// the lake with a wall 3 columns thick built across it, and a bed dug out of it: what a hosted session leaves in the terrain
Column LakeWalledAndDug(int i, int j) {
    Column c = Lake(i, j);
    if (i >= kMid - 2 && i < kMid + 1 && j >= kMid - 10 && j < kMid) c.bedUm = 7000000; // over the water
    if (i >= kMid + 4 && i < kMid + 7 && j >= kMid + 4 && j < kMid + 7) c.bedUm = 1000000;
    return c;
}

} // namespace

// (#6067) Saved solo, hosted (the file stays), loaded solo over changed ground: no water stands in the wall or on it.
TEST(S0World, GroundChangedWhileHostedIsAppliedToTheSavedWater) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    const int64_t had = w.site()->totalUm();
    const std::vector<int64_t> before = Columns(*w.site());
    const int64_t dugBefore = w.site()->waterUm(kMid + 5, kMid + 5), walled = w.site()->waterUm(kMid - 1, kMid - 5);
    ASSERT_GT(walled, 1000000);
    s0world::World again(MakerOf(LakeWalledAndDug));
    Reload(w, again, "s0world-hosted.s0");
    const NetRole was = gNetRole;
    gNetRole = NetRole::Host;
    again.Step(a, Player(kMid), 0.0);
    gNetRole = was;
    ASSERT_EQ(again.site(), nullptr) << "hosted: no S0";
    again.Step(a, Player(kMid), 0.0);
    ASSERT_NE(again.site(), nullptr);
    const s0sites::Site& s = *again.site();
    EXPECT_EQ(s.totalUm(), had);
    EXPECT_EQ(s.massErrorUm(), 0);
    for (int j = kMid - 10; j < kMid; ++j)
        for (int i = kMid - 2; i < kMid + 1; ++i) EXPECT_EQ(s.waterUm(i, j), 0) << i << ", " << j;
    EXPECT_GT(s.waterUm(kMid - 3, kMid - 5), before[(size_t)(27 * 64 + 29)]) << "moved beside the wall";
    EXPECT_GE(s.waterUm(kMid + 5, kMid + 5), dugBefore) << "a dug bed keeps its water (and takes some of the wall's)";
    EXPECT_EQ(s.waterUm(kMid + 20, kMid), 0) << "none on the shore";
}

// (#6067) A new world gets the switch, a loaded one keeps its own.
TEST(S0World, ANewWorldGetsTheSwitch) {
    const bool was = s0world::WorldSetting();
    s0world::SetWorldSetting(false);
    s0world::StartWorldSetting(true, true);
    EXPECT_FALSE(s0world::WorldSetting()) << "from a save";
    s0world::StartWorldSetting(false, true);
    EXPECT_TRUE(s0world::WorldSetting());
    s0world::StartWorldSetting(false);
    EXPECT_EQ(s0world::WorldSetting(), s0world::kNewWorldS0);
    s0world::SetWorldSetting(was);
}

// (#5863) Site edits are not in the sidecar: after a load the rock comes from the source, made from the body's saved edits.
TEST(S0World, ADigSurvivesASaveAndLoad) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(PlanetMaker());
    const Vector3 start = Player(kMid, 32.0f);
    w.Step(a, start, 0.0);
    Lockstep(w, a, start);
    ASSERT_NE(w.view().now, nullptr);
    const float was = Bed(w, kMid + 8, kMid);
    Dig(a, Ground(a, kMid + 8, kMid), 3.0f);
    w.TerrainEdited(a, Ground(a, kMid + 8, kMid), 3.0f);
    for (int n = 0; n < 200 && w.waitingBlocks() > 0; ++n) Lockstep(w, a, start);
    Lockstep(w, a, start);
    const float dug = Bed(w, kMid + 8, kMid);
    EXPECT_LT(dug, was - 1.5f);
    s0world::World again(PlanetMaker());
    Reload(w, again, "s0world-dig.s0");
    again.Step(a, start, 0.0);
    Lockstep(again, a, start);
    ASSERT_NE(again.view().now, nullptr);
    EXPECT_NEAR(Bed(again, kMid + 8, kMid), dug, 0.001f);
}

// (#5739) What a column refused from a pourer that stopped, and a bucketful still queued: both are in the save.
TEST(S0World, WaterOnItsWayInSurvivesALoad) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    const int64_t had = w.site()->totalUm(), m3 = s0spot::kUmPerM3;
    w.Pour(a, Over(kMid, kMid, 4.5f), 3000 * m3, 5); // more than one column holds, and never again
    Lockstep(w, a, Player(kMid));
    ASSERT_GT(w.heldUm(), 0);
    EXPECT_EQ(w.Tip(a, Over(kMid + 4, kMid, 4.5f), m3, 1), s0world::kPending);
    s0world::World again(MakerOf(Lake));
    Reload(w, again, "s0world-owed.s0");
    again.Step(a, Player(kMid), 0.0);
    ASSERT_NE(again.site(), nullptr);
    EXPECT_EQ(again.heldUm(), 0);
    EXPECT_EQ(again.site()->totalUm(), had + 3001 * m3);
    EXPECT_EQ(again.site()->massErrorUm(), 0);
}

// (#5739) Every region is saved, the ones not visited since the load too; another world's body takes none.
TEST(S0World, ARegionNotVisitedSinceTheLoadStaysSaved) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    const int64_t had = w.site()->totalUm(), m3 = s0spot::kUmPerM3;
    w.Pour(a, Over(kMid, kMid, 4.5f), 7 * m3, 2);
    Lockstep(w, a, Player(kMid));
    const Vector3 far = Over(kMid + 2000, kMid, 6.0f);
    w.Step(a, far, 0.0);
    ASSERT_EQ(w.regions(), 2);
    s0world::World second(MakerOf(Lake));
    Reload(w, second, "s0world-two.s0");
    second.Step(a, far, 0.0);
    EXPECT_EQ(second.regions(), 1);
    s0world::World third(MakerOf(Lake));
    Reload(second, third, "s0world-two.s0"); // the first region passed through unbuilt
    third.Step(a, Player(kMid), 0.0);
    ASSERT_NE(third.site(), nullptr);
    EXPECT_EQ(third.site()->totalUm(), had + 7 * m3);

    HomeBody tb("s0w", 43u);
    s0world::World other(MakerOf(Lake));
    Reload(w, other, "s0world-two.s0");
    other.Step(tb.p, Player(kMid), 0.0);
    EXPECT_EQ(other.site()->totalUm(), had) << "another seed: a new region";
}

// (#4176) A region not visited since a version 2 sidecar loaded keeps its version 2 words in the version 3 file written over
// it, and they are still read as version 2.
TEST(S0World, AnUnvisitedVersion2RegionIsStillReadAfterASaveInVersion3) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    s0world::Saved old;
    w.Save(old);
    ASSERT_EQ(old.regions.size(), 1u);
    s0world::Stored& r = old.regions[0];
    r.words.clear();
    r.wet.clear();
    s0save::Io io(r.words);
    int64_t ledger[6] = { 750000, 0, 0, 0, 0, 0 }; // version 2: generated first, no `handed`, outbox or settled levels
    for (int64_t& v : ledger) io.value(v);
    uint64_t tiles = 1, seen[4] = { 3, 0, 0, 0 };  // columns (0, 0) and (1, 0), far from the player
    uint32_t tile = 0;
    io.value(tiles);
    io.value(tile);
    for (uint64_t& bits : seen) io.value(bits);
    for (int64_t um : { 500000, 250000 }) {
        int64_t bed = 2000000;
        io.value(um);
        io.value(bed);
    }
    r.um = 750000;
    const std::vector<uint8_t> words = r.words;

    s0world::World second(MakerOf(Lake)), third(MakerOf(Lake));
    second.Restore(std::move(old));
    Reload(second, third, "s0world-v2.s0"); // never built: written as version 3
    s0world::Saved again;
    third.Save(again);
    ASSERT_EQ(again.regions.size(), 1u);
    EXPECT_EQ(again.regions[0].words, words);
    third.Step(a, Player(kMid), 0.0);
    ASSERT_NE(third.site(), nullptr);
    EXPECT_EQ(third.site()->waterUm(0, 0), 500000);
    EXPECT_EQ(third.site()->waterUm(1, 0), 250000);
    EXPECT_EQ(third.site()->ledger().handed, 0);
    EXPECT_EQ(third.site()->outboxUm(), 0);
    EXPECT_EQ(third.site()->massErrorUm(), 0);
}

// (#5739) A saved region that finishes building after the player went back to another one does not take its place.
TEST(S0World, ALateRestoredRegionLeavesThePlayersOne) {
    HomeBody ta;
    Planetoid& a = ta.p;
    const Vector3 far = Over(kMid + 2000, kMid, 6.0f);
    s0world::World w(MakerOf(Lake));
    w.Step(a, far, 0.0);
    std::atomic<bool> hold{ false };
    JobSystem js(3);
    s0world::World again([&](const Planetoid& body, const s0world::Anchor& at) -> s0world::Job {
        const s0world::Job build = MakerOf(Lake)(body, at);
        return [&hold, build](s0world::Region& r, std::string& why) {
            while (hold.load()) std::this_thread::yield();
            return build(r, why);
        };
    }, &js);
    Reload(w, again, "s0world-late.s0");
    auto built = [&](Vector3 at) {
        do { again.Step(a, at, 0.0); again.Wait(); std::this_thread::yield(); } while (again.making());
    };
    built(Player(kMid));
    hold = true;
    again.Step(a, far, 0.0); // the saved region is on its way
    again.Step(a, Player(kMid), 0.0);
    const Vector3 edge = Over(8, kMid, 6.0f); // still the first region's, but not well inside
    Lockstep(again, a, edge, 0.0);
    hold = false;
    built(edge);
    again.Step(a, edge, 0.0);
    EXPECT_FALSE(again.making()) << "no third region over the first";
    EXPECT_EQ(again.regions(), 2);
}

namespace {

// (#5863) A basin 16 m square, bed at 2 m, in ground at 5 m, with 2 m of water generated in its western half.
Column HalfBasin(int i, int j) {
    Column c;
    const bool in = i >= kMid - 8 && i < kMid + 8 && j >= kMid - 8 && j < kMid + 8;
    c.bedUm = in ? 2000000 : 5000000;
    c.depthUm = in && i < kMid ? 2000000 : 0;
    return c;
}

// A wall of blocks one cell thick across the basin, along column kMid, 3 m high.
std::vector<int> Dam(Planetoid& body) {
    body.plots = std::make_unique<PlotSet>();
    Plot* pl = body.plots->createAt(1, Over(kMid, kMid, 2.0f));
    const s0world::Anchor a = s0world::AnchorAt({ 0, 1, 0 }, kR);
    const bool alongX = std::fabs(Vector3DotProduct(pl->east, a.north)) > std::fabs(Vector3DotProduct(pl->north, a.north));
    std::vector<int> parts;
    for (int y = 0; y < 6; ++y)
        for (int k = -18; k < 18; ++k)
            parts.push_back(pl->place(Part{ PartType::Cube, alongX ? Int3{ k, y, 0 } : Int3{ 0, y, k }, 0, 0 }));
    return parts;
}

int64_t EastOfDamUm(const s0world::World& w) {
    int64_t um = 0;
    for (int j = kMid - 8; j < kMid + 8; ++j)
        for (int i = kMid + 1; i < kMid + 8; ++i) um += w.site()->waterUm(i, j);
    return um;
}

constexpr int64_t kHalfBasinUm = 8 * 16 * 2000000LL;

} // namespace

// (#5863) A wall that stands before the first window holds the window's water; taken away, it lets it through; exact.
TEST(S0World, APlacedWallHoldsWaterAndRemovingItReleasesIt) {
    HomeBody ta;
    Planetoid& a = ta.p;
    const std::vector<int> dam = Dam(a);
    for (int p : dam) ASSERT_GE(p, 0);
    s0world::World w(MakerOf(HalfBasin));
    for (int t = 0; t < 200; ++t) Lockstep(w, a, Player(kMid));
    ASSERT_NE(w.site(), nullptr);
    EXPECT_EQ(EastOfDamUm(w), 0);
    const int64_t total = w.site()->totalUm();
    EXPECT_EQ(w.site()->massErrorUm(), 0);
    Plot& pl = *a.plots->plots.front();
    for (int p : dam) ASSERT_TRUE(pl.remove(p));
    for (int t = 0; t < 400; ++t) Lockstep(w, a, Player(kMid));
    EXPECT_GT(EastOfDamUm(w), kHalfBasinUm / 4);
    EXPECT_EQ(w.site()->totalUm(), total);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

// (#5863) A wall built while S0 did not run (a hosted session) is in before the saved water loads.
TEST(S0World, AWallBuiltBeforeALoadHoldsTheSavedWater) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::Saved saved;
    int64_t total = 0;
    {
        s0world::World w(MakerOf(HalfBasin));
        w.Step(a, Player(kMid), 0.0); // the generated water, at rest in the west
        ASSERT_NE(w.site(), nullptr);
        total = w.site()->totalUm();
        w.Save(saved);
    }
    Dam(a);
    // more than one Step's cells of parts elsewhere: the window waits for all of them
    Plot* pile = a.plots->createAt(2, Over(kMid, kMid + 20, 5.0f));
    ASSERT_NE(pile, nullptr);
    for (int y = 0; y < 8; ++y)
        for (int x = 0; x < 32; ++x)
            for (int z = 0; z < 16; ++z) ASSERT_GE(pile->place(Part{ PartType::Cube, { x, y, z }, 0, 0 }), 0);
    s0world::World w(MakerOf(HalfBasin));
    w.Restore(saved);
    w.Step(a, Player(kMid), 0.0);
    EXPECT_EQ(w.view().now, nullptr) << "a window before the parts were in";
    for (int t = 0; t < 200; ++t) Lockstep(w, a, Player(kMid));
    ASSERT_NE(w.site(), nullptr);
    EXPECT_EQ(EastOfDamUm(w), 0);
    EXPECT_EQ(w.site()->totalUm(), total);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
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
    EXPECT_EQ(w.Take(a, Over(kMid, kMid, 4.5f), 1.5f, 1000, 1), s0spot::kNotS0);
    gNetRole = was;
}

TEST(S0World, TheSwitchIsTheWorldsAndTheEnvOverridesIt) {
    const auto env = [](const char* v) { // nullptr: unset
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_WATER_S0", v ? v : "");
#else
        if (v) setenv("RAYLIBGAME_WATER_S0", v, 1);
        else unsetenv("RAYLIBGAME_WATER_S0");
#endif
    };
    const char* e = std::getenv("RAYLIBGAME_WATER_S0");
    const std::string envWas = e ? e : "";
    const bool settingWas = s0world::WorldSetting();
    const NetRole roleWas = gNetRole;
    EXPECT_FALSE(s0world::kNewWorldS0) << "off until the go";

    HomeBody ta;
    int made = 0;
    s0world::SetMaker(MakerOf(Lake, &made));
    const auto frame = [&](NetRole role) {
        gNetRole = role;
        s0world::Frame(&ta.p, Player(kMid), 0.0);
        const bool there = s0world::Active() != nullptr;
        s0world::Reset();
        gNetRole = roleWas;
        return there;
    };
    env(nullptr);
    s0world::SetWorldSetting(false);
    EXPECT_FALSE(frame(NetRole::Offline));
    s0world::SetWorldSetting(true);
    EXPECT_TRUE(frame(NetRole::Offline));
    EXPECT_FALSE(frame(NetRole::Host)) << "multiplayer is old water";
    EXPECT_FALSE(frame(NetRole::Client)) << "a joiner too";
    env("0");
    EXPECT_FALSE(frame(NetRole::Offline)) << "the way back";
    s0world::SetWorldSetting(false);
    env("1");
    EXPECT_TRUE(frame(NetRole::Offline));

    env(envWas.empty() ? nullptr : envWas.c_str());
    s0world::SetWorldSetting(settingWas);
    s0world::SetMaker(nullptr);
}
#endif
