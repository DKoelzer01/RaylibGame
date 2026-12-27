#include "s0world.h"
#include "rotationsources.h"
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
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <deque>
#include <map>
#include <thread>
#include <tuple>
#include <utility>

namespace s0world {
namespace {

constexpr double kTickS = 0.025; // s0snap::kTickS, exact in double
constexpr int kBlock = 4;           // (#5863) columns a side of one rescan: s0terrain's smallest rectangle
constexpr float kEditMarginM = 2.0f; // a stroke changes the density up to a lattice step past its radius
constexpr int kPartCells = 500, kPartColumns = 8;  // (#5863) a Step's budget for placed parts; 2000 cells took 2-7 ms of the main thread on a budget machine; (#6092) footprints make a cell dearer
constexpr int kPartColumnsFirst = 250;             // before a region's first window: nothing there to push water in
// (#5854) In the sidecar's `refused` list: an EarlyBook entry, not old water to give back.
constexpr uint64_t kEarlyBit = 1ull << 63;
// (#5854) The most one payment of a booked pour adds to a column; the rest goes to the next rings out.
constexpr int64_t kEarlyColumnUm = 1'000'000;
// (#5991) What is booked counts against a far take from this much past its reach: two discs that share a column are no
// further apart than one reach, the longest other one (the pump's 2.5 m) and the columns' own rounding.
constexpr float kFarBookM = 4.0f;
constexpr float kFarReadReachM = 2.5f; // the pump's: a place reads dry when a pump there gets nothing for the booked water

bool Covers(const s0sites::Config& c, int ox, int oy, int px, int py) { // Site::covers for a published window
    const int W = c.window, m = W / 8;
    auto in = [&](int p, int o, int n) { return p >= o + (o > 0 ? m : 0) && p < o + W - (o + W < n ? m : 0); };
    return in(px, ox, c.regionNx) && in(py, oy, c.regionNy);
}

} // namespace

Water WaterIn(const s0snap::Snapshot& s, const std::vector<uint8_t>* loaded, float x, float y, float z, float radiusM) {
    Water out;
    const float c = s.cellM, r = std::max(radiusM, 0.5f * c);
    auto column = [&](float at, int n) { return (int)std::clamp(std::floor(at / c), -1.0f, (float)n); };
    const int i0 = std::max(0, column(x - r, s.nx)), i1 = std::min(s.nx - 1, column(x + r, s.nx));
    const int j0 = std::max(0, column(y - r, s.ny)), j1 = std::min(s.ny - 1, column(y + r, s.ny));
    float m3 = 0, disc = 0, mx = 0, my = 0;
    for (int j = j0; j <= j1; ++j)
        for (int i = i0; i <= i1; ++i) {
            const float dx = (i + 0.5f) * c - x, dy = (j + 0.5f) * c - y;
            if (std::fabs(dx) > r || std::fabs(dy) > r || (loaded && !(*loaded)[(size_t)j * s.nx + i])) continue;
            const s0snap::Column& col = s.at(i, j);
            if (!(col.depthM > 0)) continue; // dry (surfM is NaN)
            const float wet = std::min(col.surfM, z + r) - std::max(col.surfM - col.depthM, z - r);
            if (!(wet > 0)) continue;
            const float v = wet * c * c;
            m3 += v;
            if (dx * dx + dy * dy > r * r) continue;
            disc += v;
            mx += v * col.velX;
            my += v * col.velY;
        }
    out.m3 = m3;
    const float moved = std::sqrt(mx * mx + my * my); // m^4/s
    out.flowM3s = moved / (2.0f * r);
    out.speedMs = disc > 0 ? moved / disc : 0.0f;
    return out;
}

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

void Saved::finish() {
    for (Stored& s : regions) {
        if (!s.moving) continue;
        s0save::Io io(s.words);
        io.list(s.moving->bytes());
        s.moving.reset();
    }
}

void Saved::io(s0save::Io& io) {
    if (io.saving()) finish();
    auto v3 = [&](Vector3& v) { io.value(v.x); io.value(v.y); io.value(v.z); };
    regions.resize(io.count(regions.size(), 64));
    for (Stored& s : regions) {
        io.value(s.body); io.value(s.seed);
        v3(s.anchor.up); v3(s.anchor.east); v3(s.anchor.north); io.value(s.anchor.radius);
        io.value(s.regionNx); io.value(s.regionNy); io.value(s.current); io.value(s.um); io.value(s.gen);
        io.list(s.words); io.list(s.wet);
    }
    refused.resize(io.count(refused.size(), 28));
    for (Back& b : refused) { io.value(b.body); v3(b.at); io.value(b.um); }
    if (io.saving() || io.version >= 6) io.value(toppedUpUm);
}

int64_t Saved::totalUm() const {
    int64_t um = 0;
    for (const Stored& s : regions) um += s.um;
    for (const Back& b : refused) um += b.um;
    return um;
}

// (#6244) None: the file's checksum already covers every byte, and a second serialisation and hash was 40% of the save.
uint64_t Saved::stateHash() const { return 0; }

// Applied in this order within a step, then by `who`: the same whatever order the calls came in.
struct World::Command {
    enum Kind : uint8_t { Edit, Early, Return, Receive, Pour, Tip, Scoop, Take, Source };
    // Source: the source `who` (its handle) in column (x, y) gives um a tick from now; um 0: it is gone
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

// um: Early: what of `sent` (signed) is still to do; Take, Scoop: what was removed; Tip: what went in (all or 0); Pour, Return, Receive: what was NOT accepted, of sent.
struct World::Result {
    int kind = 0;
    uint64_t who = 0, body = 0;
    Vector3 at{};
    int64_t um = 0, sent = 0;
    int64_t topped = 0; // Scoop: of the bucketful, what was not there (#6427)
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
    std::vector<int64_t> under;   // window * window: um the true bed lies under them (Site::underUm)
    std::vector<int64_t> ground;  // window * window: Site::groundUm; empty without detail
    std::vector<Result> results;  // of the commands applied since the last snapshot
    s0sites::FarTiles far;        // (#5991) "S0 only": what changed for the far reads (Site::farDelta)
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
    struct Spring { int i, j; int64_t um; int handle; };
    std::vector<Spring> springs; // region columns, um a tick; the natural ones (gSprings, handle 0) and AddSource's. Not saved
    std::set<uint32_t> wetTiles; // 16 x 16 columns that ever had water: a drained lake stays S0's, and dry
    const swe::Hybrid* seen = nullptr;
    int seenX = 0, seenY = 0;
    s0spot::TrickleBand band; // of the snapshots this publishes
    bool s0 = false;
    bool only = false;        // S0 only: water put into a dry window makes it answer
    int builds = -1;          // the site's moves() + rebuilds() at `generation`
    uint64_t generation = 0;
    uint64_t ran = 0;         // the window's own tickNo starts at 0 again after a move with no overlap
    std::vector<Result> results;

    void update() {
        if (near || site->building()) site->update(px, py);
    }

    // (#6205) water went in at (i, j): a window that was built dry answers from now on, as for a spring
    void wet(int i, int j) {
        if (!only) return;
        wetTiles.insert(((uint32_t)(j / 16) << 16) | (uint32_t)(i / 16));
        s0 = true;
    }

    void apply(const Command& c) {
        Result res{ (int)c.kind, c.who, c.body, c.at, 0, c.um };
        if (c.kind == Command::Pour || c.kind == Command::Return) res.at = { c.x, c.y, 0 }; // region columns
        const int i = (int)c.x, j = (int)c.y;
        switch (c.kind) {
        case Command::Edit: site->setColumns(c.what, c.cols); return;
        case Command::Early: { // (#5854) the nearest columns first; what no column takes stays booked
            int64_t left = c.um < 0 ? -c.um : c.um;
            for (int d = 0; d < cfg.window && left > 0; ++d)
                for (int y = -d; y <= d && left > 0; ++y)
                    for (int x = -d; x <= d && left > 0; x += std::abs(y) == d ? 1 : 2 * d) {
                        const int64_t did = std::max<int64_t>(0, c.um < 0 ? site->takeUm(i + x, j + y, left) : site->pourUm(i + x, j + y, std::min(left, kEarlyColumnUm)));
                        left -= did;
                        if (did > 0 && c.um > 0) { // a window that was built dry answers from now on, as for a spring
                            wetTiles.insert(((uint32_t)((j + y) / 16) << 16) | (uint32_t)((i + x) / 16));
                            s0 = true;
                        }
                    }
            res.um = c.um < 0 ? -left : left;
            break;
        }
        case Command::Source: {
            const int handle = (int)c.who;
            springs.erase(std::remove_if(springs.begin(), springs.end(), [&](const Spring& s) { return s.handle == handle; }), springs.end());
            if (c.um > 0) springs.push_back({ i, j, c.um, handle });
            return;
        }
        case Command::Return:
        case Command::Receive:
        case Command::Pour: {
            const int64_t put = std::max<int64_t>(0, site->pourUm(i, j, c.um));
            if (put > 0) wet(i, j);
            res.um = c.um - put;
            break;
        }
        case Command::Tip: {
            const int64_t put = std::max<int64_t>(0, site->pourUm(i, j, c.um));
            if (put < c.um && put > 0) site->takeUm(i, j, put);
            res.um = put < c.um ? 0 : c.um;
            if (res.um > 0) wet(i, j);
            break;
        }
        case Command::Scoop:
        case Command::Take: {
            const swe::Hybrid* w = site->window();
            if (!w) break;
            const int ox = site->originX(), oy = site->originY();
            std::vector<s0spot::Reachable> cols;
            s0spot::ReachColumns(*w, c.x - (float)ox, c.y - (float)oy, c.z, c.reach, w->g.config().cellMm * 1e-3f, cols,
                                 [&](int x, int y) { return std::pair{ site->countedUm(ox + x, oy + y), site->underUm(ox + x, oy + y) }; });
            if (c.kind == Command::Scoop) {
                int64_t could = 0;
                for (const s0spot::Reachable& r : cols) could += r.um;
                if (could < BucketLeastUm(c.um)) break;
            }
            for (const s0spot::Reachable& r : cols) {
                const int64_t want = std::min(c.um - res.um, r.um);
                if (want > 0) res.um += std::max<int64_t>(0, site->takeUm(ox + r.i, oy + r.j, want));
            }
            if (c.kind == Command::Scoop) { // decided above: a full bucket (#6427)
                res.topped = c.um - res.um;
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
        if (site->window() && !site->overdue()) spring(); // only before a tick that runs
        const bool did = site->tick(); // none while overdue
        stalled |= site->window() && !did;
        ran += did;
    }

    void spring() {
        for (const auto [i, j, um, handle] : springs) {
            if (!site->loaded(i, j)) continue;
            const int64_t room = kSpringStandUm - site->waterUm(i, j);
            if (room <= 0 || site->sourceUm(i, j, std::min(room, um)) <= 0) continue;
            wetTiles.insert(((uint32_t)(j / 16) << 16) | (uint32_t)(i / 16));
            s0 = true; // a window that was built dry answers from now on
        }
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
        if (only) site->farDelta(out.far);
        out.results.swap(results);
        results.clear();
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
        out.under.resize((size_t)W * W);
        out.ground.resize(detail ? (size_t)W * W : 0);
        for (int j = 0; j < W; ++j)
            for (int i = 0; i < W; ++i) {
                out.loaded[(size_t)j * W + i] = s.loaded(seenX + i, seenY + j);
                out.counted[(size_t)j * W + i] = s.countedUm(seenX + i, seenY + j);
                out.under[(size_t)j * W + i] = s.underUm(seenX + i, seenY + j);
                if (detail) out.ground[(size_t)j * W + i] = s.groundUm(seenX + i, seenY + j);
            }
    }
};

// (#6066) One edit's blocks, scanned by any number of threads. scan(k) gives the columns of block k; it runs on any of them,
// so it owns, unchanging, all it reads. Held by shared_ptr in every job.
struct World::EditBatch {
    EditBatch(size_t blocks, std::function<std::vector<swe::ColumnRock>(size_t)> fn) : blocks(blocks), scan(std::move(fn)), out(blocks) {}
    void Run() { // scans what nobody has taken yet
        for (size_t k; (k = next.fetch_add(1)) < blocks;) {
            out[k] = scan(k);
            done.fetch_add(1, std::memory_order_release);
        }
    }
    // Every block's columns in the order given: scans what is left (a busy or dropped job) and waits. Once, from one thread.
    std::vector<swe::ColumnRock> Take() {
        Run();
        SpinWaitBackoff([this] { return done.load(std::memory_order_acquire) == blocks; });
        std::vector<swe::ColumnRock> all;
        for (std::vector<swe::ColumnRock>& b : out) all.insert(all.end(), std::make_move_iterator(b.begin()), std::make_move_iterator(b.end()));
        return all;
    }
    const size_t blocks;
    const std::function<std::vector<swe::ColumnRock>(size_t)> scan;
    std::vector<std::vector<swe::ColumnRock>> out;
    std::atomic<size_t> next{ 0 }, done{ 0 };
};

struct World::Own {
    struct Back { int64_t um = 0; int x = 0, y = 0; }; // a refused pour and its column
    struct Hand { // water taken for a Take or a Scoop
        int64_t held = 0;   // what was removed: all that goes back
        int64_t topped = 0; // Scoop: the rest of the bucketful, which only a collect gets (#6427)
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
    uint64_t gen = 0; // Region::gen
    std::unique_ptr<s0async::StepRunner<Sim>> run;
    s0parts::Tracker parts; // (#5863) placed blocks and parts on their way to the site
    int natural = 0;        // gSprings' springs in this region
    bool primed = false;    // they are all in: the first window may be asked for
    uint64_t tag = 0;
    std::vector<uint8_t> had; // (#6079) regionNx * regionNy: in the loaded save, or covered since
    double carryUm = 0; // fraction of a um of the old water not yet poured
    double owedS = 0;
    int px = 0, py = 0;
    bool near = false, inflight = false, detailed = true;
    bool edited = false; // View::edited
    std::vector<Command> edits;
    std::deque<std::pair<int, int>> dirty; // (#5863) blocks to rescan, oldest first: (column / kBlock) east, north
    std::deque<std::pair<uint64_t, std::shared_ptr<EditBatch>>> batches; // (#6066) (tick to apply before, batch), oldest first
    std::map<std::pair<int, uint64_t>, Command> queued; // one a kind and `who`
    std::map<std::pair<int, uint64_t>, Hand> hands;     // (Command::Take or Scoop, who)
    std::map<std::tuple<uint64_t, int, int>, Back> returned; // refused pours, by who and column (#6427)
    struct Tipped { bool done = false; int64_t um = 0, sent = 0; int x = 0, y = 0; }; // a Tip: um went in, of sent
    std::map<uint64_t, Tipped> tips;                    // by who, until the bucket asks
    int64_t pouring = 0;                                // um of pour commands queued or in flight
    s0sites::FarCopy copy;                              // (#5991) the site as the far calls read it
    struct Ask { Vector3 at{}; float reach = 0; int64_t um = 0; }; // (#5991) a far Take or Scoop waiting for ServeFar
    std::map<std::pair<int, uint64_t>, Ask> asks;       // one a kind and `who`
    std::vector<Command> sent;                          // Early, Take and Scoop in the step in flight, for BookedNear

    const Shot* pub = nullptr; // the runner's latest(), a plain read for queries
    const Shot* shot() const { return pub; }
    void queuePour(Command::Kind kind, uint64_t who, float x, float y, int64_t um, uint64_t back = 0, Vector3 at = {}) {
        // (#6427) one command a column: water for two columns under one `who` stays two, else all of it went to the last
        std::pair<int, uint64_t> key{ kind, who };
        for (auto it = queued.find(key); it != queued.end() && ((int)it->second.x != (int)x || (int)it->second.y != (int)y); it = queued.find(key))
            key.first += 16; // past the kinds: only a slot of its own in the map
        Command& c = queued[key];
        c.kind = kind; c.who = who; c.x = x; c.y = y; c.um += um; c.body = back; c.at = at;
        pouring += um;
    }
};

// A region on its way. The job and pend share it; a dropped one is let go of and the job's result dies with it.
struct World::Pending {
    Job job;
    Region region;
    Anchor anchor;
    std::vector<Vector3> springs; // body-local, asked on the main thread
    std::string why;
    uint64_t body = 0;
    uint64_t netId = 0;
    uint32_t seed = 0;
    std::unique_ptr<Stored> from; // a saved region on its way back (a copy: kept holds it until the site has the water)
    Vector3 at{};
    std::shared_ptr<const TerrainDeltas> edits; // the body's, as the job reads them
    bool ok = false;
    std::atomic<bool> done{ false };
};

World::World(Maker m, JobSystem* js) : make(std::move(m)), jobs(js) {
    if (!jobs) own = std::make_unique<JobSystem>(1);
}
World::~World() = default;

bool World::Place(const Anchor& a, int nx, int ny, float floorRadius, Vector3 local, Point& out) {
    const float along = Vector3DotProduct(local, a.up);
    if (along <= 0) return false;
    out.x = Vector3DotProduct(local, a.east) / along * a.radius + 0.5f * (float)nx;
    out.y = Vector3DotProduct(local, a.north) / along * a.radius + 0.5f * (float)ny;
    out.z = Vector3Length(local) - floorRadius;
    return true;
}

bool World::Place(const Own& r, Vector3 local, Point& out) {
    return Place(r.anchor, r.cfg.regionNx, r.cfg.regionNy, r.floorRadius, local, out);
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
    p->edits = body.edits;
    // (the range reaches a region's corners and the highest spring)
    if (gSprings && Owns(body)) gSprings(body, Vector3Scale(p->anchor.up, radius), 1.5f * kPlanetRegion, p->springs);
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
    r->gen = p->region.gen;
    r->source = p->region.source;
    r->edited = p->from != nullptr; // (#5854)
    if (p->edits) // a chunk of the player's edits over or under the region
        for (const auto& [key, chunk] : p->edits->chunks) {
            int cx, cy, cz;
            TerrainDeltas::Unpack(key, cx, cy, cz);
            const float side = (float)kDeltaChunk * kVoxelSize;
            Point q;
            if (Place(*r, Vector3Scale({ cx + 0.5f, cy + 0.5f, cz + 0.5f }, side), q) && q.x > -side && q.y > -side &&
                q.x < (float)c.regionNx + side && q.y < (float)c.regionNy + side)
                r->edited = true;
        }
    static uint64_t serial = 0;
    r->tag = ++serial;
    auto sim = std::make_unique<Sim>();
    sim->cfg = c;
    sim->only = Only();
    sim->site = std::make_unique<s0sites::Site>(c, p->region.source, jobs);
    r->had.assign((size_t)c.regionNx * c.regionNy, 0);
    for (const Vector3& at : p->springs) {
        Point q;
        if (Place(*r, at, q) && q.x >= 0 && q.y >= 0 && q.x < (float)c.regionNx && q.y < (float)c.regionNy)
            sim->springs.push_back({ (int)q.x, (int)q.y, kSpringUmPerTick, 0 });
    }
    r->natural = (int)sim->springs.size();
    if (const Stored* from = p->from.get()) { // the water before the first update()
        s0save::Io io(from->words.data(), from->words.size());
        const bool sameGen = from->gen == p->region.gen; // (#6244) the columns left out are generated again
        if (sameGen && c.regionNx == from->regionNx && c.regionNy == from->regionNy) sim->site->saveIo(io);
        else io.fail();
        if (io.ok() && io.remaining() == 0 && sim->site->savedTotalUm() == from->um) {
            sim->wetTiles.insert(from->wet.begin(), from->wet.end());
            r->had = sim->site->storedColumns(); // before the first update()
        } else {
            // (#6244) the next save has this region's new water in its place: the file as it is now stays beside it
            const std::string aside = s0save::KeepAside(s0save::PathFor(WorldSavePath()));
            LOG_ERROR("World", "S0 water: %s: the saved water of a region (%lld um) is NOT loaded, it fills as new; %s %s\n",
                      sameGen ? "it does not fit" : "the terrain or water generator changed since this save", (long long)from->um,
                      aside.empty() ? "no copy could be made, the next save drops it" : "the file with it is kept as", aside.c_str());
            sim->site = std::make_unique<s0sites::Site>(c, p->region.source, jobs);
        }
        const auto it = std::find_if(kept.regions.begin(), kept.regions.end(), [&](const Stored& s) {
            return s.body == from->body && s.seed == from->seed && Vector3Equals(s.anchor.up, from->anchor.up);
        });
        if (it != kept.regions.end()) kept.regions.erase(it);
        if (!cur) cur = r.get(); // it stays the player's up to its edge, as before the save; one taken meanwhile keeps them
    }
    r->copy.source = p->region.source;
    r->copy.layers = c.layers;
    r->copy.generated = sim->site->generatedColumns(); // one cache: takeFar finds what the far calls waited for
    if (sim->only) { // (#5991) a loaded store, whole
        s0sites::FarTiles tiles;
        sim->site->farDelta(tiles);
        r->copy.put(tiles);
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
    s0parts::Ground ground; // (#6092)
    ground.nx = r.cfg.regionNx;
    ground.ny = r.cfg.regionNy;
    ground.point = [&r](Vector3 l, int64_t& x, int64_t& y, int64_t& z) {
        Point p;
        if (!Place(r, l, p) || !(p.z >= 0 && p.z < (float)r.cfg.layers)) return false;
        x = std::llround((double)p.x * 1e6);
        y = std::llround((double)p.y * 1e6);
        z = std::llround((double)p.z * 1e6);
        return true;
    };
    r.parts.Read(body.plots.get(), [&r](Vector3 l, int& i, int& j, int64_t& zUm) {
        Point p;
        if (!Place(r, l, p) || !(p.x >= 0 && p.y >= 0 && p.x < (float)r.cfg.regionNx && p.y < (float)r.cfg.regionNy &&
                                 p.z >= 0 && p.z < (float)r.cfg.layers)) return false;
        i = (int)p.x;
        j = (int)p.y;
        zUm = std::llround((double)p.z * 1e6);
        return true;
    }, kPartCells, &ground);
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
        for (auto& [key, c] : r.queued) {
            if (c.kind == Command::Early || c.kind == Command::Take || c.kind == Command::Scoop) r.sent.push_back(c);
            cmds.push_back({ at, std::move(c) });
        }
        r.edits.clear();
        r.queued.clear();
        while (!r.batches.empty() && r.batches.front().first < at + (uint64_t)ticks) { // the batch's own tick, inside this step
            PROFILE_SCOPE("s0: edit take");
            const uint64_t due = r.batches.front().first;
            Command c;
            c.what = swe::RockOf::Ground;
            c.cols = r.batches.front().second->Take();
            r.batches.pop_front();
            sent = { sent.sends + 1, (int)c.cols.size() };
            printf("s0: a terrain edit, %d columns in one send\n", sent.columns);
            cmds.push_back({ due, std::move(c) });
        }
    }
    r.edited |= !cmds.empty(); // (#5854) before the snapshot that has them
    r.run->submit(ticks, std::move(cmds));
    r.inflight = true;
}

void World::Collect(Own& r, bool wait) {
    if (!r.inflight) return;
    if (!r.run->poll()) {
        if (!wait) return;
        ++nWaited;
        r.run->wait();
    }
    r.inflight = false;
    r.pub = r.run->latest();
    r.copy.put(r.pub->far);
    r.sent.clear();
    if (r.pub->stalled) ++nBehind;
    Results(r, r.pub->results);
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

bool World::HoldForSave() {
    held = true;
    bool inflight = false;
    for (auto& r : all) {
        Collect(*r, false);
        inflight |= r->inflight;
    }
    return inflight;
}

void World::Wait() {
    for (auto& r : all) {
        Settle(*r);
        r->copy.generated->wait();
    }
    for (const Stored& s : kept.regions) {
        while (s.load && !s.load->done.load() && s.load.use_count() > 1) std::this_thread::yield();
        if (s.read) s.read->generatedColumns()->wait();
    }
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
        r->asks.clear();  // (#5991) a far one too: nothing was removed for it, its caller got nothing
        r->sent.clear();
        r->edited |= !r->edits.empty() || !r->batches.empty() || !r->queued.empty();
        // applied at once: a save must not move the sim clock
        r->run->withIdleSim([&](Sim& sim) {
            for (const Command& c : r->edits) sim.apply(c);
            for (const auto& [due, batch] : r->batches) { // (#6066) a save does not wait for the batch's tick
                Command c;
                c.what = swe::RockOf::Ground;
                c.cols = batch->Take();
                sim.apply(c);
            }
            r->batches.clear();
            for (const auto& [key, c] : r->queued)
                if (c.kind != Command::Take && c.kind != Command::Scoop) sim.apply(c);
            r->edits.clear();
            r->queued.clear();
            Results(*r, sim.results);
            sim.results.clear();
            // a refused or cancelled tip the bucket has not heard of yet: the save has the empty bucket, so the water is
            // written like a refused pour, and the bucket hears that it went in
            for (auto& [who, t] : r->tips) {
                if (t.um >= t.sent) continue;
                Own::Back& b = r->returned[{ who, t.x, t.y }];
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
            // (#6224) the save has no place for what is left: under S0 only it goes into the early book, over its column
            if (const Planetoid* p = r->returned.empty() ? nullptr : Planetoid::find(r->body); p && Owns(*p)) {
                for (const auto& [key, b] : r->returned) {
                    float z = 0;
                    if (const Shot* s = r->shot(); s && s->has) {
                        const int i = b.x - s->ox, j = b.y - s->oy;
                        if (i >= 0 && j >= 0 && i < r->cfg.window && j < r->cfg.window) z = s->water.at(i, j).bedM + 0.5f;
                    }
                    const Anchor& a = r->anchor;
                    const Vector3 d = Vector3Add(Vector3Scale(a.up, a.radius),
                                                 Vector3Add(Vector3Scale(a.east, (float)b.x + 0.5f - 0.5f * (float)r->cfg.regionNx),
                                                            Vector3Scale(a.north, (float)b.y + 0.5f - 0.5f * (float)r->cfg.regionNy)));
                    book.add(p->netId, Vector3Scale(Vector3Normalize(d), r->floorRadius + z), b.um);
                }
                r->returned.clear();
            }
            fn(*r, sim);
            if (sim.only) {
                s0sites::FarTiles tiles;
                sim.site->farDelta(tiles);
                r->copy.put(tiles);
            }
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
        s.gen = r.gen;
        s0save::Io io(s.words);
        s.um = sim.site->saveWords(io, s.moving);
        s.wet.assign(sim.wetTiles.begin(), sim.wetTiles.end());
        out.regions.push_back(std::move(s));
    });
    out.toppedUpUm = toppedUp;
    for (const Refused& f : refused) // (a body gone since takes its water with it)
        if (const Planetoid* p = Planetoid::find(f.body)) out.refused.push_back({ p->netId, f.at, f.um });
    for (const EarlyBook::Entry& e : book.list) out.refused.push_back({ e.body | kEarlyBit, e.at, e.um }); // (#5854)
}

void World::Restore(Saved in) {
    if (!all.empty() || pend) return;
    in.finish();
    toppedUp = in.toppedUpUm;
    for (auto it = in.refused.begin(); it != in.refused.end();) {
        if (!(it->body & kEarlyBit)) { ++it; continue; }
        book.add(it->body & ~kEarlyBit, it->at, it->um);
        it = in.refused.erase(it);
    }
    kept = std::move(in);
}

void World::Results(Own& r, const std::vector<Result>& results) {
    for (const Result& res : results) {
        switch (res.kind) {
        case Command::Early:
            r.pouring -= res.sent;
            book.add(res.body, res.at, res.um, r.pub ? r.pub->generation : 0);
            break;
        case Command::Take:
        case Command::Scoop: {
            Own::Hand& h = r.hands[{ res.kind, res.who }];
            h.held += res.um;
            h.waiting = false;
            h.topped += res.topped;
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
                Own::Back& b = r.returned[{ res.who, (int)res.at.x, (int)res.at.y }];
                b.um += res.um;
                b.x = (int)res.at.x;
                b.y = (int)res.at.y;
            }
            break;
        case Command::Receive:
            r.pouring -= res.sent;
            if (res.um > 0) refused.push_back({ res.body, res.at, res.um });
            break;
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
    ServeFar(); // (#5991) before the next submit: no window move or tick between the answer and the removal
    for (auto it = kept.refused.begin(); it != kept.refused.end();) { // its body has a runtime id again
        if (it->body != body.netId) { ++it; continue; }
        refused.push_back({ body.id, it->at, it->um });
        it = kept.refused.erase(it);
    }
    const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
    if (!pf) { Leave(); return 0; }
    ScanEdited(body, pf);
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
        r.edited |= !cols.empty();
        if (!cols.empty()) r.run->withIdleSim([&](Sim& sim) { sim.site->setColumns(swe::RockOf::Parts, cols); });
        if (!r.parts.Idle()) return 0;
        r.primed = true;
    }

    const Shot* s = r.shot();
    const bool has = s && s->has, building = s && s->building;
    r.owedS += simS * speed;
    const int maxTicks = kMaxTicksPerFrame * speed;
    const int due = (int)std::min((r.owedS + 1e-9) / kTickS, 1e6);
    if (r.inflight || held) { // the worker is behind, or a save waits: nothing is queued, the water's time slows
        if (due > 0 && has) ++nBehind;
        r.owedS = std::min(r.owedS, maxTicks * kTickS);
        return 0;
    }
    // no tick before the first window; without a pool the build is inside the tick
    const int n = has || !jobs ? std::min(due, maxTicks) : 0;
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
        if (n > 0) SendEarly(r, body);
        Submit(r, n);
        if (!jobs) Collect(r, true);
    }
    return n;
}

World::Own* World::At(const Planetoid& body, Vector3 local, Point& out, bool pour) const {
    if (gNetRole != NetRole::Offline || !cur || cur->body != body.id) return nullptr;
    Own& r = *cur;
    const Shot* s = r.shot();
    if (!s || !s->has || !(s->s0 || pour) || !r.near || !Covers(r.cfg, s->ox, s->oy, r.px, r.py)) return nullptr;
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
    const size_t q = (size_t)j * r->cfg.window + i;
    const float counted = (float)s.counted[q] * 1e-6f, bed = c.bedM - (float)s.under[q] * 1e-6f; // counted water fills from the true bed
    out = s0spot::Sample{};
    out.surfM = c.depthM > 0 ? c.surfM : counted > 0 ? bed + counted : NAN;
    if (const s0snap::CutColumn* cut = s.water.cutAt(i, j); cut && !cut->wet(p.x - std::floor(p.x), p.y - std::floor(p.y), c.surfM))
        out.surfM = NAN; // (#6092) the dry side of a wall that crosses the column
    out.bedM = bed;
    if (p.z < out.bedM - kBedSlackM) return false; // S0 has no layers below its bed yet
    out.heightM = p.z;
    out.underwater = p.z < out.surfM && p.z >= out.bedM; // false for a dry column (NaN)
    if (out.underwater && p.z >= c.bedM)
        out.velocity = Vector3Add(Vector3Scale(r->anchor.east, c.velX), Vector3Scale(r->anchor.north, c.velY));
    return true;
}

Water World::Around(const Planetoid& body, Vector3 local, float radiusM) const {
    Cover held;
    Point p;
    if (!Covering(body, held) || !Place(*cur, local, p)) return {};
    const Shot* s = cur->shot();
    const float c = s->water.cellM;
    return WaterIn(s->water, &s->loaded, (p.x - (float)s->ox) * c, (p.y - (float)s->oy) * c, p.z, radiusM);
}

bool World::River(const Planetoid& body, Vector3 local, Vector3 dir, float backM, s0snap::Section& out) const {
    out = s0snap::Section{};
    s0spot::Sample s;
    if (!Query(body, local, s)) return false;
    Point p;
    const Own* r = At(body, local, p);
    const Shot& shot = *r->shot();
    out = s0snap::SectionAt(shot.water, p.x - (float)shot.ox, p.y - (float)shot.oy, Vector3DotProduct(dir, r->anchor.east),
                            Vector3DotProduct(dir, r->anchor.north), backM);
    return true;
}

World::Gap World::GapAt(const Planetoid& body, Vector3 local) const {
    if (!cur || cur->body != body.id || !cur->shot() || !cur->shot()->has) return Gap::NoWindow;
    const Shot& s = *cur->shot();
    if (!Covers(cur->cfg, s.ox, s.oy, cur->px, cur->py)) return Gap::NoWindow; // (#5854) the player is past it
    Point p;
    if (!Place(*cur, local, p)) return Gap::Beyond;
    const int i = (int)std::floor(p.x) - s.ox, j = (int)std::floor(p.y) - s.oy, W = cur->cfg.window;
    if (i < 0 || j < 0 || i >= W || j >= W) return Gap::Beyond;
    if (!At(body, local, p)) return Gap::Other;
    const float bed = s.water.at(i, j).bedM - (float)s.under[(size_t)j * W + i] * 1e-6f;
    return p.z < bed - kBedSlackM ? Gap::UnderBed : Gap::Other;
}

bool PickPourColumn(float x, float y, float z, const std::function<bool(int, int, PourColumn&)>& column,
                    const std::function<bool(int, int, float)>& clear, int& outI, int& outJ) {
    struct Near { float d2; int j, i; };
    const int ci = (int)std::floor(x), cj = (int)std::floor(y);
    std::array<Near, 9> near;
    size_t n = 0;
    for (int j = cj - 1; j <= cj + 1; ++j)
        for (int i = ci - 1; i <= ci + 1; ++i) {
            const float dx = (float)i + 0.5f - x, dy = (float)j + 0.5f - y;
            near[n++] = { i == ci && j == cj ? -1.0f : dx * dx + dy * dy, j, i };
        }
    std::sort(near.begin(), near.end(), [](const Near& a, const Near& b) {
        return a.d2 != b.d2 ? a.d2 < b.d2 : a.j != b.j ? a.j < b.j : a.i < b.i;
    });
    for (const Near& c : near) {
        PourColumn col;
        if (!column(c.i, c.j, col) || z < col.bedM - kPourUnderM || z >= col.lidM + kPourOverM) continue;
        if (c.d2 >= 0 && !clear(c.i, c.j, std::min(std::max(z, col.bedM + 0.25f), col.lidM - 0.25f))) continue;
        outI = c.i;
        outJ = c.j;
        return true;
    }
    return false;
}

bool World::GroundAt(const Planetoid& body, Vector3 local) { return body.densityAt(local) >= ISO_LEVEL; }

bool World::PourAt(const Planetoid& body, const Own& r, Vector3 local, Point& p) const {
    const Shot& s = *r.shot();
    const int W = r.cfg.window;
    auto column = [&](int i, int j, PourColumn& out) {
        const int x = i - s.ox, y = j - s.oy;
        if (x < 0 || y < 0 || x >= W || y >= W || !s.loaded[(size_t)y * W + x]) return false;
        const s0snap::Column& c = s.water.at(x, y);
        out = { c.bedM - (float)s.under[(size_t)y * W + x] * 1e-6f, c.lidM };
        return true;
    };
    auto clear = [&](int i, int j, float z) { // the straight way from the point to over that column's middle
        const Anchor& a = r.anchor;
        const Vector3 d = Vector3Add(Vector3Scale(a.up, a.radius),
                                     Vector3Add(Vector3Scale(a.east, (float)i + 0.5f - 0.5f * (float)r.cfg.regionNx),
                                                Vector3Scale(a.north, (float)j + 0.5f - 0.5f * (float)r.cfg.regionNy)));
        const Vector3 to = Vector3Scale(Vector3Normalize(d), r.floorRadius + z);
        const int n = std::max(1, (int)std::ceil(Vector3Distance(local, to) / 0.2f));
        for (int k = 1; k <= n; ++k)
            if (solid(body, Vector3Lerp(local, to, (float)k / (float)n))) return false;
        return true;
    };
    int i = 0, j = 0;
    if (!PickPourColumn(p.x, p.y, p.z, column, clear, i, j)) return false;
    if (i != (int)std::floor(p.x) || j != (int)std::floor(p.y)) { p.x = (float)i + 0.5f; p.y = (float)j + 0.5f; }
    return true;
}

bool World::Books(const Planetoid& body, Vector3 local) const {
    if (!Owns(body)) return false;
    const Gap gap = GapAt(body, local);
    return gap == Gap::NoWindow || gap == Gap::Beyond;
}

// (#5991) A saved region's site for the far calls. Building it takes seconds, so a job does (without a job system: here).
// Far takes are single player only (FarOwner, Owns), so no peer's state hangs on when it is done.
void World::LoadFar(const Planetoid& body, Stored& s) {
    if (s.load && s.load.use_count() == 1 && !s.load->done.load()) s.load.reset(); // dropped unrun: again
    if (!s.load) {
        s.load = std::make_shared<FarLoad>();
        auto run = [out = s.load, job = make(body, s.anchor), words = s.words, gen = s.gen, um = s.um, nx = s.regionNx, ny = s.regionNy] {
            Region region;
            const bool ok = job && job(region, out->why);
            auto site = std::make_shared<s0sites::Site>(region.cfg, region.source);
            s0save::Io io(words.data(), words.size());
            if (ok && gen == region.gen && region.cfg.regionNx == nx && region.cfg.regionNy == ny) site->saveIo(io); // as Poll
            else io.fail();
            if (io.ok() && io.remaining() == 0 && site->savedTotalUm() == um) {
                out->site = std::move(site);
                out->floorRadius = region.floorRadius;
            }
            out->done.store(true);
        };
        if (jobs) {
            jobs->submit(1.0f, std::move(run), true);
            return; // the call that asks never gets it, however quick the worker is
        }
        run();
    }
    if (!s.load->done.load()) return;
    s.read = s.load->site;
    s.floorRadius = s.read ? s.load->floorRadius : -1.0f;
    if (!s.read) printf("s0: a saved region cannot be read, no far water there: %s\n", s.load->why.empty() ? "its water does not fit" : s.load->why.c_str());
    s.load.reset();
}

// (#5991) The water of the regions round `local`, as the far calls read it: a built region's copy, never its site (a step
// may be writing that one). A region not built since the load is read from its saved words, once, by LoadFar; the one
// being built for the player is left to Poll.
std::vector<World::FarView> World::FarViews(const Planetoid& body, Vector3 local, float reachM) {
    const float m = reachM + kFarBookM; // as far as BookedNear looks
    auto touches = [&](const Anchor& a, int nx, int ny) {
        Point p;
        return Place(a, nx, ny, 0, local, p) && p.x >= -m && p.y >= -m && p.x < (float)nx + m && p.y < (float)ny + m;
    };
    std::vector<FarView> views;
    for (auto& r : all) {
        if (r->body != body.id || !touches(r->anchor, r->cfg.regionNx, r->cfg.regionNy)) continue;
        views.insert(r.get() == cur ? views.begin() : views.end(), { r.get(), nullptr, r->anchor, r->floorRadius, r->cfg.regionNx, r->cfg.regionNy });
    }
    for (Stored& s : kept.regions) {
        if (s.body != body.netId || s.seed != body.seed || !touches(s.anchor, s.regionNx, s.regionNy)) continue;
        const bool making = pend && pend->from && pend->from->body == s.body && pend->from->seed == s.seed && Vector3Equals(pend->from->anchor.up, s.anchor.up);
        if (!s.read && s.floorRadius >= 0 && make && !making) LoadFar(body, s);
        views.push_back({ nullptr, s.read.get(), s.anchor, s.floorRadius, s.regionNx, s.regionNy });
    }
    return views;
}

bool World::FarReady(const FarView& v, int i, int j) const {
    return v.own ? v.own->copy.farReady(i, j, jobs) : v.site->farReady(i, j, jobs);
}

// A disc of this reach at `local` touches a saved region that cannot be read: no water known there, not the generated water
// (it may have been drained). One column more than the reach, for the disc's columns' rounding.
bool World::Unreadable(const std::vector<FarView>& views, Vector3 local, float reachM) {
    const float m = reachM + 1.0f;
    return std::any_of(views.begin(), views.end(), [&](const FarView& v) {
        Point p;
        return !v.own && !v.site && Place(v.anchor, v.nx, v.ny, 0, local, p) && p.x >= -m && p.y >= -m && p.x < (float)v.nx + m && p.y < (float)v.ny + m;
    });
}

// Of overlapping regions that store the column, the one with the least.
int World::FarColumn(const std::vector<FarView>& views, Vector3 local, int64_t& um, float& bedR, bool generatedToo) const {
    bool found = false, unknown = false;
    um = -1;
    for (const FarView& v : views) {
        Point p;
        int64_t has = 0, bed = 0;
        if ((!v.own && !v.site) || !Place(v.anchor, v.nx, v.ny, v.floorRadius, local, p) || !(p.x >= 0 && p.y >= 0 && p.x < (float)v.nx && p.y < (float)v.ny)) continue;
        const int i = (int)p.x, j = (int)p.y;
        const bool stored = v.own ? v.own->copy.holds(i, j) : v.site->holds(i, j);
        if (!stored) {
            if (!generatedToo || um >= 0) continue;
            if (!FarReady(v, i, j)) { unknown = true; continue; }
        }
        if (v.own) v.own->copy.columnWater(i, j, has, bed);
        else v.site->columnWater(i, j, has, bed);
        if (stored && found && has >= um) continue;
        um = has;
        bedR = v.floorRadius + (float)bed * 1e-6f;
        found |= stored;
    }
    return found ? 1 : unknown ? -1 : 0;
}

// The columns within reachM of `local` that hold water at its height (as GeneratedUm's reach), each in the region that
// answers for it (FarColumn's rule).
int World::FarDisc(const std::vector<FarView>& views, Vector3 local, float reachM, std::vector<FarCell>& out) const {
    out.clear();
    const float d = Vector3Length(local);
    Point p;
    const auto g = std::find_if(views.begin(), views.end(), [&](const FarView& v) { // its columns are the disc's
        return Place(v.anchor, v.nx, v.ny, v.floorRadius, local, p) && p.x >= 0 && p.y >= 0 && p.x < (float)v.nx && p.y < (float)v.ny;
    });
    if (g == views.end()) return -1;
    const int n = (int)reachM;
    bool pending = false; // every chunk the disc needs is asked for in one go
    for (int j = -n; j <= n; ++j)
        for (int i = -n; i <= n; ++i) {
            if ((float)(i * i + j * j) > reachM * reachM) continue;
            const float x = std::floor(p.x) + (float)i + 0.5f - 0.5f * (float)g->nx;
            const float y = std::floor(p.y) + (float)j + 0.5f - 0.5f * (float)g->ny;
            const Vector3 dir = Vector3Add(Vector3Scale(g->anchor.up, g->anchor.radius),
                                           Vector3Add(Vector3Scale(g->anchor.east, x), Vector3Scale(g->anchor.north, y)));
            const Vector3 at = Vector3Scale(Vector3Normalize(dir), d);
            FarCell best{ -1, 0, 0, 0, 0 };
            bool found = false, unknown = false;
            float bedR = 0;
            for (size_t k = 0; k < views.size(); ++k) {
                const FarView& v = views[k];
                Point q;
                int64_t has = 0, bed = 0;
                if ((!v.own && !v.site) || !Place(v.anchor, v.nx, v.ny, v.floorRadius, at, q) || !(q.x >= 0 && q.y >= 0 && q.x < (float)v.nx && q.y < (float)v.ny)) continue;
                const bool stored = v.own ? v.own->copy.holds((int)q.x, (int)q.y) : v.site->holds((int)q.x, (int)q.y);
                if (!stored) {
                    if (best.view >= 0) continue;
                    if (!FarReady(v, (int)q.x, (int)q.y)) { unknown = true; continue; }
                }
                if (v.own) v.own->copy.columnWater((int)q.x, (int)q.y, has, bed);
                else v.site->columnWater((int)q.x, (int)q.y, has, bed);
                if (stored && found && has >= best.um) continue;
                best = { (int)k, (int)q.x, (int)q.y, has, (int64_t)std::llround((double)v.floorRadius * 1e6) + bed + has };
                bedR = v.floorRadius + (float)bed * 1e-6f;
                found |= stored;
            }
            pending |= unknown && !found;
            if (best.um > 0 && bedR <= d + reachM && bedR + (float)best.um * 1e-6f >= d - reachM) out.push_back(best);
        }
    return pending ? -2 : (int)(g - views.begin());
}

// Booked at `local` and round it, and on its way between the book and a site: a payment not applied yet, and what the window
// has been asked to take there.
int64_t World::BookedNear(const Planetoid& body, Vector3 local, float reachM) const { return BookedNear(body.id, body.netId, local, reachM); }

int64_t World::BookedNear(uint64_t body, uint64_t netId, Vector3 local, float reachM) const {
    const float range = reachM + kFarBookM;
    int64_t um = book.near(netId, local, range);
    for (const auto& r : all) {
        Point p;
        if (r->body != body || !Place(*r, local, p)) continue;
        auto count = [&](const Command& c) {
            if (c.kind == Command::Early && LevelDistance(c.at, local) <= range) um += c.um;
            if ((c.kind == Command::Take || c.kind == Command::Scoop) && std::hypot(c.x - p.x, c.y - p.y) <= range) um -= c.um;
        };
        for (const auto& [key, c] : r->queued) count(c);
        for (const Command& c : r->sent) count(c);
    }
    return um;
}

// (#5991) The one far answer, for takes and reads: um a take of this reach at `local` can have.
int64_t World::FarThere(const Planetoid& body, const std::vector<FarView>& views, Vector3 local, float reachM) const {
    if (Unreadable(views, local, reachM)) return 0;
    std::vector<FarCell> cells;
    const int centre = FarDisc(views, local, reachM, cells);
    if (centre == -2) return 0; // (#5991) on its way
    if (centre < 0) return generated(body, local, reachM) + BookedNear(body, local, reachM);
    int64_t there = 0;
    for (const FarCell& c : cells) there += c.um;
    return there + BookedNear(body, local, reachM);
}

bool World::FarLevel(const Planetoid& body, Vector3 local, float& surfR, float& bedR) {
    if (!Books(body, local)) return false;
    const std::vector<FarView> views = FarViews(body, local, kFarReadReachM);
    const float d = Vector3Length(local);
    if (Unreadable(views, local, kFarReadReachM)) {
        surfR = NAN;
        bedR = d;
        return true;
    }
    const int64_t booked = BookedNear(body, local, kFarReadReachM);
    int64_t um = 0;
    float bed = 0;
    const int column = FarColumn(views, local, um, bed, booked < 0); // the generated one only tells a debt what to lower
    if (column < 0) { // not known
        surfR = NAN;
        bedR = d;
        return true;
    }
    const bool visited = column == 1;
    if (visited && d < bed - kBedSlackM) return false; // under the bed: cave water, not S0's
    int64_t there = 1;
    if (booked < 0) // at the column's surface, so the same at every height
        there = FarThere(body, views, um > 0 ? Vector3Scale(Vector3Normalize(local), bed + (float)um * 1e-6f) : local, kFarReadReachM);
    if (!visited && !(booked < 0 && (um > 0 || there <= 0))) return false;
    bedR = um >= 0 ? bed : d;
    // lowered by the booked share of what a take there would see without the book
    if (booked < 0 && um > 0) um = there > 0 ? (int64_t)((double)um * (double)there / (double)(there - booked)) : 0;
    surfR = there > 0 && um > 0 ? bed + (float)um * 1e-6f : NAN;
    return true;
}

int64_t World::BookTake(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm, bool bucket) {
    const int64_t there = FarThere(body, FarViews(body, local, reachM), local, reachM);
    const int64_t got = std::clamp<int64_t>(there, 0, std::max<int64_t>(0, wantUm));
    if (bucket && got < BucketLeastUm(wantUm)) return 0;
    book.add(body.netId, local, -got);
    if (!bucket) return got;
    lastTopped = wantUm - got;
    toppedUp += lastTopped;
    return wantUm;
}

World::Own* World::FarOwner(const Planetoid& body, Vector3 local, Point& out) const {
    auto holds = [&](const Own& r) {
        return r.body == body.id && Place(r, local, out) && out.x >= 0 && out.y >= 0 && out.x < (float)r.cfg.regionNx && out.y < (float)r.cfg.regionNy;
    };
    if (gNetRole != NetRole::Offline) return nullptr;
    if (cur && holds(*cur)) return cur;
    for (const auto& r : all)
        if (holds(*r)) return r.get();
    return nullptr;
}

// Take's and Scoop's protocol, with ServeFar in the step's place. A window command still queued for `who` is given up.
int64_t World::FarAsk(Own& r, const Point& p, Vector3 local, float reachM, int64_t wantUm, uint64_t who, bool scoop) {
    const std::pair<int, uint64_t> key{ scoop ? Command::Scoop : Command::Take, who };
    Own::Hand& h = r.hands[key];
    const int64_t got = scoop ? 0 : std::clamp<int64_t>(wantUm, 0, h.held);
    h.held -= got;
    h.x = p.x; h.y = p.y; h.z = p.z;
    h.used = r.shot() ? r.shot()->ran : 0;
    if (r.queued.erase(key)) h.waiting = false;
    const auto pending = r.asks.find(key);
    if (pending != r.asks.end()) pending->second = { local, reachM, wantUm - h.held }; // as of the last call
    else if (!h.waiting && wantUm > h.held) {
        r.asks[key] = { local, reachM, wantUm - h.held };
        h.waiting = true;
    }
    return scoop ? kPending : got;
}

// Draws um from the disc's columns, the highest surfaces first, down to one level: a far read of any of them then shows the
// disc's share gone. Returns what was drawn (less: a column of a region not built cannot be drawn from).
int64_t World::DrawFar(const std::vector<FarView>& views, const std::vector<FarCell>& cells, int64_t um) {
    int64_t lo = INT64_MAX, hi = INT64_MIN, have = 0;
    for (const FarCell& c : cells) {
        lo = std::min(lo, c.surfUm - c.um);
        hi = std::max(hi, c.surfUm);
        have += c.um;
    }
    um = std::min(um, have);
    if (um <= 0) return 0;
    auto over = [](const FarCell& c, int64_t level) { return std::clamp<int64_t>(c.surfUm - level, 0, c.um); };
    while (lo < hi) { // the lowest level with no more than um over it
        const int64_t mid = lo + (hi - lo) / 2;
        int64_t sum = 0;
        for (const FarCell& c : cells) sum += over(c, mid);
        if (sum > um) lo = mid + 1; else hi = mid;
    }
    int64_t rest = um;
    for (const FarCell& c : cells) rest -= over(c, lo);
    int64_t drawn = 0;
    std::map<Own*, std::vector<std::pair<int, int>>> touched;
    for (const FarCell& c : cells) {
        int64_t want = over(c, lo);
        if (rest > 0 && over(c, lo - 1) > want) { ++want; --rest; }
        Own* r = views[(size_t)c.view].own;
        if (want <= 0 || !r) continue;
        r->run->withIdleSim([&](Sim& sim) { drawn += sim.site->takeFar(c.i, c.j, want); });
        touched[r].push_back({ c.i, c.j });
    }
    for (auto& [r, columns] : touched) {
        r->edited = true; // (#5854)
        r->run->withIdleSim([&](Sim& sim) {
            s0sites::FarTiles tiles;
            sim.site->farTiles(columns, tiles);
            r->copy.put(tiles);
        });
    }
    return drawn;
}

// In the order of kind and `who`: the same whatever order the calls came in, and each sees what the ones before it left.
void World::ServeFar() {
    for (auto& r : all) {
        if (r->inflight) continue;
        for (auto it = r->asks.begin(); it != r->asks.end();) {
            const auto [kind, who] = it->first;
            const Own::Ask& a = it->second;
            // every built region the disc can read must be idle
            std::vector<FarView> views;
            bool busy = false;
            for (auto& o : all) {
                Point p;
                const float m = a.reach + kFarBookM;
                if (o->body != r->body || !Place(*o, a.at, p) || !(p.x >= -m && p.y >= -m && p.x < (float)o->cfg.regionNx + m && p.y < (float)o->cfg.regionNy + m)) continue;
                busy |= o->inflight;
            }
            if (busy) { ++it; continue; }
            const Planetoid* body = Planetoid::find(r->body);
            int64_t got = 0, topped = 0;
            if (body) {
                views = FarViews(*body, a.at, a.reach);
                const int64_t want = std::clamp<int64_t>(FarThere(*body, views, a.at, a.reach), 0, a.um);
                if (want > 0 && !(kind == Command::Scoop && want < BucketLeastUm(a.um))) {
                    std::vector<FarCell> cells;
                    FarDisc(views, a.at, a.reach, cells);
                    got = want;
                    // what the disc's sites cannot give (booked pours, a region not built) is booked
                    if (const int64_t rest = want - DrawFar(views, cells, want); rest > 0) book.add(r->netId, a.at, -rest);
                    if (kind == Command::Scoop) topped = a.um - want; // a full bucket (#6427)
                }
            }
            Own::Hand& h = r->hands[{ kind, who }];
            h.held += got;
            h.topped += topped;
            h.waiting = false;
            h.used = r->shot() ? r->shot()->ran : 0;
            it = r->asks.erase(it);
        }
    }
}

void World::SendEarly(Own& r, const Planetoid& body) {
    static uint64_t serial = 0; // a `who` of its own for every command
    const Shot* s = r.shot();
    if (!s || !s->has || !Covers(r.cfg, s->ox, s->oy, r.px, r.py)) return;
    for (auto it = book.list.begin(); it != book.list.end();) {
        Point p;
        if (it->body != body.netId || it->tried == s->generation || !Place(r, it->at, p) || !(p.x >= (float)s->ox && p.y >= (float)s->oy &&
                p.x < (float)(s->ox + r.cfg.window) && p.y < (float)(s->oy + r.cfg.window))) { ++it; continue; }
        // (#2089) an outlet's water under a roof or over one stays booked. Under 1 m over the floor: booked with no height
        if (it->um > 0 && p.z >= 1.0f && !PourAt(body, r, it->at, p)) { it->tried = s->generation; ++it; continue; }
        Command c;
        c.kind = Command::Early; c.who = ++serial; c.x = p.x; c.y = p.y; c.um = it->um; c.body = it->body; c.at = it->at;
        r.queued[{ Command::Early, c.who }] = c;
        r.pouring += it->um;
        it = book.list.erase(it);
    }
}

int64_t World::Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm, uint64_t who) {
    Point p;
    Own* r = At(body, local, p);
    if (!r) {
        if (!Books(body, local)) return s0spot::kNotS0;
        if (Own* far = FarOwner(body, local, p)) return FarAsk(*far, p, local, reachM, wantUm, who, false);
        return BookTake(body, local, reachM, wantUm, false);
    }
    Own::Hand& h = r->hands[{ Command::Take, who }];
    if (r->asks.erase({ Command::Take, who })) h.waiting = false; // (#5991) a far one not served: the window's in its place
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

int64_t World::DropTopUp() {
    const int64_t um = std::exchange(lastTopped, 0);
    toppedUp -= um;
    return um;
}

int64_t World::Scoop(const Planetoid& body, Vector3 local, float reachM, int64_t um, uint64_t who) {
    lastTopped = 0;
    for (auto& r : all) { // decided or on its way: wherever the player has gone since
        const auto it = r->hands.find({ Command::Scoop, who });
        if (it == r->hands.end()) continue;
        if (it->second.waiting) return kPending;
        // (#6427) only now is the top-up given out: a hand a save or the expiry empties returns what was removed
        lastTopped = it->second.topped;
        toppedUp += lastTopped;
        const int64_t got = it->second.held + lastTopped;
        r->hands.erase(it);
        return got;
    }
    Point p;
    Own* r = At(body, local, p);
    if (!r) {
        if (!Books(body, local)) return s0spot::kNotS0;
        if (Own* far = FarOwner(body, local, p)) return FarAsk(*far, p, local, reachM, um, who, true);
        return BookTake(body, local, reachM, um, true);
    }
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
    Own* r = At(body, local, p, Owns(body)); // (#6205) under S0 only a dry window takes a pour
    if (!r) {
        if (!Books(body, local)) return s0spot::kNotS0;
        book.add(body.netId, local, std::max<int64_t>(0, um));
        return std::max<int64_t>(0, um);
    }
    if (um <= 0 || !PourAt(body, *r, local, p)) return 0; // (#2089) refused: the pipes keep it
    r->queuePour(Command::Pour, who, p.x, p.y, um);
    int64_t back = 0;
    if (const auto it = r->returned.find({ who, (int)p.x, (int)p.y }); it != r->returned.end()) {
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
    Own* r = At(body, local, p, Owns(body)); // (#6205) under S0 only a dry window takes a pour
    if (!r) {
        if (!Books(body, local)) return s0spot::kNotS0;
        book.add(body.netId, local, um);
        return um;
    }
    if (!PourAt(body, *r, local, p)) return 0; // (#2089) refused: the bucket stays full
    Command c;
    c.kind = Command::Tip; c.who = who; c.x = p.x; c.y = p.y; c.um = um;
    r->queued[{ Command::Tip, who }] = c;
    r->tips[who] = { false, 0, um, (int)p.x, (int)p.y };
    return kPending;
}

int World::AddSource(const Planetoid& body, Vector3 local, float rateM3s, uint64_t who) {
    if (gNetRole != NetRole::Offline || !cur || cur->body != body.id || !cur->shot() || !cur->shot()->has) return -1;
    if (!(rateM3s > 0 && rateM3s <= 1e6f)) return -1;
    const int64_t um = std::llround((double)rateM3s * 1e6 * kTickS); // on a 1 m^2 column, as the springs
    Point p;
    if (um <= 0 || !Place(*cur, local, p) || !(p.x >= 0 && p.y >= 0)) return -1;
    const Shot& s = *cur->shot();
    const int i = (int)p.x - s.ox, j = (int)p.y - s.oy, W = cur->cfg.window;
    if (i < 0 || j < 0 || i >= W || j >= W || !s.loaded[(size_t)j * W + i]) return -1;
    auto it = std::find_if(added.begin(), added.end(), [&](const Added& a) { return a.who == who; });
    if (it != added.end() && it->region != cur) {
        RemoveSource(it->handle);
        it = added.end();
    }
    const int handle = it != added.end() ? it->handle : ++lastHandle;
    if (it == added.end()) added.push_back({ handle, who, cur });
    Command c;
    c.kind = Command::Source; c.who = (uint64_t)handle; c.x = p.x; c.y = p.y; c.um = um;
    cur->edits.push_back(std::move(c));
    return handle;
}

bool World::RemoveSource(int handle) {
    const auto it = std::find_if(added.begin(), added.end(), [&](const Added& a) { return a.handle == handle; });
    if (it == added.end()) return false;
    Command c;
    c.kind = Command::Source; c.who = (uint64_t)handle;
    it->region->edits.push_back(std::move(c));
    added.erase(it);
    return true;
}

int World::SourceCount() const {
    int n = (int)added.size();
    for (const auto& r : all) n += r->natural;
    return n;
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
    r.edited = true; // (#5854) at once: its water follows later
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
    for (const auto& r : all) {
        n += (int)r->dirty.size();
        for (const auto& [due, batch] : r->batches) n += (int)batch->blocks;
    }
    return n;
}

// (#6066) All marked blocks of each region go to jobs as one batch. Submit sends it, at the tick set here.
void World::ScanEdited(const Planetoid& body, const std::shared_ptr<const PlanetField>& field) {
    for (auto& r : all) {
        if (r->body != body.id || r->dirty.empty()) continue;
        PROFILE_SCOPE("s0: edited columns");
        std::vector<std::pair<int, int>> blocks(r->dirty.begin(), r->dirty.end());
        r->dirty.clear();
        const size_t count = blocks.size();
        // the jobs own all they read: the field and this moment's edits (both immutable) and copies of the rest
        auto batch = std::make_shared<EditBatch>(count,
            [field, edits = body.edits, blocks = std::move(blocks), frame = s0terrain::Frame{ r->anchor.up, r->anchor.east, r->anchor.north },
             nx = r->cfg.regionNx, ny = r->cfg.regionNy, floorM = r->floorRadius - field->radius, nz = r->cfg.layers](size_t n) {
                const auto [bx, by] = blocks[n];
                s0terrain::Rect rect;
                rect.frame = frame;
                rect.i0 = bx * kBlock - nx / 2;
                rect.j0 = by * kBlock - ny / 2;
                rect.nx = rect.ny = kBlock;
                rect.floorM = floorM;
                rect.nz = nz;
                s0terrain::Table t;
                std::string why;
                std::vector<swe::ColumnRock> cols;
                if (!s0terrain::SampleGround(*field, edits.get(), rect, t, &why, nullptr, 1)) return cols;
                for (int j = 0; j < kBlock; ++j)
                    for (int i = 0; i < kBlock; ++i) {
                        cols.push_back({ bx * kBlock + i, by * kBlock + j, s0terrain::ColumnSpans(t, i, j) });
                        cols.back().underSea = t.underSea[(size_t)j * kBlock + i] != 0; // (#5854)
                    }
                return cols;
            });
        r->batches.push_back({ r->run->nextTick() + kEditTicks, batch });
        if (!jobs) continue; // scanned in Submit
        const size_t n = std::min(count, (size_t)std::clamp((int)jobs->threadCount() / 2, 1, 4));
        for (size_t k = 0; k < n; ++k) jobs->submit(0.0f, [batch] { batch->Run(); }, true);
    }
}

int64_t World::heldUm() const {
    int64_t um = 0;
    for (const auto& r : all) {
        um += r->pouring;
        for (const auto& [key, h] : r->hands) um += h.held;
        for (const auto& [key, back] : r->returned) um += back.um;
    }
    for (const Refused& f : refused) um += f.um;
    for (const Saved::Back& b : kept.refused) um += b.um;
    return um + book.sum();
}

std::vector<Refused> World::TakeRefused() { return std::exchange(refused, {}); }

bool World::BookRefused(uint64_t body, Vector3 at, double um) {
    if (!Only()) return false;
    const Planetoid* p = Planetoid::find(body);
    if (p && !Owns(*p)) return false;
    // under 1 um: what Receive carries itself (carryUm), not to be counted twice
    if (um < 1.0) return true;
    const double exact = um + bookCarryUm;
    const int64_t n = (int64_t)exact;
    bookCarryUm = exact - (double)n;
    if (p) book.add(p->netId, at, n);
    else refused.push_back({ body, at, n }); // no body by that id now: held, asked again
    return true;
}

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
    v.under = &s.under;
    v.groundUm = &s.ground;
    v.edited = cur->edited;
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
    const Shot& s = *cur->shot();
    const int W = cur->cfg.window, ox = s.ox, oy = s.oy;
    auto beds = std::make_shared<std::vector<float>>((size_t)W * W); // the true beds, edits in (Query's)
    auto held = std::make_shared<std::vector<uint8_t>>((size_t)W * W); // (#6079) S0's copy is the truth there
    for (int j = 0; j < W; ++j)
        for (int i = 0; i < W; ++i) {
            const size_t q = (size_t)j * W + i;
            (*beds)[q] = s.water.at(i, j).bedM - (float)s.under[q] * 1e-6f;
            const int x = ox + i, y = oy + j;
            (*held)[q] = s.water.at(i, j).depthM > 0 || s.counted[q] > 0;
            if (x < 0 || y < 0 || x >= now.regionNx || y >= now.regionNy) continue;
            uint8_t& had = cur->had[(size_t)y * now.regionNx + x];
            (*held)[q] |= had;
            if (x >= now.x0 && y >= now.y0 && x < now.x1 && y < now.y1) had = 1; // covered from here on
        }
    // the source's chunks are read where the old sim has water, and kept for the next cell
    auto chunks = std::make_shared<std::map<std::pair<int, int>, std::vector<s0sites::Column>>>();
    return [now, was, chunks, beds, held, W, ox, oy, source = cur->source](Vector3 local) {
        const float along = Vector3DotProduct(local, now.anchor.up);
        if (along <= 0) return -1;
        const float z = Vector3Length(local) - now.floorRadius;
        const float x = Vector3DotProduct(local, now.anchor.east) / along * now.anchor.radius + 0.5f * (float)now.regionNx;
        const float y = Vector3DotProduct(local, now.anchor.north) / along * now.anchor.radius + 0.5f * (float)now.regionNy;
        if (!(z >= 0 && z < (float)now.layers && x >= (float)now.x0 && y >= (float)now.y0 && x < (float)now.x1 && y < (float)now.y1)) return -1;
        const int i = (int)x, j = (int)y;
        if (i >= was.x0 && i < was.x1 && j >= was.y0 && j < was.y1) return -1; // covered before: handed over then
        if (z < (*beds)[(size_t)(j - oy) * W + (i - ox)] - kBedSlackM) return -1; // cave water stays: Query asks the old sim
        std::vector<s0sites::Column>& c = (*chunks)[{ i / s0sites::kChunk, j / s0sites::kChunk }];
        if (c.empty()) {
            c.resize((size_t)s0sites::kChunk * s0sites::kChunk);
            source->chunk(i / s0sites::kChunk, j / s0sites::kChunk, c.data());
        }
        if (c[(size_t)(j % s0sites::kChunk) * s0sites::kChunk + i % s0sites::kChunk].depthUm > 0) return -1;
        const int key = j * now.regionNx + i;
        return (*held)[(size_t)(j - oy) * W + (i - ox)] ? key | kOldCopy : key;
    };
}

int64_t World::Receive(uint64_t tag, int key, double um, uint64_t body, Vector3 at) {
    if (key & kOldCopy) { // all of it dealt with: nothing goes back to the old sim
        oldCopy += um;
        return (int64_t)std::ceil(um);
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
bool gShown = false, gCallerDrawn = false, gCallerSet = false; // the game pass's, a caller's (Drawn)
std::atomic<std::thread::id> gWorldThread{}; // the one that made gWorld and steps it
bool gWorldSetting = false; // the world in play (SetWorldSetting)

// (#5739) The sidecar, s0save::gHost. A loaded file waits here for the World; without one (S0 off) the file stays.
std::unique_ptr<Saved> gLoaded;

s0save::Site* SaveCurrent() {
    static Saved out;
    if (!gWorld) return nullptr;
    out = Saved{};
    gWorld->Save(out);
    return out.regions.empty() && out.refused.empty() && !out.toppedUpUm && !gWorld->earlyBook().used ? nullptr : &out;
}
void SaveLoaded() {
    gWorldThread.store(std::this_thread::get_id());
    gLoaded = std::make_unique<Saved>();
    const std::string path = s0save::PathFor(WorldSavePath());
    uint64_t serial = 0;
    const s0save::Result res = s0save::Load(path, *gLoaded, &serial);
    if (res == s0save::Result::Ok) { s0save::CheckSerial(path, serial); return; } // (#6244) older water is kept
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

// The old sim's water into the window (s0world.h): asks for the newly covered columns, pours what came back.
void HandOver(const Planetoid& body) {
    const double unitM3 = (double)WaterField::CellVolume() / 255.0;
    // what a column had no room for (or a region gone since) goes back to the old sim, to the whole unit;
    // (#6224) under S0 only the old sim refuses water, so it is booked instead
    auto giveBack = [&](uint64_t id, Vector3 at, double um) {
        if (gWorld->BookRefused(id, at, um)) return;
        const long long back = std::llround(um / (unitM3 * (double)s0spot::kUmPerM3));
        if (back > 0)
            if (Planetoid* p = Planetoid::find(id)) Fluid::Pour(*p, at, (float)((back + 0.5) * unitM3));
    };
    for (const Refused& f : gWorld->TakeRefused()) giveBack(f.body, f.at, (double)f.um);
    for (const Fluid::Handed& h : Fluid::TakeHandedOver()) {
        const double um = h.units * unitM3 * (double)s0spot::kUmPerM3;
        giveBack(h.body, h.at, um - (double)gWorld->Receive(h.tag, h.column, um, h.body, h.at));
    }
    uint64_t tag = 0;
    if (auto column = gWorld->NewColumns(body, tag)) Fluid::HandOver(body.id, tag, std::move(column));
}
// The running World; made at the first use, with a loaded sidecar in it.
World& Running() {
    if (!gWorld) {
        gWorld = std::make_unique<World>(gMaker, &WorldJobs());
        gWorldThread.store(std::this_thread::get_id());
        if (gLoaded) gWorld->Restore(std::move(*gLoaded));
        gLoaded.reset();
    }
    return *gWorld;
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
            if (out.source) out.gen = s0source::Stamp(pf, reg);
            out.cfg = reg.config();
            out.cfg.seaUm = -(int64_t)std::llround((double)reg.floorM * 1e6); // (#6047) elevation 0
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
bool Enabled() { return Only() || EnvFlagOr("RAYLIBGAME_WATER_S0", gWorldSetting); }

bool Only() { return EnvFlag("RAYLIBGAME_WATER_S0_ONLY"); }
bool Owns(const Planetoid& body) {
    if (!Only() || gHosting || gNetRole != NetRole::Offline) return false;
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    return pf && !pf->moon && !pf->sandbox; // PlanetMaker's rule
}
namespace {
std::atomic<long long> gMissed[(int)Missing::Count];
long long gLogged[(int)Missing::Count];
// Only: how long the player has been on an owned planet with no window (sim seconds and wall clock)
double gNoWindowS = 0, gSinceLog = 0;
std::chrono::steady_clock::time_point gNoWindowFrom;
bool gWaiting = false, gReady = false;
void WatchOnly(const Planetoid& body, double simS) {
    if (!Owns(body) || !gWorld) return;
    if (!gReady) {
        if (!gWaiting) { gWaiting = true; gNoWindowS = 0; gNoWindowFrom = std::chrono::steady_clock::now(); }
        if (gWorld->view().now) {
            gReady = true;
            printf("s0-only: first window ready after %.2f s sim, %.2f s wall\n", gNoWindowS,
                   std::chrono::duration<double>(std::chrono::steady_clock::now() - gNoWindowFrom).count());
        } else gNoWindowS += simS;
    }
    if ((gSinceLog += simS) >= 10.0) { gSinceLog = 0; LogMissed(); }
}
} // namespace
void Miss(Missing what, long long n) { gMissed[(int)what] += n; }
long long Missed(Missing what) { return gMissed[(int)what].load(); }
void LogMissed() {
    static const char* const kNames[] = { "underwater", "cave", "current", "surface", "volume", "standing", "flow", "pressure",
                                          "take", "pour", "source", "saved-units" };
    static_assert(sizeof(kNames) / sizeof(*kNames) == (size_t)Missing::Count);
    std::string line;
    bool changed = false;
    for (int k = 0; k < (int)Missing::Count; ++k) {
        const long long n = gMissed[k].load();
        changed |= n != gLogged[k];
        gLogged[k] = n;
        line += std::string(" ") + kNames[k] + "=" + std::to_string(n);
    }
    if (changed) printf("s0-only: missing%s\n", line.c_str());
}

void Frame(const Planetoid* body, Vector3 local, double simS) {
    if (!body && gWorld) gWorld->Leave();
    if (!body || !gMaker || !Enabled() || gNetRole != NetRole::Offline) return;
    PROFILE_SCOPE("s0: main");
    Running().SetDetail(Drawn());
    gWorld->Step(*body, local, simS);
    if (Drawn()) HandOver(*body);
    Profiler_Counter("s0 behind", (double)gWorld->behind());
    WatchOnly(*body, simS);
}

void TerrainEdited(const Planetoid& body, const TerrainEdit* edits, size_t count) {
    if (!gWorld) return; // switch off or no source
    for (size_t e = 0; e < count; ++e)
        if (!edits[e].till) gWorld->TerrainEdited(body, edits[e].center, edits[e].radius);
}

void Reset() {
    if (Only()) {
        if (gWaiting && !gReady) printf("s0-only: no window after %.2f s sim\n", gNoWindowS);
        LogMissed();
        gWaiting = gReady = false;
    }
    gWorld.reset();
}

const World* Active() { return gWorld.get(); }

bool HoldForSave() { return gWorld && gWorld->HoldForSave(); }
void EndSaveHold() {
    if (gWorld) gWorld->EndSaveHold();
}

void SetDrawn(bool on) { gCallerDrawn = on; gCallerSet = true; }
void SetShown(bool on) { gShown = on; }
void ClearDrawn() { gShown = gCallerDrawn = gCallerSet = false; }
// RAYLIBGAME_FALLS_DRAW when set, then a caller's SetDrawn, then the default (the game pass's). S0 only draws by itself
// (#4176), as a default.
bool Drawn() {
    const char* env = std::getenv("RAYLIBGAME_FALLS_DRAW");
    if (env && env[0] && !Only()) return EnvFlag("RAYLIBGAME_FALLS_DRAW") && gShown;
    return gCallerSet ? gCallerDrawn : gShown;
}
bool CallerSet() { return gCallerSet; }

bool CoverNow(const Planetoid& body, Cover& out) { return Drawn() && gWorld && gWorld->Covering(body, out); }

World::Gap GapAt(const Planetoid& body, Vector3 local) { return gWorld ? gWorld->GapAt(body, local) : World::Gap::NoWindow; }
bool FarLevel(const Planetoid& body, Vector3 local, float& surfR, float& bedR) {
    if (std::this_thread::get_id() != gWorldThread.load()) return false; // before gWorld is read
    // (#5991) a read between a load and the first Frame makes the World, or the generated lake would answer it
    if (!gWorld && !(gLoaded && gMaker && Owns(body))) return false;
    return Running().FarLevel(body, local, surfR, bedR);
}
bool FarLevel(uint64_t bodyId, Vector3 local, float& surfR, float& bedR) {
    if (std::this_thread::get_id() != gWorldThread.load()) return false; // before the bodies are read
    const Planetoid* body = Planetoid::find(bodyId);
    return body && FarLevel(*body, local, surfR, bedR);
}
Water Around(const Planetoid& body, Vector3 local, float radiusM) { return gWorld ? gWorld->Around(body, local, radiusM) : Water{}; }
float WaterNear(const Planetoid& body, Vector3 local, float radiusM) { return Around(body, local, radiusM).m3; }
bool AnyWaterNear(const Planetoid& body, Vector3 local, float radiusM, float minM3) { return WaterNear(body, local, radiusM) > minM3; }
bool NoWindow(const Planetoid& body, Vector3 local) {
    const World::Gap gap = GapAt(body, local);
    return gap == World::Gap::NoWindow || gap == World::Gap::Beyond;
}

bool Query(const Planetoid& body, Vector3 local, s0spot::Sample& out) {
    return s0spot::Query(body, local, out) || (gWorld && gWorld->Query(body, local, out));
}

bool River(const Planetoid& body, Vector3 local, Vector3 dir, float backM, s0snap::Section& out) {
    return gWorld && gWorld->River(body, local, dir, backM, out);
}

// The World a take or pour asks: (#5854) under "S0 only" it answers before the first Frame has made it.
static World* ForWater(const Planetoid& body) { return gWorld ? gWorld.get() : gMaker && Owns(body) ? &Running() : nullptr; }

// (#6429) Water moved is a water edit: a held wheel reading round there goes.
static int64_t Moved(const Planetoid& body, Vector3 local, float radius, int64_t um) {
    if (um > 0) RotationSources_Edited(body.id, local, radius);
    return um;
}

int64_t Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm, uint64_t who) {
    const int64_t spot = s0spot::Take(body, local, reachM, wantUm);
    World* w = spot != s0spot::kNotS0 ? nullptr : ForWater(body);
    return Moved(body, local, reachM, w ? w->Take(body, local, reachM, wantUm, who) : spot);
}

int64_t Pour(const Planetoid& body, Vector3 local, int64_t um, uint64_t who) {
    const int64_t spot = s0spot::Pour(body, local, um);
    World* w = spot != s0spot::kNotS0 ? nullptr : ForWater(body);
    return Moved(body, local, 0, w ? w->Pour(body, local, um, who) : spot);
}

int64_t Scoop(const Planetoid& body, Vector3 local, float reachM, int64_t um, uint64_t who) {
    // Decided before taking: a short take could not go back where it came from (one column, maybe full or roofed).
    const int64_t could = s0spot::Takeable(body, local, reachM);
    if (could != s0spot::kNotS0) return Moved(body, local, reachM, could < um ? 0 : s0spot::Take(body, local, reachM, um));
    World* w = ForWater(body);
    return Moved(body, local, reachM, w ? w->Scoop(body, local, reachM, um, who) : s0spot::kNotS0);
}

int64_t DropTopUp() { return gWorld ? gWorld->DropTopUp() : 0; }

int64_t Tip(const Planetoid& body, Vector3 local, int64_t um, uint64_t who) {
    const int64_t added = s0spot::Pour(body, local, um);
    if (added == s0spot::kNotS0) {
        World* w = ForWater(body);
        return Moved(body, local, 0, w ? w->Tip(body, local, um, who) : s0spot::kNotS0);
    }
    if (added >= um) return Moved(body, local, 0, added);
    // taken back: all the depth, nearest first, so the column just poured into gives it back
    if (added > 0) s0spot::Take(body, local, 1000.0f, added);
    return 0;
}

void Wait() { if (gWorld) gWorld->Wait(); }

int AddSource(const Planetoid& body, Vector3 local, float rateM3s, uint64_t who) {
    RotationSources_Edited(body.id, local, 0);
    return gWorld ? gWorld->AddSource(body, local, rateM3s, who) : -1;
}
bool RemoveSource(int handle) { return gWorld && gWorld->RemoveSource(handle); }
int SourceCount() { return gWorld ? gWorld->SourceCount() : 0; }
void SetSpeed(int steps) { if (gWorld) gWorld->SetSpeed(steps); }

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
#include "s0profile.h"
#include "scene.h"

void WorldLoadDoneForTest(); // world.cpp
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

    // (#6244) the stamp: set by the maker, the same from a field built again, another for another seed or floor
    EXPECT_NE(got.gen, 0u);
    EXPECT_EQ(got.gen, s0source::Stamp(pf, fit));
    HomeBody again, other("s0w2", 43u);
    s0world::Region two;
    ASSERT_TRUE(make(again.p, at)(two, why)) << why;
    EXPECT_EQ(two.gen, got.gen);
    EXPECT_NE(s0source::Stamp(std::dynamic_pointer_cast<const PlanetField>(other.p.field), fit), got.gen) << "another seed";
    s0source::Region raised = fit;
    raised.floorM += 1.0f;
    EXPECT_NE(s0source::Stamp(pf, raised), got.gen) << "another floor";

    a.field = std::make_shared<PlanetField>(42u, kR, true);
    EXPECT_FALSE((bool)make(a, at)) << "a moon";
}

// (#6244) A save leaves out the columns the generator gives again, and the stamp samples one chunk only: this pins the
// generator at a lake, a sea and a dry place. Within 5 cm, not a hash: the ground is float maths, which the platforms' libm
// round differently. What a window derives from a column is pinned exactly by S0Sites.GroundDerivationGolden.
TEST(S0World, TheGeneratedGroundIsAsPinned) {
    HomeBody ta;
    const auto pf = std::dynamic_pointer_cast<const PlanetField>(ta.p.field);
    struct Pin { const char* name; Vector3 dir; int q; int64_t groundUm; int32_t depthUm; };
    const Vector3 lake{ 0.676818f, -0.571416f, 0.464114f }, sea{ -0.393580f, 0.919250f, 0.008614f }, dry{ -0.028553f, 0.999250f, 0.026157f };
    const Pin pins[] = {
        { "lake", lake, 0, 98106888, 44033737 }, { "lake", lake, 1128, 101372978, 40767647 }, { "lake", lake, 3209, 101411430, 40729195 },
        { "sea", sea, 0, -26900925, 26900925 },  { "sea", sea, 1128, -27624054, 27624054 },  { "sea", sea, 3209, -27338608, 27338608 },
        { "dry", dry, 0, 47000000, 0 },          { "dry", dry, 1128, 49446144, 0 },          { "dry", dry, 3209, 44000000, 0 },
    };
    const char* bump = "the generated ground changed: bump s0source::kGroundVersion, then pin the new values";
    std::vector<Column> col((size_t)s0sites::kChunk * s0sites::kChunk);
    Vector3 at{};
    double floorUm = 0;
    for (const Pin& p : pins) {
        if (!Vector3Equals(at, p.dir)) {
            at = p.dir;
            const s0source::Region r = s0source::FitRegion(*pf, p.dir, 128, 128);
            std::string why;
            const auto src = s0source::Make(pf, nullptr, r, &why);
            ASSERT_NE(src, nullptr) << why;
            src->chunk(1, 1, col.data());
            floorUm = (double)r.floorM * 1e6;
        }
        const Column& c = col[(size_t)p.q];
        EXPECT_NEAR(floorUm + (double)c.bedUm, (double)p.groundUm, 50000.0) << p.name << " " << p.q << ": " << bump;
        EXPECT_NEAR((double)c.depthUm, (double)p.depthUm, 50000.0) << p.name << " " << p.q << ": " << bump;
    }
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

// (#6427) One `who`, two places, one of them refusing: its water is not handed back to the pour at the other.
TEST(S0World, ARefusedPourComesBackAtItsOwnPlace) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    const int64_t had = w.site()->totalUm(), m3 = s0spot::kUmPerM3;
    const Vector3 full = Over(kMid, kMid, 4.5f), open = Over(kMid + 20, kMid, 5.6f);
    ASSERT_EQ(w.Pour(a, full, 3000 * m3, 1), 3000 * m3); // more than one column holds
    ASSERT_EQ(w.Pour(a, open, m3, 1), m3);
    Lockstep(w, a, Player(kMid));
    const int64_t refused = w.heldUm();
    ASSERT_GT(refused, 100 * m3);
    EXPECT_EQ(w.site()->totalUm() + refused, had + 3001 * m3);
    EXPECT_EQ(w.Pour(a, open, 100 * m3, 1), 100 * m3) << "the other place's water is not handed to this one";
    EXPECT_EQ(w.Pour(a, full, 100 * m3, 1), 0) << "handed back where it was refused";
    Lockstep(w, a, Player(kMid));
    EXPECT_EQ(w.site()->totalUm() + w.heldUm(), had + 3101 * m3);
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

// (#6427) The hand and the tests pour under one `who`: the second pour before a step took the first one's water with it.
TEST(S0World, TwoPoursOfOneWhoEachLandWhereTheyWerePoured) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    const int64_t m3 = s0spot::kUmPerM3;
    const Vector3 one = Over(kMid + 3, kMid, 5.6f), two = Over(kMid + 20, kMid, 5.6f);
    const int64_t before1 = w.site()->waterUm(kMid + 3, kMid), before2 = w.site()->waterUm(kMid + 20, kMid);
    ASSERT_GE(before1, 0);
    ASSERT_GE(before2, 0);
    const int64_t had = w.site()->totalUm();
    ASSERT_EQ(w.Pour(a, one, 2 * m3, 1), 2 * m3);
    ASSERT_EQ(w.Pour(a, two, m3, 1), m3);
    int64_t at1 = 0, at2 = 0;
    w.ForSave([&](uint64_t, s0sites::Site& site) { // the queued pours go in, with no tick after them
        EXPECT_EQ(site.totalUm(), had + 3 * m3);
        at1 = site.waterUm(kMid + 3, kMid);
        at2 = site.waterUm(kMid + 20, kMid);
    });
    EXPECT_EQ(at1 - before1, 2 * m3);
    EXPECT_EQ(at2 - before2, m3);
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
            out[q].cutUm = (int32_t)(t.naturalUm[(size_t)q] - t.bedUm[(size_t)q]);
            int k = s0terrain::FirstRoofK(out[q].bedUm); // the first roof, as s0source
            while (k < t.nz && !t.rock.solid(q % s0sites::kChunk, q / s0sites::kChunk, k)) ++k;
            if (k == t.nz) continue;
            out[q].roofK0 = (int16_t)k;
            while (k < t.nz && t.rock.solid(q % s0sites::kChunk, q / s0sites::kChunk, k)) ++k;
            out[q].roofK1 = (int16_t)k;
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

// (#5854) The window's drawing eases from the generated water only where nothing real has changed the water.
TEST(S0Ease, ARegionWithRealChangesSaysSo) {
    HomeBody ta;
    Planetoid& a = ta.p;
    const Vector3 start = Player(kMid, 32.0f);
    auto window = [&](s0world::World& w) {
        while (!w.view().now) { Lockstep(w, a, start, 0.0); std::this_thread::yield(); }
        Lockstep(w, a, start);
    };
    JobSystem js(2);
    s0world::World w(PlanetMaker(), &js);
    window(w);
    EXPECT_FALSE(w.view().edited);
    s0world::Saved saved;
    w.Save(saved);
    EXPECT_FALSE(w.view().edited) << "a save changes nothing";
    s0world::World loaded(PlanetMaker(), &js);
    loaded.Restore(std::move(saved));
    window(loaded);
    EXPECT_TRUE(loaded.view().edited) << "from a save";
    ASSERT_GE(w.AddSource(a, Ground(a, kMid + 8, kMid), 0.1f, 1), 0);
    Lockstep(w, a, start);
    EXPECT_TRUE(w.view().edited) << "a pump's water";
    s0world::World live(PlanetMaker(), &js);
    window(live);
    Dig(a, Ground(a, kMid + 8, kMid), 3.0f);
    live.TerrainEdited(a, Ground(a, kMid + 8, kMid), 3.0f);
    EXPECT_TRUE(live.view().edited) << "a dig, before its water moves";
    s0world::World after(PlanetMaker(), &js);
    window(after);
    EXPECT_TRUE(after.view().edited) << "a dig from before the region";
}

// (#6066) A dig of many blocks is in the water whole, at the same tick whatever the pool.
TEST(S0World, ADigReachesTheWindowWholeAtAFixedTick) {
    static_assert(s0world::kEditTicks + 1 <= 10); // 0.25 s
    for (const unsigned threads : { 1u, 8u }) {
        SCOPED_TRACE(threads);
        HomeBody ta;
        Planetoid& a = ta.p;
        JobSystem js(threads);
        s0world::World w(PlanetMaker(), &js);
        const Vector3 start = Player(kMid, 32.0f);
        while (!w.view().now) { Lockstep(w, a, start, 0.0); std::this_thread::yield(); }
        Lockstep(w, a, start);
        auto beds = [&] {
            std::vector<float> out;
            for (int i = kMid + 2; i <= kMid + 14; ++i) out.push_back(Bed(w, i, kMid));
            return out;
        };
        const std::vector<float> was = beds();
        Dig(a, Ground(a, kMid + 8, kMid), 6.0f);
        w.TerrainEdited(a, Ground(a, kMid + 8, kMid), 6.0f);
        ASSERT_GT(w.waitingBlocks(), 4);
        double worstMs = 0; // of the main thread's Step, a frame apart as in the game: printed, not checked
        auto frame = [&] {
            std::this_thread::sleep_for(std::chrono::milliseconds(25));
            const auto t0 = std::chrono::steady_clock::now(); // wall-clock: timing metric
            const int n = w.Step(a, start, 0.025);
            worstMs = std::max(worstMs, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
            w.Wait();
            return n;
        };
        int ticks = 0; // from the edit to the first tick whose snapshot has a lower bed
        while (ticks < 40 && beds() == was) ticks += frame();
        printf("s0 dig: %d columns, %d ticks from the edit, worst Step %.2f ms\n", w.editSends().columns, ticks, worstMs);
        EXPECT_EQ(ticks, s0world::kEditTicks + 1);
        int lowered = 0;
        const std::vector<float> is = beds();
        for (size_t k = 0; k < is.size(); ++k) lowered += is[k] < was[k] - 0.5f;
        EXPECT_GT(lowered, 4); // more than one 4 x 4 block
        EXPECT_EQ(w.waitingBlocks(), 0);
        EXPECT_EQ(w.editSends().sends, 1);
        EXPECT_EQ(w.site()->massErrorUm(), 0);
        // a save before the batch's tick has it, and so has the world loaded from it
        const int64_t wasUm = w.site()->groundUm(kMid - 8, kMid);
        const float wasM = Bed(w, kMid - 8, kMid);
        Dig(a, Ground(a, kMid - 8, kMid), 3.0f);
        w.TerrainEdited(a, Ground(a, kMid - 8, kMid), 3.0f);
        Lockstep(w, a, start);
        ASSERT_GT(w.waitingBlocks(), 0);
        ASSERT_EQ(w.site()->groundUm(kMid - 8, kMid), wasUm);
        s0world::Saved saved;
        w.Save(saved);
        EXPECT_EQ(w.waitingBlocks(), 0);
        EXPECT_LT(w.site()->groundUm(kMid - 8, kMid), wasUm - 500000);
        s0world::World loaded(PlanetMaker(), &js);
        loaded.Restore(std::move(saved));
        while (!loaded.view().now) { Lockstep(loaded, a, start, 0.0); std::this_thread::yield(); }
        Lockstep(loaded, a, start);
        EXPECT_LT(Bed(loaded, kMid - 8, kMid), wasM - 0.5f);
        EXPECT_LT(Bed(loaded, kMid + 8, kMid), was[6] - 0.5f);
    }
}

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
    EXPECT_EQ(out.regions.size(), 1u);
    EXPECT_EQ(out.totalUm(), 0) << "an untouched lake: nothing to store (#6244)";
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

// (#6244) Which regions a save goes over: those that ran since the one before. The others write their cached words.
TEST(S0World, ASaveGoesOverOnlyTheRegionsThatRan) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    const Vector3 at[] = { Player(kMid), Over(kMid + 2000, kMid, 6.0f), Over(kMid - 2000, kMid, 6.0f) };
    auto run = [&](int region) {
        for (int f = 0; f < 3; ++f) Lockstep(w, a, at[region]);
    };
    std::vector<const s0sites::Site*> sites;
    for (int r = 0; r < 3; ++r) {
        run(r);
        sites.push_back(w.site());
    }
    ASSERT_EQ(w.regions(), 3);
    std::vector<int> had(3);
    auto save = [&] { // how often each region was gone over by this save
        s0world::Saved out;
        w.Save(out);
        std::vector<int> d(3);
        w.ForSave([&](uint64_t, s0sites::Site& site) {
            const size_t r = (size_t)(std::find(sites.begin(), sites.end(), &site) - sites.begin());
            ASSERT_LT(r, 3u);
            d[r] = site.savesBuilt() - had[r];
            had[r] += d[r];
        });
        return d;
    };
    EXPECT_EQ(save(), (std::vector<int>{ 1, 1, 1 }));
    EXPECT_EQ(save(), (std::vector<int>{ 0, 0, 0 })) << "nothing ran";
    run(2);
    EXPECT_EQ(save(), (std::vector<int>{ 0, 0, 1 })) << "the player stayed";
    run(0);
    run(1);
    EXPECT_EQ(save(), (std::vector<int>{ 1, 1, 0 })) << "the player went through two";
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

// (#6047) Saved and loaded in the middle of a flood that is going into the columns outside the window, through the sidecar
// file: every um is there, and the flood goes on exactly.
TEST(S0World, AFloodAtTheWindowsEdgeSurvivesASaveAndALoad) {
    HomeBody ta;
    Planetoid& a = ta.p;
    // ground at 5 m with 3 m of water piled over the columns up to the window's east edge
    const auto pile = [](int i, int j) {
        Column c;
        c.bedUm = 5000000;
        if (i >= kMid + 16 && i < kMid + 32 && j >= kMid - 8 && j < kMid + 8) c.depthUm = 3000000;
        return c;
    };
    s0world::World w(MakerOf(pile));
    Lockstep(w, a, Player(kMid));
    ASSERT_NE(w.site(), nullptr);
    ASSERT_EQ(w.site()->originX() + 64, kMid + 32) << "the edge this test floods over";
    const int edge = w.site()->originX() + 64; // the column just outside
    for (int t = 0; t < 100; ++t) Lockstep(w, a, Player(kMid));
    const s0sites::Site& site = *w.site();
    ASSERT_GT(site.waterUm(edge, kMid), 0);
    const int64_t all = site.totalUm() + site.ledger().evaporated;
    EXPECT_EQ(site.massErrorUm(), 0);

    s0world::World second(MakerOf(pile));
    Reload(w, second, "s0world-edge.s0");
    Lockstep(second, a, Player(kMid));
    ASSERT_NE(second.site(), nullptr);
    for (int t = 0; t < 100; ++t) Lockstep(second, a, Player(kMid));
    EXPECT_EQ(second.site()->massErrorUm(), 0);
    EXPECT_EQ(second.site()->totalUm() + second.site()->ledger().evaporated, all);
    for (int t = 0; t < 100; ++t) Lockstep(second, a, Player(kMid + 20)); // the window moves over the flooded columns
    EXPECT_GT(second.site()->originX() + 64, edge);
    EXPECT_EQ(second.site()->massErrorUm(), 0);
    EXPECT_EQ(second.site()->totalUm() + second.site()->ledger().evaporated, all);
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
    const Column natural = c;
    if (i >= kMid - 2 && i < kMid + 1 && j >= kMid - 10 && j < kMid) c.bedUm = 7000000; // over the water
    if (i >= kMid + 4 && i < kMid + 7 && j >= kMid + 4 && j < kMid + 7) c.bedUm = 1000000;
    if (c.bedUm != natural.bedUm) { // as s0source marks an edited column
        c.cutUm = (int32_t)(natural.bedUm - c.bedUm);
        c.naturalDepthUm = natural.depthUm;
    }
    return c;
}

} // namespace

// (#6244) Cut off between the two renames: the world file is the second save's, the sidecar the first's. It loads, over
// ground with a dam built or removed since, and every um of the older water is there.
TEST(S0World, OlderWaterLoadsOverGroundChangedBetweenTheSaves) {
    HomeBody ta;
    Planetoid& a = ta.p;
    const std::string world = (std::filesystem::temp_directory_path() / "s0world-cut.sav").string(), path = s0save::PathFor(world);
    static s0world::Saved held;
    const s0save::Host before = s0save::gHost;
    s0save::gHost = {};
    s0save::gHost.current = [] { return static_cast<s0save::Site*>(&held); };
    for (const bool built : { true, false }) {
        std::filesystem::remove(path);
        s0world::World w(MakerOf(built ? Lake : LakeWalledAndDug));
        w.Step(a, Player(kMid), 0.0);
        const int64_t had = w.site()->totalUm();
        held = s0world::Saved{};
        w.Save(held);
        {
            s0save::WorldSave first(world);
            first.Commit();
        }
        uint64_t newer = 0, serial = 0;
        {
            s0save::WorldSave second(world); // the world file renamed, the sidecar not
            second.Wait();
            newer = second.serial();
        }
        s0world::Saved in;
        ASSERT_EQ(s0save::Load(path, in, &serial), s0save::Result::Ok) << built;
        s0save::AfterWorldLoad(newer);
        EXPECT_EQ(s0save::CheckSerial(path, serial), s0save::Pair::Other) << built;
        s0world::World again(MakerOf(built ? LakeWalledAndDug : Lake));
        again.Restore(std::move(in));
        again.Step(a, Player(kMid), 0.0);
        ASSERT_NE(again.site(), nullptr) << built;
        EXPECT_EQ(again.site()->totalUm(), had) << built;
        EXPECT_EQ(again.site()->massErrorUm(), 0) << built;
        if (built) EXPECT_EQ(again.site()->waterUm(kMid - 1, kMid - 5), 0) << "none in the new dam";
    }
    std::filesystem::remove(path);
    s0save::gHost = before;
}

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

// (#6008) A river laid on the planet's ground, 6 m wide and 0.8 m deep as generated; a dig in it is only deeper.
struct RiverOver : s0sites::ColumnSource {
    std::shared_ptr<const s0sites::ColumnSource> ground;
    void chunk(int cx, int cy, Column* out) const override {
        ground->chunk(cx, cy, out);
        for (int q = 0; q < s0sites::kChunk * s0sites::kChunk; ++q) {
            Column& c = out[q];
            if (std::abs(2 * (cy * s0sites::kChunk + q / s0sites::kChunk - kMid) + 1) > 6) continue;
            c.depthUm = std::max(0, 800000 + c.cutUm);
            if (c.cutUm) c.naturalDepthUm = 800000;
            c.flow = s0sites::Flow::East;
            c.widthMm = 6000;
            c.carvedUm = 1000000;
            c.riverMm3s = 10000000000; // the ground falls over half a metre a metre here: n about 0.3
        }
    }
};

// (#6008) A river's bed is as rough after a dig in it as before, in the session and after a load. (The load made it from the dug
// ground, the session kept the old one.)
TEST(S0World, ADigInARiverLeavesItsRoughness) {
    HomeBody ta;
    Planetoid& a = ta.p;
    const s0world::Maker make = [](const Planetoid& body, const s0world::Anchor& at) -> s0world::Job {
        return [job = PlanetMaker()(body, at)](s0world::Region& r, std::string& why) {
            if (!job(r, why)) return false;
            auto river = std::make_shared<RiverOver>();
            river->ground = r.source;
            r.source = river;
            r.cfg.settleMaxTicks = 0;
            return true;
        };
    };
    auto rough = [](s0world::World& w) {
        w.Wait();
        const auto bed = w.site()->window()->g.config().river;
        return bed ? *bed : swe::RiverBed{};
    };
    const Vector3 start = Player(kMid, 32.0f);
    s0world::World w(make);
    w.Step(a, start, 0.0);
    Lockstep(w, a, start);
    ASSERT_NE(w.view().now, nullptr);
    const swe::RiverBed was = rough(w);
    ASSERT_GT(std::count_if(was.nE4.begin(), was.nE4.end(), [](uint16_t n) { return n > s0sites::kRoughE4 && n < s0sites::kMaxRoughE4; }), 50) << "neither limit hides a change";
    const float bed = Bed(w, kMid + 8, kMid);
    Dig(a, Ground(a, kMid + 8, kMid), 3.0f);
    w.TerrainEdited(a, Ground(a, kMid + 8, kMid), 3.0f);
    for (int n = 0; n < 200 && w.waitingBlocks() > 0; ++n) Lockstep(w, a, start);
    Lockstep(w, a, start);
    EXPECT_LT(Bed(w, kMid + 8, kMid), bed - 1.5f);
    const swe::RiverBed dug = rough(w);
    s0world::World again(make);
    Reload(w, again, "s0world-river-dig.s0");
    again.Step(a, start, 0.0);
    Lockstep(again, a, start);
    ASSERT_NE(again.view().now, nullptr);
    EXPECT_LT(Bed(again, kMid + 8, kMid), bed - 1.5f);
    const swe::RiverBed loaded = rough(again);
    for (const swe::RiverBed* r : { &dug, &loaded }) {
        SCOPED_TRACE(r == &dug ? "in the session" : "after a load");
        EXPECT_TRUE(r->nE4 == was.nE4);
        EXPECT_TRUE(r->overE4 == was.overE4);
        EXPECT_TRUE(r->levelUm == was.levelUm);
    }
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

// (#6427) Flat water laid over the planet's generated ground, its surface at levelUm: what stands as a river, a lake or the sea
struct WaterOver : s0sites::ColumnSource {
    std::shared_ptr<const s0sites::ColumnSource> ground;
    int64_t levelUm = 0;
    bool river = false;
    void chunk(int cx, int cy, Column* out) const override {
        ground->chunk(cx, cy, out);
        for (int q = 0; q < s0sites::kChunk * s0sites::kChunk; ++q) {
            out[q].depthUm = (int32_t)std::max<int64_t>(0, levelUm - out[q].bedUm - out[q].cutUm);
            if (out[q].cutUm != 0) out[q].naturalDepthUm = out[q].depthUm; // as s0source
            if (river && out[q].depthUm > 0) out[q].flow = s0sites::Flow::East;
        }
    }
};

// (#6427) A cavity dug through the game's dig path under a river and a lake, roofs of 2 and 4 m: the water above is as it was
// and the cavity dry, live, after the window left and came back and after a load. Then the roof is dug away: water goes in and
// none is lost.
static void RoofedDigUnderWater(std::initializer_list<float> roofs) {
    constexpr float kHole = 2.5f;
    for (const auto& [depthM, river, sea] : { std::tuple{ 3, true, false }, std::tuple{ 12, false, false }, std::tuple{ 3, false, true } })
        for (const float roof : roofs) {
            SCOPED_TRACE(testing::Message() << depthM << " m" << (sea ? " sea" : river ? " river" : " lake") << ", roof " << roof);
            HomeBody ta;
            Planetoid& a = ta.p;
            const Vector3 start = Player(kMid, 32.0f);
            const float floorM = std::floor(std::dynamic_pointer_cast<const PlanetField>(a.field)->elevation(s0world::AnchorAt({ 0, 1, 0 }, kR).up, 0.0f) - 32.0f);
            auto column = [&](int ci, int cj) { // the ground of a column with the edits as they are
                s0terrain::Rect r;
                const s0world::Anchor an = s0world::AnchorAt({ 0, 1, 0 }, kR);
                r.frame = { an.up, an.east, an.north };
                r.i0 = ci - kRegion / 2;
                r.j0 = cj - kRegion / 2;
                r.nx = r.ny = 4;
                r.floorM = floorM;
                r.nz = 64;
                s0terrain::Table t;
                std::string why;
                EXPECT_TRUE(s0terrain::SampleGround(*std::dynamic_pointer_cast<const PlanetField>(a.field), a.edits.get(), r, t, &why, nullptr, 1)) << why;
                return s0terrain::ColumnSpans(t, 0, 0);
            };
            // the flattest ground near the player: on a slope the brush breaks out of the hill side, and that is no closed cavity
            int kI = kMid + 8, kJ = kMid;
            {
                s0terrain::Rect r;
                const s0world::Anchor an = s0world::AnchorAt({ 0, 1, 0 }, kR);
                r.frame = { an.up, an.east, an.north };
                r.i0 = kMid - 32 - kRegion / 2;
                r.j0 = kMid - 32 - kRegion / 2;
                r.nx = r.ny = 64;
                r.floorM = floorM;
                r.nz = 64;
                s0terrain::Table t;
                std::string why;
                ASSERT_TRUE(s0terrain::SampleGround(*std::dynamic_pointer_cast<const PlanetField>(a.field), nullptr, r, t, &why, nullptr, 1)) << why;
                int64_t best = INT64_MAX;
                for (int y = 8; y < 56; ++y)
                    for (int x = 8; x < 56; ++x) {
                        int64_t low = INT64_MAX, high = INT64_MIN;
                        for (int v = -4; v <= 4; ++v)
                            for (int u = -4; u <= 4; ++u) {
                                const int64_t b = t.bedUm[(size_t)(y + v) * t.nx + x + u];
                                low = std::min(low, b);
                                high = std::max(high, b);
                            }
                        if (high - low < best && low > 20000000 && high < 40000000) { /* in the 64 m box */ best = high - low; kI = kMid - 32 + x; kJ = kMid - 32 + y; }
                    }
                            }
            const int64_t groundWas = column(kI, kJ)[0].z1Um;
            const s0world::Maker maker = [&, level = groundWas + depthM * 1000000ll, isRiver = river, isSea = sea](const Planetoid& body, const s0world::Anchor& an) -> s0world::Job {
                s0world::Job planet = PlanetMaker()(body, an);
                return [planet, level, isRiver, isSea](s0world::Region& r, std::string& why) {
                    if (!planet(r, why)) return false;
                    if (isSea) r.cfg.seaUm = level; // sea surface inside this region's box, 3 m over the dug bed
                    auto water = std::make_shared<WaterOver>();
                    water->ground = r.source;
                    water->levelUm = level;
                    water->river = isRiver;
                    r.source = water;
                    r.cfg.swapTicks = 0;
                    return true;
                };
            };
            auto run = [&](s0world::World& w, Vector3 player, int ticks) {
                while (!w.view().now) { Lockstep(w, a, player, 0.0); std::this_thread::yield(); }
                for (int n = 0; n < ticks || (n < ticks + 200 && w.waitingBlocks() > 0); ++n) Lockstep(w, a, player);
            };
            struct Cell { int64_t um; float bed; int64_t topUm; bool open; }; // topUm: of the ground; open: no roof
            auto cells = [&](const s0world::World& w) {
                std::vector<Cell> out;
                for (int j = kJ - 4; j <= kJ + 4; ++j)
                    for (int i = kI - 4; i <= kI + 4; ++i) {
                        const std::vector<swe::SolidSpan> spans = column(i, j);
                        out.push_back({ w.site()->waterUm(i, j), Bed(w, i, j), spans.back().z1Um, spans.size() == 1 });
                    }
                return out;
            };
            const Vector3 top = Ground(a, kI, kJ);
            const Vector3 at = Vector3Scale(Vector3Normalize(top), Vector3Length(top) - roof - kHole);
            // the same run twice, first without the dig: the planet's water is not at rest, so the dug world is held against it
            const char* const when[3] = { "after the dig", "after the window left and came back", "after a load" };
            std::vector<Cell> was[3];
            for (const bool dig : { false, true }) {
                SCOPED_TRACE(dig ? "dug" : "control");
                auto same = [&](const s0world::World& at_, int k) {
                    SCOPED_TRACE(when[k]);
                    const std::vector<Cell> is = cells(at_);
                    if (!dig) { was[k] = is; return; }
                    int water = 0, bed = 0;
                    int64_t worstUm = 0;
                    float worstM = 0.0f;
                    for (size_t n = 0; n < is.size(); ++n) {
                        // a column the cavity is under is buried: its bed is the control's, exactly
                        if (!is[n].open) EXPECT_EQ(is[n].bed, was[k][n].bed) << "column " << n;
                        // Water is not compared exactly: the brush re-samples open ground beside the cavity (up 250 mm, down
                        // 20 mm), and the water moves by mm to cm across the window. With those columns kept on their unedited
                        // ground, dug and control water were equal to the um in every case and checkpoint (diag run, #6427).
                        // The brush also rounds the top of open ground beside the cavity up, under half a metre (staging too):
                        // there the bed rises with it and the water is that much less. A dug-out column is not allowed for.
                        int64_t rise = is[n].open ? is[n].topUm - was[k][n].topUm : 0;
                        if (rise < 0 || rise > 500000) rise = 0;
                        const int64_t d = std::abs(is[n].um - (was[k][n].um - rise));
                        const float m = std::fabs(is[n].bed - (was[k][n].bed + (float)rise * 1e-6f));
                        water += d > 50000;
                        bed += m > 0.03f;
                        worstUm = std::max(worstUm, d);
                        worstM = std::max(worstM, m);
                    }
                    EXPECT_EQ(water, 0) << "columns whose water differs by over 5 cm, worst " << worstUm << " um";
                    EXPECT_EQ(bed, 0) << "columns whose bed differs, worst " << worstM << " m";
                    EXPECT_EQ(at_.site()->massErrorUm(), 0);
                };
                s0world::World w(maker);
                run(w, start, 200);
                if (dig) Dig(a, at, kHole);
                w.TerrainEdited(a, at, kHole);
                run(w, start, 200);
                if (dig) {
                    const std::vector<swe::SolidSpan> dug = column(kI, kJ);
                    ASSERT_GE(dug.size(), 2u) << "the brush broke through: no roof for S0";
                    ASSERT_LT(dug[0].z1Um, groundWas - 2000000) << "no cavity";
                }
                same(w, 0);
                const int x0 = w.view().originX;
                for (int x = kMid; x <= kMid + 80; x += 4) run(w, Player(x, 32.0f), 2);
                ASSERT_NE(w.view().originX, x0);
                for (int x = kMid + 80; x >= kMid; x -= 4) run(w, Player(x, 32.0f), 2);
                run(w, start, 200);
                same(w, 1);
                s0world::World again(maker);
                Reload(w, again, "s0world-roofed.s0");
                run(again, start, 200);
                same(again, 2);
                if (!dig) continue;
                const int64_t before = again.site()->waterUm(kI, kJ);
                const std::vector<swe::SolidSpan> roofed = column(kI, kJ);
                Dig(a, top, roof + 1.0f);
                again.TerrainEdited(a, top, roof + 1.0f);
                run(again, start, 200);
                EXPECT_GT(again.site()->waterUm(kI, kJ), before + 1000000) << "water goes into the opened hole";
                EXPECT_EQ(again.site()->massErrorUm(), 0);
                std::printf("roofed dig, %d m %s, roof %.0f m: room floor %lld um, roof span %lld..%lld um, ground was %lld um, water %lld -> %lld um, mass error %lld um\n",
                            depthM, sea ? "sea" : river ? "river" : "lake", roof, (long long)roofed[0].z1Um, (long long)roofed.back().z0Um, (long long)roofed.back().z1Um,
                            (long long)groundWas, (long long)before, (long long)again.site()->waterUm(kI, kJ), (long long)again.site()->massErrorUm());
            }
        }
}

TEST(S0World, ARoofedDigUnderWaterLeavesItAbove) { RoofedDigUnderWater({ 2.0f, 4.0f }); }

// (#6500) 1 m of rock between the room and the ground: it covers no layer centre, S0 sees it by the quarter points.
TEST(S0World, AOneMetreRoofOverADugRoomUnderWaterKeepsItDry) { RoofedDigUnderWater({ 1.0f }); }

// (#6427) A natural cave under the generated ground is rock to S0 until an edit opens it: water laid 3 m over its filled
// ground has nowhere to go, and is the same after the window left and came back.
TEST(S0World, ANaturalCaveIsRockUnderTheWater) {
    HomeBody ta;
    Planetoid& a = ta.p;
    const auto pf = std::dynamic_pointer_cast<const PlanetField>(a.field);
    const s0world::Anchor an = s0world::AnchorAt({ 0, 1, 0 }, kR);
    bool found = false;
    int caveI = kMid, caveJ = kMid;
    float airM = 0.0f; // of the cave, over the floor
    int64_t groundUm = 0;
    for (int j = -150; j <= 150 && !found; j += 5)
        for (int i = -150; i <= 150 && !found; i += 5) {
            s0terrain::Rect r;
            r.frame = { an.up, an.east, an.north };
            r.i0 = i;
            r.j0 = j;
            r.nx = r.ny = 4;
            r.floorM = std::floor(pf->elevation(an.up, 0.0f) - 32.0f);
            r.nz = 64;
            const Vector3 d = Vector3Normalize(Over(kMid + i, kMid + j, 0));
            const float elev = pf->elevation(d, 0.0f);
            float air = 0.0f;
            for (float alt = elev - 3.0f; alt > std::max(r.floorM + 1.0f, elev - 24.0f) && air == 0.0f; alt -= 1.0f)
                if (pf->densityInColumn(Vector3Scale(d, pf->radius + alt), pf->radius + alt, elev, 0.0f, nullptr) < ISO_LEVEL) air = alt;
            if (air == 0.0f) continue;
            s0terrain::Table t;
            std::string why;
            ASSERT_TRUE(s0terrain::SampleGround(*pf, nullptr, r, t, &why, nullptr, 1)) << why;
            const std::vector<swe::SolidSpan> solid = s0terrain::ColumnSpans(t, 0, 0);
            ASSERT_EQ(solid.size(), 1u) << "a natural cave is filled: one span to S0";
            EXPECT_GT(solid[0].z1Um, (int64_t)((air - r.floorM) * 1e6f) + 500000) << "the ground ends over the cave";
            found = true;
            caveI = kMid + i;
            caveJ = kMid + j;
            airM = air - r.floorM;
            groundUm = solid[0].z1Um;
        }
    ASSERT_TRUE(found);
    const s0world::Maker maker = [level = groundUm + 3000000](const Planetoid& body, const s0world::Anchor& at) -> s0world::Job {
        s0world::Job planet = PlanetMaker()(body, at);
        return [planet, level](s0world::Region& r, std::string& why) {
            if (!planet(r, why)) return false;
            auto water = std::make_shared<WaterOver>();
            water->ground = r.source;
            water->levelUm = level;
            r.source = water;
            r.cfg.swapTicks = 0;
            return true;
        };
    };
    auto run = [&](s0world::World& w, Vector3 player, int ticks) {
        while (!w.view().now) { Lockstep(w, a, player, 0.0); std::this_thread::yield(); }
        for (int n = 0; n < ticks || (n < ticks + 200 && w.waitingBlocks() > 0); ++n) Lockstep(w, a, player);
    };
    auto inWindow = [&](const s0world::World& w) {
        const s0world::View v = w.view();
        return caveI >= v.originX && caveI < v.originX + v.window && caveJ >= v.originY && caveJ < v.originY + v.window;
    };
    s0world::World w(maker);
    run(w, Player(kMid, 32.0f), 2); // the region is anchored here, so its columns are Over's
    run(w, Over(caveI, caveJ, 32.0f), 200);
    ASSERT_TRUE(inWindow(w));
    const float bed = Bed(w, caveI, caveJ);
    EXPECT_GT(bed, airM + 0.5f) << "the bed is over the cave";
    EXPECT_EQ(w.site()->waterUm(caveI, caveJ), 3000000);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
    run(w, Over(caveI - 80, caveJ, 32.0f), 2);
    ASSERT_FALSE(inWindow(w));
    run(w, Over(caveI, caveJ, 32.0f), 200);
    ASSERT_TRUE(inWindow(w));
    EXPECT_EQ(Bed(w, caveI, caveJ), bed);
    EXPECT_EQ(w.site()->waterUm(caveI, caveJ), 3000000);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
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

// (#6092) The same at 30 degrees to the water's columns, by stack along the wall.
std::vector<std::vector<int>> AngledDam(Planetoid& body) {
    body.plots = std::make_unique<PlotSet>();
    const s0world::Anchor a = s0world::AnchorAt({ 0, 1, 0 }, kR);
    Plot* pl = body.plots->createAt(1, Over(kMid, kMid, 2.0f), Vector3Add(Vector3Scale(a.north, 0.8660254f), Vector3Scale(a.east, 0.5f)));
    const bool alongX = std::fabs(Vector3DotProduct(pl->east, a.north)) > std::fabs(Vector3DotProduct(pl->north, a.north));
    std::vector<std::vector<int>> stacks;
    for (int k = -24; k < 24; ++k) {
        stacks.emplace_back();
        for (int y = 0; y < 6; ++y) stacks.back().push_back(pl->place(Part{ PartType::Cube, alongX ? Int3{ k, y, 0 } : Int3{ 0, y, k }, 0, 0 }));
    }
    return stacks;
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

// (#6092) A closed wall at an angle holds; two stacks out of it, a 1 m gap, let the water through; exact.
TEST(S0World, AGapInAnAngledWallPassesWater) {
    HomeBody ta;
    Planetoid& a = ta.p;
    const std::vector<std::vector<int>> dam = AngledDam(a);
    for (const auto& stack : dam)
        for (int p : stack) ASSERT_GE(p, 0);
    s0world::World w(MakerOf(HalfBasin));
    for (int t = 0; t < 1200; ++t) Lockstep(w, a, Player(kMid));   // the corner of the lake on the wall's other side spreads out
    ASSERT_NE(w.site(), nullptr);
    const int64_t total = w.site()->totalUm() + w.site()->ledger().evaporated, held = EastOfDamUm(w);
    EXPECT_FALSE(w.view().now->cut.empty()) << "no column is cut";
    for (int t = 0; t < 400; ++t) Lockstep(w, a, Player(kMid));
    EXPECT_NEAR((double)EastOfDamUm(w), (double)held, 1e6) << "a closed wall leaks";
    Plot& pl = *a.plots->plots.front();
    for (int k : { 24, 25 })
        for (int p : dam[(size_t)k]) ASSERT_TRUE(pl.remove(p));
    for (int t = 0; t < 800; ++t) Lockstep(w, a, Player(kMid));
    EXPECT_GT(EastOfDamUm(w), held + 10000000);
    EXPECT_EQ(w.site()->totalUm() + w.site()->ledger().evaporated, total);  // (#6220) films behind the running water dry
    printf("[ s0 gap ] %lld um dried\n", (long long)w.site()->ledger().evaporated);
    EXPECT_LT(w.site()->ledger().evaporated, 100000);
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

// (#4176) "S0 only": on a planet the old sim refuses water and counts it; lava still goes to it; off, it takes water.
TEST(S0World, S0OnlyRefusesTheOldWaterAndCountsIt) {
    const auto env = [](const char* v) { // nullptr: unset
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_WATER_S0_ONLY", v ? v : "");
#else
        if (v) setenv("RAYLIBGAME_WATER_S0_ONLY", v, 1);
        else unsetenv("RAYLIBGAME_WATER_S0_ONLY");
#endif
    };
    const char* e = std::getenv("RAYLIBGAME_WATER_S0_ONLY");
    const std::string was = e ? e : "";
    HomeBody ta;
    Planetoid& a = ta.p;
    const Vector3 at = Over(kMid, kMid, 4.5f);
    env("1");
    EXPECT_TRUE(s0world::Enabled()) << "implies S0 on";
    ASSERT_TRUE(s0world::Owns(a));
    const long long pours = s0world::Missed(s0world::Missing::Pour), takes = s0world::Missed(s0world::Missing::Take);
    EXPECT_EQ(Fluid::Pour(a, at, 1.0f, 0), 0.0f);
    EXPECT_EQ(Fluid::Take(a, at, 1.0f, 1.5f, 0), 0.0f);
    EXPECT_EQ(Fluid::WaterAt(a, at, 1.0f), 0.0f);
    EXPECT_EQ(s0world::Missed(s0world::Missing::Pour), pours + 1);
    EXPECT_EQ(s0world::Missed(s0world::Missing::Take), takes + 1);
    EXPECT_GT(Fluid::Pour(a, at, 1.0f, 1), 0.0f) << "another fluid stays in the old sim";
    const NetRole role = gNetRole;
    gNetRole = NetRole::Host;
    EXPECT_FALSE(s0world::Owns(a)) << "multiplayer is old water";
    gNetRole = role;
    env(nullptr);
    EXPECT_FALSE(s0world::Owns(a));
    EXPECT_GT(Fluid::Pour(a, at, 1.0f, 0), 0.0f);
    env(was.empty() ? nullptr : was.c_str());
    Fluid::Reset();
}

// (#6224) "S0 only" on for one test
struct OnlyEnv {
    const std::string was = std::getenv("RAYLIBGAME_WATER_S0_ONLY") ? std::getenv("RAYLIBGAME_WATER_S0_ONLY") : "";
    static void set(const char* v) {
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_WATER_S0_ONLY", v);
#else
        if (*v) setenv("RAYLIBGAME_WATER_S0_ONLY", v, 1);
        else unsetenv("RAYLIBGAME_WATER_S0_ONLY");
#endif
    }
    OnlyEnv() { set("1"); }
    ~OnlyEnv() { set(was.c_str()); }
};

// (#6224) Through the game's Frame: what a column has no room for is booked, not given to the old sim that refuses it; the
// book is saved, and the window pays it into dry columns.
TEST(S0World, S0OnlyBooksARefusedReceive) {
    const OnlyEnv only;
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::SetMaker(MakerOf(Lake));
    s0world::SetDrawn(false);
    for (int k = 0; k < 2000 && !(s0world::Active() && s0world::Active()->view().now); ++k) {
        s0world::Frame(&a, Player(kMid), 0.0);
        s0world::Wait();
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    ASSERT_TRUE(s0world::Active() && s0world::Active()->view().now);
    s0world::World& w = *const_cast<s0world::World*>(s0world::Active());
    uint64_t tag = 0;
    ASSERT_TRUE((bool)w.NewColumns(a, tag));
    const int64_t m3 = s0spot::kUmPerM3, poured = 3000 * m3;
    const int key = kMid * kRegion + kMid + 20; // dry
    ASSERT_EQ(w.Receive(tag, key, (double)poured, a.id, Over(kMid + 20, kMid, 5.5f)), poured);
    w.Step(a, Player(kMid), 0.025);
    w.Wait();
    const int64_t refused = w.heldUm();
    ASSERT_GT(refused, 0) << "more than one column holds";

    const long long pours = s0world::Missed(s0world::Missing::Pour);
    s0world::SetDrawn(true); // Frame hands back
    s0world::Frame(&a, Player(kMid), 0.0);
    s0world::SetDrawn(false);
    s0world::Wait();
    EXPECT_EQ(s0world::Missed(s0world::Missing::Pour), pours);
    EXPECT_EQ(w.earlyBook().sum(), refused);
    EXPECT_EQ(w.heldUm(), refused);

    s0world::Saved saved;
    w.Save(saved);
    s0world::World again(MakerOf(Lake));
    again.Restore(std::move(saved));
    EXPECT_EQ(again.earlyBook().sum(), refused);

    for (int k = 0; k < 8; ++k) Lockstep(w, a, Player(kMid));
    EXPECT_EQ(w.heldUm(), 0);
    EXPECT_EQ(w.site()->ledger().edits, poured);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
    s0world::SetMaker({});
    Fluid::Reset();
}

// (#6224) A refused pour nobody pours after and no column takes at the save is in the book, so in the save.
TEST(S0World, S0OnlyARefusedPourSurvivesASave) {
    const OnlyEnv only;
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    const int64_t had = w.site()->totalUm(), poured = 20'000'000 * s0spot::kUmPerM3; // more than the window's int32 columns hold
    w.Pour(a, Over(kMid, kMid, 4.5f), poured, 5);
    s0world::World again(MakerOf(Lake));
    Reload(w, again, "s0world-refused.s0"); // (#6244) through the file
    EXPECT_GT(w.earlyBook().sum(), 0);
    EXPECT_EQ(w.earlyBook().sum(), w.heldUm());
    const int64_t total = w.site()->totalUm() + w.heldUm();
    EXPECT_EQ(total, had + poured - w.site()->ledger().evaporated);

    again.Step(a, Player(kMid), 0.0);
    ASSERT_NE(again.site(), nullptr);
    EXPECT_EQ(again.site()->totalUm() + again.heldUm(), total);
}

// (#6244) The file holds what differs from the generated water: with another generator stamp it is not loaded.
TEST(S0World, ARegionSavedWithAnotherGeneratorFillsAsNew) {
    HomeBody ta;
    Planetoid& a = ta.p;
    const auto stamped = [](uint64_t gen) -> s0world::Maker {
        return [gen](const Planetoid& body, const s0world::Anchor& at) -> s0world::Job {
            return [job = MakerOf(Lake)(body, at), gen](s0world::Region& r, std::string& why) {
                const bool ok = job(r, why);
                r.gen = gen;
                return ok;
            };
        };
    };
    namespace fs = std::filesystem;
    const std::string before = WorldSavePath(), world = (fs::temp_directory_path() / "s0world-gen.sav").string();
    const std::string path = s0save::PathFor(world), aside = path + ".refused-1";
    SetWorldSavePath(world.c_str());
    for (const std::string& f : { path, aside, path + ".refused-2" }) fs::remove(f);
    for (const uint64_t loadGen : { 1ull, 2ull }) {
        s0world::World w(stamped(1));
        w.Step(a, Player(kMid), 0.0);
        const int64_t had = w.site()->totalUm(), poured = 3 * s0spot::kUmPerM3;
        w.Pour(a, Over(kMid, kMid, 4.5f), poured, 5);
        s0world::World again(stamped(loadGen));
        s0world::Saved out, in;
        w.Save(out);
        ASSERT_TRUE(s0save::Save(path, out));
        ASSERT_EQ(s0save::Load(path, in), s0save::Result::Ok);
        again.Restore(std::move(in));
        again.Step(a, Player(kMid), 0.0);
        ASSERT_NE(again.site(), nullptr);
        EXPECT_EQ(again.site()->totalUm(), loadGen == 1 ? had + poured : had);
        EXPECT_EQ(again.site()->massErrorUm(), 0);
        EXPECT_EQ(fs::exists(aside), loadGen == 2) << "only a refused region keeps the file aside";
        if (loadGen == 1) continue;
        // the next save has the new water; the old one is still in the copy
        s0world::Saved next, kept;
        again.Save(next);
        ASSERT_TRUE(s0save::Save(path, next));
        ASSERT_EQ(s0save::Load(aside, kept), s0save::Result::Ok);
        EXPECT_EQ(kept.totalUm(), out.totalUm());
        ASSERT_EQ(kept.regions.size(), 1u);
        EXPECT_EQ(kept.regions[0].words, out.regions[0].words);
        EXPECT_EQ(s0save::KeepAside(path), path + ".refused-2") << "an earlier copy is not written over";
        ASSERT_EQ(s0save::Load(aside, kept), s0save::Result::Ok);
        EXPECT_EQ(kept.totalUm(), out.totalUm());
    }
    for (const std::string& f : { path, aside, path + ".refused-2" }) fs::remove(f);
    SetWorldSavePath(before.c_str());
}

// (#4176) "S0 only" springs: 0.06 m^3/s exactly into S0's ledger, full at the old head, paused outside the window, the same
// water on a second run; without the switch none.
TEST(S0World, ASpringRunsAtTheOldRateWhileTheWindowHoldsIt) {
    const auto env = [](const char* v) { // nullptr: unset
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_WATER_S0_ONLY", v ? v : "");
#else
        if (v) setenv("RAYLIBGAME_WATER_S0_ONLY", v, 1);
        else unsetenv("RAYLIBGAME_WATER_S0_ONLY");
#endif
    };
    const char* e = std::getenv("RAYLIBGAME_WATER_S0_ONLY");
    const std::string was = e ? e : "";
    const auto hook = s0world::gSprings;
    s0world::gSprings = [](const Planetoid&, Vector3, float, std::vector<Vector3>& out) {
        out = { Over(kMid + 6, kMid, 0.0f), Over(kMid - 6, kMid, 0.0f), Over(kMid + 150, kMid, 0.0f) }; // open, in a pit, far off
        return (int)out.size();
    };
    const auto ground = [](int i, int j) { // flat and dry but a 1 m^2 pit 6 m deep
        Column c;
        c.bedUm = i == kMid - 6 && j == kMid ? 1000000 : 7000000;
        return c;
    };
    constexpr int kTicks = 4800; // 2 minutes
    uint64_t hash[2] = {};
    env("1");
    for (int run = 0; run < 2; ++run) {
        HomeBody ta;
        s0world::World w(MakerOf(ground));
        while (!w.site() || !w.site()->window() || w.site()->window()->tickNo() < kTicks)
            Lockstep(w, ta.p, Player(kMid, 9.0f), 0.1);
        const s0sites::Site& s = *w.site();
        const int64_t ticks = (int64_t)s.window()->tickNo();
        ASSERT_EQ(ticks, kTicks);
        EXPECT_EQ(s.ledger().sourced, ticks * s0world::kSpringUmPerTick + s0world::kSpringStandUm);
        EXPECT_EQ(s.massErrorUm(), 0);
        // (the other spring's water runs in on top: the sourced total above says what this one gave)
        EXPECT_GE(s.waterUm(kMid - 6, kMid), s0world::kSpringStandUm) << "full";
        EXPECT_EQ(s.waterUm(kMid + 150, kMid), -1) << "outside the window";
        s0spot::Sample at;
        EXPECT_TRUE(w.Query(ta.p, Over(kMid - 6, kMid, 2.0f), at)) << "a window built dry answers once a spring runs";
        hash[run] = s.savedHash();
    }
    EXPECT_EQ(hash[0], hash[1]);
    env(nullptr);
    HomeBody ta;
    s0world::World w(MakerOf(ground));
    for (int k = 0; k < 40; ++k) Lockstep(w, ta.p, Player(kMid, 9.0f), 0.1);
    ASSERT_NE(w.site(), nullptr);
    EXPECT_EQ(w.site()->ledger().sourced, 0) << "switch off";
    env(was.empty() ? nullptr : was.c_str());
    s0world::gSprings = hook;
}

// (#6146) One spring on flat ground while the window walks off it and back, then through a save and a load: each tick its
// column is loaded books one tick's water, any other books none, and the time away or unloaded is never paid later.
TEST(S0World, ASpringAcrossAWindowMoveAndASaveAndLoadBooksOnlyTheTicksItRan) {
    const auto env = [](const char* v) { // nullptr: unset
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_WATER_S0_ONLY", v ? v : "");
#else
        if (v) setenv("RAYLIBGAME_WATER_S0_ONLY", v, 1);
        else unsetenv("RAYLIBGAME_WATER_S0_ONLY");
#endif
    };
    const char* e = std::getenv("RAYLIBGAME_WATER_S0_ONLY");
    const std::string was = e ? e : "";
    const auto hook = s0world::gSprings;
    env("1");
    s0world::gSprings = [](const Planetoid&, Vector3, float, std::vector<Vector3>& out) {
        out = { Over(kMid + 6, kMid, 0.0f) };
        return (int)out.size();
    };
    const auto ground = [](int, int) {
        Column c;
        c.bedUm = 7000000;
        return c;
    };
    HomeBody ta;
    int64_t booked = 0; // one tick's water for every tick run with the spring's column loaded
    int in = 0, out = 0;
    const auto run = [&](s0world::World& w, int x) {
        const int n = Lockstep(w, ta.p, Player(x, 9.0f));
        const bool loaded = w.site()->loaded(kMid + 6, kMid);
        (loaded ? in : out) += n;
        if (loaded) booked += n * s0world::kSpringUmPerTick;
        ASSERT_EQ(w.site()->ledger().sourced, booked) << "player at " << x << ", column loaded " << loaded;
        ASSERT_EQ(w.site()->massErrorUm(), 0) << "player at " << x;
    };
    s0world::World w(MakerOf(ground));
    w.Step(ta.p, Player(kMid, 9.0f), 0.0);
    ASSERT_NE(w.site(), nullptr);
    for (int t = 0; t < 200; ++t) ASSERT_NO_FATAL_FAILURE(run(w, kMid));
    for (int x = kMid; x <= kMid + 120; x += 4) ASSERT_NO_FATAL_FAILURE(run(w, x));
    for (int t = 0; t < 200; ++t) ASSERT_NO_FATAL_FAILURE(run(w, kMid + 120));
    ASSERT_GT(w.site()->moves(), 2);
    ASSERT_GE(out, 200) << "the window left the spring behind";
    for (int x = kMid + 120; x >= kMid; x -= 4) ASSERT_NO_FATAL_FAILURE(run(w, x));
    for (int t = 0; t < 200; ++t) ASSERT_NO_FATAL_FAILURE(run(w, kMid));

    s0world::World again(MakerOf(ground));
    Reload(w, again, "s0world-spring.s0");
    again.Step(ta.p, Player(kMid, 9.0f), 0.0);
    ASSERT_NE(again.site(), nullptr);
    EXPECT_EQ(again.site()->ledger().sourced, booked) << "the load books nothing";
    EXPECT_EQ(again.site()->massErrorUm(), 0);
    const int before = in;
    for (int t = 0; t < 200; ++t) ASSERT_NO_FATAL_FAILURE(run(again, kMid));
    EXPECT_GT(in, before) << "the spring is asked for again";
    env(was.empty() ? nullptr : was.c_str());
    s0world::gSprings = hook;
}

// (#5854) An added source: its rate exactly into the ledger each tick, none after it is removed, one a `who`, counted.
TEST(S0World, AnAddedSourceBooksItsRateUntilRemoved) {
    const auto ground = [](int, int) {
        Column c;
        c.bedUm = 7000000;
        return c;
    };
    HomeBody ta;
    s0world::World w(MakerOf(ground));
    EXPECT_EQ(w.AddSource(ta.p, Over(kMid, kMid, 0.0f), 1.0f, 1), -1) << "no window yet";
    EXPECT_EQ(w.SourceCount(), 0);
    for (int k = 0; k < 40; ++k) Lockstep(w, ta.p, Player(kMid, 9.0f), 0.1);
    ASSERT_NE(w.site(), nullptr);
    EXPECT_EQ(w.AddSource(ta.p, Over(kMid + 150, kMid, 0.0f), 1.0f, 1), -1) << "outside the window";
    EXPECT_EQ(w.AddSource(ta.p, Over(kMid + 6, kMid, 0.0f), 0.0f, 1), -1);
    const int a = w.AddSource(ta.p, Over(kMid + 6, kMid, 0.0f), 0.1f, 1);
    ASSERT_GE(a, 1);
    EXPECT_EQ(w.SourceCount(), 1);
    int64_t booked = 0;
    const auto run = [&](int64_t umPerTick) {
        for (int k = 0; k < 40; ++k) booked += Lockstep(w, ta.p, Player(kMid, 9.0f)) * umPerTick;
        EXPECT_EQ(w.site()->ledger().sourced, booked);
        EXPECT_EQ(w.site()->massErrorUm(), 0);
    };
    run(2500);
    EXPECT_GT(booked, 0);
    EXPECT_EQ(w.AddSource(ta.p, Over(kMid + 6, kMid, 0.0f), 0.04f, 1), a) << "replaced";
    EXPECT_EQ(w.SourceCount(), 1);
    run(1000);
    const int b = w.AddSource(ta.p, Over(kMid - 6, kMid, 0.0f), 0.02f, 2);
    EXPECT_NE(b, a);
    EXPECT_EQ(w.SourceCount(), 2);
    run(1500);
    EXPECT_TRUE(w.RemoveSource(a));
    EXPECT_FALSE(w.RemoveSource(a));
    EXPECT_EQ(w.SourceCount(), 1);
    run(500);
    EXPECT_TRUE(w.RemoveSource(b));
    EXPECT_EQ(w.SourceCount(), 0);
    run(0);
    w.SetSpeed(6);
    EXPECT_EQ(Lockstep(w, ta.p, Player(kMid, 9.0f)), 6) << "six times the ticks";
    w.SetSpeed(1);
    EXPECT_EQ(Lockstep(w, ta.p, Player(kMid, 9.0f)), 1);
}

TEST(S0World, DrawnUnderS0UnlessSwitchedOffAndAsBeforeWithout) {
    const auto env = [](const char* v) { // nullptr: unset
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_FALLS_DRAW", v ? v : "");
#else
        if (v) setenv("RAYLIBGAME_FALLS_DRAW", v, 1);
        else unsetenv("RAYLIBGAME_FALLS_DRAW");
#endif
    };
    const char* e = std::getenv("RAYLIBGAME_FALLS_DRAW");
    const std::string envWas = e ? e : "";
    env(nullptr);
    EXPECT_TRUE(s0world::DrawOn(true, false)) << "on by default under S0";
    EXPECT_FALSE(s0world::DrawOn(false, false)) << "S0 off: the old water";
    env("0");
    EXPECT_FALSE(s0world::DrawOn(true, false)) << "the off switch";
    EXPECT_FALSE(s0world::DrawOn(false, false));
    EXPECT_TRUE(s0world::DrawOn(true, true)) << "S0 only always draws";
    env("1");
    EXPECT_TRUE(s0world::DrawOn(true, false));
    EXPECT_TRUE(s0world::DrawOn(false, false)) << "the test spot, as before";
    env(envWas.empty() ? nullptr : envWas.c_str());
}

TEST(S0World, DrawnIsTheEnvThenACallersSetDrawnThenTheDefault) {
    const auto env = [](const char* v) { // nullptr: unset
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_FALLS_DRAW", v ? v : "");
#else
        if (v) setenv("RAYLIBGAME_FALLS_DRAW", v, 1);
        else unsetenv("RAYLIBGAME_FALLS_DRAW");
#endif
    };
    const char* e = std::getenv("RAYLIBGAME_FALLS_DRAW");
    const std::string envWas = e ? e : "";
    env(nullptr);
    s0world::ClearDrawn();
    // the default: the game's pass decides, and its own mark is not a caller's
    s0world::SetShown(true);
    EXPECT_TRUE(s0world::Drawn());
    s0world::SetShown(false);
    EXPECT_FALSE(s0world::Drawn());
    EXPECT_FALSE(s0world::CallerSet());
    // a caller's SetDrawn over the default, both ways; the default draw stands down
    for (const bool set : { false, true }) {
        s0world::SetDrawn(set);
        s0world::SetShown(!set);
        EXPECT_EQ(s0world::Drawn(), set);
        EXPECT_FALSE(s0world::DrawOn(true, false, s0world::CallerSet()));
    }
    // the env over both
    env("0");
    s0world::SetDrawn(true);
    s0world::SetShown(true);
    EXPECT_FALSE(s0world::Drawn());
    EXPECT_FALSE(s0world::DrawOn(true, false, s0world::CallerSet()));
    env("1");
    s0world::SetDrawn(false);
    EXPECT_TRUE(s0world::Drawn());
    EXPECT_TRUE(s0world::DrawOn(true, false, s0world::CallerSet()));
    s0world::ClearDrawn();
    env(envWas.empty() ? nullptr : envWas.c_str());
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

// (#5854) The default flip's configuration: the world's switch on, as kNewWorldS0 = true starts a new world, and neither
// RAYLIBGAME_WATER_S0 nor _S0_ONLY set. A dry spawn and the first bucket, through the game's own call (factorywater's
// bucket calls Tip): S0 takes it and has water there afterwards.
// DISABLED_: it needs Only() to follow the world's switch, which is the flip's change (#6139). Run it with
// --gtest_also_run_disabled_tests.
TEST(S0World, DISABLED_TheFlipsFirstPourOnADrySpawn) {
    // one variable, unset for this test and put back however it ends
    struct FlipPourUnsetEnv {
        const char* const name;
        const bool had;
        const std::string was;
        explicit FlipPourUnsetEnv(const char* n) : name(n), had(std::getenv(n) != nullptr), was(had ? std::getenv(n) : "") {
#ifdef _WIN32
            _putenv_s(name, ""); // empty removes it
#else
            unsetenv(name);
#endif
        }
        ~FlipPourUnsetEnv() {
            if (!had) return;
#ifdef _WIN32
            _putenv_s(name, was.c_str());
#else
            setenv(name, was.c_str(), 1);
#endif
        }
    };
    const FlipPourUnsetEnv envS0("RAYLIBGAME_WATER_S0"), envOnly("RAYLIBGAME_WATER_S0_ONLY");
    struct FlipPourRestore { // the module's state, restored before the variables are
        const bool setting = s0world::WorldSetting();
        ~FlipPourRestore() {
            s0world::Reset();
            s0world::SetMaker(nullptr);
            s0world::SetWorldSetting(setting);
        }
    } const restore;
    s0world::StartWorldSetting(false, true);
    ASSERT_TRUE(s0world::Enabled());
    ASSERT_TRUE(s0world::Only()) << "the flip has not turned S0-only on";

    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::SetMaker(MakerOf([](int, int) { Column c; c.bedUm = 5000000; return c; }));
    for (int k = 0; k < 2000 && !(s0world::Active() && s0world::Active()->view().now); ++k) {
        s0world::Frame(&a, Player(kMid), 0.0);
        s0world::Wait();
    }
    ASSERT_TRUE(s0world::Active() && s0world::Active()->view().now) << "no window";

    const Vector3 at = Over(kMid, kMid, 5.5f);
    int64_t got = s0world::Tip(a, at, 1000000, 1);
    ASSERT_NE(got, s0spot::kNotS0) << "S0 did not take the first pour: the old water decides";
    for (int k = 0; k < 2000 && got == s0world::kPending; ++k) {
        s0world::Frame(&a, Player(kMid), 0.025);
        s0world::Wait();
        got = s0world::Tip(a, at, 1000000, 1);
    }
    ASSERT_EQ(got, 1000000);
    s0world::Frame(&a, Player(kMid), 0.025); // publish what was poured
    s0world::Wait();
    s0spot::Sample w;
    ASSERT_TRUE(s0world::Query(a, at, w)) << "the window does not answer where it was poured";
    EXPECT_GT(w.surfM, w.bedM) << "no water there (surfM is NaN when dry)";
    printf("flip first pour: took %lld um, surf %.3f m, bed %.3f m\n", (long long)got, w.surfM, w.bedM);
}

// (#6244) A save asked for while a step is in flight. The pool's workers are all held, so the step stays queued.
namespace {
struct HeldPool {
    std::atomic<bool> go{ false };
    std::atomic<unsigned> in{ 0 }, out{ 0 };
    const unsigned n = WorldJobs().threadCount();
    HeldPool() {
        for (unsigned i = 0; i < n; ++i)
            WorldJobs().submit(0.0f, [this] {
                ++in;
                while (!go.load()) std::this_thread::sleep_for(std::chrono::milliseconds(1));
                ++out;
            });
        while (in.load() < n) std::this_thread::yield();
    }
    void Release() {
        go.store(true);
        while (out.load() < n) std::this_thread::yield();
    }
    ~HeldPool() { Release(); }
};
int gDone = 0;
bool gDoneOk = false;
void Done(bool ok) { ++gDone; gDoneOk = ok; }

// The game's own path: s0world::Frame's World, SaveWorld and LoadWorldSave on a world of no bodies. Restores what it sets.
struct AskedSave {
    const std::filesystem::path dir = std::filesystem::temp_directory_path() / "s0world-asked";
    const std::string world = (dir / "world.sav").string(), was = WorldSavePath();
    const decltype(worldGen) gen = worldGen;
    const bool setting = s0world::WorldSetting();
    HomeBody home;
    static Scene& World() {
        static Scene* const scene = new Scene(Scene::NoGpu{}); // never destroyed (scene.h)
        return *scene;
    }
    AskedSave() {
        std::filesystem::remove_all(dir);
        std::filesystem::create_directories(dir);
        SetWorldSavePath(world.c_str());
        worldGen.system = {};
        worldGen.systemLoaded = true;
        gDone = 0;
        s0world::SetWorldSetting(true);
        s0world::SetMaker(MakerOf(Lake));
        Window();
    }
    ~AskedSave() {
        FlushRequestedSave();
        s0world::SetMaker(nullptr);
        s0world::SetWorldSetting(setting);
        s0save::OnWorldUnload();
        SetWorldSavePath(was.c_str());
        worldGen = gen;
        WorldLoadDoneForTest();
        std::error_code ec;
        std::filesystem::remove_all(dir, ec);
    }
    void Frame(double simS = 0.025) { s0world::Frame(&home.p, Player(kMid), simS); }
    s0world::World& W() { return *const_cast<s0world::World*>(s0world::Active()); }
    void Window() {
        for (int k = 0; k < 20000 && !(s0world::Active() && s0world::Active()->view().now); ++k) {
            Frame(0.0);
            s0world::Wait(); // not for the maker's job: that takes its time on the pool
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
        ASSERT_TRUE(s0world::Active() && s0world::Active()->view().now) << "no window";
    }
    bool Saved() const { return std::filesystem::exists(world) && std::filesystem::exists(s0save::PathFor(world)); }
};
}

TEST(S0World, AnAskedSaveDoesNotWaitForTheStepInFlight) {
    AskedSave g;
    ASSERT_FALSE(::testing::Test::HasFatalFailure());
    const int64_t had = g.W().site()->savedTotalUm(), poured = 3 * s0spot::kUmPerM3, late = 2 * s0spot::kUmPerM3;
    g.W().Pour(g.home.p, Over(kMid, kMid, 4.5f), poured, 5);
    g.Frame();
    s0world::Wait();
    uint64_t waited = 0;
    {
        HeldPool pool;
        g.Frame(); // submits a step no worker takes
        waited = g.W().waited();
        RequestSaveWorld(AskedSave::World(), Done);
        for (int k = 0; k < 3; ++k) {
            RequestedSave_Frame();
            g.Frame();
        }
        // poured after the request: still in the save
        EXPECT_EQ(g.W().Pour(g.home.p, Over(kMid, kMid, 4.5f), late, 6), late);
        EXPECT_EQ(gDone, 0);
        EXPECT_FALSE(g.Saved());
        EXPECT_EQ(g.W().waited(), waited);
    }
    bool inflight = true; // the step lands, the save still pending
    for (int k = 0; k < 5000 && (inflight = s0world::HoldForSave()); ++k) std::this_thread::sleep_for(std::chrono::milliseconds(1));
    ASSERT_FALSE(inflight);
    {
        HeldPool pool; // a step submitted now could not land
        g.Frame();
        EXPECT_FALSE(s0world::HoldForSave()) << "a step was submitted while a save was pending";
        EXPECT_EQ(gDone, 0);
    }
    RequestedSave_Frame();
    ASSERT_EQ(gDone, 1);
    EXPECT_TRUE(gDoneOk);
    EXPECT_EQ(g.W().waited(), waited) << "the save blocked for a step";
    const int64_t total = g.W().site()->savedTotalUm();
    const uint64_t hash = g.W().site()->savedHash();
    EXPECT_EQ(total, had + poured + late - g.W().site()->ledger().evaporated);
    EXPECT_EQ(g.W().site()->massErrorUm(), 0);
    const uint64_t behind = g.W().behind();
    g.Frame(); // the water runs on
    s0world::Wait();
    EXPECT_EQ(g.W().behind(), behind) << "still held after the save";

    ASSERT_TRUE(LoadWorldSave(AskedSave::World())) << LastLoadError();
    g.Window();
    EXPECT_EQ(g.W().site()->savedTotalUm(), total);
    EXPECT_EQ(g.W().site()->massErrorUm(), 0);
    EXPECT_EQ(g.W().site()->savedHash(), hash);
}

// An autosave asked for while F5's save is pending: one save, both callers told.
TEST(S0World, ASecondAskedSaveKeepsTheFirstCallback) {
    AskedSave g;
    ASSERT_FALSE(::testing::Test::HasFatalFailure());
    static int saves, second;
    saves = second = 0;
    const auto before = gBeforeSaveWorld;
    gBeforeSaveWorld = [] { ++saves; };
    {
        HeldPool pool;
        g.Frame();
        RequestSaveWorld(AskedSave::World(), Done);
        RequestSaveWorld(AskedSave::World(), [](bool ok) { second += ok; });
        EXPECT_EQ(gDone + second, 0);
    }
    FlushRequestedSave();
    gBeforeSaveWorld = before;
    EXPECT_EQ(saves, 1);
    EXPECT_EQ(gDone, 1);
    EXPECT_EQ(second, 1);
}

// A step that does not land in time: the save waits for it after all.
TEST(S0World, AnAskedSaveHasAFrameLimit) {
    AskedSave g;
    ASSERT_FALSE(::testing::Test::HasFatalFailure());
    HeldPool pool;
    g.Frame();
    RequestSaveWorld(AskedSave::World(), Done);
    int frames = 0;
    for (; frames < 1000 && !gDone; ++frames) RequestedSave_Frame();
    EXPECT_GT(frames, 1);
    EXPECT_LT(frames, 1000);
    EXPECT_EQ(gDone, 1);
    EXPECT_TRUE(g.Saved());
}

TEST(S0World, AnAskedSaveIsNotLostToAQuitALoadOrAnotherSavePath) {
    enum Case { Quit, Load, Path, Direct };
    for (const Case how : { Quit, Load, Path, Direct }) {
        AskedSave g;
        ASSERT_FALSE(::testing::Test::HasFatalFailure()) << how;
        if (how == Load) { ASSERT_TRUE(SaveWorld(AskedSave::World())); } // a save to load
        const int64_t had = how == Load ? g.W().site()->savedTotalUm() : 0, late = 2 * s0spot::kUmPerM3;
        {
            HeldPool pool;
            g.Frame();
            RequestSaveWorld(AskedSave::World(), Done);
            EXPECT_EQ(gDone, 0) << how;
            // poured after the first save: only the asked save can hold it
            if (how == Load) EXPECT_EQ(g.W().Pour(g.home.p, Over(kMid, kMid, 4.5f), late, 5), late);
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
        if (how == Quit) unloadWorld(AskedSave::World());
        if (how == Load) EXPECT_TRUE(LoadWorldSave(AskedSave::World())) << LastLoadError();
        if (how == Path) SetWorldSavePath((g.dir / "other.sav").string().c_str());
        if (how == Direct) EXPECT_TRUE(SaveWorld(AskedSave::World()));
        EXPECT_EQ(gDone, 1) << how;
        EXPECT_TRUE(gDoneOk) << how;
        EXPECT_TRUE(g.Saved()) << how;
        if (how == Load) { // by content: MinGW's file times are whole seconds
            g.Window();
            ASSERT_FALSE(::testing::Test::HasFatalFailure());
            EXPECT_GT(g.W().site()->savedTotalUm(), had + late / 2);
        }
        EXPECT_FALSE(std::filesystem::exists(g.dir / "other.sav")) << how;
        RequestedSave_Frame();
        EXPECT_EQ(gDone, 1) << how << ": saved twice";
    }
}

// (#2089) Pours under a natural roof. A scene is a made ground: column(i, j) is what the window knows of a column, rock(x, y, z)
// what is drawn there, x, y in region columns, z metres above the floor.
namespace {
struct RoofScene {
    Column (*column)(int i, int j);
    bool (*rock)(float x, float y, float z);
};
RoofScene gRoof;
bool RoofRock(const Planetoid&, Vector3 local) {
    const s0world::Anchor a = s0world::AnchorAt({ 0, 1, 0 }, kR);
    const float up = Vector3DotProduct(local, a.up);
    return gRoof.rock(Vector3DotProduct(local, a.east) / up * kR + 0.5f * kRegion,
                      Vector3DotProduct(local, a.north) / up * kR + 0.5f * kRegion, Vector3Length(local) - kFloor);
}
Column Col(float bed, int roofK0 = 0, int roofK1 = 0) {
    Column c;
    c.bedUm = (int64_t)(bed * 1e6f);
    c.roofK0 = (int16_t)roofK0;
    c.roofK1 = (int16_t)roofK1;
    return c;
}
// region columns (x, y) and metres above the floor, body-local
Vector3 At(float x, float y, float z) {
    const s0world::Anchor a = s0world::AnchorAt({ 0, 1, 0 }, kR);
    const Vector3 d = Vector3Add(Vector3Scale(a.up, kR), Vector3Add(Vector3Scale(a.east, x - 0.5f * kRegion), Vector3Scale(a.north, y - 0.5f * kRegion)));
    return Vector3Scale(Vector3Normalize(d), kFloor + z);
}
// the water of the nine columns round (i, j), um
std::array<int64_t, 9> Nine(const s0sites::Site& site, int i, int j) {
    std::array<int64_t, 9> um{};
    for (int k = 0; k < 9; ++k) um[(size_t)k] = site.waterUm(i + k % 3 - 1, j + k / 3 - 1);
    return um;
}
// Pours a bucket (1 m^3) and then an outlet's 1 m^3 at the point; both go in or both are refused, exact either way. Going
// in, all of it is in the column (di, dj) from the point's own, read before a tick has let it flow.
void PourInScene(RoofScene scene, float x, float y, float z, bool goesIn, int di = 0, int dj = 0) {
    const OnlyEnv only;
    gRoof = scene;
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf([](int i, int j) { return gRoof.column(i, j); }));
    w.solid = RoofRock;
    w.Step(a, Player(kMid), 0.0);
    ASSERT_NE(w.site(), nullptr);
    const int64_t had = w.site()->totalUm(), m3 = s0spot::kUmPerM3;
    const Vector3 at = At(x, y, z);
    EXPECT_EQ(w.Tip(a, at, m3, 1), goesIn ? s0world::kPending : 0);
    EXPECT_EQ(w.Pour(a, at, m3, 2), goesIn ? m3 : 0);
    EXPECT_EQ(w.earlyBook().sum(), 0);
    const int pi = (int)x, pj = (int)y;
    const std::array<int64_t, 9> before = Nine(*w.site(), pi, pj);
    w.ForSave([&](uint64_t, s0sites::Site& site) { // the queued pours go in, with no tick after them
        const std::array<int64_t, 9> after = Nine(site, pi, pj);
        for (int k = 0; k < 9; ++k)
            EXPECT_EQ(after[(size_t)k] - before[(size_t)k], goesIn && k % 3 - 1 == di && k / 3 - 1 == dj ? 2 * m3 : 0)
                << "column " << k % 3 - 1 << ", " << k / 3 - 1 << " from the point's";
    });
    Lockstep(w, a, Player(kMid));
    if (goesIn) EXPECT_EQ(w.Tip(a, at, m3, 1), m3);
    EXPECT_EQ(w.heldUm(), 0);
    EXPECT_EQ(w.site()->totalUm() + w.site()->ledger().evaporated, had + (goesIn ? 2 * m3 : 0));
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}
Column FlatRoofed(int, int) { return Col(2, 6, 8); }
bool FlatRoofedRock(float, float, float z) { return z < 2 || (z >= 6 && z < 8); }
Column HillColumn(int, int) { return Col(10); }
// a dug tunnel east to west along row kMid under a hill 10 m high; its air reaches 0.8 m into row kMid + 1
Column TunnelColumn(int, int j) { return j == kMid ? Col(2, 5, 10) : Col(10); }
bool TunnelRock(float, float y, float z) { return z < 2 || z >= 10 || (z >= 5) || !(y >= kMid && y < kMid + 1.8f); }
} // namespace

TEST(S0World, APourInADugRoomGoesIn) { PourInScene({ FlatRoofed, FlatRoofedRock }, kMid + 0.5f, kMid + 0.5f, 2.6f, true); }

TEST(S0World, APourOnTopOfARoofIsRefused) { PourInScene({ FlatRoofed, FlatRoofedRock }, kMid + 0.5f, kMid + 0.5f, 8.6f, false); }

TEST(S0World, APourUnderANaturalOverhangGoesIn) {
    PourInScene({ [](int i, int) { return i <= kMid ? Col(2, 6, 7) : Col(2); },
                  [](float x, float, float z) { return z < 2 || (x < kMid + 1 && z >= 6 && z < 7); } },
                kMid + 0.5f, kMid + 0.5f, 2.6f, true);
}

// the point under the bed of its column by less than the slack: the side of a tunnel's mouth, under the open sky
TEST(S0World, APourAtATunnelMouthGoesIn) {
    PourInScene({ [](int, int) { return Col(5); }, [](float, float, float z) { return z < 4.6f; } }, kMid + 0.5f, kMid + 0.5f, 4.7f, true);
}

// 76 degrees: at the low edge of its column the point is more than 1 m under the column's bed, so the next one down takes it
TEST(S0World, APourOnASteepOpenSlopeGoesIn) {
    PourInScene({ [](int i, int) { return Col(std::clamp(6.0f - 4.0f * (float)(i - kMid), 1.0f, 14.0f)); },
                  [](float x, float, float z) { return z < std::clamp(6.0f - 4.0f * (x - kMid - 0.5f), 1.0f, 14.0f); } },
                kMid + 0.95f, kMid + 0.5f, 4.8f, true, 1, 0);
}

// the tunnel's own air, but a column whose bed is the hill's top: the tunnel's column beside it takes it
TEST(S0World, APourBesideADugTunnelGoesIntoTheTunnel) {
    PourInScene({ TunnelColumn, TunnelRock }, kMid + 0.5f, kMid + 1.4f, 2.6f, true, 0, -1);
}

// rock between the point and the tunnel, or no tunnel column among the nine
TEST(S0World, APourWithRockBetweenItAndTheTunnelIsRefused) {
    PourInScene({ TunnelColumn, [](float x, float y, float z) { return (y >= kMid + 1 && y < kMid + 1.1f) || TunnelRock(x, y, z); } },
                kMid + 0.5f, kMid + 1.4f, 2.6f, false);
    PourInScene({ TunnelColumn, TunnelRock }, kMid + 0.5f, kMid + 2.4f, 2.6f, false);
}

TEST(S0World, APourInANaturalCaveIsRefused) {
    PourInScene({ HillColumn, [](float, float, float z) { return z < 2 || (z >= 6 && z < 10); } }, kMid + 0.5f, kMid + 0.5f, 2.6f, false);
}

// the 1 m margin, from both sides: a thin overhang's floor cleared it by 0.1 m on real ground
TEST(S0World, APourMoreThanAMetreUnderTheBedIsRefused) {
    const RoofScene thin{ [](int, int) { return Col(5); }, [](float, float, float z) { return z < 2; } };
    PourInScene(thin, kMid + 0.5f, kMid + 0.5f, 3.9f, false);
    PourInScene(thin, kMid + 0.5f, kMid + 0.5f, 4.1f, true);
}

// an outlet's water beyond the window, for a point on top of a roof, stays booked when the window gets there
TEST(S0World, AnOutletsBookedPourOntoARoofStaysBooked) {
    const OnlyEnv only;
    gRoof = { FlatRoofed, FlatRoofedRock };
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf([](int i, int j) { return gRoof.column(i, j); }));
    w.solid = RoofRock;
    w.Step(a, Player(kMid), 0.0);
    const int64_t m3 = s0spot::kUmPerM3;
    const Vector3 roofed = At(kMid + 100.5f, kMid + 0.5f, 8.6f), room = At(kMid + 100.5f, kMid + 4.5f, 2.6f);
    EXPECT_EQ(w.Pour(a, roofed, m3, 1), m3);
    EXPECT_EQ(w.Pour(a, room, m3, 2), m3);
    for (int t = 0; t < 20; ++t) Lockstep(w, a, Player(kMid + 90));
    ASSERT_NE(w.site(), nullptr);
    EXPECT_EQ(w.earlyBook().sum(), m3) << "the roofed one only";
    EXPECT_EQ(w.site()->totalUm() + w.heldUm() + w.site()->ledger().evaporated, 2 * m3);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

// an outlet's water beyond the window, beside a dug tunnel: when the window gets there it goes into the tunnel's column
TEST(S0World, AnOutletsBookedPourBesideATunnelGoesIntoTheTunnel) {
    const OnlyEnv only;
    gRoof = { TunnelColumn, TunnelRock };
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf([](int i, int j) { return gRoof.column(i, j); }));
    w.solid = RoofRock;
    w.Step(a, Player(kMid), 0.0);
    const int64_t m3 = s0spot::kUmPerM3;
    EXPECT_EQ(w.Pour(a, At(kMid + 100.5f, kMid + 1.4f, 2.6f), m3, 1), m3);
    ASSERT_EQ(w.earlyBook().sum(), m3);
    for (int t = 0; t < 200 && w.earlyBook().sum() != 0; ++t) Lockstep(w, a, Player(kMid + 90));
    ASSERT_EQ(w.earlyBook().sum(), 0);
    ASSERT_NE(w.site(), nullptr);
    // the water runs along its row only: the tunnel's row, or the hill's top where the point's own column is
    int64_t tunnel = 0, hill = 0;
    for (int i = kMid + 40; i < kMid + 160; ++i) {
        tunnel += std::max<int64_t>(0, w.site()->waterUm(i, kMid));
        hill += std::max<int64_t>(0, w.site()->waterUm(i, kMid + 1));
    }
    EXPECT_EQ(tunnel, m3 - w.site()->ledger().evaporated);
    EXPECT_EQ(hill, 0);
    EXPECT_EQ(w.heldUm(), 0);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

// What stays booked (here: old water the window had refused, BookRefused) is in the mass account, and the window is asked
// about it once, not every tick: again only when it has been built anew.
namespace {
bool gSlab = false;
int gAsked = 0;
bool SlabRock(const Planetoid& p, Vector3 local) {
    ++gAsked;
    return RoofRock(p, local);
}
} // namespace

TEST(S0World, ARefusedBookedPourIsCountedAndNotAskedEveryTick) {
    const OnlyEnv only;
    gSlab = true;
    gRoof = { TunnelColumn, [](float x, float y, float z) { return (gSlab && y >= kMid + 1 && y < kMid + 1.1f) || TunnelRock(x, y, z); } };
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf([](int i, int j) { return gRoof.column(i, j); }));
    w.solid = SlabRock;
    w.Step(a, Player(kMid), 0.0);
    ASSERT_NE(w.site(), nullptr);
    const int64_t had = w.site()->totalUm(), m3 = s0spot::kUmPerM3;
    ASSERT_TRUE(w.BookRefused(a.id, At(kMid + 0.5f, kMid + 1.4f, 2.6f), (double)m3));
    auto booked = [&](const char* when) {
        EXPECT_EQ(w.earlyBook().sum(), m3) << when;
        EXPECT_EQ(w.heldUm(), m3) << when;
        EXPECT_EQ(w.site()->totalUm() + w.site()->ledger().evaporated, had) << when;
    };
    gAsked = 0;
    booked("just booked");
    Lockstep(w, a, Player(kMid));
    const int once = gAsked;
    EXPECT_GT(once, 0) << "the tunnel's columns are tried, and the slab is in the way";
    for (int t = 0; t < 40; ++t) { Lockstep(w, a, Player(kMid)); booked("the same window"); }
    EXPECT_EQ(gAsked, once);
    const uint64_t first = w.view().generation;
    for (int t = 0; t < 40; ++t) { Lockstep(w, a, Player(kMid + 20)); booked("a moved window"); }
    EXPECT_NE(w.view().generation, first);
    EXPECT_EQ(gAsked, 2 * once);
    gSlab = false;
    for (int t = 0; t < 40; ++t) Lockstep(w, a, Player(kMid));
    EXPECT_EQ(w.earlyBook().sum(), 0) << "the way is open and the window new: it goes in";
    EXPECT_EQ(w.heldUm(), 0);
    EXPECT_EQ(w.site()->totalUm() + w.site()->ledger().evaporated, had + m3);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

namespace {
// ground at the box floor around a 10 m pit dug in the middle column, 9.5 m of water in it: all counted under the floor.
// (#6427) Dug, from ground at the floor: generated ground under the floor holds no water.
Column FilledPit(int i, int j) {
    Column c;
    const bool pit = i == kMid && j == kMid;
    c.bedUm = pit ? -10000000 : 0;
    c.depthUm = pit ? 9500000 : 0;
    if (pit) c.cutUm = 10000000, c.naturalDepthUm = 0;
    return c;
}
} // namespace

// (#6193) Counted water is queried from the true bed up, and a take or a scoop in reach of it gets it back.
TEST(S0World, ACountedPitIsQueriedFromItsTrueBedAndGivesItsWaterBack) {
    for (const bool scoop : { false, true }) {
        HomeBody ta;
        Planetoid& a = ta.p;
        s0world::World w(MakerOf(FilledPit));
        w.Step(a, Player(kMid), 0.0);
        Lockstep(w, a, Player(kMid));
        const s0sites::Site& site = *w.site();
        ASSERT_EQ(site.countedUm(kMid, kMid), 9500000);
        const Vector3 at = Over(kMid, kMid, 0.5f);
        s0spot::Sample s;
        ASSERT_TRUE(w.Query(a, at, s));
        EXPECT_NEAR(s.surfM, -0.5f, 0.01f);
        EXPECT_NEAR(s.bedM, -10.0f, 0.01f);
        const int64_t had = site.totalUm(), want = 500000; // the 0.5 m over z - reach = -1 m
        auto ask = [&] { return scoop ? w.Scoop(a, at, 1.5f, want, 1) : w.Take(a, at, 1.5f, want, 1); };
        EXPECT_EQ(ask(), scoop ? s0world::kPending : 0) << "asked, not there yet";
        Lockstep(w, a, Player(kMid));
        EXPECT_EQ(ask(), want) << scoop;
        EXPECT_EQ(site.countedUm(kMid, kMid), 9000000);
        EXPECT_EQ(site.totalUm() + want, had);
        EXPECT_EQ(site.massErrorUm(), 0);
    }
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
// (#6427) On a flat plain a cellar 20 m under the ground takes a pour and gives it back to a pump's intake.
TEST(S0World, ACellarTwentyMetresUnderAPlainTakesAndGivesWater) {
    const OnlyEnv only; // S0 only: a dry window takes a pour (#6205)
    for (const unsigned seed : { 7u, 42u, 1234u }) {
        HomeBody body("s0reach", seed);
        Planetoid& a = body.p;
        const auto pf = std::dynamic_pointer_cast<const PlanetField>(a.field);
        Vector3 dir{};
        float ground = 0;
        bool found = false;
        for (int n = 0; n < 1000 && !found; ++n) { // a spiral over the planet, to the first plain
            const float y = 1.0f - ((float)n + 0.5f) / 500.0f, r = std::sqrt(1.0f - y * y), turn = 2.399963f * (float)n;
            dir = Vector3Normalize(Vector3{ r * std::cos(turn), y, r * std::sin(turn) });
            ground = pf->elevation(dir, 0.0f);
            if (ground < 1.0f) continue;
            const s0source::Region fit = s0source::FitRegion(*pf, dir, s0world::kPlanetRegion, s0world::kPlanetRegion);
            found = fit.reliefM < 10.0f; // so under 19 m of reach with 8 m kept under the lowest ground
        }
        ASSERT_TRUE(found) << seed;
        for (float d = 0.0f; d <= 20.0f; d += 1.5f) Dig(a, Vector3Scale(dir, kR + ground - d), 2.5f);
        s0world::World w([](const Planetoid& p, const s0world::Anchor& at) -> s0world::Job {
            const s0world::Job made = s0world::PlanetMaker()(p, at);
            return [made](s0world::Region& out, std::string& why) {
                const bool ok = made(out, why);
                out.cfg.window = 64; // the planet's own floor, a small window for the test's time
                out.cfg.moveAt = 16;
                return ok;
            };
        });
        const Vector3 player = Vector3Scale(dir, kR + ground + 1.7f), bottom = Vector3Scale(dir, kR + ground - 20.0f);
        for (int n = 0; n < 200 && !w.view().now; ++n) Lockstep(w, a, player, 0.0);
        ASSERT_NE(w.view().now, nullptr) << seed;
        for (int n = 0; n < 400; ++n) Lockstep(w, a, player); // the dig's columns in, the water settled
        EXPECT_EQ(w.Pour(a, bottom, s0spot::kUmPerM3, 1), s0spot::kUmPerM3) << seed << ": the pour";
        int64_t took = 0;
        for (int n = 0; n < 40 && took <= 0; ++n) {
            Lockstep(w, a, player);
            took = w.Take(a, bottom, 2.5f, s0spot::kUmPerM3 / 2, 2);
        }
        EXPECT_GT(took, 0) << seed << ": the intake";
    }
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
// (#6427) A valley floor beside a mountain is inside the box: 24 m under the lowest ground, 24 m over the highest.
TEST(S0World, ARegionBesideAMountainHasItsValleyFloorInside) {
    for (const unsigned seed : { 7u, 42u, 1234u }) {
        HomeBody body("s0reach", seed);
        const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.p.field);
        bool found = false;
        for (int n = 0; n < 4000 && !found; ++n) { // a spiral over the planet, to the first such region
            const float y = 1.0f - ((float)n + 0.5f) / 2000.0f, r = std::sqrt(1.0f - y * y), turn = 2.399963f * (float)n;
            const Vector3 dir = Vector3Normalize(Vector3{ r * std::cos(turn), y, r * std::sin(turn) });
            if (pf->elevation(dir, 0.0f) < 60.0f) continue;
            const s0source::Region fit = s0source::FitRegion(*pf, dir, s0world::kPlanetRegion, s0world::kPlanetRegion);
            if (fit.reliefM < 400.0f) continue;
            found = true;
            float lo = 1e9f, hi = -1e9f; // FitRegion's samples, half a metre off
            for (int j = 0; j <= fit.ny; j += 32)
                for (int i = 0; i <= fit.nx; i += 32) {
                    const float e = pf->elevation(s0source::ColumnDir(fit, i, j, pf->radius), 0.0f);
                    lo = std::min(lo, e);
                    hi = std::max(hi, e);
                }
            EXPECT_LE(fit.floorM, lo - 23.0f) << seed << " " << n;
            EXPECT_GE(fit.floorM + (float)fit.layers, hi + 23.0f) << seed << " " << n;
            EXPECT_LE((float)fit.layers, fit.reliefM + 64.0f) << seed << " " << n;
            EXPECT_FALSE(fit.clipped) << seed << " " << n;
        }
        EXPECT_TRUE(found) << seed;
    }
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
// (#6503) In open sea the region box reaches 24 m over the sea, also where all the ground is under it, and the sea stands at
// sea level, not at the box's top.
TEST(S0World, ARegionInOpenSeaHasItsSeaAtSeaLevel) {
    const auto round16 = [](float m) { return ((int)std::ceil(m) + 15) / 16 * 16; };
    for (const unsigned seed : { 7u, 42u, 1234u }) {
        HomeBody body("s0reach", seed);
        const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.p.field);
        int raised = 0, points = 0;
        bool found = false;
        for (int n = 0; n < 4000 && points < 300; ++n) { // a spiral over the planet's open sea
            const float y = 1.0f - ((float)n + 0.5f) / 2000.0f, r = std::sqrt(1.0f - y * y), turn = 2.399963f * (float)n;
            const Vector3 dir = Vector3Normalize(Vector3{ r * std::cos(turn), y, r * std::sin(turn) });
            if (pf->elevation(dir, 0.0f) > -30.0f) continue;
            ++points;
            const s0source::Region fit = s0source::FitRegion(*pf, dir, s0world::kPlanetRegion, s0world::kPlanetRegion);
            EXPECT_GE(fit.floorM + (float)fit.layers, 24.0f) << seed << " " << n;
            // the ground alone (highest + 24 m over floor(lowest - 24): relief + 48 to 49 m of layers) may end under the sea
            if (fit.floorM + (float)round16(fit.reliefM + 49.0f) >= 0.0f) continue;
            ++raised;
            EXPECT_EQ(fit.layers, round16(24.0f - fit.floorM)) << seed << " " << n;
            if (found) continue;
            float hi = -1e9f; // FitRegion's samples, half a metre off
            for (int j = 0; j <= fit.ny; j += 32)
                for (int i = 0; i <= fit.nx; i += 32) hi = std::max(hi, pf->elevation(s0source::ColumnDir(fit, i, j, pf->radius), 0.0f));
            if (hi > -40.0f) continue;
            found = true;
            std::string why;
            const auto src = s0source::Make(pf, nullptr, fit, &why);
            ASSERT_NE(src, nullptr) << why;
            std::vector<Column> col((size_t)s0sites::kChunk * s0sites::kChunk);
            src->chunk(fit.nx / (2 * s0sites::kChunk), fit.ny / (2 * s0sites::kChunk), col.data());
            for (size_t q = 0; q < col.size(); q += 97)
                EXPECT_NEAR((double)fit.floorM * 1e6 + (double)(col[q].bedUm + col[q].depthUm), 0.0, 1000.0) << seed << " " << q;
        }
        EXPECT_TRUE(found) << seed;
        EXPECT_GT(raised, 0) << seed;
    }
}
#endif
#ifdef RAYLIBGAME_UNIT_TESTS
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
constexpr int kPartCells = 500, kPartColumns = 8;  // (#5863) a Step's budget for placed parts; 2000 cells took 2-7 ms of the main thread on a budget machine; (#6092) footprints make a cell dearer
constexpr int kPartColumnsFirst = 250;             // before a region's first window: nothing there to push water in
// (#5854) In the sidecar's `refused` list: an EarlyBook entry, not old water to give back.
constexpr uint64_t kEarlyBit = 1ull << 63;
// (#5854) The most one payment of a booked pour adds to a column; the rest goes to the next rings out.
constexpr int64_t kEarlyColumnUm = 1'000'000;
// (#5991) What is booked counts against a far take from this much past its reach: two discs that share a column are no
// further apart than one reach, the longest other one (the pump's 2.5 m) and the columns' own rounding.
constexpr float kFarBookM = 4.0f;
constexpr float kFarReadReachM = 2.5f; // the pump's: a place reads dry when a pump there gets nothing for the booked water

bool Covers(const s0sites::Config& c, int ox, int oy, int px, int py) { // Site::covers for a published window
    const int W = c.window, m = W / 8;
    auto in = [&](int p, int o, int n) { return p >= o + (o > 0 ? m : 0) && p < o + W - (o + W < n ? m : 0); };
    return in(px, ox, c.regionNx) && in(py, oy, c.regionNy);
}

} // namespace

Water WaterIn(const s0snap::Snapshot& s, const std::vector<uint8_t>* loaded, float x, float y, float z, float radiusM) {
    Water out;
    const float c = s.cellM, r = std::max(radiusM, 0.5f * c);
    auto column = [&](float at, int n) { return (int)std::clamp(std::floor(at / c), -1.0f, (float)n); };
    const int i0 = std::max(0, column(x - r, s.nx)), i1 = std::min(s.nx - 1, column(x + r, s.nx));
    const int j0 = std::max(0, column(y - r, s.ny)), j1 = std::min(s.ny - 1, column(y + r, s.ny));
    float m3 = 0, disc = 0, mx = 0, my = 0;
    for (int j = j0; j <= j1; ++j)
        for (int i = i0; i <= i1; ++i) {
            const float dx = (i + 0.5f) * c - x, dy = (j + 0.5f) * c - y;
            if (std::fabs(dx) > r || std::fabs(dy) > r || (loaded && !(*loaded)[(size_t)j * s.nx + i])) continue;
            const s0snap::Column& col = s.at(i, j);
            if (!(col.depthM > 0)) continue; // dry (surfM is NaN)
            const float wet = std::min(col.surfM, z + r) - std::max(col.surfM - col.depthM, z - r);
            if (!(wet > 0)) continue;
            const float v = wet * c * c;
            m3 += v;
            if (dx * dx + dy * dy > r * r) continue;
            disc += v;
            mx += v * col.velX;
            my += v * col.velY;
        }
    out.m3 = m3;
    const float moved = std::sqrt(mx * mx + my * my); // m^4/s
    out.flowM3s = moved / (2.0f * r);
    out.speedMs = disc > 0 ? moved / disc : 0.0f;
    return out;
}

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

void Saved::finish() {
    for (Stored& s : regions) {
        if (!s.moving) continue;
        s0save::Io io(s.words);
        io.list(s.moving->bytes());
        s.moving.reset();
    }
}

void Saved::io(s0save::Io& io) {
    if (io.saving()) finish();
    auto v3 = [&](Vector3& v) { io.value(v.x); io.value(v.y); io.value(v.z); };
    regions.resize(io.count(regions.size(), 64));
    for (Stored& s : regions) {
        io.value(s.body); io.value(s.seed);
        v3(s.anchor.up); v3(s.anchor.east); v3(s.anchor.north); io.value(s.anchor.radius);
        io.value(s.regionNx); io.value(s.regionNy); io.value(s.current); io.value(s.um); io.value(s.gen);
        io.list(s.words); io.list(s.wet);
    }
    refused.resize(io.count(refused.size(), 28));
    for (Back& b : refused) { io.value(b.body); v3(b.at); io.value(b.um); }
    if (io.saving() || io.version >= 6) io.value(toppedUpUm);
}

int64_t Saved::totalUm() const {
    int64_t um = 0;
    for (const Stored& s : regions) um += s.um;
    for (const Back& b : refused) um += b.um;
    return um;
}

// (#6244) None: the file's checksum already covers every byte, and a second serialisation and hash was 40% of the save.
uint64_t Saved::stateHash() const { return 0; }

// Applied in this order within a step, then by `who`: the same whatever order the calls came in.
struct World::Command {
    enum Kind : uint8_t { Edit, Early, Return, Receive, Pour, Tip, Scoop, Take, Source };
    // Source: the source `who` (its handle) in column (x, y) gives um a tick from now; um 0: it is gone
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

// um: Early: what of `sent` (signed) is still to do; Take, Scoop: what was removed; Tip: what went in (all or 0); Pour, Return, Receive: what was NOT accepted, of sent.
struct World::Result {
    int kind = 0;
    uint64_t who = 0, body = 0;
    Vector3 at{};
    int64_t um = 0, sent = 0;
    int64_t topped = 0; // Scoop: of the bucketful, what was not there (#6427)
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
    std::vector<int64_t> under;   // window * window: um the true bed lies under them (Site::underUm)
    std::vector<int64_t> ground;  // window * window: Site::groundUm; empty without detail
    std::vector<Result> results;  // of the commands applied since the last snapshot
    s0sites::FarTiles far;        // (#5991) "S0 only": what changed for the far reads (Site::farDelta)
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
    struct Spring { int i, j; int64_t um; int handle; };
    std::vector<Spring> springs; // region columns, um a tick; the natural ones (gSprings, handle 0) and AddSource's. Not saved
    std::set<uint32_t> wetTiles; // 16 x 16 columns that ever had water: a drained lake stays S0's, and dry
    const swe::Hybrid* seen = nullptr;
    int seenX = 0, seenY = 0;
    s0spot::TrickleBand band; // of the snapshots this publishes
    bool s0 = false;
    bool only = false;        // S0 only: water put into a dry window makes it answer
    int builds = -1;          // the site's moves() + rebuilds() at `generation`
    uint64_t generation = 0;
    uint64_t ran = 0;         // the window's own tickNo starts at 0 again after a move with no overlap
    std::vector<Result> results;

    void update() {
        if (near || site->building()) site->update(px, py);
    }

    // (#6205) water went in at (i, j): a window that was built dry answers from now on, as for a spring
    void wet(int i, int j) {
        if (!only) return;
        wetTiles.insert(((uint32_t)(j / 16) << 16) | (uint32_t)(i / 16));
        s0 = true;
    }

    void apply(const Command& c) {
        Result res{ (int)c.kind, c.who, c.body, c.at, 0, c.um };
        if (c.kind == Command::Pour || c.kind == Command::Return) res.at = { c.x, c.y, 0 }; // region columns
        const int i = (int)c.x, j = (int)c.y;
        switch (c.kind) {
        case Command::Edit: site->setColumns(c.what, c.cols); return;
        case Command::Early: { // (#5854) the nearest columns first; what no column takes stays booked
            int64_t left = c.um < 0 ? -c.um : c.um;
            for (int d = 0; d < cfg.window && left > 0; ++d)
                for (int y = -d; y <= d && left > 0; ++y)
                    for (int x = -d; x <= d && left > 0; x += std::abs(y) == d ? 1 : 2 * d) {
                        const int64_t did = std::max<int64_t>(0, c.um < 0 ? site->takeUm(i + x, j + y, left) : site->pourUm(i + x, j + y, std::min(left, kEarlyColumnUm)));
                        left -= did;
                        if (did > 0 && c.um > 0) { // a window that was built dry answers from now on, as for a spring
                            wetTiles.insert(((uint32_t)((j + y) / 16) << 16) | (uint32_t)((i + x) / 16));
                            s0 = true;
                        }
                    }
            res.um = c.um < 0 ? -left : left;
            break;
        }
        case Command::Source: {
            const int handle = (int)c.who;
            springs.erase(std::remove_if(springs.begin(), springs.end(), [&](const Spring& s) { return s.handle == handle; }), springs.end());
            if (c.um > 0) springs.push_back({ i, j, c.um, handle });
            return;
        }
        case Command::Return:
        case Command::Receive:
        case Command::Pour: {
            const int64_t put = std::max<int64_t>(0, site->pourUm(i, j, c.um));
            if (put > 0) wet(i, j);
            res.um = c.um - put;
            break;
        }
        case Command::Tip: {
            const int64_t put = std::max<int64_t>(0, site->pourUm(i, j, c.um));
            if (put < c.um && put > 0) site->takeUm(i, j, put);
            res.um = put < c.um ? 0 : c.um;
            if (res.um > 0) wet(i, j);
            break;
        }
        case Command::Scoop:
        case Command::Take: {
            const swe::Hybrid* w = site->window();
            if (!w) break;
            const int ox = site->originX(), oy = site->originY();
            std::vector<s0spot::Reachable> cols;
            s0spot::ReachColumns(*w, c.x - (float)ox, c.y - (float)oy, c.z, c.reach, w->g.config().cellMm * 1e-3f, cols,
                                 [&](int x, int y) { return std::pair{ site->countedUm(ox + x, oy + y), site->underUm(ox + x, oy + y) }; });
            if (c.kind == Command::Scoop) {
                int64_t could = 0;
                for (const s0spot::Reachable& r : cols) could += r.um;
                if (could < BucketLeastUm(c.um)) break;
            }
            for (const s0spot::Reachable& r : cols) {
                const int64_t want = std::min(c.um - res.um, r.um);
                if (want > 0) res.um += std::max<int64_t>(0, site->takeUm(ox + r.i, oy + r.j, want));
            }
            if (c.kind == Command::Scoop) { // decided above: a full bucket (#6427)
                res.topped = c.um - res.um;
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
        if (site->window() && !site->overdue()) spring(); // only before a tick that runs
        const bool did = site->tick(); // none while overdue
        stalled |= site->window() && !did;
        ran += did;
    }

    void spring() {
        for (const auto [i, j, um, handle] : springs) {
            if (!site->loaded(i, j)) continue;
            const int64_t room = kSpringStandUm - site->waterUm(i, j);
            if (room <= 0 || site->sourceUm(i, j, std::min(room, um)) <= 0) continue;
            wetTiles.insert(((uint32_t)(j / 16) << 16) | (uint32_t)(i / 16));
            s0 = true; // a window that was built dry answers from now on
        }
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
        if (only) site->farDelta(out.far);
        out.results.swap(results);
        results.clear();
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
        out.under.resize((size_t)W * W);
        out.ground.resize(detail ? (size_t)W * W : 0);
        for (int j = 0; j < W; ++j)
            for (int i = 0; i < W; ++i) {
                out.loaded[(size_t)j * W + i] = s.loaded(seenX + i, seenY + j);
                out.counted[(size_t)j * W + i] = s.countedUm(seenX + i, seenY + j);
                out.under[(size_t)j * W + i] = s.underUm(seenX + i, seenY + j);
                if (detail) out.ground[(size_t)j * W + i] = s.groundUm(seenX + i, seenY + j);
            }
    }
};

// (#6066) One edit's blocks, scanned by any number of threads. scan(k) gives the columns of block k; it runs on any of them,
// so it owns, unchanging, all it reads. Held by shared_ptr in every job.
struct World::EditBatch {
    EditBatch(size_t blocks, std::function<std::vector<swe::ColumnRock>(size_t)> fn) : blocks(blocks), scan(std::move(fn)), out(blocks) {}
    void Run() { // scans what nobody has taken yet
        for (size_t k; (k = next.fetch_add(1)) < blocks;) {
            out[k] = scan(k);
            done.fetch_add(1, std::memory_order_release);
        }
    }
    // Every block's columns in the order given: scans what is left (a busy or dropped job) and waits. Once, from one thread.
    std::vector<swe::ColumnRock> Take() {
        Run();
        SpinWaitBackoff([this] { return done.load(std::memory_order_acquire) == blocks; });
        std::vector<swe::ColumnRock> all;
        for (std::vector<swe::ColumnRock>& b : out) all.insert(all.end(), std::make_move_iterator(b.begin()), std::make_move_iterator(b.end()));
        return all;
    }
    const size_t blocks;
    const std::function<std::vector<swe::ColumnRock>(size_t)> scan;
    std::vector<std::vector<swe::ColumnRock>> out;
    std::atomic<size_t> next{ 0 }, done{ 0 };
};

struct World::Own {
    struct Back { int64_t um = 0; int x = 0, y = 0; }; // a refused pour and its column
    struct Hand { // water taken for a Take or a Scoop
        int64_t held = 0;   // what was removed: all that goes back
        int64_t topped = 0; // Scoop: the rest of the bucketful, which only a collect gets (#6427)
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
    uint64_t gen = 0; // Region::gen
    std::unique_ptr<s0async::StepRunner<Sim>> run;
    s0parts::Tracker parts; // (#5863) placed blocks and parts on their way to the site
    int natural = 0;        // gSprings' springs in this region
    bool primed = false;    // they are all in: the first window may be asked for
    uint64_t tag = 0;
    std::vector<uint8_t> had; // (#6079) regionNx * regionNy: in the loaded save, or covered since
    double carryUm = 0; // fraction of a um of the old water not yet poured
    double owedS = 0;
    int px = 0, py = 0;
    bool near = false, inflight = false, detailed = true;
    bool edited = false; // View::edited
    std::vector<Command> edits;
    std::deque<std::pair<int, int>> dirty; // (#5863) blocks to rescan, oldest first: (column / kBlock) east, north
    std::deque<std::pair<uint64_t, std::shared_ptr<EditBatch>>> batches; // (#6066) (tick to apply before, batch), oldest first
    std::map<std::pair<int, uint64_t>, Command> queued; // one a kind and `who`
    std::map<std::pair<int, uint64_t>, Hand> hands;     // (Command::Take or Scoop, who)
    std::map<std::tuple<uint64_t, int, int>, Back> returned; // refused pours, by who and column (#6427)
    struct Tipped { bool done = false; int64_t um = 0, sent = 0; int x = 0, y = 0; }; // a Tip: um went in, of sent
    std::map<uint64_t, Tipped> tips;                    // by who, until the bucket asks
    int64_t pouring = 0;                                // um of pour commands queued or in flight
    s0sites::FarCopy copy;                              // (#5991) the site as the far calls read it
    struct Ask { Vector3 at{}; float reach = 0; int64_t um = 0; }; // (#5991) a far Take or Scoop waiting for ServeFar
    std::map<std::pair<int, uint64_t>, Ask> asks;       // one a kind and `who`
    std::vector<Command> sent;                          // Early, Take and Scoop in the step in flight, for BookedNear

    const Shot* pub = nullptr; // the runner's latest(), a plain read for queries
    const Shot* shot() const { return pub; }
    void queuePour(Command::Kind kind, uint64_t who, float x, float y, int64_t um, uint64_t back = 0, Vector3 at = {}) {
        // (#6427) one command a column: water for two columns under one `who` stays two, else all of it went to the last
        std::pair<int, uint64_t> key{ kind, who };
        for (auto it = queued.find(key); it != queued.end() && ((int)it->second.x != (int)x || (int)it->second.y != (int)y); it = queued.find(key))
            key.first += 16; // past the kinds: only a slot of its own in the map
        Command& c = queued[key];
        c.kind = kind; c.who = who; c.x = x; c.y = y; c.um += um; c.body = back; c.at = at;
        pouring += um;
    }
};

// A region on its way. The job and pend share it; a dropped one is let go of and the job's result dies with it.
struct World::Pending {
    Job job;
    Region region;
    Anchor anchor;
    std::vector<Vector3> springs; // body-local, asked on the main thread
    std::string why;
    uint64_t body = 0;
    uint64_t netId = 0;
    uint32_t seed = 0;
    std::unique_ptr<Stored> from; // a saved region on its way back (a copy: kept holds it until the site has the water)
    Vector3 at{};
    std::shared_ptr<const TerrainDeltas> edits; // the body's, as the job reads them
    bool ok = false;
    std::atomic<bool> done{ false };
};

World::World(Maker m, JobSystem* js) : make(std::move(m)), jobs(js) {
    if (!jobs) own = std::make_unique<JobSystem>(1);
}
World::~World() = default;

bool World::Place(const Anchor& a, int nx, int ny, float floorRadius, Vector3 local, Point& out) {
    const float along = Vector3DotProduct(local, a.up);
    if (along <= 0) return false;
    out.x = Vector3DotProduct(local, a.east) / along * a.radius + 0.5f * (float)nx;
    out.y = Vector3DotProduct(local, a.north) / along * a.radius + 0.5f * (float)ny;
    out.z = Vector3Length(local) - floorRadius;
    return true;
}

bool World::Place(const Own& r, Vector3 local, Point& out) {
    return Place(r.anchor, r.cfg.regionNx, r.cfg.regionNy, r.floorRadius, local, out);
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
    p->edits = body.edits;
    // (the range reaches a region's corners and the highest spring)
    if (gSprings && Owns(body)) gSprings(body, Vector3Scale(p->anchor.up, radius), 1.5f * kPlanetRegion, p->springs);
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
    r->gen = p->region.gen;
    r->source = p->region.source;
    r->edited = p->from != nullptr; // (#5854)
    if (p->edits) // a chunk of the player's edits over or under the region
        for (const auto& [key, chunk] : p->edits->chunks) {
            int cx, cy, cz;
            TerrainDeltas::Unpack(key, cx, cy, cz);
            const float side = (float)kDeltaChunk * kVoxelSize;
            Point q;
            if (Place(*r, Vector3Scale({ cx + 0.5f, cy + 0.5f, cz + 0.5f }, side), q) && q.x > -side && q.y > -side &&
                q.x < (float)c.regionNx + side && q.y < (float)c.regionNy + side)
                r->edited = true;
        }
    static uint64_t serial = 0;
    r->tag = ++serial;
    auto sim = std::make_unique<Sim>();
    sim->cfg = c;
    sim->only = Only();
    sim->site = std::make_unique<s0sites::Site>(c, p->region.source, jobs);
    r->had.assign((size_t)c.regionNx * c.regionNy, 0);
    for (const Vector3& at : p->springs) {
        Point q;
        if (Place(*r, at, q) && q.x >= 0 && q.y >= 0 && q.x < (float)c.regionNx && q.y < (float)c.regionNy)
            sim->springs.push_back({ (int)q.x, (int)q.y, kSpringUmPerTick, 0 });
    }
    r->natural = (int)sim->springs.size();
    if (const Stored* from = p->from.get()) { // the water before the first update()
        s0save::Io io(from->words.data(), from->words.size());
        const bool sameGen = from->gen == p->region.gen; // (#6244) the columns left out are generated again
        if (sameGen && c.regionNx == from->regionNx && c.regionNy == from->regionNy) sim->site->saveIo(io);
        else io.fail();
        if (io.ok() && io.remaining() == 0 && sim->site->savedTotalUm() == from->um) {
            sim->wetTiles.insert(from->wet.begin(), from->wet.end());
            r->had = sim->site->storedColumns(); // before the first update()
        } else {
            // (#6244) the next save has this region's new water in its place: the file as it is now stays beside it
            const std::string aside = s0save::KeepAside(s0save::PathFor(WorldSavePath()));
            LOG_ERROR("World", "S0 water: %s: the saved water of a region (%lld um) is NOT loaded, it fills as new; %s %s\n",
                      sameGen ? "it does not fit" : "the terrain or water generator changed since this save", (long long)from->um,
                      aside.empty() ? "no copy could be made, the next save drops it" : "the file with it is kept as", aside.c_str());
            sim->site = std::make_unique<s0sites::Site>(c, p->region.source, jobs);
        }
        const auto it = std::find_if(kept.regions.begin(), kept.regions.end(), [&](const Stored& s) {
            return s.body == from->body && s.seed == from->seed && Vector3Equals(s.anchor.up, from->anchor.up);
        });
        if (it != kept.regions.end()) kept.regions.erase(it);
        if (!cur) cur = r.get(); // it stays the player's up to its edge, as before the save; one taken meanwhile keeps them
    }
    r->copy.source = p->region.source;
    r->copy.layers = c.layers;
    r->copy.generated = sim->site->generatedColumns(); // one cache: takeFar finds what the far calls waited for
    if (sim->only) { // (#5991) a loaded store, whole
        s0sites::FarTiles tiles;
        sim->site->farDelta(tiles);
        r->copy.put(tiles);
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
    s0parts::Ground ground; // (#6092)
    ground.nx = r.cfg.regionNx;
    ground.ny = r.cfg.regionNy;
    ground.point = [&r](Vector3 l, int64_t& x, int64_t& y, int64_t& z) {
        Point p;
        if (!Place(r, l, p) || !(p.z >= 0 && p.z < (float)r.cfg.layers)) return false;
        x = std::llround((double)p.x * 1e6);
        y = std::llround((double)p.y * 1e6);
        z = std::llround((double)p.z * 1e6);
        return true;
    };
    r.parts.Read(body.plots.get(), [&r](Vector3 l, int& i, int& j, int64_t& zUm) {
        Point p;
        if (!Place(r, l, p) || !(p.x >= 0 && p.y >= 0 && p.x < (float)r.cfg.regionNx && p.y < (float)r.cfg.regionNy &&
                                 p.z >= 0 && p.z < (float)r.cfg.layers)) return false;
        i = (int)p.x;
        j = (int)p.y;
        zUm = std::llround((double)p.z * 1e6);
        return true;
    }, kPartCells, &ground);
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
        for (auto& [key, c] : r.queued) {
            if (c.kind == Command::Early || c.kind == Command::Take || c.kind == Command::Scoop) r.sent.push_back(c);
            cmds.push_back({ at, std::move(c) });
        }
        r.edits.clear();
        r.queued.clear();
        while (!r.batches.empty() && r.batches.front().first < at + (uint64_t)ticks) { // the batch's own tick, inside this step
            PROFILE_SCOPE("s0: edit take");
            const uint64_t due = r.batches.front().first;
            Command c;
            c.what = swe::RockOf::Ground;
            c.cols = r.batches.front().second->Take();
            r.batches.pop_front();
            sent = { sent.sends + 1, (int)c.cols.size() };
            printf("s0: a terrain edit, %d columns in one send\n", sent.columns);
            cmds.push_back({ due, std::move(c) });
        }
    }
    r.edited |= !cmds.empty(); // (#5854) before the snapshot that has them
    r.run->submit(ticks, std::move(cmds));
    r.inflight = true;
}

void World::Collect(Own& r, bool wait) {
    if (!r.inflight) return;
    if (!r.run->poll()) {
        if (!wait) return;
        ++nWaited;
        r.run->wait();
    }
    r.inflight = false;
    r.pub = r.run->latest();
    r.copy.put(r.pub->far);
    r.sent.clear();
    if (r.pub->stalled) ++nBehind;
    Results(r, r.pub->results);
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

bool World::HoldForSave() {
    held = true;
    bool inflight = false;
    for (auto& r : all) {
        Collect(*r, false);
        inflight |= r->inflight;
    }
    return inflight;
}

void World::Wait() {
    for (auto& r : all) {
        Settle(*r);
        r->copy.generated->wait();
    }
    for (const Stored& s : kept.regions) {
        while (s.load && !s.load->done.load() && s.load.use_count() > 1) std::this_thread::yield();
        if (s.read) s.read->generatedColumns()->wait();
    }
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
        r->asks.clear();  // (#5991) a far one too: nothing was removed for it, its caller got nothing
        r->sent.clear();
        r->edited |= !r->edits.empty() || !r->batches.empty() || !r->queued.empty();
        // applied at once: a save must not move the sim clock
        r->run->withIdleSim([&](Sim& sim) {
            for (const Command& c : r->edits) sim.apply(c);
            for (const auto& [due, batch] : r->batches) { // (#6066) a save does not wait for the batch's tick
                Command c;
                c.what = swe::RockOf::Ground;
                c.cols = batch->Take();
                sim.apply(c);
            }
            r->batches.clear();
            for (const auto& [key, c] : r->queued)
                if (c.kind != Command::Take && c.kind != Command::Scoop) sim.apply(c);
            r->edits.clear();
            r->queued.clear();
            Results(*r, sim.results);
            sim.results.clear();
            // a refused or cancelled tip the bucket has not heard of yet: the save has the empty bucket, so the water is
            // written like a refused pour, and the bucket hears that it went in
            for (auto& [who, t] : r->tips) {
                if (t.um >= t.sent) continue;
                Own::Back& b = r->returned[{ who, t.x, t.y }];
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
            // (#6224) the save has no place for what is left: under S0 only it goes into the early book, over its column
            if (const Planetoid* p = r->returned.empty() ? nullptr : Planetoid::find(r->body); p && Owns(*p)) {
                for (const auto& [key, b] : r->returned) {
                    float z = 0;
                    if (const Shot* s = r->shot(); s && s->has) {
                        const int i = b.x - s->ox, j = b.y - s->oy;
                        if (i >= 0 && j >= 0 && i < r->cfg.window && j < r->cfg.window) z = s->water.at(i, j).bedM + 0.5f;
                    }
                    const Anchor& a = r->anchor;
                    const Vector3 d = Vector3Add(Vector3Scale(a.up, a.radius),
                                                 Vector3Add(Vector3Scale(a.east, (float)b.x + 0.5f - 0.5f * (float)r->cfg.regionNx),
                                                            Vector3Scale(a.north, (float)b.y + 0.5f - 0.5f * (float)r->cfg.regionNy)));
                    book.add(p->netId, Vector3Scale(Vector3Normalize(d), r->floorRadius + z), b.um);
                }
                r->returned.clear();
            }
            fn(*r, sim);
            if (sim.only) {
                s0sites::FarTiles tiles;
                sim.site->farDelta(tiles);
                r->copy.put(tiles);
            }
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
        s.gen = r.gen;
        s0save::Io io(s.words);
        s.um = sim.site->saveWords(io, s.moving);
        s.wet.assign(sim.wetTiles.begin(), sim.wetTiles.end());
        out.regions.push_back(std::move(s));
    });
    out.toppedUpUm = toppedUp;
    for (const Refused& f : refused) // (a body gone since takes its water with it)
        if (const Planetoid* p = Planetoid::find(f.body)) out.refused.push_back({ p->netId, f.at, f.um });
    for (const EarlyBook::Entry& e : book.list) out.refused.push_back({ e.body | kEarlyBit, e.at, e.um }); // (#5854)
}

void World::Restore(Saved in) {
    if (!all.empty() || pend) return;
    in.finish();
    toppedUp = in.toppedUpUm;
    for (auto it = in.refused.begin(); it != in.refused.end();) {
        if (!(it->body & kEarlyBit)) { ++it; continue; }
        book.add(it->body & ~kEarlyBit, it->at, it->um);
        it = in.refused.erase(it);
    }
    kept = std::move(in);
}

void World::Results(Own& r, const std::vector<Result>& results) {
    for (const Result& res : results) {
        switch (res.kind) {
        case Command::Early:
            r.pouring -= res.sent;
            book.add(res.body, res.at, res.um, r.pub ? r.pub->generation : 0);
            break;
        case Command::Take:
        case Command::Scoop: {
            Own::Hand& h = r.hands[{ res.kind, res.who }];
            h.held += res.um;
            h.waiting = false;
            h.topped += res.topped;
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
                Own::Back& b = r.returned[{ res.who, (int)res.at.x, (int)res.at.y }];
                b.um += res.um;
                b.x = (int)res.at.x;
                b.y = (int)res.at.y;
            }
            break;
        case Command::Receive:
            r.pouring -= res.sent;
            if (res.um > 0) refused.push_back({ res.body, res.at, res.um });
            break;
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
    ServeFar(); // (#5991) before the next submit: no window move or tick between the answer and the removal
    for (auto it = kept.refused.begin(); it != kept.refused.end();) { // its body has a runtime id again
        if (it->body != body.netId) { ++it; continue; }
        refused.push_back({ body.id, it->at, it->um });
        it = kept.refused.erase(it);
    }
    const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
    if (!pf) { Leave(); return 0; }
    ScanEdited(body, pf);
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
        r.edited |= !cols.empty();
        if (!cols.empty()) r.run->withIdleSim([&](Sim& sim) { sim.site->setColumns(swe::RockOf::Parts, cols); });
        if (!r.parts.Idle()) return 0;
        r.primed = true;
    }

    const Shot* s = r.shot();
    const bool has = s && s->has, building = s && s->building;
    r.owedS += simS * speed;
    const int maxTicks = kMaxTicksPerFrame * speed;
    const int due = (int)std::min((r.owedS + 1e-9) / kTickS, 1e6);
    if (r.inflight || held) { // the worker is behind, or a save waits: nothing is queued, the water's time slows
        if (due > 0 && has) ++nBehind;
        r.owedS = std::min(r.owedS, maxTicks * kTickS);
        return 0;
    }
    // no tick before the first window; without a pool the build is inside the tick
    const int n = has || !jobs ? std::min(due, maxTicks) : 0;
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
        if (n > 0) SendEarly(r, body);
        Submit(r, n);
        if (!jobs) Collect(r, true);
    }
    return n;
}

World::Own* World::At(const Planetoid& body, Vector3 local, Point& out, bool pour) const {
    if (gNetRole != NetRole::Offline || !cur || cur->body != body.id) return nullptr;
    Own& r = *cur;
    const Shot* s = r.shot();
    if (!s || !s->has || !(s->s0 || pour) || !r.near || !Covers(r.cfg, s->ox, s->oy, r.px, r.py)) return nullptr;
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
    const size_t q = (size_t)j * r->cfg.window + i;
    const float counted = (float)s.counted[q] * 1e-6f, bed = c.bedM - (float)s.under[q] * 1e-6f; // counted water fills from the true bed
    out = s0spot::Sample{};
    out.surfM = c.depthM > 0 ? c.surfM : counted > 0 ? bed + counted : NAN;
    if (const s0snap::CutColumn* cut = s.water.cutAt(i, j); cut && !cut->wet(p.x - std::floor(p.x), p.y - std::floor(p.y), c.surfM))
        out.surfM = NAN; // (#6092) the dry side of a wall that crosses the column
    out.bedM = bed;
    if (p.z < out.bedM - kBedSlackM) return false; // S0 has no layers below its bed yet
    out.heightM = p.z;
    out.underwater = p.z < out.surfM && p.z >= out.bedM; // false for a dry column (NaN)
    if (out.underwater && p.z >= c.bedM)
        out.velocity = Vector3Add(Vector3Scale(r->anchor.east, c.velX), Vector3Scale(r->anchor.north, c.velY));
    return true;
}

Water World::Around(const Planetoid& body, Vector3 local, float radiusM) const {
    Cover held;
    Point p;
    if (!Covering(body, held) || !Place(*cur, local, p)) return {};
    const Shot* s = cur->shot();
    const float c = s->water.cellM;
    return WaterIn(s->water, &s->loaded, (p.x - (float)s->ox) * c, (p.y - (float)s->oy) * c, p.z, radiusM);
}

bool World::River(const Planetoid& body, Vector3 local, Vector3 dir, float backM, s0snap::Section& out) const {
    out = s0snap::Section{};
    s0spot::Sample s;
    if (!Query(body, local, s)) return false;
    Point p;
    const Own* r = At(body, local, p);
    const Shot& shot = *r->shot();
    out = s0snap::SectionAt(shot.water, p.x - (float)shot.ox, p.y - (float)shot.oy, Vector3DotProduct(dir, r->anchor.east),
                            Vector3DotProduct(dir, r->anchor.north), backM);
    return true;
}

World::Gap World::GapAt(const Planetoid& body, Vector3 local) const {
    if (!cur || cur->body != body.id || !cur->shot() || !cur->shot()->has) return Gap::NoWindow;
    const Shot& s = *cur->shot();
    if (!Covers(cur->cfg, s.ox, s.oy, cur->px, cur->py)) return Gap::NoWindow; // (#5854) the player is past it
    Point p;
    if (!Place(*cur, local, p)) return Gap::Beyond;
    const int i = (int)std::floor(p.x) - s.ox, j = (int)std::floor(p.y) - s.oy, W = cur->cfg.window;
    if (i < 0 || j < 0 || i >= W || j >= W) return Gap::Beyond;
    if (!At(body, local, p)) return Gap::Other;
    const float bed = s.water.at(i, j).bedM - (float)s.under[(size_t)j * W + i] * 1e-6f;
    return p.z < bed - kBedSlackM ? Gap::UnderBed : Gap::Other;
}

bool PickPourColumn(float x, float y, float z, const std::function<bool(int, int, PourColumn&)>& column,
                    const std::function<bool(int, int, float)>& clear, int& outI, int& outJ) {
    struct Near { float d2; int j, i; };
    const int ci = (int)std::floor(x), cj = (int)std::floor(y);
    std::array<Near, 9> near;
    size_t n = 0;
    for (int j = cj - 1; j <= cj + 1; ++j)
        for (int i = ci - 1; i <= ci + 1; ++i) {
            const float dx = (float)i + 0.5f - x, dy = (float)j + 0.5f - y;
            near[n++] = { i == ci && j == cj ? -1.0f : dx * dx + dy * dy, j, i };
        }
    std::sort(near.begin(), near.end(), [](const Near& a, const Near& b) {
        return a.d2 != b.d2 ? a.d2 < b.d2 : a.j != b.j ? a.j < b.j : a.i < b.i;
    });
    for (const Near& c : near) {
        PourColumn col;
        if (!column(c.i, c.j, col) || z < col.bedM - kPourUnderM || z >= col.lidM + kPourOverM) continue;
        if (c.d2 >= 0 && !clear(c.i, c.j, std::min(std::max(z, col.bedM + 0.25f), col.lidM - 0.25f))) continue;
        outI = c.i;
        outJ = c.j;
        return true;
    }
    return false;
}

bool World::GroundAt(const Planetoid& body, Vector3 local) { return body.densityAt(local) >= ISO_LEVEL; }

bool World::PourAt(const Planetoid& body, const Own& r, Vector3 local, Point& p) const {
    const Shot& s = *r.shot();
    const int W = r.cfg.window;
    auto column = [&](int i, int j, PourColumn& out) {
        const int x = i - s.ox, y = j - s.oy;
        if (x < 0 || y < 0 || x >= W || y >= W || !s.loaded[(size_t)y * W + x]) return false;
        const s0snap::Column& c = s.water.at(x, y);
        out = { c.bedM - (float)s.under[(size_t)y * W + x] * 1e-6f, c.lidM };
        return true;
    };
    auto clear = [&](int i, int j, float z) { // the straight way from the point to over that column's middle
        const Anchor& a = r.anchor;
        const Vector3 d = Vector3Add(Vector3Scale(a.up, a.radius),
                                     Vector3Add(Vector3Scale(a.east, (float)i + 0.5f - 0.5f * (float)r.cfg.regionNx),
                                                Vector3Scale(a.north, (float)j + 0.5f - 0.5f * (float)r.cfg.regionNy)));
        const Vector3 to = Vector3Scale(Vector3Normalize(d), r.floorRadius + z);
        const int n = std::max(1, (int)std::ceil(Vector3Distance(local, to) / 0.2f));
        for (int k = 1; k <= n; ++k)
            if (solid(body, Vector3Lerp(local, to, (float)k / (float)n))) return false;
        return true;
    };
    int i = 0, j = 0;
    if (!PickPourColumn(p.x, p.y, p.z, column, clear, i, j)) return false;
    if (i != (int)std::floor(p.x) || j != (int)std::floor(p.y)) { p.x = (float)i + 0.5f; p.y = (float)j + 0.5f; }
    return true;
}

bool World::Books(const Planetoid& body, Vector3 local) const {
    if (!Owns(body)) return false;
    const Gap gap = GapAt(body, local);
    return gap == Gap::NoWindow || gap == Gap::Beyond;
}

// (#5991) A saved region's site for the far calls. Building it takes seconds, so a job does (without a job system: here).
// Far takes are single player only (FarOwner, Owns), so no peer's state hangs on when it is done.
void World::LoadFar(const Planetoid& body, Stored& s) {
    if (s.load && s.load.use_count() == 1 && !s.load->done.load()) s.load.reset(); // dropped unrun: again
    if (!s.load) {
        s.load = std::make_shared<FarLoad>();
        auto run = [out = s.load, job = make(body, s.anchor), words = s.words, gen = s.gen, um = s.um, nx = s.regionNx, ny = s.regionNy] {
            Region region;
            const bool ok = job && job(region, out->why);
            auto site = std::make_shared<s0sites::Site>(region.cfg, region.source);
            s0save::Io io(words.data(), words.size());
            if (ok && gen == region.gen && region.cfg.regionNx == nx && region.cfg.regionNy == ny) site->saveIo(io); // as Poll
            else io.fail();
            if (io.ok() && io.remaining() == 0 && site->savedTotalUm() == um) {
                out->site = std::move(site);
                out->floorRadius = region.floorRadius;
            }
            out->done.store(true);
        };
        if (jobs) {
            jobs->submit(1.0f, std::move(run), true);
            return; // the call that asks never gets it, however quick the worker is
        }
        run();
    }
    if (!s.load->done.load()) return;
    s.read = s.load->site;
    s.floorRadius = s.read ? s.load->floorRadius : -1.0f;
    if (!s.read) printf("s0: a saved region cannot be read, no far water there: %s\n", s.load->why.empty() ? "its water does not fit" : s.load->why.c_str());
    s.load.reset();
}

// (#5991) The water of the regions round `local`, as the far calls read it: a built region's copy, never its site (a step
// may be writing that one). A region not built since the load is read from its saved words, once, by LoadFar; the one
// being built for the player is left to Poll.
std::vector<World::FarView> World::FarViews(const Planetoid& body, Vector3 local, float reachM) {
    const float m = reachM + kFarBookM; // as far as BookedNear looks
    auto touches = [&](const Anchor& a, int nx, int ny) {
        Point p;
        return Place(a, nx, ny, 0, local, p) && p.x >= -m && p.y >= -m && p.x < (float)nx + m && p.y < (float)ny + m;
    };
    std::vector<FarView> views;
    for (auto& r : all) {
        if (r->body != body.id || !touches(r->anchor, r->cfg.regionNx, r->cfg.regionNy)) continue;
        views.insert(r.get() == cur ? views.begin() : views.end(), { r.get(), nullptr, r->anchor, r->floorRadius, r->cfg.regionNx, r->cfg.regionNy });
    }
    for (Stored& s : kept.regions) {
        if (s.body != body.netId || s.seed != body.seed || !touches(s.anchor, s.regionNx, s.regionNy)) continue;
        const bool making = pend && pend->from && pend->from->body == s.body && pend->from->seed == s.seed && Vector3Equals(pend->from->anchor.up, s.anchor.up);
        if (!s.read && s.floorRadius >= 0 && make && !making) LoadFar(body, s);
        views.push_back({ nullptr, s.read.get(), s.anchor, s.floorRadius, s.regionNx, s.regionNy });
    }
    return views;
}

bool World::FarReady(const FarView& v, int i, int j) const {
    return v.own ? v.own->copy.farReady(i, j, jobs) : v.site->farReady(i, j, jobs);
}

// A disc of this reach at `local` touches a saved region that cannot be read: no water known there, not the generated water
// (it may have been drained). One column more than the reach, for the disc's columns' rounding.
bool World::Unreadable(const std::vector<FarView>& views, Vector3 local, float reachM) {
    const float m = reachM + 1.0f;
    return std::any_of(views.begin(), views.end(), [&](const FarView& v) {
        Point p;
        return !v.own && !v.site && Place(v.anchor, v.nx, v.ny, 0, local, p) && p.x >= -m && p.y >= -m && p.x < (float)v.nx + m && p.y < (float)v.ny + m;
    });
}

// Of overlapping regions that store the column, the one with the least.
int World::FarColumn(const std::vector<FarView>& views, Vector3 local, int64_t& um, float& bedR, bool generatedToo) const {
    bool found = false, unknown = false;
    um = -1;
    for (const FarView& v : views) {
        Point p;
        int64_t has = 0, bed = 0;
        if ((!v.own && !v.site) || !Place(v.anchor, v.nx, v.ny, v.floorRadius, local, p) || !(p.x >= 0 && p.y >= 0 && p.x < (float)v.nx && p.y < (float)v.ny)) continue;
        const int i = (int)p.x, j = (int)p.y;
        const bool stored = v.own ? v.own->copy.holds(i, j) : v.site->holds(i, j);
        if (!stored) {
            if (!generatedToo || um >= 0) continue;
            if (!FarReady(v, i, j)) { unknown = true; continue; }
        }
        if (v.own) v.own->copy.columnWater(i, j, has, bed);
        else v.site->columnWater(i, j, has, bed);
        if (stored && found && has >= um) continue;
        um = has;
        bedR = v.floorRadius + (float)bed * 1e-6f;
        found |= stored;
    }
    return found ? 1 : unknown ? -1 : 0;
}

// The columns within reachM of `local` that hold water at its height (as GeneratedUm's reach), each in the region that
// answers for it (FarColumn's rule).
int World::FarDisc(const std::vector<FarView>& views, Vector3 local, float reachM, std::vector<FarCell>& out) const {
    out.clear();
    const float d = Vector3Length(local);
    Point p;
    const auto g = std::find_if(views.begin(), views.end(), [&](const FarView& v) { // its columns are the disc's
        return Place(v.anchor, v.nx, v.ny, v.floorRadius, local, p) && p.x >= 0 && p.y >= 0 && p.x < (float)v.nx && p.y < (float)v.ny;
    });
    if (g == views.end()) return -1;
    const int n = (int)reachM;
    bool pending = false; // every chunk the disc needs is asked for in one go
    for (int j = -n; j <= n; ++j)
        for (int i = -n; i <= n; ++i) {
            if ((float)(i * i + j * j) > reachM * reachM) continue;
            const float x = std::floor(p.x) + (float)i + 0.5f - 0.5f * (float)g->nx;
            const float y = std::floor(p.y) + (float)j + 0.5f - 0.5f * (float)g->ny;
            const Vector3 dir = Vector3Add(Vector3Scale(g->anchor.up, g->anchor.radius),
                                           Vector3Add(Vector3Scale(g->anchor.east, x), Vector3Scale(g->anchor.north, y)));
            const Vector3 at = Vector3Scale(Vector3Normalize(dir), d);
            FarCell best{ -1, 0, 0, 0, 0 };
            bool found = false, unknown = false;
            float bedR = 0;
            for (size_t k = 0; k < views.size(); ++k) {
                const FarView& v = views[k];
                Point q;
                int64_t has = 0, bed = 0;
                if ((!v.own && !v.site) || !Place(v.anchor, v.nx, v.ny, v.floorRadius, at, q) || !(q.x >= 0 && q.y >= 0 && q.x < (float)v.nx && q.y < (float)v.ny)) continue;
                const bool stored = v.own ? v.own->copy.holds((int)q.x, (int)q.y) : v.site->holds((int)q.x, (int)q.y);
                if (!stored) {
                    if (best.view >= 0) continue;
                    if (!FarReady(v, (int)q.x, (int)q.y)) { unknown = true; continue; }
                }
                if (v.own) v.own->copy.columnWater((int)q.x, (int)q.y, has, bed);
                else v.site->columnWater((int)q.x, (int)q.y, has, bed);
                if (stored && found && has >= best.um) continue;
                best = { (int)k, (int)q.x, (int)q.y, has, (int64_t)std::llround((double)v.floorRadius * 1e6) + bed + has };
                bedR = v.floorRadius + (float)bed * 1e-6f;
                found |= stored;
            }
            pending |= unknown && !found;
            if (best.um > 0 && bedR <= d + reachM && bedR + (float)best.um * 1e-6f >= d - reachM) out.push_back(best);
        }
    return pending ? -2 : (int)(g - views.begin());
}

// Booked at `local` and round it, and on its way between the book and a site: a payment not applied yet, and what the window
// has been asked to take there.
int64_t World::BookedNear(const Planetoid& body, Vector3 local, float reachM) const { return BookedNear(body.id, body.netId, local, reachM); }

int64_t World::BookedNear(uint64_t body, uint64_t netId, Vector3 local, float reachM) const {
    const float range = reachM + kFarBookM;
    int64_t um = book.near(netId, local, range);
    for (const auto& r : all) {
        Point p;
        if (r->body != body || !Place(*r, local, p)) continue;
        auto count = [&](const Command& c) {
            if (c.kind == Command::Early && LevelDistance(c.at, local) <= range) um += c.um;
            if ((c.kind == Command::Take || c.kind == Command::Scoop) && std::hypot(c.x - p.x, c.y - p.y) <= range) um -= c.um;
        };
        for (const auto& [key, c] : r->queued) count(c);
        for (const Command& c : r->sent) count(c);
    }
    return um;
}

// (#5991) The one far answer, for takes and reads: um a take of this reach at `local` can have.
int64_t World::FarThere(const Planetoid& body, const std::vector<FarView>& views, Vector3 local, float reachM) const {
    if (Unreadable(views, local, reachM)) return 0;
    std::vector<FarCell> cells;
    const int centre = FarDisc(views, local, reachM, cells);
    if (centre == -2) return 0; // (#5991) on its way
    if (centre < 0) return generated(body, local, reachM) + BookedNear(body, local, reachM);
    int64_t there = 0;
    for (const FarCell& c : cells) there += c.um;
    return there + BookedNear(body, local, reachM);
}

bool World::FarLevel(const Planetoid& body, Vector3 local, float& surfR, float& bedR) {
    if (!Books(body, local)) return false;
    const std::vector<FarView> views = FarViews(body, local, kFarReadReachM);
    const float d = Vector3Length(local);
    if (Unreadable(views, local, kFarReadReachM)) {
        surfR = NAN;
        bedR = d;
        return true;
    }
    const int64_t booked = BookedNear(body, local, kFarReadReachM);
    int64_t um = 0;
    float bed = 0;
    const int column = FarColumn(views, local, um, bed, booked < 0); // the generated one only tells a debt what to lower
    if (column < 0) { // not known
        surfR = NAN;
        bedR = d;
        return true;
    }
    const bool visited = column == 1;
    if (visited && d < bed - kBedSlackM) return false; // under the bed: cave water, not S0's
    int64_t there = 1;
    if (booked < 0) // at the column's surface, so the same at every height
        there = FarThere(body, views, um > 0 ? Vector3Scale(Vector3Normalize(local), bed + (float)um * 1e-6f) : local, kFarReadReachM);
    if (!visited && !(booked < 0 && (um > 0 || there <= 0))) return false;
    bedR = um >= 0 ? bed : d;
    // lowered by the booked share of what a take there would see without the book
    if (booked < 0 && um > 0) um = there > 0 ? (int64_t)((double)um * (double)there / (double)(there - booked)) : 0;
    surfR = there > 0 && um > 0 ? bed + (float)um * 1e-6f : NAN;
    return true;
}

int64_t World::BookTake(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm, bool bucket) {
    const int64_t there = FarThere(body, FarViews(body, local, reachM), local, reachM);
    const int64_t got = std::clamp<int64_t>(there, 0, std::max<int64_t>(0, wantUm));
    if (bucket && got < BucketLeastUm(wantUm)) return 0;
    book.add(body.netId, local, -got);
    if (!bucket) return got;
    lastTopped = wantUm - got;
    toppedUp += lastTopped;
    return wantUm;
}

World::Own* World::FarOwner(const Planetoid& body, Vector3 local, Point& out) const {
    auto holds = [&](const Own& r) {
        return r.body == body.id && Place(r, local, out) && out.x >= 0 && out.y >= 0 && out.x < (float)r.cfg.regionNx && out.y < (float)r.cfg.regionNy;
    };
    if (gNetRole != NetRole::Offline) return nullptr;
    if (cur && holds(*cur)) return cur;
    for (const auto& r : all)
        if (holds(*r)) return r.get();
    return nullptr;
}

// Take's and Scoop's protocol, with ServeFar in the step's place. A window command still queued for `who` is given up.
int64_t World::FarAsk(Own& r, const Point& p, Vector3 local, float reachM, int64_t wantUm, uint64_t who, bool scoop) {
    const std::pair<int, uint64_t> key{ scoop ? Command::Scoop : Command::Take, who };
    Own::Hand& h = r.hands[key];
    const int64_t got = scoop ? 0 : std::clamp<int64_t>(wantUm, 0, h.held);
    h.held -= got;
    h.x = p.x; h.y = p.y; h.z = p.z;
    h.used = r.shot() ? r.shot()->ran : 0;
    if (r.queued.erase(key)) h.waiting = false;
    const auto pending = r.asks.find(key);
    if (pending != r.asks.end()) pending->second = { local, reachM, wantUm - h.held }; // as of the last call
    else if (!h.waiting && wantUm > h.held) {
        r.asks[key] = { local, reachM, wantUm - h.held };
        h.waiting = true;
    }
    return scoop ? kPending : got;
}

// Draws um from the disc's columns, the highest surfaces first, down to one level: a far read of any of them then shows the
// disc's share gone. Returns what was drawn (less: a column of a region not built cannot be drawn from).
int64_t World::DrawFar(const std::vector<FarView>& views, const std::vector<FarCell>& cells, int64_t um) {
    int64_t lo = INT64_MAX, hi = INT64_MIN, have = 0;
    for (const FarCell& c : cells) {
        lo = std::min(lo, c.surfUm - c.um);
        hi = std::max(hi, c.surfUm);
        have += c.um;
    }
    um = std::min(um, have);
    if (um <= 0) return 0;
    auto over = [](const FarCell& c, int64_t level) { return std::clamp<int64_t>(c.surfUm - level, 0, c.um); };
    while (lo < hi) { // the lowest level with no more than um over it
        const int64_t mid = lo + (hi - lo) / 2;
        int64_t sum = 0;
        for (const FarCell& c : cells) sum += over(c, mid);
        if (sum > um) lo = mid + 1; else hi = mid;
    }
    int64_t rest = um;
    for (const FarCell& c : cells) rest -= over(c, lo);
    int64_t drawn = 0;
    std::map<Own*, std::vector<std::pair<int, int>>> touched;
    for (const FarCell& c : cells) {
        int64_t want = over(c, lo);
        if (rest > 0 && over(c, lo - 1) > want) { ++want; --rest; }
        Own* r = views[(size_t)c.view].own;
        if (want <= 0 || !r) continue;
        r->run->withIdleSim([&](Sim& sim) { drawn += sim.site->takeFar(c.i, c.j, want); });
        touched[r].push_back({ c.i, c.j });
    }
    for (auto& [r, columns] : touched) {
        r->edited = true; // (#5854)
        r->run->withIdleSim([&](Sim& sim) {
            s0sites::FarTiles tiles;
            sim.site->farTiles(columns, tiles);
            r->copy.put(tiles);
        });
    }
    return drawn;
}

// In the order of kind and `who`: the same whatever order the calls came in, and each sees what the ones before it left.
void World::ServeFar() {
    for (auto& r : all) {
        if (r->inflight) continue;
        for (auto it = r->asks.begin(); it != r->asks.end();) {
            const auto [kind, who] = it->first;
            const Own::Ask& a = it->second;
            // every built region the disc can read must be idle
            std::vector<FarView> views;
            bool busy = false;
            for (auto& o : all) {
                Point p;
                const float m = a.reach + kFarBookM;
                if (o->body != r->body || !Place(*o, a.at, p) || !(p.x >= -m && p.y >= -m && p.x < (float)o->cfg.regionNx + m && p.y < (float)o->cfg.regionNy + m)) continue;
                busy |= o->inflight;
            }
            if (busy) { ++it; continue; }
            const Planetoid* body = Planetoid::find(r->body);
            int64_t got = 0, topped = 0;
            if (body) {
                views = FarViews(*body, a.at, a.reach);
                const int64_t want = std::clamp<int64_t>(FarThere(*body, views, a.at, a.reach), 0, a.um);
                if (want > 0 && !(kind == Command::Scoop && want < BucketLeastUm(a.um))) {
                    std::vector<FarCell> cells;
                    FarDisc(views, a.at, a.reach, cells);
                    got = want;
                    // what the disc's sites cannot give (booked pours, a region not built) is booked
                    if (const int64_t rest = want - DrawFar(views, cells, want); rest > 0) book.add(r->netId, a.at, -rest);
                    if (kind == Command::Scoop) topped = a.um - want; // a full bucket (#6427)
                }
            }
            Own::Hand& h = r->hands[{ kind, who }];
            h.held += got;
            h.topped += topped;
            h.waiting = false;
            h.used = r->shot() ? r->shot()->ran : 0;
            it = r->asks.erase(it);
        }
    }
}

void World::SendEarly(Own& r, const Planetoid& body) {
    static uint64_t serial = 0; // a `who` of its own for every command
    const Shot* s = r.shot();
    if (!s || !s->has || !Covers(r.cfg, s->ox, s->oy, r.px, r.py)) return;
    for (auto it = book.list.begin(); it != book.list.end();) {
        Point p;
        if (it->body != body.netId || it->tried == s->generation || !Place(r, it->at, p) || !(p.x >= (float)s->ox && p.y >= (float)s->oy &&
                p.x < (float)(s->ox + r.cfg.window) && p.y < (float)(s->oy + r.cfg.window))) { ++it; continue; }
        // (#2089) an outlet's water under a roof or over one stays booked. Under 1 m over the floor: booked with no height
        if (it->um > 0 && p.z >= 1.0f && !PourAt(body, r, it->at, p)) { it->tried = s->generation; ++it; continue; }
        Command c;
        c.kind = Command::Early; c.who = ++serial; c.x = p.x; c.y = p.y; c.um = it->um; c.body = it->body; c.at = it->at;
        r.queued[{ Command::Early, c.who }] = c;
        r.pouring += it->um;
        it = book.list.erase(it);
    }
}

int64_t World::Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm, uint64_t who) {
    Point p;
    Own* r = At(body, local, p);
    if (!r) {
        if (!Books(body, local)) return s0spot::kNotS0;
        if (Own* far = FarOwner(body, local, p)) return FarAsk(*far, p, local, reachM, wantUm, who, false);
        return BookTake(body, local, reachM, wantUm, false);
    }
    Own::Hand& h = r->hands[{ Command::Take, who }];
    if (r->asks.erase({ Command::Take, who })) h.waiting = false; // (#5991) a far one not served: the window's in its place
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

int64_t World::DropTopUp() {
    const int64_t um = std::exchange(lastTopped, 0);
    toppedUp -= um;
    return um;
}

int64_t World::Scoop(const Planetoid& body, Vector3 local, float reachM, int64_t um, uint64_t who) {
    lastTopped = 0;
    for (auto& r : all) { // decided or on its way: wherever the player has gone since
        const auto it = r->hands.find({ Command::Scoop, who });
        if (it == r->hands.end()) continue;
        if (it->second.waiting) return kPending;
        // (#6427) only now is the top-up given out: a hand a save or the expiry empties returns what was removed
        lastTopped = it->second.topped;
        toppedUp += lastTopped;
        const int64_t got = it->second.held + lastTopped;
        r->hands.erase(it);
        return got;
    }
    Point p;
    Own* r = At(body, local, p);
    if (!r) {
        if (!Books(body, local)) return s0spot::kNotS0;
        if (Own* far = FarOwner(body, local, p)) return FarAsk(*far, p, local, reachM, um, who, true);
        return BookTake(body, local, reachM, um, true);
    }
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
    Own* r = At(body, local, p, Owns(body)); // (#6205) under S0 only a dry window takes a pour
    if (!r) {
        if (!Books(body, local)) return s0spot::kNotS0;
        book.add(body.netId, local, std::max<int64_t>(0, um));
        return std::max<int64_t>(0, um);
    }
    if (um <= 0 || !PourAt(body, *r, local, p)) return 0; // (#2089) refused: the pipes keep it
    r->queuePour(Command::Pour, who, p.x, p.y, um);
    int64_t back = 0;
    if (const auto it = r->returned.find({ who, (int)p.x, (int)p.y }); it != r->returned.end()) {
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
    Own* r = At(body, local, p, Owns(body)); // (#6205) under S0 only a dry window takes a pour
    if (!r) {
        if (!Books(body, local)) return s0spot::kNotS0;
        book.add(body.netId, local, um);
        return um;
    }
    if (!PourAt(body, *r, local, p)) return 0; // (#2089) refused: the bucket stays full
    Command c;
    c.kind = Command::Tip; c.who = who; c.x = p.x; c.y = p.y; c.um = um;
    r->queued[{ Command::Tip, who }] = c;
    r->tips[who] = { false, 0, um, (int)p.x, (int)p.y };
    return kPending;
}

int World::AddSource(const Planetoid& body, Vector3 local, float rateM3s, uint64_t who) {
    if (gNetRole != NetRole::Offline || !cur || cur->body != body.id || !cur->shot() || !cur->shot()->has) return -1;
    if (!(rateM3s > 0 && rateM3s <= 1e6f)) return -1;
    const int64_t um = std::llround((double)rateM3s * 1e6 * kTickS); // on a 1 m^2 column, as the springs
    Point p;
    if (um <= 0 || !Place(*cur, local, p) || !(p.x >= 0 && p.y >= 0)) return -1;
    const Shot& s = *cur->shot();
    const int i = (int)p.x - s.ox, j = (int)p.y - s.oy, W = cur->cfg.window;
    if (i < 0 || j < 0 || i >= W || j >= W || !s.loaded[(size_t)j * W + i]) return -1;
    auto it = std::find_if(added.begin(), added.end(), [&](const Added& a) { return a.who == who; });
    if (it != added.end() && it->region != cur) {
        RemoveSource(it->handle);
        it = added.end();
    }
    const int handle = it != added.end() ? it->handle : ++lastHandle;
    if (it == added.end()) added.push_back({ handle, who, cur });
    Command c;
    c.kind = Command::Source; c.who = (uint64_t)handle; c.x = p.x; c.y = p.y; c.um = um;
    cur->edits.push_back(std::move(c));
    return handle;
}

bool World::RemoveSource(int handle) {
    const auto it = std::find_if(added.begin(), added.end(), [&](const Added& a) { return a.handle == handle; });
    if (it == added.end()) return false;
    Command c;
    c.kind = Command::Source; c.who = (uint64_t)handle;
    it->region->edits.push_back(std::move(c));
    added.erase(it);
    return true;
}

int World::SourceCount() const {
    int n = (int)added.size();
    for (const auto& r : all) n += r->natural;
    return n;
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
    r.edited = true; // (#5854) at once: its water follows later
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
    for (const auto& r : all) {
        n += (int)r->dirty.size();
        for (const auto& [due, batch] : r->batches) n += (int)batch->blocks;
    }
    return n;
}

// (#6066) All marked blocks of each region go to jobs as one batch. Submit sends it, at the tick set here.
void World::ScanEdited(const Planetoid& body, const std::shared_ptr<const PlanetField>& field) {
    for (auto& r : all) {
        if (r->body != body.id || r->dirty.empty()) continue;
        PROFILE_SCOPE("s0: edited columns");
        std::vector<std::pair<int, int>> blocks(r->dirty.begin(), r->dirty.end());
        r->dirty.clear();
        const size_t count = blocks.size();
        // the jobs own all they read: the field and this moment's edits (both immutable) and copies of the rest
        auto batch = std::make_shared<EditBatch>(count,
            [field, edits = body.edits, blocks = std::move(blocks), frame = s0terrain::Frame{ r->anchor.up, r->anchor.east, r->anchor.north },
             nx = r->cfg.regionNx, ny = r->cfg.regionNy, floorM = r->floorRadius - field->radius, nz = r->cfg.layers](size_t n) {
                const auto [bx, by] = blocks[n];
                s0terrain::Rect rect;
                rect.frame = frame;
                rect.i0 = bx * kBlock - nx / 2;
                rect.j0 = by * kBlock - ny / 2;
                rect.nx = rect.ny = kBlock;
                rect.floorM = floorM;
                rect.nz = nz;
                s0terrain::Table t;
                std::string why;
                std::vector<swe::ColumnRock> cols;
                if (!s0terrain::SampleGround(*field, edits.get(), rect, t, &why, nullptr, 1)) return cols;
                for (int j = 0; j < kBlock; ++j)
                    for (int i = 0; i < kBlock; ++i) {
                        cols.push_back({ bx * kBlock + i, by * kBlock + j, s0terrain::ColumnSpans(t, i, j) });
                        cols.back().underSea = t.underSea[(size_t)j * kBlock + i] != 0; // (#5854)
                    }
                return cols;
            });
        r->batches.push_back({ r->run->nextTick() + kEditTicks, batch });
        if (!jobs) continue; // scanned in Submit
        const size_t n = std::min(count, (size_t)std::clamp((int)jobs->threadCount() / 2, 1, 4));
        for (size_t k = 0; k < n; ++k) jobs->submit(0.0f, [batch] { batch->Run(); }, true);
    }
}

int64_t World::heldUm() const {
    int64_t um = 0;
    for (const auto& r : all) {
        um += r->pouring;
        for (const auto& [key, h] : r->hands) um += h.held;
        for (const auto& [key, back] : r->returned) um += back.um;
    }
    for (const Refused& f : refused) um += f.um;
    for (const Saved::Back& b : kept.refused) um += b.um;
    return um + book.sum();
}

std::vector<Refused> World::TakeRefused() { return std::exchange(refused, {}); }

bool World::BookRefused(uint64_t body, Vector3 at, double um) {
    if (!Only()) return false;
    const Planetoid* p = Planetoid::find(body);
    if (p && !Owns(*p)) return false;
    // under 1 um: what Receive carries itself (carryUm), not to be counted twice
    if (um < 1.0) return true;
    const double exact = um + bookCarryUm;
    const int64_t n = (int64_t)exact;
    bookCarryUm = exact - (double)n;
    if (p) book.add(p->netId, at, n);
    else refused.push_back({ body, at, n }); // no body by that id now: held, asked again
    return true;
}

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
    v.under = &s.under;
    v.groundUm = &s.ground;
    v.edited = cur->edited;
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
    const Shot& s = *cur->shot();
    const int W = cur->cfg.window, ox = s.ox, oy = s.oy;
    auto beds = std::make_shared<std::vector<float>>((size_t)W * W); // the true beds, edits in (Query's)
    auto held = std::make_shared<std::vector<uint8_t>>((size_t)W * W); // (#6079) S0's copy is the truth there
    for (int j = 0; j < W; ++j)
        for (int i = 0; i < W; ++i) {
            const size_t q = (size_t)j * W + i;
            (*beds)[q] = s.water.at(i, j).bedM - (float)s.under[q] * 1e-6f;
            const int x = ox + i, y = oy + j;
            (*held)[q] = s.water.at(i, j).depthM > 0 || s.counted[q] > 0;
            if (x < 0 || y < 0 || x >= now.regionNx || y >= now.regionNy) continue;
            uint8_t& had = cur->had[(size_t)y * now.regionNx + x];
            (*held)[q] |= had;
            if (x >= now.x0 && y >= now.y0 && x < now.x1 && y < now.y1) had = 1; // covered from here on
        }
    // the source's chunks are read where the old sim has water, and kept for the next cell
    auto chunks = std::make_shared<std::map<std::pair<int, int>, std::vector<s0sites::Column>>>();
    return [now, was, chunks, beds, held, W, ox, oy, source = cur->source](Vector3 local) {
        const float along = Vector3DotProduct(local, now.anchor.up);
        if (along <= 0) return -1;
        const float z = Vector3Length(local) - now.floorRadius;
        const float x = Vector3DotProduct(local, now.anchor.east) / along * now.anchor.radius + 0.5f * (float)now.regionNx;
        const float y = Vector3DotProduct(local, now.anchor.north) / along * now.anchor.radius + 0.5f * (float)now.regionNy;
        if (!(z >= 0 && z < (float)now.layers && x >= (float)now.x0 && y >= (float)now.y0 && x < (float)now.x1 && y < (float)now.y1)) return -1;
        const int i = (int)x, j = (int)y;
        if (i >= was.x0 && i < was.x1 && j >= was.y0 && j < was.y1) return -1; // covered before: handed over then
        if (z < (*beds)[(size_t)(j - oy) * W + (i - ox)] - kBedSlackM) return -1; // cave water stays: Query asks the old sim
        std::vector<s0sites::Column>& c = (*chunks)[{ i / s0sites::kChunk, j / s0sites::kChunk }];
        if (c.empty()) {
            c.resize((size_t)s0sites::kChunk * s0sites::kChunk);
            source->chunk(i / s0sites::kChunk, j / s0sites::kChunk, c.data());
        }
        if (c[(size_t)(j % s0sites::kChunk) * s0sites::kChunk + i % s0sites::kChunk].depthUm > 0) return -1;
        const int key = j * now.regionNx + i;
        return (*held)[(size_t)(j - oy) * W + (i - ox)] ? key | kOldCopy : key;
    };
}

int64_t World::Receive(uint64_t tag, int key, double um, uint64_t body, Vector3 at) {
    if (key & kOldCopy) { // all of it dealt with: nothing goes back to the old sim
        oldCopy += um;
        return (int64_t)std::ceil(um);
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
bool gShown = false, gCallerDrawn = false, gCallerSet = false; // the game pass's, a caller's (Drawn)
std::atomic<std::thread::id> gWorldThread{}; // the one that made gWorld and steps it
bool gWorldSetting = false; // the world in play (SetWorldSetting)

// (#5739) The sidecar, s0save::gHost. A loaded file waits here for the World; without one (S0 off) the file stays.
std::unique_ptr<Saved> gLoaded;

s0save::Site* SaveCurrent() {
    static Saved out;
    if (!gWorld) return nullptr;
    out = Saved{};
    gWorld->Save(out);
    return out.regions.empty() && out.refused.empty() && !out.toppedUpUm && !gWorld->earlyBook().used ? nullptr : &out;
}
void SaveLoaded() {
    gWorldThread.store(std::this_thread::get_id());
    gLoaded = std::make_unique<Saved>();
    const std::string path = s0save::PathFor(WorldSavePath());
    uint64_t serial = 0;
    const s0save::Result res = s0save::Load(path, *gLoaded, &serial);
    if (res == s0save::Result::Ok) { s0save::CheckSerial(path, serial); return; } // (#6244) older water is kept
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

// The old sim's water into the window (s0world.h): asks for the newly covered columns, pours what came back.
void HandOver(const Planetoid& body) {
    const double unitM3 = (double)WaterField::CellVolume() / 255.0;
    // what a column had no room for (or a region gone since) goes back to the old sim, to the whole unit;
    // (#6224) under S0 only the old sim refuses water, so it is booked instead
    auto giveBack = [&](uint64_t id, Vector3 at, double um) {
        if (gWorld->BookRefused(id, at, um)) return;
        const long long back = std::llround(um / (unitM3 * (double)s0spot::kUmPerM3));
        if (back > 0)
            if (Planetoid* p = Planetoid::find(id)) Fluid::Pour(*p, at, (float)((back + 0.5) * unitM3));
    };
    for (const Refused& f : gWorld->TakeRefused()) giveBack(f.body, f.at, (double)f.um);
    for (const Fluid::Handed& h : Fluid::TakeHandedOver()) {
        const double um = h.units * unitM3 * (double)s0spot::kUmPerM3;
        giveBack(h.body, h.at, um - (double)gWorld->Receive(h.tag, h.column, um, h.body, h.at));
    }
    uint64_t tag = 0;
    if (auto column = gWorld->NewColumns(body, tag)) Fluid::HandOver(body.id, tag, std::move(column));
}
// The running World; made at the first use, with a loaded sidecar in it.
World& Running() {
    if (!gWorld) {
        gWorld = std::make_unique<World>(gMaker, &WorldJobs());
        gWorldThread.store(std::this_thread::get_id());
        if (gLoaded) gWorld->Restore(std::move(*gLoaded));
        gLoaded.reset();
    }
    return *gWorld;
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
            if (out.source) out.gen = s0source::Stamp(pf, reg);
            out.cfg = reg.config();
            out.cfg.seaUm = -(int64_t)std::llround((double)reg.floorM * 1e6); // (#6047) elevation 0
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
bool Enabled() { return Only() || EnvFlagOr("RAYLIBGAME_WATER_S0", gWorldSetting); }

bool Only() { return EnvFlag("RAYLIBGAME_WATER_S0_ONLY"); }
bool Owns(const Planetoid& body) {
    if (!Only() || gHosting || gNetRole != NetRole::Offline) return false;
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    return pf && !pf->moon && !pf->sandbox; // PlanetMaker's rule
}
namespace {
std::atomic<long long> gMissed[(int)Missing::Count];
long long gLogged[(int)Missing::Count];
// Only: how long the player has been on an owned planet with no window (sim seconds and wall clock)
double gNoWindowS = 0, gSinceLog = 0;
std::chrono::steady_clock::time_point gNoWindowFrom;
bool gWaiting = false, gReady = false;
void WatchOnly(const Planetoid& body, double simS) {
    if (!Owns(body) || !gWorld) return;
    if (!gReady) {
        if (!gWaiting) { gWaiting = true; gNoWindowS = 0; gNoWindowFrom = std::chrono::steady_clock::now(); }
        if (gWorld->view().now) {
            gReady = true;
            printf("s0-only: first window ready after %.2f s sim, %.2f s wall\n", gNoWindowS,
                   std::chrono::duration<double>(std::chrono::steady_clock::now() - gNoWindowFrom).count());
        } else gNoWindowS += simS;
    }
    if ((gSinceLog += simS) >= 10.0) { gSinceLog = 0; LogMissed(); }
}
} // namespace
void Miss(Missing what, long long n) { gMissed[(int)what] += n; }
long long Missed(Missing what) { return gMissed[(int)what].load(); }
void LogMissed() {
    static const char* const kNames[] = { "underwater", "cave", "current", "surface", "volume", "standing", "flow", "pressure",
                                          "take", "pour", "source", "saved-units" };
    static_assert(sizeof(kNames) / sizeof(*kNames) == (size_t)Missing::Count);
    std::string line;
    bool changed = false;
    for (int k = 0; k < (int)Missing::Count; ++k) {
        const long long n = gMissed[k].load();
        changed |= n != gLogged[k];
        gLogged[k] = n;
        line += std::string(" ") + kNames[k] + "=" + std::to_string(n);
    }
    if (changed) printf("s0-only: missing%s\n", line.c_str());
}

void Frame(const Planetoid* body, Vector3 local, double simS) {
    if (!body && gWorld) gWorld->Leave();
    if (!body || !gMaker || !Enabled() || gNetRole != NetRole::Offline) return;
    PROFILE_SCOPE("s0: main");
    Running().SetDetail(Drawn());
    gWorld->Step(*body, local, simS);
    if (Drawn()) HandOver(*body);
    Profiler_Counter("s0 behind", (double)gWorld->behind());
    WatchOnly(*body, simS);
}

void TerrainEdited(const Planetoid& body, const TerrainEdit* edits, size_t count) {
    if (!gWorld) return; // switch off or no source
    for (size_t e = 0; e < count; ++e)
        if (!edits[e].till) gWorld->TerrainEdited(body, edits[e].center, edits[e].radius);
}

void Reset() {
    if (Only()) {
        if (gWaiting && !gReady) printf("s0-only: no window after %.2f s sim\n", gNoWindowS);
        LogMissed();
        gWaiting = gReady = false;
    }
    gWorld.reset();
}

const World* Active() { return gWorld.get(); }

bool HoldForSave() { return gWorld && gWorld->HoldForSave(); }
void EndSaveHold() {
    if (gWorld) gWorld->EndSaveHold();
}

void SetDrawn(bool on) { gCallerDrawn = on; gCallerSet = true; }
void SetShown(bool on) { gShown = on; }
void ClearDrawn() { gShown = gCallerDrawn = gCallerSet = false; }
// RAYLIBGAME_FALLS_DRAW when set, then a caller's SetDrawn, then the default (the game pass's). S0 only draws by itself
// (#4176), as a default.
bool Drawn() {
    const char* env = std::getenv("RAYLIBGAME_FALLS_DRAW");
    if (env && env[0] && !Only()) return EnvFlag("RAYLIBGAME_FALLS_DRAW") && gShown;
    return gCallerSet ? gCallerDrawn : gShown;
}
bool CallerSet() { return gCallerSet; }

bool CoverNow(const Planetoid& body, Cover& out) { return Drawn() && gWorld && gWorld->Covering(body, out); }

World::Gap GapAt(const Planetoid& body, Vector3 local) { return gWorld ? gWorld->GapAt(body, local) : World::Gap::NoWindow; }
bool FarLevel(const Planetoid& body, Vector3 local, float& surfR, float& bedR) {
    if (std::this_thread::get_id() != gWorldThread.load()) return false; // before gWorld is read
    // (#5991) a read between a load and the first Frame makes the World, or the generated lake would answer it
    if (!gWorld && !(gLoaded && gMaker && Owns(body))) return false;
    return Running().FarLevel(body, local, surfR, bedR);
}
bool FarLevel(uint64_t bodyId, Vector3 local, float& surfR, float& bedR) {
    if (std::this_thread::get_id() != gWorldThread.load()) return false; // before the bodies are read
    const Planetoid* body = Planetoid::find(bodyId);
    return body && FarLevel(*body, local, surfR, bedR);
}
Water Around(const Planetoid& body, Vector3 local, float radiusM) { return gWorld ? gWorld->Around(body, local, radiusM) : Water{}; }
float WaterNear(const Planetoid& body, Vector3 local, float radiusM) { return Around(body, local, radiusM).m3; }
bool AnyWaterNear(const Planetoid& body, Vector3 local, float radiusM, float minM3) { return WaterNear(body, local, radiusM) > minM3; }
bool NoWindow(const Planetoid& body, Vector3 local) {
    const World::Gap gap = GapAt(body, local);
    return gap == World::Gap::NoWindow || gap == World::Gap::Beyond;
}

bool Query(const Planetoid& body, Vector3 local, s0spot::Sample& out) {
    return s0spot::Query(body, local, out) || (gWorld && gWorld->Query(body, local, out));
}

bool River(const Planetoid& body, Vector3 local, Vector3 dir, float backM, s0snap::Section& out) {
    return gWorld && gWorld->River(body, local, dir, backM, out);
}

// The World a take or pour asks: (#5854) under "S0 only" it answers before the first Frame has made it.
static World* ForWater(const Planetoid& body) { return gWorld ? gWorld.get() : gMaker && Owns(body) ? &Running() : nullptr; }

// (#6429) Water moved is a water edit: a held wheel reading round there goes.
static int64_t Moved(const Planetoid& body, Vector3 local, float radius, int64_t um) {
    if (um > 0) RotationSources_Edited(body.id, local, radius);
    return um;
}

int64_t Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm, uint64_t who) {
    const int64_t spot = s0spot::Take(body, local, reachM, wantUm);
    World* w = spot != s0spot::kNotS0 ? nullptr : ForWater(body);
    return Moved(body, local, reachM, w ? w->Take(body, local, reachM, wantUm, who) : spot);
}

int64_t Pour(const Planetoid& body, Vector3 local, int64_t um, uint64_t who) {
    const int64_t spot = s0spot::Pour(body, local, um);
    World* w = spot != s0spot::kNotS0 ? nullptr : ForWater(body);
    return Moved(body, local, 0, w ? w->Pour(body, local, um, who) : spot);
}

int64_t Scoop(const Planetoid& body, Vector3 local, float reachM, int64_t um, uint64_t who) {
    // Decided before taking: a short take could not go back where it came from (one column, maybe full or roofed).
    const int64_t could = s0spot::Takeable(body, local, reachM);
    if (could != s0spot::kNotS0) return Moved(body, local, reachM, could < um ? 0 : s0spot::Take(body, local, reachM, um));
    World* w = ForWater(body);
    return Moved(body, local, reachM, w ? w->Scoop(body, local, reachM, um, who) : s0spot::kNotS0);
}

int64_t DropTopUp() { return gWorld ? gWorld->DropTopUp() : 0; }

int64_t Tip(const Planetoid& body, Vector3 local, int64_t um, uint64_t who) {
    const int64_t added = s0spot::Pour(body, local, um);
    if (added == s0spot::kNotS0) {
        World* w = ForWater(body);
        return Moved(body, local, 0, w ? w->Tip(body, local, um, who) : s0spot::kNotS0);
    }
    if (added >= um) return Moved(body, local, 0, added);
    // taken back: all the depth, nearest first, so the column just poured into gives it back
    if (added > 0) s0spot::Take(body, local, 1000.0f, added);
    return 0;
}

void Wait() { if (gWorld) gWorld->Wait(); }

int AddSource(const Planetoid& body, Vector3 local, float rateM3s, uint64_t who) {
    RotationSources_Edited(body.id, local, 0);
    return gWorld ? gWorld->AddSource(body, local, rateM3s, who) : -1;
}
bool RemoveSource(int handle) { return gWorld && gWorld->RemoveSource(handle); }
int SourceCount() { return gWorld ? gWorld->SourceCount() : 0; }
void SetSpeed(int steps) { if (gWorld) gWorld->SetSpeed(steps); }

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
#include "s0profile.h"
#include "scene.h"

void WorldLoadDoneForTest(); // world.cpp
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

    // (#6244) the stamp: set by the maker, the same from a field built again, another for another seed or floor
    EXPECT_NE(got.gen, 0u);
    EXPECT_EQ(got.gen, s0source::Stamp(pf, fit));
    HomeBody again, other("s0w2", 43u);
    s0world::Region two;
    ASSERT_TRUE(make(again.p, at)(two, why)) << why;
    EXPECT_EQ(two.gen, got.gen);
    EXPECT_NE(s0source::Stamp(std::dynamic_pointer_cast<const PlanetField>(other.p.field), fit), got.gen) << "another seed";
    s0source::Region raised = fit;
    raised.floorM += 1.0f;
    EXPECT_NE(s0source::Stamp(pf, raised), got.gen) << "another floor";

    a.field = std::make_shared<PlanetField>(42u, kR, true);
    EXPECT_FALSE((bool)make(a, at)) << "a moon";
}

// (#6244) A save leaves out the columns the generator gives again, and the stamp samples one chunk only: this pins the
// generator at a lake, a sea and a dry place. Within 5 cm, not a hash: the ground is float maths, which the platforms' libm
// round differently. What a window derives from a column is pinned exactly by S0Sites.GroundDerivationGolden.
TEST(S0World, TheGeneratedGroundIsAsPinned) {
    HomeBody ta;
    const auto pf = std::dynamic_pointer_cast<const PlanetField>(ta.p.field);
    struct Pin { const char* name; Vector3 dir; int q; int64_t groundUm; int32_t depthUm; };
    const Vector3 lake{ 0.676818f, -0.571416f, 0.464114f }, sea{ -0.393580f, 0.919250f, 0.008614f }, dry{ -0.028553f, 0.999250f, 0.026157f };
    const Pin pins[] = {
        { "lake", lake, 0, 98106888, 44033737 }, { "lake", lake, 1128, 101372978, 40767647 }, { "lake", lake, 3209, 101411430, 40729195 },
        { "sea", sea, 0, -26900925, 26900925 },  { "sea", sea, 1128, -27624054, 27624054 },  { "sea", sea, 3209, -27338608, 27338608 },
        { "dry", dry, 0, 47000000, 0 },          { "dry", dry, 1128, 49446144, 0 },          { "dry", dry, 3209, 44000000, 0 },
    };
    const char* bump = "the generated ground changed: bump s0source::kGroundVersion, then pin the new values";
    std::vector<Column> col((size_t)s0sites::kChunk * s0sites::kChunk);
    Vector3 at{};
    double floorUm = 0;
    for (const Pin& p : pins) {
        if (!Vector3Equals(at, p.dir)) {
            at = p.dir;
            const s0source::Region r = s0source::FitRegion(*pf, p.dir, 128, 128);
            std::string why;
            const auto src = s0source::Make(pf, nullptr, r, &why);
            ASSERT_NE(src, nullptr) << why;
            src->chunk(1, 1, col.data());
            floorUm = (double)r.floorM * 1e6;
        }
        const Column& c = col[(size_t)p.q];
        EXPECT_NEAR(floorUm + (double)c.bedUm, (double)p.groundUm, 50000.0) << p.name << " " << p.q << ": " << bump;
        EXPECT_NEAR((double)c.depthUm, (double)p.depthUm, 50000.0) << p.name << " " << p.q << ": " << bump;
    }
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

// (#6427) One `who`, two places, one of them refusing: its water is not handed back to the pour at the other.
TEST(S0World, ARefusedPourComesBackAtItsOwnPlace) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    const int64_t had = w.site()->totalUm(), m3 = s0spot::kUmPerM3;
    const Vector3 full = Over(kMid, kMid, 4.5f), open = Over(kMid + 20, kMid, 5.6f);
    ASSERT_EQ(w.Pour(a, full, 3000 * m3, 1), 3000 * m3); // more than one column holds
    ASSERT_EQ(w.Pour(a, open, m3, 1), m3);
    Lockstep(w, a, Player(kMid));
    const int64_t refused = w.heldUm();
    ASSERT_GT(refused, 100 * m3);
    EXPECT_EQ(w.site()->totalUm() + refused, had + 3001 * m3);
    EXPECT_EQ(w.Pour(a, open, 100 * m3, 1), 100 * m3) << "the other place's water is not handed to this one";
    EXPECT_EQ(w.Pour(a, full, 100 * m3, 1), 0) << "handed back where it was refused";
    Lockstep(w, a, Player(kMid));
    EXPECT_EQ(w.site()->totalUm() + w.heldUm(), had + 3101 * m3);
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

// (#6427) The hand and the tests pour under one `who`: the second pour before a step took the first one's water with it.
TEST(S0World, TwoPoursOfOneWhoEachLandWhereTheyWerePoured) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    const int64_t m3 = s0spot::kUmPerM3;
    const Vector3 one = Over(kMid + 3, kMid, 5.6f), two = Over(kMid + 20, kMid, 5.6f);
    const int64_t before1 = w.site()->waterUm(kMid + 3, kMid), before2 = w.site()->waterUm(kMid + 20, kMid);
    ASSERT_GE(before1, 0);
    ASSERT_GE(before2, 0);
    const int64_t had = w.site()->totalUm();
    ASSERT_EQ(w.Pour(a, one, 2 * m3, 1), 2 * m3);
    ASSERT_EQ(w.Pour(a, two, m3, 1), m3);
    int64_t at1 = 0, at2 = 0;
    w.ForSave([&](uint64_t, s0sites::Site& site) { // the queued pours go in, with no tick after them
        EXPECT_EQ(site.totalUm(), had + 3 * m3);
        at1 = site.waterUm(kMid + 3, kMid);
        at2 = site.waterUm(kMid + 20, kMid);
    });
    EXPECT_EQ(at1 - before1, 2 * m3);
    EXPECT_EQ(at2 - before2, m3);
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
            out[q].cutUm = (int32_t)(t.naturalUm[(size_t)q] - t.bedUm[(size_t)q]);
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

// (#5854) The window's drawing eases from the generated water only where nothing real has changed the water.
TEST(S0Ease, ARegionWithRealChangesSaysSo) {
    HomeBody ta;
    Planetoid& a = ta.p;
    const Vector3 start = Player(kMid, 32.0f);
    auto window = [&](s0world::World& w) {
        while (!w.view().now) { Lockstep(w, a, start, 0.0); std::this_thread::yield(); }
        Lockstep(w, a, start);
    };
    JobSystem js(2);
    s0world::World w(PlanetMaker(), &js);
    window(w);
    EXPECT_FALSE(w.view().edited);
    s0world::Saved saved;
    w.Save(saved);
    EXPECT_FALSE(w.view().edited) << "a save changes nothing";
    s0world::World loaded(PlanetMaker(), &js);
    loaded.Restore(std::move(saved));
    window(loaded);
    EXPECT_TRUE(loaded.view().edited) << "from a save";
    ASSERT_GE(w.AddSource(a, Ground(a, kMid + 8, kMid), 0.1f, 1), 0);
    Lockstep(w, a, start);
    EXPECT_TRUE(w.view().edited) << "a pump's water";
    s0world::World live(PlanetMaker(), &js);
    window(live);
    Dig(a, Ground(a, kMid + 8, kMid), 3.0f);
    live.TerrainEdited(a, Ground(a, kMid + 8, kMid), 3.0f);
    EXPECT_TRUE(live.view().edited) << "a dig, before its water moves";
    s0world::World after(PlanetMaker(), &js);
    window(after);
    EXPECT_TRUE(after.view().edited) << "a dig from before the region";
}

// (#6066) A dig of many blocks is in the water whole, at the same tick whatever the pool.
TEST(S0World, ADigReachesTheWindowWholeAtAFixedTick) {
    static_assert(s0world::kEditTicks + 1 <= 10); // 0.25 s
    for (const unsigned threads : { 1u, 8u }) {
        SCOPED_TRACE(threads);
        HomeBody ta;
        Planetoid& a = ta.p;
        JobSystem js(threads);
        s0world::World w(PlanetMaker(), &js);
        const Vector3 start = Player(kMid, 32.0f);
        while (!w.view().now) { Lockstep(w, a, start, 0.0); std::this_thread::yield(); }
        Lockstep(w, a, start);
        auto beds = [&] {
            std::vector<float> out;
            for (int i = kMid + 2; i <= kMid + 14; ++i) out.push_back(Bed(w, i, kMid));
            return out;
        };
        const std::vector<float> was = beds();
        Dig(a, Ground(a, kMid + 8, kMid), 6.0f);
        w.TerrainEdited(a, Ground(a, kMid + 8, kMid), 6.0f);
        ASSERT_GT(w.waitingBlocks(), 4);
        double worstMs = 0; // of the main thread's Step, a frame apart as in the game: printed, not checked
        auto frame = [&] {
            std::this_thread::sleep_for(std::chrono::milliseconds(25));
            const auto t0 = std::chrono::steady_clock::now(); // wall-clock: timing metric
            const int n = w.Step(a, start, 0.025);
            worstMs = std::max(worstMs, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
            w.Wait();
            return n;
        };
        int ticks = 0; // from the edit to the first tick whose snapshot has a lower bed
        while (ticks < 40 && beds() == was) ticks += frame();
        printf("s0 dig: %d columns, %d ticks from the edit, worst Step %.2f ms\n", w.editSends().columns, ticks, worstMs);
        EXPECT_EQ(ticks, s0world::kEditTicks + 1);
        int lowered = 0;
        const std::vector<float> is = beds();
        for (size_t k = 0; k < is.size(); ++k) lowered += is[k] < was[k] - 0.5f;
        EXPECT_GT(lowered, 4); // more than one 4 x 4 block
        EXPECT_EQ(w.waitingBlocks(), 0);
        EXPECT_EQ(w.editSends().sends, 1);
        EXPECT_EQ(w.site()->massErrorUm(), 0);
        // a save before the batch's tick has it, and so has the world loaded from it
        const int64_t wasUm = w.site()->groundUm(kMid - 8, kMid);
        const float wasM = Bed(w, kMid - 8, kMid);
        Dig(a, Ground(a, kMid - 8, kMid), 3.0f);
        w.TerrainEdited(a, Ground(a, kMid - 8, kMid), 3.0f);
        Lockstep(w, a, start);
        ASSERT_GT(w.waitingBlocks(), 0);
        ASSERT_EQ(w.site()->groundUm(kMid - 8, kMid), wasUm);
        s0world::Saved saved;
        w.Save(saved);
        EXPECT_EQ(w.waitingBlocks(), 0);
        EXPECT_LT(w.site()->groundUm(kMid - 8, kMid), wasUm - 500000);
        s0world::World loaded(PlanetMaker(), &js);
        loaded.Restore(std::move(saved));
        while (!loaded.view().now) { Lockstep(loaded, a, start, 0.0); std::this_thread::yield(); }
        Lockstep(loaded, a, start);
        EXPECT_LT(Bed(loaded, kMid - 8, kMid), wasM - 0.5f);
        EXPECT_LT(Bed(loaded, kMid + 8, kMid), was[6] - 0.5f);
    }
}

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
    EXPECT_EQ(out.regions.size(), 1u);
    EXPECT_EQ(out.totalUm(), 0) << "an untouched lake: nothing to store (#6244)";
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

// (#6244) Which regions a save goes over: those that ran since the one before. The others write their cached words.
TEST(S0World, ASaveGoesOverOnlyTheRegionsThatRan) {
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    const Vector3 at[] = { Player(kMid), Over(kMid + 2000, kMid, 6.0f), Over(kMid - 2000, kMid, 6.0f) };
    auto run = [&](int region) {
        for (int f = 0; f < 3; ++f) Lockstep(w, a, at[region]);
    };
    std::vector<const s0sites::Site*> sites;
    for (int r = 0; r < 3; ++r) {
        run(r);
        sites.push_back(w.site());
    }
    ASSERT_EQ(w.regions(), 3);
    std::vector<int> had(3);
    auto save = [&] { // how often each region was gone over by this save
        s0world::Saved out;
        w.Save(out);
        std::vector<int> d(3);
        w.ForSave([&](uint64_t, s0sites::Site& site) {
            const size_t r = (size_t)(std::find(sites.begin(), sites.end(), &site) - sites.begin());
            ASSERT_LT(r, 3u);
            d[r] = site.savesBuilt() - had[r];
            had[r] += d[r];
        });
        return d;
    };
    EXPECT_EQ(save(), (std::vector<int>{ 1, 1, 1 }));
    EXPECT_EQ(save(), (std::vector<int>{ 0, 0, 0 })) << "nothing ran";
    run(2);
    EXPECT_EQ(save(), (std::vector<int>{ 0, 0, 1 })) << "the player stayed";
    run(0);
    run(1);
    EXPECT_EQ(save(), (std::vector<int>{ 1, 1, 0 })) << "the player went through two";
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

// (#6047) Saved and loaded in the middle of a flood that is going into the columns outside the window, through the sidecar
// file: every um is there, and the flood goes on exactly.
TEST(S0World, AFloodAtTheWindowsEdgeSurvivesASaveAndALoad) {
    HomeBody ta;
    Planetoid& a = ta.p;
    // ground at 5 m with 3 m of water piled over the columns up to the window's east edge
    const auto pile = [](int i, int j) {
        Column c;
        c.bedUm = 5000000;
        if (i >= kMid + 16 && i < kMid + 32 && j >= kMid - 8 && j < kMid + 8) c.depthUm = 3000000;
        return c;
    };
    s0world::World w(MakerOf(pile));
    Lockstep(w, a, Player(kMid));
    ASSERT_NE(w.site(), nullptr);
    ASSERT_EQ(w.site()->originX() + 64, kMid + 32) << "the edge this test floods over";
    const int edge = w.site()->originX() + 64; // the column just outside
    for (int t = 0; t < 100; ++t) Lockstep(w, a, Player(kMid));
    const s0sites::Site& site = *w.site();
    ASSERT_GT(site.waterUm(edge, kMid), 0);
    const int64_t all = site.totalUm() + site.ledger().evaporated;
    EXPECT_EQ(site.massErrorUm(), 0);

    s0world::World second(MakerOf(pile));
    Reload(w, second, "s0world-edge.s0");
    Lockstep(second, a, Player(kMid));
    ASSERT_NE(second.site(), nullptr);
    for (int t = 0; t < 100; ++t) Lockstep(second, a, Player(kMid));
    EXPECT_EQ(second.site()->massErrorUm(), 0);
    EXPECT_EQ(second.site()->totalUm() + second.site()->ledger().evaporated, all);
    for (int t = 0; t < 100; ++t) Lockstep(second, a, Player(kMid + 20)); // the window moves over the flooded columns
    EXPECT_GT(second.site()->originX() + 64, edge);
    EXPECT_EQ(second.site()->massErrorUm(), 0);
    EXPECT_EQ(second.site()->totalUm() + second.site()->ledger().evaporated, all);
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
    const Column natural = c;
    if (i >= kMid - 2 && i < kMid + 1 && j >= kMid - 10 && j < kMid) c.bedUm = 7000000; // over the water
    if (i >= kMid + 4 && i < kMid + 7 && j >= kMid + 4 && j < kMid + 7) c.bedUm = 1000000;
    if (c.bedUm != natural.bedUm) { // as s0source marks an edited column
        c.cutUm = (int32_t)(natural.bedUm - c.bedUm);
        c.naturalDepthUm = natural.depthUm;
    }
    return c;
}

} // namespace

// (#6244) Cut off between the two renames: the world file is the second save's, the sidecar the first's. It loads, over
// ground with a dam built or removed since, and every um of the older water is there.
TEST(S0World, OlderWaterLoadsOverGroundChangedBetweenTheSaves) {
    HomeBody ta;
    Planetoid& a = ta.p;
    const std::string world = (std::filesystem::temp_directory_path() / "s0world-cut.sav").string(), path = s0save::PathFor(world);
    static s0world::Saved held;
    const s0save::Host before = s0save::gHost;
    s0save::gHost = {};
    s0save::gHost.current = [] { return static_cast<s0save::Site*>(&held); };
    for (const bool built : { true, false }) {
        std::filesystem::remove(path);
        s0world::World w(MakerOf(built ? Lake : LakeWalledAndDug));
        w.Step(a, Player(kMid), 0.0);
        const int64_t had = w.site()->totalUm();
        held = s0world::Saved{};
        w.Save(held);
        {
            s0save::WorldSave first(world);
            first.Commit();
        }
        uint64_t newer = 0, serial = 0;
        {
            s0save::WorldSave second(world); // the world file renamed, the sidecar not
            second.Wait();
            newer = second.serial();
        }
        s0world::Saved in;
        ASSERT_EQ(s0save::Load(path, in, &serial), s0save::Result::Ok) << built;
        s0save::AfterWorldLoad(newer);
        EXPECT_EQ(s0save::CheckSerial(path, serial), s0save::Pair::Other) << built;
        s0world::World again(MakerOf(built ? LakeWalledAndDug : Lake));
        again.Restore(std::move(in));
        again.Step(a, Player(kMid), 0.0);
        ASSERT_NE(again.site(), nullptr) << built;
        EXPECT_EQ(again.site()->totalUm(), had) << built;
        EXPECT_EQ(again.site()->massErrorUm(), 0) << built;
        if (built) EXPECT_EQ(again.site()->waterUm(kMid - 1, kMid - 5), 0) << "none in the new dam";
    }
    std::filesystem::remove(path);
    s0save::gHost = before;
}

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

// (#6008) A river laid on the planet's ground, 6 m wide and 0.8 m deep as generated; a dig in it is only deeper.
struct RiverOver : s0sites::ColumnSource {
    std::shared_ptr<const s0sites::ColumnSource> ground;
    void chunk(int cx, int cy, Column* out) const override {
        ground->chunk(cx, cy, out);
        for (int q = 0; q < s0sites::kChunk * s0sites::kChunk; ++q) {
            Column& c = out[q];
            if (std::abs(2 * (cy * s0sites::kChunk + q / s0sites::kChunk - kMid) + 1) > 6) continue;
            c.depthUm = std::max(0, 800000 + c.cutUm);
            if (c.cutUm) c.naturalDepthUm = 800000;
            c.flow = s0sites::Flow::East;
            c.widthMm = 6000;
            c.carvedUm = 1000000;
            c.riverMm3s = 10000000000; // the ground falls over half a metre a metre here: n about 0.3
        }
    }
};

// (#6008) A river's bed is as rough after a dig in it as before, in the session and after a load. (The load made it from the dug
// ground, the session kept the old one.)
TEST(S0World, ADigInARiverLeavesItsRoughness) {
    HomeBody ta;
    Planetoid& a = ta.p;
    const s0world::Maker make = [](const Planetoid& body, const s0world::Anchor& at) -> s0world::Job {
        return [job = PlanetMaker()(body, at)](s0world::Region& r, std::string& why) {
            if (!job(r, why)) return false;
            auto river = std::make_shared<RiverOver>();
            river->ground = r.source;
            r.source = river;
            r.cfg.settleMaxTicks = 0;
            return true;
        };
    };
    auto rough = [](s0world::World& w) {
        w.Wait();
        const auto bed = w.site()->window()->g.config().river;
        return bed ? *bed : swe::RiverBed{};
    };
    const Vector3 start = Player(kMid, 32.0f);
    s0world::World w(make);
    w.Step(a, start, 0.0);
    Lockstep(w, a, start);
    ASSERT_NE(w.view().now, nullptr);
    const swe::RiverBed was = rough(w);
    ASSERT_GT(std::count_if(was.nE4.begin(), was.nE4.end(), [](uint16_t n) { return n > s0sites::kRoughE4 && n < s0sites::kMaxRoughE4; }), 50) << "neither limit hides a change";
    const float bed = Bed(w, kMid + 8, kMid);
    Dig(a, Ground(a, kMid + 8, kMid), 3.0f);
    w.TerrainEdited(a, Ground(a, kMid + 8, kMid), 3.0f);
    for (int n = 0; n < 200 && w.waitingBlocks() > 0; ++n) Lockstep(w, a, start);
    Lockstep(w, a, start);
    EXPECT_LT(Bed(w, kMid + 8, kMid), bed - 1.5f);
    const swe::RiverBed dug = rough(w);
    s0world::World again(make);
    Reload(w, again, "s0world-river-dig.s0");
    again.Step(a, start, 0.0);
    Lockstep(again, a, start);
    ASSERT_NE(again.view().now, nullptr);
    EXPECT_LT(Bed(again, kMid + 8, kMid), bed - 1.5f);
    const swe::RiverBed loaded = rough(again);
    for (const swe::RiverBed* r : { &dug, &loaded }) {
        SCOPED_TRACE(r == &dug ? "in the session" : "after a load");
        EXPECT_TRUE(r->nE4 == was.nE4);
        EXPECT_TRUE(r->overE4 == was.overE4);
        EXPECT_TRUE(r->levelUm == was.levelUm);
    }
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

// (#6092) The same at 30 degrees to the water's columns, by stack along the wall.
std::vector<std::vector<int>> AngledDam(Planetoid& body) {
    body.plots = std::make_unique<PlotSet>();
    const s0world::Anchor a = s0world::AnchorAt({ 0, 1, 0 }, kR);
    Plot* pl = body.plots->createAt(1, Over(kMid, kMid, 2.0f), Vector3Add(Vector3Scale(a.north, 0.8660254f), Vector3Scale(a.east, 0.5f)));
    const bool alongX = std::fabs(Vector3DotProduct(pl->east, a.north)) > std::fabs(Vector3DotProduct(pl->north, a.north));
    std::vector<std::vector<int>> stacks;
    for (int k = -24; k < 24; ++k) {
        stacks.emplace_back();
        for (int y = 0; y < 6; ++y) stacks.back().push_back(pl->place(Part{ PartType::Cube, alongX ? Int3{ k, y, 0 } : Int3{ 0, y, k }, 0, 0 }));
    }
    return stacks;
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

// (#6092) A closed wall at an angle holds; two stacks out of it, a 1 m gap, let the water through; exact.
TEST(S0World, AGapInAnAngledWallPassesWater) {
    HomeBody ta;
    Planetoid& a = ta.p;
    const std::vector<std::vector<int>> dam = AngledDam(a);
    for (const auto& stack : dam)
        for (int p : stack) ASSERT_GE(p, 0);
    s0world::World w(MakerOf(HalfBasin));
    for (int t = 0; t < 1200; ++t) Lockstep(w, a, Player(kMid));   // the corner of the lake on the wall's other side spreads out
    ASSERT_NE(w.site(), nullptr);
    const int64_t total = w.site()->totalUm() + w.site()->ledger().evaporated, held = EastOfDamUm(w);
    EXPECT_FALSE(w.view().now->cut.empty()) << "no column is cut";
    for (int t = 0; t < 400; ++t) Lockstep(w, a, Player(kMid));
    EXPECT_NEAR((double)EastOfDamUm(w), (double)held, 1e6) << "a closed wall leaks";
    Plot& pl = *a.plots->plots.front();
    for (int k : { 24, 25 })
        for (int p : dam[(size_t)k]) ASSERT_TRUE(pl.remove(p));
    for (int t = 0; t < 800; ++t) Lockstep(w, a, Player(kMid));
    EXPECT_GT(EastOfDamUm(w), held + 10000000);
    EXPECT_EQ(w.site()->totalUm() + w.site()->ledger().evaporated, total);  // (#6220) films behind the running water dry
    printf("[ s0 gap ] %lld um dried\n", (long long)w.site()->ledger().evaporated);
    EXPECT_LT(w.site()->ledger().evaporated, 100000);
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

// (#4176) "S0 only": on a planet the old sim refuses water and counts it; lava still goes to it; off, it takes water.
TEST(S0World, S0OnlyRefusesTheOldWaterAndCountsIt) {
    const auto env = [](const char* v) { // nullptr: unset
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_WATER_S0_ONLY", v ? v : "");
#else
        if (v) setenv("RAYLIBGAME_WATER_S0_ONLY", v, 1);
        else unsetenv("RAYLIBGAME_WATER_S0_ONLY");
#endif
    };
    const char* e = std::getenv("RAYLIBGAME_WATER_S0_ONLY");
    const std::string was = e ? e : "";
    HomeBody ta;
    Planetoid& a = ta.p;
    const Vector3 at = Over(kMid, kMid, 4.5f);
    env("1");
    EXPECT_TRUE(s0world::Enabled()) << "implies S0 on";
    ASSERT_TRUE(s0world::Owns(a));
    const long long pours = s0world::Missed(s0world::Missing::Pour), takes = s0world::Missed(s0world::Missing::Take);
    EXPECT_EQ(Fluid::Pour(a, at, 1.0f, 0), 0.0f);
    EXPECT_EQ(Fluid::Take(a, at, 1.0f, 1.5f, 0), 0.0f);
    EXPECT_EQ(Fluid::WaterAt(a, at, 1.0f), 0.0f);
    EXPECT_EQ(s0world::Missed(s0world::Missing::Pour), pours + 1);
    EXPECT_EQ(s0world::Missed(s0world::Missing::Take), takes + 1);
    EXPECT_GT(Fluid::Pour(a, at, 1.0f, 1), 0.0f) << "another fluid stays in the old sim";
    const NetRole role = gNetRole;
    gNetRole = NetRole::Host;
    EXPECT_FALSE(s0world::Owns(a)) << "multiplayer is old water";
    gNetRole = role;
    env(nullptr);
    EXPECT_FALSE(s0world::Owns(a));
    EXPECT_GT(Fluid::Pour(a, at, 1.0f, 0), 0.0f);
    env(was.empty() ? nullptr : was.c_str());
    Fluid::Reset();
}

// (#6224) "S0 only" on for one test
struct OnlyEnv {
    const std::string was = std::getenv("RAYLIBGAME_WATER_S0_ONLY") ? std::getenv("RAYLIBGAME_WATER_S0_ONLY") : "";
    static void set(const char* v) {
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_WATER_S0_ONLY", v);
#else
        if (*v) setenv("RAYLIBGAME_WATER_S0_ONLY", v, 1);
        else unsetenv("RAYLIBGAME_WATER_S0_ONLY");
#endif
    }
    OnlyEnv() { set("1"); }
    ~OnlyEnv() { set(was.c_str()); }
};

// (#6224) Through the game's Frame: what a column has no room for is booked, not given to the old sim that refuses it; the
// book is saved, and the window pays it into dry columns.
TEST(S0World, S0OnlyBooksARefusedReceive) {
    const OnlyEnv only;
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::SetMaker(MakerOf(Lake));
    s0world::SetDrawn(false);
    for (int k = 0; k < 2000 && !(s0world::Active() && s0world::Active()->view().now); ++k) {
        s0world::Frame(&a, Player(kMid), 0.0);
        s0world::Wait();
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    ASSERT_TRUE(s0world::Active() && s0world::Active()->view().now);
    s0world::World& w = *const_cast<s0world::World*>(s0world::Active());
    uint64_t tag = 0;
    ASSERT_TRUE((bool)w.NewColumns(a, tag));
    const int64_t m3 = s0spot::kUmPerM3, poured = 3000 * m3;
    const int key = kMid * kRegion + kMid + 20; // dry
    ASSERT_EQ(w.Receive(tag, key, (double)poured, a.id, Over(kMid + 20, kMid, 5.5f)), poured);
    w.Step(a, Player(kMid), 0.025);
    w.Wait();
    const int64_t refused = w.heldUm();
    ASSERT_GT(refused, 0) << "more than one column holds";

    const long long pours = s0world::Missed(s0world::Missing::Pour);
    s0world::SetDrawn(true); // Frame hands back
    s0world::Frame(&a, Player(kMid), 0.0);
    s0world::SetDrawn(false);
    s0world::Wait();
    EXPECT_EQ(s0world::Missed(s0world::Missing::Pour), pours);
    EXPECT_EQ(w.earlyBook().sum(), refused);
    EXPECT_EQ(w.heldUm(), refused);

    s0world::Saved saved;
    w.Save(saved);
    s0world::World again(MakerOf(Lake));
    again.Restore(std::move(saved));
    EXPECT_EQ(again.earlyBook().sum(), refused);

    for (int k = 0; k < 8; ++k) Lockstep(w, a, Player(kMid));
    EXPECT_EQ(w.heldUm(), 0);
    EXPECT_EQ(w.site()->ledger().edits, poured);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
    s0world::SetMaker({});
    Fluid::Reset();
}

// (#6224) A refused pour nobody pours after and no column takes at the save is in the book, so in the save.
TEST(S0World, S0OnlyARefusedPourSurvivesASave) {
    const OnlyEnv only;
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf(Lake));
    w.Step(a, Player(kMid), 0.0);
    const int64_t had = w.site()->totalUm(), poured = 20'000'000 * s0spot::kUmPerM3; // more than the window's int32 columns hold
    w.Pour(a, Over(kMid, kMid, 4.5f), poured, 5);
    s0world::World again(MakerOf(Lake));
    Reload(w, again, "s0world-refused.s0"); // (#6244) through the file
    EXPECT_GT(w.earlyBook().sum(), 0);
    EXPECT_EQ(w.earlyBook().sum(), w.heldUm());
    const int64_t total = w.site()->totalUm() + w.heldUm();
    EXPECT_EQ(total, had + poured - w.site()->ledger().evaporated);

    again.Step(a, Player(kMid), 0.0);
    ASSERT_NE(again.site(), nullptr);
    EXPECT_EQ(again.site()->totalUm() + again.heldUm(), total);
}

// (#6244) The file holds what differs from the generated water: with another generator stamp it is not loaded.
TEST(S0World, ARegionSavedWithAnotherGeneratorFillsAsNew) {
    HomeBody ta;
    Planetoid& a = ta.p;
    const auto stamped = [](uint64_t gen) -> s0world::Maker {
        return [gen](const Planetoid& body, const s0world::Anchor& at) -> s0world::Job {
            return [job = MakerOf(Lake)(body, at), gen](s0world::Region& r, std::string& why) {
                const bool ok = job(r, why);
                r.gen = gen;
                return ok;
            };
        };
    };
    namespace fs = std::filesystem;
    const std::string before = WorldSavePath(), world = (fs::temp_directory_path() / "s0world-gen.sav").string();
    const std::string path = s0save::PathFor(world), aside = path + ".refused-1";
    SetWorldSavePath(world.c_str());
    for (const std::string& f : { path, aside, path + ".refused-2" }) fs::remove(f);
    for (const uint64_t loadGen : { 1ull, 2ull }) {
        s0world::World w(stamped(1));
        w.Step(a, Player(kMid), 0.0);
        const int64_t had = w.site()->totalUm(), poured = 3 * s0spot::kUmPerM3;
        w.Pour(a, Over(kMid, kMid, 4.5f), poured, 5);
        s0world::World again(stamped(loadGen));
        s0world::Saved out, in;
        w.Save(out);
        ASSERT_TRUE(s0save::Save(path, out));
        ASSERT_EQ(s0save::Load(path, in), s0save::Result::Ok);
        again.Restore(std::move(in));
        again.Step(a, Player(kMid), 0.0);
        ASSERT_NE(again.site(), nullptr);
        EXPECT_EQ(again.site()->totalUm(), loadGen == 1 ? had + poured : had);
        EXPECT_EQ(again.site()->massErrorUm(), 0);
        EXPECT_EQ(fs::exists(aside), loadGen == 2) << "only a refused region keeps the file aside";
        if (loadGen == 1) continue;
        // the next save has the new water; the old one is still in the copy
        s0world::Saved next, kept;
        again.Save(next);
        ASSERT_TRUE(s0save::Save(path, next));
        ASSERT_EQ(s0save::Load(aside, kept), s0save::Result::Ok);
        EXPECT_EQ(kept.totalUm(), out.totalUm());
        ASSERT_EQ(kept.regions.size(), 1u);
        EXPECT_EQ(kept.regions[0].words, out.regions[0].words);
        EXPECT_EQ(s0save::KeepAside(path), path + ".refused-2") << "an earlier copy is not written over";
        ASSERT_EQ(s0save::Load(aside, kept), s0save::Result::Ok);
        EXPECT_EQ(kept.totalUm(), out.totalUm());
    }
    for (const std::string& f : { path, aside, path + ".refused-2" }) fs::remove(f);
    SetWorldSavePath(before.c_str());
}

// (#4176) "S0 only" springs: 0.06 m^3/s exactly into S0's ledger, full at the old head, paused outside the window, the same
// water on a second run; without the switch none.
TEST(S0World, ASpringRunsAtTheOldRateWhileTheWindowHoldsIt) {
    const auto env = [](const char* v) { // nullptr: unset
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_WATER_S0_ONLY", v ? v : "");
#else
        if (v) setenv("RAYLIBGAME_WATER_S0_ONLY", v, 1);
        else unsetenv("RAYLIBGAME_WATER_S0_ONLY");
#endif
    };
    const char* e = std::getenv("RAYLIBGAME_WATER_S0_ONLY");
    const std::string was = e ? e : "";
    const auto hook = s0world::gSprings;
    s0world::gSprings = [](const Planetoid&, Vector3, float, std::vector<Vector3>& out) {
        out = { Over(kMid + 6, kMid, 0.0f), Over(kMid - 6, kMid, 0.0f), Over(kMid + 150, kMid, 0.0f) }; // open, in a pit, far off
        return (int)out.size();
    };
    const auto ground = [](int i, int j) { // flat and dry but a 1 m^2 pit 6 m deep
        Column c;
        c.bedUm = i == kMid - 6 && j == kMid ? 1000000 : 7000000;
        return c;
    };
    constexpr int kTicks = 4800; // 2 minutes
    uint64_t hash[2] = {};
    env("1");
    for (int run = 0; run < 2; ++run) {
        HomeBody ta;
        s0world::World w(MakerOf(ground));
        while (!w.site() || !w.site()->window() || w.site()->window()->tickNo() < kTicks)
            Lockstep(w, ta.p, Player(kMid, 9.0f), 0.1);
        const s0sites::Site& s = *w.site();
        const int64_t ticks = (int64_t)s.window()->tickNo();
        ASSERT_EQ(ticks, kTicks);
        EXPECT_EQ(s.ledger().sourced, ticks * s0world::kSpringUmPerTick + s0world::kSpringStandUm);
        EXPECT_EQ(s.massErrorUm(), 0);
        // (the other spring's water runs in on top: the sourced total above says what this one gave)
        EXPECT_GE(s.waterUm(kMid - 6, kMid), s0world::kSpringStandUm) << "full";
        EXPECT_EQ(s.waterUm(kMid + 150, kMid), -1) << "outside the window";
        s0spot::Sample at;
        EXPECT_TRUE(w.Query(ta.p, Over(kMid - 6, kMid, 2.0f), at)) << "a window built dry answers once a spring runs";
        hash[run] = s.savedHash();
    }
    EXPECT_EQ(hash[0], hash[1]);
    env(nullptr);
    HomeBody ta;
    s0world::World w(MakerOf(ground));
    for (int k = 0; k < 40; ++k) Lockstep(w, ta.p, Player(kMid, 9.0f), 0.1);
    ASSERT_NE(w.site(), nullptr);
    EXPECT_EQ(w.site()->ledger().sourced, 0) << "switch off";
    env(was.empty() ? nullptr : was.c_str());
    s0world::gSprings = hook;
}

// (#6146) One spring on flat ground while the window walks off it and back, then through a save and a load: each tick its
// column is loaded books one tick's water, any other books none, and the time away or unloaded is never paid later.
TEST(S0World, ASpringAcrossAWindowMoveAndASaveAndLoadBooksOnlyTheTicksItRan) {
    const auto env = [](const char* v) { // nullptr: unset
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_WATER_S0_ONLY", v ? v : "");
#else
        if (v) setenv("RAYLIBGAME_WATER_S0_ONLY", v, 1);
        else unsetenv("RAYLIBGAME_WATER_S0_ONLY");
#endif
    };
    const char* e = std::getenv("RAYLIBGAME_WATER_S0_ONLY");
    const std::string was = e ? e : "";
    const auto hook = s0world::gSprings;
    env("1");
    s0world::gSprings = [](const Planetoid&, Vector3, float, std::vector<Vector3>& out) {
        out = { Over(kMid + 6, kMid, 0.0f) };
        return (int)out.size();
    };
    const auto ground = [](int, int) {
        Column c;
        c.bedUm = 7000000;
        return c;
    };
    HomeBody ta;
    int64_t booked = 0; // one tick's water for every tick run with the spring's column loaded
    int in = 0, out = 0;
    const auto run = [&](s0world::World& w, int x) {
        const int n = Lockstep(w, ta.p, Player(x, 9.0f));
        const bool loaded = w.site()->loaded(kMid + 6, kMid);
        (loaded ? in : out) += n;
        if (loaded) booked += n * s0world::kSpringUmPerTick;
        ASSERT_EQ(w.site()->ledger().sourced, booked) << "player at " << x << ", column loaded " << loaded;
        ASSERT_EQ(w.site()->massErrorUm(), 0) << "player at " << x;
    };
    s0world::World w(MakerOf(ground));
    w.Step(ta.p, Player(kMid, 9.0f), 0.0);
    ASSERT_NE(w.site(), nullptr);
    for (int t = 0; t < 200; ++t) ASSERT_NO_FATAL_FAILURE(run(w, kMid));
    for (int x = kMid; x <= kMid + 120; x += 4) ASSERT_NO_FATAL_FAILURE(run(w, x));
    for (int t = 0; t < 200; ++t) ASSERT_NO_FATAL_FAILURE(run(w, kMid + 120));
    ASSERT_GT(w.site()->moves(), 2);
    ASSERT_GE(out, 200) << "the window left the spring behind";
    for (int x = kMid + 120; x >= kMid; x -= 4) ASSERT_NO_FATAL_FAILURE(run(w, x));
    for (int t = 0; t < 200; ++t) ASSERT_NO_FATAL_FAILURE(run(w, kMid));

    s0world::World again(MakerOf(ground));
    Reload(w, again, "s0world-spring.s0");
    again.Step(ta.p, Player(kMid, 9.0f), 0.0);
    ASSERT_NE(again.site(), nullptr);
    EXPECT_EQ(again.site()->ledger().sourced, booked) << "the load books nothing";
    EXPECT_EQ(again.site()->massErrorUm(), 0);
    const int before = in;
    for (int t = 0; t < 200; ++t) ASSERT_NO_FATAL_FAILURE(run(again, kMid));
    EXPECT_GT(in, before) << "the spring is asked for again";
    env(was.empty() ? nullptr : was.c_str());
    s0world::gSprings = hook;
}

// (#5854) An added source: its rate exactly into the ledger each tick, none after it is removed, one a `who`, counted.
TEST(S0World, AnAddedSourceBooksItsRateUntilRemoved) {
    const auto ground = [](int, int) {
        Column c;
        c.bedUm = 7000000;
        return c;
    };
    HomeBody ta;
    s0world::World w(MakerOf(ground));
    EXPECT_EQ(w.AddSource(ta.p, Over(kMid, kMid, 0.0f), 1.0f, 1), -1) << "no window yet";
    EXPECT_EQ(w.SourceCount(), 0);
    for (int k = 0; k < 40; ++k) Lockstep(w, ta.p, Player(kMid, 9.0f), 0.1);
    ASSERT_NE(w.site(), nullptr);
    EXPECT_EQ(w.AddSource(ta.p, Over(kMid + 150, kMid, 0.0f), 1.0f, 1), -1) << "outside the window";
    EXPECT_EQ(w.AddSource(ta.p, Over(kMid + 6, kMid, 0.0f), 0.0f, 1), -1);
    const int a = w.AddSource(ta.p, Over(kMid + 6, kMid, 0.0f), 0.1f, 1);
    ASSERT_GE(a, 1);
    EXPECT_EQ(w.SourceCount(), 1);
    int64_t booked = 0;
    const auto run = [&](int64_t umPerTick) {
        for (int k = 0; k < 40; ++k) booked += Lockstep(w, ta.p, Player(kMid, 9.0f)) * umPerTick;
        EXPECT_EQ(w.site()->ledger().sourced, booked);
        EXPECT_EQ(w.site()->massErrorUm(), 0);
    };
    run(2500);
    EXPECT_GT(booked, 0);
    EXPECT_EQ(w.AddSource(ta.p, Over(kMid + 6, kMid, 0.0f), 0.04f, 1), a) << "replaced";
    EXPECT_EQ(w.SourceCount(), 1);
    run(1000);
    const int b = w.AddSource(ta.p, Over(kMid - 6, kMid, 0.0f), 0.02f, 2);
    EXPECT_NE(b, a);
    EXPECT_EQ(w.SourceCount(), 2);
    run(1500);
    EXPECT_TRUE(w.RemoveSource(a));
    EXPECT_FALSE(w.RemoveSource(a));
    EXPECT_EQ(w.SourceCount(), 1);
    run(500);
    EXPECT_TRUE(w.RemoveSource(b));
    EXPECT_EQ(w.SourceCount(), 0);
    run(0);
    w.SetSpeed(6);
    EXPECT_EQ(Lockstep(w, ta.p, Player(kMid, 9.0f)), 6) << "six times the ticks";
    w.SetSpeed(1);
    EXPECT_EQ(Lockstep(w, ta.p, Player(kMid, 9.0f)), 1);
}

TEST(S0World, DrawnUnderS0UnlessSwitchedOffAndAsBeforeWithout) {
    const auto env = [](const char* v) { // nullptr: unset
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_FALLS_DRAW", v ? v : "");
#else
        if (v) setenv("RAYLIBGAME_FALLS_DRAW", v, 1);
        else unsetenv("RAYLIBGAME_FALLS_DRAW");
#endif
    };
    const char* e = std::getenv("RAYLIBGAME_FALLS_DRAW");
    const std::string envWas = e ? e : "";
    env(nullptr);
    EXPECT_TRUE(s0world::DrawOn(true, false)) << "on by default under S0";
    EXPECT_FALSE(s0world::DrawOn(false, false)) << "S0 off: the old water";
    env("0");
    EXPECT_FALSE(s0world::DrawOn(true, false)) << "the off switch";
    EXPECT_FALSE(s0world::DrawOn(false, false));
    EXPECT_TRUE(s0world::DrawOn(true, true)) << "S0 only always draws";
    env("1");
    EXPECT_TRUE(s0world::DrawOn(true, false));
    EXPECT_TRUE(s0world::DrawOn(false, false)) << "the test spot, as before";
    env(envWas.empty() ? nullptr : envWas.c_str());
}

TEST(S0World, DrawnIsTheEnvThenACallersSetDrawnThenTheDefault) {
    const auto env = [](const char* v) { // nullptr: unset
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_FALLS_DRAW", v ? v : "");
#else
        if (v) setenv("RAYLIBGAME_FALLS_DRAW", v, 1);
        else unsetenv("RAYLIBGAME_FALLS_DRAW");
#endif
    };
    const char* e = std::getenv("RAYLIBGAME_FALLS_DRAW");
    const std::string envWas = e ? e : "";
    env(nullptr);
    s0world::ClearDrawn();
    // the default: the game's pass decides, and its own mark is not a caller's
    s0world::SetShown(true);
    EXPECT_TRUE(s0world::Drawn());
    s0world::SetShown(false);
    EXPECT_FALSE(s0world::Drawn());
    EXPECT_FALSE(s0world::CallerSet());
    // a caller's SetDrawn over the default, both ways; the default draw stands down
    for (const bool set : { false, true }) {
        s0world::SetDrawn(set);
        s0world::SetShown(!set);
        EXPECT_EQ(s0world::Drawn(), set);
        EXPECT_FALSE(s0world::DrawOn(true, false, s0world::CallerSet()));
    }
    // the env over both
    env("0");
    s0world::SetDrawn(true);
    s0world::SetShown(true);
    EXPECT_FALSE(s0world::Drawn());
    EXPECT_FALSE(s0world::DrawOn(true, false, s0world::CallerSet()));
    env("1");
    s0world::SetDrawn(false);
    EXPECT_TRUE(s0world::Drawn());
    EXPECT_TRUE(s0world::DrawOn(true, false, s0world::CallerSet()));
    s0world::ClearDrawn();
    env(envWas.empty() ? nullptr : envWas.c_str());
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

// (#5854) The default flip's configuration: the world's switch on, as kNewWorldS0 = true starts a new world, and neither
// RAYLIBGAME_WATER_S0 nor _S0_ONLY set. A dry spawn and the first bucket, through the game's own call (factorywater's
// bucket calls Tip): S0 takes it and has water there afterwards.
// DISABLED_: it needs Only() to follow the world's switch, which is the flip's change (#6139). Run it with
// --gtest_also_run_disabled_tests.
TEST(S0World, DISABLED_TheFlipsFirstPourOnADrySpawn) {
    // one variable, unset for this test and put back however it ends
    struct FlipPourUnsetEnv {
        const char* const name;
        const bool had;
        const std::string was;
        explicit FlipPourUnsetEnv(const char* n) : name(n), had(std::getenv(n) != nullptr), was(had ? std::getenv(n) : "") {
#ifdef _WIN32
            _putenv_s(name, ""); // empty removes it
#else
            unsetenv(name);
#endif
        }
        ~FlipPourUnsetEnv() {
            if (!had) return;
#ifdef _WIN32
            _putenv_s(name, was.c_str());
#else
            setenv(name, was.c_str(), 1);
#endif
        }
    };
    const FlipPourUnsetEnv envS0("RAYLIBGAME_WATER_S0"), envOnly("RAYLIBGAME_WATER_S0_ONLY");
    struct FlipPourRestore { // the module's state, restored before the variables are
        const bool setting = s0world::WorldSetting();
        ~FlipPourRestore() {
            s0world::Reset();
            s0world::SetMaker(nullptr);
            s0world::SetWorldSetting(setting);
        }
    } const restore;
    s0world::StartWorldSetting(false, true);
    ASSERT_TRUE(s0world::Enabled());
    ASSERT_TRUE(s0world::Only()) << "the flip has not turned S0-only on";

    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::SetMaker(MakerOf([](int, int) { Column c; c.bedUm = 5000000; return c; }));
    for (int k = 0; k < 2000 && !(s0world::Active() && s0world::Active()->view().now); ++k) {
        s0world::Frame(&a, Player(kMid), 0.0);
        s0world::Wait();
    }
    ASSERT_TRUE(s0world::Active() && s0world::Active()->view().now) << "no window";

    const Vector3 at = Over(kMid, kMid, 5.5f);
    int64_t got = s0world::Tip(a, at, 1000000, 1);
    ASSERT_NE(got, s0spot::kNotS0) << "S0 did not take the first pour: the old water decides";
    for (int k = 0; k < 2000 && got == s0world::kPending; ++k) {
        s0world::Frame(&a, Player(kMid), 0.025);
        s0world::Wait();
        got = s0world::Tip(a, at, 1000000, 1);
    }
    ASSERT_EQ(got, 1000000);
    s0world::Frame(&a, Player(kMid), 0.025); // publish what was poured
    s0world::Wait();
    s0spot::Sample w;
    ASSERT_TRUE(s0world::Query(a, at, w)) << "the window does not answer where it was poured";
    EXPECT_GT(w.surfM, w.bedM) << "no water there (surfM is NaN when dry)";
    printf("flip first pour: took %lld um, surf %.3f m, bed %.3f m\n", (long long)got, w.surfM, w.bedM);
}

// (#6244) A save asked for while a step is in flight. The pool's workers are all held, so the step stays queued.
namespace {
struct HeldPool {
    std::atomic<bool> go{ false };
    std::atomic<unsigned> in{ 0 }, out{ 0 };
    const unsigned n = WorldJobs().threadCount();
    HeldPool() {
        for (unsigned i = 0; i < n; ++i)
            WorldJobs().submit(0.0f, [this] {
                ++in;
                while (!go.load()) std::this_thread::sleep_for(std::chrono::milliseconds(1));
                ++out;
            });
        while (in.load() < n) std::this_thread::yield();
    }
    void Release() {
        go.store(true);
        while (out.load() < n) std::this_thread::yield();
    }
    ~HeldPool() { Release(); }
};
int gDone = 0;
bool gDoneOk = false;
void Done(bool ok) { ++gDone; gDoneOk = ok; }

// The game's own path: s0world::Frame's World, SaveWorld and LoadWorldSave on a world of no bodies. Restores what it sets.
struct AskedSave {
    const std::filesystem::path dir = std::filesystem::temp_directory_path() / "s0world-asked";
    const std::string world = (dir / "world.sav").string(), was = WorldSavePath();
    const decltype(worldGen) gen = worldGen;
    const bool setting = s0world::WorldSetting();
    HomeBody home;
    static Scene& World() {
        static Scene* const scene = new Scene(Scene::NoGpu{}); // never destroyed (scene.h)
        return *scene;
    }
    AskedSave() {
        std::filesystem::remove_all(dir);
        std::filesystem::create_directories(dir);
        SetWorldSavePath(world.c_str());
        worldGen.system = {};
        worldGen.systemLoaded = true;
        gDone = 0;
        s0world::SetWorldSetting(true);
        s0world::SetMaker(MakerOf(Lake));
        Window();
    }
    ~AskedSave() {
        FlushRequestedSave();
        s0world::SetMaker(nullptr);
        s0world::SetWorldSetting(setting);
        s0save::OnWorldUnload();
        SetWorldSavePath(was.c_str());
        worldGen = gen;
        WorldLoadDoneForTest();
        std::error_code ec;
        std::filesystem::remove_all(dir, ec);
    }
    void Frame(double simS = 0.025) { s0world::Frame(&home.p, Player(kMid), simS); }
    s0world::World& W() { return *const_cast<s0world::World*>(s0world::Active()); }
    void Window() {
        for (int k = 0; k < 20000 && !(s0world::Active() && s0world::Active()->view().now); ++k) {
            Frame(0.0);
            s0world::Wait(); // not for the maker's job: that takes its time on the pool
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
        ASSERT_TRUE(s0world::Active() && s0world::Active()->view().now) << "no window";
    }
    bool Saved() const { return std::filesystem::exists(world) && std::filesystem::exists(s0save::PathFor(world)); }
};
}

TEST(S0World, AnAskedSaveDoesNotWaitForTheStepInFlight) {
    AskedSave g;
    ASSERT_FALSE(::testing::Test::HasFatalFailure());
    const int64_t had = g.W().site()->savedTotalUm(), poured = 3 * s0spot::kUmPerM3, late = 2 * s0spot::kUmPerM3;
    g.W().Pour(g.home.p, Over(kMid, kMid, 4.5f), poured, 5);
    g.Frame();
    s0world::Wait();
    uint64_t waited = 0;
    {
        HeldPool pool;
        g.Frame(); // submits a step no worker takes
        waited = g.W().waited();
        RequestSaveWorld(AskedSave::World(), Done);
        for (int k = 0; k < 3; ++k) {
            RequestedSave_Frame();
            g.Frame();
        }
        // poured after the request: still in the save
        EXPECT_EQ(g.W().Pour(g.home.p, Over(kMid, kMid, 4.5f), late, 6), late);
        EXPECT_EQ(gDone, 0);
        EXPECT_FALSE(g.Saved());
        EXPECT_EQ(g.W().waited(), waited);
    }
    bool inflight = true; // the step lands, the save still pending
    for (int k = 0; k < 5000 && (inflight = s0world::HoldForSave()); ++k) std::this_thread::sleep_for(std::chrono::milliseconds(1));
    ASSERT_FALSE(inflight);
    {
        HeldPool pool; // a step submitted now could not land
        g.Frame();
        EXPECT_FALSE(s0world::HoldForSave()) << "a step was submitted while a save was pending";
        EXPECT_EQ(gDone, 0);
    }
    RequestedSave_Frame();
    ASSERT_EQ(gDone, 1);
    EXPECT_TRUE(gDoneOk);
    EXPECT_EQ(g.W().waited(), waited) << "the save blocked for a step";
    const int64_t total = g.W().site()->savedTotalUm();
    const uint64_t hash = g.W().site()->savedHash();
    EXPECT_EQ(total, had + poured + late - g.W().site()->ledger().evaporated);
    EXPECT_EQ(g.W().site()->massErrorUm(), 0);
    const uint64_t behind = g.W().behind();
    g.Frame(); // the water runs on
    s0world::Wait();
    EXPECT_EQ(g.W().behind(), behind) << "still held after the save";

    ASSERT_TRUE(LoadWorldSave(AskedSave::World())) << LastLoadError();
    g.Window();
    EXPECT_EQ(g.W().site()->savedTotalUm(), total);
    EXPECT_EQ(g.W().site()->massErrorUm(), 0);
    EXPECT_EQ(g.W().site()->savedHash(), hash);
}

// An autosave asked for while F5's save is pending: one save, both callers told.
TEST(S0World, ASecondAskedSaveKeepsTheFirstCallback) {
    AskedSave g;
    ASSERT_FALSE(::testing::Test::HasFatalFailure());
    static int saves, second;
    saves = second = 0;
    const auto before = gBeforeSaveWorld;
    gBeforeSaveWorld = [] { ++saves; };
    {
        HeldPool pool;
        g.Frame();
        RequestSaveWorld(AskedSave::World(), Done);
        RequestSaveWorld(AskedSave::World(), [](bool ok) { second += ok; });
        EXPECT_EQ(gDone + second, 0);
    }
    FlushRequestedSave();
    gBeforeSaveWorld = before;
    EXPECT_EQ(saves, 1);
    EXPECT_EQ(gDone, 1);
    EXPECT_EQ(second, 1);
}

// A step that does not land in time: the save waits for it after all.
TEST(S0World, AnAskedSaveHasAFrameLimit) {
    AskedSave g;
    ASSERT_FALSE(::testing::Test::HasFatalFailure());
    HeldPool pool;
    g.Frame();
    RequestSaveWorld(AskedSave::World(), Done);
    int frames = 0;
    for (; frames < 1000 && !gDone; ++frames) RequestedSave_Frame();
    EXPECT_GT(frames, 1);
    EXPECT_LT(frames, 1000);
    EXPECT_EQ(gDone, 1);
    EXPECT_TRUE(g.Saved());
}

TEST(S0World, AnAskedSaveIsNotLostToAQuitALoadOrAnotherSavePath) {
    enum Case { Quit, Load, Path, Direct };
    for (const Case how : { Quit, Load, Path, Direct }) {
        AskedSave g;
        ASSERT_FALSE(::testing::Test::HasFatalFailure()) << how;
        if (how == Load) { ASSERT_TRUE(SaveWorld(AskedSave::World())); } // a save to load
        const int64_t had = how == Load ? g.W().site()->savedTotalUm() : 0, late = 2 * s0spot::kUmPerM3;
        {
            HeldPool pool;
            g.Frame();
            RequestSaveWorld(AskedSave::World(), Done);
            EXPECT_EQ(gDone, 0) << how;
            // poured after the first save: only the asked save can hold it
            if (how == Load) EXPECT_EQ(g.W().Pour(g.home.p, Over(kMid, kMid, 4.5f), late, 5), late);
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
        if (how == Quit) unloadWorld(AskedSave::World());
        if (how == Load) EXPECT_TRUE(LoadWorldSave(AskedSave::World())) << LastLoadError();
        if (how == Path) SetWorldSavePath((g.dir / "other.sav").string().c_str());
        if (how == Direct) EXPECT_TRUE(SaveWorld(AskedSave::World()));
        EXPECT_EQ(gDone, 1) << how;
        EXPECT_TRUE(gDoneOk) << how;
        EXPECT_TRUE(g.Saved()) << how;
        if (how == Load) { // by content: MinGW's file times are whole seconds
            g.Window();
            ASSERT_FALSE(::testing::Test::HasFatalFailure());
            EXPECT_GT(g.W().site()->savedTotalUm(), had + late / 2);
        }
        EXPECT_FALSE(std::filesystem::exists(g.dir / "other.sav")) << how;
        RequestedSave_Frame();
        EXPECT_EQ(gDone, 1) << how << ": saved twice";
    }
}

// (#2089) Pours under a natural roof. A scene is a made ground: column(i, j) is what the window knows of a column, rock(x, y, z)
// what is drawn there, x, y in region columns, z metres above the floor.
namespace {
struct RoofScene {
    Column (*column)(int i, int j);
    bool (*rock)(float x, float y, float z);
};
RoofScene gRoof;
bool RoofRock(const Planetoid&, Vector3 local) {
    const s0world::Anchor a = s0world::AnchorAt({ 0, 1, 0 }, kR);
    const float up = Vector3DotProduct(local, a.up);
    return gRoof.rock(Vector3DotProduct(local, a.east) / up * kR + 0.5f * kRegion,
                      Vector3DotProduct(local, a.north) / up * kR + 0.5f * kRegion, Vector3Length(local) - kFloor);
}
Column Col(float bed, int roofK0 = 0, int roofK1 = 0) {
    Column c;
    c.bedUm = (int64_t)(bed * 1e6f);
    c.roofK0 = (int16_t)roofK0;
    c.roofK1 = (int16_t)roofK1;
    return c;
}
// region columns (x, y) and metres above the floor, body-local
Vector3 At(float x, float y, float z) {
    const s0world::Anchor a = s0world::AnchorAt({ 0, 1, 0 }, kR);
    const Vector3 d = Vector3Add(Vector3Scale(a.up, kR), Vector3Add(Vector3Scale(a.east, x - 0.5f * kRegion), Vector3Scale(a.north, y - 0.5f * kRegion)));
    return Vector3Scale(Vector3Normalize(d), kFloor + z);
}
// the water of the nine columns round (i, j), um
std::array<int64_t, 9> Nine(const s0sites::Site& site, int i, int j) {
    std::array<int64_t, 9> um{};
    for (int k = 0; k < 9; ++k) um[(size_t)k] = site.waterUm(i + k % 3 - 1, j + k / 3 - 1);
    return um;
}
// Pours a bucket (1 m^3) and then an outlet's 1 m^3 at the point; both go in or both are refused, exact either way. Going
// in, all of it is in the column (di, dj) from the point's own, read before a tick has let it flow.
void PourInScene(RoofScene scene, float x, float y, float z, bool goesIn, int di = 0, int dj = 0) {
    const OnlyEnv only;
    gRoof = scene;
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf([](int i, int j) { return gRoof.column(i, j); }));
    w.solid = RoofRock;
    w.Step(a, Player(kMid), 0.0);
    ASSERT_NE(w.site(), nullptr);
    const int64_t had = w.site()->totalUm(), m3 = s0spot::kUmPerM3;
    const Vector3 at = At(x, y, z);
    EXPECT_EQ(w.Tip(a, at, m3, 1), goesIn ? s0world::kPending : 0);
    EXPECT_EQ(w.Pour(a, at, m3, 2), goesIn ? m3 : 0);
    EXPECT_EQ(w.earlyBook().sum(), 0);
    const int pi = (int)x, pj = (int)y;
    const std::array<int64_t, 9> before = Nine(*w.site(), pi, pj);
    w.ForSave([&](uint64_t, s0sites::Site& site) { // the queued pours go in, with no tick after them
        const std::array<int64_t, 9> after = Nine(site, pi, pj);
        for (int k = 0; k < 9; ++k)
            EXPECT_EQ(after[(size_t)k] - before[(size_t)k], goesIn && k % 3 - 1 == di && k / 3 - 1 == dj ? 2 * m3 : 0)
                << "column " << k % 3 - 1 << ", " << k / 3 - 1 << " from the point's";
    });
    Lockstep(w, a, Player(kMid));
    if (goesIn) EXPECT_EQ(w.Tip(a, at, m3, 1), m3);
    EXPECT_EQ(w.heldUm(), 0);
    EXPECT_EQ(w.site()->totalUm() + w.site()->ledger().evaporated, had + (goesIn ? 2 * m3 : 0));
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}
Column FlatRoofed(int, int) { return Col(2, 6, 8); }
bool FlatRoofedRock(float, float, float z) { return z < 2 || (z >= 6 && z < 8); }
Column HillColumn(int, int) { return Col(10); }
// a dug tunnel east to west along row kMid under a hill 10 m high; its air reaches 0.8 m into row kMid + 1
Column TunnelColumn(int, int j) { return j == kMid ? Col(2, 5, 10) : Col(10); }
bool TunnelRock(float, float y, float z) { return z < 2 || z >= 10 || (z >= 5) || !(y >= kMid && y < kMid + 1.8f); }
} // namespace

TEST(S0World, APourInADugRoomGoesIn) { PourInScene({ FlatRoofed, FlatRoofedRock }, kMid + 0.5f, kMid + 0.5f, 2.6f, true); }

TEST(S0World, APourOnTopOfARoofIsRefused) { PourInScene({ FlatRoofed, FlatRoofedRock }, kMid + 0.5f, kMid + 0.5f, 8.6f, false); }

TEST(S0World, APourUnderANaturalOverhangGoesIn) {
    PourInScene({ [](int i, int) { return i <= kMid ? Col(2, 6, 7) : Col(2); },
                  [](float x, float, float z) { return z < 2 || (x < kMid + 1 && z >= 6 && z < 7); } },
                kMid + 0.5f, kMid + 0.5f, 2.6f, true);
}

// the point under the bed of its column by less than the slack: the side of a tunnel's mouth, under the open sky
TEST(S0World, APourAtATunnelMouthGoesIn) {
    PourInScene({ [](int, int) { return Col(5); }, [](float, float, float z) { return z < 4.6f; } }, kMid + 0.5f, kMid + 0.5f, 4.7f, true);
}

// 76 degrees: at the low edge of its column the point is more than 1 m under the column's bed, so the next one down takes it
TEST(S0World, APourOnASteepOpenSlopeGoesIn) {
    PourInScene({ [](int i, int) { return Col(std::clamp(6.0f - 4.0f * (float)(i - kMid), 1.0f, 14.0f)); },
                  [](float x, float, float z) { return z < std::clamp(6.0f - 4.0f * (x - kMid - 0.5f), 1.0f, 14.0f); } },
                kMid + 0.95f, kMid + 0.5f, 4.8f, true, 1, 0);
}

// the tunnel's own air, but a column whose bed is the hill's top: the tunnel's column beside it takes it
TEST(S0World, APourBesideADugTunnelGoesIntoTheTunnel) {
    PourInScene({ TunnelColumn, TunnelRock }, kMid + 0.5f, kMid + 1.4f, 2.6f, true, 0, -1);
}

// rock between the point and the tunnel, or no tunnel column among the nine
TEST(S0World, APourWithRockBetweenItAndTheTunnelIsRefused) {
    PourInScene({ TunnelColumn, [](float x, float y, float z) { return (y >= kMid + 1 && y < kMid + 1.1f) || TunnelRock(x, y, z); } },
                kMid + 0.5f, kMid + 1.4f, 2.6f, false);
    PourInScene({ TunnelColumn, TunnelRock }, kMid + 0.5f, kMid + 2.4f, 2.6f, false);
}

TEST(S0World, APourInANaturalCaveIsRefused) {
    PourInScene({ HillColumn, [](float, float, float z) { return z < 2 || (z >= 6 && z < 10); } }, kMid + 0.5f, kMid + 0.5f, 2.6f, false);
}

// the 1 m margin, from both sides: a thin overhang's floor cleared it by 0.1 m on real ground
TEST(S0World, APourMoreThanAMetreUnderTheBedIsRefused) {
    const RoofScene thin{ [](int, int) { return Col(5); }, [](float, float, float z) { return z < 2; } };
    PourInScene(thin, kMid + 0.5f, kMid + 0.5f, 3.9f, false);
    PourInScene(thin, kMid + 0.5f, kMid + 0.5f, 4.1f, true);
}

// an outlet's water beyond the window, for a point on top of a roof, stays booked when the window gets there
TEST(S0World, AnOutletsBookedPourOntoARoofStaysBooked) {
    const OnlyEnv only;
    gRoof = { FlatRoofed, FlatRoofedRock };
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf([](int i, int j) { return gRoof.column(i, j); }));
    w.solid = RoofRock;
    w.Step(a, Player(kMid), 0.0);
    const int64_t m3 = s0spot::kUmPerM3;
    const Vector3 roofed = At(kMid + 100.5f, kMid + 0.5f, 8.6f), room = At(kMid + 100.5f, kMid + 4.5f, 2.6f);
    EXPECT_EQ(w.Pour(a, roofed, m3, 1), m3);
    EXPECT_EQ(w.Pour(a, room, m3, 2), m3);
    for (int t = 0; t < 20; ++t) Lockstep(w, a, Player(kMid + 90));
    ASSERT_NE(w.site(), nullptr);
    EXPECT_EQ(w.earlyBook().sum(), m3) << "the roofed one only";
    EXPECT_EQ(w.site()->totalUm() + w.heldUm() + w.site()->ledger().evaporated, 2 * m3);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

// an outlet's water beyond the window, beside a dug tunnel: when the window gets there it goes into the tunnel's column
TEST(S0World, AnOutletsBookedPourBesideATunnelGoesIntoTheTunnel) {
    const OnlyEnv only;
    gRoof = { TunnelColumn, TunnelRock };
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf([](int i, int j) { return gRoof.column(i, j); }));
    w.solid = RoofRock;
    w.Step(a, Player(kMid), 0.0);
    const int64_t m3 = s0spot::kUmPerM3;
    EXPECT_EQ(w.Pour(a, At(kMid + 100.5f, kMid + 1.4f, 2.6f), m3, 1), m3);
    ASSERT_EQ(w.earlyBook().sum(), m3);
    for (int t = 0; t < 200 && w.earlyBook().sum() != 0; ++t) Lockstep(w, a, Player(kMid + 90));
    ASSERT_EQ(w.earlyBook().sum(), 0);
    ASSERT_NE(w.site(), nullptr);
    // the water runs along its row only: the tunnel's row, or the hill's top where the point's own column is
    int64_t tunnel = 0, hill = 0;
    for (int i = kMid + 40; i < kMid + 160; ++i) {
        tunnel += std::max<int64_t>(0, w.site()->waterUm(i, kMid));
        hill += std::max<int64_t>(0, w.site()->waterUm(i, kMid + 1));
    }
    EXPECT_EQ(tunnel, m3 - w.site()->ledger().evaporated);
    EXPECT_EQ(hill, 0);
    EXPECT_EQ(w.heldUm(), 0);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

// What stays booked (here: old water the window had refused, BookRefused) is in the mass account, and the window is asked
// about it once, not every tick: again only when it has been built anew.
namespace {
bool gSlab = false;
int gAsked = 0;
bool SlabRock(const Planetoid& p, Vector3 local) {
    ++gAsked;
    return RoofRock(p, local);
}
} // namespace

TEST(S0World, ARefusedBookedPourIsCountedAndNotAskedEveryTick) {
    const OnlyEnv only;
    gSlab = true;
    gRoof = { TunnelColumn, [](float x, float y, float z) { return (gSlab && y >= kMid + 1 && y < kMid + 1.1f) || TunnelRock(x, y, z); } };
    HomeBody ta;
    Planetoid& a = ta.p;
    s0world::World w(MakerOf([](int i, int j) { return gRoof.column(i, j); }));
    w.solid = SlabRock;
    w.Step(a, Player(kMid), 0.0);
    ASSERT_NE(w.site(), nullptr);
    const int64_t had = w.site()->totalUm(), m3 = s0spot::kUmPerM3;
    ASSERT_TRUE(w.BookRefused(a.id, At(kMid + 0.5f, kMid + 1.4f, 2.6f), (double)m3));
    auto booked = [&](const char* when) {
        EXPECT_EQ(w.earlyBook().sum(), m3) << when;
        EXPECT_EQ(w.heldUm(), m3) << when;
        EXPECT_EQ(w.site()->totalUm() + w.site()->ledger().evaporated, had) << when;
    };
    gAsked = 0;
    booked("just booked");
    Lockstep(w, a, Player(kMid));
    const int once = gAsked;
    EXPECT_GT(once, 0) << "the tunnel's columns are tried, and the slab is in the way";
    for (int t = 0; t < 40; ++t) { Lockstep(w, a, Player(kMid)); booked("the same window"); }
    EXPECT_EQ(gAsked, once);
    const uint64_t first = w.view().generation;
    for (int t = 0; t < 40; ++t) { Lockstep(w, a, Player(kMid + 20)); booked("a moved window"); }
    EXPECT_NE(w.view().generation, first);
    EXPECT_EQ(gAsked, 2 * once);
    gSlab = false;
    for (int t = 0; t < 40; ++t) Lockstep(w, a, Player(kMid));
    EXPECT_EQ(w.earlyBook().sum(), 0) << "the way is open and the window new: it goes in";
    EXPECT_EQ(w.heldUm(), 0);
    EXPECT_EQ(w.site()->totalUm() + w.site()->ledger().evaporated, had + m3);
    EXPECT_EQ(w.site()->massErrorUm(), 0);
}

namespace {
// ground at the box floor around a 10 m pit dug in the middle column, 9.5 m of water in it: all counted under the floor.
// (#6427) Dug, from ground at the floor: generated ground under the floor holds no water.
Column FilledPit(int i, int j) {
    Column c;
    const bool pit = i == kMid && j == kMid;
    c.bedUm = pit ? -10000000 : 0;
    c.depthUm = pit ? 9500000 : 0;
    if (pit) c.cutUm = 10000000, c.naturalDepthUm = 0;
    return c;
}
} // namespace

// (#6193) Counted water is queried from the true bed up, and a take or a scoop in reach of it gets it back.
TEST(S0World, ACountedPitIsQueriedFromItsTrueBedAndGivesItsWaterBack) {
    for (const bool scoop : { false, true }) {
        HomeBody ta;
        Planetoid& a = ta.p;
        s0world::World w(MakerOf(FilledPit));
        w.Step(a, Player(kMid), 0.0);
        Lockstep(w, a, Player(kMid));
        const s0sites::Site& site = *w.site();
        ASSERT_EQ(site.countedUm(kMid, kMid), 9500000);
        const Vector3 at = Over(kMid, kMid, 0.5f);
        s0spot::Sample s;
        ASSERT_TRUE(w.Query(a, at, s));
        EXPECT_NEAR(s.surfM, -0.5f, 0.01f);
        EXPECT_NEAR(s.bedM, -10.0f, 0.01f);
        const int64_t had = site.totalUm(), want = 500000; // the 0.5 m over z - reach = -1 m
        auto ask = [&] { return scoop ? w.Scoop(a, at, 1.5f, want, 1) : w.Take(a, at, 1.5f, want, 1); };
        EXPECT_EQ(ask(), scoop ? s0world::kPending : 0) << "asked, not there yet";
        Lockstep(w, a, Player(kMid));
        EXPECT_EQ(ask(), want) << scoop;
        EXPECT_EQ(site.countedUm(kMid, kMid), 9000000);
        EXPECT_EQ(site.totalUm() + want, had);
        EXPECT_EQ(site.massErrorUm(), 0);
    }
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
// (#6427) On a flat plain a cellar 20 m under the ground takes a pour and gives it back to a pump's intake.
TEST(S0World, ACellarTwentyMetresUnderAPlainTakesAndGivesWater) {
    const OnlyEnv only; // S0 only: a dry window takes a pour (#6205)
    for (const unsigned seed : { 7u, 42u, 1234u }) {
        HomeBody body("s0reach", seed);
        Planetoid& a = body.p;
        const auto pf = std::dynamic_pointer_cast<const PlanetField>(a.field);
        Vector3 dir{};
        float ground = 0;
        bool found = false;
        for (int n = 0; n < 1000 && !found; ++n) { // a spiral over the planet, to the first plain
            const float y = 1.0f - ((float)n + 0.5f) / 500.0f, r = std::sqrt(1.0f - y * y), turn = 2.399963f * (float)n;
            dir = Vector3Normalize(Vector3{ r * std::cos(turn), y, r * std::sin(turn) });
            ground = pf->elevation(dir, 0.0f);
            if (ground < 1.0f) continue;
            const s0source::Region fit = s0source::FitRegion(*pf, dir, s0world::kPlanetRegion, s0world::kPlanetRegion);
            found = fit.reliefM < 10.0f; // so under 19 m of reach with 8 m kept under the lowest ground
        }
        ASSERT_TRUE(found) << seed;
        for (float d = 0.0f; d <= 20.0f; d += 1.5f) Dig(a, Vector3Scale(dir, kR + ground - d), 2.5f);
        s0world::World w([](const Planetoid& p, const s0world::Anchor& at) -> s0world::Job {
            const s0world::Job made = s0world::PlanetMaker()(p, at);
            return [made](s0world::Region& out, std::string& why) {
                const bool ok = made(out, why);
                out.cfg.window = 64; // the planet's own floor, a small window for the test's time
                out.cfg.moveAt = 16;
                return ok;
            };
        });
        const Vector3 player = Vector3Scale(dir, kR + ground + 1.7f), bottom = Vector3Scale(dir, kR + ground - 20.0f);
        for (int n = 0; n < 200 && !w.view().now; ++n) Lockstep(w, a, player, 0.0);
        ASSERT_NE(w.view().now, nullptr) << seed;
        for (int n = 0; n < 400; ++n) Lockstep(w, a, player); // the dig's columns in, the water settled
        EXPECT_EQ(w.Pour(a, bottom, s0spot::kUmPerM3, 1), s0spot::kUmPerM3) << seed << ": the pour";
        int64_t took = 0;
        for (int n = 0; n < 40 && took <= 0; ++n) {
            Lockstep(w, a, player);
            took = w.Take(a, bottom, 2.5f, s0spot::kUmPerM3 / 2, 2);
        }
        EXPECT_GT(took, 0) << seed << ": the intake";
    }
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
// (#6427) A valley floor beside a mountain is inside the box: 24 m under the lowest ground, 24 m over the highest.
TEST(S0World, ARegionBesideAMountainHasItsValleyFloorInside) {
    for (const unsigned seed : { 7u, 42u, 1234u }) {
        HomeBody body("s0reach", seed);
        const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.p.field);
        bool found = false;
        for (int n = 0; n < 4000 && !found; ++n) { // a spiral over the planet, to the first such region
            const float y = 1.0f - ((float)n + 0.5f) / 2000.0f, r = std::sqrt(1.0f - y * y), turn = 2.399963f * (float)n;
            const Vector3 dir = Vector3Normalize(Vector3{ r * std::cos(turn), y, r * std::sin(turn) });
            if (pf->elevation(dir, 0.0f) < 60.0f) continue;
            const s0source::Region fit = s0source::FitRegion(*pf, dir, s0world::kPlanetRegion, s0world::kPlanetRegion);
            if (fit.reliefM < 400.0f) continue;
            found = true;
            float lo = 1e9f, hi = -1e9f; // FitRegion's samples, half a metre off
            for (int j = 0; j <= fit.ny; j += 32)
                for (int i = 0; i <= fit.nx; i += 32) {
                    const float e = pf->elevation(s0source::ColumnDir(fit, i, j, pf->radius), 0.0f);
                    lo = std::min(lo, e);
                    hi = std::max(hi, e);
                }
            EXPECT_LE(fit.floorM, lo - 23.0f) << seed << " " << n;
            EXPECT_GE(fit.floorM + (float)fit.layers, hi + 23.0f) << seed << " " << n;
            EXPECT_LE((float)fit.layers, fit.reliefM + 64.0f) << seed << " " << n;
            EXPECT_FALSE(fit.clipped) << seed << " " << n;
        }
        EXPECT_TRUE(found) << seed;
    }
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
// (#6503) In open sea a region box that would end under the sea reaches 24 m over it, and the sea stands at sea level, not at
// the box's top. A box that already holds sea level is the ground's own, as before (its save stamp is kept).
TEST(S0World, ARegionInOpenSeaHasItsSeaAtSeaLevel) {
    const auto round16 = [](float m) { return ((int)std::ceil(m) + 15) / 16 * 16; };
    for (const unsigned seed : { 7u, 42u, 1234u }) {
        HomeBody body("s0reach", seed);
        const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.p.field);
        int raised = 0, shallow = 0, points = 0; // shallow: right as it was, with less than 24 m over the sea
        bool found = false;
        for (int n = 0; n < 4000 && points < 300; ++n) { // a spiral over the planet's open sea
            const float y = 1.0f - ((float)n + 0.5f) / 2000.0f, r = std::sqrt(1.0f - y * y), turn = 2.399963f * (float)n;
            const Vector3 dir = Vector3Normalize(Vector3{ r * std::cos(turn), y, r * std::sin(turn) });
            if (pf->elevation(dir, 0.0f) > -30.0f) continue;
            ++points;
            const s0source::Region fit = s0source::FitRegion(*pf, dir, s0world::kPlanetRegion, s0world::kPlanetRegion);
            const float top = fit.floorM + (float)fit.layers;
            EXPECT_GE(top, 0.0f) << seed << " " << n;
            // the ground's own box: highest ground + 24 m over floor(lowest - 24), so relief + 48 to 49 m of layers
            const int ownMin = round16(fit.reliefM + 48.0f), ownMax = round16(fit.reliefM + 49.0f);
            if (fit.floorM + (float)ownMin >= 0.0f) { // held sea level already: unchanged
                EXPECT_GE(fit.layers, ownMin) << seed << " " << n;
                EXPECT_LE(fit.layers, ownMax) << seed << " " << n;
                shallow += top < 24.0f;
                continue;
            }
            if (fit.floorM + (float)ownMax >= 0.0f) continue; // on the line: either
            ++raised;
            EXPECT_EQ(fit.layers, round16(24.0f - fit.floorM)) << seed << " " << n;
            if (found) continue;
            float hi = -1e9f; // FitRegion's samples, half a metre off
            for (int j = 0; j <= fit.ny; j += 32)
                for (int i = 0; i <= fit.nx; i += 32) hi = std::max(hi, pf->elevation(s0source::ColumnDir(fit, i, j, pf->radius), 0.0f));
            if (hi > -40.0f) continue;
            found = true;
            std::string why;
            const auto src = s0source::Make(pf, nullptr, fit, &why);
            ASSERT_NE(src, nullptr) << why;
            std::vector<Column> col((size_t)s0sites::kChunk * s0sites::kChunk);
            src->chunk(fit.nx / (2 * s0sites::kChunk), fit.ny / (2 * s0sites::kChunk), col.data());
            for (size_t q = 0; q < col.size(); q += 97)
                EXPECT_NEAR((double)fit.floorM * 1e6 + (double)(col[q].bedUm + col[q].depthUm), 0.0, 1000.0) << seed << " " << q;
        }
        EXPECT_TRUE(found) << seed;
        EXPECT_GT(raised, 0) << seed;
        EXPECT_GT(shallow, 0) << seed;
    }
}
#endif
#ifdef RAYLIBGAME_UNIT_TESTS
#ifdef RAYLIBGAME_UNIT_TESTS
#include <cstdio>
#include <thread>
namespace tallm {
static long Kb(const char* key) {
    FILE* f = fopen("/proc/self/status", "r");
    char line[256];
    long v = 0;
    while (f && fgets(line, sizeof line, f))
        if (strncmp(line, key, strlen(key)) == 0) { v = atol(line + strlen(key)); break; }
    if (f) fclose(f);
    return v;
}
static void ResetPeak() {
    if (FILE* f = fopen("/proc/self/clear_refs", "w")) { fputs("5", f); fclose(f); }
}
struct Phase { double wallS = 0, maxMs = 0; std::vector<double> ms, work; int stalled = 0; };
static double Now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
// one frame at the game's pace; returns the main thread's time in Step
static void Frame(s0world::World& w, const Planetoid& a, Vector3 player, Phase& p) {
    const double t0 = Now();
    const int n = w.Step(a, player, 0.025);
    const double ms = 1000.0 * (Now() - t0);
    p.ms.push_back(ms);
    p.maxMs = std::max(p.maxMs, ms);
    p.stalled += n == 0;
    const double t1 = Now();
    w.Wait(); // the worker's step (ticks, a swap, the snapshot)
    const double work = 1000.0 * (Now() - t1);
    p.work.push_back(work);
    if (ms + work < 25.0) std::this_thread::sleep_for(std::chrono::duration<double, std::milli>(25.0 - ms - work));
}
static void Print(const char* name, Phase p) {
    std::sort(p.ms.begin(), p.ms.end());
    const size_t n = p.ms.size();
    printf("TM %s: wall %.2f s, frames %zu (no tick %d), step ms median %.2f p99 %.2f 2nd %.2f max %.2f\n", name, p.wallS, n, p.stalled,
           p.ms[n / 2], p.ms[n * 99 / 100], p.ms[n > 1 ? n - 2 : 0], p.maxMs);
    std::sort(p.work.begin(), p.work.end());
    printf("TM %s: worker step ms median %.2f p99 %.2f max %.2f\n", name, p.work[n / 2], p.work[n * 99 / 100], p.work[n - 1]);
}
static void Mem(const char* when) { printf("TM mem %s: rss %ld MB, peak since last %ld MB\n", when, Kb("VmRSS:") / 1024, Kb("VmHWM:") / 1024); ResetPeak(); }
static Vector3 Env(const char* name) {
    Vector3 v{};
    sscanf(std::getenv(name), "%f,%f,%f", &v.x, &v.y, &v.z);
    return Vector3Normalize(v);
}
} // namespace tallm

TEST(S0World, ZzSeaMeasure6503) {
    using namespace tallm;
    const OnlyEnv only;
    const unsigned seed = (unsigned)strtoul(std::getenv("S0_SEED"), nullptr, 10);
    auto pf = std::make_shared<PlanetField>(seed, kR, false);
    pf->bakeErosion("");
    Planetoid a("s0tall", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, seed, kR);
    a.field = pf;
    const Vector3 dir = Env("S0_DIR"), anchor = dir;
    const s0source::Region reg = s0source::FitRegion(*pf, anchor, s0world::kPlanetRegion, s0world::kPlanetRegion);
    printf("TM region: floor %.0f m, layers %d, relief %.0f m, ground %.1f m\n", reg.floorM, reg.layers, reg.reliefM, pf->elevation(dir, 0.0f));
    Mem("baked");
    {
        s0world::World w(s0world::PlanetMaker(), &WorldJobs());
        w.SetDetail(true);
        const Vector3 high = Vector3Scale(anchor, kR + std::max(pf->elevation(anchor, 0.0f), 0.0f) + 1.7f);
        Vector3 player = Vector3Scale(dir, kR + std::max(pf->elevation(dir, 0.0f), 0.0f) + 1.7f);
        const bool far = Vector3Distance(anchor, dir) > 1e-6f;
        // the region is made where the player first is
        Phase build;
        double t0 = Now();
        w.Step(a, high, 0.0);
        if (far) { // the window at the anchor first, then the one at the place
            while (!w.view().now && Now() - t0 < 600) Frame(w, a, high, build);
            ASSERT_NE(w.view().now, nullptr);
            build.wallS = Now() - t0;
            Print("build at anchor", build);
            Mem("anchor window in");
        }
        const s0world::View before = w.view();
        Phase first;
        t0 = Now();
        for (;;) {
            Frame(w, a, player, first);
            const s0world::View v = w.view();
            if (v.now && (!far || v.originX != before.originX || v.originY != before.originY)) break;
            ASSERT_LT(Now() - t0, 900);
        }
        first.wallS = Now() - t0;
        Print(far ? "move to the place" : "build", first);
        Mem("window in");
        Phase after;
        for (int n = 0; n < 200; ++n) Frame(w, a, player, after);
        Print("5 s after", after);
        Phase settled;
        for (int n = 0; n < 1600; ++n) Frame(w, a, player, settled);
        Print("settled 40 s", settled);
        Mem("settled");
        for (int m = 0; m < 2; ++m) {
            const s0world::View was = w.view();
            const s0terrain::Frame fr = s0terrain::FrameAt(dir);
            player = Vector3Add(player, Vector3Scale(fr.east, m == 0 ? 48.0f : -48.0f));
            Phase move;
            t0 = Now();
            for (;;) {
                Frame(w, a, player, move);
                const s0world::View v = w.view();
                if (v.originX != was.originX || v.originY != was.originY) break;
                ASSERT_LT(Now() - t0, 900);
            }
            move.wallS = Now() - t0;
            for (int n = 0; n < 200; ++n) Frame(w, a, player, move);
            Print(m == 0 ? "move east" : "move back west", move);
            Mem("after move");
        }
        const s0world::View v = w.view();
        printf("TM window %d, layers %d\n", v.window, v.layers);
    }
    Mem("world gone");
}
#endif
