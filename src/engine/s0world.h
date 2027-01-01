#ifndef S0WORLD_H
#define S0WORLD_H

// (#4176 S0 slice 10, #5655) S0 water round the player in the running game: the glue over s0sites::Site. It picks the region
// the player is in (or makes one, on a job), moves the site's window with the player, ticks it on the sim clock (capped),
// publishes a snapshot per tick and answers underwater / current / take / pour from the window. Behind
// the world's S0 setting (or RAYLIBGAME_WATER_S0, below), single player (NetRole::Offline).
//
// Off the main thread (s0async.h): each region's Site is owned by a step runner. Step() collects the finished step (a
// buffer swap) and submits the next: at most one a frame, at most kMaxTicksPerFrame ticks; a worker behind slows the water
// (behind()), it never queues. The main thread reads only the published snapshot. While a window is being built the old one
// runs on, past the swap tick (s0sites::Config::swapTicks) if the build is late; it holds only while the player is past its
// edge. With Config::pinSwap a late build holds the water at the swap tick instead, and for the same commands and positions
// per window tick the water at every window tick is the same, whatever the pool and the build time.
// Takes, pours and edits are commands, applied to the live window at the start of the next step. So:
//   Take   returns the water already removed for `who` and asks for the rest: the first call gives 0, the water is there
//          one step later. One request a taker, one a `who`; water nobody collects goes back after kExpireTicks.
//   Pour   accepts at once; what the window did not accept is handed back at `who`'s next pour (it returns less).
//   Scoop, Tip (the bucket) answer the whole amount or 0 (a Scoop: the whole from half of it in reach, BucketLeastUm):
//           kPending until the step has decided. One still queued when the player
//           leaves its region answers 0 (nothing moved).
// Water held that way is not in the site: heldUm(). Ownership (kNotS0) is answered at once, from the published snapshot.
//
// Under "S0 only" (below), where no window stands the generated water answers and takes and pours are booked (s0early.h).
//
// The old water answers (queries false, take/pour kNotS0) wherever S0 does not: no source for the planet, the first
// window of a region not built yet, the player moved past the window (fast travel), a column outside the window or walled,
// a window with no water, under the region's floor or over its top. Queries (not take/pour) are also the old water's
// under a column's bed (cave water: S0 has no layers there), and that water is not moved into the window.
//
// The old water under the window: only once something draws S0's window (SetDrawn; without it the old water stays as it
// is, or the ground would look dry), and only while S0 answers (CoverNow). Then:
// - its surface is not drawn over the window's columns (water.fs s0Win), from the frame the window is in until the frame
//   it is dropped (the player out of it, another body, Reset);
// - plain water the old sim holds where the window's generated water is dry (poured, sprung, flooded) is taken out of
//   the old sim as a column is covered (Fluid::HandOver). A column new to the window (not in the loaded save, not covered
//   since, no water) gets it, once. In any other, S0's copy is the only truth (#6079), wet or pumped dry: the old sim's is
//   its own copy of the same water (a lake run into a dug channel) and is removed, not added. So new old-sim water over
//   such a column is dropped too;
// - generated water (and the old sim's cells over a column that is generated wet) stays in the old sim, hidden: S0 holds its
//   own copy, and the old one is what shows again when the window is dropped. Water moved in stays in the region's store.
//
// The test spot (s0spot) answers first; the free functions below ask it, then the window.
//
// Placed blocks and parts (#5863): each region polls the body's plots with its own s0parts::Tracker and sends the changed
// columns as RockOf::Parts, with a tick, a bounded share a Step. A region's first window is not asked for until every part
// is in its site, so parts already there (built in a hosted session, or a load) are under the window and a saved water
// from the start. Solid as for the old water, by cell shape: gates and hatches dam whether open or shut.
//
// Terrain edits (#5863): TerrainEdited marks the 4 x 4 column blocks a stroke can have changed, in every region of the body
// (and, for a region being built, once it is in). The next Step gives all marked blocks to jobs as one batch over the body's
// edits of that moment (s0terrain::SampleGround, what the planet's source is made of), and the region's tick kEditTicks
// later applies the whole batch as one SetColumns, the main thread scanning what is left and waiting if it must (#6066).
// The tick follows from the Step calls alone, never from the jobs' timing; a save applies what is pending. The site keeps
// what it is sent, so a window strip built later has it although its source is older.
// The old sim's water that runs into new ground under the window stays there, hidden: S0 fills it with its own copy.
//
// The ground and water come from a s0sites::ColumnSource. The game's is the planet's (PlanetMaker: s0source), plugged in
// once at start-up and kept across loads; it takes the body's field and edit snapshot when a region is made and holds
// nothing of a world before that. Edits after that reach the region through TerrainEdited (above). Without SetMaker
// nothing changes.
//
// Region frame: column (i, j), i east, j north, has its middle on the body-local direction of
//   up * radius + east * (i + 0.5 - regionNx / 2) + north * (j + 0.5 - regionNy / 2)
// and Column::bedUm and the layers count from floorRadius (metres from the body's centre).

#include "envflag.h"
#include "s0async.h"
#include "s0early.h"
#include "s0save.h"
#include "s0sites.h"
#include "s0spot.h"

#include <atomic>
#include <raylib.h>
#include <array>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <vector>

class JobSystem;
class Planetoid;
class PlanetField;
class Scene;
struct TerrainEdit;

namespace s0world {

constexpr int kMaxTicksPerFrame = 4; // 100 ms, the sim clock's longest frame (kSimMaxSteps)
constexpr int kEditTicks = 8;       // 0.2 s: the jobs' time to scan an edit's blocks; the edit is in the 9th tick after it
constexpr float kCeilingM = 1000.0f;  // over the planet's highest ground: no new window up there
constexpr float kRetryM = 500.0f;     // a region that could not be made is tried again this far from there
constexpr int64_t kPending = -2;      // Scoop and Tip: the step has not decided yet, ask again
// (#6427) A scoop of a bucket of `um` needs this much in reach; it takes what is there, up to um, and answers um
constexpr int64_t BucketLeastUm(int64_t um) { return um / 2; }
constexpr uint64_t kExpireTicks = 400; // water taken for someone who does not collect it goes back after 10 s
// (#6079) In a NewColumns key: S0 has its own copy of the column (see the top), so Receive drops what the old sim holds there.
constexpr int kOldCopy = 1 << 30;

struct Anchor { // the tangent frame of a new region, at the player
    Vector3 up{}, east{}, north{}; // body-local unit vectors
    float radius = 0;              // the planet's (sea level), m
};
struct Region {
    std::shared_ptr<const s0sites::ColumnSource> source;
    s0sites::Config cfg;
    float floorRadius = 0;
    uint64_t gen = 0; // (#6244) stamp of what the source generates (s0source::Stamp): a save holds only what differs from it
};
using Job = std::function<bool(Region&, std::string& why)>;       // runs on a worker; false: no S0 here
using Maker = std::function<Job(const Planetoid&, const Anchor&)>; // main thread; an empty Job: no S0 here
Anchor AnchorAt(Vector3 local, float radius);

// The newest window as s0snapshot.h lays it out: its column (0, 0) is region column (originX, originY).
struct View {
    const s0snap::Snapshot* now = nullptr;  // null: no window yet
    const s0snap::Snapshot* prev = nullptr; // the tick before, same window (generation), for drawing to blend
    int originX = 0, originY = 0;
    Anchor anchor;
    int regionNx = 0, regionNy = 0;
    float floorRadius = 0;
    // (#5985) Of `now`, and null or 0 with it. The arrays are window * window, indexed as now->col.
    int window = 0, layers = 0;                    // columns a side; cells up from the floor
    uint64_t generation = 0;                       // another one: a window built anew (another region, a move, new floors)
    const std::vector<uint8_t>* loaded = nullptr;  // 1: the window simulates this column
    const std::vector<int64_t>* counted = nullptr; // um of the column's water under the window's floor, not in `now`
    const std::vector<int64_t>* under = nullptr;   // um the true bed lies under that floor; null: as far as `counted`
    // the drawn ground, um above the floor, edits and placed floors in (s0sites::Site::groundUm); empty while SetDetail is off
    const std::vector<int64_t>* groundUm = nullptr;
    // (#5854) The water may differ from the generated for a real reason: the region came from a save, or has had a dig,
    // placed parts, or a pour, take or pump. Never back to false while the region lives.
    bool edited = false;
};

// Lower than this under a column's bed is the old sim's (cave water). The slack keeps the old water lying on the ground,
// where the old voxel ground and the column's one bed differ, S0's.
constexpr float kBedSlackM = 0.5f;
constexpr float kFarRoomDepthM = 32.0f; // (#6427) a far cellar's floor is looked for at most this far under the point

// (#2089) Which column a pour at (x, y) columns, z metres above the floor, goes into. A column takes it unless z is more than
// kPourUnderM under its bed (the water would appear on the ground above) or kPourOverM over its lid (it would go through the
// roof). The point's own column first, else the eight round it, nearest first, that `clear` says no solid parts from the
// point: it is asked for the height the water would come in at. column: false where the column cannot be read. False: none.
constexpr float kPourUnderM = 1.0f, kPourOverM = 0.5f;
struct PourColumn { float bedM = 0, lidM = 0; };
bool PickPourColumn(float x, float y, float z, const std::function<bool(int i, int j, PourColumn&)>& column,
                    const std::function<bool(int i, int j, float zM)>& clear, int& outI, int& outJ);

// Where S0 stands in for the old water: region columns [x0, x1) x [y0, y1) of the window, less its outer ring (which may
// be walled), from the floor to layers metres over it. A drawer of the window draws exactly these columns.
struct Cover {
    Anchor anchor;
    float floorRadius = 0;
    int layers = 0, regionNx = 0, regionNy = 0;
    int x0 = 0, y0 = 0, x1 = 0, y1 = 0;
};

// (#6031) The published window's supported water round a point, for what needs no exact answer: the sounds.
// m3: in the cube of half side radiusM (columns by their middles, as Fluid::WaterAt's cube), supported water only.
// flowM3s, speedMs: as Fluid::FlowAt's length: the depth mean velocity of the columns within radiusM (a disc, not the square),
// their water times speed over the disc's diameter, so a disc across a channel reads its discharge; speedMs is that over
// the water. Not smoothed. Not counted: falling water, the cells over a 3D box, water under the window's floor, columns
// the window has not loaded, the generated water past the window.
struct Water { float m3 = 0, flowM3s = 0, speedMs = 0; };
// Pure (tested). (x, y): m from the snapshot's column (0, 0) corner; z: m over its floor. loaded: nx * ny, 0: skipped;
// null: all. Reads at most (2 radiusM / cellM + 1)^2 columns, never more than the snapshot has: 121 at 5 m, 1089 at 16 m.
Water WaterIn(const s0snap::Snapshot& s, const std::vector<uint8_t>* loaded, float x, float y, float z, float radiusM);

// Old water a window took over (Receive) and then had no room for, um: the caller's to put back.
struct Refused { uint64_t body = 0; Vector3 at{}; int64_t um = 0; };

// (#5991) A saved region's site on its way for the far calls, made on a job
struct FarLoad {
    std::atomic<bool> done{ false }; // set last
    std::shared_ptr<const s0sites::Site> site; // null: it cannot be read
    float floorRadius = 0;
    std::string why;
};

// (#5739) What the sidecar file (s0save.h) holds: every region the world has, visited since the load or not. A region's
// water is its site's store (s0sites::Site::saveIo), so the window's place is not part of it.
struct Stored {
    uint64_t body = 0;             // Planetoid::netId
    uint32_t seed = 0;             // Planetoid::seed: another world's region is not this one's
    Anchor anchor;
    int32_t regionNx = 0, regionNy = 0;
    uint8_t current = 0;           // the player's region at the save
    int64_t um = 0;                // the water in words: of the columns that differ from the generated (#6244)
    uint64_t gen = 0;              // Region::gen at the save: with another the words are refused
    std::vector<uint8_t> words;    // the site's
    std::shared_ptr<s0sites::Motion> moving; // (#6368) of a save still to be encoded into words (Saved::finish)
    std::vector<uint32_t> wet;     // 16 x 16 columns that ever had water: a drained lake stays S0's after a load
    // Not saved: `words` as the far take reads them while the region is not built (World::FarViews), made by `load`. Until
    // then, and for floorRadius < 0 (unreadable), the far take and read know no water there
    std::shared_ptr<const s0sites::Site> read;
    float floorRadius = 0;
    std::shared_ptr<FarLoad> load;
};
struct Saved final : s0save::Site {
    struct Back { uint64_t body = 0; Vector3 at{}; int64_t um = 0; }; // Refused, body by netId
    std::vector<Stored> regions;
    std::vector<Back> refused;
    int64_t toppedUpUm = 0; // (#6427) World::toppedUpUm
    uint64_t key() const override;
    void io(s0save::Io& io) override;
    uint32_t version() override;
    int64_t totalUm() const override;
    uint64_t stateHash() const override;
    // (#6368) encodes each region's captured motion into its words: on the save worker (io), or before a Restore
    void finish();
};

// All regions of one world. Every region keeps its site (store and last window); only the player's one is moved and ticked.
// One thread (the main thread) calls it. Without a job system every Step waits for its own step: lockstep.
class World {
public:
    explicit World(Maker make, JobSystem* js = nullptr); // without a job system everything runs inside Step
    ~World();

    // Once per frame: the player at body-local `local` on `body`, simS seconds of sim time passed. Returns the ticks
    // submitted, at most kMaxTicksPerFrame times SetSpeed's (the rest of a late frame is dropped). Does nothing unless NetRole::Offline.
    int Step(const Planetoid& body, Vector3 local, double simS);
    // The player is over no ground: no region steps until the next Step, and queued bucket commands are cancelled.
    void Leave();
    // Blocks until no step is in flight and no first window is being built; the snapshot is then the sites' state (a test
    // in lockstep, a save). Ticks nothing.
    void Wait();
    // The save's way in: waits, applies the commands still queued, puts water held for takers back, writes refused water
    // (pours, and bucket tips not yet answered, which then count as gone in) into the nearest columns, then lends each
    // region's site. (What no column of the window takes stays in heldUm().)
    void ForSave(const std::function<void(uint64_t body, s0sites::Site&)>& fn);
    // (#5739) Everything for the sidecar, after ForSave's steps. A bucket's refused or uncollected water is not in it.
    void Save(Saved& out);
    // Into a World with no region yet. Each region is built when the player is over it again, with its saved anchor, and
    // takes its water before its first update().
    void Restore(Saved in);
    uint64_t behind() const { return nBehind; } // frames with a tick due that did not run: worker busy or a build late
    uint64_t waited() const { return nWaited; } // (#6244) times the main thread blocked for a step in flight
    // (#6244) For a save that would rather not block: Step submits nothing until EndSaveHold (the water's time slows).
    // True while a step is still in flight.
    bool HoldForSave();
    void EndSaveHold() { held = false; }

    // Why Query has no answer at a point: no window of this body yet, or one that no longer covers the player; beyond the window; under the column's bed (S0 has no
    // layers there); else (walled, a dry window, under the floor or over the top).
    enum class Gap { NoWindow, Beyond, UnderBed, Other };
    Gap GapAt(const Planetoid& body, Vector3 local) const;
    // As s0spot's: false / kNotS0 where the old water decides.
    bool Query(const Planetoid& body, Vector3 local, s0spot::Sample& out) const;
    // (#6647) Query at localSample (the feet + 0.9 m, as before), with the velocity of the band feet..head over the
    // snapshot's cells when that point lies in a box column with cells; the column mean otherwise (no box, a
    // snapshot without detail, a cellar: its water has no current).
    bool BodyCurrent(const Planetoid& body, Vector3 localSample, Vector3 localFeet, Vector3 localHead, s0spot::Sample& out) const;
    // (#6031) WaterIn of the player's region's window; zero wherever Covering is false for this body. The point need not be in the window.
    Water Around(const Planetoid& body, Vector3 local, float radiusM) const;
    // (#6008) The river's section through `local`, along body-local `dir`: discharge, and the surface backM up and down the river
    // (s0snap::Section; heights as Sample's). False exactly where Query is
    bool River(const Planetoid& body, Vector3 local, Vector3 dir, float backM, s0snap::Section& out) const;
    // `who` names the taker or pourer across calls (a pump, an outlet, the bucket); see the top.
    int64_t Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm, uint64_t who);
    int64_t Pour(const Planetoid& body, Vector3 local, int64_t um, uint64_t who);
    int64_t Scoop(const Planetoid& body, Vector3 local, float reachM, int64_t um, uint64_t who); // kNotS0, kPending, 0 or um
    // (#6427) The water full buckets got that was not there to take, um, over the world's life (saved)
    int64_t toppedUpUm() const { return toppedUp; }
    // The last Scoop's answer found no bucket: takes its made-up part off the tally and returns it (0: none, or taken)
    int64_t DropTopUp();
    int64_t Tip(const Planetoid& body, Vector3 local, int64_t um, uint64_t who);                 // kNotS0, kPending, 0 or um
    // (#5854) The four above, on a body "S0 only" owns where no window stands at `local`: Pour and Tip book all of it at once
    // (s0early.h). Take and Scoop (#5991) get up to what is there (Scoop: um or 0, as above): in the 1 m columns within reachM, the
    // region's water, for a column it does not hold the source's generated water, with what is booked round it. Rivers and the
    // sea too: a far take gets no inflow, only a window brings more. In a built region no call waits: as in the window, a take
    // gives what was removed for `who` since its last call (the first gives 0) and a scoop is kPending; the water is removed
    // from the site at the next Step that finds no step in flight, never more than is there then. A save drops what is still
    // asked for. Where no region is built yet the take is booked and answered at once (the planet's generated water where no
    // region is at all). The reads and the asked amounts see a copy of the region as the last collected step left it.
    // No call builds a saved region or samples the source itself: a job does, and until it is done a take that needs it gets
    // 0 and a read sees no water (NaN). Wait() ends those jobs too.
    // FarLevel is that answer for the reads, on the same body and places. True: S0 knows the column at `local`, its bed and
    // surface in metres from the body's centre (surfR NaN: dry, or all there is is booked). False: the generated water answers.
    bool FarLevel(const Planetoid& body, Vector3 local, float& surfR, float& bedR);
    using Generated = int64_t (*)(const Planetoid&, Vector3 local, float reachM);
    Generated generated = GeneratedUm; // (tests put their own ground here)
    static bool GroundAt(const Planetoid& body, Vector3 local); // the drawn ground with edits is solid at body-local `local`
    bool (*solid)(const Planetoid&, Vector3 local) = GroundAt;  // (tests put their own ground here)
    const EarlyBook& earlyBook() const { return book; }
    // (#5854) A water source in the column under `local`, run as the natural springs (gSprings): each window tick rateM3s of new
    // water (Ledger::sourced) up to kSpringStandUm of water there, paused outside the window. One a `who`: adding again
    // replaces it, same handle. Acts, as RemoveSource, from the next step's ticks. Not saved. -1: no window over the column,
    // or a rate under one um a tick.
    int AddSource(const Planetoid& body, Vector3 local, float rateM3s, uint64_t who);
    bool RemoveSource(int handle); // false: no such source
    int SourceCount() const;       // those added, and the natural springs of the built regions
    // Tests: the water's clock this many times sim time (as Fluid::SetSpeed; 1: real time; 0: no ticks). A worker behind still slows it.
    void SetSpeed(int steps) { speed = steps >= 0 ? steps : 1; }
    // Terrain edits of region columns of the player's region (s0sites::Site::setColumns), at the next step.
    void SetColumns(const Planetoid& body, swe::RockOf what, const std::vector<swe::ColumnRock>& cols);
    // A stroke of this radius round body-local `local` changed the ground (see the top). Does nothing unless NetRole::Offline.
    void TerrainEdited(const Planetoid& body, Vector3 local, float radius);
    int waitingBlocks() const; // marked or in a batch, not yet sent (one in two batches counts twice)
    // (#6066) The terrain batches sent to a site, and the last one's columns.
    struct EditSends { int sends = 0, columns = 0; };
    EditSends editSends() const { return sent; }
    int64_t heldUm() const; // water outside the sites: queued, in flight, held for takers, refused and not handed back
    // (#6339) old-sim water removed over columns S0 already held (#6079): it went into no site. Not saved.
    int64_t oldCopyUm() const { return (int64_t)(oldCopy + 0.5); }

    View view() const;
    // Whether view()'s snapshots also hold the boxes' cells, the falling water, the drops and the drawn ground, for a drawer
    // (on unless switched off; the game asks only while something draws: SetDrawn). Takes effect at the next Step.
    void SetDetail(bool on) { detail = on; }
    // Where S0 stands in for the old water on `body`; false: nowhere (no window, or one with no water or past the player).
    bool Covering(const Planetoid& body, Cover& out) const;
    // The old sim's water to move in: columns covered now and not at the last call, and generated dry. Returns a function
    // (body-local point -> column key, with kOldCopy where S0 has a copy, -1: stays), usable on a worker; empty: nothing
    // new. tag names the region.
    std::function<int(Vector3)> NewColumns(const Planetoid& body, uint64_t& tag);
    // um of the old water into column `key` of region `tag`, at the next step (a kOldCopy key: dropped). Returns what was
    // taken on; the rest is the caller's to put back, now, and what the column then has no room for comes back from TakeRefused (with body and at).
    int64_t Receive(uint64_t tag, int key, double um, uint64_t body = 0, Vector3 at = {});
    std::vector<Refused> TakeRefused();
    // (#6224) Under S0 only: um the old water would refuse, into the early book. false: that water is the old sim's.
    bool BookRefused(uint64_t body, Vector3 at, double um);
    // (#5947) Water that left the window and nobody can hold: back into the column of `at` (body-local) on `body` at the
    // next step or save. false: no region has that column, nothing taken, the caller still owes it. Waits for the step.
    bool GiveBack(uint64_t body, Vector3 at, int64_t um);
    const s0sites::Site* site() const; // of the player's region; null: none, or a step is in flight (Wait first)
    int regions() const { return (int)all.size(); }
    bool making() const { return pend != nullptr; }

private:
    struct Own;     // a region: its runner, queued commands and buffers (s0world.cpp)
    struct Sim;     // what the runner owns: the site
    struct Command;
    struct EditBatch; // (#6066) one edit's blocks on their way through the jobs
    struct Shot;    // what a step publishes
    struct Result;  // what a command did
    struct Pending;
    struct Point { float x, y, z; }; // region columns east and north, metres above the floor

    static bool Place(const Own& r, Vector3 local, Point& out); // false: the other side of the planet
    // A region's water as a far call reads it: a built region's copy (own), else a saved region's site. Both null:
    // unreadable, or not loaded yet
    struct FarView {
        Own* own;
        const s0sites::Site* site;
        Anchor anchor;
        float floorRadius;
        int nx, ny;
    };
    // (#5991) A far take's disc: the columns a take of this reach at `local` sees, with their water. center: index of the view
    // the disc is laid out on; -1: none, no columns; -2: a column's generated water is on its way, nothing known
    struct FarCell { int view, i, j; int64_t um, surfUm; };
    int FarDisc(const std::vector<FarView>& views, Vector3 local, float reachM, std::vector<FarCell>& out) const;
    static bool Unreadable(const std::vector<FarView>& views, Vector3 local, float reachM);
    static bool Place(const Anchor& a, int nx, int ny, float floorRadius, Vector3 local, Point& out);
    // built or still in `kept`, of the regions a take of this reach at `local` can touch; the player's first
    std::vector<FarView> FarViews(const Planetoid& body, Vector3 local, float reachM);
    bool FarReady(const FarView& v, int i, int j) const; // its column answers without sampling the source
    // The column at `local`: 1: stored in a region. 0: not; with `generatedToo` the first region's generated one (um -1: no
    // region holds it, or it was not asked). -1: that one is on its way
    int FarColumn(const std::vector<FarView>& views, Vector3 local, int64_t& um, float& bedR, bool generatedToo,
                  int64_t* cellarUm = nullptr, // (#6427) the water in the column's cellar
                  std::array<float, 2>* roomR = nullptr) const; // and its {floor, ceiling} radii; {0, 0}: not known
    bool FarRoom(const Planetoid& body, Vector3 local, float bedR, float& floorR, float& ceilR) const; // (#6427)
    void LoadFar(const Planetoid& body, Stored& s); // (#5991) starts s.load, or takes what it made
    int64_t FarThere(const Planetoid& body, const std::vector<FarView>& views, Vector3 local, float reachM) const;
    int64_t BookedNear(const Planetoid& body, Vector3 local, float reachM) const; // signed
    int64_t BookedNear(uint64_t body, uint64_t netId, Vector3 local, float reachM) const;
    // (#5991) The far asks of every region with no step in flight, answered with real water from the sites into the hands
    void ServeFar();
    int64_t DrawFar(const std::vector<FarView>& views, const std::vector<FarCell>& cells, int64_t um);
    // the built region that holds `local`'s column, the player's first; null: none, the take is booked at once
    Own* FarOwner(const Planetoid& body, Vector3 local, Point& out) const;
    int64_t FarAsk(Own& r, const Point& p, Vector3 local, float reachM, int64_t wantUm, uint64_t who, bool scoop);
    bool Choose(const Planetoid& body, Vector3 local, float radius);
    void StartRegion(const Planetoid& body, Vector3 local, float radius);
    int Kept(const Planetoid& body, Vector3 local, float radius) const; // the saved region to build here; -1: none
    void Flush(const std::function<void(Own&, Sim&)>& fn);
    void Poll();
    static void Mark(Own& r, Vector3 local, float radius);
    static std::vector<swe::ColumnRock> PartColumns(const Planetoid& body, Own& r, int maxColumns);
    void ScanEdited(const Planetoid& body, const std::shared_ptr<const PlanetField>& field); // marked blocks to jobs
    void Submit(Own& r, int ticks);
    void CancelBucket(const Own* keep); // queued scoops and tips of every other region answer 0
    void Collect(Own& r, bool wait); // a finished step's snapshot and results
    void Settle(Own& r);
    void Results(Own& r, const std::vector<Result>& results);
    bool Books(const Planetoid& body, Vector3 local) const; // Owns, and no window stands at `local`
    int64_t BookTake(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm, bool bucket);
    void SendEarly(Own& r, const Planetoid& body); // what the window can take of the book, as commands
    EarlyBook book;
    int64_t toppedUp = 0, lastTopped = 0;
    // the player's region, if S0 answers at `local`
    Own* At(const Planetoid& body, Vector3 local, Point& out, bool pour = false) const; // pour: a dry window too
    // (#2089) PickPourColumn on r's snapshot: moves p, at `local`, to the column that takes a pour there. False: none does.
    bool PourAt(const Planetoid& body, const Own& r, Vector3 local, Point& p) const;

    Maker make;
    JobSystem* jobs;
    std::unique_ptr<JobSystem> own; // without jobs: the runner's; outlives `all`
    std::vector<std::unique_ptr<Own>> all;
    Own* cur = nullptr;
    bool detail = true;
    bool held = false; // HoldForSave
    uint64_t nBehind = 0, nWaited = 0;
    struct Added { int handle; uint64_t who; Own* region; };
    std::vector<Added> added; // (#5854) AddSource's
    int lastHandle = 0;
    int speed = 1;
    EditSends sent;
    std::vector<Refused> refused;
    double bookCarryUm = 0; // BookRefused's fraction of a um
    double oldCopy = 0;     // oldCopyUm
    Saved kept; // loaded and not built yet
    struct Stroke { uint64_t body; Vector3 at; float radius; };
    std::vector<Stroke> early; // strokes made while `pend` was building
    uint64_t handedTag = 0;  // the last NewColumns: its region and cover (0: nothing was covered)
    Cover handed;
    std::shared_ptr<Pending> pend;
    bool failed = false;
    uint64_t failedBody = 0;
    Vector3 failedAt{};
};

// (#5947) Asked by ForSave: hand what is owed to GiveBack and forget what it takes. The bucket's (terraintool.cpp).
inline void (*gOwedWater)(World&) = nullptr;

// Natural water springs under "S0 only" (below), where the old sim's Fluid::AddSource is refused. ambience.cpp says where they
// are (the places it registers the old sim's at). A spring runs while the window simulates its column: kSpringUmPerTick each
// window tick into that column, booked as Ledger::sourced, up to kSpringStandUm of water there. Outside the window it is
// paused: no water is made and none is owed.
inline constexpr float kSpringRateM3s = 0.06f;
constexpr int64_t kSpringUmPerTick = 1500;    // kSpringRateM3s over one 25 ms tick on a 1 m^2 column
constexpr int64_t kSpringStandUm = 1500000;   // the old spring's head: 1.2 m over its source, 0.3 m over the ground
inline int (*gSprings)(const Planetoid&, Vector3 local, float rangeM, std::vector<Vector3>& out) = nullptr;

// (#4176, #5854) "S0 only": on for a world whose switch (below) is S0, as a new single-player one is;
// RAYLIBGAME_WATER_S0_ONLY, then RAYLIBGAME_WATER_S0, override it (_ONLY=1 implies S0 on). On a planet with an S0 source,
// single player, the old water (kind 0) does not run, answer or take water; other fluids (lava, oil) stay in the old sim,
// and generated water keeps answering and being drawn beyond the window. No fallback: what S0 does not serve is missing,
// and counted here.
bool Only();
bool Owns(const Planetoid& body); // Only, single player, and PlanetMaker gives this body a source
inline bool gHosting = false;     // --host: the save loads before the role is Host, so main.cpp says it here
enum class Missing {
    Underwater, Cave, Current, Surface, Volume, Standing, Flow, Pressure, // queries nothing answered (Cave: under a bed)
    Take, Pour, Source,                                                   // calls the old water refused
    SavedUnits,                                                           // fill units of saved old water, dropped on load
    Count
};
void Miss(Missing what, long long n = 1); // any thread
long long Missed(Missing what);
void LogMissed(); // one line with every count, if one changed since the last

// ---- Game glue: the one World of the running world ----
constexpr int kPlanetRegion = 1024; // columns a side of a planet region (s0source)
Maker PlanetMaker();       // natural ground, lakes and rivers with the player's edits; an empty Job on a moon or the plane
void SetMaker(Maker make); // the planet's source; kept across Reset. Empty (the start): no S0 round the player
// The switch (#4176), saved with the world (gamesave.cpp, "water_s0"). kNewWorldS0 is what a new world gets: flipping it
// is turning S0 on. A save without the line has the old water. RAYLIBGAME_WATER_S0 overrides it (=1 on, =0 old water).
// Multiplayer is old water whatever the world says (Frame: single player only), so joiners get nothing on the wire.
// A new world made by a host (gHosting) gets the old water, so its save does not switch to S0 in single player.
inline constexpr bool kNewWorldS0 = true;
void SetWorldSetting(bool on); // the world in play: a new one (main.cpp), a loaded one (the save's extras)
// The switch of a world as it starts: one not read from a save gets `on`, a loaded one keeps its own
inline void StartWorldSetting(bool fromSave, bool on = kNewWorldS0) {
    if (!fromSave) SetWorldSetting(on && !gHosting);
}
bool WorldSetting();
bool Enabled();                // the override, else the world's setting
// (#6014) Whether S0's water and falls are drawn: on under S0, RAYLIBGAME_FALLS_DRAW=0 switches it off; with S0 off only
// RAYLIBGAME_FALLS_DRAW=1 draws (the test spot). S0 only always draws (#4176). Order: the env when set, a caller's SetDrawn, the default.
inline bool DrawOn(bool s0, bool only, bool callerSet = false) { return only || EnvFlagOr("RAYLIBGAME_FALLS_DRAW", s0 && !callerSet); }
bool CallerSet(); // SetDrawn was called and not cleared
inline bool DrawOn() { return DrawOn(Enabled(), Only(), CallerSet()); }
// (#6067) The menu rows that set it (New World's "Water", the Load page's "To old water") stay hidden until the go.
// RAYLIBGAME_S0_MENU=1 shows them (screenshots).
inline constexpr bool kS0MenuShown = false;
inline bool MenuShown() { return EnvFlagOr("RAYLIBGAME_S0_MENU", kS0MenuShown); }
// Once per frame after the frame's sim steps; body null: no ground near. Off without Enabled() or when not single player.
void Frame(const Planetoid* body, Vector3 local, double simS);
// Terrain strokes of `body` (AfterTerrainEdits calls it); till strokes change no ground. Nothing without a World.
void TerrainEdited(const Planetoid& body, const TerrainEdit* edits, size_t count);
bool HoldForSave(); // World::HoldForSave; false without a World
void EndSaveHold();
void Reset(); // the world goes (unload, load): every region and its water with it (not saved yet)
const World* Active(); // null: none
void SetDrawn(bool on); // something draws the window (off at the start): the old water under it is switched off
void SetShown(bool on); // the game's own pass (s0surface) marks it; which of the two counts: Drawn
void ClearDrawn();      // drops a caller's SetDrawn: not drawn, and the default applies again
bool Drawn();
bool CoverNow(const Planetoid& body, Cover& out); // false unless drawn and the World covers

// What the game asks: the test spot first, then the window.
bool Query(const Planetoid& body, Vector3 local, s0spot::Sample& out);
bool BodyCurrent(const Planetoid& body, Vector3 localSample, Vector3 localFeet, Vector3 localHead, s0spot::Sample& out); // asked at localSample, band feet..head, #6647
bool River(const Planetoid& body, Vector3 local, Vector3 dir, float backM, s0snap::Section& out); // the window only, not the test spot
World::Gap GapAt(const Planetoid& body, Vector3 local); // NoWindow without a World
// (#6031) The window's only (World::Around; not the test spot's). Zero / false without a World or where it does not cover the body. WaterNear: m^3;
// AnyWaterNear: more than minM3 of it, as Fluid::AnyWaterNear (but S0's water alone). Main thread. Cost: WaterIn's.
Water Around(const Planetoid& body, Vector3 local, float radiusM);
float WaterNear(const Planetoid& body, Vector3 local, float radiusM);
bool AnyWaterNear(const Planetoid& body, Vector3 local, float radiusM, float minM3);
bool NoWindow(const Planetoid& body, Vector3 local);    // (#5854) NoWindow or Beyond: the generated water answers
// World::FarLevel; false without a World, and off the thread that steps it (the map's jobs still show the generated water)
bool FarLevel(const Planetoid& body, Vector3 local, float& surfR, float& bedR);
bool FarLevel(uint64_t bodyId, Vector3 local, float& surfR, float& bedR);
// The spot answers at once; the window as World's (`who`, kPending).
int64_t Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm, uint64_t who);
int64_t Pour(const Planetoid& body, Vector3 local, int64_t um, uint64_t who);
int64_t Scoop(const Planetoid& body, Vector3 local, float reachM, int64_t um, uint64_t who); // um or 0 (BucketLeastUm)
int64_t DropTopUp();                                                                         // World's
int64_t Tip(const Planetoid& body, Vector3 local, int64_t um, uint64_t who);                 // all or nothing
void Wait(); // World::Wait
int AddSource(const Planetoid& body, Vector3 local, float rateM3s, uint64_t who); // World's; -1 without a World
bool RemoveSource(int handle);
int SourceCount();
void SetSpeed(int steps); // World's; nothing without a World, and Reset drops it
void ForSave(const std::function<void(uint64_t body, s0sites::Site&)>& fn); // World::ForSave
bool Underwater(Scene& world, Vector3 renderPoint); // false too when the point is not S0's

} // namespace s0world

#endif
