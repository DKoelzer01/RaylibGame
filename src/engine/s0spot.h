#ifndef S0SPOT_H
#define S0SPOT_H

// (#5655 step 3) S0 water at one test spot, wired into the game: owns the swe::Hybrid of one box of columns, steps it on
// the sim clock, publishes a snapshot per tick (s0snapshot.h) and answers "where is the water" from that snapshot, so
// swimming, current, breath and drawing see ONE water level. Behind RAYLIBGAME_WATER_S0_SPOT (default off), single player;
// inside the box only. The water is not saved: the spot refills on load. Its rock comes back with the terrain (#5863): the
// build reads the edits LoadWorldSave has attached. Old water (Fluid) is not switched off here; its answers are not
// consulted inside the box.
// Box frame as s0snapshot.h: column (i, j), i east, j north, heights in metres above the box floor.

#include "s0snapshot.h"
#include "swe_tier.h"

#include <raylib.h>
#include <atomic>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>

class JobSystem;
class Planetoid;
class Scene;
struct TerrainEdit;

namespace s0spot {

// What the terrain gives for one box: s0terrain::Spot's fields that the water needs (the switch is s0terrain::Enabled()).
struct Inputs {
    float radius = 0;            // the planet's: box metres are radius * (offset along east, north) / (along up)
    float floorRadius = 0;       // the box floor's distance from the body's centre, at the box centre
    Vector3 east{}, north{}, up{}; // body-local axes at the box centre
    swe::Terrain3 rock;          // gives nx, ny (multiples of 16), nz
    std::vector<int64_t> bedUm;  // nx * ny, the true bed, um above the floor (the solver keeps SnapBedUm of it)
    std::vector<int64_t> groundUm; // nx * ny, the drawn ground (drawing only); empty: the solver's beds
    std::vector<int32_t> lakeUm; // nx * ny, starting depth over the true bed
    std::vector<int64_t> sourceMm3s; // nx * ny
    swe::Edge edge[4] = { swe::Edge::Wall, swe::Edge::Wall, swe::Edge::Wall, swe::Edge::Wall };
    int edgeSlopeE6[4] = { 0, 0, 0, 0 };
    swe::TierConfig tier{};        // the tiers' limits; tests lower them
};

struct Sample {
    bool underwater = false; // the point is below the surface and not below the bed
    bool cellar = false; // (#6647) answered by a dug cellar under the column: its water has no current
    float surfM = 0, bedM = 0, heightM = 0; // above the box floor; surfM is NaN when the column is dry
    Vector3 velocity{};      // body-local m/s (zero unless underwater)
};

// More than this many ticks owed in one frame are dropped: a slow S0 gives slow water, never a hang.
constexpr int kMaxTicksPerFrame = 2;

constexpr int64_t kUmPerM3 = 1'000'000; // take and pour count column um: 1 m columns, so 1 um = 1 mL
constexpr int64_t kNotS0 = -1;          // the old water decides this point: the caller calls Fluid:: as before

// (#6033) Which faces were listed by the last call, so that a trickle goes on and off at different flows. View state of
// the publisher, one per stream of snapshots; never saved or hashed. Empty: nothing was on.
struct TrickleBand {
    std::vector<uint8_t> on; // per column, bit s0snap::Face
    int nx = 0, ny = 0, originX = 0, originY = 0;
};

// Appends s.drop and s.trickle from the columns of s (g: the faces between two 2D columns; not read for others). band
// null: a trickle needs the on flow. originX, originY: column (0, 0) of s, in a frame that stays when the window moves.
void ListDrops(const swe::Grid* g, s0snap::Snapshot& s, TrickleBand* band, int originX = 0, int originY = 0);

// The snapshot of a whole Hybrid, nz cells up from its floor (also s0world's). Fills `out` in place, so a buffer used
// again keeps its memory. detail false: the columns only, the same as with detail; the boxes keep their place and size
// (Column::box) but no cells, and there is no air, drop or trickle: for a snapshot nothing draws. band, originX, originY:
// ListDrops.
void FillSnapshot(const swe::Hybrid& water, int nz, s0snap::Snapshot& out, bool detail = true,
                  TrickleBand* band = nullptr, int originX = 0, int originY = 0);
// The columns a take at (x, y) in columns, z metres above the floor, empties, nearest first, ties by (j, i), and what each
// can give: those with their middle within reachM whose bed is under z + reachM, water over z - reachM only.
// below(i, j): a column's water counted under its floor and how far its true bed lies under it; none: neither.
struct Reachable { float d2; int j, i; int64_t um; };
void ReachColumns(const swe::Hybrid& water, float x, float y, float z, float reachM, float cellM, std::vector<Reachable>& out,
                  const std::function<std::pair<int64_t, int64_t>(int, int)>& below = nullptr);

class Spot {
public:
    explicit Spot(Inputs in, JobSystem* js = nullptr);
    void Tick(); // one 25 ms S0 tick, then publish
    // simS seconds of sim time passed: runs the ticks owed, at most kMaxTicksPerFrame; returns how many ran. beforeTick runs
    // ahead of each of them.
    int Advance(double simS, const std::function<void()>& beforeTick = {});
    // false: local is not over the box (or under its floor), and the caller's own water answers
    bool At(Vector3 local, Sample& out) const;
    // (#6647) Asked at localSample (the feet + 0.9 m, as before), with the velocity of the band feet..head over the
    // snapshot's cells when that point lies in a box column with cells; At's column mean otherwise. False exactly
    // where At at localSample is.
    bool BodyCurrent(Vector3 localSample, Vector3 localFeet, Vector3 localHead, Sample& out) const;
    // the glue's Take, Takeable and Pour below for this box; kNotS0 where At is false
    int64_t Take(Vector3 local, float reachM, int64_t wantUm);
    int64_t Takeable(Vector3 local, float reachM) const;
    int64_t Pour(Vector3 local, int64_t um);
    // the glue's SetColumns and ColumnAt below for this box
    swe::ColumnsDone SetColumns(swe::RockOf what, const std::vector<swe::ColumnRock>& cols);
    bool ColumnAt(Vector3 local, int& i, int& j, int64_t& zUm) const;
    bool PointAt(Vector3 local, int64_t& xUm, int64_t& yUm, int64_t& zUm) const; // (#6092) s0parts::Ground::point: past the box's sides too
    // the columns (j * nx + i) with their middle within reachM of local, seen along up; none when the sphere is wholly
    // over the box's top or under its floor
    void ColumnsNear(Vector3 local, float reachM, std::vector<int>& out) const;
    Vector3 ColumnDir(int i, int j) const; // body-local unit direction of the column's middle
    const s0snap::Snapshot& snapshot() const { return snap; }
    const s0snap::Snapshot& previous() const { return prev; } // the tick before, for drawing to blend
    const Inputs& inputs() const { return in; }
    const swe::Hybrid& water() const { return *h; }
    // what the constructor's parts took, ms: the Hybrid, the starting water, evaluate, the first snapshot
    struct BuildMs { double hybrid = 0, fill = 0, evaluate = 0, publish = 0; };
    const BuildMs& buildMs() const { return ms; }

private:
    // local in columns (x, y; the column is their whole part) and metres above the floor; false: not over the box
    bool Place(Vector3 local, float& x, float& y, float& z) const;
    // the columns Take empties, in its order, and what each can give; false: not over the box
    bool Reach(Vector3 local, float reachM, std::vector<Reachable>& out) const;
    void Publish();
    Inputs in;
    std::unique_ptr<swe::Hybrid> h;
    swe::RockColumns ground; // as built
    swe::RockEdits edits;    // and what changed since
    s0snap::Snapshot snap, prev;
    TrickleBand band;
    double owedS = 0;
    BuildMs ms;
};

// (#6066) One edit's columns, scanned by any number of threads. scan(k) gives column k of `columns`; it runs on any of
// them, so it must own, unchanging, all it reads. Hold the batch by shared_ptr in every job.
class ScanBatch {
public:
    ScanBatch(std::vector<int> columns, int nx, std::function<swe::ColumnRock(int)> scan);
    void Run(); // scans what nobody has taken yet
    // Every column, in the order given: scans what is left and waits for the rest. Once, from one thread.
    std::vector<swe::ColumnRock> Take();
    size_t size() const { return q.size(); }

private:
    const std::vector<int> q;
    const int nx;
    const std::function<swe::ColumnRock(int)> scan;
    std::vector<swe::ColumnRock> out;
    std::atomic<size_t> next{ 0 }, done{ 0 };
};

// ---- Game glue: the one spot of the running world ----
// Once per frame with the sim time the frame stepped (0 while paused): on first use starts the spot's build on a worker
// (the old water answers until the finished spot is swapped in), then steps it.
void Frame(Scene& world, double simS);
void Step(Scene& world, double simS); // Frame's own; tests: Frame's part after Poll()
void Reset(); // the world goes (unload, load); a build still running is dropped
void Install(std::unique_ptr<Spot> spot, uint64_t bodyId); // Poll's own; tests
// Builds a spot on js. make runs on a worker and must own all it reads; null with why: there is none.
using Maker = std::function<std::unique_ptr<Spot>(std::string& why)>;
void StartBuild(uint64_t bodyId, Maker make, JobSystem& js); // Frame's own; tests
void Poll(); // main thread: swaps a finished build in (Frame's own; tests)
bool Building(); // a build is on its way
const Spot* Active();                                      // null: none (drawing reads its snapshots)
// local is body-local on body. False: not S0's (switch off, other body, outside the box).
bool Query(const Planetoid& body, Vector3 local, Sample& out);
bool BodyCurrent(const Planetoid& body, Vector3 localSample, Vector3 localFeet, Vector3 localHead, Sample& out); // asked at localSample, band feet..head, #6647
// Water only, main thread, applied at once (Query sees it after the next tick), mass exact. Take and Pour return the um moved. All
// three give kNotS0 exactly where Query is false (and when hosting or joined).
// Take: at most wantUm from the columns with their middle within reachM of local (level distance), nearest first, ties by
// (j, i); a column gives only water higher than reachM under local, and only if its bed is less than reachM over it.
// Takeable: what Take could remove now with no limit on wantUm; removes nothing.
// Pour: into the column under local, onto its water or bed; less than um (0: rock) when it is full to its roof or the box's top.
int64_t Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm);
int64_t Takeable(const Planetoid& body, Vector3 local, float reachM);
int64_t Pour(const Planetoid& body, Vector3 local, int64_t um);
// (#5863) These columns' rock is now this: swe::Hybrid::setColumns (swe_tier.h) for the spot's box, columns and heights in the box
// frame (ColumnAt). Main thread, applied at once, water volume exact; seen by Query after the next tick.
// Ground: the whole ground of each column after a terrain edit; its height as given (before SnapBedUm) is the drawn
// ground from then on (inputs().groundUm, unless that is empty). Parts: everything solid that stands or hangs in the column
// now, placed parts only (an empty list: none left). Neither call needs to know what the other said.
// Nothing happens without a spot on this body (or when hosting or joined), and for columns outside the box. Not saved, and
// a build under way does not hear of it: it reads the terrain of its start.
swe::ColumnsDone SetColumns(const Planetoid& body, swe::RockOf what, const std::vector<swe::ColumnRock>& cols);
// The box's column over a body-local point and the point's height over the box floor, um. False: not over the box.
bool ColumnAt(const Planetoid& body, Vector3 local, int& i, int& j, int64_t& zUm);
// (#5863, #6066) Terrain edits reach the water here. TerrainEdited only notes the strokes (AfterTerrainEdits calls it);
// SendEditedColumns, which Frame calls ahead of each tick, gives the columns they can have changed to jobs on js (null:
// WorldJobs()) as a ScanBatch over the body's edits of that moment, and kEditTicks ticks later hands the whole batch to
// one SetColumns, waiting for the scan if it must. The tick follows from the calls alone, never from the jobs' timing.
// The columns a send left shut are sent again after kShutRetryTicks, the wait doubling, kShutRetries times; then not
// until another stroke there. Without a spot or a build on this body, nothing.
constexpr int kEditTicks = 8; // 0.2 s: the jobs' time to scan (about 0.1 ms a column, -O1)
constexpr int kShutRetryTicks = 40;
constexpr int kShutRetries = 5;
struct SendStats { int columns = 0; double waitMs = 0, setMs = 0; }; // the last send; waitMs: this thread's scans and wait
SendStats LastSend();
void TerrainEdited(const Planetoid& body, const TerrainEdit* edits, size_t count);
swe::ColumnsDone SendEditedColumns(const Planetoid& body, JobSystem* js = nullptr);
int WaitingColumns(); // scanning or scanned, not yet sent (one in two batches counts twice)
// (#5863) Placed blocks and parts reach the water here (s0parts::Tracker): Step's per-tick callback calls it. A call reads at most
// kPartCellsPerTick changed cells (a section whole) and sends at most kPartColumnsPerTick columns.
constexpr int kPartCellsPerTick = 2000;
constexpr int kPartColumnsPerTick = 8;
swe::ColumnsDone SendParts(const Planetoid& body);
bool Underwater(Scene& world, Vector3 renderPoint); // false too when the point is not S0's

#ifdef RAYLIBGAME_UNIT_TESTS
Inputs TestSpotInputs(); // the test spot's Inputs (s0spot.cpp's TestInputs), for tests in other files
#endif

} // namespace s0spot

#endif
