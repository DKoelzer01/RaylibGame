#ifndef S0WORLD_H
#define S0WORLD_H

// (#4176 S0 slice 10, #5655) S0 water round the player in the running game: the glue over s0sites::Site. It picks the region
// the player is in (or makes one, on a job), moves the site's window with the player, ticks it on the sim clock (capped),
// publishes a snapshot per tick and answers underwater / current / take / pour from the window. Behind
// RAYLIBGAME_WATER_S0, single player (NetRole::Offline).
//
// The old water answers (queries false, take/pour kNotS0) wherever S0 does not: no source for the planet, the first
// window of a region not built yet, the player moved past the window (fast travel), a column outside the window or walled,
// a window with no water, under the region's floor or over its top.
//
// The old water under the window: only once something draws S0's window (SetDrawn; without it the old water stays as it
// is, or the ground would look dry), and only while S0 answers (CoverNow). Then:
// - its surface is not drawn over the window's columns (water.fs s0Win), from the frame the window is in until the frame
//   it is dropped (the player out of it, another body, Reset);
// - plain water the old sim holds where the window's generated water is dry (poured, sprung, flooded) is moved into the
//   window, once, as a column is covered (Fluid::HandOver);
// - generated water (and the old sim's cells over a column that is generated wet) stays in the old sim, hidden: S0 holds its
//   own copy, and the old one is what shows again when the window is dropped. Water moved in stays in the region's store.
//
// The test spot (s0spot) answers first; the free functions below ask it, then the window.
//
// The ground and water come from a s0sites::ColumnSource. The game has none yet, so without SetMaker nothing changes.
// To plug the planet source in (once, at start-up):
//
//   s0world::SetMaker([](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
//       auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);   // main thread: take what the job reads
//       return [pf, edits = body.edits, a](s0world::Region& out, std::string& why) { // worker: owns all it reads
//           ... out.source = std::make_shared<PlanetSource>(pf, edits, a, ...); out.cfg = ...; out.floorRadius = ...;
//           return true;
//       };
//   });
//
// Region frame: column (i, j), i east, j north, has its middle on the body-local direction of
//   up * radius + east * (i + 0.5 - regionNx / 2) + north * (j + 0.5 - regionNy / 2)
// and Column::bedUm and the layers count from floorRadius (metres from the body's centre).

#include "s0sites.h"
#include "s0spot.h"

#include <raylib.h>
#include <cstdint>
#include <functional>
#include <memory>
#include <set>
#include <string>
#include <vector>

class JobSystem;
class Planetoid;
class Scene;

namespace s0world {

constexpr int kMaxTicksPerFrame = s0spot::kMaxTicksPerFrame;
constexpr float kCeilingM = 1000.0f;  // over the planet's highest ground: no new window up there
constexpr float kRetryM = 500.0f;     // a region that could not be made is tried again this far from there

struct Anchor { // the tangent frame of a new region, at the player
    Vector3 up{}, east{}, north{}; // body-local unit vectors
    float radius = 0;              // the planet's (sea level), m
};
struct Region {
    std::shared_ptr<const s0sites::ColumnSource> source;
    s0sites::Config cfg;
    float floorRadius = 0;
};
using Job = std::function<bool(Region&, std::string& why)>;       // runs on a worker; false: no S0 here
using Maker = std::function<Job(const Planetoid&, const Anchor&)>; // main thread; an empty Job: no S0 here
Anchor AnchorAt(Vector3 local, float radius);

// The newest window as s0snapshot.h lays it out: its column (0, 0) is region column (originX, originY).
struct View {
    const s0snap::Snapshot* now = nullptr;  // null: no window yet
    const s0snap::Snapshot* prev = nullptr; // the tick before, same origin, for drawing to blend
    int originX = 0, originY = 0;
    Anchor anchor;
    int regionNx = 0, regionNy = 0;
    float floorRadius = 0;
};

// Where S0 stands in for the old water: region columns [x0, x1) x [y0, y1) of the window, less its outer ring (which may
// be walled), from the floor to layers metres over it. A drawer of the window draws exactly these columns.
struct Cover {
    Anchor anchor;
    float floorRadius = 0;
    int layers = 0, regionNx = 0, regionNy = 0;
    int x0 = 0, y0 = 0, x1 = 0, y1 = 0;
};

// All regions of one world. Every region keeps its site (store and last window); only the player's one is moved and ticked.
class World {
public:
    explicit World(Maker make, JobSystem* js = nullptr); // without a job system everything runs inside Step
    ~World();

    // Once per frame: the player at body-local `local` on `body`, simS seconds of sim time passed. Returns the ticks run,
    // at most kMaxTicksPerFrame (the rest of a late frame is dropped). Does nothing unless NetRole::Offline.
    int Step(const Planetoid& body, Vector3 local, double simS);

    // As s0spot's: false / kNotS0 where the old water decides.
    bool Query(const Planetoid& body, Vector3 local, s0spot::Sample& out) const;
    int64_t Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm);
    int64_t Takeable(const Planetoid& body, Vector3 local, float reachM) const;
    int64_t Pour(const Planetoid& body, Vector3 local, int64_t um);

    View view() const;
    // Whether view()'s snapshots also hold the boxes' cells, the falling water and the drops, for a drawer (on unless
    // switched off; the game asks only while something draws: SetDrawn). Takes effect at the next Step.
    void SetDetail(bool on) { detail = on; }
    // Where S0 stands in for the old water on `body`; false: nowhere (no window, or one with no water or past the player).
    bool Covering(const Planetoid& body, Cover& out) const;
    // The old sim's water to move in: columns covered now and not at the last call, and generated dry. Returns a function
    // (body-local point -> column key, -1: stays), usable on a worker; empty: nothing new. tag names the region.
    std::function<int(Vector3)> NewColumns(const Planetoid& body, uint64_t& tag);
    // um of the old water into column `key` of region `tag`. Returns what went in; the rest is the caller's to put back.
    int64_t Receive(uint64_t tag, int key, double um);
    const s0sites::Site* site() const; // of the player's region; null: none
    int regions() const { return (int)all.size(); }
    bool making() const { return pend != nullptr; }

private:
    struct Own {
        uint64_t body = 0;
        Anchor anchor;
        float floorRadius = 0;
        s0sites::Config cfg;
        std::shared_ptr<const s0sites::ColumnSource> source;
        std::unique_ptr<s0sites::Site> site;
        s0snap::Snapshot snap, prev;
        std::set<uint32_t> wetTiles; // 16 x 16 columns that ever had water: a drained lake stays S0's, and dry
        const swe::Hybrid* seen = nullptr; // the window the snapshot is of
        int seenX = 0, seenY = 0;
        uint64_t tag = 0;
        double carryUm = 0; // fraction of a um of the old water not yet poured
        bool s0 = false;     // the window has water
        bool covered = false; // and covers the player
        bool detailed = true; // the snapshots are filled with detail
        double owedS = 0;
    };
    struct Pending;
    struct Point { float x, y, z; }; // region columns east and north, metres above the floor

    static bool Place(const Own& r, Vector3 local, Point& out); // false: the other side of the planet
    bool Choose(const Planetoid& body, Vector3 local, float radius);
    void StartRegion(const Planetoid& body, Vector3 local, float radius);
    void Poll();
    void Swapped(Own& r);
    void Publish(Own& r);
    void Refill(Own& r); // both snapshots anew from the window as it stands
    // the player's region, if S0 answers at `local`; out in window columns
    Own* At(const Planetoid& body, Vector3 local, Point& out) const;

    Maker make;
    JobSystem* jobs;
    std::vector<std::unique_ptr<Own>> all;
    Own* cur = nullptr;
    bool detail = true;
    uint64_t handedTag = 0;  // the last NewColumns: its region and cover (0: nothing was covered)
    Cover handed;
    std::shared_ptr<Pending> pend;
    bool failed = false;
    uint64_t failedBody = 0;
    Vector3 failedAt{};
};

// ---- Game glue: the one World of the running world ----
void SetMaker(Maker make); // the planet's source; kept across Reset. Empty (the start): no S0 round the player
// Once per frame after the frame's sim steps; body null: no ground near. Off without RAYLIBGAME_WATER_S0 or when not single player.
void Frame(const Planetoid* body, Vector3 local, double simS);
void Reset(); // the world goes (unload, load): every region and its water with it (not saved yet)
const World* Active(); // null: none
void SetDrawn(bool on); // something draws the window (off at the start): the old water under it is switched off
bool CoverNow(const Planetoid& body, Cover& out); // false unless drawn and the World covers

// What the game asks: the test spot first, then the window.
bool Query(const Planetoid& body, Vector3 local, s0spot::Sample& out);
int64_t Take(const Planetoid& body, Vector3 local, float reachM, int64_t wantUm);
int64_t Takeable(const Planetoid& body, Vector3 local, float reachM);
int64_t Pour(const Planetoid& body, Vector3 local, int64_t um);
bool Underwater(Scene& world, Vector3 renderPoint); // false too when the point is not S0's

} // namespace s0world

#endif
