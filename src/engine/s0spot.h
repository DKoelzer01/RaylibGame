#ifndef S0SPOT_H
#define S0SPOT_H

// (#5655 step 3) S0 water at one test spot, wired into the game: owns the swe::Hybrid of one box of columns, steps it on
// the sim clock, publishes a snapshot per tick (s0snapshot.h) and answers "where is the water" from that snapshot, so
// swimming, current, breath and drawing see ONE water level. Behind RAYLIBGAME_WATER_S0 (default off), single player;
// inside the box only. Not saved: the spot refills on load. Old water (Fluid) is not switched off here; its answers are
// not consulted inside the box.
// Box frame as s0snapshot.h: column (i, j), i east, j north, heights in metres above the box floor.

#include "s0snapshot.h"
#include "swe_tier.h"

#include <raylib.h>
#include <cstdint>
#include <memory>
#include <vector>

class JobSystem;
class Planetoid;
class Scene;

namespace s0spot {

// What the terrain gives for one box (s0terrain::Spot's fields that the water needs).
struct Inputs {
    float radius = 0;            // the planet's: box metres are radius * (offset along east, north) / (along up)
    float floorRadius = 0;       // the box floor's distance from the body's centre, at the box centre
    Vector3 east{}, north{}, up{}; // body-local axes at the box centre
    swe::Terrain3 rock;          // gives nx, ny (multiples of 16), nz
    std::vector<int64_t> bedUm;  // nx * ny, the true bed, um above the floor
    std::vector<int32_t> lakeUm; // nx * ny, starting depth over the true bed
    std::vector<int64_t> sourceMm3s; // nx * ny
    swe::Edge edge[4] = { swe::Edge::Wall, swe::Edge::Wall, swe::Edge::Wall, swe::Edge::Wall };
    int edgeSlopeE6[4] = { 0, 0, 0, 0 };
};

struct Sample {
    bool underwater = false; // the point is below the surface and not below the bed
    float surfM = 0, bedM = 0, heightM = 0; // above the box floor; surfM is NaN when the column is dry
    Vector3 velocity{};      // body-local m/s (zero unless underwater)
};

// More than this many ticks owed in one frame are dropped: a slow S0 gives slow water, never a hang.
constexpr int kMaxTicksPerFrame = 2;

class Spot {
public:
    explicit Spot(Inputs in, JobSystem* js = nullptr);
    void Tick(); // one 25 ms S0 tick, then publish
    // simS seconds of sim time passed: runs the ticks owed, at most kMaxTicksPerFrame; returns how many ran
    int Advance(double simS);
    // false: local is not over the box (or under its floor), and the caller's own water answers
    bool At(Vector3 local, Sample& out) const;
    const s0snap::Snapshot& snapshot() const { return snap; }
    const s0snap::Snapshot& previous() const { return prev; } // the tick before, for drawing to blend
    const Inputs& inputs() const { return in; }
    const swe::Hybrid& water() const { return *h; }

private:
    void Publish();
    Inputs in;
    std::unique_ptr<swe::Hybrid> h;
    s0snap::Snapshot snap, prev;
    double owedS = 0;
};

// ---- Game glue: the one spot of the running world ----
bool Enabled(); // RAYLIBGAME_WATER_S0, read once
// Once per frame with the sim time the frame stepped (0 while paused): builds the spot on first use, then steps it.
void Frame(Scene& world, double simS);
void Reset(); // the world goes (unload, load)
void Install(std::unique_ptr<Spot> spot, uint64_t bodyId); // Frame's own; tests
const Spot* Active();                                      // null: none (drawing reads its snapshots)
// local is body-local on body. False: not S0's (switch off, other body, outside the box).
bool Query(const Planetoid& body, Vector3 local, Sample& out);
bool Underwater(Scene& world, Vector3 renderPoint); // false too when the point is not S0's

} // namespace s0spot

#endif
