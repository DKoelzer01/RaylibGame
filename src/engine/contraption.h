#ifndef CONTRAPTION_H
#define CONTRAPTION_H

// (#3839) Contraption assembly core, slice (a): a piston drive lifts the parts in front of it into a moving plot (a vehicle
// body with an EmptyField), carries them 1 m along its facing and places them back under their old part indices. The registry
// here, keyed (source body netId, plot id, drive part), owns the record. Progress is an integer advanced once per sim tick.
// Offline only until slice (c): no net message.
// Slice (b): a bearing is the second drive, a consumer in the rotation network with one shaft port on its back. It turns the
// parts in front of it at its shaft's signed speed (6 degrees a second per RPM, up to 256), loads it 4 SU per RPM whether or not
// it carries anything and, when the shaft stops, settles
// to the nearest quarter turn and places them back there, turned (Create's mechanical bearing, "place always").
// (#5665) The piston is a consumer too, with a shaft through two sides (across its facing), 4 SU per RPM. It moves at RPM / 512 m
// per 1/20 s (capped at 0.49 m), extending or retracting by the shaft's direction; a stopped shaft settles the load to the
// nearest cell and places it (Create's mechanical piston, "place always").

#include <cstdint>
#include <cstdio>
#include <functional>
#include <initializer_list>
#include <string>
#include <vector>

class Planetoid;
class Plot;
class PlotSet;
class Scene;

// (#3839) The part indices connected to `anchor`, sorted ascending; `anchor` is in the result when it
// is live (in range, not removed) and is always expanded. Two parts connect when a cell of one is
// face-adjacent to a cell of the other across a face perpendicular to one of the plot axes in `axes`
// (0 = x, 1 = y, 2 = z; both signs). A neighbour is entered only when every cell of its
// Plot::Footprint is full (CellShape::full); a part that is not full (a turning shaft, a slab, a
// ladder) or removed (PartType::Count) stops the walk, as does part `never`. A dead anchor gives an empty result.
// Breadth-first over pl.partAt(); each part is visited at most once.
std::vector<int> ConnectedParts(const Plot& pl, int anchor, std::initializer_list<int> axes, int never = -1);

constexpr int kContraptionUnit = 1024;       // progress units per plot cell
constexpr int kPistonStroke = 2 * kContraptionUnit; // a piston's travel: 1 m
constexpr int kPistonMilliPerUnit = 750;     // (#5665) shaft milli-RPM that move a piston 1 unit a sim tick: 1 RPM = 20/512 m/s
constexpr int kPistonMaxMilli = 250880;      // (#5665) fastest travel, 0.49 m per 1/20 s (9.8 m/s), as the shaft speed giving it
constexpr int kPistonSettleStep = kContraptionUnit / 24; // a stopped piston covers at most half a cell in 12 ticks (0.2 s)
constexpr int kContraptionMaxParts = 512;
// A bearing's progress is its angle in ten-thousandths of a degree, so one 60 Hz sim tick at 1 milli-RPM is exactly 1 unit.
constexpr int kQuarterTurn = 900000;
constexpr int kFullTurn = 4 * kQuarterTurn;
constexpr int kContraptionMaxRpm = 256;        // the drive's own limit, not the network's (#5636 may raise shafts)
constexpr int kBearingSettleStep = kQuarterTurn / 24; // a stopped bearing covers at most half a quarter in 12 ticks (0.2 s)
constexpr int kBearingLoadGrace = 60;          // ticks a loaded turn (bearing or moving piston) waits for its shaft to report before a stop counts
constexpr float kBearingSubstep = 0.2f;        // metres of arc at the farthest cell between two collision checks
constexpr int kBearingSampleBudget = 2048;     // cells x substeps a tick (at least one substep): a bigger, faster body turns slower
constexpr int kPistonRetryTicks = 15; // a refused or blocked lift is tried again this many sim ticks later (4 a second)

// (#3839) What the drive would lift with the piston `progress` units out: the parts connected to the cell in front of it
// (1 + progress / 1024 cells along a piston's facing; the next cell for a bearing), all three axes, never through the drive. False with the reason in `why`
// when there is nothing there or something in the walk must not be moved.
bool Contraption_BodyParts(const Plot& pl, uint64_t netId, int drive, int progress, std::vector<int>& out, const char** why = nullptr);

enum ContraptionState : int { kContraptionIdle = 0, kContraptionExtending = 1, kContraptionRetracting = 2, kContraptionTurning = 3 };

// (#3839) One registered drive and, while it moves, the body it carries.
struct Contraption {
    uint32_t plotId = 0;    // Plot::id the drive stands on
    uint64_t netId = 0;     // the owning body's Planetoid::netId: plot ids repeat across bodies
    int anchor = -1;        // the drive's part index in that plot
    std::vector<int> parts; // while moving: the lifted part indices, ascending; empty at rest
    int axis = 1;           // push or turn axis (0=x, 1=y, 2=z)
    int dir = 1;            // sign along axis, from the orientation
    int state = kContraptionIdle;
    int progress = 0;       // piston: distance from retracted, 0..kPistonStroke; bearing: angle since the lift, 0..kFullTurn - 1
    int team = 0;           // (slice c) claims
    uint64_t vehicleNetId = 0; // while moving: the body carrying the parts
    const char* said = nullptr; // runtime only: the last refusal told to the player
    int wait = 0;               // runtime only: ticks until a refused lift is tried again
    int settle = 0;             // runtime only: a stopped drive that was blocked settles this way (-1 or 1); a load re-derives it
    int barred = 0;             // runtime only, with `settle`: the progress it was blocked at on the other side
    int from = 0;               // (#5665) a moving piston's progress when it lifted the load: a whole number of cells
    int carry = 0;              // runtime only: (#5665) milli-RPM not yet turned into a piston's travel
    double Extension() const { return progress * 0.5 / kContraptionUnit; } // metres (a piston's)
};

// (#3839) Register the piston or bearing at `anchor` as a drive. False, with the reason in `why`, when what stands in front of it
// cannot be moved. Registering an already registered drive returns it.
bool Contraption_Assemble(Plot& pl, uint64_t netId, int anchor, Contraption& out, const char** why = nullptr);
// (#3839) Drop an idle, retracted drive's record. False when there is none, it is moving or it is extended (releasing it
// there would strand the load).
bool Contraption_Disassemble(Plot& pl, Contraption& c);
const Contraption* Contraption_Find(uint64_t netId, uint32_t plotId, int anchor);
const std::vector<Contraption>& Contraption_All(); // in key order (netId, plot, drive)
void Contraption_Reset();                          // a new world or load
// (#3839) One sim tick: every drive in key order lifts, moves (stopping while something is in the way: terrain, parts,
// other bodies, the player) or lands. Main thread only.
void Contraption_UpdateWorld(Scene& world);
// (#3839) Every lifted body put where its parent has turned to. Main calls it each sim step once the bodies and stations
// have moved, before the player or a drive looks at them.
void Contraption_Pose(Scene& world);
// (#3839) Offline only until slice (c): while hosting or joined, put every lifted body back where it was lifted, without
// moving it (a body whose cells were filled meanwhile stays lifted and is retried). Nothing otherwise. The host calls it
// before a joining client is sent anything; UpdateWorld and a load call it too.
void Contraption_PutBack(Scene& world);
// (#5426) Set by a host. A load put back while `watched` says a client holds the world without it goes on the end of the
// part list, where the clients' copies will place it too (a plot edit carries no index), and `restored` tells them.
inline std::function<bool()> gContraptionWatched;
inline std::function<void(const Planetoid& body, const Plot& pl, const std::vector<int>& placed)> gContraptionRestored;
// (#3839) The plot is about to leave its body (a rocket launch). False while a drive on it holds a lifted load or is
// extended; otherwise its drives are dropped (their keys name a plot that is gone) and true.
bool Contraption_ReleasePlot(uint64_t netId, uint32_t plotId);
// (#3839) A drive's shaft speed (signed milli-RPM about the plot axis), false while unknown (a far or not yet simulated
// plot: the drive holds). Unset: the factory's (Factory::RotationAt). Unit tests set it.
inline std::function<bool(uint64_t netId, uint32_t plotId, int drive, int& milliRpm)> gContraptionSpeed;
// (#3839) Where the player is told why a drive will not lift (set by the game; unset in tests).
inline std::function<void(const char*)> gContraptionNotice;

// (#3839) The "contraption ..." record lines (in the owning body's plot section).
void Contraption_Save(FILE* f);
bool Contraption_LoadLine(const std::string& line);
int Contraption_CountFor(const PlotSet& set, uint64_t bodyNetId = 0);
void Contraption_SaveFor(const PlotSet& set, FILE* f, uint64_t bodyNetId = 0);
// (#3839) The lifted bodies (world extras): "contraption_body <src> <plot> <drive> <vehicle>", the moving plot set and its
// machine contents. LoadBodyLine takes the tag already read; LoadDone adds the bodies to the world once its own are back.
void Contraption_SaveBodies(FILE* f);
bool Contraption_LoadBodyLine(const char* tok, FILE* f);
void Contraption_LoadDone(Scene& world);

#endif
