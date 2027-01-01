#ifndef STRUCTURES_H
#define STRUCTURES_H

// World structures (#164, first slice): ruins, crash sites and small wonders placed by the world generator.
// Sets are authored files in resources/structures/*.st (parts in plot cells, fill/walls/clear helpers, loot chests);
// loot tables live in resources/data/loot.txt. Each 512 m tile of a planet holds at most one site, decided by a hash
// of the world seed and the tile (so every world gets the same structures in the same places). A site is built as
// its own plot when the player comes within 250 m: turned by a random 90-degree step, sunk into the ground, partly
// decayed (more near the top), its stone swapped for the biome's, the trees cleared and the ground carved to the
// parts (as building does). Its chests are filled when the player is within 60 m. Built sites and unfilled chests
// are saved; a looted or broken structure never comes back.

#include <cstdint>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>
#include <raylib.h>
#include "plots.h" // Part, held by value in RiftPiece
#include "undergroundsites.h"

class Scene;
class Planetoid;
struct Part;
class PlanetField;
class Inventory;

void Structures_Update(Scene& world);   // once a second is plenty; cheap when nothing is near
std::string SiteEnterKind(const std::vector<UndergroundSite>& under, Vector3 local);
void Structures_Reset();                // a new or loaded world
void Structures_SetEnabled(bool on);    // tests: off, no sites are built (--test-build counts every part on the planet)
// Bench (#3244 E8): place nParts synthetic parts (50% Block, 30% Slab2, 20% Slope2) on a fresh plot near the spawn
// through the real site path (RunJob, one call per simulated frame); prints one "bench: structure-place ..." line.
void Structures_BenchPlace(Planetoid& body, int nParts);
void Structures_Save(FILE* f);
bool Structures_LoadLine(const char* tok, FILE* f);
int Structures_SetCount();              // sets loaded (tests)
int Structures_ChestSetCount();         // sets that hold a chest (not gates or rift ends)
// The Help tab's Places page (#164): a paragraph per kind of site (with discoveredOnly, only the kinds found).
std::string Structures_PlacesText(bool discoveredOnly);
// Tests (--test-structures): every set built at sites round the player; parts placed, chests filled.
bool Structures_Test(Scene& world, Planetoid& body, Vector3 nearLocal);
// Tests: the nearest site (built or not) of any set within `range` of a body-local point; its set name.
const char* Structures_LastSkip();   // tests: why the last site was left out
// Tests: the world's placement within `range` m of the start (dry, level, none too close, the ring camp and ruin);
// `hash` fingerprints the layout (two runs must agree).
bool Structures_TestPlacement(const Planetoid& body, float range, uint64_t& hash);
// Count only (#6764): how many generated sites within `range` of the start have river or lake water on either edge
// of their footprint (never sea or ponds).
struct RiverFootprintCount { int total = 0, touching = 0; };
RiverFootprintCount Structures_RiverFootprintCount(const Planetoid& body, float range);
// Tests (#719): a watchtower with its dungeon forced 40 m away; rooms, corridors and ramp open, the rare chest waiting.
// eye/target (body-local): a view into the first room.
bool Structures_TestDungeon(Scene& world, Planetoid& body, Vector3 nearLocal, Vector3& eye, Vector3& target);
// Tests (#1637): every set standing on the ground built on the side of a raised hill round the player; per set, the cells
// inside its walls with no part in them (-1: not built) and how many of those are solid ground.
struct StructureInterior { std::string set, skip; int cells = 0, solid = 0, outside = 0; bool planned = false; }; // skip: why it wasn't built (cells -1); outside: planned builds, solid cells in the bounds but outside the walls
std::vector<StructureInterior> Structures_TestInteriors(Scene& world, Planetoid& body, Vector3 nearLocal);
// Tests (#3159): up to maxPlans pool-set plans (planned_ruin, planned_camp) built forced round a point; per plan:
// parts placed, interior cells that are solid ground, chests filled, validator issues ("V3: ...").
struct StructurePlanResult { std::string set; int plan = -1; int parts = 0; int groundInside = 0; int floorCells = 0; uint32_t plot = 0; std::vector<int> chests; Vector3 centerLocal{}; float halfSpan = 0.0f; bool hasDoor = false; Vector3 doorLocal{}, doorOut{}; float doorDist = 7.0f; bool hasWindow = false; Vector3 windowLocal{}, windowOut{}; std::vector<std::string> issues; }; // (#3244 part 11) halfSpan: half the longer horizontal side of the parts' bounds, m; hasDoor/hasWindow: the first door arch / ground-floor window exists; doorLocal/windowLocal: a body-local point, doorOut/windowOut: the unit outward direction, doorDist: clear metres in front of that door (2..6) for the camera
std::vector<StructurePlanResult> Structures_TestPlans(Scene& world, Planetoid& body, Vector3 nearLocal, int maxPlans);
// Tests (#3244 E15): up to n v2 buildings round a point (one per kind, cultures cycling), each built with
// StructPlan_BuildV2 and forced into BuildSite; per building the fields of Structures_TestPlans except chests.
std::vector<StructurePlanResult> Structures_TestGalleryV2(Scene& world, Planetoid& body, Vector3 nearLocal, int n);
int Structures_TestPlanChests(Planetoid& body, const StructurePlanResult& r); // chests of r holding items now (the fill is queued to the factory thread: call a few ticks after TestPlans)
int Structures_SitesBuilt();          // tests: sites built by the world placement
int Structures_JobsPending();         // tests: sites whose ground or parts are still going in (#1791)
double Structures_LastUpdateMs();     // tests (#1791): main-thread ms of the last Structures_Update
int Structures_FoundationFoldDispatches(); // tests (#3319)
bool Structures_TestRiftEnd(const Planetoid& body, int k, Vector3& at, Vector3& start); // tests (#3859): rift end k and the body's start
// (#1641 slice 2c) A breakable prop of a dungeon room (a template part with "loot <table>") was just broken: the items its table
// gives, rolled now (false: it was no prop). The authority calls it; the caller hands the items to the breaker.
bool Structures_BreakLoot(Planetoid& body, uint32_t plotId, int part, const Part& removed, std::vector<std::pair<std::string, int>>& out);
void Structures_TestFill(Planetoid& body);          // tests: fill every waiting chest now
int Structures_TestCheck(Planetoid& body, int& items); // tests: how many of those chests hold items (and how many)
bool Structures_NearestSite(const Planetoid& body, Vector3 local, float range, Vector3& at, std::string& set);
// (#1692) nearest undiscovered surface site within `range` m of `local`; `set` (out): set name. No Scene, no player.
bool Structures_RevealFragment(Planetoid& body, Vector3 local, float range, std::string& set);
// (#1692) the same within 3000 m of player.nearest; for survival.cpp.
bool Structures_ReadFragment();
// (#3859) Repair one end of this body's rift pair (the call site confirms the player is at it first).
// Cost: the gate_relics.txt pieces, consumed only on success.
// HostOnly (Structures_InteractRift only): the player is at an end but has joined another's game; nothing changed.
// (#3859) The puzzle: nothing is placed by the repair. Unfilled: a cell of the arch is missing or wrong. Repaired: every cell
// was right, the relics are taken (once) and the end is marked.
enum class RiftRepairResult { NotNear, MissingPieces, Repaired, AlreadyRepaired, Unfilled, HostOnly };
RiftRepairResult Structures_RepairRift(Planetoid& body, const PlanetField& pf, Vector3 start, int k, Inventory& inv);
// (#3859 slice 3) Interact: repairs the end of this body's rift pair within `range` m of body-local `local`
// (Structures_RepairRift; start: the body's start, as StartOf gives it). NotNear: no end in range. `missing` (out): for MissingPieces,
// each cost the inventory falls short of, "<item> x<count>", joined by ", ".
RiftRepairResult Structures_InteractRift(Planetoid& body, Vector3 start, Vector3 local, float range, Inventory& inv, std::string& missing);
// (#3860) Travel through a repaired gate: from the end of this body's rift pair within `range` m of body-local `local` to the OTHER end; both ends must be repaired; costs one charge item. Travelled: out = paired end, body-local.
enum class RiftTravelResult { NotNear, NotRepaired, NoCharge, Travelled };
struct RiftTravel { Vector3 destLocal{}, destDir{}; };
RiftTravelResult Structures_TravelRift(Planetoid& body, Vector3 start, Vector3 local, float range, Inventory& inv, RiftTravel& out);
// Tests (#3861): the body's ancient ruin gate (Terra only; false: none). fresh: recomputed from the seed, not the cache.
struct RuinGateInfo {
    Vector3 at{}, dir{}, start{};  // at: body-local, on the ground
    int quarters = 0;              // its turn: the frame faces the plot's north (even) or east (odd)
    std::string name, biome;
    float fromStart = 0.0f, fromRiftEnd = 1e9f; // m of ground
    int wet = 0;                   // wet samples over its footprint and water margin
    bool built = false, found = false;
    bool held = false;             // a claim, a build or changed ground everywhere keeps it unbuilt: marked on the map
};
bool Structures_TestRuinGate(const Planetoid& body, bool fresh, RuinGateInfo& out);
// (#3859) The rift end of this body's pair within `range` m of body-local `local`, the nearer one; -1: none.
Vector3 Structures_BodyStart(const Planetoid& body); // the body's start as the sites are measured from it (cached per land)
int Structures_RiftEndAt(const Planetoid& body, Vector3 start, Vector3 local, float range);
// (#3859) What a repair of end `k` still lacks from `inv`, "<item> x<count>" joined by ", " ("": nothing).
std::string Structures_RiftMissing(const Planetoid& body, Vector3 start, int k, const Inventory& inv); // the relics `inv` lacks
// (#3859) The repaired ends: the authority's saved truth, a joined client's copy of it (RiftState).
bool Structures_RiftEndRepaired(const std::string& body, int k);
void Structures_SetRiftEndRepaired(const std::string& body, int k, bool repaired); // a joined client
// (#3859) A joined client's copy of an end the host has told of (RiftState): `dir` is the direction of the plot it named,
// zero when we hold no such plot (the seed's spot is used). The host may have moved the end off changed ground, which the
// seed alone cannot say. Forgotten with Structures_ClearRiftRepaired.
void Structures_SetRiftHostEnd(const std::string& body, int k, Vector3 dir);
// End k stands (or is repaired): the authority's record of it, or what a joined client was told.
bool Structures_RiftEndBuilt(const std::string& body, int k);
// (#3859) The arch of end k piece by piece, in its plot's cells, and what stands at each.
enum class RiftCell : uint8_t { Missing, Right, Wrong };
// keystone: the cell filled last; stump: stood there from the start, never broken (so the plot is never lost).
struct RiftPiece { Part part; RiftCell state = RiftCell::Missing; bool keystone = false, stump = false; };
struct RiftArch { uint32_t plot = 0; Vector3 ground{}; std::vector<RiftPiece> pieces; }; // plot 0: none stands at it
bool Structures_RiftArch(const Planetoid& body, Vector3 start, int k, RiftArch& out); // false: no such end
// (#3859) The puzzle's rules, for whoever places or breaks parts on the authority (stumps: a client's too).
bool Structures_RiftStump(const Planetoid& body, const Plot& plot, int part);        // never broken
bool Structures_RiftKeystoneEarly(const Planetoid& body, const Plot& plot, const Part& part); // the keystone before the rest: not placed
int Structures_RiftKeystoneLoose(const Planetoid& body, const Plot& plot);           // after a break: the keystone's part index to take out, or -1
RiftRepairResult Structures_RiftAfterPlace(Planetoid& body, const Plot& plot, Inventory& inv, int* end = nullptr); // completes the arch; `inv`: the placer's; end: which (NotNear, -1: no rift plot)
int Structures_TestFillRift(Planetoid& body, Vector3 start, int k);                  // tests: the missing pieces placed; how many
void Structures_ClearRiftRepaired();                                              // a joined client
// (#3859) Every rift end of the scene's bodies whose arch has been built, for the clients. plot 0: none stands now.
struct RiftEndState { uint64_t body = 0; int end = 0; uint32_t plot = 0; bool repaired = false; };
void Structures_RiftStates(Scene& world, std::vector<RiftEndState>& out);
// (#1171 /locate) Every site (built or not) within range of a body-local point, nearest first: on the ground there, its set's
// name and kind (ruin, camp, wreck, wonder), and whether a dungeon lies under it.
struct SiteInfo { Vector3 at; std::string set, kind; bool dungeon = false; float distance = 0.0f; };
int Structures_SitesNear(const Planetoid& body, Vector3 local, float range, std::vector<SiteInfo>& out);
// (#5256) Is a body-local point inside a ruin, or down in a site's dungeon? The pure rule (groundDistance from the site
// along the ground, depth below the surface; m), and the same for the seed's sites (so a joined client can ask; a site
// the host skipped building counts too).
enum class SiteEntry { None, Ruin, Dungeon };
SiteEntry Structures_EntryFor(bool ruin, bool dungeon, float groundDistance, float depth);
SiteEntry Structures_EntryAt(const Planetoid& body, Vector3 local);
// Tests (#1468 step 2): the colony underground site nearest a body-local point (within range) built at once as a
// mineshaft. The site's frame and passage anchor, the stope's middle (body-local), and what was checked: the points
// along the entrance, drift, cross-cuts and stope that are open, the parts placed, the chests waiting for mine_cache,
// and how many of 5 points 1.5 m outside the room box are still rock. false: no colony site there.
struct MineshaftInfo {
    bool built = false;
    Vector3 anchor{}, dir{}, up{}, side{}, stope{};
    float depth = 0.0f, distance = 0.0f, floorDrop = 0.0f;
    int colony = 0, native = 0, parts = 0, openPoints = 0, openAir = 0, crossCuts = 0, torches = 0, chests = 0, rockRound = 0;
};
bool Structures_TestMineshaft(Planetoid& body, Vector3 nearLocal, float range, MineshaftInfo& out);

#endif
