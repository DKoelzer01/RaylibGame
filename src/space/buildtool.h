#ifndef BUILDTOOL_H
#define BUILDTOOL_H

#include <string>
#include <vector>
#include "plots.h" // Part, held by value in PartEdit (#1684); FreeXform (#3289)
#include "net.h" // NetRole (BuildTool_DecorFreeFor)
#include "composed.h" // AnvilStrike (#1613)
#include "forge.h" // ForgeMove (#1613 slice 3)

// (#1613) One hammer strike on an anvil by the local player: needs a smith's hammer held (terrainTool.heldTool) of the job's
// metal tier or better, and wears it a stroke; creative and an empty anvil need none. Ok: struck (Factory::Strike queued).
AnvilStrike BuildTool_StrikeAnvil(uint64_t body, uint32_t plot, int part);
// (#1613 slice 3) One stroke the player chose at an anvil's forge session (forgeplay.h): the same hammer gate as a strike, the
// stroke wears the hammer once; Factory::ForgeStroke plays it. *played says whether the session took it.
AnvilStrike BuildTool_StrokeAnvil(uint64_t body, uint32_t plot, int part, const ForgeMove& mv, bool* played);
// (#1613) Whether a held tool is a smith's hammer (RMB on an anvil then strikes; anything else puts a workpiece on or takes it).
bool BuildTool_IsHammer(const std::string& held);
// (#1613) RMB on an anvil without a hammer: `held` (an item in the inventory) puts one of it on the anvil (Put; Refused if
// the anvil doesn't work it); "" takes a piece off: the finished one first, else the last one put on (Took; Nothing if bare).
// The take reads Factory::View: the anvil must be the watched machine (it is while aimed at).
enum class AnvilRmb { Put, Took, Refused, Nothing };
AnvilRmb BuildTool_AnvilRmb(uint64_t body, uint32_t plot, int part, const std::string& held);

class Scene;
class Planetoid;
class Plot;
struct Part;
struct Int3;
struct Vector3;

// Placing parts on build plots (milestone 3). G toggles build mode; the wheel picks the part,
// R turns it about the plot's up axis and V about its east axis; RMB places (on a part face, or on
// the ground: snapping to a nearby plot's grid or starting a new plot), LMB removes a part and
// refunds it. Parts cost their material (bricks, planks, iron plate...). A part placed against the ground clears the
// terrain inside its cells and fills the ground under them, so it neither floats nor sinks.
// (#3289) Free placement of decor (IsFreePlaceable): the build keys' nudge and turn. Joined clients send the pose, the
// host validates it. dx/dz: 1/16-cell steps along the plot's x and z; dyaw: 0.1 degrees.
struct DecorDelta { int dx = 0, dz = 0, dyaw = 0; };
struct DecorPose { Int3 cell; FreeXform x; };
struct PlayerInput;
// Writes x to the part just placed: found by its footprint cell, as a turned part's origin is another cell. False: none there.
bool BuildTool_SetPlacedFree(Plot& plot, const Part& placed, const FreeXform& x);
// A free item nudged into another cell leaves the crosshair: the build keys stay on it while the view stays put.
struct DecorHold { const Plot* plot = nullptr; int part = -1; Vector3 eye{}, look{}; }; // eye/look: body-local
// The held item's plot, or null once the view turned or stepped away or the item is gone.
Plot* BuildTool_DecorHeld(const DecorHold& hold, const PlotSet& set, Vector3 eye, Vector3 look);
// This frame's keys: the nudge keys relative to `forward` (the plot axis away from the viewer), R/V turn; Shift: fine steps.
DecorDelta BuildTool_DecorKeys(const PlayerInput& in, Int3 forward);
// The pose moved by d: an offset past a cell's edge carries into the next cell, the yaw wraps into 0..3599.
DecorPose BuildTool_DecorNudge(Int3 cell, FreeXform x, DecorDelta d);

struct BuildToolState {
    bool active = false;
    int part = 0;           // PartType
    int orient = 0;         // 0..23
    bool orientManual = false; // #196: R/V pressed: the orientation sticks; otherwise parts face the player automatically
    int autoPart = -1;          // the part the automatic facing was last reset for (another part: automatic again)
    int material = 0;       // BuildMaterial index for shapes
    int variant = 0;        // (#1427 L7a) a machine item's variant step (its Part::material)
    DecorDelta decor;       // (#3289) what the keys added to the next decor item (another part or G: none)
    float reach = 8.0f;
};
extern BuildToolState& buildTool; // the local PlayerSession's (#313)

struct PlayerInput;
void BuildTool_Update(Scene& world, const PlayerInput& in, bool usable);
// --shot-preview (#1432): after BuildTool_Update, push the preview onto `cell` in `plot` (a built cell: the
// can't-place ghost). Parts now slide out of the face they're aimed at, so aiming alone no longer gets there.
class Plot; struct Int3;
void BuildTool_BenchAimAt(Plot& plot, Int3 cell);
void BuildTool_Draw3D(Scene& world);
void BuildTool_ForgetWorld(); // drop the aim's pointers into a world being unloaded (#902)
void BuildTool_DrawHUD();
float BuildTool_BreakProgress();   // 0..1 while LMB is held on a part (the HUD bar under the crosshair)
float BuildTool_BreakHold();       // (#919) seconds LMB must be held to take a part down (Building's perks shorten it)
bool BuildTool_AimingPart();       // the crosshair is on a built part in reach (LMB breaks it)
bool BuildTool_AimingCampfire();   // (#1103) on a campfire: E lights it or puts it out (not the game window)
bool BuildTool_AimingController(); // (#1429 PR 5) on a multiblock controller: E shows or hides its ghost (not the game window)
bool BuildTool_GhostShown(uint64_t body, uint32_t plot, Int3 controllerCell); // (#1429 PR 5) its ghost is on (E or the wrench)
// (#2072) on a part E acts on (a campfire, a ruin cache, a lever, a locked vault door): E is theirs, not the game window's
bool BuildTool_AimingUsable();
PartType BuildTool_AimedType();    // tests: the part type aimed at (Count: none)
void BuildTool_TestAim(uint64_t body, uint32_t plot, int part, PartType type); // (#1796 tests) pin the on-foot aim on a placed part until BuildTool_TestAimClear(); scenarios only
void BuildTool_TestAimClear(); // (#1796 tests) release the pinned aim
// (#3859 tests) The rift outlines as last updated: arches shown, their unfilled and wrong cells, the hover label, the hint.
struct RiftOutlineStats { int arches = 0, missing = 0, wrong = 0; std::string hover; bool hint = false;  std::string whole; };
RiftOutlineStats BuildTool_TestRiftOutlines();
int BuildTool_TestPartsHudDraws(int& kinds); // (#1796 tests) frames a controller's parts list has drawn; kinds: its part rows in the last
std::string BuildTool_TestBearingLine(); // (#5711 tests) the bearing readout line last drawn by Machine_DrawHUD (empty: none drawn)
std::string BuildTool_TestBearingSlowedLine(); // (#5711 tests) the slowed line last drawn under it (empty: none drawn)
bool BuildTool_TestDrewItemLines(); // (#6478 tests) the common panel drew in:/out: lines on its last draw
int BuildTool_AutoOrient(int partType, Int3 target); // (#196, #1578) the automatic facing: the part's front toward target
int BuildTool_AimOrient();        // the aimed placement's orientation (0..23), -1 without an aim (#196 test)
// The aimed placement for tests (#550/#551): the plot it goes into (null: a new plot at newOrigin, body-local) and its
// origin cell.
const Plot* BuildTool_AimPlacement(Vector3* newOrigin, Int3* origin);
// Place a part on a plot (charging its cost unless creative or charge is false) and lay its
// foundation against the ground. Used by the tool and by scripted tests.
bool BuildTool_Place(Planetoid& body, Plot& plot, const Part& part, bool charge);
void BuildTool_NotePlacedByPlayer(Planetoid& body, const Plot& plot, const Part& part); // (#919) Building XP once the part has stood 5 min
// Clear terrain inside a part's cells and fill small gaps under it (placing; a rocket landing).
void BuildTool_LayFoundation(Planetoid& body, Plot& plot, const Part& part);
// (#1167) Many parts at once (a blueprint): between Begin and End the foundations' terrain edits are gathered and applied in
// one batch at End (each part's own batch re-dirtied the same chunks again and again: a freeze on a big blueprint).
void BuildTool_BeginFoundationBatch(bool always = false); // always: whatever RAYLIBGAME_BLUEPRINT_BATCH says (#5621)
void BuildTool_EndFoundationBatch(Planetoid& body);
void BuildTool_TakeFoundationBatch(std::vector<TerrainEdit>& out); // (#1791) ends the batch, its edits appended to out (the caller folds them)
// (#1183) Foundations queued by a placement land over the next frames: each frame applies them within budgetMs (0: all
// now, e.g. before a save). BuildTool_PendingFoundations: how many wait.
void BuildTool_ApplyPendingFoundations(double budgetMs);
int BuildTool_PendingFoundations();
// The placement itself, no cost or quest (multiplayer, #330: the server and every client apply a player's part with it,
// in the server's order, so the plots and their part indices stay the same everywhere): beams as cubes, the foundation.
bool BuildTool_ApplyPart(Planetoid& body, Plot& plot, const Part& part, const std::string& placer = "");
// Set while joined to a server (#330): a place or break is sent as a request instead of applied and paid here. place:
// `plot` (null: a new plot at newOrigin, body-local) and the part; break: `plot` and partIndex.
#include <functional>
using BuildToolNetEdit = std::function<void(Planetoid& body, Plot* plot, Vector3 newOrigin, const Part& part, bool remove, int partIndex, Vector3 facing, bool hasFree, FreeXform free)>; // facing: a new plot's heading (#5128); hasFree/free: a decor pose (#3289)
extern BuildToolNetEdit gBuildToolNetEdit;
// (#3289) Whether the build keys free-place `type`: offline applies locally, joined sends the pose (the host validates).
bool BuildTool_DecorFreeFor(PartType type, NetRole role, bool netEdit, bool blueprintUp);
// (#1429 PR 3) The wrench on a multiblock controller. Set while joined: asks the server to form it (its verdict comes back as
// a PlotEdit, which calls BuildTool_NoteFormed). Unset (solo, or a host's own player): the player's own game forms it, and a host tells its clients.
extern std::function<void(Planetoid& body, Plot& plot, int partIndex)> gFormRequest;
// A controller was formed or unformed: a toast with the structure's name ("Large tank formed") when it is near the player.
void BuildTool_NoteFormed(const Planetoid& body, const Plot& plot, int partIndex, bool formed);
// (#1684) A dungeon's vault unlock and lever pull, one edit for solo, the host's own player and the host acting for a client:
// each part change is recorded (remove an index, or place a part, in order) so a host can send them to every client.
struct PartEdit { bool remove = false; int index = -1; Part part{}; };
// A locked vault door (and its other half: same column, within 2 cells) opens: material 0. Returns the gates opened (0: not a vault door).
int Dungeon_UnlockVault(Plot& plot, int partIndex, std::vector<PartEdit>* edits = nullptr);
// A lever goes down (material 1) and every portcullis within 12 m of it opens. Returns the portcullises opened, or -1 when the
// part is not a lever or is already down.
int Dungeon_PullLever(Plot& plot, int partIndex, std::vector<PartEdit>* edits = nullptr);
// (#1275) A station hatch swings open or shut (its material's open bit flips). Returns 1 when it is now open, 0 when now shut,
// -1 when the part is not a hatch, -2 when an airlock door refuses to open because its pair (an airlock within
// kAirlockInterlock) is open.
constexpr float kAirlockInterlock = 3.0f; // m
int Station_ToggleHatch(Plot& plot, int partIndex, std::vector<PartEdit>* edits = nullptr);
// Machines: looking at one shows its state (factory snapshot); I inserts items, O takes outputs.
void Machine_Update(Scene& world, const PlayerInput& in);
// (#1716) An aimed chest, machine, campfire, bed, pump, crank, lever or vault door takes the RMB click: the held item's RMB
// (telescope, bucket, food, torch, shield block, ground placing) fires only when nothing like that is aimed. A press made on
// empty space keeps working while held; one made on an interactable does nothing until released. Before Machine_Update runs
// in a frame it answers from the aim of the frame before, after it from this frame's.
bool Interact_RmbConsumed();
PlayerInput Interact_FilterRmb(const PlayerInput& in); // `in` without RMB when it is consumed: what the held item's handlers get
// (#2596, spec 6.3; user: right click casts while a focus is the selected hotbar item) True when a right click is a cast now:
// magic is on (Magic_Enabled), build mode is off, no interactable takes the click (!Interact_RmbConsumed) and the local player's
// selected hotbar item is a focus (Foci_Find(id) >= 0). Then the right button is taken from the readers below the cast:
// Focus_FilterRmb gives `in` without its Secondary bits (held, pressed, released), else `in` unchanged. The cast reads the
// unfiltered input. Focus_StripRmb is the pure rule (tests): strip when `casts`.
bool Focus_CastsRmb();
PlayerInput Focus_StripRmb(const PlayerInput& in, bool casts);
PlayerInput Focus_FilterRmb(const PlayerInput& in);
bool Focus_CastsRmbRule(bool magic, bool buildMode, bool interactTakes, bool focusHeld); // the pure rule of Focus_CastsRmb (tests)
void Machine_DrawHUD();
// A ", "-separated item list wrapped into lines of at most maxW px, capped at maxLines ("+N more", #567).
std::vector<std::string> WrapItemList(const char* prefix, const std::string& list, int maxW, int size, int maxLines);
bool IsMachineItem(const std::string& id); // an item that builds a machine part (chests don't take these)

#endif
