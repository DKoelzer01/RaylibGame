#ifndef PLOTS_H
#define PLOTS_H

// Build plots (milestone 3, design doc section 4).
//
// A planet has no global grid ("up" turns as you walk), so structures live on plots: a discrete
// 0.5 m grid anchored where the first part was placed, with up = local gravity and north along the
// meridian. Parts snap to the plot's cells; the plot grows as you build. Terrain stays smooth voxels
// for digging; parts are supported by the plot, not the terrain.
//
// Parts occupy one or more cells and take any of the 24 axis-aligned orientations. Shapes are the
// unit cell cut by up to two planes (cube, slope, corner), so one convex description drives the
// mesh, collision and face culling. Structural parts merge into one mesh per 16^3-cell section
// (8 m) with faces hidden where two full faces touch, rebuilt when a part in that section changes.

#include <raylib.h>
#include <cstdint>
#include <map>
#include <functional>
#include <memory>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include "conduit.h" // ConduitRun (#1735 belts)
#include "dvec3.h"
#include "microcell.h" // MicroCell (#3405 microblocks)
#include "plotfar.h" // (#3564 B) FarTileCache, FarCell and FarFrame: the plot's far LOD
#include "voxel.h" // Int3

class Planetoid;
class PlanetField;
struct RenderContext;
struct Frustum;
struct NetMicro; // (#3405) the wire form of a micro edit (netproto.h); only microApplyNet needs it
struct NetMicroBox; // (#3405) one box of a micro edit (netproto.h); only microBoxProbes needs it
struct SectionInput; // (plotsection.h) a section's worker-mesh input; only sectionSnapshot needs it
struct SectionMeshOut; // (plotsection.h) a section's worker-mesh result; only uploadSectionMesh needs it
struct MicroSectionInput; // (#3405) a section's micro mesh input (micromesh.h); only microSnapshot needs it
struct MicroSectionMesh; // (#3405) a section's micro mesh result (micromesh.h); only updateMicro's job needs it

constexpr float kCellSize = 0.5f;   // m
constexpr int kSectionCells = 16;   // cells per section edge (8 m)

enum class PartType : uint8_t {
    Cube, Block, Slope, Corner, Beam2, Beam4, Beam8,                 // structure
    Conveyor, Cable,                                                 // item and power connectors (1 cell)
    Chest, Generator, Furnace, Macerator, Battery,                   // machines (1 m, 2x2x2 cells)
    Campfire, Kiln, CokeOven, BlastFurnace, Boiler, ForgeHammer, AlloySmelter, SteamMacerator,
    RocketEngine, FuelTank, Cockpit, Guidance, LandingLeg,           // rocket parts (milestone 7, ship_parts.txt)
    OreWasher, Centrifuge, WaterPump,                                // LV ore processing (milestone 8)
    MvGenerator, Electrolyzer, ChemicalReactor, Miner,               // MV
    HvGenerator, ArcFurnace, Refinery, PrecisionAssembler,           // HV
    Farmland,                                                        // tilled soil a crop grows on (plan 2, milestone 11)
    Fence, Gate,                                                     // 1 m wooden panels: pens (milestone 12); the player walks through a gate, animals do not
    Cabin,                                                           // rocket crew cabin: 4 seats, 30 min of air (plan 3, M19)
    StationCore,                                                     // deployed in orbit: founds a station (plan 3, M20); stores fuel
    Slab, Panel, Pane, Post,                                         // detail shapes inside one cell: half height, half thickness, a thin pane, a quarter post (M21)
    Pipe, Outlet,                                                    // water pipes from pumps, and outlets that pour it out (Plan 4, F6)
    FusionReactor, MassDriver,                                       // EV machines of tiers 9-10 (M24)
    HandPump,                                                        // a hand-worked water pump (#280): hold RMB on it to pump into its pipes
    Torch,                                                           // a placed torch (#218): a thin post with a flame, lights its surroundings (#139)
    Snare,                                                           // a snare on the ground (#176): small game gets caught now and then (trapping.cpp)
    Meteorite,                                                       // a fallen meteorite (#177): 1 m of space rock; broken, it gives nickel-iron and rare ores
    PressurePlate, GasVent,                                          // dungeon traps (#719, dungeontraps.cpp): a plate (material 0: a falling block, 1: darts) and a vent of poison gas
    Bed,                                                             // a bed (#800): right-click it to respawn there while it stands
    ClaimBanner, ClaimBanner2, ClaimBanner3, ClaimBanner4,            // (#343) claim banners: placed in multiplayer, they claim 100 / 200 / 400 / 800 m across for the team
    // (#159, #1269) mechanical power (rotationplot.*): 1-cell transmission parts along their local z axis, a hand crank, a
    // stress gauge on a shaft line, and the machines rotation drives (1 m, 2x2x2 cells)
    Shaft, Cogwheel, LargeCogwheel, Gearbox, HandCrank, StressGauge,
    Millstone, Saw, Press,
    WaterWheel, Windmill,                                            // (#1270) rotation sources from the river and the wind (rotationsources.*)
    LvLab, MvLab, HvLab,                                             // (#1193) research labs: turn packs into research units for the team's queue (after the rotation parts: saved by index)
    ResearchTable, ManaSiphon, ManaDynamo,                           // (#1252, #1327) magic: the research table (no machine: spend items at it), a siphon on a ley node (fills jars), the mana dynamo (jars into EU)
    Distillery, EssenceTank, Cauldron,                               // (#1254) alchemy: items into essences (EU), a tank of one aspect, a cauldron brewing potions over its own fire
    Ladder,                                                          // (#1105) a wooden ladder against one face of its cell: walked through, climbed (W up, S down)
    Lever,                                                           // (#1641 slice 2c) a dungeon floor lever: pulled, it opens the portcullis gates near it (appended: saves and NetPart ids go by order)
    RuinCache,                                                       // (#2072) a sealed cache in a ruin: opened (hold E), never broken; material = its kind | kCacheOpened
    SteamEngine, Dynamo, Motor,                                      // (#1271 L3) a boiler's steam into rotation; rotation into 32 V EU and back
    SteamLab,                                                        // (#1271 L6) the first lab: steam packs into tier 3 research, driven by a shaft
    Bloomery, Bellows, Anvil,                                        // (#211, #1271 L2) iron blooms from ore and charcoal; air for a bloomery or blast furnace (a shaft); the smith's anvil
    SteamAssembler,                                                  // (#1271 L6b-2) makes steam packs on a shaft (the branch node "steam assembler")
    LvAssembler,                                                     // (#1271 L6c) the electric assembler: circuits and research packs (a disassembly mode comes with #1427)
    Compressor, Cutter,                                              // (#1427 L7e) LV successors of the press (plates) and the saw (planks)
    Lathe, Wiremill,                                                 // (#1614) steam-age component machines on a shaft: rods and screws; wire and springs
    MbController, MbCasing, MbHatch,                                 // (#1429) multiblock parts: Part::material = the index in the multiblock catalog's controllers / casings / hatches
    TripHammer, Mixer, RotarySieve, RotaryPump,                      // (#1734) rotation-age machines on a shaft: bloom work; alloy dust; sifting; water from under it
    BoreholeRig, LvBoreholeRig,                                      // (#2071) drills on a deposit's finite pool (deposits.txt): on a shaft (32 m reach); on LV (64 m)
    ManaMixer, InfusionCoil,                                         // (#2393 P10) magic machines on LV: the algebra on essences (combine, invert, cancel, from-Aether); EU into Aether essence
    Shrine,                                                          // (#2402) a ward against burden: ~16 m around it symptoms pause, and a night spent there removes burden (shrine.h)
    TransmutationCircle,                                             // (#2391 P8) by hand, no power: one material into another that shares an aspect, paid in Aether essence (transmute.h)
    TransmutationChamberLv, TransmutationChamberMv,                  // (#2392 P9) the circle's powered successors: 75% / 85% of the aspect points, no burden (transmute.txt chamber_lv / chamber_mv)
    Hatch,                                                           // (#1275) a station door, 1 m square: shut it seals the room's air, open it is walked through (Part::material bit 0 = open)
    Airlock,                                                         // (#1275) a hatch that will not open while another airlock within 3 m is open: two of them 1 m apart make a lock
    Piston,                                                          // (#3839) piston: extends a body with rotation power (data only)
    Table, Shelf, Bench, Seat,               // (#3775) furniture (appended)
    ValleyRoof,          // (#3727) valley roof piece: one cell, a union of two roof wedges (cross gables)
    Slab2, Slope2, Corner2, Pane2, Panel2, Stair,                   // (#3244 E1) structure pieces of the bigger sizes
    Arch, Column, WindowFrame, Decor, DecorTall,                    // (#3244 E1) decoration: shapes, not a structure (built by hand, not from a material)
    SlopeLow,   // (#3244 R4) low roof wedge: 2 wide, 2 high, 4 long (rise 1 per 2 run), material shape
    Brace,   // (#3244 P4) diagonal board in a 2 x 2 (x,y) box, 1 cell deep (z), material shape
    Board,   // (#3244) thin board, 1/8 cell thick: shutter, sill, trapdoor; will convert to microblocks (#3405)
    LaunchPad,                                                         // (#4326) launch pad: one flat cell; Part::material unused (0)
    StationHabitat, StationStorage, StationPower,                      // (#1275) sealed 1 m station module cubes (data only so far, like Cabin)
    DockingPort,                                                       // (#1275) one cell; Part::material bit 0: 1 = open dock socket, 0 = sealed cap (marker only, no logic yet)
    TreeFarm,                                                          // (#4325) LV tree farm: an ordinary recipe machine, a sapling into logs and a sapling
    Bearing,                                                           // (#3839) a contraption drive that turns what is in front of it (appended)
    GantryShaft,                                                       // (#3839) the gantry's rail: a shaft a carriage rides along (appended)
    GantryCarriage,                                                    // (#3839) a contraption drive that rides a gantry shaft with its load (appended)
    SawHead,                                                           // (#6060) on a moving contraption, fells the grown trees it sweeps (appended)
    SteamTurbine, Alternator,                                          // (#5966) piped steam into 1024 RPM; that rotation into MV (appended)
    RockTug,   // (#1279) the rock tug machine: tethers and anchors Belt asteroids (rocktug.h)
    AnchorStone,                                                       // (#6727) an anchor stone, placed near a ley node (appended)
    StorageController, StorageDrive, StorageInterface, StorageTerminal, // (#3815) storage-network parts: data only, not machines yet
    GlyphCrusher,                                                      // (#3794) a glyph crusher machine (appended)
    GlyphMover,                                                        // (#3794) a glyph mover machine (appended)
    Count
};
// (#5678) A mode switch: LvAssembler (0 assemble, 1 disassemble) and Anvil (0 repair, 1 re-forge). The UI and the host
// both ask this, so the two lists can never drift apart.
inline bool PartHasModeSwitch(PartType t) { return t == PartType::LvAssembler || t == PartType::Anvil; }
// (#6008) Which part kinds hold S0 water (s0parts). Wall: it fills its cell so that a player expects a wall. Open: water
// passes it. AsBefore: not ruled on, so it holds as before. Holding is still per cell (a full shape or one holding the
// cell's centre). The old water does not read this. A new PartType must join a case: the static_assert below fails until then.
enum class S0Water : uint8_t { Unlisted, Wall, Open, AsBefore };
constexpr S0Water PartS0Water(PartType t) {
    switch (t) {
        // building shapes
        case PartType::Cube: case PartType::Block: case PartType::Slope: case PartType::Corner: case PartType::Beam2: case PartType::Beam4: case PartType::Beam8:
        case PartType::Slab: case PartType::Panel: case PartType::Pane: case PartType::Post: case PartType::Slab2: case PartType::Slope2: case PartType::Corner2:
        case PartType::Pane2: case PartType::Panel2: case PartType::Stair: case PartType::SlopeLow: case PartType::Brace: case PartType::Board: case PartType::ValleyRoof:
        // doors
        case PartType::Gate: case PartType::Hatch: case PartType::Airlock:
        // solid machines and the steam turbine's housing
        case PartType::Chest: case PartType::Generator: case PartType::Furnace: case PartType::Macerator: case PartType::Battery: case PartType::Kiln:
        case PartType::CokeOven: case PartType::BlastFurnace: case PartType::Boiler: case PartType::ForgeHammer: case PartType::AlloySmelter: case PartType::SteamMacerator:
        case PartType::OreWasher: case PartType::Centrifuge: case PartType::WaterPump: case PartType::MvGenerator: case PartType::Electrolyzer: case PartType::ChemicalReactor:
        case PartType::Miner: case PartType::HvGenerator: case PartType::ArcFurnace: case PartType::Refinery: case PartType::PrecisionAssembler: case PartType::FusionReactor:
        case PartType::MassDriver: case PartType::Millstone: case PartType::Saw: case PartType::Press: case PartType::LvLab: case PartType::MvLab: case PartType::HvLab:
        case PartType::ManaSiphon: case PartType::ManaDynamo: case PartType::Distillery: case PartType::EssenceTank: case PartType::Cauldron: case PartType::SteamEngine:
        case PartType::Dynamo: case PartType::Motor: case PartType::SteamLab: case PartType::Bloomery: case PartType::SteamAssembler: case PartType::LvAssembler:
        case PartType::Compressor: case PartType::Cutter: case PartType::Lathe: case PartType::Wiremill: case PartType::TripHammer: case PartType::Mixer:
        case PartType::RotarySieve: case PartType::RotaryPump: case PartType::BoreholeRig: case PartType::LvBoreholeRig: case PartType::ManaMixer: case PartType::InfusionCoil:
        case PartType::TransmutationChamberLv: case PartType::TransmutationChamberMv: case PartType::TreeFarm: case PartType::SteamTurbine: case PartType::Alternator: case PartType::RockTug: case PartType::GlyphCrusher: case PartType::GlyphMover:
        case PartType::StorageController: case PartType::StorageDrive: case PartType::StorageInterface: case PartType::StorageTerminal: // (#3815) solid boxes
        // the piston's base: one full 0.5 m cell, drawn as that cube (its arm is no cell, so it holds nothing)
        case PartType::Piston:
            return S0Water::Wall;
        // moving, thin and carrying parts
        case PartType::WaterWheel: case PartType::Windmill: case PartType::Shaft: case PartType::GantryShaft: case PartType::Cogwheel: case PartType::LargeCogwheel:
        case PartType::HandCrank: case PartType::Gearbox: case PartType::StressGauge: case PartType::Bearing: case PartType::GantryCarriage:
        case PartType::SawHead: case PartType::Pipe: case PartType::Outlet: case PartType::Cable: case PartType::Conveyor:
            return S0Water::Open;
        // not ruled on (fences: coordinator-7's call)
        case PartType::Fence: case PartType::Campfire: case PartType::RocketEngine: case PartType::FuelTank: case PartType::Cockpit: case PartType::Guidance:
        case PartType::LandingLeg: case PartType::Farmland: case PartType::Cabin: case PartType::StationCore: case PartType::HandPump: case PartType::Torch:
        case PartType::Snare: case PartType::Meteorite: case PartType::PressurePlate: case PartType::GasVent: case PartType::Bed: case PartType::ClaimBanner:
        case PartType::ClaimBanner2: case PartType::ClaimBanner3: case PartType::ClaimBanner4: case PartType::ResearchTable: case PartType::Ladder: case PartType::Lever:
        case PartType::RuinCache: case PartType::Bellows: case PartType::Anvil: case PartType::MbController: case PartType::MbCasing: case PartType::MbHatch:
        case PartType::Shrine: case PartType::TransmutationCircle: case PartType::Table: case PartType::Shelf: case PartType::Bench: case PartType::Seat:
        case PartType::Arch: case PartType::Column: case PartType::WindowFrame: case PartType::Decor: case PartType::DecorTall: case PartType::LaunchPad:
        case PartType::StationHabitat: case PartType::StationStorage: case PartType::StationPower: case PartType::DockingPort:
        case PartType::AnchorStone:
            return S0Water::AsBefore;
        case PartType::Count: break;
    }
    return S0Water::Unlisted;
}
constexpr bool AllPartsListedForS0Water() {
    for (int t = 0; t < (int)PartType::Count; ++t)
        if (PartS0Water((PartType)t) == S0Water::Unlisted) return false;
    return true;
}
static_assert(AllPartsListedForS0Water(), "a PartType is missing from PartS0Water");
inline bool IsMultiblockPart(PartType t) { return t >= PartType::MbController && t <= PartType::MbHatch; }
// (#343) a claim banner's tier (0-3), or -1; and how far across its claim reaches (m)
inline int ClaimBannerTier(PartType t) { return t >= PartType::ClaimBanner && t <= PartType::ClaimBanner4 ? (int)t - (int)PartType::ClaimBanner : -1; }
constexpr float kClaimBannerAcross[4] = { 100.0f, 200.0f, 400.0f, 800.0f };
inline bool IsMachine(PartType t) { return (t >= PartType::Chest && t <= PartType::SteamMacerator) || (t >= PartType::OreWasher && t <= PartType::PrecisionAssembler) || t == PartType::FusionReactor || t == PartType::MassDriver || (t >= PartType::Millstone && t <= PartType::Press) || (t >= PartType::LvLab && t <= PartType::HvLab) || t == PartType::ManaSiphon || t == PartType::ManaDynamo || (t >= PartType::Distillery && t <= PartType::Cauldron) || (t >= PartType::SteamEngine && t <= PartType::SteamLab) || (t >= PartType::Bloomery && t <= PartType::Wiremill) || (t >= PartType::TripHammer && t <= PartType::InfusionCoil) || (t >= PartType::TransmutationCircle && t <= PartType::TransmutationChamberMv) || t == PartType::TreeFarm || t == PartType::SteamTurbine || t == PartType::Alternator || t == PartType::RockTug || t == PartType::GlyphCrusher || t == PartType::GlyphMover || (t >= PartType::StorageController && t <= PartType::StorageTerminal); }
// (#6478) A part holds items iff the factory layout gives it a Machine, which only IsMachine parts get (in/out slots);
// the other parts reaching Machine_DrawHUD (contraption drives, bed, hatches) have no slots.
inline bool PartHoldsItems(PartType t) { return IsMachine(t); }
// (#1269) a part of a rotation network (transmission, source, gauge or a rotation-driven machine)
inline bool IsRotationPart(PartType t) { return (t >= PartType::Shaft && t <= PartType::Windmill) || (t >= PartType::SteamEngine && t <= PartType::SteamLab) || t == PartType::Bellows || t == PartType::SteamAssembler || t == PartType::Lathe || t == PartType::Wiremill || t == PartType::TripHammer || t == PartType::Mixer || t == PartType::RotarySieve || t == PartType::RotaryPump || t == PartType::BoreholeRig || t == PartType::GantryShaft || t == PartType::SteamTurbine || t == PartType::Alternator; } // (#1614, #1734, #2071, #3839, #5966)
// (#3839 C1) a part that drives a contraption body (piston, bearing, gantry carriage): E on it assembles and releases (MachineInteract's E/RMB branch in buildtool.cpp)
inline bool IsContraptionDrive(PartType t) { return t == PartType::Piston || t == PartType::Bearing || t == PartType::GantryCarriage; }
// (#3004) the pumps that push water into pipes: Alchemy_Update refuses an essence run on one, Waterworks_Update flood-fills it.
inline bool IsWaterPump(PartType t) { return t == PartType::WaterPump || t == PartType::HandPump || t == PartType::RotaryPump; }
// (#1269) drawn turning by the rotation models, not in the plot's static mesh (its cell still collides and is hit)
inline bool IsSpinningPart(PartType t) { return t == PartType::Shaft || t == PartType::Cogwheel || t == PartType::LargeCogwheel || t == PartType::HandCrank || t == PartType::WaterWheel || t == PartType::Windmill || t == PartType::GantryShaft; }
// (#2452) Set by the game: true when an art model (.glb, models.txt "part:<save name>") draws this part type, so the
// plot's static mesh leaves its cells out (they still collide and are hit). Null: every part is meshed (tools, tests).
extern bool (*gPartArtModel)(PartType t);
// (#2465) The same for one part, which the mesher asks: a part whose item varies (a multiblock casing's material, a tiered
// machine's variant) can have a model of its own ("part:<its item>"). Null: gPartArtModel decides.
struct Part;
extern bool (*gPartArtModelOf)(const Part& p);
inline bool IsRocketPart(PartType t) { return (t >= PartType::RocketEngine && t <= PartType::LandingLeg) || t == PartType::Cabin || t == PartType::StationCore; }
inline bool IsBeam(PartType t) { return t == PartType::Beam2 || t == PartType::Beam4 || t == PartType::Beam8; } // a placement mode now: a line of cubes (#200)
inline bool IsShape(PartType t) { return t <= PartType::Beam8 || (t >= PartType::Slab && t <= PartType::Post) || (t >= PartType::Slab2 && t <= PartType::Stair) || t == PartType::SlopeLow || t == PartType::Brace || t == PartType::Board || t == PartType::ValleyRoof; } // structure: built from a material
// The shapes in the build wheel's order (the detail shapes of M21 after the beams).
constexpr PartType kShapes[] = { PartType::Cube, PartType::Block, PartType::Slope, PartType::Corner, PartType::Beam2, PartType::Beam4, PartType::Beam8,
                                 PartType::Slab, PartType::Panel, PartType::Pane, PartType::Post,
                                 PartType::Slab2, PartType::Slope2, PartType::Corner2, PartType::Pane2, PartType::Panel2, PartType::Stair, PartType::Board, PartType::ValleyRoof };
constexpr int kShapeCount = (int)(sizeof(kShapes) / sizeof(kShapes[0]));
const char* PartName(PartType t);
// (#1881) The name a part type is saved by (its enum name, "LandingLeg"): saves and blueprints go by names through a palette,
// so a part type may be added anywhere in the enum. PartFromSaveName: Count when no type has the name.
const char* PartSaveName(PartType t);
PartType PartFromSaveName(const std::string& name);
// The palette the reader is parsing by: saved number -> part type (Count: a type this build doesn't have). Identity unless
// set: a world load sets its file's ("part_palette" line) for the load's length; a blueprint, its own.
std::string PartPalette_Line();                              // "part_palette N <name 0> <name 1> ...": this build's order
bool PartPalette_Parse(const std::string& line, std::vector<PartType>& out); // that line into a map (false: not one)
void PartPalette_Set(std::vector<PartType> map);             // empty: identity
PartType PartPalette_Map(int saved);                         // through the set palette (Count: unknown or out of range)
PartType PartPalette_MapWith(const std::vector<PartType>& map, int saved);
const char* PartPalette_V13Line();                    // the order saves up to version 13 used (frozen), as a palette line
const std::vector<PartType>& PartPalette_V13();       // that, parsed
int PartCostCount(PartType t);              // items one part costs (shapes: of their material)
const char* PartCostItem(PartType t);       // shapes: stone brick (material 0); else the part's own item
const char* PartMachineName(PartType t);    // machines.txt / recipe name ("kiln"), or nullptr

// Building materials: any shape can be built from any of them, costing the material's item.
struct BuildMaterial { const char* item; const char* name; Color color; };
int BuildMaterialCount();
const BuildMaterial& GetBuildMaterial(int index);
int BuildMaterialForItem(const char* item);  // index, or -1

// The 24 axis-aligned rotations (index 0 = identity).
const int* Orientation(int index);          // 3x3 integer matrix, row-major
int RotateOrientation(int index, int axis); // turn a further 90 degrees about plot axis 0/1/2
// (#3064) A part's conduit facing 0..3 from its orient: the world face of its local -z (N E S W), 0 when -z points up or down.
inline int PartFacing(uint8_t orient) {
    const int* M = Orientation(orient);
    if (M[5] != 0) return 0;
    const int dx = -M[2], dz = -M[8];
    return dx == 1 ? 1 : dz == 1 ? 2 : dx == -1 ? 3 : 0;
}

struct Part {
    PartType type;
    Int3 origin;        // plot cell of the part's origin cell
    uint8_t orient;     // 0..23
    uint8_t material = 0; // shapes: BuildMaterial index
    uint8_t tint = 0; // (#3726) per-part tint; 0 = none
};
static_assert(sizeof(Part) == 20, "Part stays 20 bytes");
float PartTintFactor(uint8_t tint);
inline bool IsFreePlaceable(PartType t) { return t >= PartType::Table && t <= PartType::Seat; } // (#3289) furniture: placed at a free sub-cell transform instead of a cell
struct FreeXform { uint8_t ox = 0; uint8_t oz = 0; uint16_t yaw10 = 0; }; // (#3289) ox/oz: 1/16-cell steps inside the origin cell, 0..15; yaw10: 0.1 degrees, 0..3599
// (#3289) The free pose, in cell units: turned by yaw10 about the vertical axis through the cell's middle (yaw 0 looks along
// +z, 900 along +x), then shifted by ox/oz. FreeDir turns a direction; FreePoint also shifts a point of the part in `cell`.
Vector3 FreeDir(const FreeXform& x, Vector3 v);
Vector3 FreePoint(const FreeXform& x, Int3 cell, Vector3 p);
// Whether the pose takes a one-cell cube off its grid cube: a quarter turn without an offset looks the same.
inline bool FreeMoves(const FreeXform& x) { return x.ox != 0 || x.oz != 0 || x.yaw10 % 900 != 0; }
bool PartBlocksSky(const Part& p); // (#908) a building block that isn't glass: it shades what is under it (plots.cpp)
inline bool GateLocked(const Part& p) { return p.type == PartType::Gate && p.material == 1; } // (#1641) a vault door (a dungeon_key opens it): solid, where a plain gate is walked through
inline bool GatePortcullis(const Part& p) { return p.type == PartType::Gate && p.material == 2; } // (#1641 slice 2c) a dungeon portcullis: solid like a vault door, opened by the lever in its dungeon
inline bool GateSolid(const Part& p) { return GateLocked(p) || GatePortcullis(p); }                   // a gate people cannot walk through
inline bool IsHatchType(PartType t) { return t == PartType::Hatch || t == PartType::Airlock; } // (#1275) an airlock door is a hatch that will not open while its pair is open
inline bool HatchOpen(const Part& p) { return IsHatchType(p.type) && (p.material & 1); }       // (#1275) a station hatch standing open: air and people pass
inline bool HatchShut(const Part& p) { return IsHatchType(p.type) && !(p.material & 1); }      // (#1275) shut: a solid board that holds air
inline bool PartUnbreakable(const Part& p) { return GateSolid(p) || p.type == PartType::Lever || p.type == PartType::RuinCache; }       // vault doors, portcullises and levers are opened, never broken
// (#5636, #5966) The rotation parts that also come in metal: Part::material 1 iron, 2 steel. Anything else is wood (older
// worlds left the build tool's last shape material in the byte).
inline bool IsMetalRotationType(PartType t) { return t == PartType::Shaft || t == PartType::Cogwheel || t == PartType::LargeCogwheel || t == PartType::Gearbox; }
inline bool IsIronPart(const Part& p) { return IsMetalRotationType(p.type) && p.material == 1; }
inline bool IsSteelPart(const Part& p) { return IsMetalRotationType(p.type) && p.material == 2; }
inline bool IsMetalPart(const Part& p) { return IsIronPart(p) || IsSteelPart(p); }
const char* MetalPartItem(PartType t, int material);          // "iron_shaft", "steel_shaft", ...; nullptr: no such variant
bool MetalPart_ItemType(const std::string& item, PartType& t, int& material); // the reverse
constexpr Color kIronPartColor = { 150, 156, 168, 255 };
constexpr Color kSteelPartColor = { 112, 122, 148, 255 };     // (#5966) a darker blue-grey than iron (GUESS)
const char* PartItem(const Part& p);         // the item it costs and refunds

// A cell's solid shape in cell space [0,1]^3: the cube cut by up to two half-spaces
// (dot(n, p) <= d keeps the solid side).
// The face polygons of a cell shape (#197: the build preview), in cell units [0, 1]: the cube's faces clipped by the
// shape's planes, then the caps on those planes.
struct CellShape;
void CellShapeFaces(const CellShape& shape, std::vector<std::vector<Vector3>>& out);
struct CellShape {
    bool full = true;
    int planes = 0;
    Vector3 n[2];
    float d[2];
    bool unioned = false; // (#3727) true: the solid is the cube cut by the UNION of the half-spaces, not their intersection
};

// (#3405) The bits (1/16 cell) of a cell that a part's shape fills: bit (x,y,z)'s centre ((x+.5)/16 ...) is solid.
struct MicroMask { uint16_t rows[16][16]; }; // rows[y][z], bit x
const MicroMask& MicroShapeMask(const CellShape& s); // cached by the shape's values (full flag, planes, n, d); never invalidated

// (#3405) One micro edit: the plot bits of the box [lo, hi) - floor(lo * 16) .. hi * 16 - get or lose `material`.
struct MicroEdit { Int3 lo, hi; uint8_t material = 0; bool add = true; int onlyMaterial = -1; }; // plot bits, box [lo, hi); onlyMaterial: Remove only
struct MicroResult { bool ok = true; int added = 0, skipped = 0; std::vector<std::pair<uint8_t,int>> removed; bool changed = false; };
constexpr int kMicroEditMax = 64; // bits per axis in one edit

// (#3652) Section change ring: readers (fluid sync now; far tiles and grass later) follow which sections changed since
// their own cursor. Runtime only: never saved, never sent. Main thread only.
constexpr size_t kSectionRingCapacity = 1024; // entries held; the oldest is overwritten
struct SectionChange { uint32_t plotVersion = 0; Int3 key{ 0, 0, 0 }; };
struct SectionCursor { uint32_t seen = 0; }; // plot version the reader last saw; 0 = fresh reader: everything (reads lost)
struct SectionRead { size_t delivered = 0; bool lost = false; };

// (#4863) A number no other Plot instance has ever had (a copy or an assignment gets a fresh one): caches keyed by a plot
// use it, not its address, which a freed or replaced plot's successor can reuse. Runtime only.
struct PlotSerial {
    uint64_t v = Next();
    PlotSerial() = default;
    PlotSerial(const PlotSerial&) {}
    PlotSerial& operator=(const PlotSerial&) { v = Next(); return *this; }
    static uint64_t Next() { static uint64_t n = 0; return ++n; }
};

class Plot {
public:
    PlotSerial serial; // (#4863) which instance this is
    uint32_t id = 0;
    uint32_t founded = 0;               // (#5422) founding order among players' plots (PlotSet::MarkFounded); 0 = not a player's (generated). Saved
    uint32_t version = 0;               // bumped on every place / remove (the factory resyncs)
    uint64_t farVersion = 0;            // (#3564 B) bumped by markDirty; the far tile cache compares it
    DVec3 origin;                       // body-local, the corner of cell (0,0,0)
    Vector3 east{ 1.0f, 0.0f, 0.0f }, up{ 0.0f, 1.0f, 0.0f }, north{ 0.0f, 0.0f, 1.0f }; // body-local unit axes: plot x, y, z

    std::vector<Part> parts;            // index = part id (removed parts have type Count)
    float fuel = 0.0f;                  // rocket fuel loaded (kg), when the plot is a rocket
    std::unordered_map<int, float> damage; // rocket parts: part index -> 0 sound .. 1 out of action (saved)
    std::unordered_map<int, std::string> placers; // (#3361) part index -> placing player's uuid; empty/absent: scripted or unknown
    void SetPlacer(int idx, const std::string& uuid); // empty uuid erases the entry
    uint32_t damageVersion = 0;         // (#1275) bumped when damage changes (not by place/remove); not saved, the station air watches it
    std::unordered_map<int, FreeXform> freeX; // (#3289) furniture: part index -> its free sub-cell transform (saved)
    float air = 0.0f;                   // rocket life support: minutes of breathable air loaded (saved)
    struct CellRef { int part; CellShape shape; };
    std::unordered_map<Int3, CellRef> cells; // occupied cell -> part index and its shape there
    std::vector<Int3> changedCells;     // (#830) cells parts were placed in or removed from, since the grass last looked
    std::vector<int> formed;            // (#1429 PR 3) part indices of the multiblock controllers whose structure is formed (sorted, unique; saved). Members are derived by validation: a part may belong to several structures
    uint32_t refundTo = 0;              // (#854) a server: the player whose removal is next to reach the factory (its machines' contents go to them)
    std::unordered_map<Int3, MicroCell> micro; uint32_t microVersion = 0; Int3 microMin{1,1,1}, microMax{0,0,0}; // (#3405) microblocks; their own version, bounds (inclusive cells, min > max when none; grow only)
    MicroResult microApply(const MicroEdit& e); // (#3405) bits in or out of the box; the part version and the meshes stay
    MicroResult microApplyNet(const NetMicro& m); // (#3405) the shared apply for a client's PlotEdit and the host: boxes in order
    // (#3405) The body-local points the host checks one box of a micro edit at: out[0] its centre, out[1 + dx + 2*dy + 4*dz]
    // (dx, dy, dz in 0..1: the low or high end on x, y, z) its corners, each half a bit inside the box.
    void microBoxProbes(const NetMicro& m, const NetMicroBox& b, Vector3 out[9]) const;
    bool microBlocks(Int3 cell, const CellShape& s) const; // any bit of the cell inside the shape
    std::unordered_set<Int3> microDirty; // (#3405) sections whose micro mesh must be rebuilt (section keys)
    std::unordered_set<Int3> farSkipTiles; // (#3564 B) tile keys whose sections skip the opaque draw this frame; PlotSet::farUpdate fills it
    bool microAllDirty = true;           // a fresh or loaded plot: the first draw marks every section holding bits
    void markMicroDirty(Int3 cell); // (#3405) the cell's section, and the neighbours' when it sits on a section face
    bool microSnapshot(Int3 key, const PlanetField* field, MicroSectionInput& out) const; // (#3405) main thread: the section's mesh input
    // (#3405 M12) The open share (0..1) of the sky above a micro cell: the same rays buildSection probes a part face with,
    // from the cell's centre, so bits under a roof read dim. Cached per cell; markDirty drops the entries a part edit shades.
    mutable std::unordered_map<uint64_t, std::unordered_map<int, float>> microSkyCache; // (#3564) sky probes per (x,z) column: SkyColKey(x,z) -> (y -> share)
    mutable uint64_t microSkyVisitCount = 0; // (#3564) entries markDirty visited: the tests read it
    mutable int microProbeCount = 0; // probes made since the plot was made: the cache's hit rate, and what the tests read
    float microCellSky(Int3 cell) const; // main thread only
    // (#1735 PR 3) thin belts: conduit runs of kind Belt (slot coordinates, ids unique in the plot; saved). The factory moves
    // items along them; addBelt / removeBelt bump the version so it resyncs. Placement rules are the placer's (Conduit_CheckPlace).
    // (#3812) Tube runs are placed here too, through addRun.
    std::vector<ConduitRun> belts;
    int addRun(ConduitRun run);           // Belt or Tube; next free id, 0 if invalid
    int addBelt(ConduitRun run);        // gives it the next free id; returns it, or 0 when the run is not a valid belt
    bool removeBelt(int id);
    bool setRunFilter(int id, const std::vector<std::string>& filter); // (#1695) a tube run's filter; false: no tube with that id

    // Plot space <-> body-local.
    Vector3 toPlot(Vector3 bodyLocal) const;
    Vector3 toPlot(const DVec3& bodyLocal) const; // (#1277) from a double body-local point: no 4 mm float step at 60 km
    Vector3 toBody(Vector3 plotPos) const;
    // Plot coordinates (metres along east, up, north from the origin) to render space, built in double the way the
    // plot meshes are (lines and boxes drawn under it stay on the blocks as the planet turns, #271).
    Matrix cellModel(const Planetoid& body, const DVec3& renderOrigin) const;
    Int3 cellAt(Vector3 plotPos) const;

    // The cells a part would occupy, with each cell's shape (in plot cell space).
    static void Footprint(const Part& p, std::vector<std::pair<Int3, CellShape>>& out);
    // (#1574) The origin that puts a part flush against a face: every cell in front of the face of hitCell (along `face`, a
    // unit axis), the nearest ones touching it. Moves it out or back in along the face only; a single-cell part goes exactly
    // into the cell in front (#1630).
    static Int3 FlushAgainstFace(const Part& p, Int3 hitCell, Int3 face);
    // (#1630) The origin whose one cell is `cell`, whatever the part's orientation (the rotation turns about the origin cell's
    // corner, which moves a lone cell sideways); a part of more cells keeps its origin.
    static Int3 SingleCellOrigin(const Part& p, Int3 cell);
    // A beam as the single cubes it is placed as (#200): one per cell of its footprint, same material.
    static void SplitBeam(const Part& beam, std::vector<Part>& out);
    bool canPlace(const Part& p, bool existing = false) const; // existing: re-placing a part already there skips the conduit refusal
    int place(const Part& p, bool existing = false);           // part index, or -1 if blocked
    // (#3839) Put a part back into its own slot: idx must be a dead slot (type Count). False, plot untouched, when the slot
    // is live or out of range or the part is blocked. place() only ever appends; a lifted body keeps its indices with this.
    bool restore(int idx, const Part& p);
    bool putAt(int idx, const Part& p); // (#3839) restore, padding the plot with dead slots up to idx first
    int placeFree(const Part& p, const FreeXform& x, bool existing = false); // (#3289) part index, or -1 if the part is not free-placeable or place refused it
    // (#3289) The pose of the part at `cell` when its drawn cube leaves the grid cube, else null. The mesher culls no face
    // against such a cell. Collision and picking stay on the grid cell.
    const FreeXform* freeMovedAt(Int3 cell) const;
    bool freeXform(int partIndex, FreeXform& out) const; // (#3289) the part's free transform; false when it has none
    // (#3289) Place one decor / small storage / light item in `cell` at sub-cell offset (ox, oz) and yaw10 (any int, wrapped into
    // 0..3599, negative too). Same refusals as placeFree: not free-placeable, or the footprint hits a part or a microblock bit.
    int placeDecor(PartType t, Int3 cell, int ox, int oz, int yaw10, uint8_t material = 0);
    // (#3289) Move and/or turn a free-placed part to `cell` and `x`. Same cell: kept in place, same index. Another cell: the part
    // is removed and placed again, so its index CHANGES (re-resolve with partAt) and its damage moves with it. Returns the part's index, or -1 with the plot
    // untouched when the part is not a live free-placed one or the target footprint is blocked.
    int moveDecor(int partIndex, Int3 cell, const FreeXform& x);
    bool remove(int partIndex);
    // (#1272) The part turned into another type with the same footprint (old saves: a removed machine becomes a chest); same index.
    bool retype(int partIndex, PartType t);
    int partAt(Int3 cell) const;
    int partCount() const { return livePartCount; }
    int sectionCount() const;      // (#3564) sections the plot has (built or not)
    int dirtySectionCount() const; // (#3564) sections waiting for a rebuild
    int microPending() const; // microDirty.size() + inflight in microJobs (locked on microJobs->m) + 1 if microAllDirty && !micro.empty()
    bool sectionDirtyAt(Int3 cell) const; // (#3564) the section holding this cell waits for a rebuild (false when it has no section)
    int sectionCellCount(Int3 key) const; // (#3564) occupied cells indexed under a section key (0 when none)
    void farTiles(std::unordered_set<Int3>& out) const; // (#3564 B) add Plot::farTiles: the tiles this plot's section centres fall in
    std::unordered_set<Int3> farStale; // (#5492) sections touched since PlotFarSync last read them

    // (#3652) The occupied cells of the section under this key (kept by place / remove), or nullptr when the plot
    // has no section under the key. Main-thread readers.
    const std::vector<Int3>* sectionCells(Int3 key) const;

    // (#3652) Calls visit(Int3 key) once per distinct section changed since c.seen (entries with plotVersion > c.seen),
    // then sets c.seen = version. lost = true, nothing visited, when c.seen is 0, below ringFloor, or older than the
    // oldest entry the ring still holds: the reader must treat everything as changed once.
    template <class F>
    SectionRead readSections(SectionCursor& c, F&& visit) const {
        SectionRead out;
        if (c.seen == 0 || c.seen < ringFloor) { out.lost = true; c.seen = version; return out; }
        if (ringCount > kSectionRingCapacity) { // wrapped: a cursor older than the oldest entry held lost everything
            const SectionChange& oldest = sectionRing[(size_t)((ringCount - kSectionRingCapacity) % kSectionRingCapacity)];
            if (c.seen < oldest.plotVersion) { out.lost = true; c.seen = version; return out; }
        }
        std::unordered_set<Int3> done;
        for (const SectionChange& e : sectionRing)
            if (e.plotVersion > c.seen && done.insert(e.key).second) { visit(e.key); ++out.delivered; }
        c.seen = version;
        return out;
    }

    // Rendering (main thread): section meshes rebuilt lazily when dirty.
    // (#3405) The micro LOD for a view distance in metres: 0 the near mesh, 1 the far one, 2 none.
    static int MicroLodFor(float distM);
    // (#3564) The section LOD for a view distance in metres: 0 the patterned mesh, 1 the shader's solid-colour switch.
    static int SectionLodFor(float distM);
    void draw(const Planetoid& body, const RenderContext& ctx, Shader shader);
    void drawDepth(const Planetoid& body, const RenderContext& ctx, Material& depth);
    int meshTriangles() const; // (#2451) triangles in the built section meshes (the art inventory)
    int glassTriangles() const; // (#2581) of those, the ones in the glass meshes (drawn in the translucent queue)
    int microTriangles() const; // (#3405) triangles in the built micro meshes
    int microFarTriangles() const; // (#3405) triangles in the built far LOD micro meshes
    void remeshAll();          // (#2452) every section rebuilt at its next draw
    // (#5690) The sections holding a cell of a part `changed` says yes to (an art model came or went). Asks every cell's part.
    void remeshWhere(const std::function<bool(const Part&)>& changed);
    void rebuildNow(const PlanetField* field) { rebuildDirty(field); } // (#3244 E8) benches: the dirty sections' mesh pass, synchronous, main thread
    // Worker-mesh test hooks (public: free tests cannot call private).
    struct SectionMeshCapture { std::vector<float> pos, nrm, sky; std::vector<unsigned char> col; std::vector<std::pair<size_t, size_t>> glassRanges; };
    void testBuildSection(Int3 key, SectionMeshCapture* capture) { buildSection(key, sections[key], sections[key].cells, nullptr, capture); }
    bool testSectionSnapshot(Int3 key, const PlanetField* field, SectionInput& out) const { return sectionSnapshot(key, field, out); }
    std::vector<Int3> testSectionKeys() const { std::vector<Int3> keys; for (const auto& kv : sections) keys.push_back(kv.first); return keys; }
    uint32_t testSectionGen(Int3 key) const { auto it = sections.find(key); return it == sections.end() ? 0 : it->second.gen; }
    ~Plot();

    // Collision: push a sphere (body-local centre, radius in m) out of parts; returns true and the
    // body-local push and normal if it touched any. normalOut is the sum of the pushes' normals (a sphere on a floor against
    // a wall gets the 45-degree diagonal, no real surface); `contacts` (optional, up to 4) gets each push's own normal,
    // body-local, for clipping a velocity against every surface touched (#1732).
    struct Contacts { Vector3 n[4]; int count = 0; };
    // edgeWallCos > 0: a push along a normal tilted up less than that (the sphere's centre over a part's top edge) is made
    // level, as from a wall face: a capsule's upper spheres over an edge were lifted and the player rose and fell at walls.
    bool collideSphere(Vector3& bodyLocalCentre, float radius, Vector3& normalOut, Contacts* contacts = nullptr, float edgeWallCos = 0.0f) const;
    // The same from a double body-local centre, returning the push (body-local, m) rather than the moved centre (#1732): 60 km
    // out a float centre steps ~4 mm, and the difference of two such centres made the player's pushes jitter by that much a
    // frame (0.1-0.4 m/s kicks against a wall).
    // solidLadders (#1731): a ladder's frame pushes too (the player's own spheres), so a ladder with nothing behind it can't be
    // walked through; everything else passes ladders.
    bool collideSphereD(const DVec3& bodyLocalCentre, float radius, Vector3& pushOut, Vector3& normalOut, Contacts* contacts = nullptr, float edgeWallCos = 0.0f,
                        bool solidLadders = false) const;
    bool collideCells(Vector3& cellPos, float radiusCells, Vector3& normalOut, Contacts* contacts, float edgeWallCos, bool solidLadders = false) const; // (the shared part, in plot cell units)
    bool touchesPart(Vector3 bodyLocalCentre, float radius, PartType type) const; // (#1105) a sphere overlapping a cell of that part type (ladders)
    // Ray (body-local) against part cells: the nearest hit cell, its face normal (plot space), distance.
    bool raycast(Vector3 o, Vector3 d, float maxDist, Int3& cell, Int3& faceNormal, float& dist) const;
    bool raycast(const DVec3& o, Vector3 d, float maxDist, Int3& cell, Int3& faceNormal, float& dist) const; // (#1277) aim rays
    struct FineHit { Int3 cell{0,0,0}, bit{0,0,0}, face{0,0,0}; bool micro = false; int part = -1; float dist = 0.0f; }; // cell: the plot cell; bit: absolute plot bits (cell*16 + 0..15); face: the unit normal (plot space, integers) of the face the ray entered through; micro: the bit is a microblock (else a part's shape); part: part index when it is a part; dist: metres
    bool raycastFine(const DVec3& o, Vector3 d, float maxDist, FineHit& hit) const; // (#3405) o body-local, d body-local unit; nearest solid bit
    // (#2733) The occupied cells' bounding box (inclusive cell indices; min > max when there are none), kept by place and
    // remove. The queries above return early when they can't reach it: they walked the cell hash for every plot on the
    // body, so a step's cost grew with the plot count (54 meteorite plots tripled the player's step, #2691).
    Int3 cellMin() const { return boxMin; }
    Int3 cellMax() const { return boxMax; }
    // (#3564) The sphere over every occupied and micro cell, in plot metres; false when the plot holds none.
    bool bounds(Vector3& centre, float& radius) const;

private:
    Int3 boxMin{ 1, 1, 1 }, boxMax{ 0, 0, 0 };
    // (#3564) per-axis occupied-coord counts: the box bound of an axis is the map's first / last key, so remove()
    // shrinks the box in O(log n) per cell instead of walking every cell (rebuildBox).
    std::map<int, int> axisX, axisY, axisZ;
    void growBox(Int3 c);
    void shrinkBox(Int3 c); // (#3564) the incremental counterpart of growBox, called per removed cell
    void growMicroBox(Int3 c); // (#3405) the micro box over the cells holding bits (grow only)
    void rebuildBox();
    bool boxOverlaps(Vector3 cellPos, float rc) const; // the cells a sphere's loops visit (floor(p -+ rc)) meet the box
    // Worker-mesh generation state: edit ++gen | snapshot dirty=false,pending=true,erase dirtyKeys | drain one per key, newer replaces, drop gen<=drawnGen | upload only gen>drawnGen, drawnGen=gen, pending=(drawnGen!=gen) | rebuildNow/inline/empty ++gen first, drawnGen=gen, pending=false.
    struct Section { Mesh mesh{}; Mesh glass{}; bool dirty = false; bool built = false; std::vector<Int3> cells; uint32_t version = 0; uint32_t gen = 0; uint32_t drawnGen = 0; bool pending = false; }; // cells: (#3564) the occupied cells of this section (kept by place / remove); version: (#3652) the plot version at its last change
    struct SectionDone { Int3 key; uint32_t gen; std::shared_ptr<SectionMeshOut> out; };
    std::unordered_map<Int3, Section> sections;
    std::vector<Int3> dirtyKeys; // (#3564) the keys of the sections with dirty == true, each once
    std::vector<SectionChange> sectionRing; // (#3652) bounded ring of touched sections: kSectionRingCapacity entries, oldest overwritten
    uint64_t ringCount = 0;                 // (#3652) entries appended in total; entry n lives in slot n % kSectionRingCapacity
    friend void PlotFarSync(FarTileCache&, Plot&, const std::unordered_set<Int3>&, std::unordered_set<Int3>&); // (#5492)
    friend class PlotSet; // (#3652) adopt sets ringFloor with the version bump
    uint32_t ringFloor = 0;                 // (#3652) versions <= this are no longer held: writers that name no section bump it, cursors below read lost
    void touchSection(Int3 key); // makes the section if needed and marks it dirty (adds it to dirtyKeys once)
    int livePartCount = 0;
    void markDirty(Int3 cell);
    // Every dirty section in one pass over the cells. `field` (the body's, when it is a planet) gives each
    // cell its sky exposure (#216: parts underground took full sky light).
    void rebuildDirty(const PlanetField* field = nullptr);
    void buildSection(Int3 key, Section& s, const std::vector<Int3>& sectionCells, const PlanetField* field, const SectionMeshCapture* capture = nullptr);
    bool sectionSnapshot(Int3 key, const PlanetField* field, SectionInput& out) const;
    void uploadSectionMesh(Int3 key, Section& s, const SectionMeshOut& out, uint32_t gen);
    // (#3405) The micro meshes: built off the main thread (the job holds the state by shared_ptr, so a destroyed plot just
    // drops its results), uploaded here at the next draw.
    struct MicroJobState;
    std::shared_ptr<MicroJobState> microJobs;
    struct SectionJobState;
    std::shared_ptr<SectionJobState> sectionJobs;
    std::vector<SectionDone> sectionReady;
    std::unordered_map<Int3, Mesh> microMeshes;
    std::unordered_map<Int3, Mesh> microFarMeshes; // (#3405) the same sections downsampled, drawn past 48 m
    std::unordered_map<Int3, int> microLod; // (#3405) the last draw's micro LOD per section, so drawDepth (no eye) picks the mesh draw used
    void updateMicro(const PlanetField* field);
};

// (#5690) Main-thread section meshing per body per draw pass (ms); one section may overrun it.
constexpr double kPlotMeshBudgetMs = 12.0;
// First-build cap per meshDirty call (#6693); remeshes of built sections are not counted.
constexpr int kPlotFirstBuildsPerFrame = 4;
// What Planetoid::draw spends. Screenshot runs (--shot-*, --test-*, scenarios outside perf/) set it to
// kPlotMeshNoBudget, so a picture never shows a half-meshed plot.
constexpr double kPlotMeshNoBudget = 1e30;
inline double gPlotMeshBudgetMs = kPlotMeshBudgetMs;

// All plots of one body.
class PlotSet {
public:
    std::vector<std::unique_ptr<Plot>> plots;
    // The plot whose grid should take a part at a body-local point: an existing plot within
    // `reach` of it, or a new one anchored there (up = radial).
    Plot* plotFor(Vector3 bodyLocal, float reach, bool create, Vector3 facing = {});
    Plot* byId(uint32_t id);
    // A new plot anchored at a body-local point (up = radial), with this id (multiplayer, #330: a client makes the plot
    // the server made, the same frame from the same float origin). nullptr if the id is taken.
    Plot* createAt(uint32_t id, Vector3 bodyLocal, Vector3 facing = {});
    // (#5422) A new plot a player founds at a body-local point: createAt with the next id, then MarkFounded.
    Plot* found(Vector3 bodyLocal, Vector3 facing = {});
    // (#5422) Give a plot the next founding number (one that has a number keeps it). The number stays with the plot through
    // release / adopt (launch, land, dock), which change its id. Only the host's numbers count: a client's are the join blob's copy.
    static void MarkFounded(Plot& plot);
    // (#5422) The players' plots of this body, first founded first. Empty plots are left out (save drops them).
    std::vector<const Plot*> playerPlots() const;
    Plot* adopt(std::unique_ptr<Plot> plot);          // move a plot in (from another body), with a fresh id
    std::unique_ptr<Plot> release(Plot* plot);        // take one out
    int partCount() const;
    bool hasContent() const; // (#3405) some plot holds a part, a belt or microblock bits: what save() writes
    // bodyNetId (#3839): the owning body's netId picks the contraption section; 0 falls back to a plot id scan.
    // founded (#5422): write the founding numbers (false leaves them out); the join blob writes them (#5576)
    // blank (#5927): write emptied plots and their dead slots too (the join blob: a joiner needs their ids and part indices)
    void save(FILE* f, uint64_t bodyNetId = 0, bool founded = true, bool blank = false) const;
    bool load(FILE* f);
    // (#5690) Main thread, once a frame before the plots draw: rebuild dirty sections, nearest to eye (render space)
    // first, until budgetMs is spent (one at least). The rest keep their old mesh, or none, until a later frame.
    void meshDirty(const Planetoid& body, const DVec3& renderOrigin, Vector3 eye, double budgetMs);
    void farUpdate(const Planetoid& body, const RenderContext& ctx); // (#3564 B) add PlotSet::farUpdate: main thread - far tile frame state, jobs, upload
    const FarTileCache* farCache() const { return far.get(); } // (#5601) tests: whether a released plot is still held in the far cache
    FarTileCache* farCache() { return far.get(); } // (#5601) non-const: bakeTile is non-const (job thread)
    const std::unordered_set<Int3>* farPending() const; // (#5601) tests: tiles queued for re-bake; nullptr when no far jobs yet
private:
    // (#5870) The far passes (plotfar.h) read `far` from the set itself: the cache lives and dies with its PlotSet.
    friend void PlotSetFarDraw(const PlotSet&, const Planetoid&, const RenderContext&);
    friend void PlotSetFarDepth(const PlotSet&, const Planetoid&, const RenderContext&);
    uint32_t nextId = 1;
    std::shared_ptr<FarTileCache> far; // (#3564 B) lazy, like Plot::microJobs
    struct FarJobState; // add PlotSet::FarJobState
    std::shared_ptr<FarJobState> farJobs; // (#3564 B) like Plot::microJobs
};

// (#4881) The open share (0..1) of the sky over a body-local point under the plots' own blocks (Plot::microCellSky).
float Plots_SkyOpen(const PlotSet& set, Vector3 bodyLocal);

// (#3564) Counters the perf/parts-scale scenario reads: they only grow; the reader zeroes them (main thread).
struct PlotStats { long litDraws = 0, depthDraws = 0, sectionBuilds = 0, farDraws = 0, farTileDraws = 0, farTileTris = 0, byIdCalls = 0, farCellsRead = 0; double buildMs = 0.0; }; // byIdCalls (#3564 B): the linear-scan lookups the tests count
PlotStats& Plot_Stats();

// (#5492) Main thread: bring `cache`'s copy of one plot up to the plot, the tiles that need a new bake added to
// `dirtyOut`. PlotSet::farUpdate's per-plot step, on its own so a test can count what an edit reads without GL.
void PlotFarSync(FarTileCache& cache, Plot& p, const std::unordered_set<Int3>& tiles, std::unordered_set<Int3>& dirtyOut);

// (#3564) Plot-section cull: the section's centre in plot metres, the sphere holding it, and the test both
// passes run per section. A null frustum culls nothing.
Vector3 PlotSectionCentre(Int3 key);
constexpr float kPlotSectionRadiusM = 6.9282f; // half the diagonal of an 8 m cube
// (#3289) A free-moved cube is shifted by up to 15/16 cell in x and in z, so the draw culls pad their spheres by this.
constexpr float kFreeReachM = 1.4143f * 15.0f / 16.0f * kCellSize; // m
bool PlotSphereInFrustum(const Frustum* f, Vector3 centre, float radius);

// (#4876 step 1) Sub-plot regions: a region is a kRegionSections^3 group of sections (4x4x4 = 64 cells = 32 m).
// Region keys are Int3 on the section grid, floor-divided by kRegionSections (negatives down). Derived data only.
constexpr int kRegionSections = 4;   // sections per region edge
Int3 Plot_RegionOf(Int3 sectionKey); // region of a section key: floor-divide each axis by kRegionSections
Int3 Plot_RegionOfCell(Int3 cell);   // region of a cell: Plot_RegionOf of its section (kSectionCells = 16)

long Plot_SkyCellReads(); // (#5492) reads of a plot's cell map by section builds' light probes, only growing (main thread)
bool PartsProbe_On(); // (#3564) cached after the first call (#4862)
void PartsProbe_Refresh(); // (#4862) re-read RAYLIBGAME_PARTS_PROBE; for tests that change it mid-process

#endif
