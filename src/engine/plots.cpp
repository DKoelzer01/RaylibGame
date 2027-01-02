#include "plotsection.h"
#include "plots.h"
#include "micromesh.h" // (#3405) MicroSectionInput, the input of a section's micro mesh
#include "glcaps.h"
#include "gpumem.h"
#include "worldtypes.h"
#include "machinetiers.h"
#include "microtext.h"
#include "jobsystem.h" // (#3405) JobTag::ChunkMesh, the micro mesh jobs
#include "multiblock.h"
#include "netproto.h" // (#5128) the NewPlot heading test
#include "decor.h"
#include "contraption.h"
#include "translucent.h"
#include "uniformcache.h"
#include "profiler.h" // (#3564) the plot remesh / section build zones
#include "world.h" // (#3405) WorldJobs(): the shared worker pool the micro meshes are built on
#include "frustum.h" // (#3564) Frustum::sphereVisible, the plot-section cull

#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <map>
#include <mutex>
#include <random>
#include <string>
#include <set>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <sstream>
#include <thread>
#include <utility>

bool (*gPartArtModel)(PartType t) = nullptr; // (#2452) plots.h
bool (*gPartArtModelOf)(const Part& p) = nullptr; // (#2465) plots.h

// ---------------------------------------------------------------------------------------------
// Part definitions
// ---------------------------------------------------------------------------------------------

namespace {
// (#1881) Save names, in enum order: a new type gets its name here, where it goes in the enum.
constexpr const char* kPartSaveNames[] = {
    "Cube", "Block", "Slope", "Corner", "Beam2", "Beam4", "Beam8",
    "Conveyor", "Cable",
    "Chest", "Generator", "Furnace", "Macerator", "Battery",
    "Campfire", "Kiln", "CokeOven", "BlastFurnace", "Boiler", "ForgeHammer", "AlloySmelter", "SteamMacerator",
    "RocketEngine", "FuelTank", "Cockpit", "Guidance", "LandingLeg",
    "OreWasher", "Centrifuge", "WaterPump",
    "MvGenerator", "Electrolyzer", "ChemicalReactor", "Miner",
    "HvGenerator", "ArcFurnace", "Refinery", "PrecisionAssembler",
    "Farmland",
    "Fence", "Gate",
    "Cabin",
    "StationCore",
    "Slab", "Panel", "Pane", "Post",
    "Pipe", "Outlet",
    "FusionReactor", "MassDriver",
    "HandPump",
    "Torch",
    "Snare",
    "Meteorite",
    "PressurePlate", "GasVent",
    "Bed",
    "ClaimBanner", "ClaimBanner2", "ClaimBanner3", "ClaimBanner4",
    "Shaft", "Cogwheel", "LargeCogwheel", "Gearbox", "HandCrank", "StressGauge",
    "Millstone", "Saw", "Press",
    "WaterWheel", "Windmill",
    "LvLab", "MvLab", "HvLab",
    "ResearchTable", "ManaSiphon", "ManaDynamo",
    "Distillery", "EssenceTank", "Cauldron",
    "Ladder",
    "Lever",
    "RuinCache",
    // the ladder branch's parts, after staging's (#1271, #1427, #1614, #1429, #1734, #2071)
    "SteamEngine", "Dynamo", "Motor",
    "SteamLab",
    "Bloomery", "Bellows", "Anvil",
    "SteamAssembler",
    "LvAssembler",
    "Compressor", "Cutter",
    "Lathe", "Wiremill",
    "MbController", "MbCasing", "MbHatch",
    "TripHammer", "Mixer", "RotarySieve", "RotaryPump",
    "BoreholeRig", "LvBoreholeRig",
    "ManaMixer", "InfusionCoil",
    "Shrine", // (#2402)
    "TransmutationCircle", // (#2391)
    "TransmutationChamberLv", "TransmutationChamberMv", // (#2392)
    "Hatch", "Airlock", // (#1275)
    "Piston", // (#3839) last type, enum order.
    "Table", "Shelf", "Bench", "Seat", // (#3775) appended
    "ValleyRoof", // (#3727) appended
    // (#3244)
    "Slab2", "Slope2", "Corner2", "Pane2", "Panel2", "Stair", "Arch", "Column", "WindowFrame", "Decor", "DecorTall",
    "SlopeLow", // (#3244 R4)
    "Brace", // (#3244 P4)
    "Board", // (#3244)
    "LaunchPad", // (#4326) appended
    "StationHabitat", "StationStorage", "StationPower", "DockingPort", // (#1275) appended
    "TreeFarm", // (#4325) appended
    "Bearing", // (#3839) appended
    "GantryShaft", "GantryCarriage", // (#3839) appended
    "SawHead", // (#6060) appended
    "SteamTurbine", "Alternator", // (#5966) appended
    "RockTug", // (#1279) appended
    "AnchorStone", // (#6727) appended
    "StorageController", "StorageDrive", "StorageInterface", "StorageTerminal", // (#3815) appended
    "GlyphCrusher", // (#3794) appended
    "GlyphMover", // (#3794) appended
};
static_assert(sizeof(kPartSaveNames) / sizeof(kPartSaveNames[0]) == (size_t)PartType::Count, "a part type without a save name (kPartSaveNames)");
std::vector<PartType> gPalette; // empty: identity
}

const char* PartSaveName(PartType t) { return t < PartType::Count ? kPartSaveNames[(int)t] : "-"; }
PartType PartFromSaveName(const std::string& name) {
    for (int t = 0; t < (int)PartType::Count; ++t) if (name == kPartSaveNames[t]) return (PartType)t;
    return PartType::Count;
}
std::string PartPalette_Line() {
    std::string s = "part_palette " + std::to_string((int)PartType::Count);
    for (const char* n : kPartSaveNames) { s += ' '; s += n; }
    return s;
}
bool PartPalette_Parse(const std::string& line, std::vector<PartType>& out) {
    std::istringstream in(line);
    std::string tag; int n = 0;
    if (!(in >> tag >> n) || tag != "part_palette" || n < 0 || n > 4096) return false;
    out.assign(n, PartType::Count);
    for (int i = 0; i < n; ++i) { std::string name; if (!(in >> name)) return false; out[i] = PartFromSaveName(name); }
    return true;
}
void PartPalette_Set(std::vector<PartType> map) { gPalette = std::move(map); }
PartType PartPalette_MapWith(const std::vector<PartType>& map, int saved) {
    if (map.empty()) return saved >= 0 && saved < (int)PartType::Count ? (PartType)saved : PartType::Count;
    return saved >= 0 && saved < (int)map.size() ? map[saved] : PartType::Count;
}
PartType PartPalette_Map(int saved) { return PartPalette_MapWith(gPalette, saved); }

// The order of save version 13 and older (and of blueprints before names), frozen: never edit it. A new type goes in
// kPartSaveNames; this keeps mapping the old numbers.
const char* PartPalette_V13Line() {
    return "part_palette 84 Cube Block Slope Corner Beam2 Beam4 Beam8 Conveyor Cable Chest Generator Furnace Macerator Battery "
           "Campfire Kiln CokeOven BlastFurnace Boiler ForgeHammer AlloySmelter SteamMacerator RocketEngine FuelTank Cockpit "
           "Guidance LandingLeg OreWasher Centrifuge WaterPump MvGenerator Electrolyzer ChemicalReactor Miner HvGenerator "
           "ArcFurnace Refinery PrecisionAssembler Farmland Fence Gate Cabin StationCore Slab Panel Pane Post Pipe Outlet "
           "FusionReactor MassDriver HandPump Torch Snare Meteorite PressurePlate GasVent Bed ClaimBanner ClaimBanner2 "
           "ClaimBanner3 ClaimBanner4 Shaft Cogwheel LargeCogwheel Gearbox HandCrank StressGauge Millstone Saw Press "
           "WaterWheel Windmill LvLab MvLab HvLab ResearchTable ManaSiphon ManaDynamo Distillery EssenceTank Cauldron Ladder Lever";
}
const std::vector<PartType>& PartPalette_V13() {
    static const std::vector<PartType> map = [] { std::vector<PartType> m; PartPalette_Parse(PartPalette_V13Line(), m); return m; }();
    return map;
}

const char* PartName(PartType t) {
    switch (t) {
        case PartType::Cube: return "cube";
        case PartType::Block: return "block";
        case PartType::Slope: return "slope";
        case PartType::Corner: return "corner";
        case PartType::Beam2: return "beam 1 m";
        case PartType::Beam4: return "beam 2 m";
        case PartType::Beam8: return "beam 4 m";
        case PartType::Slab: return "slab";
        case PartType::Panel: return "panel";
        case PartType::Pane: return "pane";
        case PartType::Post: return "post";
        case PartType::Conveyor: return "conveyor";
        case PartType::Pipe: return "water pipe";
        case PartType::Outlet: return "water outlet";
        case PartType::Cable: return "cable";
        case PartType::Chest: return "chest";
        case PartType::Generator: return "generator";
        case PartType::Furnace: return "furnace";
        case PartType::Macerator: return "macerator";
        case PartType::Battery: return "battery";
        case PartType::Campfire: return "campfire";
        case PartType::Kiln: return "kiln";
        case PartType::CokeOven: return "coke oven";
        case PartType::BlastFurnace: return "blast furnace";
        case PartType::Boiler: return "steam boiler";
        case PartType::ForgeHammer: return "forge hammer";
        case PartType::AlloySmelter: return "alloy smelter";
        case PartType::SteamMacerator: return "steam macerator";
        case PartType::RocketEngine: return "rocket engine";
        case PartType::FuelTank: return "fuel tank";
        case PartType::Cockpit: return "cockpit";
        case PartType::Guidance: return "guidance computer";
        case PartType::LandingLeg: return "landing leg";
        case PartType::OreWasher: return "ore washer";
        case PartType::Centrifuge: return "centrifuge";
        case PartType::WaterPump: return "water pump";
        case PartType::MvGenerator: return "MV generator";
        case PartType::Electrolyzer: return "electrolyzer";
        case PartType::ChemicalReactor: return "chemical reactor";
        case PartType::Miner: return "miner";
        case PartType::HvGenerator: return "HV generator";
        case PartType::ArcFurnace: return "arc furnace";
        case PartType::Refinery: return "refinery";
        case PartType::PrecisionAssembler: return "precision assembler";
        case PartType::LvLab: return "LV lab"; case PartType::MvLab: return "MV lab"; case PartType::HvLab: return "HV lab"; // (#1193)
        case PartType::ResearchTable: return "research table"; case PartType::ManaSiphon: return "mana siphon"; case PartType::ManaDynamo: return "mana dynamo"; // (#1252)
        case PartType::AnchorStone: return "anchor stone"; // (#6727)
        case PartType::GlyphCrusher: return "glyph crusher"; // (#3794)
        case PartType::GlyphMover: return "glyph mover"; // (#3794)
        case PartType::Distillery: return "distillery"; case PartType::EssenceTank: return "essence tank"; case PartType::Cauldron: return "cauldron"; // (#1254)
        case PartType::Ladder: return "ladder"; // (#1105)
        case PartType::Lever: return "lever"; // (#1641 slice 2c)
        case PartType::Shrine: return "shrine"; // (#2402)
        case PartType::TransmutationCircle: return "transmutation circle"; // (#2391)
        case PartType::TransmutationChamberLv: return "LV transmutation chamber"; // (#2392)
        case PartType::TransmutationChamberMv: return "MV transmutation chamber";
        case PartType::Hatch: return "hatch"; case PartType::Airlock: return "airlock"; // (#1275)
        case PartType::Piston: return "piston"; // (#3839)
        case PartType::Bearing: return "bearing"; // (#3839)
        case PartType::GantryShaft: return "gantry shaft"; case PartType::GantryCarriage: return "gantry carriage"; // (#3839)
        case PartType::SawHead: return "saw head"; // (#6060)
        case PartType::RuinCache: return "sealed cache"; // (#2072)
        case PartType::SteamLab: return "steam lab"; // (#1271 L6)
        case PartType::Bloomery: return "bloomery"; case PartType::Bellows: return "bellows"; case PartType::Anvil: return "anvil"; // (#1271 L2)
        case PartType::SteamAssembler: return "steam assembler"; // (#1271 L6b-2)
        case PartType::LvAssembler: return "LV assembler"; // (#1271 L6c)
        case PartType::Compressor: return "compressor"; case PartType::Cutter: return "cutter"; // (#1427 L7e)
        case PartType::Lathe: return "lathe"; case PartType::Wiremill: return "wiremill"; // (#1614)
        case PartType::TripHammer: return "trip hammer"; case PartType::Mixer: return "mixer"; case PartType::RotarySieve: return "rotary sieve"; case PartType::RotaryPump: return "rotary pump"; // (#1734)
        case PartType::BoreholeRig: return "borehole rig"; case PartType::LvBoreholeRig: return "LV borehole rig"; // (#2071)
        case PartType::MbController: return "multiblock controller"; case PartType::MbCasing: return "machine casing"; case PartType::MbHatch: return "machine hatch"; // (#1429)
        case PartType::FusionReactor: return "fusion reactor";
        case PartType::MassDriver: return "mass driver";
        case PartType::HandPump: return "hand pump";
        case PartType::Torch: return "torch";
        case PartType::Snare: return "snare";
        case PartType::Bed: return "bed";
        case PartType::Table: return "table"; case PartType::Shelf: return "shelf"; case PartType::Bench: return "bench"; case PartType::Seat: return "seat"; // (#3775)
        case PartType::ValleyRoof: return "valley roof"; // (#3727)
        case PartType::LaunchPad: return "launch pad"; // (#4326)
        case PartType::StationHabitat: return "station habitat"; case PartType::StationStorage: return "station storage"; // (#1275)
        case PartType::StationPower: return "station power"; case PartType::DockingPort: return "docking port"; // (#1275)
        case PartType::TreeFarm: return "tree farm"; // (#4325)
        case PartType::RockTug: return "rock tug"; // (#1279)
        case PartType::StorageController: return "storage controller"; case PartType::StorageDrive: return "storage drive"; // (#3815)
        case PartType::StorageInterface: return "storage interface"; case PartType::StorageTerminal: return "storage terminal";
        case PartType::ClaimBanner: return "claim banner"; case PartType::ClaimBanner2: return "bronze claim banner";
        case PartType::ClaimBanner3: return "steel claim banner"; case PartType::ClaimBanner4: return "titanium claim banner";
        case PartType::Meteorite: return "meteorite";
        case PartType::ManaMixer: return "mana mixer"; case PartType::InfusionCoil: return "infusion coil"; // (#2393)
        case PartType::PressurePlate: return "pressure plate";
        case PartType::GasVent: return "gas vent";
        case PartType::Farmland: return "farmland";
        case PartType::Fence: return "fence";
        case PartType::Gate: return "gate";
        case PartType::Cabin: return "cabin";
        case PartType::StationCore: return "station_core";
        case PartType::Shaft: return "shaft"; // (#1269)
        case PartType::Cogwheel: return "cogwheel";
        case PartType::LargeCogwheel: return "large cogwheel";
        case PartType::Gearbox: return "gearbox";
        case PartType::HandCrank: return "hand crank";
        case PartType::StressGauge: return "stress gauge";
        case PartType::Millstone: return "millstone";
        case PartType::Saw: return "mechanical saw";
        case PartType::Press: return "mechanical press";
        case PartType::WaterWheel: return "water wheel"; // (#1270)
        case PartType::Windmill: return "windmill";
        case PartType::SteamEngine: return "steam engine"; // (#1271 L3)
        case PartType::Dynamo: return "dynamo";
        case PartType::Motor: return "electric motor";
        case PartType::SteamTurbine: return "steam turbine"; case PartType::Alternator: return "alternator"; // (#5966)
        case PartType::Slab2: return "Slab 2x2";
        case PartType::Slope2: return "Slope 2x2";
        case PartType::Corner2: return "Corner 2x2";
        case PartType::Pane2: return "Pane 1 m";
        case PartType::Panel2: return "Panel 1 m";
        case PartType::Stair: return "Stair";
        case PartType::Arch: return "Arch";
        case PartType::Column: return "Column";
        case PartType::WindowFrame: return "Window frame";
        case PartType::Decor: return "Decor";
        case PartType::DecorTall: return "Decor (tall)";
        case PartType::SlopeLow: return "Slope 2:1";
        case PartType::Brace: return "Brace";
        case PartType::Board: return "Board";
        default: return "?";
    }
}
int PartCostCount(PartType t) {
    switch (t) {
        case PartType::Block: return 4;
        case PartType::Beam2: return 2; // beams are placed as single cubes (#200): one item a cell, as a cube
        case PartType::Beam4: return 4;
        case PartType::Beam8: return 8;
        case PartType::Slab2: return 2; case PartType::Slope2: return 4; case PartType::Corner2: return 3; // (#3244 E3) guessed
        case PartType::Pane2: return 1; case PartType::Panel2: return 2; case PartType::Stair: return 4;
        case PartType::Arch: return 2; case PartType::Column: return 4; case PartType::WindowFrame: return 2;
        case PartType::SlopeLow: return 6; // (#3244 R4) guessed
        case PartType::Board: return 1; // (#3244) one cell of material
        default: return 1; // cube, slope, corner; connectors and machines: one of their own item
    }
}
const char* PartMachineName(PartType t) {
    switch (t) {
        case PartType::Chest: return "chest";
        case PartType::Generator: return "generator";
        case PartType::Furnace: return "furnace";
        case PartType::RockTug: return "rock_tug"; // (#1279)
        case PartType::Macerator: return "macerator";
        case PartType::Battery: return "battery";
        case PartType::Campfire: return "campfire";
        case PartType::Kiln: return "kiln";
        case PartType::CokeOven: return "coke_oven";
        case PartType::BlastFurnace: return "blast_furnace";
        case PartType::Boiler: return "boiler";
        case PartType::ForgeHammer: return "forge_hammer";
        case PartType::AlloySmelter: return "alloy_smelter";
        case PartType::SteamMacerator: return "steam_macerator";
        case PartType::OreWasher: return "ore_washer";
        case PartType::Centrifuge: return "centrifuge";
        case PartType::WaterPump: return "water_pump";
        case PartType::MvGenerator: return "mv_generator";
        case PartType::Electrolyzer: return "electrolyzer";
        case PartType::ChemicalReactor: return "chemical_reactor";
        case PartType::Miner: return "miner";
        case PartType::HvGenerator: return "hv_generator";
        case PartType::ArcFurnace: return "arc_furnace";
        case PartType::Refinery: return "refinery";
        case PartType::PrecisionAssembler: return "precision_assembler";
        case PartType::LvLab: return "lv_lab"; case PartType::MvLab: return "mv_lab"; case PartType::HvLab: return "hv_lab"; // (#1193)
        case PartType::ResearchTable: return "research_table"; case PartType::ManaSiphon: return "mana_siphon"; case PartType::ManaDynamo: return "mana_dynamo"; // (#1252)
        case PartType::Distillery: return "distillery"; case PartType::EssenceTank: return "essence_tank"; case PartType::Cauldron: return "cauldron"; // (#1254)
        case PartType::Ladder: return "ladder"; // (#1105)
        case PartType::SteamLab: return "steam_lab"; // (#1271 L6)
        case PartType::Bloomery: return "bloomery"; case PartType::Bellows: return "bellows"; case PartType::Anvil: return "anvil"; // (#1271 L2)
        case PartType::SteamAssembler: return "steam_assembler"; // (#1271 L6b-2)
        case PartType::LvAssembler: return "lv_assembler"; // (#1271 L6c)
        case PartType::Compressor: return "compressor"; case PartType::Cutter: return "cutter"; // (#1427 L7e)
        case PartType::Lathe: return "lathe"; case PartType::Wiremill: return "wiremill"; // (#1614)
        case PartType::TripHammer: return "trip_hammer"; case PartType::Mixer: return "mixer"; case PartType::RotarySieve: return "rotary_sieve"; case PartType::RotaryPump: return "rotary_pump"; // (#1734)
        case PartType::BoreholeRig: return "borehole_rig"; case PartType::LvBoreholeRig: return "lv_borehole_rig"; // (#2071)
        case PartType::TreeFarm: return "tree_farm"; // (#4325)
        case PartType::FusionReactor: return "fusion_reactor";
        case PartType::MassDriver: return "mass_driver";
        case PartType::Millstone: return "millstone"; // (#1269) rotation-driven
        case PartType::Saw: return "mechanical_saw";
        case PartType::Press: return "mechanical_press";
        case PartType::SteamEngine: return "steam_engine"; // (#1271 L3)
        case PartType::Dynamo: return "dynamo";
        case PartType::Motor: return "electric_motor";
        case PartType::SteamTurbine: return "steam_turbine"; case PartType::Alternator: return "alternator"; // (#5966)
        case PartType::ManaMixer: return "mana_mixer"; case PartType::InfusionCoil: return "infusion_coil"; // (#2393)
        case PartType::TransmutationCircle: return "transmutation_circle"; // (#2391)
        case PartType::TransmutationChamberLv: return "transmutation_chamber_lv"; // (#2392)
        case PartType::TransmutationChamberMv: return "transmutation_chamber_mv";
        case PartType::GlyphCrusher: return "glyph_crusher"; // (#3794)
        case PartType::GlyphMover: return "glyph_mover"; // (#3794)
        case PartType::StorageController: return "storage_controller";
        default: return nullptr;
    }
}
const char* PartCostItem(PartType t) {
    switch (t) {

        case PartType::Conveyor: return "conveyor";
        case PartType::Pipe: return "pipe";
        case PartType::Outlet: return "water_outlet";
        case PartType::Cable: return "cable";
        case PartType::Furnace: return "electric_furnace"; // the item; "furnace" is its recipe map
        case PartType::Farmland: return "farmland";
        case PartType::Fence: return "fence";
        case PartType::Gate: return "gate";
        case PartType::Cabin: return "cabin";
        case PartType::StationCore: return "station_core";
        case PartType::RocketEngine: return "rocket_engine";
        case PartType::FuelTank: return "fuel_tank";
        case PartType::Cockpit: return "cockpit";
        case PartType::Guidance: return "guidance_computer";
        case PartType::LandingLeg: return "landing_leg";
        case PartType::HandPump: return "hand_pump"; // not a machine: no factory entry (#280)
        case PartType::AnchorStone: return "anchor_stone"; // (#6727) not a machine: placed from the hand
        case PartType::Torch: return "torch"; // placed from the hand (#218)
        case PartType::Snare: return "snare"; // placed from the hand (#176)
        case PartType::Bed: return "bed"; // (#800)
        case PartType::Shrine: return "shrine"; // (#2402) placed from the hand
        case PartType::Hatch: return "hatch"; case PartType::Airlock: return "airlock"; // (#1275) placed from the hand
        case PartType::Piston: return "piston"; // (#3839)
        case PartType::Bearing: return "bearing"; // (#3839)
        case PartType::GantryShaft: return "gantry_shaft"; case PartType::GantryCarriage: return "gantry_carriage"; // (#3839)
        case PartType::SawHead: return "saw_head"; // (#6060)
        case PartType::StorageController: return "storage_controller"; case PartType::StorageDrive: return "storage_drive"; // (#3815)
        case PartType::StorageInterface: return "storage_interface"; case PartType::StorageTerminal: return "storage_terminal"; // (#3815)
        case PartType::LaunchPad: return "launch_pad"; // (#4326) placed from the hand
        case PartType::StationHabitat: return "station_habitat"; case PartType::StationStorage: return "station_storage"; // (#1275)
        case PartType::StationPower: return "station_power"; case PartType::DockingPort: return "docking_port"; // (#1275)
        case PartType::Table: return "table"; case PartType::Shelf: return "shelf"; case PartType::Bench: return "bench"; case PartType::Seat: return "seat"; // (#3775)
        case PartType::ClaimBanner: return "claim_banner"; case PartType::ClaimBanner2: return "bronze_claim_banner"; // (#343)
        case PartType::ClaimBanner3: return "steel_claim_banner"; case PartType::ClaimBanner4: return "titanium_claim_banner";
        case PartType::Meteorite: return "nickel_iron_ore"; // what it is made of (breaking it gives more: buildtool.cpp, #177)
        case PartType::PressurePlate: case PartType::GasVent: return "stone"; // dungeon traps (#719): broken, a stone back
        case PartType::Lever: return "stone"; // (#1641 slice 2c) a dungeon lever (not placed from the hand; never broken)
        case PartType::RuinCache: return "stone"; // (#2072) placed by ruins only; never broken
        case PartType::Shaft: return "shaft"; // (#1269)
        case PartType::Cogwheel: return "cogwheel";
        case PartType::LargeCogwheel: return "large_cogwheel";
        case PartType::Gearbox: return "gearbox";
        case PartType::HandCrank: return "hand_crank";
        case PartType::StressGauge: return "stress_gauge";
        case PartType::WaterWheel: return "water_wheel"; // (#1270)
        case PartType::Windmill: return "windmill";
        case PartType::MbController: case PartType::MbCasing: case PartType::MbHatch: { // (#1429) the first of the role's list (PartItem gives the part's own)
            const char* id = Multiblock_PartItem(t, 0);
            return *id ? id : "stone_brick";
        }
        case PartType::Pane2: return "glass"; // (#3244 E3) guessed
        default: { const char* m = PartMachineName(t); return m ? m : "stone_brick"; } // shapes: material 0 (#1090: was concrete)
    }
}

namespace {
    // Saves store a part's index here: keep the order, and relabel a slot rather than remove it (#1098). An item listed
    // twice is built from its first slot (BuildMaterialForItem); the later one only keeps old parts.
    const BuildMaterial kBuildMaterials[] = {
        { "stone_brick", "Stone brick", { 122, 122, 128, 255 } }, // #1090: was lunacrete ("concrete", gone from the planet); its parts become stone brick
        { "stone_brick", "Stone brick", { 122, 122, 128, 255 } }, // #1098: was raw "stone" (old parts keep the slot)
        { "iron_plate", "Iron", { 118, 122, 130, 255 } },
        { "glass", "Glass", { 172, 212, 226, 255 } },
        { "stone_brick", "Stone brick", { 122, 122, 128, 255 } }, // #1098: was "dirt" (loose ground is terrain only); old parts become stone brick
        { "heat_shield_tile", "Heat shield", { 45, 42, 40, 255 } },  // survives re-entry on a rocket's leading face
        // Building variety (M21): planks from each tree species, stone kinds from the ground, kiln bricks.
        { "oak_planks", "Oak", { 158, 112, 66, 255 } },
        { "birch_planks", "Birch", { 214, 196, 152, 255 } },
        { "pine_planks", "Pine", { 176, 132, 82, 255 } },
        { "maple_planks", "Maple", { 182, 104, 78, 255 } },
        { "spruce_planks", "Spruce", { 112, 82, 58, 255 } },
        { "granite_brick", "Granite brick", { 168, 146, 140, 255 } },
        { "basalt_brick", "Basalt brick", { 62, 62, 68, 255 } },
        { "sandstone_brick", "Sandstone brick", { 212, 182, 132, 255 } },
        { "limestone_brick", "Limestone brick", { 206, 202, 186, 255 } },
        { "marble_brick", "Marble brick", { 236, 234, 230, 255 } },
        { "brick", "Brick", { 158, 74, 52, 255 } },
        // Decoration (M22): plaster in eight dye colours, stained glass, lamps, polished gems.
        { "white_plaster", "White plaster", { 236, 234, 226, 255 } },
        { "black_plaster", "Black plaster", { 40, 40, 44, 255 } },
        { "red_plaster", "Red plaster", { 178, 52, 46, 255 } },
        { "orange_plaster", "Orange plaster", { 222, 128, 48, 255 } },
        { "yellow_plaster", "Yellow plaster", { 232, 200, 70, 255 } },
        { "green_plaster", "Green plaster", { 84, 142, 66, 255 } },
        { "blue_plaster", "Blue plaster", { 58, 92, 172, 255 } },
        { "purple_plaster", "Purple plaster", { 124, 70, 150, 255 } },
        { "red_glass", "Red glass", { 210, 110, 110, 255 } },
        { "yellow_glass", "Yellow glass", { 236, 218, 120, 255 } },
        { "green_glass", "Green glass", { 130, 200, 130, 255 } },
        { "blue_glass", "Blue glass", { 120, 150, 222, 255 } },
        { "lamp", "Lamp", { 255, 244, 200, 255 } },
        { "quartz_block", "Quartz", { 240, 236, 244, 255 } },
        { "amethyst_block", "Amethyst", { 150, 100, 200, 255 } },
        { "ruby_block", "Ruby", { 196, 40, 70, 255 } },
        { "sapphire_block", "Sapphire", { 50, 80, 196, 255 } },
        { "emerald_block", "Emerald", { 40, 176, 110, 255 } },
        // Raw resources as blocks (playtest 4): logs of each wood (bark colours), clay, ice and coal.
        { "oak_log", "Oak log", { 92, 66, 42, 255 } },
        { "birch_log", "Birch log", { 226, 222, 210, 255 } },
        { "maple_log", "Maple log", { 110, 64, 50, 255 } },
        { "pine_log", "Pine log", { 104, 74, 50, 255 } },
        { "spruce_log", "Spruce log", { 70, 52, 40, 255 } },
        { "brick", "Brick", { 158, 74, 52, 255 } }, // #1098: was "clay" (terrain only); old parts become fired brick
        { "ice", "Ice", { 176, 214, 240, 255 } },
        { "coal", "Coal", { 36, 36, 40, 255 } },
        // (#1474) The gems of the formations, appended (parts save the index).
        { "peridot_block", "Peridot", { 140, 190, 40, 255 } },
        { "obsidian_block", "Obsidian", { 30, 26, 36, 255 } },
        { "diamond_block", "Diamond", { 220, 236, 244, 255 } },
        // (#3244 E5) Nine more building materials, appended (parts save the index).
        { "slate", "Slate", { 88, 94, 104, 255 } },
        { "thatch", "Thatch", { 214, 186, 110, 255 } },
        { "mossy_stone_brick", "Mossy stone brick", { 118, 130, 108, 255 } },
        { "rusted_iron_plate", "Rusted iron plate", { 150, 92, 60, 255 } },
        { "vines", "Vines", { 62, 104, 54, 255 } },
        { "brass", "Brass", { 206, 168, 84, 255 } },
        { "composite_panel", "Composite panel", { 226, 224, 216, 255 } },
        { "glow_crystal", "Glow crystal", { 110, 220, 230, 255 } },
        { "cracked_marble", "Cracked marble", { 210, 208, 204, 255 } },
    };
}
int BuildMaterialCount() { return (int)(sizeof(kBuildMaterials) / sizeof(kBuildMaterials[0])); }
const BuildMaterial& GetBuildMaterial(int i) { return kBuildMaterials[std::clamp(i, 0, BuildMaterialCount() - 1)]; }
int BuildMaterialForItem(const char* item) {
    for (int i = 0; i < BuildMaterialCount(); ++i) if (strcmp(kBuildMaterials[i].item, item) == 0) return i;
    return -1;
}
const char* MetalPartItem(PartType t, int material) { // (#5636, #5966)
    if (material != 1 && material != 2) return nullptr;
    const bool steel = material == 2;
    switch (t) {
    case PartType::Shaft: return steel ? "steel_shaft" : "iron_shaft";
    case PartType::Cogwheel: return steel ? "steel_cogwheel" : "iron_cogwheel";
    case PartType::LargeCogwheel: return steel ? "steel_large_cogwheel" : "iron_large_cogwheel";
    case PartType::Gearbox: return steel ? "steel_gearbox" : "iron_gearbox";
    default: return nullptr;
    }
}
bool MetalPart_ItemType(const std::string& item, PartType& t, int& material) {
    for (const PartType k : { PartType::Shaft, PartType::Cogwheel, PartType::LargeCogwheel, PartType::Gearbox })
        for (const int m : { 1, 2 })
            if (item == MetalPartItem(k, m)) { t = k; material = m; return true; }
    return false;
}
const char* PartItem(const Part& p) {
    if (IsMetalPart(p)) return MetalPartItem(p.type, p.material); // (#5636)
    if (IsShape(p.type) || p.type == PartType::Arch || p.type == PartType::Column || p.type == PartType::WindowFrame) // (#3244 E3): built from a material like shapes
        return GetBuildMaterial(p.material).item;
    if (p.type == PartType::Decor || p.type == PartType::DecorTall) { // (#3244 E3): the catalog entry's item; stone brick when out of range
        const DecorEntry* e = (p.material < Decor_Count()) ? Decor_Get((int)p.material) : nullptr;
        return e ? e->item.c_str() : "stone_brick";
    }
    if (IsMultiblockPart(p.type)) { const char* id = Multiblock_PartItem(p.type, p.material); if (*id) return id; } // (#1429)
    if (p.type == PartType::Anvil && p.material > 0) return p.material == 1 ? "steel_anvil" : "tungsten_steel_anvil"; // (#5043) the anvil's steps are items of their own (no tier family)
    if (p.material > 0 && IsMachine(p.type)) { // (#1427 L7a) a tiered machine's variant: its step in the material
        static std::mutex m;
        static std::map<std::pair<int, int>, std::string> names; // (nodes never move: the pointers stay good)
        std::lock_guard<std::mutex> lock(m);
        auto it = names.find({ (int)p.type, (int)p.material });
        if (it == names.end()) it = names.emplace(std::make_pair((int)p.type, (int)p.material), MachineTiers_VariantItem(p.type, p.material)).first;
        if (!it->second.empty()) return it->second.c_str();
    }
    return PartCostItem(p.type);
}
static Color PartColor(PartType t) {
    switch (t) {

        case PartType::Block: return { 150, 148, 142, 255 };
        case PartType::Conveyor: return { 60, 62, 66, 255 };
        case PartType::Pipe: return { 96, 116, 140, 255 };
        case PartType::Outlet: return { 60, 120, 190, 255 };
        case PartType::Cable: return { 184, 110, 60, 255 };       // copper
        case PartType::Chest: return { 150, 105, 60, 255 };       // wood
        case PartType::Generator: return { 180, 60, 45, 255 };
        case PartType::Furnace: return { 95, 92, 88, 255 };
        case PartType::Macerator: return { 70, 110, 150, 255 };
        case PartType::Battery: return { 210, 180, 60, 255 };
        case PartType::Campfire: return { 62, 58, 54, 255 }; // ash (#552: it was a brick block)
        case PartType::Kiln: return { 150, 95, 70, 255 };
        case PartType::CokeOven: return { 120, 80, 60, 255 };
        case PartType::BlastFurnace: return { 90, 70, 70, 255 };
        case PartType::Boiler: return { 160, 110, 60, 255 };
        case PartType::ForgeHammer: return { 150, 120, 70, 255 };
        case PartType::AlloySmelter: return { 170, 110, 70, 255 };
        case PartType::SteamMacerator: return { 140, 120, 90, 255 };
        case PartType::RocketEngine: return { 70, 72, 80, 255 };
        case PartType::FuelTank: return { 220, 222, 226, 255 };
        case PartType::Cockpit: return { 60, 120, 170, 255 };
        case PartType::Guidance: return { 40, 140, 90, 255 };
        case PartType::LandingLeg: return { 150, 150, 150, 255 };
        case PartType::OreWasher: return { 70, 120, 170, 255 };
        case PartType::Centrifuge: return { 160, 160, 170, 255 };
        case PartType::WaterPump: return { 50, 90, 160, 255 };
        case PartType::MvGenerator: return { 200, 90, 50, 255 };
        case PartType::Electrolyzer: return { 180, 180, 80, 255 };
        case PartType::ChemicalReactor: return { 120, 160, 120, 255 };
        case PartType::Miner: return { 110, 90, 70, 255 };
        case PartType::HvGenerator: return { 210, 60, 60, 255 };
        case PartType::ArcFurnace: return { 90, 90, 110, 255 };
        case PartType::Refinery: return { 140, 110, 160, 255 };
        case PartType::PrecisionAssembler: return { 100, 140, 180, 255 };
        case PartType::LvLab: case PartType::MvLab: case PartType::HvLab: case PartType::SteamLab: return { 210, 210, 200, 255 }; // (#1193) a white research lab
        case PartType::ResearchTable: return { 150, 110, 70, 255 }; case PartType::ManaSiphon: return { 120, 100, 190, 255 }; case PartType::ManaDynamo: return { 90, 90, 140, 255 }; // (#1252) wood, violet, dark steel
        case PartType::AnchorStone: return { 130, 130, 135, 255 }; // (#6727) stone grey
        case PartType::GlyphCrusher: return { 110, 90, 170, 255 }; // (#3794) violet
        case PartType::GlyphMover: return { 150, 120, 200, 255 }; // (#3794) violet
        case PartType::Distillery: return { 160, 120, 80, 255 }; case PartType::EssenceTank: return { 170, 190, 200, 255 }; case PartType::Cauldron: return { 60, 60, 66, 255 }; // (#1254) copper, glass, iron
        case PartType::Ladder: return { 160, 115, 70, 255 }; // (#1105) planks
        case PartType::Lever: return { 74, 70, 66, 255 }; // (#1641 slice 2c) dark iron
        case PartType::Shrine: return { 176, 170, 200, 255 }; // (#2402) pale stone with a violet cast
        case PartType::Hatch: return { 150, 156, 164, 255 }; case PartType::Airlock: return { 196, 150, 70, 255 }; // (#1275) pale steel; amber-marked
        case PartType::Piston: return { 150, 152, 160, 255 }; // (#3839) steel grey
        case PartType::Bearing: return { 112, 116, 128, 255 }; // (#3839) GUESS dark iron
        case PartType::GantryShaft: return { 150, 112, 70, 255 }; case PartType::GantryCarriage: return { 132, 120, 104, 255 }; // (#3839) GUESS
        case PartType::SawHead: return { 188, 192, 200, 255 }; // (#6060) GUESS bright steel
        case PartType::SteamTurbine: return { 98, 108, 134, 255 }; case PartType::Alternator: return { 176, 112, 72, 255 }; // (#5966) GUESS steel blue; copper
        case PartType::LaunchPad: return { 120, 122, 130, 255 }; // (#4326) GUESS dark steel
        case PartType::StationHabitat: return { 170, 178, 188, 255 }; case PartType::StationStorage: return { 165, 125, 75, 255 }; // (#1275) GUESS
        case PartType::StationPower: return { 210, 180, 60, 255 }; case PartType::DockingPort: return { 150, 165, 185, 255 }; // (#1275) GUESS
        case PartType::RockTug: return { 160, 170, 185, 255 }; // (#1279) the item colour
        case PartType::StorageController: return { 90, 110, 150, 255 }; case PartType::StorageDrive: return { 130, 140, 160, 255 }; // (#3815) GUESS
        case PartType::StorageInterface: return { 110, 130, 110, 255 }; case PartType::StorageTerminal: return { 150, 130, 90, 255 }; // (#3815) GUESS
        case PartType::RuinCache: return { 96, 84, 62, 255 }; // (#2072) old bronze-banded iron
        case PartType::FusionReactor: return { 200, 110, 240, 255 };
        case PartType::MassDriver: return { 150, 160, 185, 255 };
        case PartType::HandPump: return { 120, 90, 60, 255 };
        case PartType::Torch: return { 120, 85, 55, 255 };
        case PartType::Snare: return { 150, 120, 80, 255 };
        case PartType::Bed: return { 150, 62, 52, 255 }; // a red blanket (#800)
        case PartType::Table: return { 150, 110, 70, 255 }; case PartType::Shelf: return { 160, 115, 70, 255 }; // (#3775)
        case PartType::Bench: return { 146, 108, 68, 255 }; case PartType::Seat: return { 158, 112, 66, 255 };
        case PartType::ClaimBanner: return { 190, 70, 60, 255 }; case PartType::ClaimBanner2: return { 205, 140, 70, 255 }; // (#343) by tier
        case PartType::ClaimBanner3: return { 150, 160, 175, 255 }; case PartType::ClaimBanner4: return { 205, 180, 215, 255 };
        case PartType::Meteorite: return { 70, 62, 58, 255 };
        case PartType::ManaMixer: return { 110, 90, 170, 255 }; case PartType::InfusionCoil: return { 150, 120, 200, 255 }; // (#2393) violet: the magic machines
        case PartType::TransmutationCircle: return { 130, 100, 180, 255 }; // (#2391)
        case PartType::TransmutationChamberLv: return { 150, 110, 200, 255 }; // (#2392)
        case PartType::TransmutationChamberMv: return { 170, 120, 220, 255 };
        case PartType::PressurePlate: return { 122, 116, 106, 255 }; // a shade off the floor's stone: a careful eye sees it
        case PartType::GasVent: return { 96, 110, 70, 255 };         // a mossy grate
        case PartType::Farmland: return { 86, 60, 38, 255 };
        case PartType::Fence: return { 130, 95, 60, 255 };
        case PartType::Gate: return { 165, 120, 70, 255 };
        case PartType::Cabin: return { 200, 205, 215, 255 };
        case PartType::StationCore: return { 230, 220, 120, 255 };
        case PartType::Gearbox: return { 150, 112, 70, 255 };     // (#1269) a wooden casing
        case PartType::StressGauge: return { 160, 120, 76, 255 };
        case PartType::Millstone: return { 140, 138, 132, 255 };
        case PartType::Saw: case PartType::Press: case PartType::Lathe: case PartType::Wiremill: case PartType::TripHammer: case PartType::Mixer: case PartType::RotarySieve: case PartType::RotaryPump: case PartType::BoreholeRig: return { 146, 108, 68, 255 };
        case PartType::MbCasing: return { 142, 118, 92, 255 };     // (#1429) grey-bronze
        case PartType::MbController: return { 58, 60, 68, 255 };   // dark metal
        case PartType::MbHatch: return { 104, 120, 140, 255 };     // blue-grey
        default: return { 168, 166, 158, 255 };                                                          // concrete
    }
}

// (#3726) The colour factor of a part's tint: 0 leaves the colour as it is, each step darkens by 5 percent, down to 25 percent.
float PartTintFactor(uint8_t t) {
    if (t == 0) return 1.0f;
    return std::max(0.25f, 1.0f - 0.05f * (float)t);
}

// Surface pattern of a part (parts.fs draws it procedurally; the id rides in the vertex colour's alpha).
enum PartPattern : unsigned char {
    PatConcrete = 0, PatStone, PatMetal, PatGlass, PatDirt, PatTiles, PatPlanks, PatPolished, PatBrick, PatPlaster,
    PatGem, PatLog, PatClay, PatIce, PatCoal, PatLamp, PatMarble, PatLadder, // PatLadder (#1105): rails and rungs, the rest cut away (parts.fs)
    PatMachine = 20, PatConveyor, PatCable, PatFarmland, PatHull
};
static unsigned char ItemPattern(const std::string& item) {
    auto ends = [&](const char* s) { const size_t n = strlen(s); return item.size() >= n && item.compare(item.size() - n, n, s) == 0; };
    if (ends("_planks")) return PatPlanks;
    if (ends("_log")) return PatLog;
    if (ends("_plaster")) return PatPlaster;
    if (ends("_glass") || item == "glass") return PatGlass;
    if (ends("_block")) return PatGem;
    if (item == "stone_brick") return PatStone;
    if (item == "iron_plate") return PatMetal;
    if (item == "heat_shield_tile") return PatTiles;
    if (item == "brick") return PatBrick;
    // #1098: dressed stone keeps each rock's old look (dirt and clay parts became stone brick and brick)
    if (item == "marble_brick" || item == "limestone_brick") return PatMarble;
    if (item == "granite_brick" || item == "basalt_brick" || item == "sandstone_brick") return PatPolished;
    if (item == "ice") return PatIce;
    if (item == "coal") return PatCoal;
    if (item == "lamp") return PatLamp;
    // (#3244 E5) The nine appended building materials.
    if (item == "slate") return PatPolished;
    if (item == "thatch" || item == "vines") return PatPlanks;
    if (item == "mossy_stone_brick") return PatStone;
    if (item == "rusted_iron_plate" || item == "brass") return PatMetal;
    if (item == "composite_panel") return PatConcrete;
    if (item == "glow_crystal") return PatGem;
    if (item == "cracked_marble") return PatMarble;
    return PatConcrete;
}

static unsigned char PartPatternOf(const Part& p) {
    if (IsShape(p.type) || p.type == PartType::Arch || p.type == PartType::Column || p.type == PartType::WindowFrame) // (#3244 E3): built from a material like shapes
        return ItemPattern(GetBuildMaterial(p.material).item);
    if (p.type == PartType::Decor || p.type == PartType::DecorTall) { // (#3244 E3): the catalog entry's item picks the pattern
        const DecorEntry* e = (p.material < Decor_Count()) ? Decor_Get((int)p.material) : nullptr;
        return e ? ItemPattern(e->item) : PatConcrete;
    }
    switch (p.type) {
        case PartType::Chest: case PartType::Fence: case PartType::Gate: return PatPlanks;
        case PartType::Kiln: case PartType::CokeOven: case PartType::BlastFurnace: case PartType::Bloomery: return PatBrick;
        case PartType::Campfire: return PatCoal; // the ash bed under the logs (#552)
        case PartType::Conveyor: return PatConveyor;
        case PartType::Cable: return PatCable;
        case PartType::Pipe: case PartType::Outlet: return PatMetal;
        case PartType::MbController: case PartType::MbCasing: case PartType::MbHatch: return PatMetal; // (#1429)
        case PartType::Farmland: return PatFarmland;
        case PartType::Torch: return PatLog; // the shaft; machinemodels draws the flame
        case PartType::Snare: return PatPlanks; // a low wooden frame; machinemodels draws the noose and a catch
        case PartType::Bed: return PatPlanks; // a wooden frame (#800)
        case PartType::Table: case PartType::Shelf: case PartType::Bench: case PartType::Seat: return PatPlanks; // (#3775)
        case PartType::Ladder: return PatLadder; // (#1105)
        case PartType::Lever: return PatMetal; // (#1641 slice 2c)
        case PartType::Shrine: return PatStone; // (#2402)
        case PartType::Hatch: case PartType::Airlock: case PartType::Piston: case PartType::Bearing: case PartType::GantryCarriage: case PartType::SawHead: case PartType::LaunchPad: case PartType::RockTug: return PatMetal; // (#1275, #3839, #4326, #1279)
        case PartType::SteamTurbine: case PartType::Alternator: return PatMetal; // (#5966)
        case PartType::StationHabitat: case PartType::StationStorage: case PartType::StationPower: case PartType::DockingPort: return PatMetal; // (#1275)
        case PartType::StorageController: case PartType::StorageDrive: case PartType::StorageInterface: case PartType::StorageTerminal: return PatMetal; // (#3815)
        case PartType::RuinCache: return PatMetal; // (#2072)
        case PartType::ClaimBanner: return PatPlanks; case PartType::ClaimBanner2: case PartType::ClaimBanner3: case PartType::ClaimBanner4: return PatMetal; // (#343)
        case PartType::Meteorite: return PatCoal; // dark, pitted
        case PartType::PressurePlate: return PatStone;
        case PartType::GasVent: return PatMetal;
        case PartType::Gearbox: if (IsMetalPart(p)) return PatMetal; return PatPlanks; // (#5636)
        case PartType::StressGauge: case PartType::Saw: case PartType::Press: case PartType::Lathe: case PartType::Wiremill: case PartType::TripHammer: case PartType::Mixer: case PartType::RotarySieve: case PartType::RotaryPump: case PartType::BoreholeRig: return PatPlanks; // (#1269) wooden frames
        case PartType::Millstone: return PatStone;
        default: return IsRocketPart(p.type) ? PatHull : PatMachine;
    }
}
bool PartBlocksSky(const Part& p) { return IsShape(p.type) && PartPatternOf(p) != PatGlass; } // (#908)

// (#3564 B) A cell's solid colour for the far snapshot: the values buildSection bakes into its vertex colours, so the
// merged far quads read as the near mesh does. The pattern id still rides in the alpha.
static Color PlotCellColor(const Part& pp) {
    Color color = IsShape(pp.type) ? GetBuildMaterial(pp.material).color : PartColor(pp.type);
    if (!IsShape(pp.type) && pp.material > 0 && IsMachine(pp.type)) { // (#1427 L7d) a tiered variant: tinted toward its tier's colour
        const Color tc = MachineTiers_Color(MachineTiers_PartTier(pp.type, pp.material, 0));
        color = { (unsigned char)((color.r + tc.r) / 2), (unsigned char)((color.g + tc.g) / 2), (unsigned char)((color.b + tc.b) / 2), color.a };
    }
    if (IsMetalPart(pp)) color = IsSteelPart(pp) ? kSteelPartColor : kIronPartColor; // (#5636, #5966)
    if (GateSolid(pp)) color = GatePortcullis(pp) ? Color{ 52, 52, 58, 255 } : Color{ 74, 70, 66, 255 }; // (#1641) a vault door: dark iron; a portcullis: darker bars
    if (pp.type == PartType::Block && IsShape(pp.type)) color = { (unsigned char)(color.r * 0.92f), (unsigned char)(color.g * 0.92f), (unsigned char)(color.b * 0.92f), 255 };
    color.a = PartPatternOf(pp); // the surface pattern id (parts.fs)
    if (pp.tint != 0) { // (#3726) the per-part tint darkens rgb only: the pattern id rides in alpha
        const float tf = PartTintFactor(pp.tint);
        color.r = (unsigned char)(color.r * tf);
        color.g = (unsigned char)(color.g * tf);
        color.b = (unsigned char)(color.b * tf);
    }
    return color;
}

// (#3564 B) The plot's far LOD input: its frame and every opaque cell with that cell's solid colour, in the plot's own
// cell order (deterministic). The filters are the ones buildSection applies: parts drawn turning (#1269), parts whose art
// model draws them (#2452) and glass cells (#2581) are left out.
// The cell's colour in the far copy; false: it has no far geometry.
static bool PlotFarCell(const Plot& p, const Plot::CellRef& ref, Color& color) {
    const Part& pp = p.parts[ref.part];
    if (IsSpinningPart(pp.type)) return false; // (#1269) shafts, cogs and cranks are drawn turning (rotationmodels.cpp)
    if (gPartArtModelOf ? gPartArtModelOf(pp) : gPartArtModel && gPartArtModel(pp.type)) return false; // (#2452) its .glb draws it (artsubmit.cpp)
    if (IsShape(pp.type) && PartPatternOf(pp) == PatGlass) return false; // (#2581) glass belongs to the translucent queue, not the far tiles
    color = PlotCellColor(pp);
    return true;
}

static FarFrame PlotFarFrame(const Plot& p) {
    return { p.origin.toFloat(), p.east, p.up, p.north, p.origin }; // originD: the same corner in the body-local doubles the quads are placed by
}

static void PlotFarSnapshot(const Plot& p, std::vector<FarCell>& out, FarFrame& frame) {
    out.clear();
    frame = PlotFarFrame(p);
    Color color;
    for (const auto& kv : p.cells)
        if (PlotFarCell(p, kv.second, color)) out.push_back({ kv.first, color });
}

// Cells of a part in part space, each with its shape.
static void PartCells(PartType t, std::vector<std::pair<Int3, CellShape>>& out) {
    out.clear();
    CellShape full;
    switch (t) {
        case PartType::Cube: case PartType::Conveyor: case PartType::Cable: case PartType::Guidance: case PartType::LandingLeg: case PartType::Pipe: case PartType::Outlet:
        case PartType::Gearbox: case PartType::StressGauge: // (#1269)
        case PartType::RuinCache: // (#2072) a 0.5 m strongbox (every kind, for now)
        case PartType::Bellows: case PartType::Anvil: // (#1271 L2) one cell each
        case PartType::Piston: // (#3839) one cell (1x1x1)
        case PartType::Bearing: // (#3839) one cell
        case PartType::GantryCarriage: // (#3839) one cell
        case PartType::SawHead: // (#6060) one full cell: the load walks into it
        case PartType::Table: case PartType::Shelf: case PartType::Bench: case PartType::Seat: // (#3775) one cell each
            out.push_back({ { 0, 0, 0 }, full }); break;
        case PartType::Shaft: case PartType::Cogwheel: case PartType::LargeCogwheel: case PartType::HandCrank: case PartType::Windmill: case PartType::GantryShaft: { // (#1269) the whole cell, but not "full":
            CellShape s; s.full = false; s.planes = 1; s.n[0] = { 0, 1, 0 }; s.d[0] = 1.0f; // they are drawn turning, so a neighbour keeps its face
            out.push_back({ { 0, 0, 0 }, s });
            break;
        }
        case PartType::WaterWheel: { // (#1270) 1.5 m across, one cell thick: 3 x 3 cells (rows of x, then y), its hub the middle one (index 4)
            CellShape s; s.full = false; s.planes = 1; s.n[0] = { 0, 1, 0 }; s.d[0] = 1.0f;
            for (int y = 0; y < 3; ++y) for (int x = 0; x < 3; ++x) out.push_back({ { x, y, 0 }, s });
            break;
        }
        case PartType::MbController: case PartType::MbCasing: case PartType::MbHatch: // (#1429) one cell each
        case PartType::DockingPort: // (#1275)
        case PartType::StorageController: case PartType::StorageDrive: case PartType::StorageInterface: case PartType::StorageTerminal: // (#3815) one full cell each
            out.push_back({ { 0, 0, 0 }, full });
            break;
        case PartType::Block: case PartType::Chest: case PartType::Generator: case PartType::Furnace: case PartType::Macerator: case PartType::Battery:
        case PartType::Kiln: case PartType::CokeOven: case PartType::BlastFurnace: case PartType::Boiler:
        case PartType::ForgeHammer: case PartType::AlloySmelter: case PartType::SteamMacerator:
        case PartType::RocketEngine: case PartType::FuelTank: case PartType::Cockpit: case PartType::Cabin: case PartType::StationCore:
        case PartType::StationHabitat: case PartType::StationStorage: case PartType::StationPower: // (#1275) sealed 1 m cubes (2x2x2 cells, like Cabin)
        case PartType::OreWasher: case PartType::Centrifuge: case PartType::WaterPump: case PartType::MvGenerator: case PartType::Electrolyzer:
        case PartType::ChemicalReactor: case PartType::Miner: case PartType::HvGenerator: case PartType::ArcFurnace: case PartType::Refinery:
        case PartType::PrecisionAssembler: case PartType::FusionReactor: case PartType::MassDriver: case PartType::HandPump: case PartType::Meteorite:
        case PartType::LvLab: case PartType::MvLab: case PartType::HvLab: case PartType::SteamLab: // (#1193; #1271 L6)
        case PartType::ResearchTable: case PartType::ManaSiphon: case PartType::ManaDynamo: // (#1252)
        case PartType::Distillery: case PartType::EssenceTank: case PartType::Cauldron: // (#1254)
        case PartType::ManaMixer: case PartType::InfusionCoil: // (#2393)
        case PartType::TransmutationCircle: // (#2391)
        case PartType::TransmutationChamberLv: case PartType::TransmutationChamberMv: // (#2392)
        case PartType::RockTug: // (#1279)
        case PartType::Millstone: case PartType::Saw: case PartType::Press: case PartType::Lathe: case PartType::Wiremill: case PartType::TripHammer: case PartType::Mixer: case PartType::RotarySieve: case PartType::RotaryPump: // (#1269, #1614, #1734)
        case PartType::Bloomery: // (#1271 L2)
        case PartType::SteamAssembler: // (#1271 L6b-2)
        case PartType::LvAssembler: // (#1271 L6c)
        case PartType::Compressor: case PartType::Cutter: // (#1427 L7e)
        case PartType::BoreholeRig: case PartType::LvBoreholeRig: // (#2071)
        case PartType::TreeFarm: // (#4325)
        case PartType::SteamEngine: case PartType::Dynamo: case PartType::Motor: // (#1271 L3)
        case PartType::SteamTurbine: case PartType::Alternator: // (#5966)
        case PartType::GlyphCrusher: case PartType::GlyphMover: // (#3794)
            for (int z = 0; z < 2; ++z) for (int y = 0; y < 2; ++y) for (int x = 0; x < 2; ++x) out.push_back({ { x, y, z }, full });
            break;
        case PartType::Campfire: { // #552: a 1 m square ash bed 12 cm deep (it was a 1 m brick cube); machinemodels draws the stones and logs
            CellShape bed; bed.full = false; bed.planes = 1; bed.n[0] = { 0, 1, 0 }; bed.d[0] = 0.25f;
            for (int z = 0; z < 2; ++z) for (int x = 0; x < 2; ++x) out.push_back({ { x, 0, z }, bed });
            break;
        }
        case PartType::Farmland: // 1 m square, half a metre deep
            for (int z = 0; z < 2; ++z) for (int x = 0; x < 2; ++x) out.push_back({ { x, 0, z }, full });
            break;
        case PartType::Shrine: // (#2402) a 1 m square, 1.5 m high stone pillar (2 x 3 x 2 cells)
            for (int z = 0; z < 2; ++z) for (int y = 0; y < 3; ++y) for (int x = 0; x < 2; ++x) out.push_back({ { x, y, z }, full });
            break;
        case PartType::Fence: case PartType::Gate: case PartType::Hatch: case PartType::Airlock: { // a 10 cm board across the middle, 1 m long and 1 m high
            CellShape s; s.full = false; s.planes = 2; s.n[0] = { 1, 0, 0 }; s.d[0] = 0.6f; s.n[1] = { -1, 0, 0 }; s.d[1] = -0.4f;
            for (int z = 0; z < 2; ++z) for (int y = 0; y < 2; ++y) out.push_back({ { 0, y, z }, s });
            break;
        }
        case PartType::PressurePlate: case PartType::GasVent: { // (#719) 5 cm on the floor: walked over, not stepped up onto
            CellShape s; s.full = false; s.planes = 1; s.n[0] = { 0, 1, 0 }; s.d[0] = 0.1f;
            out.push_back({ { 0, 0, 0 }, s });
            break;
        }
        case PartType::Bed: // #800: 1 m wide, 2 m long, half a metre high (2 x 1 x 4 cells)
            for (int z = 0; z < 4; ++z) for (int x = 0; x < 2; ++x) out.push_back({ { x, 0, z }, full });
            break;
        case PartType::Snare: // a low trap frame: the Slab shape (#176)
        case PartType::Lever:  // (#1641 slice 2c) a low iron box on the floor, a cell wide: easy to aim at
        case PartType::LaunchPad: // (#4326) a flat pad: one cell, the Slab shape
        case PartType::Slab: {  // the lower half of the cell
            CellShape s; s.full = false; s.planes = 1; s.n[0] = { 0, 1, 0 }; s.d[0] = 0.5f;
            out.push_back({ { 0, 0, 0 }, s });
            break;
        }
        case PartType::Panel: { // half the cell's thickness, against one face
            CellShape s; s.full = false; s.planes = 1; s.n[0] = { 1, 0, 0 }; s.d[0] = 0.5f;
            out.push_back({ { 0, 0, 0 }, s });
            break;
        }
        case PartType::Ladder: { // (#1105) a frame 15% of the cell deep against one face (as Panel, thinner); its rungs are the pattern
            CellShape s; s.full = false; s.planes = 1; s.n[0] = { 1, 0, 0 }; s.d[0] = 0.15f;
            out.push_back({ { 0, 0, 0 }, s });
            break;
        }
        case PartType::Pane: {  // a thin board through the middle (glass panes, screens)
            CellShape s; s.full = false; s.planes = 2; s.n[0] = { 1, 0, 0 }; s.d[0] = 0.56f; s.n[1] = { -1, 0, 0 }; s.d[1] = -0.44f;
            out.push_back({ { 0, 0, 0 }, s });
            break;
        }
        case PartType::ClaimBanner: case PartType::ClaimBanner2: case PartType::ClaimBanner3: case PartType::ClaimBanner4: { // (#343) a 2 m pole, a flag off its top half
            CellShape pole; pole.full = false; pole.planes = 2; pole.n[0] = { -1, 0, 0 }; pole.d[0] = -0.75f; pole.n[1] = { 0, 0, 1 }; pole.d[1] = 0.25f; // against the flag's cell
            for (int y = 0; y < 4; ++y) out.push_back({ { 0, y, 0 }, pole });
            CellShape flag; flag.full = false; flag.planes = 2; flag.n[0] = { 0, 0, 1 }; flag.d[0] = 0.15f; flag.n[1] = { 0, -1, 0 }; flag.d[1] = -0.1f;
            CellShape flagTop = flag; flagTop.planes = 1; // (no gap between its two cells)
            out.push_back({ { 1, 2, 0 }, flag }); out.push_back({ { 1, 3, 0 }, flagTop }); // 0.5 m wide, 0.95 m high
            break;
        }
        case PartType::Torch: { // a thin stick up one edge (#218; #558: 0.1 m, it was a quarter-cell post like Post)
            CellShape s; s.full = false; s.planes = 2; s.n[0] = { 1, 0, 0 }; s.d[0] = 0.2f; s.n[1] = { 0, 0, 1 }; s.d[1] = 0.2f;
            out.push_back({ { 0, 0, 0 }, s });
            break;
        }
        case PartType::Post: {  // a quarter of the cell, up one edge
            CellShape s; s.full = false; s.planes = 2; s.n[0] = { 1, 0, 0 }; s.d[0] = 0.5f; s.n[1] = { 0, 0, 1 }; s.d[1] = 0.5f;
            out.push_back({ { 0, 0, 0 }, s });
            break;
        }
        case PartType::Slope: {
            CellShape s; s.full = false; s.planes = 1; s.n[0] = { 0, 1, 1 }; s.d[0] = 1.0f; // rises toward -z
            out.push_back({ { 0, 0, 0 }, s });
            break;
        }
        case PartType::Corner: {
            CellShape s; s.full = false; s.planes = 2; s.n[0] = { 0, 1, 1 }; s.d[0] = 1.0f; s.n[1] = { 1, 1, 0 }; s.d[1] = 1.0f;
            out.push_back({ { 0, 0, 0 }, s });
            break;
        }
        case PartType::Beam2: case PartType::Beam4: case PartType::Beam8: {
            const int n = t == PartType::Beam2 ? 2 : t == PartType::Beam4 ? 4 : 8;
            for (int z = 0; z < n; ++z) out.push_back({ { 0, 0, z }, full });
            break;
        }
        case PartType::Slab2: { // (#3244 E1) the lower half of a 2 x 2 footprint (Slab over x,z)
            CellShape s; s.full = false; s.planes = 1; s.n[0] = { 0, 1, 0 }; s.d[0] = 0.5f;
            for (int z = 0; z < 2; ++z) for (int x = 0; x < 2; ++x) out.push_back({ { x, 0, z }, s });
            break;
        }
        case PartType::Slope2: { // (#3244 E1) the wedge y+z<=2 over the 2 x 2 x 2, rising toward -z like Slope
            CellShape s; s.full = false; s.planes = 1; s.n[0] = { 0, 1, 1 }; s.d[0] = 1.0f; // the cut cells keep the local planes
            for (int x = 0; x < 2; ++x) out.push_back({ { x, 0, 0 }, full }); // the bottom front row is whole
            for (int x = 0; x < 2; ++x) out.push_back({ { x, 1, 0 }, s }); // the top front row is cut
            for (int x = 0; x < 2; ++x) out.push_back({ { x, 0, 1 }, s }); // the bottom back row is cut
            break;
        }
        case PartType::Corner2: { // (#3244 E1) Corner's planes at double extent (part-space y+z<=2, x+y<=2)
            CellShape xy; xy.full = false; xy.planes = 1; xy.n[0] = { 1, 1, 0 }; xy.d[0] = 1.0f; // cut by x+y<=2 alone
            CellShape yz; yz.full = false; yz.planes = 1; yz.n[0] = { 0, 1, 1 }; yz.d[0] = 1.0f; // cut by y+z<=2 alone
            CellShape both; both.full = false; both.planes = 2; both.n[0] = { 0, 1, 1 }; both.d[0] = 1.0f; both.n[1] = { 1, 1, 0 }; both.d[1] = 1.0f; // both
            out.push_back({ { 0, 0, 0 }, full }); // the corner cell itself is whole
            out.push_back({ { 1, 0, 0 }, xy });
            out.push_back({ { 0, 1, 0 }, both });
            out.push_back({ { 0, 0, 1 }, yz });
            out.push_back({ { 1, 0, 1 }, both });
            break;
        }
        case PartType::Pane2: { // (#3244 E1) a 1 m thin board through the middle in z (Pane, 1 x 2 in x,y)
            CellShape s; s.full = false; s.planes = 2; s.n[0] = { 0, 0, 1 }; s.d[0] = 0.56f; s.n[1] = { 0, 0, -1 }; s.d[1] = -0.44f;
            for (int y = 0; y < 2; ++y) for (int x = 0; x < 2; ++x) out.push_back({ { x, y, 0 }, s });
            break;
        }
        case PartType::Panel2: { // (#3244 E1) Panel's half thickness against the z=0 face (1 x 2 in x,y)
            CellShape s; s.full = false; s.planes = 1; s.n[0] = { 0, 0, 1 }; s.d[0] = 0.5f;
            for (int y = 0; y < 2; ++y) for (int x = 0; x < 2; ++x) out.push_back({ { x, y, 0 }, s });
            break;
        }
        case PartType::Stair: { // (#3244 E1) the bottom 2 x 2 layer plus the top back half
            for (int z = 0; z < 2; ++z) for (int x = 0; x < 2; ++x) out.push_back({ { x, 0, z }, full });
            for (int x = 0; x < 2; ++x) out.push_back({ { x, 1, 1 }, full });
            break;
        }
        case PartType::Arch: // (#3244 E1) the two top corner cells, spanning x at the front
            out.push_back({ { 0, 1, 0 }, full }); out.push_back({ { 1, 1, 0 }, full });
            break;
        case PartType::Column: // (#3244 E1) the 2 x 2 x 2 column
            for (int z = 0; z < 2; ++z) for (int y = 0; y < 2; ++y) for (int x = 0; x < 2; ++x) out.push_back({ { x, y, z }, full });
            break;
        case PartType::WindowFrame: // (#3244 E1) the 2 x 2 x 2 frame
            for (int z = 0; z < 2; ++z) for (int y = 0; y < 2; ++y) for (int x = 0; x < 2; ++x) out.push_back({ { x, y, z }, full });
            break;
        case PartType::Decor: // (#3244 E1) the 2 x 2 x 2 decor block
            for (int z = 0; z < 2; ++z) for (int y = 0; y < 2; ++y) for (int x = 0; x < 2; ++x) out.push_back({ { x, y, z }, full });
            break;
        case PartType::DecorTall: // (#3244 E1) 2 x 4 x 2 (y up to 3)
            for (int z = 0; z < 2; ++z) for (int y = 0; y < 4; ++y) for (int x = 0; x < 2; ++x) out.push_back({ { x, y, z }, full });
            break;
        case PartType::SlopeLow: { // wedge y + z/2 <= 2 over part-space x 0..1, y 0..1, z -2..1 (centred on the origin so the turned-round wedge has the same origin z: a near and a far wedge never share an origin), rising toward -z
            auto cut = [](float d) { CellShape s; s.full = false; s.planes = 1; s.n[0] = { 0, 1, 0.5f }; s.d[0] = d; return s; };
            for (int x = 0; x < 2; ++x) {
                out.push_back({ { x, 0, -2 }, full }); out.push_back({ { x, 1, -2 }, cut(1.0f) });
                out.push_back({ { x, 0, -1 }, full }); out.push_back({ { x, 1, -1 }, cut(0.5f) });
                out.push_back({ { x, 0, 0 }, cut(1.0f) }); out.push_back({ { x, 0, 1 }, cut(0.5f) });
            }
            break; }
        case PartType::Brace: { // the strip |Y - X| <= 0.5 over the 2 x 2 x 1 box (part space), from low-left to up-right
            CellShape both; both.full = false; both.planes = 2; both.n[0] = { -1, 1, 0 }; both.d[0] = 0.5f; both.n[1] = { 1, -1, 0 }; both.d[1] = 0.5f;
            CellShape upper; upper.full = false; upper.planes = 1; upper.n[0] = { -1, 1, 0 }; upper.d[0] = -0.5f; // cell (x 0, y 1)
            CellShape lower; lower.full = false; lower.planes = 1; lower.n[0] = { 1, -1, 0 }; lower.d[0] = -0.5f; // cell (x 1, y 0)
            out.push_back({ { 0, 0, 0 }, both }); out.push_back({ { 1, 1, 0 }, both });
            out.push_back({ { 0, 1, 0 }, upper }); out.push_back({ { 1, 0, 0 }, lower });
            break; }
        case PartType::Board: { // (#3244) a thin board on the x=0 face: 1/8 of a cell (6.25 cm) thick, the full 0.5 x 0.5 m face
            CellShape s; s.full = false; s.planes = 1; s.n[0] = { 1, 0, 0 }; s.d[0] = 0.125f;
            out.push_back({ { 0, 0, 0 }, s });
            break; }
        case PartType::ValleyRoof: { // (#3727) one cell: union of two 45-degree roof wedges, valley line along x at z = 0.5
            CellShape s; s.full = false; s.planes = 2;
            s.n[0] = { 0, 1, 1 }; s.d[0] = 0.5f;   // wedge 0: y + z <= 0.5
            s.n[1] = { 0, 1, -1 }; s.d[1] = -0.5f; // wedge 1: y - z <= -0.5
            s.unioned = true;
            out.push_back({ { 0, 0, 0 }, s });
            break;
        }
        default: break;
    }
}

// ---------------------------------------------------------------------------------------------
// The 24 orientations
// ---------------------------------------------------------------------------------------------

namespace {
    struct OrientTable {
        int m[24][9];
        OrientTable() {
            const int perms[6][3] = { { 0, 1, 2 }, { 0, 2, 1 }, { 1, 0, 2 }, { 1, 2, 0 }, { 2, 0, 1 }, { 2, 1, 0 } };
            int n = 0;
            for (int p = 0; p < 6; ++p)
                for (int s = 0; s < 8; ++s) {
                    int r[9] = {};
                    for (int row = 0; row < 3; ++row) r[row * 3 + perms[p][row]] = (s >> row) & 1 ? -1 : 1;
                    const int det = r[0] * (r[4] * r[8] - r[5] * r[7]) - r[1] * (r[3] * r[8] - r[5] * r[6]) + r[2] * (r[3] * r[7] - r[4] * r[6]);
                    if (det != 1) continue;
                    memcpy(m[n++], r, sizeof(r));
                }
            // Identity first.
            for (int i = 0; i < 24; ++i)
                if (m[i][0] == 1 && m[i][4] == 1 && m[i][8] == 1) { int t[9]; memcpy(t, m[0], sizeof t); memcpy(m[0], m[i], sizeof t); memcpy(m[i], t, sizeof t); break; }
        }
    };
    const OrientTable& Table() { static OrientTable t; return t; }
    Int3 Mul(const int* m, Int3 v) { return { m[0] * v.x + m[1] * v.y + m[2] * v.z, m[3] * v.x + m[4] * v.y + m[5] * v.z, m[6] * v.x + m[7] * v.y + m[8] * v.z }; }
    Vector3 MulF(const int* m, Vector3 v) { return { m[0] * v.x + m[1] * v.y + m[2] * v.z, m[3] * v.x + m[4] * v.y + m[5] * v.z, m[6] * v.x + m[7] * v.y + m[8] * v.z }; }
}

const int* Orientation(int index) { return Table().m[std::clamp(index, 0, 23)]; }

int RotateOrientation(int index, int axis) {
    // 90 degrees about plot axis `axis`, applied after the current orientation.
    int R[9] = {};
    if (axis == 0) { R[0] = 1; R[5] = -1; R[7] = 1; }
    else if (axis == 1) { R[2] = 1; R[4] = 1; R[6] = -1; }
    else { R[1] = -1; R[3] = 1; R[8] = 1; }
    const int* M = Orientation(index);
    int P[9];
    for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) P[r * 3 + c] = R[r * 3] * M[c] + R[r * 3 + 1] * M[3 + c] + R[r * 3 + 2] * M[6 + c];
    for (int i = 0; i < 24; ++i) if (memcmp(Table().m[i], P, sizeof P) == 0) return i;
    return index;
}

// ---------------------------------------------------------------------------------------------
// Plot geometry
// ---------------------------------------------------------------------------------------------

Vector3 Plot::toPlot(Vector3 b) const { return toPlot(DVec3(b)); }
Vector3 Plot::toPlot(const DVec3& b) const {
    const DVec3 d = b - origin;
    const Vector3 v = { (float)d.x, (float)d.y, (float)d.z };
    return { Vector3DotProduct(v, east), Vector3DotProduct(v, up), Vector3DotProduct(v, north) };
}
Vector3 Plot::toBody(Vector3 p) const {
    const Vector3 v = Vector3Add(Vector3Add(Vector3Scale(east, p.x), Vector3Scale(up, p.y)), Vector3Scale(north, p.z));
    return { (float)(origin.x + v.x), (float)(origin.y + v.y), (float)(origin.z + v.z) };
}
Int3 Plot::cellAt(Vector3 p) const {
    return { (int)floorf(p.x / kCellSize), (int)floorf(p.y / kCellSize), (int)floorf(p.z / kCellSize) };
}

void Plot::Footprint(const Part& p, std::vector<std::pair<Int3, CellShape>>& out) {
    PartCells(p.type, out);
    const int* M = Orientation(p.orient);
    // Rotate about the origin cell's centre: c -> M c + off, off = M(0.5) - 0.5 (each 0 or -1).
    const Vector3 h = MulF(M, { 0.5f, 0.5f, 0.5f });
    const Int3 off = { (int)lroundf(h.x - 0.5f), (int)lroundf(h.y - 0.5f), (int)lroundf(h.z - 0.5f) };
    for (auto& c : out) {
        const Int3 r = Mul(M, c.first);
        c.first = { p.origin.x + r.x + off.x, p.origin.y + r.y + off.y, p.origin.z + r.z + off.z };
        CellShape& s = c.second;
        for (int i = 0; i < s.planes; ++i) {
            const Vector3 n2 = MulF(M, s.n[i]);
            s.d[i] = s.d[i] - 0.5f * (s.n[i].x + s.n[i].y + s.n[i].z) + 0.5f * (n2.x + n2.y + n2.z);
            s.n[i] = n2;
        }
    }
}

Int3 Plot::SingleCellOrigin(const Part& p, Int3 cell) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Footprint(p, fp);
    if (fp.size() != 1) return p.origin;
    return { p.origin.x + cell.x - fp[0].first.x, p.origin.y + cell.y - fp[0].first.y, p.origin.z + cell.z - fp[0].first.z };
}

Int3 Plot::FlushAgainstFace(const Part& p, Int3 hitCell, Int3 face) {
    // The rotation turns cells about the origin cell's corner, so an orientation that flips the face's axis moves every cell
    // one further out (Footprint's off = -1): sliding only outward left such a part a cell away from the face (#1574). Both
    // ways, then: the nearest cell ends one step in front of the aimed cell.
    std::vector<std::pair<Int3, CellShape>> fp;
    Footprint(p, fp);
    if (fp.empty()) return p.origin;
    // (#1630) A single-cell part goes exactly into the cell in front of the aimed face, whatever its orientation: the corner
    // rotation moves its one cell sideways too (a planks block placed beside the face a quarter-turn on).
    if (fp.size() == 1) return SingleCellOrigin(p, { hitCell.x + face.x, hitCell.y + face.y, hitCell.z + face.z });
    int nearest = 1 << 30;
    for (const auto& c : fp)
        nearest = std::min(nearest, (c.first.x - hitCell.x) * face.x + (c.first.y - hitCell.y) * face.y + (c.first.z - hitCell.z) * face.z);
    const int shift = 1 - nearest;
    return { p.origin.x + face.x * shift, p.origin.y + face.y * shift, p.origin.z + face.z * shift };
}

void Plot::SplitBeam(const Part& beam, std::vector<Part>& out) {
    std::vector<std::pair<Int3, CellShape>> fp;
    Footprint(beam, fp);
    out.clear();
    for (const auto& c : fp) out.push_back({ PartType::Cube, c.first, 0, beam.material, beam.tint });
}

bool Plot::canPlace(const Part& p, bool existing) const {
    std::vector<std::pair<Int3, CellShape>> fp;
    Footprint(p, fp);
    // (#6786) A cell a conduit run occupies (belt or tube, from the run's own slots) blocks the part too.
    // Re-placing a part already there (existing) skips only this: new placement still refuses.
    ConduitOccupancy occ;
    if (!existing && !belts.empty())
        for (const ConduitRun& r : belts) occ.add(r);
    // (#3405) A microblock bit of the cell inside the part's shape blocks it too: the user's bits are not overwritten by a
    // part, they refuse it. Removing a part never takes the bits with it.
    for (const auto& c : fp) {
        if (cells.count(c.first)) return false;
        if (!existing && !belts.empty() && occ.cellUsed({ c.first.x, c.first.y, c.first.z })) return false;
        if (!micro.empty() && microBlocks(c.first, c.second)) return false;
    }
    return true;
}

static Int3 SectionOf(Int3 c) {
    auto fd = [](int a) { return a >= 0 ? a / kSectionCells : -((-a + kSectionCells - 1) / kSectionCells); };
    return { fd(c.x), fd(c.y), fd(c.z) };
}

Int3 Plot_RegionOf(Int3 s) {
    auto fd = [](int a) { return a >= 0 ? a / kRegionSections : -((-a + kRegionSections - 1) / kRegionSections); };
    return { fd(s.x), fd(s.y), fd(s.z) };
}
Int3 Plot_RegionOfCell(Int3 c) { return Plot_RegionOf(SectionOf(c)); }

int Plot::place(const Part& p, bool existing) {
    if (!canPlace(p, existing)) return -1;
    const int idx = (int)parts.size();
    parts.push_back({ PartType::Count, { 0, 0, 0 }, 0, 0 });
    restore(idx, p);
    return idx;
}

bool Plot::restore(int idx, const Part& p) {
    if (idx < 0 || idx >= (int)parts.size() || parts[idx].type != PartType::Count || !canPlace(p, true)) return false;
    std::vector<std::pair<Int3, CellShape>> fp;
    Footprint(p, fp);
    ++version; // (#3652) before the touches: ring entries carry the new version
    parts[idx] = p;
    for (const auto& c : fp) { cells[c.first] = { idx, c.second }; markDirty(c.first); sections[SectionOf(c.first)].cells.push_back(c.first); changedCells.push_back(c.first); growBox(c.first); }
    ++livePartCount;
    return true;
}

bool Plot::putAt(int idx, const Part& p) {
    if (idx < 0 || !canPlace(p, true)) return false;
    if (idx >= (int)parts.size()) parts.resize((size_t)idx + 1, Part{ PartType::Count, { 0, 0, 0 }, 0, 0 });
    return restore(idx, p);
}

int Plot::placeFree(const Part& p, const FreeXform& x, bool existing) {
    if (!IsFreePlaceable(p.type)) return -1;
    const int idx = place(p, existing);
    if (idx < 0) return -1;
    freeX[idx] = FreeXform{ (uint8_t)std::clamp((int)x.ox, 0, 15), (uint8_t)std::clamp((int)x.oz, 0, 15), (uint16_t)(x.yaw10 % 3600) };
    return idx;
}

int Plot::placeDecor(PartType t, Int3 cell, int ox, int oz, int yaw10, uint8_t material) {
    const int yaw = ((yaw10 % 3600) + 3600) % 3600;
    return placeFree(Part{ t, cell, 0, material }, FreeXform{ (uint8_t)std::clamp(ox, 0, 15), (uint8_t)std::clamp(oz, 0, 15), (uint16_t)yaw });
}

int Plot::moveDecor(int idx, Int3 cell, const FreeXform& x) {
    if (idx < 0 || idx >= (int)parts.size() || parts[idx].type == PartType::Count || !freeX.count(idx)) return -1;
    const Part old = parts[idx];
    if (old.origin == cell) { // turned or nudged inside its cell: the part stays where it is
        freeX[idx] = FreeXform{ (uint8_t)std::clamp((int)x.ox, 0, 15), (uint8_t)std::clamp((int)x.oz, 0, 15), (uint16_t)(x.yaw10 % 3600) };
        std::vector<std::pair<Int3, CellShape>> own;
        Footprint(old, own);
        ++version; // (#3652) before the touches: ring entries carry the new version
        for (const auto& c : own) { markDirty(c.first); changedCells.push_back(c.first); } // the mesh and the net diff see the turn
        return idx;
    }
    Part np = old;
    np.origin = cell;
    std::vector<std::pair<Int3, CellShape>> fp;
    Footprint(np, fp);
    std::vector<std::pair<Int3, CellShape>> oldFp;
    Footprint(old, oldFp);
    ConduitOccupancy occ;
    if (!belts.empty()) for (const ConduitRun& r : belts) occ.add(r);
    for (const auto& c : fp) { // the part's own cells do not block its move
        auto it = cells.find(c.first);
        if (it != cells.end() && it->second.part != idx) return -1;
        if (!micro.empty() && microBlocks(c.first, c.second)) return -1;
        // (#6786) a run cell the part does not already occupy refuses, before remove() can lose it
        if (!belts.empty() && occ.cellUsed({ c.first.x, c.first.y, c.first.z })) {
            bool own = false;
            for (const auto& o : oldFp) if (o.first == c.first) { own = true; break; }
            if (!own) return -1;
        }
    }
    const FreeXform keep = freeX[idx];
    const auto dit = damage.find(idx); // remove() erases the part's damage: carry it over
    const bool hadDamage = dit != damage.end();
    const float dmg = hadDamage ? dit->second : 0.0f;
    remove(idx);
    int ni = placeFree(np, x, true); // the precheck above is the conduit gate; cells the part already shared with a run are allowed
    if (ni < 0) { ni = placeFree(old, keep, true); if (ni >= 0 && hadDamage) damage[ni] = dmg; return -1; } // not reached once the footprint check passed; never lose the part
    if (hadDamage) damage[ni] = dmg;
    return ni;
}

Vector3 FreeDir(const FreeXform& x, Vector3 v) {
    const float a = x.yaw10 * 0.1f * DEG2RAD, sn = sinf(a), cs = cosf(a);
    return { v.x * cs + v.z * sn, v.y, v.z * cs - v.x * sn };
}

Vector3 FreePoint(const FreeXform& x, Int3 cell, Vector3 p) {
    const float cx = cell.x + 0.5f, cz = cell.z + 0.5f;
    const Vector3 r = FreeDir(x, { p.x - cx, 0.0f, p.z - cz });
    return { cx + r.x + x.ox / 16.0f, p.y, cz + r.z + x.oz / 16.0f };
}

const FreeXform* Plot::freeMovedAt(Int3 cell) const {
    if (freeX.empty()) return nullptr;
    const auto c = cells.find(cell);
    if (c == cells.end()) return nullptr;
    const auto it = freeX.find(c->second.part);
    return it != freeX.end() && FreeMoves(it->second) ? &it->second : nullptr;
}

bool Plot::freeXform(int partIndex, FreeXform& out) const {
    auto it = freeX.find(partIndex);
    if (it == freeX.end()) return false;
    out = it->second;
    return true;
}

void Plot::SetPlacer(int idx, const std::string& uuid) {
    if (uuid.empty()) placers.erase(idx);
    else placers[idx] = uuid;
}

bool Plot::remove(int idx) {
    if (idx < 0 || idx >= (int)parts.size() || parts[idx].type == PartType::Count) return false;
    std::vector<std::pair<Int3, CellShape>> fp;
    Footprint(parts[idx], fp);
    ++version; // (#3652) before the touches: ring entries carry the new version
    for (const auto& c : fp) {
        cells.erase(c.first); markDirty(c.first);
        std::vector<Int3>& sec = sections[SectionOf(c.first)].cells; // (#3564) the section index follows the cells: swap out the last one
        for (size_t i = 0; i < sec.size(); ++i) if (sec[i] == c.first) { sec[i] = sec.back(); sec.pop_back(); break; }
        changedCells.push_back(c.first);
        shrinkBox(c.first); // (#3564) O(log n) box maintenance, replacing the rebuildBox() walk
    }
    parts[idx].type = PartType::Count;
    placers.erase(idx);
    damage.erase(idx);
    freeX.erase(idx);
    --livePartCount;
    return true;
}

bool Plot::retype(int idx, PartType t) {
    if (idx < 0 || idx >= (int)parts.size() || parts[idx].type == PartType::Count || parts[idx].type == t) return false;
    Part np = parts[idx];
    np.type = t;
    std::vector<std::pair<Int3, CellShape>> a, b;
    Footprint(parts[idx], a);
    Footprint(np, b);
    if (a.size() != b.size()) return false;
    for (size_t i = 0; i < a.size(); ++i) if (!(a[i].first == b[i].first)) return false;
    parts[idx] = np;
    if (!IsFreePlaceable(t)) freeX.erase(idx); // (#3289) a free transform belongs to the furniture it was set for
    ++version; // (#3652) before the touches: ring entries carry the new version
    for (const auto& c : b) { cells[c.first] = { idx, c.second }; markDirty(c.first); changedCells.push_back(c.first); }
    return true;
}

void Plot::growBox(Int3 c) {
    ++axisX[c.x]; ++axisY[c.y]; ++axisZ[c.z];
    if (boxMin.x > boxMax.x) { boxMin = boxMax = c; return; }
    boxMin = { std::min(boxMin.x, c.x), std::min(boxMin.y, c.y), std::min(boxMin.z, c.z) };
    boxMax = { std::max(boxMax.x, c.x), std::max(boxMax.y, c.y), std::max(boxMax.z, c.z) };
}
// (#3564) One removed cell: drop its coords from the per-axis counts; when a coord that WAS a box bound on an
// axis loses its last cell, that bound becomes the map's next first / last key — or the empty sentinel
// (1,1,1)/(0,0,0) when the map is empty (then the plot holds no cells at all and every axis resets together).
void Plot::shrinkBox(Int3 c) {
    PROFILE_SCOPE("plot shrinkBox"); // (#3564) the remove path's box upkeep: rebuildBox no longer runs on it
    const int coord[3] = { c.x, c.y, c.z };
    std::map<int, int>* const maps[3] = { &axisX, &axisY, &axisZ };
    int* const los[3] = { &boxMin.x, &boxMin.y, &boxMin.z };
    int* const his[3] = { &boxMax.x, &boxMax.y, &boxMax.z };
    for (int a = 0; a < 3; ++a) {
        auto it = maps[a]->find(coord[a]);
        if (it == maps[a]->end() || --it->second > 0) continue; // still occupied elsewhere: no bound can move
        maps[a]->erase(it);
        const bool wasLo = *los[a] == coord[a], wasHi = *his[a] == coord[a];
        if (!wasLo && !wasHi) continue;
        if (maps[a]->empty()) { *los[a] = 1; *his[a] = 0; continue; }
        if (wasLo) *los[a] = maps[a]->begin()->first;
        if (wasHi) *his[a] = maps[a]->rbegin()->first;
    }
}
void Plot::rebuildBox() {
    PROFILE_SCOPE("plot rebuildBox");
    axisX.clear(); axisY.clear(); axisZ.clear(); // (#3564) rebuild the per-axis counts along with the box
    boxMin = { 1, 1, 1 }; boxMax = { 0, 0, 0 };
    for (const auto& kv : cells) growBox(kv.first);
}
bool Plot::boxOverlaps(Vector3 p, float rc) const {
    // Exactly the cell range collideCells and touchesPart loop over, over the parts' cells and the micro cells, so skipping on
    // false changes no result.
    const bool parts = (int)floorf(p.x + rc) >= boxMin.x && (int)floorf(p.x - rc) <= boxMax.x &&
                       (int)floorf(p.y + rc) >= boxMin.y && (int)floorf(p.y - rc) <= boxMax.y &&
                       (int)floorf(p.z + rc) >= boxMin.z && (int)floorf(p.z - rc) <= boxMax.z;
    const bool bits = (int)floorf(p.x + rc) >= microMin.x && (int)floorf(p.x - rc) <= microMax.x &&
                      (int)floorf(p.y + rc) >= microMin.y && (int)floorf(p.y - rc) <= microMax.y &&
                      (int)floorf(p.z + rc) >= microMin.z && (int)floorf(p.z - rc) <= microMax.z;
    return parts || bits;
}

int Plot::partAt(Int3 c) const {
    auto it = cells.find(c);
    return it == cells.end() ? -1 : it->second.part;
}

// (#4881) Minimal gives a face no direct sun when the terrain buries its cell (about 6.4 m under the original surface) or a
// block stands straight up within 8 m of `from`, the cell it looks into. Walls and corner occlusion don't count. Packed into
// the sun's texcoord as +2 (parts.vs takes it out).
template <class Blocks> static float SunShutPack(Blocks&& blocks, Int3 from, float terrainSky) { // blocks(cell): a part that shades stands there
    if (!gSunShutFlags) return 0.0f;
    bool shut = terrainSky < 0.45f;
    for (int dy = 0; dy < 16 && !shut; ++dy) shut = blocks(Int3{ from.x, from.y + dy, from.z });
    return shut ? 2.0f : 0.0f;
}

// Whether the cell holds a part that shades: one read of the plot's cell map.
static bool CellBlocksSky(const Plot& plot, Int3 c) {
    auto it = plot.cells.find(c);
    return it != plot.cells.end() && PartBlocksSky(plot.parts[it->second.part]);
}

static long gSkyCellReads = 0;
long Plot_SkyCellReads() { return gSkyCellReads; }

namespace {
// (#5492) A section's light probes ask about the same cells thousands of times over, and in a large plot most reads of its
// cell map miss the CPU cache. This keeps each answer for the length of one build, for the cells within reach of the
// section's probes; a cell outside that box is read from the map every time.
struct SectionSkyCells {
    static constexpr int kReach = 20, kSide = kSectionCells + 2 * kReach; // cells: the longest probe ray is 16
    const Plot& plot;
    Int3 lo; // the box's lowest cell
    std::vector<uint8_t> known = std::vector<uint8_t>((size_t)kSide * kSide * kSide, 0); // 0 not read, 1 open, 2 shaded
    bool blocks(Int3 c) {
        const unsigned x = (unsigned)(c.x - lo.x), y = (unsigned)(c.y - lo.y), z = (unsigned)(c.z - lo.z);
        if (x >= kSide || y >= kSide || z >= kSide) return read(c);
        uint8_t& k = known[((size_t)z * kSide + y) * kSide + x];
        if (!k) k = read(c) ? 2 : 1;
        return k == 2;
    }
    bool read(Int3 c) { ++gSkyCellReads; return CellBlocksSky(plot, c); }
};
}

void Plot::touchSection(Int3 key) {
    Section& s = sections[key];
    ++s.gen;
    farStale.insert(key); // (#5492)
    if (!s.dirty) { s.dirty = true; dirtyKeys.push_back(key); }
    if (s.version != version) { // (#3652) one ring entry per section per version bump
        s.version = version;
        const SectionChange e{ version, key };
        if (sectionRing.size() < kSectionRingCapacity) sectionRing.push_back(e);
        else sectionRing[(size_t)(ringCount % kSectionRingCapacity)] = e;
        ++ringCount;
    }
}

static uint64_t SkyColKey(int x, int z) { return ((uint64_t)(uint32_t)x << 32) | (uint32_t)z; } // (#3564) column key: bijective x, z packing

void Plot::markDirty(Int3 cell) {
    PROFILE_SCOPE("plot markDirty");
    ++farVersion; // (#3564 B) the far tile cache re-reads this plot when it moves
    // The cell's section, and neighbours' sections when it sits on a section face (face culling).
    for (int a = 0; a < 7; ++a) {
        Int3 c = cell;
        if (a == 1) c.x--; else if (a == 2) c.x++; else if (a == 3) c.y--; else if (a == 4) c.y++; else if (a == 5) c.z--; else if (a == 6) c.z++;
        touchSection(SectionOf(c));
    }
    markMicroDirty(cell); // (#3405) a part edit changes the micro mesh's culling too
    // (#3564) Bucketed: only the 41x41 columns within 20 cells of the cell; same rule as #3405 M12: drop y <= cell.y + 1.
    for (int dx = -20; dx <= 20; ++dx)
        for (int dz = -20; dz <= 20; ++dz) {
            auto col = microSkyCache.find(SkyColKey(cell.x + dx, cell.z + dz));
            if (col == microSkyCache.end()) continue;
            auto& ys = col->second;
            for (auto it = ys.begin(); it != ys.end();) {
                ++microSkyVisitCount;
                if (it->first <= cell.y + 1) it = ys.erase(it); else ++it;
            }
            if (ys.empty()) microSkyCache.erase(col); // empty columns do not accumulate
        }
}

// (#3405) The micro mesh's own dirty sections: the same rule as markDirty, over the sections holding bits.
bool Plot::microSnapshot(Int3 key, const PlanetField* field, MicroSectionInput& out) const {
    const int lo = key.x * kSectionCells, hi = lo + kSectionCells; // the section's cells on x
    bool any = false;
    for (int x = lo; x < hi && !any; ++x)
        for (int y = key.y * kSectionCells; y < (key.y + 1) * kSectionCells && !any; ++y)
            for (int z = key.z * kSectionCells; z < (key.z + 1) * kSectionCells && !any; ++z)
                any = micro.count({ x, y, z }) > 0;
    if (!any) return false; // nothing of this section holds bits: the caller leaves the input alone
    out.key = key;
    out.cells.clear(); out.masks.clear(); out.sky.clear(); out.sunShut.clear();
    // The section's cells plus the ring around them: a face on the section's edge is culled against a neighbour's cell.
    for (int x = lo - 1; x <= hi; ++x)
        for (int y = key.y * kSectionCells - 1; y <= (key.y + 1) * kSectionCells; ++y)
            for (int z = key.z * kSectionCells - 1; z <= (key.z + 1) * kSectionCells; ++z) {
                const Int3 c{ x, y, z };
                auto it = micro.find(c);
                if (it != micro.end()) out.cells[c] = it->second;
                auto cp = cells.find(c);
                // (#3405) only opaque shape parts cull a bit's face: glass and machines are seen through or around.
                if (cp != cells.end() && PartBlocksSky(parts[cp->second.part])) out.masks[c] = MicroShapeMask(cp->second.shape);
            }
    out.matColor.clear();
    for (int i = 0; i < BuildMaterialCount(); ++i) {
        Color c = GetBuildMaterial(i).color;
        Part p{}; // a shape, so the pattern comes from the material's item
        p.type = PartType::Cube;
        p.material = (uint8_t)i;
        c.a = PartPatternOf(p);
        out.matColor.push_back(c);
    }
    // Sky exposure of each micro cell (as buildSection probes a part cell): 1 open, 0 buried.
    for (const auto& kv : out.cells) {
        const Int3& c = kv.first;
        if (c.x < lo || c.x >= hi || c.y < key.y * kSectionCells || c.y >= (key.y + 1) * kSectionCells ||
            c.z < key.z * kSectionCells || c.z >= (key.z + 1) * kSectionCells) continue; // only the section's own cells
        float s = 1.0f;
        if (field) {
            const Vector3 centre = toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize });
            const float len = Vector3Length(centre);
            if (len > 1.0f) field->materialSky(centre, 1.0f, 1.0f, Vector3Scale(centre, 1.0f / len), s);
        }
        out.sky[c] = std::min(s, microCellSky(c)); // (#3405 M12) the terrain's sky, dimmed by what the plot's own parts leave open
        if (SunShutPack([&](Int3 q) { return CellBlocksSky(*this, q); }, { c.x, c.y + 1, c.z }, s) > 0.0f) out.sunShut.insert(c); // (#4881)
    }
    return true;
}

// (#3405 M12) The open share (0..1) of the sky above a micro cell, cached. The probe is buildSection's faceSky over the cell:
// the same 37 rays from the cell's centre (up, and rings of 12 at 50, 20 and -20 degrees), each stopped by the plot's own
// solid cells (glass lets light by) within 16 cells (8 m), weighted by the cosine to up and the ring's brightness. The open
// share is the weight that reaches the sky over the total. Main thread only: the cache is not locked.
float Plot::microCellSky(Int3 cell) const {
    const uint64_t colKey = SkyColKey(cell.x, cell.z); auto col = microSkyCache.find(colKey);
    if (col != microSkyCache.end()) { auto hit = col->second.find(cell.y); if (hit != col->second.end()) return hit->second; }
    if (!gSkyProbes) return 1.0f; // (#369) the probes are off: every cell keeps the terrain's sky
    struct SkyRay { Vector3 d; float w; };
    static const std::vector<SkyRay> kSkyRays = [] {
        std::vector<SkyRay> r{ { { 0, 1, 0 }, 1.0f } };
        const float elev[3] = { 50.0f, 20.0f, -20.0f }, bright[3] = { 1.0f, 0.8f, 0.35f };
        for (int e = 0; e < 3; ++e)
            for (int a = 0; a < 12; ++a) {
                const float el = elev[e] * DEG2RAD, az = (a + 0.5f * e) * (2.0f * PI / 12.0f);
                r.push_back({ { cosf(el) * cosf(az), sinf(el), cosf(el) * sinf(az) }, bright[e] });
            }
        return r;
    }();
    ++microProbeCount;
    const Vector3 n = { 0, 1, 0 }; // the cell's ceiling: the micro mesh's own faces look up out of it
    const Vector3 centre = { (cell.x + 0.5f) * kCellSize, (cell.y + 0.5f) * kCellSize, (cell.z + 0.5f) * kCellSize };
    static const float dist[10] = { 1.0f, 1.5f, 2.0f, 3.0f, 4.0f, 5.0f, 6.5f, 8.0f, 11.0f, 16.0f }; // cells (0.5 m)
    const Vector3 o = Vector3Add(centre, Vector3Scale(n, 0.6f)); // the rays start just above the ceiling
    float open = 0.0f, total = 0.0f;
    for (const SkyRay& ray : kSkyRays) {
        const float w = Vector3DotProduct(ray.d, n) * ray.w;
        if (w <= 0.02f) continue;
        total += w;
        bool blocked = false;
        for (float s : dist) {
            const Vector3 q = Vector3Add(o, Vector3Scale(ray.d, s));
            const Int3 qc = { (int)floorf(q.x), (int)floorf(q.y), (int)floorf(q.z) };
            auto it = cells.find(qc);
            if (it == cells.end()) continue;
            const Part& bp = parts[it->second.part];
            if (IsShape(bp.type) && PartPatternOf(bp) != PatGlass) { blocked = true; break; }
        }
        if (!blocked) open += w;
    }
    const float share = total > 0.0f ? open / total : 1.0f;
    microSkyCache[colKey][cell.y] = share;
    return share;
}

float Plots_SkyOpen(const PlotSet& set, Vector3 bodyLocal) {
    float open = 1.0f;
    for (const auto& plot : set.plots)
        if (!plot->cells.empty() && Vector3Distance(plot->toBody({ 0, 0, 0 }), bodyLocal) < 60.0f)
            open = std::min(open, plot->microCellSky(plot->cellAt(plot->toPlot(bodyLocal))));
    return open;
}

// The shape of the part cell at c (full cube if none / for full parts).
static bool CellShapeAt(const Plot& plot, Int3 c, CellShape& shape) {
    auto it = plot.cells.find(c);
    if (it == plot.cells.end()) return false;
    shape = it->second.shape;
    return true;
}

void CellShapeFaces(const CellShape& shape, std::vector<std::vector<Vector3>>& out) {
    out.clear();
    // The cube's faces clipped by the shape's planes, then the caps on those planes (as Plot::buildSection meshes them).
    for (int f = 0; f < 6; ++f) {
        const int clips = (shape.unioned && shape.planes >= 2) ? shape.planes : 1; // (#3727)
        for (int cl = 0; cl < clips; ++cl) {
            std::vector<Vector3> poly = CubeFace(f);
            if (clips == 1) for (int i = 0; i < shape.planes; ++i) Clip(poly, shape.n[i], shape.d[i]);
            else Clip(poly, shape.n[cl], shape.d[cl]);
            if (poly.size() >= 3) out.push_back(poly);
        }
    }
    for (int i = 0; i < shape.planes; ++i) {
        const Vector3 n = Vector3Normalize(shape.n[i]);
        const float d = shape.d[i] / Vector3Length(shape.n[i]);
        const Vector3 t = Vector3Normalize(Vector3CrossProduct(n, fabsf(n.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const Vector3 b = Vector3CrossProduct(n, t);
        const Vector3 o = Vector3Scale(n, d);
        std::vector<Vector3> poly = { Vector3Add(o, Vector3Add(Vector3Scale(t, -3), Vector3Scale(b, -3))), Vector3Add(o, Vector3Add(Vector3Scale(t, 3), Vector3Scale(b, -3))),
                                      Vector3Add(o, Vector3Add(Vector3Scale(t, 3), Vector3Scale(b, 3))), Vector3Add(o, Vector3Add(Vector3Scale(t, -3), Vector3Scale(b, 3))) };
        for (int f = 0; f < 6; ++f) Clip(poly, kFaceN[f], f & 1 ? 1.0f : 0.0f);
        for (int j = 0; j < shape.planes; ++j) if (j != i) { // (#3727) a union cap stops where the other wedge takes over
            if (shape.unioned) Clip(poly, Vector3Scale(shape.n[j], -1.0f), -shape.d[j]);
            else Clip(poly, shape.n[j], shape.d[j]);
        }
        if (poly.size() >= 3) out.push_back(poly);
    }
}

void Plot::remeshAll() {
    std::vector<Int3> keys; // (#3564) collected first: a key touched below makes its section if it has none
    keys.reserve(sections.size());
    for (const auto& kv : sections) keys.push_back(kv.first);
    for (const Int3& key : keys) touchSection(key);
    microAllDirty = true; // (#3405) the micro meshes cull against part shapes too, so they are rebuilt as well
}

void Plot::remeshWhere(const std::function<bool(const Part&)>& changed) {
    std::unordered_set<Int3> keys;
    for (const auto& c : cells) if (changed(parts[c.second.part])) keys.insert(SectionOf(c.first));
    for (const Int3& key : keys) touchSection(key);
}

// (#3405) The section mesh jobs' shared state: the worker pushes finished meshes, the main thread uploads them.
struct Plot::SectionJobState {
    std::mutex m;
    std::vector<SectionDone> done;
    std::unordered_set<Int3> inflight;
};

static bool SectionJobsEnabled() { // (#3405) worker section jobs: on by default; RAYLIBGAME_SECTION_JOBS='0' is the A/B switch back to the synchronous path
    const char* v = std::getenv("RAYLIBGAME_SECTION_JOBS");
    return !(v && v[0] == '0');
}

void PlotSet::meshDirty(const Planetoid& body, const DVec3& renderOrigin, Vector3 eye, double budgetMs) {
    PROFILE_SCOPE("plot remesh");
    const PlanetField* field = dynamic_cast<const PlanetField*>(body.field.get());
    const auto t0 = std::chrono::steady_clock::now();
    auto elapsedMs = [&]() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); };
    // 1. Drain finished worker jobs into sectionReady first, for every plot, before any early return.
    for (auto& p : plots) {
        if (!p->sectionJobs) p->sectionJobs = std::make_shared<Plot::SectionJobState>();
        std::vector<Plot::SectionDone> done;
        {
            std::lock_guard<std::mutex> l(p->sectionJobs->m);
            done.swap(p->sectionJobs->done);
            for (const auto& d : done) p->sectionJobs->inflight.erase(d.key);
        }
        for (const auto& d : done) {
            auto it = p->sections.find(d.key);
            if (it == p->sections.end() || d.gen <= it->second.drawnGen) continue;
            auto existing = std::find_if(p->sectionReady.begin(), p->sectionReady.end(), [&](const Plot::SectionDone& r) { return r.key == d.key; });
            if (existing == p->sectionReady.end()) p->sectionReady.push_back(d);
            else if (d.gen > existing->gen) *existing = d; // one entry per key: newer gen replaces older
        }
    }
    // 2. Upload phase: nearest-first, at least one, budget checked only after at least one upload.
    {
        struct ReadyJob { float d2; Plot* plot; Int3 key; };
        std::vector<ReadyJob> ready;
        for (auto& p : plots) {
            if (p->sectionReady.empty()) continue;
            const Matrix model = p->cellModel(body, renderOrigin);
            for (const auto& e : p->sectionReady)
                ready.push_back({ Vector3DistanceSqr(Vector3Transform(PlotSectionCentre(e.key), model), eye), p.get(), e.key });
        }
        std::sort(ready.begin(), ready.end(), [](const ReadyJob& a, const ReadyJob& b) { return a.d2 < b.d2; });
        bool uploadedAny = false;
        for (const ReadyJob& r : ready) {
            auto& vec = r.plot->sectionReady;
            auto it = std::find_if(vec.begin(), vec.end(), [&](const Plot::SectionDone& e) { return e.key == r.key; });
            if (it == vec.end()) continue; // already handled
            Plot::SectionDone entry = *it;
            auto sit = r.plot->sections.find(entry.key);
            if (sit == r.plot->sections.end() || entry.gen <= sit->second.drawnGen) { // stale at upload time
                vec.erase(it);
            } else {
                r.plot->uploadSectionMesh(entry.key, sit->second, *entry.out, entry.gen);
                vec.erase(it);
                uploadedAny = true;
            }
            if (uploadedAny && elapsedMs() >= budgetMs) break;
        }
    }
    struct Job { float d2; Plot* plot; Int3 key; };
    auto collectNearest = [&]() { // dirtyKeys, nearest-first (the #134 occlusion skip included)
        std::vector<Job> jobs;
        for (auto& p : plots) {
            if (p->dirtyKeys.empty() || gOcclusionSkipPlots.count(static_cast<uint32_t>(p->id))) continue; // (#134) a skipped plot is not drawn
            const Matrix model = p->cellModel(body, renderOrigin);
            for (const Int3& k : p->dirtyKeys)
                jobs.push_back({ Vector3DistanceSqr(Vector3Transform(PlotSectionCentre(k), model), eye), p.get(), k });
        }
        std::sort(jobs.begin(), jobs.end(), [](const Job& a, const Job& b) { return a.d2 < b.d2; });
        return jobs;
    };
    auto pruneDirty = [](Plot* p) {
        std::vector<Int3>& d = p->dirtyKeys;
        d.erase(std::remove_if(d.begin(), d.end(), [p](const Int3& k) { return !p->sections[k].dirty; }), d.end());
    };
    // 3. No-budget: every dirty section, inline (snapshots when jobs are on, else buildSection).
    if (budgetMs >= kPlotMeshNoBudget) {
        std::vector<Job> jobs = collectNearest();
        if (jobs.empty()) return;
        std::unordered_set<Plot*> touched;
        for (const Job& j : jobs) {
            Plot::Section& s = j.plot->sections[j.key];
            ++s.gen; // stale in-flight jobs for this section
            if (SectionJobsEnabled()) {
                SectionInput in;
                if (j.plot->sectionSnapshot(j.key, field, in)) {
                    SectionMeshOut out;
                    const auto buildT0 = std::chrono::steady_clock::now();
                    Section_Mesh(in, out);
                    Plot_Stats().buildMs += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - buildT0).count();
                    ++Plot_Stats().sectionBuilds;
                    j.plot->uploadSectionMesh(j.key, s, out, s.gen);
                    s.built = true;
                } else { // empty: unload/reset, drawn current
                    if (s.mesh.vaoId) UnloadMesh(s.mesh);
                    if (s.glass.vaoId) UnloadMesh(s.glass);
                    s.mesh = Mesh{}; s.glass = Mesh{};
                    s.drawnGen = s.gen; s.dirty = false; s.pending = false;
                    s.built = true;
                    j.plot->dirtyKeys.erase(std::remove(j.plot->dirtyKeys.begin(), j.plot->dirtyKeys.end(), j.key), j.plot->dirtyKeys.end());
                }
            } else {
                j.plot->buildSection(j.key, s, s.cells, field); // clears s.dirty
                s.drawnGen = s.gen; s.pending = false;
            }
            touched.insert(j.plot);
        }
        for (Plot* p : touched) pruneDirty(p);
        return;
    }
    // 4. Switch off: build nearest-first until budget, one at least. The first-build cap applies here too, as in the worker path below.
    if (!SectionJobsEnabled()) {
        std::vector<Job> jobs = collectNearest();
        if (jobs.empty()) return;
        std::unordered_set<Plot*> built;
        int firstBuilds = 0;
        for (const Job& j : jobs) {
            Plot::Section& s = j.plot->sections[j.key];
            const bool first = !s.built;
            if (first && firstBuilds >= kPlotFirstBuildsPerFrame) continue; // leave dirty for a later call
            j.plot->buildSection(j.key, s, s.cells, field); // clears s.dirty
            s.drawnGen = s.gen; s.pending = false;
            if (first) ++firstBuilds;
            built.insert(j.plot);
            if (elapsedMs() >= budgetMs) break;
        }
        for (Plot* p : built) pruneDirty(p);
        return;
    }
    // 5. Worker path: snapshot dirty sections (not already in flight), submit, at least one.
    std::vector<Job> jobs = collectNearest();
    if (jobs.empty()) return;
    bool submittedAny = false;
    int firstBuilds = 0;
    for (const Job& j : jobs) {
        const bool first = !j.plot->sections[j.key].built;
        if (first && firstBuilds >= kPlotFirstBuildsPerFrame) continue; // before any snapshot/submit: leave dirty
        if (!j.plot->sectionJobs) j.plot->sectionJobs = std::make_shared<Plot::SectionJobState>();
        {
            std::lock_guard<std::mutex> l(j.plot->sectionJobs->m);
            if (j.plot->sectionJobs->inflight.count(j.key)) continue;
        }
        SectionInput in;
        if (!j.plot->sectionSnapshot(j.key, field, in)) { // empty: unload/reset, bump gen first
            Plot::Section& s = j.plot->sections[j.key];
            if (s.mesh.vaoId) UnloadMesh(s.mesh);
            if (s.glass.vaoId) UnloadMesh(s.glass);
            s.mesh = Mesh{}; s.glass = Mesh{};
            ++s.gen; s.drawnGen = s.gen; s.dirty = false; s.pending = false;
            s.built = true;
            if (first) ++firstBuilds;
            j.plot->dirtyKeys.erase(std::remove(j.plot->dirtyKeys.begin(), j.plot->dirtyKeys.end(), j.key), j.plot->dirtyKeys.end());
        } else {
            Plot::Section& s = j.plot->sections[j.key];
            s.dirty = false; s.pending = true;
            s.built = true;
            if (first) ++firstBuilds;
            j.plot->dirtyKeys.erase(std::remove(j.plot->dirtyKeys.begin(), j.plot->dirtyKeys.end(), j.key), j.plot->dirtyKeys.end());
            const uint32_t gen = s.gen;
            auto st = j.plot->sectionJobs;
            auto inPtr = std::make_shared<SectionInput>(std::move(in));
            {
                std::lock_guard<std::mutex> l(st->m);
                st->inflight.insert(j.key);
            }
            WorldJobs().submit(-1.0f, [st, key = j.key, gen, inPtr] {
                SectionMeshOut out;
                const auto buildT0 = std::chrono::steady_clock::now();
                Section_Mesh(*inPtr, out);
                Plot_Stats().buildMs += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - buildT0).count();
                ++Plot_Stats().sectionBuilds;
                std::lock_guard<std::mutex> l(st->m);
                st->done.push_back({ key, gen, std::make_shared<SectionMeshOut>(std::move(out)) });
            }, false, JobTag::SectionMesh);
            submittedAny = true;
        }
        if (submittedAny && elapsedMs() >= budgetMs) break;
    }
}

// (#3405) One finished section: its near mesh and its far LOD mesh (the same section downsampled).
struct MicroDone {
    Int3 key;
    std::shared_ptr<MicroSectionMesh> near, far;
};

// (#3405) The micro mesh jobs' shared state: the worker pushes finished meshes, the main thread uploads them.
struct Plot::MicroJobState {
    std::mutex m;
    std::vector<MicroDone> done; // finished, not uploaded yet
    std::unordered_set<Int3> inflight;                                    // sections a job is building now
};

// (#3564 B) The far tile bake jobs' shared state, mirroring MicroJobState: the worker pushes finished meshes,
// the main thread uploads them.
struct PlotSet::FarJobState { std::mutex m; std::vector<std::pair<Int3, FarMeshData>> done; std::unordered_set<Int3> inflight, pending; }; // pending: (#5492) tiles to re-bake

// (#3405) Main thread, at the top of draw and drawDepth: upload the finished micro meshes, then start up to 4 more jobs.
void Plot::updateMicro(const PlanetField* field) {
    PROFILE_SCOPE("plot micro");
    if (!microJobs) microJobs = std::make_shared<MicroJobState>();
    if (microAllDirty) { // a fresh or loaded plot: every section holding bits is dirty (microAllDirty is cleared once)
        microAllDirty = false;
        for (const auto& kv : micro) microDirty.insert(SectionOf(kv.first));
    }
    std::vector<MicroDone> done;
    {
        std::lock_guard<std::mutex> l(microJobs->m);
        done.swap(microJobs->done);
    }
    // As buildSection's upload: the micro mesh's own vertex buffers, into `into` under `key`.
    auto upload = [this](std::unordered_map<Int3, Mesh>& into, Int3 key, const MicroSectionMesh& m) {
        auto it = into.find(key);
        if (it != into.end()) { if (it->second.vaoId) UnloadMesh(it->second); into.erase(it); }
        if (m.pos.empty()) return; // nothing left to draw: the entry stays gone
        Mesh g{};
        g.vertexCount = (int)(m.pos.size() / 3);
        g.triangleCount = g.vertexCount / 3;
        g.vertices = (float*)MemAlloc((unsigned int)(m.pos.size() * sizeof(float)));
        g.normals = (float*)MemAlloc((unsigned int)(m.nrm.size() * sizeof(float)));
        g.colors = (unsigned char*)MemAlloc((unsigned int)m.col.size());
        g.texcoords = (float*)MemAlloc((unsigned int)(m.sky.size() * sizeof(float)));
        memcpy(g.vertices, m.pos.data(), m.pos.size() * sizeof(float));
        memcpy(g.normals, m.nrm.data(), m.nrm.size() * sizeof(float));
        memcpy(g.colors, m.col.data(), m.col.size());
        memcpy(g.texcoords, m.sky.data(), m.sky.size() * sizeof(float));
        GpuMemTag tag("parts micro"); // VRAM accounting (#302)
        UploadMesh(&g, false);
        into[key] = g;
    };
    {
        PROFILE_SCOPE("plot micro upload");
        for (const auto& d : done) {
            microJobs->inflight.erase(d.key);
            upload(microMeshes, d.key, *d.near);
            upload(microFarMeshes, d.key, *d.far);
        }
    }
    // A section in flight stays in microDirty (skipped) until its job is done.
    int started = 0;
    for (auto it = microDirty.begin(); it != microDirty.end() && started < 4; ) {
        if (microJobs->inflight.count(*it)) { ++it; continue; }
        const Int3 key = *it;
        it = microDirty.erase(it);
        auto in = std::make_shared<MicroSectionInput>();
        if (!microSnapshot(key, field, *in)) { // the bits went away: drop the mesh, no job
            auto old = microMeshes.find(key);
            if (old != microMeshes.end()) { if (old->second.vaoId) UnloadMesh(old->second); microMeshes.erase(old); }
            auto oldFar = microFarMeshes.find(key);
            if (oldFar != microFarMeshes.end()) { if (oldFar->second.vaoId) UnloadMesh(oldFar->second); microFarMeshes.erase(oldFar); }
            continue;
        }
        microJobs->inflight.insert(key);
        ++started;
        WorldJobs().submit(2.0f, [st = microJobs, key, in] {
            auto r = std::make_shared<MicroSectionMesh>();
            MicroSection_Mesh(*in, *r);
            auto fin = std::make_shared<MicroSectionInput>(); // the same section, downsampled for the far LOD
            *fin = *in;
            fin->far = true;
            auto rf = std::make_shared<MicroSectionMesh>();
            MicroSection_Mesh(*fin, *rf);
            std::lock_guard<std::mutex> l(st->m);
            st->done.push_back({ key, r, rf });
        }, false, JobTag::ChunkMesh);
    }
}

PlotStats& Plot_Stats() { static PlotStats s; return s; }

int Plot::sectionCount() const { return (int)sections.size(); }

int Plot::dirtySectionCount() const { return (int)dirtyKeys.size(); }

int Plot::microPending() const {
    int n = (int)microDirty.size();
    if (microJobs) { std::lock_guard<std::mutex> l(microJobs->m); n += (int)microJobs->inflight.size(); }
    if (microAllDirty && !micro.empty()) ++n;
    return n;
}

int Plot::sectionCellCount(Int3 key) const {
    auto it = sections.find(key);
    return it != sections.end() ? (int)it->second.cells.size() : 0;
}

const std::vector<Int3>* Plot::sectionCells(Int3 key) const {
    auto it = sections.find(key);
    return it != sections.end() ? &it->second.cells : nullptr;
}

bool Plot::sectionDirtyAt(Int3 cell) const {
    auto it = sections.find(SectionOf(cell));
    return it != sections.end() && (it->second.dirty || it->second.pending);
}

// (#3564 B) The far tile of a plot-local point: the point in plot metres becomes a body-local point through the plot's
// own axes, added in double (DVec3) so the tile key stays exact 60 km out.
static Int3 PlotPointTile(const Plot& p, const Vector3& c) {
    return FarTileOfD(p.origin + DVec3(p.east) * c.x + DVec3(p.up) * c.y + DVec3(p.north) * c.z);
}

static Int3 PlotSectionTile(const Plot& p, Int3 key) {
    return PlotPointTile(p, PlotSectionCentre(key));
}

// (#3564 B) One corner of a section's 8 m AABB in plot metres: dx, dy, dz pick its low (0) or high (1) end along the
// plot axes, so key * s + (dx, dy, dz) * s are the AABB's own corners (PlotSectionCentre's is its centre).
static Vector3 PlotSectionCorner(Int3 key, int dx, int dy, int dz) {
    const float s = kSectionCells * kCellSize; // 8 m, one section
    return { (key.x + dx) * s, (key.y + dy) * s, (key.z + dz) * s };
}

// (#3564 B) The tiles this plot's sections fall in: a section's 8 m AABB can touch 8 tiles, so all 8 of its corners are
// mapped; the centre alone leaves the neighbours a straddling section reaches into unregistered (holes). The set
// deduplicates.
void Plot::farTiles(std::unordered_set<Int3>& out) const {
    for (const auto& kv : sections) {
        if (kv.second.cells.empty()) continue; // a section with no cells holds no far geometry
        for (int i = 0; i < 8; ++i)
            out.insert(PlotPointTile(*this, PlotSectionCorner(kv.first, i & 1, (i >> 1) & 1, (i >> 2) & 1)));
    }
}

// (#5492) One section's far cells. A face on the section's border is marked hidden when the far cell past it exists, so
// the section merges on its own with the same faces as the whole plot. Every edit that changes such a mark touches this
// section too (markDirty).
static void PlotFarSectionCells(const Plot& p, const std::vector<Int3>& sectionCells, std::vector<FarCell>& out) {
    for (const Int3& c : sectionCells) {
        const auto it = p.cells.find(c);
        FarCell fc{ c, {} };
        if (it == p.cells.end() || !PlotFarCell(p, it->second, fc.color)) continue;
        for (int f = 0; f < 6; ++f) {
            const Int3 n = { c.x + (f == 0 ? -1 : f == 1 ? 1 : 0), c.y + (f == 2 ? -1 : f == 3 ? 1 : 0), c.z + (f == 4 ? -1 : f == 5 ? 1 : 0) };
            if (SectionOf(n) == SectionOf(c)) continue; // inside the section: the merge sees it
            const auto ni = p.cells.find(n);
            Color unused;
            if (ni != p.cells.end() && PlotFarCell(p, ni->second, unused)) fc.hidden |= (uint8_t)(1 << f);
        }
        out.push_back(fc);
    }
}

void PlotFarSync(FarTileCache& cache, Plot& p, const std::unordered_set<Int3>& tiles, std::unordered_set<Int3>& dirtyOut) {
    const FarFrame frame = PlotFarFrame(p);
    const FarPlotState* st = cache.plotState(p.id);
    // Everything once: a new plot, another instance under the same id, or a moved frame.
    const bool full = !st || st->serial != p.serial.v || !(st->frame.originD == frame.originD) || Vector3Distance(st->frame.east, frame.east) != 0.0f ||
                      Vector3Distance(st->frame.up, frame.up) != 0.0f || Vector3Distance(st->frame.north, frame.north) != 0.0f;
    FarSectionCells changed;
    std::unordered_set<Int3> changedTiles;
    auto read = [&](Int3 key, const std::vector<Int3>& sectionCells) {
        changed.push_back({ key, {} });
        Plot_Stats().farCellsRead += (long)sectionCells.size();
        PlotFarSectionCells(p, sectionCells, changed.back().second);
    };
    if (full) {
        for (const auto& kv : p.sections) read(kv.first, kv.second.cells);
    } else {
        for (const Int3& key : p.farStale) {
            const auto it = p.sections.find(key);
            if (it == p.sections.end()) continue;
            read(key, it->second.cells);
            for (int i = 0; i < 8; ++i) changedTiles.insert(PlotPointTile(p, PlotSectionCorner(key, i & 1, (i >> 1) & 1, (i >> 2) & 1)));
        }
    }
    p.farStale.clear();
    cache.updateSections(p.id, p.farVersion, p.serial.v, frame, tiles, full, std::move(changed), changedTiles, dirtyOut);
}

void Plot::rebuildDirty(const PlanetField* field) {
    if (dirtyKeys.empty()) return;
    PROFILE_SCOPE("plot remesh");
    std::vector<Int3> keys;
    keys.swap(dirtyKeys);
    for (const Int3& k : keys) { Section& s = sections[k]; ++s.gen; buildSection(k, s, s.cells, field); s.drawnGen = s.gen; s.pending = false; } // buildSection clears s.dirty
}

bool Plot::sectionSnapshot(Int3 key, const PlanetField* field, SectionInput& out) const {
    constexpr int kGridSide = kSectionGridSide; // 80 cells: 5 sections wide (key-2..key+2), each 16 cells
    auto self = sections.find(key);
    if (self == sections.end() || self->second.cells.empty()) return false;
    out = SectionInput{};
    out.key = key;
    out.grid.assign((size_t)kGridSide * kGridSide * kGridSide, SectionCell{});
    auto fill = [&](Int3 c) {
        const int gx = c.x - (key.x * 16 - 32), gy = c.y - (key.y * 16 - 32), gz = c.z - (key.z * 16 - 32);
        if (gx < 0 || gx >= kGridSide || gy < 0 || gy >= kGridSide || gz < 0 || gz >= kGridSide) return;
        auto it = cells.find(c);
        if (it == cells.end()) return;
        SectionCell& cell = out.grid[((size_t)gz * kGridSide + gy) * kGridSide + gx];
        const Part& pp = parts[it->second.part];
        cell.flags |= kCellOccupied;
        if (PartBlocksSky(pp)) cell.flags |= kCellBlocksSky;
        if (IsShape(pp.type) && PartPatternOf(pp) == PatGlass) cell.flags |= kCellGlass;
        if (it->second.shape.full) cell.flags |= kCellFull;
        if (const FreeXform* fm = freeMovedAt(c)) { cell.flags |= kCellFreeMoved; cell.xform = *fm; }
        cell.shape = it->second.shape;
    };
    for (int dx = -2; dx <= 2; ++dx)
        for (int dy = -2; dy <= 2; ++dy)
            for (int dz = -2; dz <= 2; ++dz) {
                auto n = sections.find(Int3{ key.x + dx, key.y + dy, key.z + dz });
                if (n == sections.end()) continue;
                for (const Int3& c : n->second.cells) fill(c);
            }
    out.ownCells.clear(); out.cellSky.clear();
    for (const Int3& c : self->second.cells) {
        auto it = cells.find(c);
        if (it == cells.end()) continue;
        const Part& pp = parts[it->second.part];
        SectionCell& cell = out.grid[((size_t)(c.z - (key.z * 16 - 32)) * kGridSide + (c.y - (key.y * 16 - 32))) * kGridSide + (c.x - (key.x * 16 - 32))];
        cell.color = PlotCellColor(pp);
        if (!IsSpinningPart(pp.type) && !(gPartArtModelOf ? gPartArtModelOf(pp) : gPartArtModel && gPartArtModel(pp.type))) cell.flags |= kCellMeshed;
        out.ownCells.push_back(c);
        float sky = 1.0f;
        if (field) {
            const Vector3 centre = toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize });
            const float len = Vector3Length(centre);
            if (len > 1.0f) field->materialSky(centre, 1.0f, 1.0f, Vector3Scale(centre, 1.0f / len), sky);
        }
        out.cellSky.push_back(sky);
    }
    out.skyProbes = gSkyProbes;
    out.sunShut = gSunShutFlags.load();
    out.partAo = !(std::getenv("RAYLIBGAME_PART_AO") && std::getenv("RAYLIBGAME_PART_AO")[0] == '0');
    out.aoStrength = std::getenv("RAYLIBGAME_PART_AO_STRENGTH") ? (float)std::atof(std::getenv("RAYLIBGAME_PART_AO_STRENGTH")) : 2.0f;
    out.splitGlass = Translucent_Enabled();
    return true;
}

void Plot::uploadSectionMesh(Int3 key, Section& s, const SectionMeshOut& out, uint32_t gen) {
    if (gen <= s.drawnGen) return;
    if (s.mesh.vaoId) UnloadMesh(s.mesh);
    if (s.glass.vaoId) UnloadMesh(s.glass);
    s.mesh = Mesh{};
    s.glass = Mesh{};
    auto upload = [](Mesh& m, const std::vector<float>& p, const std::vector<float>& n, const std::vector<unsigned char>& cl, const std::vector<float>& sk) {
        if (p.empty() || !IsWindowReady()) return;
        m.vertexCount = (int)(p.size() / 3);
        m.triangleCount = m.vertexCount / 3;
        m.vertices = (float*)MemAlloc((unsigned int)(p.size() * sizeof(float)));
        m.normals = (float*)MemAlloc((unsigned int)(n.size() * sizeof(float)));
        m.colors = (unsigned char*)MemAlloc((unsigned int)cl.size());
        m.texcoords = (float*)MemAlloc((unsigned int)(sk.size() * sizeof(float)));
        memcpy(m.vertices, p.data(), p.size() * sizeof(float));
        memcpy(m.normals, n.data(), n.size() * sizeof(float));
        memcpy(m.colors, cl.data(), cl.size());
        memcpy(m.texcoords, sk.data(), sk.size() * sizeof(float));
        GpuMemTag gm672_("parts");
        UploadMesh(&m, false);
    };
    if (out.glassRanges.empty()) { upload(s.mesh, out.pos, out.nrm, out.col, out.sky); }
    else {
        std::vector<float> op, on, os, gp, gn, gs;
        std::vector<unsigned char> oc, gc;
        size_t next = 0, r = 0;
        const size_t total = out.pos.size() / 3;
        while (next < total) {
            const bool inGlass = r < out.glassRanges.size() && next >= out.glassRanges[r].first;
            const size_t end = inGlass ? out.glassRanges[r].second : (r < out.glassRanges.size() ? out.glassRanges[r].first : total);
            auto& p = inGlass ? gp : op; auto& n = inGlass ? gn : on; auto& sk = inGlass ? gs : os; auto& cl = inGlass ? gc : oc;
            p.insert(p.end(), out.pos.begin() + 3 * next, out.pos.begin() + 3 * end);
            n.insert(n.end(), out.nrm.begin() + 3 * next, out.nrm.begin() + 3 * end);
            cl.insert(cl.end(), out.col.begin() + 4 * next, out.col.begin() + 4 * end);
            sk.insert(sk.end(), out.sky.begin() + 2 * next, out.sky.begin() + 2 * end);
            if (inGlass) ++r;
            next = end;
        }
        upload(s.mesh, op, on, oc, os);
        upload(s.glass, gp, gn, gc, gs);
    }
    gSkyCellReads += out.skyCellReads;
    s.drawnGen = gen;
    s.pending = (s.drawnGen != s.gen);
    if (!s.dirty && !s.pending) dirtyKeys.erase(std::remove(dirtyKeys.begin(), dirtyKeys.end(), key), dirtyKeys.end());
}

void Plot::buildSection(Int3 key, Section& s, const std::vector<Int3>& sectionCells, const PlanetField* field, const SectionMeshCapture* capture) {
    PROFILE_SCOPE("plot section build");
    // (#3564) The millisecond cost of this build, added whatever path the function returns by.
    struct BuildTimer {
        std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
        ~BuildTimer() {
            Plot_Stats().buildMs += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        }
    } buildTimer;
    ++Plot_Stats().sectionBuilds;
    if (s.mesh.vaoId) UnloadMesh(s.mesh);
    if (s.glass.vaoId) UnloadMesh(s.glass);
    s.mesh = Mesh{};
    s.glass = Mesh{};
    s.dirty = false;
    s.built = true;
    // (#2581) Glass cells go to their own mesh, drawn in the translucent queue: [first, end) vertex ranges in pos.
    const bool splitGlass = Translucent_Enabled();
    std::vector<std::pair<size_t, size_t>> glassRanges;
    auto isGlassCell = [&](Int3 q) {
        auto it = cells.find(q);
        if (it == cells.end()) return false;
        const Part& gp = parts[it->second.part];
        return IsShape(gp.type) && PartPatternOf(gp) == PatGlass;
    };
    std::map<std::array<int, 6>, float> vertexSky; // (#922) probed corners
    std::vector<float> pos, nrm, sky; // per vertex u = how buried (1 - sky exposure; parts.vs / parts.fs, #216)
    std::vector<unsigned char> col;
    const Int3 lo = { key.x * kSectionCells, key.y * kSectionCells, key.z * kSectionCells };
    SectionSkyCells skyCells{ *this, { lo.x - SectionSkyCells::kReach, lo.y - SectionSkyCells::kReach, lo.z - SectionSkyCells::kReach } };
    for (const Int3& c : sectionCells) {
        // Sky exposure of the cell (1 open, 0 buried ~10 m+): the terrain's own rule (materialSky's depth below
        // the original surface), from the cell centre. Parts underground took the full sky ambient (#216).
        float cellSky = 1.0f;
        if (field) {
            const Vector3 centre = toBody({ (c.x + 0.5f) * kCellSize, (c.y + 0.5f) * kCellSize, (c.z + 0.5f) * kCellSize });
            const float len = Vector3Length(centre);
            if (len > 1.0f) field->materialSky(centre, 1.0f, 1.0f, Vector3Scale(centre, 1.0f / len), cellSky);
        }
        // Under a roof (#369): five rays from each face through the plot's own cells (up, and four tilted 45 degrees,
        // 0.5-12 m); building blocks stop them, glass and small parts let light by. The open share (the up ray counts
        // double) dims a room's walls and floor, black a few metres from a window or a door.
        // (#922) The face's view of the sky over its hemisphere: straight up, rings of 12 at 50 and 20 degrees up, and a ring at
        // 20 degrees down (light off the ground outside), each ray weighted by the cosine to the face and the ring's brightness.
        // The roof stops the upward rays; rays out through a doorway or window give the inside a little light that falls off
        // with distance and angle (the share of the hemisphere the opening covers), the ceiling a little ground bounce. Open
        // faces stay at 1. A roof open at the sides still reads dim (#899: the overhead rays carry most of the weight).
        struct SkyRay { Vector3 d; float w; };
        static const std::vector<SkyRay> kSkyRays = [] {
            std::vector<SkyRay> r{ { { 0, 1, 0 }, 1.0f } };
            const float elev[3] = { 50.0f, 20.0f, -20.0f }, bright[3] = { 1.0f, 0.8f, 0.35f };
            for (int e = 0; e < 3; ++e)
                for (int a = 0; a < 12; ++a) {
                    const float el = elev[e] * DEG2RAD, az = (a + 0.5f * e) * (2.0f * PI / 12.0f);
                    r.push_back({ { cosf(el) * cosf(az), sinf(el), cosf(el) * sinf(az) }, bright[e] });
                }
            return r;
        }();
        auto faceSky = [&](Vector3 centre, Vector3 n) {
            if (!gSkyProbes) return cellSky;
            static const float dist[10] = { 1.0f, 1.5f, 2.0f, 3.0f, 4.0f, 5.0f, 6.5f, 8.0f, 11.0f, 16.0f }; // cells (0.5 m)
            const Vector3 o = Vector3Add(centre, Vector3Scale(n, 0.6f));
            float open = 0.0f, total = 0.0f;
            for (const SkyRay& ray : kSkyRays) {
                const float w = Vector3DotProduct(ray.d, n) * ray.w;
                if (w <= 0.02f) continue;
                total += w;
                bool blocked = false;
                for (float s : dist) {
                    const Vector3 q = Vector3Add(o, Vector3Scale(ray.d, s));
                    const Int3 qc = { (int)floorf(q.x), (int)floorf(q.y), (int)floorf(q.z) };
                    if (skyCells.blocks(qc)) { blocked = true; break; }
                }
                if (!blocked) open += w;
            }
            return std::min(cellSky, total > 0.0f ? open / total : 1.0f);
        };
        size_t emitted = pos.size() / 3;
        const FreeXform* turn = nullptr; // (#3289) set below when this cell's cube is drawn off the grid
        // (#4881) The cell a face looks into (its own cell counts as open: the march starts above it).
        auto sunPack = [&](Vector3 faceMid, Vector3 n) {
            const Vector3 q = Vector3Add(faceMid, Vector3Scale(n, 0.5f));
            Int3 from{ (int)floorf(q.x), (int)floorf(q.y), (int)floorf(q.z) };
            if (from == c) ++from.y;
            return 1.0f - cellSky + SunShutPack([&](Int3 b) { return skyCells.blocks(b); }, from, cellSky);
        };
        auto pushSky = [&](float fs) { // vertices without a face of their own
            for (size_t v = emitted; v < pos.size() / 3; ++v) { sky.push_back(1.0f - fs); sky.push_back(1.0f - cellSky); }
            emitted = pos.size() / 3;
        };
        // (#922) Per vertex (a little in from the corner, toward the face's middle), so the light grades smoothly across the
        // 0.5 m faces instead of stepping; corners shared by faces with the same normal are probed once.
        // (#926) A corner's value = the mean of the probes from the middles of the (up to 4) cell faces in its plane around
        // it, skipping middles whose ray origin sits in a solid cell. Probing at the corner itself let one corner of a quad
        // read much darker than the others (its rays start against the neighbouring part), and the two triangles of the quad
        // interpolated that differently: dark wedges and streaks on walls. Shared middles are probed once.
        auto probeAt = [&](Vector3 p, Vector3 n) {
            const std::array<int, 6> key = { (int)lroundf(p.x * 8.0f), (int)lroundf(p.y * 8.0f), (int)lroundf(p.z * 8.0f),
                                             (int)lroundf(n.x * 64.0f), (int)lroundf(n.y * 64.0f), (int)lroundf(n.z * 64.0f) };
            auto it = vertexSky.find(key);
            return it != vertexSky.end() ? it->second : (vertexSky[key] = faceSky(p, n));
        };
        auto solidCell = [&](Vector3 q) {
            return skyCells.blocks({ (int)floorf(q.x), (int)floorf(q.y), (int)floorf(q.z) });
        };
        // (#933 layer 1) Corner ambient occlusion: a face corner looks at the 3 cells around it in the layer in front of the
        // face (the two sides and the diagonal; both sides solid = the darkest), as voxel games do. Room corners, wall/floor
        // joints and the underside of shelves darken; the sun is untouched (ambient only, via the sky share).
        // RAYLIBGAME_PART_AO=0: off.
        static const bool partAo = !(getenv("RAYLIBGAME_PART_AO") && getenv("RAYLIBGAME_PART_AO")[0] == '0');
        auto cornerAo = [&](Vector3 vp, Vector3 faceMid, Vector3 n) {
            if (!partAo || fabsf(fabsf(n.x) + fabsf(n.y) + fabsf(n.z) - 1.0f) > 1e-3f) return 1.0f;
            const Vector3 t1 = fabsf(n.x) > 0.5f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
            const Vector3 t2 = Vector3CrossProduct(n, t1);
            const Vector3 dv = Vector3Subtract(vp, faceMid);
            const float s1 = Vector3DotProduct(dv, t1) >= 0.0f ? 1.0f : -1.0f, s2 = Vector3DotProduct(dv, t2) >= 0.0f ? 1.0f : -1.0f;
            const Vector3 front = Vector3Add(faceMid, Vector3Scale(n, 0.5f)); // the middle of the cell in front of the face
            const bool a = solidCell(Vector3Add(front, Vector3Scale(t1, s1))), b = solidCell(Vector3Add(front, Vector3Scale(t2, s2)));
            const bool c = solidCell(Vector3Add(front, Vector3Add(Vector3Scale(t1, s1), Vector3Scale(t2, s2))));
            static const float kLevel[4] = { 0.45f, 0.62f, 0.8f, 1.0f };
            static const float strength = getenv("RAYLIBGAME_PART_AO_STRENGTH") ? (float)atof(getenv("RAYLIBGAME_PART_AO_STRENGTH")) : 2.0f; // (#933) 2 = the default (user, 2026-11-19); 1 = the first tuning
            return std::clamp(1.0f - strength * (1.0f - kLevel[a && b ? 0 : 3 - (int)a - (int)b - (int)c]), 0.0f, 1.0f);
        };
        auto pushSkyVerts = [&](Vector3 faceMid, Vector3 n) {
            const bool axis = !turn && fabsf(fabsf(n.x) + fabsf(n.y) + fabsf(n.z) - 1.0f) < 1e-3f; // an axis-aligned face on the grid
            const Vector3 t1 = fabsf(n.x) > 0.5f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
            const Vector3 t2 = Vector3CrossProduct(n, t1);
            const float sunY = sunPack(faceMid, n); // (#4881)
            for (size_t v = emitted; v < pos.size() / 3; ++v) {
                const Vector3 vp = { lo.x + pos[3 * v] / kCellSize, lo.y + pos[3 * v + 1] / kCellSize, lo.z + pos[3 * v + 2] / kCellSize }; // (pos is in metres; the probes work in cells)
                float fs = 0.0f;
                int k = 0;
                if (axis) {
                    // The vertex snapped to the cell corners, then the middles of the 4 cell faces around it in its plane.
                    const Vector3 g = { roundf(vp.x), roundf(vp.y), roundf(vp.z) }; // (plot coordinates are cells)
                    for (int a = -1; a <= 1; a += 2)
                        for (int b = -1; b <= 1; b += 2) {
                            const Vector3 m = Vector3Add(g, Vector3Add(Vector3Scale(t1, 0.5f * a), Vector3Scale(t2, 0.5f * b)));
                            if (solidCell(Vector3Add(m, Vector3Scale(n, 0.5f)))) continue; // that middle is behind another part
                            fs += probeAt(m, n); ++k;
                        }
                }
                fs = k > 0 ? fs / k : probeAt(faceMid, n);
                if (!turn) fs *= cornerAo(vp, faceMid, n); // (#933)
                sky.push_back(1.0f - fs); sky.push_back(sunY);
            }
            emitted = pos.size() / 3;
        };
        auto polyCentre = [](const std::vector<Vector3>& poly) { Vector3 m{}; for (const Vector3& v : poly) m = Vector3Add(m, v); return Vector3Scale(m, 1.0f / (float)poly.size()); };
        const Vector3 cellLo = { (float)c.x, (float)c.y, (float)c.z };
        const size_t firstVertex = pos.size() / 3;
        const CellRef& ref = cells.at(c);
        const CellShape& shape = ref.shape;
        const Part& pp = parts[ref.part];
        if (IsSpinningPart(pp.type)) continue; // (#1269) shafts, cogs and cranks are drawn turning (rotationmodels.cpp)
        if (gPartArtModelOf ? gPartArtModelOf(pp) : gPartArtModel && gPartArtModel(pp.type)) continue; // (#2452) its .glb draws it (artsubmit.cpp)
        Color color = PlotCellColor(pp);
        const Vector3 base = { (float)(c.x - lo.x), (float)(c.y - lo.y), (float)(c.z - lo.z) };
        const bool glassCell = splitGlass && isGlassCell(c);
        turn = freeMovedAt(c);
        // Cube faces, clipped by the shape's planes; full faces against a full neighbour are hidden, except (#2581) an
        // opaque face behind a glass neighbour, which is seen through it.
        for (int f = 0; f < 6; ++f) {
            const int clips = (shape.unioned && shape.planes >= 2) ? shape.planes : 1; // (#3727)
            for (int cl = 0; cl < clips; ++cl) {
                std::vector<Vector3> poly = CubeFace(f);
                if (clips == 1) for (int i = 0; i < shape.planes; ++i) Clip(poly, shape.n[i], shape.d[i]);
                else Clip(poly, shape.n[cl], shape.d[cl]);
                if (poly.size() < 3) continue;
                if (!turn && PolyArea(poly) > 0.999f) {
                    CellShape ns;
                    const Int3 nc = { c.x + kFaceD[f].x, c.y + kFaceD[f].y, c.z + kFaceD[f].z };
                    if (CellShapeAt(*this, nc, ns) && ns.full && !freeMovedAt(nc) && (glassCell || !splitGlass || !isGlassCell(nc))) continue;
                }
                const float shade = f == 3 ? 1.0f : f == 2 ? 0.7f : 0.85f + 0.05f * (f & 1);
                Color fc = { (unsigned char)(color.r * shade), (unsigned char)(color.g * shade), (unsigned char)(color.b * shade), color.a };
                const Vector3 fn = turn ? FreeDir(*turn, kFaceN[f]) : kFaceN[f];
                if (turn) for (Vector3& v : poly) v = FreePoint(*turn, Int3{ 0, 0, 0 }, v); // (#3289) cell-local corners
                const Vector3 faceMid = Vector3Add(cellLo, polyCentre(poly));
                if (!turn && partAo && poly.size() == 4) {
                    // (#933) A quad's fan runs along the 0-2 diagonal; when the other pair of corners is the less occluded one,
                    // start the fan one corner on so the diagonal joins those (else the AO spreads into a wedge over the quad).
                    float ao[4];
                    for (int k = 0; k < 4; ++k) ao[k] = cornerAo(Vector3Add(cellLo, poly[k]), faceMid, kFaceN[f]);
                    if (ao[1] + ao[3] > ao[0] + ao[2]) std::rotate(poly.begin(), poly.begin() + 1, poly.end());
                }
                EmitPoly(poly, fn, base, fc, pos, nrm, col);
                pushSkyVerts(faceMid, fn);
            }
        }
        // Caps on the cutting planes.
        for (int i = 0; i < shape.planes; ++i) {
            const Vector3 n = Vector3Normalize(shape.n[i]);
            const float d = shape.d[i] / Vector3Length(shape.n[i]);
            const Vector3 t = Vector3Normalize(Vector3CrossProduct(n, fabsf(n.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            const Vector3 b = Vector3CrossProduct(n, t);
            const Vector3 o = Vector3Scale(n, d);
            std::vector<Vector3> poly = { Vector3Add(o, Vector3Add(Vector3Scale(t, -3), Vector3Scale(b, -3))), Vector3Add(o, Vector3Add(Vector3Scale(t, 3), Vector3Scale(b, -3))),
                                          Vector3Add(o, Vector3Add(Vector3Scale(t, 3), Vector3Scale(b, 3))), Vector3Add(o, Vector3Add(Vector3Scale(t, -3), Vector3Scale(b, 3))) };
            for (int f = 0; f < 6; ++f) {
                const Vector3 fn = kFaceN[f];
                Clip(poly, fn, f & 1 ? 1.0f : 0.0f); // inside the unit cube: x <= 1 / -x <= 0 ...
            }
            for (int j = 0; j < shape.planes; ++j) if (j != i) { // (#3727) a union cap stops where the other wedge takes over
                if (shape.unioned) Clip(poly, Vector3Scale(shape.n[j], -1.0f), -shape.d[j]);
                else Clip(poly, shape.n[j], shape.d[j]);
            }
            EmitPoly(poly, n, base, color, pos, nrm, col);
            if (!poly.empty()) pushSkyVerts(Vector3Add(cellLo, polyCentre(poly)), n); else pushSky(cellSky);
        }
        pushSky(cellSky); // anything emitted without a face of its own; "buried" = 1 - sky (meshes without it read 0 = open)
        if (glassCell && pos.size() / 3 > firstVertex) glassRanges.push_back({ firstVertex, pos.size() / 3 });
    }
    if (capture) const_cast<SectionMeshCapture&>(*capture) = { pos, nrm, sky, col, glassRanges };
    if (pos.empty()) return;
    // Split the vertices (whole triangles: cells emit triangle lists) into the opaque and the glass mesh.
    auto upload = [](Mesh& m, const std::vector<float>& p, const std::vector<float>& n, const std::vector<unsigned char>& cl, const std::vector<float>& sk) {
        if (p.empty() || !IsWindowReady()) return; // no window (a unit test): nothing to upload to
        m.vertexCount = (int)(p.size() / 3);
        m.triangleCount = m.vertexCount / 3;
        m.vertices = (float*)MemAlloc((unsigned int)(p.size() * sizeof(float)));
        m.normals = (float*)MemAlloc((unsigned int)(n.size() * sizeof(float)));
        m.colors = (unsigned char*)MemAlloc((unsigned int)cl.size());
        m.texcoords = (float*)MemAlloc((unsigned int)(sk.size() * sizeof(float)));
        memcpy(m.vertices, p.data(), p.size() * sizeof(float));
        memcpy(m.normals, n.data(), n.size() * sizeof(float));
        memcpy(m.colors, cl.data(), cl.size());
        memcpy(m.texcoords, sk.data(), sk.size() * sizeof(float));
        GpuMemTag gm672_("parts"); // VRAM accounting (#302)
        UploadMesh(&m, false);
    };
    if (glassRanges.empty()) { upload(s.mesh, pos, nrm, col, sky); return; }
    std::vector<float> op, on, os, gp, gn, gs;
    std::vector<unsigned char> oc, gc;
    size_t next = 0, r = 0;
    const size_t total = pos.size() / 3;
    while (next < total) {
        const bool inGlass = r < glassRanges.size() && next >= glassRanges[r].first;
        const size_t end = inGlass ? glassRanges[r].second : (r < glassRanges.size() ? glassRanges[r].first : total);
        auto& p = inGlass ? gp : op; auto& n = inGlass ? gn : on; auto& sk = inGlass ? gs : os; auto& cl = inGlass ? gc : oc;
        p.insert(p.end(), pos.begin() + 3 * next, pos.begin() + 3 * end);
        n.insert(n.end(), nrm.begin() + 3 * next, nrm.begin() + 3 * end);
        cl.insert(cl.end(), col.begin() + 4 * next, col.begin() + 4 * end);
        sk.insert(sk.end(), sky.begin() + 2 * next, sky.begin() + 2 * end);
        if (inGlass) ++r;
        next = end;
    }
    upload(s.mesh, op, on, oc, os);
    upload(s.glass, gp, gn, gc, gs);
}

Plot::~Plot() {
    for (auto& kv : sections) {
        if (kv.second.mesh.vaoId) UnloadMesh(kv.second.mesh);
        if (kv.second.glass.vaoId) UnloadMesh(kv.second.glass);
    }
    for (auto& kv : microMeshes) if (kv.second.vaoId) UnloadMesh(kv.second);
    for (auto& kv : microFarMeshes) if (kv.second.vaoId) UnloadMesh(kv.second);
}

int Plot::microTriangles() const {
    int n = 0;
    for (const auto& kv : microMeshes) if (kv.second.vaoId) n += kv.second.triangleCount;
    return n;
}

int Plot::microFarTriangles() const {
    int n = 0;
    for (const auto& kv : microFarMeshes) if (kv.second.vaoId) n += kv.second.triangleCount;
    return n;
}

int Plot::meshTriangles() const {
    int n = 0;
    for (const auto& kv : sections) {
        if (kv.second.mesh.vaoId) n += kv.second.mesh.triangleCount;
        if (kv.second.glass.vaoId) n += kv.second.glass.triangleCount;
    }
    return n;
}

int Plot::glassTriangles() const {
    int n = 0;
    for (const auto& kv : sections) if (kv.second.glass.vaoId) n += kv.second.glass.triangleCount;
    return n;
}

Matrix Plot::cellModel(const Planetoid& body, const DVec3& renderOrigin) const {
    const Matrix bodyM = body.localModel(origin, renderOrigin);
    Matrix r = MatrixIdentity();
    r.m0 = east.x; r.m4 = up.x; r.m8 = north.x;
    r.m1 = east.y; r.m5 = up.y; r.m9 = north.y;
    r.m2 = east.z; r.m6 = up.z; r.m10 = north.z;
    return MatrixMultiply(r, bodyM);
}

static Matrix PlotSectionModel(const Plot& p, const Planetoid& body, const RenderContext& ctx, Int3 key) {
    const float s = kSectionCells * kCellSize;
    const Vector3 off = Vector3Add(Vector3Add(Vector3Scale(p.east, key.x * s), Vector3Scale(p.up, key.y * s)), Vector3Scale(p.north, key.z * s));
    const Matrix bodyM = body.localModel(DVec3(p.origin.x + off.x, p.origin.y + off.y, p.origin.z + off.z), ctx.renderOrigin);
    Matrix r = MatrixIdentity();
    r.m0 = p.east.x; r.m4 = p.up.x; r.m8 = p.north.x;
    r.m1 = p.east.y; r.m5 = p.up.y; r.m9 = p.north.y;
    r.m2 = p.east.z; r.m6 = p.up.z; r.m10 = p.north.z;
    return MatrixMultiply(r, bodyM);
}

namespace {
// (#4891) The part meshes' draws into a shadow map, with the depth shader and vertex array state shared: DrawMesh binds
// and unbinds the shader and the material's textures (resources/depth.fs samples none) around every section. Binds at
// the first mesh, so a plot with nothing in the cascade touches no GL state.
class PartDepthDraws {
public:
    explicit PartDepthDraws(const Material& m) : material(m) {}
    PartDepthDraws(const PartDepthDraws&) = delete;
    PartDepthDraws& operator=(const PartDepthDraws&) = delete;
    ~PartDepthDraws() {
        if (!bound) return;
        rlDisableVertexArray();
        rlDisableShader();
    }
    void draw(const Mesh& mesh, const Matrix& model) {
        if (!bound) {
            rlEnableShader(material.shader.id);
            viewProj = MatrixMultiply(rlGetMatrixModelview(), rlGetMatrixProjection());
            stack = rlGetMatrixTransform();
            bound = true;
        }
        rlSetUniformMatrix(material.shader.locs[SHADER_LOC_MATRIX_MVP], MatrixMultiply(MatrixMultiply(model, stack), viewProj));
        rlEnableVertexArray(mesh.vaoId); // every caller's mesh is uploaded (GL 4.3: it has a vertex array)
        if (mesh.indices) rlDrawVertexArrayElements(0, mesh.triangleCount * 3, nullptr);
        else rlDrawVertexArray(0, mesh.vertexCount);
    }
private:
    const Material& material;
    Matrix viewProj{}, stack{};
    bool bound = false;
};
}

// (#2672 batch H) The shapes' tile atlas (parts.fs `texture0`): loaded once; missing, the patterns stay procedural. Pixel tiles magnify nearest (#2550), minify through trilinear mips (parts.fs reads each tile's mean at mip 6).
static Texture2D PartTiles() {
    static Texture2D tex{};
    static bool tried = false;
    if (tried) return tex;
    tried = true;
    const char* path = "resources/textures/parts_tiles.png";
    if (!FileExists(path)) return tex;
    GpuMemTag tag("part tiles");
    tex = LoadTexture(path);
    if (!tex.id) return tex;
    GenTextureMipmaps(&tex);
    rlTextureParameters(tex.id, RL_TEXTURE_MIN_FILTER, RL_TEXTURE_FILTER_MIP_LINEAR);
    rlTextureParameters(tex.id, RL_TEXTURE_MAG_FILTER, RL_TEXTURE_FILTER_NEAREST);
    if (GL_Caps().anisotropic) rlTextureParameters(tex.id, RL_TEXTURE_FILTER_ANISOTROPIC, (int)std::min(8.0f, GL_Caps().maxAnisotropy));
    return tex;
}

// (#3405) The micro meshes' near/far LOD switch, in metres of view distance.
static constexpr float kMicroNearM = 48.0f, kMicroFarM = 128.0f;
static constexpr float kSectionFarM = 200.0f; // (#3564) GUESS: past this distance a section draws solid-colour

int Plot::MicroLodFor(float distM) {
    if (distM < kMicroNearM) return 0; // the near mesh
    if (distM < kMicroFarM) return 1; // the far mesh takes over
    return 2; // past it the bits are not drawn at all
}

int Plot::SectionLodFor(float distM) { return distM < kSectionFarM ? 0 : 1; }

Vector3 PlotSectionCentre(Int3 key) {
    const float s = kSectionCells * kCellSize; // 8 m, one section
    return { (key.x + 0.5f) * s, (key.y + 0.5f) * s, (key.z + 0.5f) * s };
}

bool PlotSphereInFrustum(const Frustum* f, Vector3 centre, float radius) {
    return !f || f->sphereVisible(centre, radius); // no frustum: nothing is culled
}

// (#3564) Inclusive cell indices of the parts' cells (boxMin/boxMax) and of the micro cells (microMin/microMax),
// min > max when a box is empty; the sphere over them in plot metres.
bool Plot::bounds(Vector3& centre, float& radius) const {
    Vector3 lo = { 1e30f, 1e30f, 1e30f }, hi = { -1e30f, -1e30f, -1e30f };
    const auto grow = [&lo, &hi](Int3 a, Int3 b) {
        lo = Vector3Min(lo, Vector3{ (float)a.x, (float)a.y, (float)a.z });
        hi = Vector3Max(hi, Vector3{ (float)b.x, (float)b.y, (float)b.z });
    };
    bool any = false;
    if (boxMax.x >= boxMin.x) { grow(boxMin, boxMax); any = true; }
    if (microMax.x >= microMin.x) { grow(microMin, microMax); any = true; }
    if (!any) return false;
    const Vector3 a = Vector3Scale(lo, kCellSize);                            // low cell corners, metres
    const Vector3 c = Vector3Scale(Vector3Add(hi, Vector3{ 1, 1, 1 }), kCellSize); // high ones
    centre = Vector3Scale(Vector3Add(a, c), 0.5f);
    radius = Vector3Length(Vector3Scale(Vector3Subtract(c, a), 0.5f));         // half the diagonal
    return true;
}

// (#3564, #4862) The env flag is read once (first call) and cached: PartsProbe_On() runs per plot per frame, and getenv scans the
// whole environment each time. Tests that flip the variable mid-process call PartsProbe_Refresh() to re-read it.
static std::atomic<int> g_partsProbe{ -1 }; // -1 = not read yet
void PartsProbe_Refresh() { g_partsProbe.store(getenv("RAYLIBGAME_PARTS_PROBE") != nullptr ? 1 : 0, std::memory_order_relaxed); }
bool PartsProbe_On() {
    int v = g_partsProbe.load(std::memory_order_relaxed);
    if (v < 0) { PartsProbe_Refresh(); v = g_partsProbe.load(std::memory_order_relaxed); }
    return v != 0;
}

void Plot::draw(const Planetoid& body, const RenderContext& ctx, Shader shader) {
    static Material material = LoadMaterialDefault();
    material.shader = shader;
    const Texture2D tiles = PartTiles();
    if (tiles.id) material.maps[MATERIAL_MAP_DIFFUSE].texture = tiles;
    const bool probeOn = PartsProbe_On(); // (#3564) gate on the env flag: Windows test processes read GetTime() ~0 (kb core.gotcha-headless-gettime)
    const double probeMicro0 = probeOn ? GetTime() : 0.0; // (#3564)
    updateMicro(dynamic_cast<const PlanetField*>(body.field.get()));
    if (probeOn) Profiler_Sample("probe:plot micro", (GetTime() - probeMicro0) * 1000.0); // (#3564)
    const Matrix view = rlGetMatrixModelview();
    const Matrix inv = MatrixInvert(view);
    const Vector3 eye = { inv.m12, inv.m13, inv.m14 }; // render space

    // (#3564) Frustum cull, no distance cut: the plot's own sphere first, then each section's sphere before its mesh
    // matrix is built. A 1M-part world has ~6000 sections on a body and the matrix per section is the cost.
    const Matrix plotModel = cellModel(body, ctx.renderOrigin);
    Vector3 boundsCentre{}; float boundsRadius = 0.0f;
    const bool hasBounds = bounds(boundsCentre, boundsRadius);
    const Frustum* fr = (ctx.frustum && frustumCullingEnabled) ? ctx.frustum : nullptr;
    const bool plotSeen = !hasBounds || PlotSphereInFrustum(fr, Vector3Transform(boundsCentre, plotModel), boundsRadius + kFreeReachM);
    const double probeSubmit0 = probeOn ? GetTime() : 0.0; // (#3564)
    {
        PROFILE_SCOPE("plot draw sections");
        for (auto& kv : sections) {
            if (!kv.second.mesh.vaoId && !kv.second.glass.vaoId) continue;
            // (#3564) The section's sphere in plot metres through the plot's model: the same point its mesh matrix gives.
            const Vector3 centre = Vector3Transform(PlotSectionCentre(kv.first), plotModel);
            if (!plotSeen || !PlotSphereInFrustum(fr, centre, kPlotSectionRadiusM + kFreeReachM)) continue;
            // (#3564 B) The section's tile already drawn by its far mesh: the opaque sections of that tile are skipped this
            // frame. The glass submission below stays: glass keeps its translucent path at any distance.
            const bool tileFar = !farSkipTiles.empty() && farSkipTiles.count(PlotSectionTile(*this, kv.first)) != 0;
            const Matrix model = PlotSectionModel(*this, body, ctx, kv.first);
            if (!tileFar && kv.second.mesh.vaoId) {
                // (#3564) Past kSectionFarM: farSolid on, the shader draws the solid vertex colour, no pattern.
                // Set 1, draw, set 0 back (uniforms go to the bound program; cf. the glass lambda).
                if (SectionLodFor(Vector3Distance(centre, eye)) != 0) {
                    rlEnableShader(material.shader.id);
                    const int on = 1, off = 0;
                    const int farLoc = GetShaderLocation(material.shader, "farSolid");
                    SetShaderValue(material.shader, farLoc, &on, SHADER_UNIFORM_INT);
                    DrawMesh(kv.second.mesh, material, model);
                    SetShaderValue(material.shader, farLoc, &off, SHADER_UNIFORM_INT);
                    ++Plot_Stats().farDraws;
                } else {
                    DrawMesh(kv.second.mesh, material, model);
                }
                ++Plot_Stats().litDraws; // a far section is still one lit draw: the existing metric stays comparable
                if (ctx.drawCalls) ++*ctx.drawCalls;
            }
            if (kv.second.glass.vaoId) {
                // (#2581) Drawn later, sorted with the other translucent items. The flush runs after other passes changed the
                // shader's texture units, so it binds the lighting again; parts.fs blends while `translucent` is 1.
                const Mesh glass = kv.second.glass;
                const std::function<void(Shader&)> bind = ctx.bindSunLighting;
                int* calls = ctx.drawCalls;
                ++Plot_Stats().litDraws; // (#3564) one glass section submitted, drawn later in the flush
                Translucent_Submit(Vector3DistanceSqr(centre, eye), [glass, shader, bind, model, calls] {
                    Shader sh = shader;
                    material.shader = sh;
                    rlEnableShader(sh.id);
                    Translucent_BindOnce(bind, sh);
                    const int on = 1, off = 0;
                    static UniformLocs<1> cache; // (#4854)
                    const int loc = cache.get(sh, { "translucent" })[0];
                    SetShaderValue(sh, loc, &on, SHADER_UNIFORM_INT);
                    DrawMesh(glass, material, model);
                    SetShaderValue(sh, loc, &off, SHADER_UNIFORM_INT);
                    if (calls) ++*calls;
                });
            }
        }
    }
    if (probeOn) Profiler_Sample("probe:plot submit", (GetTime() - probeSubmit0) * 1000.0); // (#3564)
    // (#3405) The micro meshes, culled and drawn like the sections'. Past kMicroFarM they are not drawn at all.
    const double probeMicroDraw0 = probeOn ? GetTime() : 0.0; // (#3564)
    {
        PROFILE_SCOPE("plot draw micro");
        for (const auto& kv : microMeshes) {
            if (!kv.second.vaoId) continue;
            const Vector3 centre = Vector3Transform(PlotSectionCentre(kv.first), plotModel);
            const float d = Vector3Distance(centre, eye);
            microLod[kv.first] = MicroLodFor(d); // drawDepth has no eye: it draws what this draw decided
            if (!plotSeen || !PlotSphereInFrustum(fr, centre, kPlotSectionRadiusM)) continue;
            if (MicroLodFor(d) != 0) continue; // the far mesh takes over from here
            DrawMesh(kv.second, material, PlotSectionModel(*this, body, ctx, kv.first));
            ++Plot_Stats().litDraws;
            if (ctx.drawCalls) ++*ctx.drawCalls;
        }
        for (const auto& kv : microFarMeshes) { // the same sections downsampled, between the two switch distances
            if (!kv.second.vaoId) continue;
            const Vector3 centre = Vector3Transform(PlotSectionCentre(kv.first), plotModel);
            const float d = Vector3Distance(centre, eye);
            microLod[kv.first] = MicroLodFor(d);
            if (!plotSeen || !PlotSphereInFrustum(fr, centre, kPlotSectionRadiusM)) continue;
            if (MicroLodFor(d) != 1) continue;
            DrawMesh(kv.second, material, PlotSectionModel(*this, body, ctx, kv.first));
            ++Plot_Stats().litDraws;
            if (ctx.drawCalls) ++*ctx.drawCalls;
        }
    }
    if (probeOn) Profiler_Sample("probe:plot micro draw", (GetTime() - probeMicroDraw0) * 1000.0); // (#3564)
}

void Plot::drawDepth(const Planetoid& body, const RenderContext& ctx, Material& depth) {
    // (#3564) No rebuild here: PlotSet::meshDirty and Plot::draw (updateMicro) run once a frame before this, and
    // the shadow pass runs before the main pass, so a part placed this frame casts its shadow from the next one. What
    // is left is the cull. ctx.frustum is the cascade's frustum (scene.cpp renderCascade puts
    // Frustum::fromViewProj of the cascade's view-projection into the shadow context), so a plot or a section outside
    // it casts no shadow: at 1M parts this pass drew all ~6000 sections of a body.
    const Matrix plotModel = cellModel(body, ctx.renderOrigin);
    Vector3 boundsCentre{}; float boundsRadius = 0.0f;
    const bool hasBounds = bounds(boundsCentre, boundsRadius);
    const Frustum* fr = (ctx.frustum && frustumCullingEnabled) ? ctx.frustum : nullptr;
    if (hasBounds && !PlotSphereInFrustum(fr, Vector3Transform(boundsCentre, plotModel), boundsRadius + kFreeReachM)) return;
    const auto casts = [&plotModel, fr](Int3 key) {
        return PlotSphereInFrustum(fr, Vector3Transform(PlotSectionCentre(key), plotModel), kPlotSectionRadiusM + kFreeReachM);
    };
    PartDepthDraws draws(depth);
    for (auto& kv : sections) { // (#2581) the opaque mesh only: glass casts no sun shadow (GUESS on #2479)
        // (#3564 B) The section's tile draws its far mesh in the shadow pass (PlotSet::farDepth), so its own sections
        // cast nothing here: one tile, one depth draw.
        if (!farSkipTiles.empty() && farSkipTiles.count(PlotSectionTile(*this, kv.first)) != 0) continue;
        if (kv.second.mesh.vaoId && casts(kv.first)) {
            draws.draw(kv.second.mesh, PlotSectionModel(*this, body, ctx, kv.first));
            ++Plot_Stats().depthDraws;
        }
    }
    // (#3405) The micro meshes at the LOD the last draw used for them (missing: the near mesh).
    for (const auto& kv : microMeshes) {
        if (!kv.second.vaoId) continue;
        if (!farSkipTiles.empty() && farSkipTiles.count(PlotSectionTile(*this, kv.first)) != 0) continue; // (#3564 B) the section's tile casts through its far mesh
        auto it = microLod.find(kv.first);
        const int lod = it != microLod.end() ? it->second : 0;
        if (lod == 0 && casts(kv.first)) {
            draws.draw(kv.second, PlotSectionModel(*this, body, ctx, kv.first));
            ++Plot_Stats().depthDraws;
        }
    }
    for (const auto& kv : microFarMeshes) {
        if (!kv.second.vaoId) continue;
        if (!farSkipTiles.empty() && farSkipTiles.count(PlotSectionTile(*this, kv.first)) != 0) continue; // (#3564 B) as above: the tile casts through its far mesh
        auto it = microLod.find(kv.first);
        const int lod = it != microLod.end() ? it->second : 0;
        if (lod == 1 && casts(kv.first)) {
            draws.draw(kv.second, PlotSectionModel(*this, body, ctx, kv.first));
            ++Plot_Stats().depthDraws;
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Collision and picking
// ---------------------------------------------------------------------------------------------

// Closest point of a cell's solid (box [lo, lo+1] in cell units, cut by its planes) to q.
static Vector3 ClosestInCell(Vector3 q, Int3 c, const CellShape& s) {
    const Vector3 lo = { (float)c.x, (float)c.y, (float)c.z };
    auto clampBox = [&](Vector3 v) { return Vector3{ std::clamp(v.x, lo.x, lo.x + 1), std::clamp(v.y, lo.y, lo.y + 1), std::clamp(v.z, lo.z, lo.z + 1) }; };
    if (s.unioned && s.planes >= 2) { // (#3727) union of wedges: the nearer of the two wedges' closest points
        auto closestWedge = [&](int w) {
            Vector3 pw = clampBox(q);
            for (int it = 0; it < 3; ++it) {
                const Vector3 n = s.n[w];
                const float dd = s.d[w] + Vector3DotProduct(n, lo); // plane in plot cell units
                const float over = Vector3DotProduct(n, pw) - dd;
                if (over > 0.0f) pw = clampBox(Vector3Subtract(pw, Vector3Scale(n, over / Vector3DotProduct(n, n))));
            }
            return pw;
        };
        const Vector3 a = closestWedge(0), b = closestWedge(1);
        const Vector3 da = Vector3Subtract(q, a), db = Vector3Subtract(q, b);
        return Vector3LengthSqr(da) <= Vector3LengthSqr(db) ? a : b;
    }
    Vector3 p = clampBox(q);
    for (int it = 0; it < 3; ++it)
        for (int i = 0; i < s.planes; ++i) {
            const Vector3 n = s.n[i];
            const float dd = s.d[i] + Vector3DotProduct(n, lo); // plane in plot cell units
            const float over = Vector3DotProduct(n, p) - dd;
            if (over > 0.0f) p = clampBox(Vector3Subtract(p, Vector3Scale(n, over / Vector3DotProduct(n, n))));
        }
    return p;
}

bool Plot::touchesPart(Vector3 bodyCentre, float r, PartType type) const { // (#1105) the sphere overlaps a cell of such a part
    if (cells.empty()) return false;
    const Vector3 p = Vector3Scale(toPlot(bodyCentre), 1.0f / kCellSize); // cell units
    const float rc = r / kCellSize;
    if (!boxOverlaps(p, rc)) return false; // (#2733)
    for (int z = (int)floorf(p.z - rc); z <= (int)floorf(p.z + rc); ++z)
        for (int y = (int)floorf(p.y - rc); y <= (int)floorf(p.y + rc); ++y)
            for (int x = (int)floorf(p.x - rc); x <= (int)floorf(p.x + rc); ++x) {
                auto it = cells.find({ x, y, z });
                if (it == cells.end() || parts[it->second.part].type != type) continue;
                // the whole cell counts (standing in front of a ladder is touching it), not just its frame
                const Vector3 q = { std::clamp(p.x, (float)x, x + 1.0f), std::clamp(p.y, (float)y, y + 1.0f), std::clamp(p.z, (float)z, z + 1.0f) };
                if (Vector3Distance(p, q) < rc) return true;
            }
    return false;
}

bool Plot::collideSphere(Vector3& bodyCentre, float r, Vector3& normalOut, Contacts* contacts, float edgeWallCos) const {
    if (contacts) contacts->count = 0;
    if (cells.empty()) return false;
    Vector3 p = Vector3Scale(toPlot(bodyCentre), 1.0f / kCellSize); // cell units
    if (!boxOverlaps(p, r / kCellSize)) return false; // (#2733) its first pass would meet no cell
    if (!collideCells(p, r / kCellSize, normalOut, contacts, edgeWallCos)) return false;
    bodyCentre = toBody(Vector3Scale(p, kCellSize));
    return true;
}

bool Plot::collideSphereD(const DVec3& bodyCentre, float r, Vector3& pushOut, Vector3& normalOut, Contacts* contacts, float edgeWallCos, bool solidLadders) const {
    if (contacts) contacts->count = 0;
    if (cells.empty()) return false;
    const Vector3 p0 = Vector3Scale(toPlot(bodyCentre), 1.0f / kCellSize); // cell units: plot-relative, small, exact enough
    Vector3 p = p0;
    if (!boxOverlaps(p, r / kCellSize)) return false; // (#2733)
    if (!collideCells(p, r / kCellSize, normalOut, contacts, edgeWallCos, solidLadders)) return false;
    const Vector3 d = Vector3Scale(Vector3Subtract(p, p0), kCellSize);
    pushOut = Vector3Add(Vector3Add(Vector3Scale(east, d.x), Vector3Scale(up, d.y)), Vector3Scale(north, d.z));
    return true;
}

bool Plot::collideCells(Vector3& p, float rc, Vector3& normalOut, Contacts* contacts, float edgeWallCos, bool solidLadders) const {
    auto toBodyDir = [&](Vector3 n) { return Vector3Normalize(Vector3Add(Vector3Add(Vector3Scale(east, n.x), Vector3Scale(up, n.y)), Vector3Scale(north, n.z))); };
    bool hit = false;
    Vector3 nSum = { 0, 0, 0 };
    // Deepest overlap first, then measure again: pushing out of cells in grid order let a
    // neighbour's edge shove the sphere sideways off a flat floor.
    for (int pass = 0; pass < 4; ++pass) {
        float deepest = 0.0f;
        Vector3 bestN = { 0, 0, 0 };
        for (int z = (int)floorf(p.z - rc); z <= (int)floorf(p.z + rc); ++z)
            for (int y = (int)floorf(p.y - rc); y <= (int)floorf(p.y + rc); ++y)
                for (int x = (int)floorf(p.x - rc); x <= (int)floorf(p.x + rc); ++x) {
                    auto mi = micro.find({ x, y, z });
                    if (mi != micro.end()) for (const MicroBox& b : mi->second.getBoxes()) {
                        const Vector3 lo = { x + b.lo[0] / 16.0f, y + b.lo[1] / 16.0f, z + b.lo[2] / 16.0f }, hi = { x + b.hi[0] / 16.0f, y + b.hi[1] / 16.0f, z + b.hi[2] / 16.0f };
                        const Vector3 q = { std::clamp(p.x, lo.x, hi.x), std::clamp(p.y, lo.y, hi.y), std::clamp(p.z, lo.z, hi.z) };
                        Vector3 d = Vector3Subtract(p, q); float len = Vector3Length(d);
                        if (len >= rc) continue;
                        if (len < 1e-5f) { d = { 0, 1, 0 }; len = 0.0f; }
                        const float depth = rc - len;
                        if (depth > deepest) { deepest = depth; bestN = len > 0.0f ? Vector3Scale(d, 1.0f / len) : d; }
                    }
                    auto it = cells.find({ x, y, z });
                    if (it == cells.end() || (parts[it->second.part].type == PartType::Gate && !GateSolid(parts[it->second.part])) || HatchOpen(parts[it->second.part]) || (parts[it->second.part].type == PartType::Ladder && !solidLadders)) continue; // people pass a gate (not a locked one, #1641), and a ladder (#1105: they climb it; #1731: the player meets its frame)
                    const CellShape& s = it->second.shape;
                    if (parts[it->second.part].type == PartType::Ladder) {
                        // (#1731) A ladder's frame as a one-way face: straight out along its facing, and only while the centre
                        // is in front of the frame's back and over the cell's face (not past its sides or top). A box's
                        // edges turned W into a slide along the wall off a ladder strip, and its top edge was a ledge.
                        const Vector3 lo = { (float)x, (float)y, (float)z };
                        const Vector3 n = Vector3Normalize(s.n[0]);
                        const float front = (s.d[0] + Vector3DotProduct(s.n[0], lo)) / Vector3Length(s.n[0]);
                        const float out = Vector3DotProduct(n, p) - front; // the centre in front of the frame's face
                        const float back = front - 0.15f;                   // the frame's depth (PartCells: 15% of the cell)
                        const Vector3 c = { std::clamp(p.x, lo.x, lo.x + 1), std::clamp(p.y, lo.y, lo.y + 1), std::clamp(p.z, lo.z, lo.z + 1) };
                        const Vector3 side = Vector3Subtract(Vector3Subtract(p, c), Vector3Scale(n, Vector3DotProduct(n, Vector3Subtract(p, c))));
                        if (Vector3DotProduct(n, p) < back || Vector3LengthSqr(side) > 1e-8f || out >= rc) continue;
                        const float depth = rc - out;
                        if (depth > deepest) { deepest = depth; bestN = n; }
                        continue;
                    }
                    const Vector3 q = ClosestInCell(p, { x, y, z }, s);
                    Vector3 d = Vector3Subtract(p, q);
                    float len = Vector3Length(d);
                    if (len >= rc) continue;
                    if (len < 1e-5f) { d = { 0, 1, 0 }; len = 0.0f; } // centre inside: push up
                    const float depth = rc - len;
                    if (depth > deepest) { deepest = depth; bestN = len > 0.0f ? Vector3Scale(d, 1.0f / len) : d; }
                }
        if (deepest <= 0.0f) break;
        if (edgeWallCos > 0.0f && bestN.y > 0.0f && bestN.y < edgeWallCos) { // (plot y is up) out level, as from a wall face
            const float level = sqrtf(bestN.x * bestN.x + bestN.z * bestN.z);
            if (level > 1e-3f) { deepest = std::min(deepest / level, rc); bestN = { bestN.x / level, 0.0f, bestN.z / level }; }
        }
        p = Vector3Add(p, Vector3Scale(bestN, deepest));
        nSum = Vector3Add(nSum, bestN);
        if (contacts) contacts->n[contacts->count++] = toBodyDir(bestN); // (at most 4 passes)
        hit = true;
    }
    if (!hit) return false;
    normalOut = toBodyDir(Vector3Normalize(nSum));
    return true;
}

bool Plot::raycast(Vector3 o, Vector3 d, float maxDist, Int3& cell, Int3& faceNormal, float& dist) const {
    return raycast(DVec3(o), d, maxDist, cell, faceNormal, dist); // (bit-identical: toPlot widened the float anyway)
}
bool Plot::raycast(const DVec3& o, Vector3 d, float maxDist, Int3& cell, Int3& faceNormal, float& dist) const {
    if (cells.empty()) return false;
    // DDA through the cell grid in plot space.
    Vector3 p = Vector3Scale(toPlot(o), 1.0f / kCellSize);
    const Vector3 bd = { Vector3DotProduct(d, east), Vector3DotProduct(d, up), Vector3DotProduct(d, north) };
    Int3 c = { (int)floorf(p.x), (int)floorf(p.y), (int)floorf(p.z) };
    const int sx = bd.x > 0 ? 1 : -1, sy = bd.y > 0 ? 1 : -1, sz = bd.z > 0 ? 1 : -1;
    auto inv = [](float v) { return fabsf(v) > 1e-9f ? 1.0f / fabsf(v) : 1e30f; };
    const float tdx = inv(bd.x), tdy = inv(bd.y), tdz = inv(bd.z);
    float tx = (bd.x > 0 ? (c.x + 1 - p.x) : (p.x - c.x)) * tdx;
    float ty = (bd.y > 0 ? (c.y + 1 - p.y) : (p.y - c.y)) * tdy;
    float tz = (bd.z > 0 ? (c.z + 1 - p.z) : (p.z - c.z)) * tdz;
    const float maxT = maxDist / kCellSize;
    { // (#2733) Slab test against the cells' box (a cell of margin for the DDA's float steps): a ray that misses it walks
      // maxDist of cells for nothing, on every plot of the body.
        float t0 = 0.0f, t1 = maxT + 1.0f;
        const float o3[3] = { p.x, p.y, p.z }, d3[3] = { bd.x, bd.y, bd.z };
        const float lo3[3] = { boxMin.x - 1.0f, boxMin.y - 1.0f, boxMin.z - 1.0f }, hi3[3] = { boxMax.x + 2.0f, boxMax.y + 2.0f, boxMax.z + 2.0f };
        for (int a = 0; a < 3; ++a) {
            if (fabsf(d3[a]) < 1e-9f) { if (o3[a] < lo3[a] || o3[a] > hi3[a]) return false; continue; }
            float ta = (lo3[a] - o3[a]) / d3[a], tb = (hi3[a] - o3[a]) / d3[a];
            if (ta > tb) std::swap(ta, tb);
            t0 = std::max(t0, ta); t1 = std::min(t1, tb);
            if (t0 > t1) return false;
        }
    }
    Int3 face = { 0, 0, 0 };
    float t = 0.0f;
    while (t <= maxT) {
        if (cells.count(c)) { cell = c; faceNormal = face; dist = t * kCellSize; return true; }
        if (tx < ty && tx < tz) { c.x += sx; t = tx; tx += tdx; face = { -sx, 0, 0 }; }
        else if (ty < tz) { c.y += sy; t = ty; ty += tdy; face = { 0, -sy, 0 }; }
        else { c.z += sz; t = tz; tz += tdz; face = { 0, 0, -sz }; }
    }
    return false;
}

// ---------------------------------------------------------------------------------------------
// PlotSet
// ---------------------------------------------------------------------------------------------

Plot* PlotSet::plotFor(Vector3 b, float reach, bool create, Vector3 facing) {
    Plot* best = nullptr;
    float bestD = reach;
    for (auto& pl : plots) {
        if (pl->cells.empty()) continue;
        const Int3 c = pl->cellAt(pl->toPlot(b));
        // (#3564) Box lower bound: the Chebyshev cell distance from c to the occupied box is <= the distance to the
        // nearest occupied cell, so lb * kCellSize >= bestD means the plot cannot win (monotone with `d *= kCellSize`).
        const Int3 bmin = pl->cellMin(), bmax = pl->cellMax();
        const int lb = std::max({ bmin.x - c.x, 0, c.x - bmax.x, bmin.y - c.y, 0, c.y - bmax.y, bmin.z - c.z, 0, c.z - bmax.z });
        if ((float)lb * kCellSize >= bestD) continue;
        // Distance (cells) to the nearest occupied cell, checked coarsely over a small box.
        const int R = (int)ceilf(reach / kCellSize);
        float d = 1e30f;
        if (pl->cells.size() < 4096) {
            for (const auto& kv : pl->cells)
                d = std::min(d, (float)std::max({ abs(kv.first.x - c.x), abs(kv.first.y - c.y), abs(kv.first.z - c.z) }));
        } else {
            for (int z = -R; z <= R && d > 0; ++z) for (int y = -R; y <= R; ++y) for (int x = -R; x <= R; ++x)
                if (pl->cells.count({ c.x + x, c.y + y, c.z + z })) d = std::min(d, (float)std::max({ abs(x), abs(y), abs(z) }));
        }
        d *= kCellSize;
        if (d < bestD) { bestD = d; best = pl.get(); }
    }
    if (best || !create) return best;
    return createAt(nextId, b, facing);
}

namespace {
uint32_t gLastFounded = 0; // (#5422) the highest founding number made or loaded: the next one is above every plot's
}

void PlotSet::MarkFounded(Plot& plot) {
    if (plot.founded == 0) plot.founded = ++gLastFounded;
}

Plot* PlotSet::found(Vector3 b, Vector3 facing) {
    Plot* pl = createAt(nextId, b, facing);
    MarkFounded(*pl);
    return pl;
}

std::vector<const Plot*> PlotSet::playerPlots() const {
    std::vector<const Plot*> out;
    for (const auto& p : plots)
        if (p->founded != 0 && (p->partCount() > 0 || !p->belts.empty() || !p->micro.empty())) out.push_back(p.get());
    // Equal numbers (a lifted contraption load carries its plot's) go by id.
    std::sort(out.begin(), out.end(), [](const Plot* a, const Plot* b) { return a->founded != b->founded ? a->founded < b->founded : a->id < b->id; });
    return out;
}

Plot* PlotSet::createAt(uint32_t id, Vector3 b, Vector3 facing) {
    if (byId(id)) return nullptr;
    auto pl = std::make_unique<Plot>();
    pl->id = id;
    nextId = std::max(nextId, id + 1);
    pl->origin = DVec3(b);
    pl->up = Vector3Normalize(b);
    Vector3 fwd = Vector3Subtract(facing, Vector3Scale(pl->up, Vector3DotProduct(facing, pl->up)));
    if (Vector3Length(fwd) >= 0.1f) {
        fwd = Vector3Normalize(fwd);
        pl->east = Vector3Normalize(Vector3CrossProduct(fwd, pl->up));
        pl->north = Vector3CrossProduct(pl->up, pl->east);
    } else {
        pl->east = Vector3CrossProduct({ 0, 1, 0 }, pl->up);
        if (Vector3Length(pl->east) < 0.1f) pl->east = { 1, 0, 0 };
        pl->east = Vector3Normalize(pl->east);
        pl->north = Vector3CrossProduct(pl->up, pl->east);
    }
    plots.push_back(std::move(pl));
    return plots.back().get();
}

int Plot::addRun(ConduitRun run) {
    if (run.kind != ConduitKind::Belt && run.kind != ConduitKind::Tube) return 0;
    if (run.kind == ConduitKind::Belt) run.size = kBeltWidth;
    if (!Conduit_ValidRun(run, nullptr)) return 0;
    int id = 1;
    for (const ConduitRun& b : belts) id = std::max(id, b.id + 1);
    run.id = id;
    belts.push_back(std::move(run));
    ++version;
    ringFloor = version; // (#3652) a belt touches no section: older cursors read lost
    return id;
}

int Plot::addBelt(ConduitRun run) {
    run.kind = ConduitKind::Belt;
    return addRun(std::move(run));
}

bool Plot::removeBelt(int id) {
    const auto it = std::find_if(belts.begin(), belts.end(), [id](const ConduitRun& b) { return b.id == id; });
    if (it == belts.end()) return false;
    belts.erase(it);
    ++version;
    ringFloor = version; // (#3652) a belt touches no section: older cursors read lost
    return true;
}

bool Plot::setRunFilter(int id, const std::vector<std::string>& filter) {
    const auto it = std::find_if(belts.begin(), belts.end(), [id](const ConduitRun& b) { return b.id == id; });
    if (it == belts.end() || it->kind != ConduitKind::Tube) return false;
    if (it->filter == filter) return true;
    it->filter = filter;
    ++version; // the factory takes the new layout
    ringFloor = version; // (#3652) as addRun
    return true;
}

Plot* PlotSet::byId(uint32_t id) {
    ++Plot_Stats().byIdCalls; // (#3564 B) the linear scan the parts-scale scenario counts: farUpdate builds its own id -> Plot map instead
    for (auto& p : plots) if (p->id == id) return p.get();
    return nullptr;
}

int PlotSet::partCount() const {
    int n = 0;
    for (const auto& p : plots) n += p->partCount();
    return n;
}

bool PlotSet::hasContent() const {
    for (const auto& p : plots) if (p->partCount() > 0 || !p->belts.empty() || !p->micro.empty()) return true;
    return false;
}

// (#1771) The cardinal frame PlotSet::load recomputes from a plot's origin when no "frame" line is stored.
static void CardinalFrame(Vector3 up, Vector3& east, Vector3& north) {
    east = Vector3CrossProduct({ 0, 1, 0 }, up);
    if (Vector3Length(east) < 0.1f) east = { 1, 0, 0 };
    east = Vector3Normalize(east);
    north = Vector3CrossProduct(up, east);
}

// (#1771) True when the plot's frame is exactly the cardinal frame its (float) origin recomputes to; the origin is
// written with %.17g, so an exact comparison round-trips and any rotation, however small, stores a frame line.
static bool FrameIsCardinal(const Plot& p) {
    const Vector3 up = Vector3Normalize({ (float)p.origin.x, (float)p.origin.y, (float)p.origin.z });
    Vector3 east, north;
    CardinalFrame(up, east, north);
    return p.east.x == east.x && p.east.y == east.y && p.east.z == east.z
        && p.north.x == north.x && p.north.y == north.y && p.north.z == north.z;
}

void PlotSet::save(FILE* f, uint64_t bodyNetId, bool founded, bool blank) const {
    // (#5927) blank: every plot (the join snapshot). (#3839) Else an emptied plot a moving load returns to is kept too.
    const auto written = [&](const Plot& p) {
        return blank || p.partCount() > 0 || !p.belts.empty() || !p.micro.empty() || Contraption_HoldsPlot(bodyNetId, p.id);
    };
    int live = 0;
    bool anyMicro = false; // (#3405) microblocks: the tag is plots9 only when some plot holds bits (older builds still read the rest)
    for (const auto& p : plots) anyMicro = anyMicro || !p->micro.empty();
    bool anyTint = false; // (#3726)
    for (const auto& p : plots) for (const Part& part : p->parts) if (part.type != PartType::Count && part.tint != 0) anyTint = true;
    bool anyFrame = false; // (#1771) a written plot whose frame is not the cardinal one its origin gives: plots12 stores per-plot "frame" lines
    for (const auto& p : plots)
        if (written(*p) && !FrameIsCardinal(*p)) anyFrame = true;
    bool anyFree = false; // (#3289) furniture with a free transform: plots13 stores per-plot "free" sections
    for (const auto& p : plots) if (!p->freeX.empty()) anyFree = true;
    for (const auto& p : plots) if (written(*p)) ++live;
    const int nc = Contraption_CountFor(*this, bodyNetId); // (#3839 C1e) bodies registered on these plots
    if (nc > 0 || anyTint || anyFrame || anyFree) anyMicro = true; // plots10 = plots9 + contraptions; load reads the per-plot micro lines under it
    // plots4: every part slot, removed ones as "-1" placeholders, so part indices (what the factory
    // saves machine contents by) survive a reload; parts carry their material and plots their rocket
    // fuel. (plots3: live parts only; plots2: no fuel; plots: no materials.)
    // plots5: plots4 plus a "wear" line per plot (rocket part damage by part index).
    // plots6 (#1429 PR 3): plots5 plus a "formed <n> <part index>..." line after the wear line (the multiblock controllers whose structure is formed).
    // plots7 (#1735 PR 3): plots6 plus a "belts <n>" line after the formed line and n belt runs, one per line, in the conduit
    // save format ("run <id> belt <material> <size> <points> x y z ...").
    // plots9 (#3405): plots7 plus a "micro <n>" line after the belts and n lines "x y z <layers>" (MicroCell_Encode's text), the
    // microblock cells sorted by z, y, x. (plots8 is the free objects' of #3312.)
    // plots12 (#1771): a "frame ex ey ez nx ny nz" line after the plot header of every written plot whose frame is not cardinal; part lines carry the tint column whenever anyTint, anyFrame or anyFree.
    // plots13 (#3289): plots11 plus a per-plot "free <n>" section after the belts lines, n lines "<part index> <ox> <oz> <yaw10>", indices sorted.
    // plots14: both of the above (frame lines and free sections) in one save.
    fprintf(f, "%s %d\n", anyFrame && anyFree ? "plots14" : anyFree ? "plots13" : anyFrame ? "plots12" : anyTint ? "plots11" : nc > 0 ? "plots10" : anyMicro ? "plots9" : "plots7", live);
    for (const auto& p : plots) {
        if (!written(*p)) continue;
        fprintf(f, "plot %u %.17g %.17g %.17g %d %.1f", p->id, p->origin.x, p->origin.y, p->origin.z, (int)p->parts.size(), p->fuel);
        if (founded && p->founded != 0) fprintf(f, " %u", p->founded); // (#5422) v17
        fprintf(f, "\n");
        if (anyFrame && !FrameIsCardinal(*p)) fprintf(f, "frame %.9g %.9g %.9g %.9g %.9g %.9g\n", p->east.x, p->east.y, p->east.z, p->north.x, p->north.y, p->north.z); // (#1771) %.9g round-trips a float exactly
        for (const Part& part : p->parts) {
            if (part.type == PartType::Count) fprintf(f, "-1\n");
            else if (anyTint || anyFrame || anyFree) fprintf(f, "%d %d %d %d %d %d %d\n", (int)part.type, part.origin.x, part.origin.y, part.origin.z, part.orient, part.material, part.tint); // (#3726) the tint is the 7th number
            else fprintf(f, "%d %d %d %d %d %d\n", (int)part.type, part.origin.x, part.origin.y, part.origin.z, part.orient, part.material);
        }
        int worn = 0;
        for (const auto& kv : p->damage) worn += kv.second > 0.0f ? 1 : 0;
        fprintf(f, "wear %d %.2f", worn, p->air); // and the air its life support holds
        for (const auto& kv : p->damage) if (kv.second > 0.0f) fprintf(f, " %d %.3f", kv.first, kv.second);
        fprintf(f, "\n");
        fprintf(f, "formed %d", (int)p->formed.size());
        for (int i : p->formed) fprintf(f, " %d", i);
        fprintf(f, "\n");
        fprintf(f, "belts %d\n", (int)p->belts.size());
        fputs(Conduit_SaveRuns(p->belts).c_str(), f);
        if (anyFree) { // (#3289) the furniture's free transforms, part indices ascending
            fprintf(f, "free %d\n", (int)p->freeX.size());
            std::vector<int> keys;
            for (const auto& kv : p->freeX) keys.push_back(kv.first);
            std::sort(keys.begin(), keys.end());
            for (int k : keys) fprintf(f, "%d %d %d %d\n", k, p->freeX.at(k).ox, p->freeX.at(k).oz, p->freeX.at(k).yaw10);
        }
        if (anyMicro) {
            std::vector<Int3> keys;
            for (const auto& kv : p->micro) keys.push_back(kv.first);
            std::sort(keys.begin(), keys.end(), [](const Int3& a, const Int3& b) { return a.z != b.z ? a.z < b.z : a.y != b.y ? a.y < b.y : a.x < b.x; });
            fprintf(f, "micro %d\n", (int)keys.size());
            for (const Int3& k : keys) fprintf(f, "%d %d %d %s\n", k.x, k.y, k.z, MicroCell_Encode(p->micro.at(k)).c_str());
        }
    }
    if (nc > 0 || anyTint || anyFrame || anyFree) { // plots10 (#3839 C1e)
        fprintf(f, "contraptions %d\n", nc);
        Contraption_SaveFor(*this, f, bodyNetId);
    }
}

// (#3552) A cell coordinate read from a save: far past any real plot, far enough from the int limits that footprint,
// section and sky-cache offsets cannot overflow.
static bool SaneLoadedCell(int x, int y, int z) {
    constexpr int kMax = 1 << 24; // cells (0.5 m each)
    return x >= -kMax && x <= kMax && y >= -kMax && y <= kMax && z >= -kMax && z <= kMax;
}

bool PlotSet::load(FILE* f) {
    plots.clear();
    int droppedRuns = 0; // (#3587) conduit runs refused on load: one warning for the whole load, at the end
    int n = 0;
    char tag[16] = {};
    if (fscanf(f, " %15s %d", tag, &n) != 2 || (strcmp(tag, "plots") != 0 && strcmp(tag, "plots2") != 0 && strcmp(tag, "plots3") != 0 && strcmp(tag, "plots4") != 0 && strcmp(tag, "plots5") != 0 && strcmp(tag, "plots6") != 0 && strcmp(tag, "plots7") != 0 && strcmp(tag, "plots9") != 0 && strcmp(tag, "plots10") != 0 && strcmp(tag, "plots11") != 0 && strcmp(tag, "plots12") != 0 && strcmp(tag, "plots13") != 0 && strcmp(tag, "plots14") != 0)) return false;
    const bool isFrameTag = strcmp(tag, "plots12") == 0 || strcmp(tag, "plots14") == 0, isFreeTag = strcmp(tag, "plots13") == 0 || strcmp(tag, "plots14") == 0;
    const bool hasContraptions = strcmp(tag, "plots10") == 0 || strcmp(tag, "plots11") == 0 || isFrameTag || isFreeTag; // (#3839 C1e) (#3726) plots11 reads plots10's same sections in the same order
    const bool hasTint = strcmp(tag, "plots11") == 0 || isFrameTag || isFreeTag; // (#3726) (#1771) (#3289) plots12-14 force the tint column for every part, as plots11 does
    const bool hasFrame = isFrameTag; // (#1771)
    const bool hasFree = isFreeTag; // (#3289)
    const bool hasMicro = strcmp(tag, "plots9") == 0 || hasContraptions; // (#3405) plots10 = plots9 + contraptions
    const bool hasBelts = strcmp(tag, "plots7") == 0 || hasMicro;   // (#1735 PR 3)
    const bool hasFormed = strcmp(tag, "plots6") == 0 || hasBelts; // (#1429 PR 3)
    const bool wear = strcmp(tag, "plots5") == 0 || hasFormed;
    const bool materials = strcmp(tag, "plots") != 0, hasFuel = strcmp(tag, "plots3") == 0 || strcmp(tag, "plots4") == 0 || wear;
    const bool slots = strcmp(tag, "plots4") == 0 || wear; // removed parts kept as placeholders
    const Part dead{ PartType::Count, { 0, 0, 0 }, 0, 0 };
    for (int i = 0; i < n; ++i) {
        unsigned int id = 0;
        double ox, oy, oz;
        int count = 0;
        if (fscanf(f, " plot %u %lf %lf %lf %d", &id, &ox, &oy, &oz, &count) != 5) return false;
        float fuel = 0.0f;
        if (hasFuel && fscanf(f, " %f", &fuel) != 1) return false;
        auto p = std::make_unique<Plot>();
        p->id = id;
        p->origin = DVec3(ox, oy, oz);
        p->fuel = fuel;
        char rest[32] = {}; // (#5422) the rest of the header line: a player's plot has its founding number (v16: from its migration)
        if (fgets(rest, sizeof rest, f)) { // out of range is no number: it would wrap the counter
            const long long v = strtoll(rest, nullptr, 10);
            p->founded = v > 0 && v < 0x80000000LL ? (uint32_t)v : 0;
        }
        gLastFounded = std::max(gLastFounded, p->founded);
        const Vector3 ob = { (float)ox, (float)oy, (float)oz };
        p->up = Vector3Normalize(ob);
        p->east = Vector3CrossProduct({ 0, 1, 0 }, p->up);
        if (Vector3Length(p->east) < 0.1f) p->east = { 1, 0, 0 };
        p->east = Vector3Normalize(p->east);
        p->north = Vector3CrossProduct(p->up, p->east);
        if (hasFrame) { // (#1771) plots12: a plot whose frame was not cardinal stored it; a cardinal plot's line is absent, so peek
            const long pos = ftell(f);
            char tok[16] = {};
            if (fscanf(f, " %15s", tok) == 1 && strcmp(tok, "frame") == 0) {
                float ex, ey, ez, nx, ny, nz;
                if (fscanf(f, " %f %f %f %f %f %f", &ex, &ey, &ez, &nx, &ny, &nz) != 6) return false;
                const Vector3 e = { ex, ey, ez }, nn = { nx, ny, nz }; // a corrupt frame (NaN, not unit length) keeps the cardinal one
                const float le = Vector3Length(e), ln = Vector3Length(nn);
                if (std::isfinite(le) && std::isfinite(ln) && le > 0.5f && le < 1.5f && ln > 0.5f && ln < 1.5f) { p->east = e; p->north = nn; }
            } else {
                fseek(f, pos, SEEK_SET);
            }
        }
        std::vector<Part> extraCubes;
        for (int k = 0; k < count; ++k) {
            int t, x, y, z, o, m = 0;
            if (fscanf(f, " %d", &t) != 1) return false;
            if (slots && t < 0) { p->parts.push_back(dead); continue; } // a removed part's slot
            if (fscanf(f, " %d %d %d %d", &x, &y, &z, &o) != 4) return false;
            if (materials && fscanf(f, " %d", &m) != 1) return false;
            int tint = 0; // (#3726) plots11 carries one more number per part: its tint
            if (hasTint && fscanf(f, " %d", &tint) != 1) return false;
            // Old saves: beams were iron.
            // (#1881) the saved number through the file's palette; a type this build doesn't have keeps its slot, empty
            const PartType type = PartPalette_Map(t);
            if (type == PartType::Count || !SaneLoadedCell(x, y, z)) { p->parts.push_back(dead); continue; }
            if (!materials && IsBeam(type)) m = BuildMaterialForItem("iron_plate");
            // A part that no longer fits still keeps its slot, so the indices after it don't shift.
            Part part{ type, { x, y, z }, (uint8_t)o, (uint8_t)std::clamp(m, 0, BuildMaterialCount() - 1), (uint8_t)std::clamp(tint, 0, 255) };
            if (IsBeam(part.type)) { // beams are single cubes now (#200): the first takes the slot, the rest go on the end
                std::vector<Part> cubes;
                Plot::SplitBeam(part, cubes);
                part = cubes[0];
                extraCubes.insert(extraCubes.end(), cubes.begin() + 1, cubes.end());
            }
            if (p->place(part) < 0) p->parts.push_back(dead);
        }
        for (const Part& c : extraCubes) p->place(c);
        if (wear) {
            int worn = 0;
            if (fscanf(f, " wear %d %f", &worn, &p->air) != 2) return false;
            for (int k = 0; k < worn; ++k) { int part = 0; float d = 0.0f; if (fscanf(f, " %d %f", &part, &d) != 2) return false; p->damage[part] = d; }
        }
        if (hasFormed) {
            int nf = 0;
            if (fscanf(f, " formed %d", &nf) != 1 || nf < 0) return false;
            for (int k = 0; k < nf; ++k) { int idx = 0; if (fscanf(f, " %d", &idx) != 1) return false; p->formed.push_back(idx); }
        }
        if (hasBelts) { // (#1735 PR 3) a run per line; a run that is no valid belt or tube any more is dropped
            int nb = 0;
            char line[4096];
            if (fscanf(f, " belts %d", &nb) != 1 || nb < 0 || !fgets(line, sizeof line, f)) return false; // (the rest of that line)
            for (int k = 0; k < nb; ++k) { // one line at a time: a bad or over-cap run drops alone, the rest still load
                if (!fgets(line, sizeof line, f)) return false;
                std::vector<ConduitRun> runs;
                if (!Conduit_LoadRuns(line, runs, nullptr) || runs.size() != 1) { // (#3587) a damaged run drops alone, counted for the one end-of-load warning
                    ++droppedRuns;
                    continue;
                }
                ConduitRun& r = runs[0];
                if ((r.kind == ConduitKind::Belt || r.kind == ConduitKind::Tube) && Conduit_ValidRun(r, nullptr) && std::none_of(p->belts.begin(), p->belts.end(), [&](const ConduitRun& b) { return b.id == r.id; }))
                    p->belts.push_back(std::move(r));
            }
        }
        if (hasFree) { // (#3289) a free transform per line; one naming no live part is skipped, offsets clamped (a corrupt value must clamp, not wrap)
            int nf = 0;
            if (fscanf(f, " free %d", &nf) != 1 || nf < 0) return false;
            for (int k = 0; k < nf; ++k) {
                int idx = 0, ox = 0, oz = 0, yaw = 0;
                if (fscanf(f, " %d %d %d %d", &idx, &ox, &oz, &yaw) != 4) return false;
                if (idx < 0 || idx >= (int)p->parts.size() || p->parts[idx].type == PartType::Count) continue;
                p->freeX[idx] = FreeXform{ (uint8_t)std::clamp(ox, 0, 15), (uint8_t)std::clamp(oz, 0, 15), (uint16_t)std::clamp(yaw, 0, 3599) };
            }
        }
        if (hasMicro) { // (#3405) a cell a line; the parts are placed already, so no bit meets a part's shape here
            int nm = 0;
            static char mline[16384];
            if (fscanf(f, " micro %d", &nm) != 1 || nm < 0 || !fgets(mline, sizeof mline, f)) return false;
            for (int k = 0; k < nm; ++k) {
                int cx = 0, cy = 0, cz = 0, off = 0;
                if (!fgets(mline, sizeof mline, f) || sscanf(mline, " %d %d %d %n", &cx, &cy, &cz, &off) < 3) return false;
                std::string text(mline + off);
                while (!text.empty() && (text.back() == '\n' || text.back() == '\r' || text.back() == ' ')) text.pop_back();
                MicroCell cell;
                if (!MicroCell_Decode(text, cell) || cell.empty()) return false;
                if (!SaneLoadedCell(cx, cy, cz)) continue; // (#3552)
                const Int3 key{ cx, cy, cz };
                if (p->microMin.x > p->microMax.x) p->microMin = p->microMax = key;
                else {
                    p->microMin = { std::min(p->microMin.x, cx), std::min(p->microMin.y, cy), std::min(p->microMin.z, cz) };
                    p->microMax = { std::max(p->microMax.x, cx), std::max(p->microMax.y, cy), std::max(p->microMax.z, cz) };
                }
                p->micro[key] = std::move(cell);
            }
        }
        Multiblock_Recheck(*p); // a definition that changed between versions loads unformed (also sorts and dedupes)
        nextId = std::max(nextId, id + 1);
        plots.push_back(std::move(p));
    }
    if (hasContraptions) { // (#3839 C1e) plots10: the section's bodies, one line each
        int nc = 0;
        static char cline[16384];
        if (fscanf(f, " contraptions %d", &nc) != 1 || nc < 0 || !fgets(cline, sizeof cline, f)) return false; // (the rest of that line)
        for (int k = 0; k < nc; ++k)
            if (!fgets(cline, sizeof cline, f) || !Contraption_LoadLine(cline)) return false;
    }
    if (droppedRuns > 0) { // (#3587) one warning per load, and the on-screen load notice the game already toasts
        TraceLog(LOG_WARNING, "plots load: dropped %d damaged conduit run(s)", droppedRuns);
        if (gSaveNoticeHook) gSaveNoticeHook("Dropped " + std::to_string(droppedRuns) + " damaged conduit run(s) while loading");
    }
    return true;
}

// (#3564 B) Main thread, each frame: refresh the per-plot far snapshots, run the tile hysteresis bands, upload the
// finished tile bakes, then start up to 4 more. The job holds only FarTileCache copies (the snapshot) and the bake,
// never a Plot, and makes no GL call.
void PlotSet::farUpdate(const Planetoid& body, const RenderContext& ctx) {
    if (!far) far = std::make_shared<FarTileCache>();
    if (!farJobs) farJobs = std::make_shared<FarJobState>();
    // (#3564 B) Eye in render space, exactly as Plot::draw.
    const Matrix inv = MatrixInvert(rlGetMatrixModelview());
    const Vector3 eye = { inv.m12, inv.m13, inv.m14 };
    std::unordered_map<uint32_t, std::unordered_set<Int3>> tilesOf;
    std::unordered_set<Int3>& dirty = farJobs->pending; // (#5492) kept until a job starts for it: past the 4 a frame, or with one in flight
    std::vector<std::pair<Int3, Vector3>> centres;
    int budget = 256;
    for (const auto& plotPtr : plots) {
        Plot& p = *plotPtr; // (#3564 B) mutable: a plot skipped from the near draw has its farSkipTiles cleared below
        if (!gOcclusionSkipPlots.empty() && gOcclusionSkipPlots.count(static_cast<uint32_t>(p.id))) { p.farSkipTiles.clear(); continue; } // #134 experiment: a skipped plot draws no near sections, so no tile of it is skipped this frame
        std::unordered_set<Int3> tiles;
        const FarPlotState* st = far->plotState(p.id); // (#3564 B) one lookup: the memo below and the compare further on
        if (st && st->version == p.farVersion && st->serial == p.serial.v) {
            tiles = st->tiles; // an unchanged plot keeps its tiles: the memo makes its far cost O(1), not a walk of its sections
        } else {
            p.farTiles(tiles);
        }
        tilesOf[p.id] = tiles;
        if (!st || st->version != p.farVersion || st->serial != p.serial.v || st->tiles != tiles) {
            if (budget-- <= 0) continue; // the state stays old, rechecked next frame
            PlotFarSync(*far, p, tiles, dirty);
        }
        for (const Int3& tk : tiles)
            centres.push_back({ tk, Vector3Transform(Vector3{ 64, 64, 64 }, body.localModel(far->tileAnchor(tk), ctx.renderOrigin)) });
    }
    far->updateFrame(eye, centres); // the hysteresis bands
    // (#3564 B) The skip sets: a tile whose sections are already drawn by its far mesh needs no near draw.
    std::unordered_map<uint32_t, Plot*> plotById; // (#3564 B) one pass over the plots instead of byId's linear scan per plot: O(plots^2) per frame at 2000 plots
    plotById.reserve(plots.size());
    for (auto& pp : plots) plotById[pp->id] = pp.get();
    for (const auto& kv : tilesOf) {
        Plot* p = plotById[kv.first];
        p->farSkipTiles.clear();
        for (const Int3& tk : kv.second) {
            const FarTile& t = far->tiles[tk];
            if (t.farActive && t.ready) p->farSkipTiles.insert(tk);
        }
    }
    // (#3564 B) Upload the done tiles on the main thread, mirroring updateMicro's upload and buildSection's upload.
    std::vector<std::pair<Int3, FarMeshData>> done;
    {
        std::lock_guard<std::mutex> l(farJobs->m);
        done.swap(farJobs->done);
    }
    for (const auto& d : done) {
        const Int3& tk = d.first;
        FarMeshData data = d.second;
        farJobs->inflight.erase(tk);
        FarTile& t = far->tiles[tk];
        if (data.pos.empty()) { // nothing left to draw: drop the tile, no job
            if (t.mesh.vaoId) UnloadMesh(t.mesh);
            t.mesh = {};
            t.ready = false;
            std::unordered_set<Int3> used; // (#5601) tiles of the plots still in the set
            for (const auto& kv : tilesOf) for (const Int3& tk2 : kv.second) used.insert(tk2);
            far->retireIfUnused(tk, used); // no remaining plot uses it: erase, or farUpdate re-bakes the empty tile forever
            continue;
        }
        if (t.mesh.vaoId) UnloadMesh(t.mesh); // a re-bake replaces it
        Mesh m{};
        m.vertexCount = (int)(data.pos.size() / 3);
        m.triangleCount = m.vertexCount / 3;
        m.vertices = (float*)MemAlloc((unsigned int)(data.pos.size() * sizeof(float)));
        m.normals = (float*)MemAlloc((unsigned int)(data.nrm.size() * sizeof(float)));
        m.colors = (unsigned char*)MemAlloc((unsigned int)data.col.size());
        m.texcoords = (float*)MemAlloc((unsigned int)(data.sky.size() * sizeof(float)));
        memcpy(m.vertices, data.pos.data(), data.pos.size() * sizeof(float));
        memcpy(m.normals, data.nrm.data(), data.nrm.size() * sizeof(float));
        memcpy(m.colors, data.col.data(), data.col.size());
        memcpy(m.texcoords, data.sky.data(), data.sky.size() * sizeof(float));
        GpuMemTag gm("parts"); // VRAM accounting (#302)
        UploadMesh(&m, false);
        t.mesh = m;
        t.data = std::move(data);
        t.ready = true;
        Plot_Stats().farTileTris += (int)t.data.pos.size() / 9;
    }
    // (#3564 B) Jobs: up to 4 tiles a frame, first the dirty ones, then a tile's first bake when it turns far.
    std::vector<Int3> want(dirty.begin(), dirty.end()); // dirty first
    for (const auto& kv : far->tiles)
        if (kv.second.farActive && !kv.second.ready && !dirty.count(kv.first)) want.push_back(kv.first);
    int started = 0;
    for (const Int3& tk : want) {
        if (started >= 4) break;
        if (farJobs->inflight.count(tk)) continue;
        farJobs->inflight.insert(tk);
        dirty.erase(tk);
        ++started;
        auto st = farJobs;
        auto cache = far; // shared_ptr copies: the job outlives the frame, like microJobs
        WorldJobs().submit(2.0f, [st, cache, tk] {
            FarMeshData data;
            cache->bakeTile(tk, data);
            std::lock_guard<std::mutex> l(st->m);
            st->done.push_back({ tk, std::move(data) });
        }, false, JobTag::ChunkMesh);
    }
}

// (#3564 B) Main thread, after the per-plot draw loop of Planetoid::draw: every far tile whose remembered LOD says it is
// the far one of its plot draws its merged mesh once, in place of the sections Plot::draw skipped this frame.
void PlotSetFarDraw(const PlotSet& set, const Planetoid& body, const RenderContext& ctx) {
    const FarTileCache* far = set.far.get(); // nullptr until farUpdate has made the cache for this set
    if (!far) return;
    // The material exactly as the top of Plot::draw: the parts shader with the tile atlas on its diffuse map.
    static Material material = LoadMaterialDefault();
    material.shader = *ctx.partShader;
    const Texture2D tiles = PartTiles();
    if (tiles.id) material.maps[MATERIAL_MAP_DIFFUSE].texture = tiles;
    const Frustum* fr = (ctx.frustum && frustumCullingEnabled) ? ctx.frustum : nullptr;
    for (const auto& kv : far->tiles) {
        const Int3& tk = kv.first;
        const FarTile& t = kv.second;
        if (!t.ready || !t.farActive) continue; // the remembered LOD (farDepth runs before the main pass: one frame stale, the microLod precedent)
        // The tile's centre in render space: the baked vertices are relative to the tile anchor, so the anchor's model
        // carries both.
        const Vector3 centre = Vector3Transform(Vector3{ 64, 64, 64 }, body.localModel(far->tileAnchor(tk), ctx.renderOrigin));
        if (!PlotSphereInFrustum(fr, centre, kFarTileHalfDiagM)) continue;
        // Tile vertices are in body-local axes already: no east/up/north rotation, unlike PlotSectionModel.
        const Matrix model = body.localModel(far->tileAnchor(tk), ctx.renderOrigin);
        // farSolid on for the draw and off after it, exactly as the section's far branch in Plot::draw.
        rlEnableShader(material.shader.id);
        const int on = 1, off = 0;
        const int farLoc = GetShaderLocation(material.shader, "farSolid");
        SetShaderValue(material.shader, farLoc, &on, SHADER_UNIFORM_INT);
        DrawMesh(t.mesh, material, model);
        SetShaderValue(material.shader, farLoc, &off, SHADER_UNIFORM_INT);
        ++Plot_Stats().farTileDraws;
        if (ctx.drawCalls) ++*ctx.drawCalls;
    }
}

// (#3564 B) Main thread, after the per-plot drawDepth loop of Planetoid::drawDepthOnly: the same tiles cast the same
// shadows the sections they replaced would have.
void PlotSetFarDepth(const PlotSet& set, const Planetoid& body, const RenderContext& ctx) {
    const FarTileCache* far = set.far.get();
    if (!far || !ctx.depthMaterial) return;
    const Frustum* fr = (ctx.frustum && frustumCullingEnabled) ? ctx.frustum : nullptr;
    PartDepthDraws draws(*ctx.depthMaterial);
    for (const auto& kv : far->tiles) {
        const Int3& tk = kv.first;
        const FarTile& t = kv.second;
        if (!t.ready || !t.farActive) continue;
        const Vector3 centre = Vector3Transform(Vector3{ 64, 64, 64 }, body.localModel(far->tileAnchor(tk), ctx.renderOrigin));
        if (!PlotSphereInFrustum(fr, centre, kFarTileHalfDiagM)) continue;
        const Matrix model = body.localModel(far->tileAnchor(tk), ctx.renderOrigin);
        draws.draw(t.mesh, model);
        ++Plot_Stats().depthDraws;
    }
}

Plot* PlotSet::adopt(std::unique_ptr<Plot> plot) {
    plot->id = nextId++;
    plot->version++;
    plot->ringFloor = plot->version; // (#3652)
    plots.push_back(std::move(plot));
    return plots.back().get();
}

std::unique_ptr<Plot> PlotSet::release(Plot* plot) {
    for (auto it = plots.begin(); it != plots.end(); ++it)
        if (it->get() == plot) {
            if (far) { // (#5601) adopt gives the plot a new id in the next set: queue its tiles for re-bake first, so the empty bake unloads the drawn mesh, then drop its state
                if (farJobs)
                    if (const FarPlotState* st = far->plotState(plot->id))
                        for (const Int3& tk : st->tiles) farJobs->pending.insert(tk);
                far->dropPlot(plot->id);
            }
            std::unique_ptr<Plot> p = std::move(*it); plots.erase(it); return p;
        }
    return nullptr;
}

const std::unordered_set<Int3>* PlotSet::farPending() const {
    return farJobs ? &farJobs->pending : nullptr; // (#5601) tests only
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1098): stone buildings need bricks; loose ground and raw stone are terrain only ----
#include "unit_helpers.h"
#include "inventory.h"

// (#5422) The founding number: found() gives it, createAt (generators, clients) doesn't; it survives a save and a move to
// another set (launch / land / dock); the join blob's form leaves it out; playerPlots is in founding order, empty plots left out.
TEST(PlotFounded, FoundingOrderSurvivesSavesAndMoves) {
    PlotSet set;
    Plot* first = set.found(Vector3{ 100.0f, 0.0f, 0.0f });
    Plot* second = set.found(Vector3{ 0.0f, 0.0f, 100.0f });
    Plot* ruin = set.createAt(9, Vector3{ 0.0f, 100.0f, 0.0f }); // as a generator does (plotFor with create)
    set.found(Vector3{ 0.0f, -100.0f, 0.0f });                   // founded, nothing placed: save() drops it
    for (Plot* p : { first, second, ruin }) ASSERT_GE(p->place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    const uint32_t n1 = first->founded, n2 = second->founded;
    ASSERT_GT(n1, 0u);
    ASSERT_GT(n2, n1);
    PlotSet::MarkFounded(*first); // a banner on a player's plot: the number stays
    EXPECT_EQ(first->founded, n1);
    EXPECT_EQ(set.playerPlots(), (std::vector<const Plot*>{ first, second }));

    PlotSet vehicle; // launch and land: the first plot comes back with a higher id than the second's
    vehicle.adopt(set.release(first));
    first = set.adopt(vehicle.release(vehicle.plots[0].get()));
    ASSERT_GT(first->id, second->id);
    EXPECT_EQ(set.playerPlots(), (std::vector<const Plot*>{ first, second }));

    for (const bool founded : { true, false }) {
        FILE* f = tmpfile();
        ASSERT_NE(f, nullptr);
        set.save(f, 0, founded);
        rewind(f);
        PlotSet back;
        ASSERT_TRUE(back.load(f));
        fclose(f);
        ASSERT_EQ(back.plots.size(), 3u);
        EXPECT_EQ(back.byId(9)->founded, 0u);
        EXPECT_EQ(back.byId(9)->partCount(), 1);
        EXPECT_EQ(back.byId(first->id)->founded, founded ? n1 : 0u);
        EXPECT_EQ(back.byId(second->id)->founded, founded ? n2 : 0u);
        EXPECT_EQ(back.byId(first->id)->partCount(), 1);
        if (founded) {
            EXPECT_EQ(back.playerPlots(), (std::vector<const Plot*>{ back.byId(first->id), back.byId(second->id) }));
            EXPECT_GT(back.found(Vector3{ -100.0f, 0.0f, 0.0f })->founded, n2);
        }
    }
}

// (#5422) A founding number a save can't have (negative, 0x80000000 up) loads as 0 and leaves the counter alone.
TEST(PlotFounded, OutOfRangeNumberLoadsAsNotAPlayers) {
    for (const char* bad : { "-1", "2147483648", "4294967295", "99999999999999999999" }) {
        FILE* f = tmpfile();
        ASSERT_NE(f, nullptr);
        fprintf(f, "plots7 1\nplot 9 100.0000 0.0000 0.0000 1 0.0 %s\n%d 0 0 0 0 0\nwear 0 0.00\nformed 0\nbelts 0\n", bad, (int)PartType::Cube);
        rewind(f);
        PlotSet set;
        ASSERT_TRUE(set.load(f)) << bad;
        fclose(f);
        ASSERT_NE(set.byId(9), nullptr) << bad;
        EXPECT_EQ(set.byId(9)->founded, 0u) << bad;
        EXPECT_EQ(set.byId(9)->partCount(), 1) << bad;
        EXPECT_GT(set.found(Vector3{ 0.0f, 0.0f, 100.0f })->founded, 0u) << bad;
    }
}

// (#3405) The micro LOD bands: the near mesh up to 48 m, the far one to 128 m, nothing past it.
TEST(PlotMicroLod, MicroLodForSwitchesAtTheBandEdges) {
    EXPECT_EQ(Plot::MicroLodFor(10.0f), 0);
    EXPECT_EQ(Plot::MicroLodFor(47.9f), 0);
    EXPECT_EQ(Plot::MicroLodFor(48.0f), 1);
    EXPECT_EQ(Plot::MicroLodFor(127.9f), 1);
    EXPECT_EQ(Plot::MicroLodFor(128.0f), 2);
    EXPECT_EQ(Plot::MicroLodFor(500.0f), 2);
}

// (#3564) The section LOD switch: patterned up to 200 m, solid-colour past it.
TEST(PlotFarLod, SectionLodForSwitchesAtTheBandEdge) {
    EXPECT_EQ(Plot::SectionLodFor(0.0f), 0);
    EXPECT_EQ(Plot::SectionLodFor(199.9f), 0);
    EXPECT_EQ(Plot::SectionLodFor(200.0f), 1);
    EXPECT_EQ(Plot::SectionLodFor(1000.0f), 1);
}

// (#3564) The edit path's zones record: place reaches markDirty, remove reaches shrinkBox; a zone reaches the stats only
// once the main thread drains the ring (PROFILE_FRAME).
TEST(PlotProfileZones, EditPathZonesRecord) {
    Profiler_Enable(true);
    Profiler_Reset();
    Plot pl;
    pl.east = { 1, 0, 0 }; pl.up = { 0, 1, 0 }; pl.north = { 0, 0, 1 };
    ASSERT_GE(pl.place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    const int second = pl.place({ PartType::Cube, { 2, 0, 0 }, 0, 0 });
    ASSERT_GE(second, 0);
    ASSERT_TRUE(pl.remove(second));
    PROFILE_FRAME();
    EXPECT_GE(Profiler_ZoneMeanMs("plot markDirty"), 0.0);
    EXPECT_GE(Profiler_ZoneMeanMs("plot shrinkBox"), 0.0); // remove shrinks the box per cell now (rebuildBox is the full-walk fallback)
    Profiler_Reset();
    Profiler_Enable(false);
}

// (#3405) A plot set whose plots hold only microblock bits (no parts) has content, survives a save and a load.
TEST(PlotMicroSave, BitsOnlyPlotSetHasContentAndSurvivesSave) {
    PlotSet empty;
    EXPECT_FALSE(empty.hasContent());
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 0.0f, 100.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    EXPECT_FALSE(set.hasContent()) << "a plot with nothing in it";
    ASSERT_TRUE(p->microApply(MicroEdit{ { 0, 0, 0 }, { 4, 4, 4 }, 2 }).ok);
    EXPECT_EQ(set.partCount(), 0);
    EXPECT_TRUE(set.hasContent());
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    set.save(f);
    rewind(f);
    PlotSet back;
    ASSERT_TRUE(back.load(f));
    fclose(f);
    EXPECT_TRUE(back.hasContent());
    ASSERT_EQ(back.plots.size(), 1u);
    EXPECT_EQ(back.plots[0]->micro.at(Int3{ 0, 0, 0 }).bitCount(2), 64);
}

TEST(PlotSetFrame, CreateAtTakesAFacing) {
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 0, 100, 0 }, Vector3{ 1, 0, -1 }); // up=(0,1,0); cardinal there: east (1,0,0), north (0,0,-1)
    ASSERT_NE(p, nullptr);
    EXPECT_NEAR(p->north.x, 0.7071f, 1e-3f); EXPECT_NEAR(p->north.y, 0.0f, 1e-3f); EXPECT_NEAR(p->north.z, -0.7071f, 1e-3f);
    EXPECT_NEAR(p->east.x, 0.7071f, 1e-3f); EXPECT_NEAR(p->east.z, 0.7071f, 1e-3f);
    Plot* q = set.createAt(2, Vector3{ 0, 100, 0 }); // empty facing: today's cardinal frame
    EXPECT_NEAR(q->east.x, 1.0f, 1e-3f); EXPECT_NEAR(q->north.z, -1.0f, 1e-3f);
    PlotSet set2;
    Plot* r = set2.plotFor(Vector3{ 0, 100, 0 }, 0.0f, true, Vector3{ 1, 0, -1 }); // plotFor passes the facing on
    ASSERT_NE(r, nullptr);
    EXPECT_NEAR(Vector3DotProduct(r->north, Vector3Normalize(Vector3{ 1, 0, -1 })), 1.0f, 1e-3f);
}

// (#5128) Joined play: the heading crosses the wire (request, then NewPlot), so the server and the client make the same
// rotated frame, the one a single-player game makes from that facing. A heading with a component that is not finite or is outside -1.01..1.01 is refused.
TEST(PlotSetFrame, JoinedNewPlotFacesThePlayerOnServerAndClient) {
    const Vector3 anchor{ 30, 100, 40 };
    const Vector3 facing = Vector3Normalize(Vector3{ 1, 0, -1 });
    const auto send = [](const auto& m, auto& out) {
        NetWriter w;
        NetWrite(w, m);
        NetReader r(w.bytes.data() + 1, w.bytes.size() - 1);
        return NetRead(r, out);
    };
    MsgPartRequest q, asked;
    q.body = 1;
    q.anchor[0] = anchor.x; q.anchor[1] = anchor.y; q.anchor[2] = anchor.z;
    q.facing[0] = facing.x; q.facing[1] = facing.y; q.facing[2] = facing.z;
    ASSERT_TRUE(send(q, asked));
    PlotSet server, client, solo;
    const Vector3 got{ asked.facing[0], asked.facing[1], asked.facing[2] };
    Plot* s = server.found(anchor, got); // hostserver.cpp's new-plot path
    ASSERT_NE(s, nullptr);
    MsgPlotEdit made, heard;
    made.op = NetPartOp::NewPlot; made.body = 1; made.plot = s->id;
    made.anchor[0] = anchor.x; made.anchor[1] = anchor.y; made.anchor[2] = anchor.z;
    made.facing[0] = got.x; made.facing[1] = got.y; made.facing[2] = got.z;
    ASSERT_TRUE(send(made, heard));
    Plot* c = client.createAt(heard.plot, anchor, Vector3{ heard.facing[0], heard.facing[1], heard.facing[2] }); // netclient.cpp's NewPlot handler
    ASSERT_NE(c, nullptr);
    Plot* f = solo.createAt(1, anchor, facing);
    EXPECT_NEAR(Vector3Distance(s->east, f->east), 0.0f, 1e-5f);
    EXPECT_NEAR(Vector3Distance(s->north, f->north), 0.0f, 1e-5f);
    EXPECT_NEAR(Vector3Distance(c->east, f->east), 0.0f, 1e-5f);
    EXPECT_NEAR(Vector3Distance(c->north, f->north), 0.0f, 1e-5f);

    for (float bad : { NAN, INFINITY, 2.0f, -1e30f }) {
        MsgPartRequest bq = q;
        bq.facing[1] = bad;
        EXPECT_FALSE(send(bq, asked)) << bad;
        MsgPlotEdit bm = made;
        bm.facing[2] = bad;
        EXPECT_FALSE(send(bm, heard)) << bad;
    }
}

// (#1771) a plot placed facing the player reloads with the same frame and re-saves byte-identical; an old-format save (no frame line) loads cardinal.
TEST(PlotSetFrame, FacingSurvivesSaveLoadAndOldSavesLoadCardinal) {
    // a) non-cardinal facing round-trips through plots12
    {
        PlotSet set;
        Plot* p = set.createAt(1, Vector3{ 0, 100, 0 }, Vector3{ 1, 0, -1 });
        ASSERT_NE(p, nullptr);
        ASSERT_GE(p->place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
        const Vector3 east0 = p->east, north0 = p->north;
        FILE* f = UnitTest::ScratchFile();
        ASSERT_NE(f, nullptr);
        set.save(f);
        fflush(f);
        rewind(f);
        std::string a;
        { char buf[4096]; size_t got; while ((got = fread(buf, 1, sizeof buf, f)) > 0) a.append(buf, got); }
        rewind(f);
        char tag[16] = {};
        int n = 0;
        ASSERT_EQ(fscanf(f, "%15s %d", tag, &n), 2);
        EXPECT_STREQ(tag, "plots12");
        rewind(f);
        PlotSet back;
        ASSERT_TRUE(back.load(f));
        fclose(f);
        ASSERT_EQ(back.plots.size(), 1u);
        EXPECT_FLOAT_EQ(back.plots[0]->east.x, east0.x);
        EXPECT_FLOAT_EQ(back.plots[0]->east.y, east0.y);
        EXPECT_FLOAT_EQ(back.plots[0]->east.z, east0.z);
        EXPECT_FLOAT_EQ(back.plots[0]->north.x, north0.x);
        EXPECT_FLOAT_EQ(back.plots[0]->north.y, north0.y);
        EXPECT_FLOAT_EQ(back.plots[0]->north.z, north0.z);

        // b) re-saving the loaded set gives the same bytes
        FILE* g = UnitTest::ScratchFile();
        ASSERT_NE(g, nullptr);
        back.save(g);
        fflush(g);
        rewind(g);
        std::string b;
        { char buf[4096]; size_t got; while ((got = fread(buf, 1, sizeof buf, g)) > 0) b.append(buf, got); }
        fclose(g);
        EXPECT_EQ(a, b) << "re-saving the loaded set gives the same bytes";
    }
    // c) a plain (no-facing) plot saves as plots7 and loads its cardinal frame
    {
        PlotSet set;
        Plot* p = set.createAt(1, Vector3{ 0, 100, 0 });
        ASSERT_NE(p, nullptr);
        ASSERT_GE(p->place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
        FILE* f = UnitTest::ScratchFile();
        ASSERT_NE(f, nullptr);
        set.save(f);
        rewind(f);
        char tag[16] = {};
        int n = 0;
        ASSERT_EQ(fscanf(f, "%15s %d", tag, &n), 2);
        EXPECT_STREQ(tag, "plots7");
        rewind(f);
        PlotSet back;
        ASSERT_TRUE(back.load(f));
        fclose(f);
        ASSERT_EQ(back.plots.size(), 1u);
        EXPECT_FLOAT_EQ(back.plots[0]->east.x, 1.0f);
        EXPECT_FLOAT_EQ(back.plots[0]->east.y, 0.0f);
        EXPECT_FLOAT_EQ(back.plots[0]->east.z, 0.0f);
        EXPECT_FLOAT_EQ(back.plots[0]->north.x, 0.0f);
        EXPECT_FLOAT_EQ(back.plots[0]->north.y, 0.0f);
        EXPECT_FLOAT_EQ(back.plots[0]->north.z, -1.0f);
    }
    // d) mixed: a non-cardinal plot keeps its frame, a cardinal one loads cardinal
    {
        PlotSet set;
        Plot* m1 = set.createAt(1, Vector3{ 0, 100, 0 }, Vector3{ 1, 0, -1 });
        Plot* m2 = set.createAt(2, Vector3{ 0, 100, 0 });
        ASSERT_NE(m1, nullptr);
        ASSERT_NE(m2, nullptr);
        ASSERT_GE(m1->place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
        ASSERT_GE(m2->place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
        const Vector3 east1 = m1->east, north1 = m1->north;
        FILE* f = UnitTest::ScratchFile();
        ASSERT_NE(f, nullptr);
        set.save(f);
        rewind(f);
        char tag[16] = {};
        int n = 0;
        ASSERT_EQ(fscanf(f, "%15s %d", tag, &n), 2);
        EXPECT_STREQ(tag, "plots12");
        rewind(f);
        PlotSet back;
        ASSERT_TRUE(back.load(f));
        fclose(f);
        ASSERT_EQ(back.plots.size(), 2u);
        EXPECT_FLOAT_EQ(back.plots[0]->east.x, east1.x);
        EXPECT_FLOAT_EQ(back.plots[0]->east.y, east1.y);
        EXPECT_FLOAT_EQ(back.plots[0]->east.z, east1.z);
        EXPECT_FLOAT_EQ(back.plots[0]->north.x, north1.x);
        EXPECT_FLOAT_EQ(back.plots[0]->north.y, north1.y);
        EXPECT_FLOAT_EQ(back.plots[0]->north.z, north1.z);
        Vector3 ce, cn;
        CardinalFrame(Vector3Normalize({ 0.f, 100.f, 0.f }), ce, cn);
        EXPECT_FLOAT_EQ(back.plots[1]->east.x, ce.x);
        EXPECT_FLOAT_EQ(back.plots[1]->east.y, ce.y);
        EXPECT_FLOAT_EQ(back.plots[1]->east.z, ce.z);
        EXPECT_FLOAT_EQ(back.plots[1]->north.x, cn.x);
        EXPECT_FLOAT_EQ(back.plots[1]->north.y, cn.y);
        EXPECT_FLOAT_EQ(back.plots[1]->north.z, cn.z);
    }
}

// (#6352) A plot turned 8e-4 rad off cardinal (below the old 1e-3 FrameIsCardinal tolerance) at an origin that needs more
// than 4 decimals: frame, origin and part corners stay bit-identical over two save/loads, both as the world save writes
// them and as the join snapshot does (netclient.cpp Plots_Blob: founded mark, blank).
TEST(PlotSetFrame, NearCardinalPlotIsBitExactOverTwoSaveLoads) {
    for (const bool join : { false, true }) {
        SCOPED_TRACE(join ? "join snapshot" : "world save");
        const Vector3 anchor = Vector3Scale(Vector3Normalize({ 0.28f, 0.81f, -0.52f }), 4321.1234f);
        Vector3 ce, cn;
        CardinalFrame(Vector3Normalize(anchor), ce, cn);
        const Vector3 facing = Vector3Add(Vector3Scale(cn, cosf(8e-4f)), Vector3Scale(ce, sinf(8e-4f)));
        PlotSet first;
        Plot* p = first.createAt(1, anchor, facing);
        ASSERT_NE(p, nullptr);
        ASSERT_GE(p->place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
        ASSERT_GE(p->place({ PartType::Cube, { 40, 2, -30 }, 0, 0 }), 0);
        const auto bits = [](const Plot& q) {
            std::string out;
            const auto add = [&](const auto& v) { out.append((const char*)&v, sizeof v); };
            add(q.origin.x); add(q.origin.y); add(q.origin.z);
            add(q.east); add(q.up); add(q.north);
            for (const Part& part : q.parts)
                for (int c = 0; c < 8; ++c)
                    add(q.toBody({ (part.origin.x + (c & 1)) * kCellSize, (part.origin.y + ((c >> 1) & 1)) * kCellSize, (part.origin.z + ((c >> 2) & 1)) * kCellSize }));
            return out;
        };
        const std::string want = bits(*p);
        PlotSet loaded[2];
        const PlotSet* from = &first;
        for (PlotSet& to : loaded) {
            FILE* f = UnitTest::ScratchFile();
            ASSERT_NE(f, nullptr);
            from->save(f, 0, true, join);
            rewind(f);
            ASSERT_TRUE(to.load(f));
            fclose(f);
            ASSERT_EQ(to.plots.size(), 1u);
            EXPECT_TRUE(bits(*to.plots[0]) == want);
            from = &to;
        }
    }
}

// #1574 (playtest: a chest or kiln placed against an S/E/down face landed a cell away): a multi-cell part placed against any
// of the 6 faces of a block, in each of the 24 orientations, sits flush - every cell in front of the face, the nearest ones
// touching it - as a 1-cell part does.
TEST(PlotPlacement, MultiCellPartsSitFlushAgainstEveryFace) {
    const Int3 hit{ 5, 7, -3 };
    const Int3 faces[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    for (PartType t : { PartType::Chest, PartType::Farmland, PartType::Fence, PartType::Cube }) // 2x2x2, 2x1x2, 1x2x2, 1x1x1
        for (const Int3& f : faces)
            for (int o = 0; o < 24; ++o) {
                Part p{ t, { hit.x + f.x, hit.y + f.y, hit.z + f.z }, (uint8_t)o, 0 }; // as the build tool aims: the cell in front
                p.origin = Plot::FlushAgainstFace(p, hit, f);
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(p, fp);
                int nearest = 1 << 30;
                for (const auto& c : fp) nearest = std::min(nearest, (c.first.x - hit.x) * f.x + (c.first.y - hit.y) * f.y + (c.first.z - hit.z) * f.z);
                EXPECT_EQ(nearest, 1) << "part " << (int)t << ", face (" << f.x << ", " << f.y << ", " << f.z << "), orientation " << o
                                      << ": 1 = flush against the face, 0 or less = inside the block, 2 or more = a gap";
            }
}

// #1630 (playtest: a planks block placed against the face a quarter-turn from the aimed one, until R was pressed): a single-cell
// part placed against any face, in any orientation (the automatic facing's or a hand-turned one), takes exactly the cell in
// front of the aimed face; on the ground (SingleCellOrigin) exactly the aimed cell.
TEST(PlotPlacement, SingleCellPartsTakeTheAimedCellInAnyOrientation) {
    const Int3 hit{ 5, 7, -3 };
    const Int3 faces[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    for (PartType t : { PartType::Cube, PartType::Ladder, PartType::Panel, PartType::Slab, PartType::Pane, PartType::Conveyor })
        for (const Int3& f : faces)
            for (int o = 0; o < 24; ++o) {
                const Int3 want{ hit.x + f.x, hit.y + f.y, hit.z + f.z };
                Part p{ t, want, (uint8_t)o, 0 };
                p.origin = Plot::FlushAgainstFace(p, hit, f);
                std::vector<std::pair<Int3, CellShape>> fp;
                Plot::Footprint(p, fp);
                ASSERT_EQ(fp.size(), 1u);
                EXPECT_TRUE(fp[0].first == want) << "part " << (int)t << ", face (" << f.x << ", " << f.y << ", " << f.z << "), orientation " << o
                                                 << ": its cell (" << fp[0].first.x << ", " << fp[0].first.y << ", " << fp[0].first.z << ")";
                Part g{ t, want, (uint8_t)o, 0 }; // on the ground: the aimed cell itself
                g.origin = Plot::SingleCellOrigin(g, want);
                Plot::Footprint(g, fp);
                EXPECT_TRUE(fp[0].first == want) << "on the ground: part " << (int)t << ", orientation " << o;
            }
}

// (#2733) The cells' box lets far queries skip a plot without changing a near one's result: spheres just touching the outer
// faces still collide, ones a hair further don't, rays that pass by miss and rays at it hit; a removal shrinks the box.
TEST(PlotBounds, FarQueriesSkipNearOnesStillHit) {
    Plot pl;
    pl.origin = DVec3(1000.0, 60000.0, -500.0); // planet scale: the queries are body-local doubles
    pl.east = { 1, 0, 0 }; pl.up = { 0, 1, 0 }; pl.north = { 0, 0, 1 };
    EXPECT_GT(pl.cellMin().x, pl.cellMax().x) << "empty: no box";
    ASSERT_GE(pl.place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    const int far = pl.place({ PartType::Cube, { 3, 1, 0 }, 0, 0 });
    ASSERT_GE(far, 0);
    EXPECT_TRUE(pl.cellMin() == (Int3{ 0, 0, 0 }));
    EXPECT_TRUE(pl.cellMax() == (Int3{ 3, 1, 0 }));
    const float r = 0.45f, s = kCellSize;
    auto at = [&](double x, double y, double z) { return DVec3(pl.origin.x + x * s, pl.origin.y + y * s, pl.origin.z + z * s); };
    Vector3 push, n;
    // Beside the -x face of cell (0,0,0): just inside the radius collides, just outside doesn't.
    EXPECT_TRUE(pl.collideSphereD(at(-(r / s) + 0.01, 0.5, 0.5), r, push, n));
    EXPECT_FALSE(pl.collideSphereD(at(-(r / s) - 0.01, 0.5, 0.5), r, push, n));
    // Above the top cell (3,1,0): touching its top face from outside the box.
    EXPECT_TRUE(pl.collideSphereD(at(3.5, 2.0 + r / s - 0.01, 0.5), r, push, n));
    EXPECT_FALSE(pl.collideSphereD(at(3.5, 2.0 + r / s + 0.01, 0.5), r, push, n));
    EXPECT_FALSE(pl.collideSphereD(at(2000.0, 0.5, 0.5), r, push, n)) << "1 km away";
    Vector3 c = { (float)at(-0.5, 0.5, 0.5).x, (float)at(-0.5, 0.5, 0.5).y, (float)at(-0.5, 0.5, 0.5).z };
    EXPECT_TRUE(pl.collideSphere(c, r, n)) << "the float overload too";
    // Rays: from 10 cells out at the cube hits it; the same ray offset past the box misses; a ray that ends short misses.
    Int3 cell, face; float dist = 0.0f;
    EXPECT_TRUE(pl.raycast(at(-10.0, 0.5, 0.5), { 1, 0, 0 }, 20.0f * s, cell, face, dist));
    EXPECT_TRUE(cell == (Int3{ 0, 0, 0 }));
    EXPECT_NEAR(dist, 10.0f * s, 1e-3f);
    EXPECT_FALSE(pl.raycast(at(-10.0, 0.5, 5.5), { 1, 0, 0 }, 20.0f * s, cell, face, dist)) << "passes beside the box";
    EXPECT_FALSE(pl.raycast(at(-10.0, 0.5, 0.5), { 1, 0, 0 }, 5.0f * s, cell, face, dist)) << "ends before it";
    EXPECT_TRUE(pl.raycast(at(0.5, 0.5, 0.5), { 0, 0, 1 }, 1.0f * s, cell, face, dist)) << "starting inside a cell";
    EXPECT_TRUE(pl.raycast(at(3.5, 50.0, 0.5), { 0, -1, 0 }, 100.0f * s, cell, face, dist)) << "down onto the top cell";
    EXPECT_TRUE(cell == (Int3{ 3, 1, 0 }));
    // Removing the far cube shrinks the box: the spot above it no longer collides and the box is cell (0,0,0) alone.
    ASSERT_TRUE(pl.remove(far));
    EXPECT_TRUE(pl.cellMax() == (Int3{ 0, 0, 0 }));
    EXPECT_FALSE(pl.collideSphereD(at(3.5, 2.0 + r / s - 0.01, 0.5), r, push, n));
    EXPECT_TRUE(pl.touchesPart({ (float)at(-0.2, 0.5, 0.5).x, (float)at(-0.2, 0.5, 0.5).y, (float)at(-0.2, 0.5, 0.5).z }, r, PartType::Cube));
    EXPECT_FALSE(pl.touchesPart({ (float)at(-5.0, 0.5, 0.5).x, (float)at(-5.0, 0.5, 0.5).y, (float)at(-5.0, 0.5, 0.5).z }, r, PartType::Cube));
}

// (#3564) The box lower-bound skip keeps plotFor's results identical.
TEST(PlotFor, BoxBoundKeepsResultsAndSkipsFarPlots) {
    PlotSet set;
    Plot* a = set.createAt(1, Vector3{ 0.0f, 100.0f, 0.0f });
    Plot* b = set.createAt(2, Vector3{ 100.0f, 100.0f, 0.0f });
    ASSERT_NE(a, nullptr);
    ASSERT_NE(b, nullptr);
    ASSERT_GE(a->place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    ASSERT_GE(a->place({ PartType::Cube, { 2, 1, 0 }, 0, 0 }), 0);
    ASSERT_GE(b->place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    ASSERT_GE(b->place({ PartType::Cube, { 0, 0, 2 }, 0, 0 }), 0);
    const Vector3 nextToA = a->toBody({ -0.25f, 0.25f, 0.25f }); // cell (-1,0,0), beside A's cube
    EXPECT_EQ(set.plotFor(nextToA, 3.0f, false), a);
    EXPECT_EQ(set.plotFor(a->toBody({ 50.0f, 0.0f, 0.0f }), 3.0f, false), nullptr); // 50 m from both
    EXPECT_EQ(set.plotFor(b->toBody({ 0.25f, 0.25f, 0.25f }), 1.0f, false), b); // inside B's cell (0,0,0)
    for (int i = 0; i < (int)a->parts.size(); ++i) ASSERT_TRUE(a->remove(i));
    EXPECT_EQ(set.plotFor(nextToA, 3.0f, false), nullptr); // A empty now
}

TEST(PlotValleyRoof, UnionCollidesOnTheNearerWedge) {
    Plot pl; pl.east = { 1, 0, 0 }; pl.up = { 0, 1, 0 }; pl.north = { 0, 0, 1 };
    ASSERT_GE(pl.place({ PartType::ValleyRoof, { 5, 5, 5 }, 0, 0 }), 0);
    Vector3 n;
    Vector3 p = { 5.5f, 5.55f, 5.0f }; // 0.05 above the roof face, near the high side
    EXPECT_TRUE(pl.collideCells(p, 0.2f, n, nullptr, 0.0f));
    EXPECT_GT(p.y, 5.55f) << "pushed up out of the roof";
    EXPECT_LT(p.y, 5.8f) << "no runaway push";
    EXPECT_NEAR(n.x, 0.0f, 1e-3f); EXPECT_NEAR(n.y, 1.0f, 1e-3f); EXPECT_NEAR(n.z, 0.0f, 1e-3f);
    Vector3 q = { 5.5f, 5.9f, 5.0f }; // 0.4 above: outside the radius, no hit
    EXPECT_FALSE(pl.collideCells(q, 0.2f, n, nullptr, 0.0f));
}

// (#2733) The cost the box saves: sphere and ray queries against 200 plots 1-5 km away cost about what they cost against none.
TEST(PlotBounds, FarPlotsCostNextToNothing) {
    std::vector<std::unique_ptr<Plot>> plots;
    for (int i = 0; i < 200; ++i) {
        auto pl = std::make_unique<Plot>();
        pl->origin = DVec3(1000.0 + 20.0 * i, 60000.0, 0.0);
        pl->east = { 1, 0, 0 }; pl->up = { 0, 1, 0 }; pl->north = { 0, 0, 1 };
        for (int k = 0; k < 8; ++k) pl->place({ PartType::Cube, { k, 0, k % 3 }, 0, 0 });
        plots.push_back(std::move(pl));
    }
    const DVec3 player(0.0, 60001.0, 0.0);
    Vector3 push, n; Int3 cell, face; float dist;
    int hits = 0;
    const auto t0 = std::chrono::steady_clock::now();
    for (int rep = 0; rep < 200; ++rep)
        for (const auto& pl : plots) {
            hits += pl->collideSphereD(player, 0.45f, push, n) ? 1 : 0;
            hits += pl->raycast(player, { 0, -1, 0 }, 8.0f, cell, face, dist) ? 1 : 0;
        }
    const double perQuery = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / (200.0 * 200.0 * 2.0);
    EXPECT_EQ(hits, 0);
    // Printed, not asserted (timing on shared CI machines): the number for the PR, against the base's walk of the cells.
    printf("plot bounds (#2733): %.1f ns per far-plot query (a sphere or an 8 m ray)\n", perQuery);
}

TEST(BuildMaterials, LooseGroundAndRawStoneAreNotPartMaterials) {
    for (const char* m : { "dirt", "sand", "gravel", "regolith", "clay", "concrete", "stone", "granite", "basalt", "sandstone", "limestone", "marble" })
        EXPECT_LT(BuildMaterialForItem(m), 0) << m;
    for (const char* m : { "stone_brick", "granite_brick", "basalt_brick", "sandstone_brick", "limestone_brick", "marble_brick", "brick",
                           "oak_planks", "oak_log", "spruce_log" })
        EXPECT_GE(BuildMaterialForItem(m), 0) << m;
}

TEST(BuildMaterials, OldSlotsKeepTheirIndexAndBecomeBricks) {
    // Saves store the index: concrete was slot 0 (#1090), raw stone 1, dirt 4, clay 40; they now read as stone brick and brick.
    EXPECT_STREQ(GetBuildMaterial(0).item, "stone_brick");
    EXPECT_STREQ(GetBuildMaterial(1).item, "stone_brick");
    EXPECT_STREQ(GetBuildMaterial(4).item, "stone_brick");
    EXPECT_STREQ(GetBuildMaterial(40).item, "brick");
    EXPECT_EQ(BuildMaterialForItem("stone_brick"), 0); // new parts use the first slot
    EXPECT_EQ(BuildMaterialForItem("brick"), 16);
    // Each dressed stone keeps its rock's look.
    auto pat = [](const char* item) { return PartPatternOf(Part{ PartType::Cube, { 0, 0, 0 }, 0, (uint8_t)BuildMaterialForItem(item) }); };
    EXPECT_EQ(pat("stone_brick"), PatStone);
    EXPECT_EQ(pat("marble_brick"), PatMarble);
    EXPECT_EQ(pat("granite_brick"), PatPolished);
    EXPECT_EQ(PartPatternOf(Part{ PartType::Cube, { 0, 0, 0 }, 0, 40 }), PatBrick);
}

TEST(BuildMaterials, NewItemsKnown) {
    // (#3244 E5) Each appended building material is a known item with at least one recipe producing it.
    UnitTest::EnsureItemDB();
    const char* added[9] = { "slate", "thatch", "mossy_stone_brick", "rusted_iron_plate", "vines",
                             "brass", "composite_panel", "glow_crystal", "cracked_marble" };
    for (const char* id : added) {
        EXPECT_NE(itemDB.find(id), nullptr) << id << " missing from items.txt";
        bool made = false;
        for (const Recipe& r : itemDB.recipes()) if (r.output == id) made = true;
        EXPECT_TRUE(made) << "no recipe produces " << id;
    }
}

TEST(BuildMaterials, AppendedKeepOldIndices) {
    // (#3244 E5) The table grew by exactly 9 (46 -> 55); old slots keep their names (saves store the index).
    EXPECT_EQ(BuildMaterialCount(), 55);
    EXPECT_STREQ(GetBuildMaterial(0).item, "stone_brick");
    EXPECT_STREQ(GetBuildMaterial(45).item, "diamond_block");
    const std::pair<const char*, unsigned char> want[9] = {
        { "slate", PatPolished }, { "thatch", PatPlanks }, { "mossy_stone_brick", PatStone },
        { "rusted_iron_plate", PatMetal }, { "vines", PatPlanks }, { "brass", PatMetal },
        { "composite_panel", PatConcrete }, { "glow_crystal", PatGem }, { "cracked_marble", PatMarble } };
    auto pat = [](const char* item) { return PartPatternOf(Part{ PartType::Cube, { 0, 0, 0 }, 0, (uint8_t)BuildMaterialForItem(item) }); };
    for (const auto& w : want) {
        EXPECT_GE(BuildMaterialForItem(w.first), 0) << w.first;
        EXPECT_EQ(pat(w.first), w.second) << w.first;
    }
}

// (#1735 PR 3) A plot's belts: added with the next free id (an invalid run refused), removed by id, saved (plots7) and loaded;
// a plot with only belts is saved too.
TEST(PlotBelts, AddRemoveSaveLoad) {
    auto plot = std::make_unique<Plot>();
    plot->id = 4; plot->origin = DVec3(0.0, 100.0, 0.0);
    plot->up = { 0, 1, 0 }; plot->east = { 1, 0, 0 }; plot->north = { 0, 0, 1 };
    ConduitRun run; run.material = "basic"; run.points = { { 2, 0, 4 }, { 30, 0, 4 }, { 30, 0, 20 } };
    const uint32_t v0 = plot->version;
    EXPECT_EQ(plot->addBelt(run), 1);
    EXPECT_NE(plot->version, v0) << "the factory sees the change";
    run.points = { { 2, 8, 4 }, { 2, 8, 30 } };
    EXPECT_EQ(plot->addBelt(run), 2);
    ConduitRun bad = run; bad.points = { { 3, 0, 4 }, { 9, 0, 4 } };
    EXPECT_EQ(plot->addBelt(bad), 0) << "off the quarter-cell grid";
    EXPECT_TRUE(plot->removeBelt(1));
    EXPECT_FALSE(plot->removeBelt(1));
    run.points = { { 0, 0, 0 }, { 16, 0, 0 } };
    EXPECT_EQ(plot->addBelt(run), 3);
    const std::vector<ConduitRun> want = plot->belts;
    PlotSet set;
    set.plots.push_back(std::move(plot));
    const char* path = "plot_belts_test.tmp";
    FILE* f = fopen(path, "w");
    ASSERT_NE(f, nullptr);
    set.save(f);
    fclose(f);
    PlotSet back;
    f = fopen(path, "r");
    ASSERT_NE(f, nullptr);
    ASSERT_TRUE(back.load(f));
    fclose(f);
    std::remove(path);
    ASSERT_EQ(back.plots.size(), 1u) << "a plot with belts and no parts is kept";
    const std::vector<ConduitRun>& got = back.plots[0]->belts;
    ASSERT_EQ(got.size(), want.size());
    for (size_t i = 0; i < got.size(); ++i) {
        EXPECT_EQ(got[i].id, want[i].id);
        EXPECT_EQ(got[i].material, want[i].material);
        EXPECT_TRUE(got[i].kind == ConduitKind::Belt);
        EXPECT_TRUE(got[i].points == want[i].points) << "run " << want[i].id;
    }
}

TEST(PlotBelts, TubeRunPlaceJoinSaveLoad) {
    auto plot = std::make_unique<Plot>();
    plot->id = 5; plot->origin = DVec3(0.0, 100.0, 0.0);
    plot->up = { 0, 1, 0 }; plot->east = { 1, 0, 0 }; plot->north = { 0, 0, 1 };
    ConduitRun a; a.kind = ConduitKind::Tube; a.material = "tube"; a.size = 2;
    a.points = { { 0, 0, 4 }, { 16, 0, 4 } };
    EXPECT_EQ(plot->addRun(a), 1);
    EXPECT_TRUE(plot->belts.back().kind == ConduitKind::Tube);
    PlotSet set; set.plots.push_back(std::move(plot));
    FILE* f = fopen("plot_tube_test.tmp", "w"); ASSERT_NE(f, nullptr); set.save(f); fclose(f);
    PlotSet back;
    f = fopen("plot_tube_test.tmp", "r"); ASSERT_NE(f, nullptr); ASSERT_TRUE(back.load(f)); fclose(f);
    std::remove("plot_tube_test.tmp");
    ASSERT_EQ(back.plots.size(), 1u);
    const std::vector<ConduitRun>& got = back.plots[0]->belts;
    ASSERT_EQ(got.size(), 1u);
    EXPECT_TRUE(got[0].kind == ConduitKind::Tube);
    ConduitRun b; b.kind = ConduitKind::Tube; b.material = "tube"; b.size = 2;
    b.points = { { 16, 0, 4 }, { 32, 0, 4 } };
    ConduitOccupancy occ; std::map<int, ConduitRun> runs;
    for (const ConduitRun& r : got) { occ.add(r); runs[r.id] = r; }
    const ConduitPlaceResult res = Conduit_CheckPlace(b, occ, runs, nullptr, {});
    EXPECT_TRUE(res.ok) << res.why;
    ASSERT_EQ(res.joinsRuns.size(), 1u);
    EXPECT_EQ(res.joinsRuns[0], 1);
}

TEST(PlotBelts, CanPlaceRefusesBeltCell) {
    auto plot = std::make_unique<Plot>();
    ConduitRun run; run.material = "basic";
    run.points = { { 0, 0, 4 }, { 16, 0, 4 } };
    EXPECT_EQ(plot->addBelt(run), 1);
    EXPECT_FALSE(plot->canPlace(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 })) << "the belt's floor layer is in this cell";
    EXPECT_TRUE(plot->canPlace(Part{ PartType::Cube, { 0, 1, 0 }, 0, 0 })) << "the cell above the belt is free";
    EXPECT_TRUE(plot->canPlace(Part{ PartType::Cube, { 3, 0, 0 }, 0, 0 })) << "past the run's end is free";
    EXPECT_EQ(plot->place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }), -1);
}

TEST(PlotBelts, CanPlaceRefusesTubeCell) {
    auto plot = std::make_unique<Plot>();
    ConduitRun run; run.kind = ConduitKind::Tube; run.material = "tube"; run.size = 2;
    run.points = { { 0, 0, 4 }, { 16, 0, 4 } };
    EXPECT_EQ(plot->addRun(run), 1);
    EXPECT_FALSE(plot->canPlace(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 })) << "the tube's slots are in this cell";
    EXPECT_TRUE(plot->canPlace(Part{ PartType::Cube, { 0, 1, 0 }, 0, 0 })) << "the cell above the tube is free";
    EXPECT_TRUE(plot->canPlace(Part{ PartType::Cube, { 3, 0, 0 }, 0, 0 })) << "past the run's end is free";
    EXPECT_EQ(plot->place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }), -1);
}

TEST(PlotBelts, CanPlaceExistingSkipsConduit) {
    auto plot = std::make_unique<Plot>();
    ConduitRun run; run.material = "basic";
    run.points = { { 0, 0, 4 }, { 16, 0, 4 } };
    ASSERT_EQ(plot->addBelt(run), 1);
    EXPECT_EQ(plot->place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }), -1) << "new placement still refuses the run cell";
    ASSERT_GE(plot->place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }, true), 0) << "re-placing an existing part skips the conduit refusal";
    auto fresh = std::make_unique<Plot>();
    ASSERT_EQ(fresh->addBelt(run), 1);
    EXPECT_TRUE(fresh->putAt(2, Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 })) << "restore into a run cell";
}

TEST(PlotBelts, VerticalRunSaveLoad) {
    auto plot = std::make_unique<Plot>();
    plot->id = 6; plot->origin = DVec3(0.0, 100.0, 0.0);
    plot->up = { 0, 1, 0 }; plot->east = { 1, 0, 0 }; plot->north = { 0, 0, 1 };
    ConduitRun run; run.material = "basic";
    run.points = { { 2, 0, 4 }, { 2, 8, 4 }, { 30, 8, 4 } };   // a lift: up one cell, then along x (#3997)
    EXPECT_EQ(plot->addBelt(run), 1) << "a lift run is a valid belt";
    PlotSet set; set.plots.push_back(std::move(plot));
    FILE* f = fopen("plot_lift_test.tmp", "w"); ASSERT_NE(f, nullptr); set.save(f); fclose(f);
    PlotSet back;
    f = fopen("plot_lift_test.tmp", "r"); ASSERT_NE(f, nullptr); ASSERT_TRUE(back.load(f)); fclose(f);
    std::remove("plot_lift_test.tmp");
    ASSERT_EQ(back.plots.size(), 1u);
    const std::vector<ConduitRun>& got = back.plots[0]->belts;
    ASSERT_EQ(got.size(), 1u) << "the run survives the plots7 round trip";
    EXPECT_EQ(got[0].id, 1);
    EXPECT_EQ(got[0].material, "basic");
    EXPECT_TRUE(got[0].kind == ConduitKind::Belt);
    EXPECT_TRUE(got[0].points == run.points);
}

TEST(PlotBelts, OverCapRunDroppedAlone) { // (#3587) an over-cap run drops alone; the good run after it still loads
    FILE* f = fopen("plot_overcap_test.tmp", "w");
    ASSERT_NE(f, nullptr);
    fputs("plots7 1\nplot 1 0 100 0 0 0.0\nwear 0 0.0\nformed 0\nbelts 2\n"
          "run 1 belt basic 4 2 0 0 0 65537 0 0\n"
          "run 2 belt basic 4 2 0 0 0 16 0 0\n", f);
    fclose(f);
    PlotSet back;
    f = fopen("plot_overcap_test.tmp", "r");
    ASSERT_NE(f, nullptr);
    ASSERT_TRUE(back.load(f)) << "one over-cap run must not fail the whole load";
    fclose(f);
    std::remove("plot_overcap_test.tmp");
    ASSERT_EQ(back.plots.size(), 1u);
    const std::vector<ConduitRun>& got = back.plots[0]->belts;
    ASSERT_EQ(got.size(), 1u);
    EXPECT_EQ(got[0].id, 2);
    EXPECT_TRUE(got[0].points == std::vector<CInt3>({ { 0, 0, 0 }, { 16, 0, 0 } }));
}

TEST(PlotBelts, MalformedRunDroppedAlone) { // (#3587) a malformed run drops alone, the good run stays, the load succeeds, dropped count is 1
    FILE* f = fopen("plot_malformed_test.tmp", "w");
    ASSERT_NE(f, nullptr);
    fputs("plots7 1\nplot 1 0 100 0 0 0.0\nwear 0 0.0\nformed 0\nbelts 2\n"
          "run 1 belt basic 4 2 0 0 0 16 0 0\n"
          "run not-a-run\n", f);
    fclose(f);
    std::string notice;
    auto oldHook = gSaveNoticeHook;
    gSaveNoticeHook = [&](const std::string& s) { notice = s; };
    PlotSet back;
    f = fopen("plot_malformed_test.tmp", "r");
    ASSERT_NE(f, nullptr);
    ASSERT_TRUE(back.load(f)) << "one malformed run must not fail the whole load";
    fclose(f);
    gSaveNoticeHook = oldHook;
    std::remove("plot_malformed_test.tmp");
    ASSERT_EQ(back.plots.size(), 1u);
    const std::vector<ConduitRun>& got = back.plots[0]->belts;
    ASSERT_EQ(got.size(), 1u);
    EXPECT_EQ(got[0].id, 1);
    EXPECT_NE(notice.find("Dropped 1 damaged conduit run(s)"), std::string::npos); // dropped count is 1
}

// #1881: part types are saved by name. Every type has its own name, the palette line maps back to itself, the frozen
// version-13 order still holds every type it had, and a palette with a type inserted mid-list (or one this build lacks)
// maps each saved number to the right type.
TEST(PartPalette, NamesRoundTripAndOldOrdersMap) {
    std::set<std::string> names;
    for (int t = 0; t < (int)PartType::Count; ++t) {
        EXPECT_EQ(PartFromSaveName(PartSaveName((PartType)t)), (PartType)t) << PartSaveName((PartType)t);
        names.insert(PartSaveName((PartType)t));
    }
    EXPECT_EQ(names.size(), (size_t)PartType::Count) << "two part types share a save name";
    EXPECT_STREQ(PartSaveName(PartType::Cube), "Cube");
    EXPECT_STREQ(PartSaveName(PartType::LandingLeg), "LandingLeg");
    EXPECT_STREQ(PartSaveName(PartType::Lever), "Lever");

    std::vector<PartType> now;
    ASSERT_TRUE(PartPalette_Parse(PartPalette_Line(), now));
    ASSERT_EQ(now.size(), (size_t)PartType::Count);
    for (int t = 0; t < (int)PartType::Count; ++t) EXPECT_EQ(now[t], (PartType)t);

    const std::vector<PartType>& v13 = PartPalette_V13();
    ASSERT_EQ(v13.size(), 84u) << "the frozen version-13 order changed: it must never be edited";
    for (size_t i = 0; i < v13.size(); ++i) EXPECT_NE(v13[i], PartType::Count) << "v13 type " << i << " has no type in this build";
    EXPECT_EQ(v13[0], PartType::Cube);
    EXPECT_EQ(v13[26], PartType::LandingLeg);
    EXPECT_EQ(v13[83], PartType::Lever);

    std::vector<PartType> shifted; // a save made by a build with a type ("Gizmo") before Chest, and one that is gone
    ASSERT_TRUE(PartPalette_Parse("part_palette 4 Cube Gizmo Chest Lever", shifted));
    EXPECT_EQ(PartPalette_MapWith(shifted, 0), PartType::Cube);
    EXPECT_EQ(PartPalette_MapWith(shifted, 1), PartType::Count);
    EXPECT_EQ(PartPalette_MapWith(shifted, 2), PartType::Chest);
    EXPECT_EQ(PartPalette_MapWith(shifted, 3), PartType::Lever);
    EXPECT_EQ(PartPalette_MapWith(shifted, 4), PartType::Count);
    EXPECT_EQ(PartPalette_MapWith({}, (int)PartType::Chest), PartType::Chest); // no palette: identity
    EXPECT_FALSE(PartPalette_Parse("camera 1 2 3", shifted));
}

TEST(PlotsNewParts, SaveNamesRoundTrip) {
    EXPECT_EQ((int)PartType::Board + 1, (int)PartType::LaunchPad); // (#4326) appended after
    EXPECT_EQ((int)PartType::Alternator + 1, (int)PartType::RockTug); // (#1279) appended after
    EXPECT_EQ((int)PartType::RockTug + 1, (int)PartType::AnchorStone); // (#6727)
    EXPECT_EQ((int)PartType::AnchorStone + 1, (int)PartType::StorageController); // (#3815)
    EXPECT_EQ((int)PartType::StorageTerminal + 1, (int)PartType::GlyphCrusher); // (#3794) appended after
    EXPECT_EQ((int)PartType::GlyphMover, (int)PartType::Count - 1);
    EXPECT_EQ((int)PartType::Count - (int)PartType::Slab2, 34);
    for (int t = (int)PartType::Slab2; t < (int)PartType::Count; ++t) EXPECT_EQ(PartFromSaveName(PartSaveName((PartType)t)), (PartType)t);
}
TEST(StorageParts, AppendedWithSaveNamesRoundTrip) {
    EXPECT_EQ((int)PartType::StorageController, (int)PartType::AnchorStone + 1);
    EXPECT_EQ((int)PartType::StorageDrive, (int)PartType::StorageController + 1);
    EXPECT_EQ((int)PartType::StorageInterface, (int)PartType::StorageDrive + 1);
    EXPECT_EQ((int)PartType::StorageTerminal, (int)PartType::StorageInterface + 1);
    EXPECT_EQ((int)PartType::StorageTerminal + 1, (int)PartType::GlyphCrusher); // (#3794) appended after
    const struct { PartType t; const char* save; const char* name; } rows[] = {
        { PartType::StorageController, "StorageController", "storage controller" },
        { PartType::StorageDrive, "StorageDrive", "storage drive" },
        { PartType::StorageInterface, "StorageInterface", "storage interface" },
        { PartType::StorageTerminal, "StorageTerminal", "storage terminal" } };
    for (const auto& r : rows) {
        EXPECT_STREQ(PartSaveName(r.t), r.save);
        EXPECT_EQ(PartFromSaveName(r.save), r.t);
        EXPECT_STREQ(PartName(r.t), r.name);
        EXPECT_TRUE(IsMachine(r.t));
        if (r.t == PartType::StorageController) EXPECT_STREQ(PartMachineName(r.t), "storage_controller");
        else EXPECT_EQ(PartMachineName(r.t), nullptr);
        std::vector<std::pair<Int3, CellShape>> cells;
        PartCells(r.t, cells);
        ASSERT_EQ(cells.size(), 1u);
        EXPECT_TRUE(cells[0].second.full);
    }
}
TEST(PlotsNewParts, NewShapes) {
    EXPECT_TRUE(IsShape(PartType::Slab2)); EXPECT_TRUE(IsShape(PartType::Stair));
    EXPECT_TRUE(IsShape(PartType::SlopeLow));
    EXPECT_TRUE(IsShape(PartType::Brace));
    EXPECT_TRUE(IsShape(PartType::Board));
    EXPECT_FALSE(IsShape(PartType::Arch)); EXPECT_FALSE(IsShape(PartType::DecorTall));
    EXPECT_EQ(kShapeCount, 19);
    EXPECT_EQ(kShapes[kShapeCount - 1], PartType::ValleyRoof); // (#3727)
    EXPECT_TRUE(IsShape(PartType::ValleyRoof));
    EXPECT_TRUE(IsShape(kShapes[kShapeCount - 1]));
}

// (#3244 E1) The new parts' cells: PartCells is file-local, so they are reached through a part's footprint.
TEST(PlotsNewParts, BigShapeCells) {
    std::vector<std::pair<Int3, CellShape>> cells;
    auto cellsOf = [&](PartType t) { // the part's cells, unrotated (orientation 0)
        Plot::Footprint(Part{ t, { 0, 0, 0 }, 0, 0 }, cells);
        return cells;
    };

    // 1. Slab2: 2 x 2 cells, each the lower half
    cells = cellsOf(PartType::Slab2);
    ASSERT_EQ(cells.size(), 4u);

    // 2. Slope: one cell, its cut plane
    cells = cellsOf(PartType::Slope);
    ASSERT_EQ(cells.size(), 1u);
    const CellShape slopePlane = cells[0].second;

    // 3. Slope2: the 2 x 2 x 2 wedge minus the top back cell: 2 full, 4 cut on Slope's plane
    cells = cellsOf(PartType::Slope2);
    ASSERT_EQ(cells.size(), 6u);
    int full = 0, cut = 0;
    for (const auto& c : cells) {
        if (c.second.full) ++full;
        else ++cut;
    }
    EXPECT_EQ(full, 2);
    EXPECT_EQ(cut, 4);
    for (const auto& c : cells) {
        if (c.second.full) continue;
        EXPECT_EQ(c.second.planes, 1) << "cell (" << c.first.x << ", " << c.first.y << ", " << c.first.z << ")";
        EXPECT_FLOAT_EQ(c.second.d[0], 1.0f) << "cell (" << c.first.x << ", " << c.first.y << ", " << c.first.z << ")";
        EXPECT_FLOAT_EQ(c.second.n[0].x, slopePlane.n[0].x) << "cell (" << c.first.x << ", " << c.first.y << ", " << c.first.z << ")";
        EXPECT_EQ(c.second.n[0].y, 1) << "cell (" << c.first.x << ", " << c.first.y << ", " << c.first.z << ")";
        EXPECT_EQ(c.second.n[0].z, 1) << "cell (" << c.first.x << ", " << c.first.y << ", " << c.first.z << ")";
    }

    // 4. Sizes
    EXPECT_EQ(cellsOf(PartType::Stair).size(), 6u);
    EXPECT_EQ(cellsOf(PartType::Arch).size(), 2u);
    EXPECT_EQ(cellsOf(PartType::Column).size(), 8u);
    EXPECT_EQ(cellsOf(PartType::Decor).size(), 8u);
    EXPECT_EQ(cellsOf(PartType::DecorTall).size(), 16u);
}

// (#3244 R4) SlopeLow: the 2 wide x 2 high x 4 long roof wedge, 12 cells.
TEST(PlotsNewParts, SlopeLowCells) {
    std::vector<std::pair<Int3, CellShape>> cells;
    auto cellsOf = [&](PartType t) { // the part's cells, unrotated (orientation 0)
        Plot::Footprint(Part{ t, { 0, 0, 0 }, 0, 0 }, cells);
        return cells;
    };

    cells = cellsOf(PartType::SlopeLow);
    ASSERT_EQ(cells.size(), 12u);
    int full = 0, cut = 0;
    for (const auto& c : cells) {
        if (c.second.full) ++full;
        else ++cut;
    }
    EXPECT_EQ(full, 4);
    EXPECT_EQ(cut, 8);
    int maxY = 0, maxZ = 0;
    for (const auto& c : cells) {
        EXPECT_TRUE(c.first.x == 0 || c.first.x == 1) << "cell (" << c.first.x << ", " << c.first.y << ", " << c.first.z << ")";
        maxY = std::max(maxY, c.first.y);
        maxZ = std::max(maxZ, c.first.z);
    }
    EXPECT_EQ(maxY, 1);
    EXPECT_EQ(maxZ, 1);
    EXPECT_EQ(PartCostCount(PartType::SlopeLow), 6);
}

// (#3244 P4) Brace: the diagonal board in the 2 x 2 x 1 box, 4 cells on the |Y - X| <= 0.5 strip.
TEST(PlotsNewParts, BraceCells) {
    std::vector<std::pair<Int3, CellShape>> cells;
    auto cellsOf = [&](PartType t) { // the part's cells, unrotated (orientation 0)
        Plot::Footprint(Part{ t, { 0, 0, 0 }, 0, 0 }, cells);
        return cells;
    };

    cells = cellsOf(PartType::Brace);
    ASSERT_EQ(cells.size(), 4u);
    int full = 0, twoPlanes = 0, onePlane = 0;
    int maxX = 0, maxY = 0;
    for (const auto& c : cells) {
        if (c.second.full) ++full;
        if (c.second.planes == 2) ++twoPlanes;
        if (c.second.planes == 1) ++onePlane;
        EXPECT_EQ(c.first.z, 0) << "cell (" << c.first.x << ", " << c.first.y << ", " << c.first.z << ")";
        maxX = std::max(maxX, c.first.x);
        maxY = std::max(maxY, c.first.y);
    }
    EXPECT_EQ(full, 0);
    EXPECT_EQ(twoPlanes, 2);
    EXPECT_EQ(onePlane, 2);
    EXPECT_EQ(maxX, 1);
    EXPECT_EQ(maxY, 1);
    EXPECT_EQ(PartCostCount(PartType::Brace), 1);
}

// (#3244) Board: one cell, a 1/8-cell-thick board on the x=0 face; turned so its +x is world +y it still fills one cell.
TEST(PlotsNewParts, BoardCells) {
    std::vector<std::pair<Int3, CellShape>> cells;
    auto cellsOf = [&](PartType t) { // the part's cells, unrotated (orientation 0)
        Plot::Footprint(Part{ t, { 0, 0, 0 }, 0, 0 }, cells);
        return cells;
    };

    cells = cellsOf(PartType::Board);
    ASSERT_EQ(cells.size(), 1u);
    EXPECT_EQ(cells[0].first.x, 0);
    EXPECT_EQ(cells[0].first.y, 0);
    EXPECT_EQ(cells[0].first.z, 0);
    EXPECT_FALSE(cells[0].second.full);
    EXPECT_EQ(cells[0].second.planes, 1);
    EXPECT_EQ(cells[0].second.n[0].x, 1);
    EXPECT_EQ(cells[0].second.n[0].y, 0);
    EXPECT_EQ(cells[0].second.n[0].z, 0);
    EXPECT_FLOAT_EQ(cells[0].second.d[0], 0.125f);
    EXPECT_EQ(PartCostCount(PartType::Board), 1);

    // The orientation whose local +x is world +y: the board lies flat on the y face, still one cell at the origin.
    int o = -1;
    for (int i = 0; i < 24; ++i) {
        const int* m = Orientation(i);
        if (m[0] == 0 && m[3] == 1 && m[6] == 0) { o = i; break; }
    }
    ASSERT_GE(o, 0);
    cells.clear();
    Plot::Footprint(Part{ PartType::Board, { 0, 0, 0 }, (uint8_t)o, 0 }, cells);
    ASSERT_EQ(cells.size(), 1u);
    EXPECT_EQ(cells[0].second.n[0].x, 0);
    EXPECT_EQ(cells[0].second.n[0].y, 1);
    EXPECT_EQ(cells[0].second.n[0].z, 0);
}

// (#3244 E3) The 11 new part types' costs: guessed counts, Pane2 the glass item, the rest stone brick.
TEST(PlotsNewParts, Costs) {
    // 1. PartCostCount
    EXPECT_EQ(PartCostCount(PartType::Slab2), 2);
    EXPECT_EQ(PartCostCount(PartType::Slope2), 4);
    EXPECT_EQ(PartCostCount(PartType::Corner2), 3);
    EXPECT_EQ(PartCostCount(PartType::Pane2), 1);
    EXPECT_EQ(PartCostCount(PartType::Panel2), 2);
    EXPECT_EQ(PartCostCount(PartType::Stair), 4);
    EXPECT_EQ(PartCostCount(PartType::Arch), 2);
    EXPECT_EQ(PartCostCount(PartType::Column), 4);
    EXPECT_EQ(PartCostCount(PartType::WindowFrame), 2);
    EXPECT_EQ(PartCostCount(PartType::Decor), 1);
    EXPECT_EQ(PartCostCount(PartType::DecorTall), 1);

    // 2. PartCostItem
    EXPECT_STREQ(PartCostItem(PartType::Pane2), "glass");
    EXPECT_STREQ(PartCostItem(PartType::Arch), "stone_brick");

    // 3. PartItem: Column from its material (2 = iron_plate); Decor from the catalog (0 = oak_planks, 8 = iron_plate)
    EXPECT_STREQ(PartItem(Part{ PartType::Column, { 0, 0, 0 }, (uint8_t)0, 2 }), "iron_plate");
    EXPECT_STREQ(PartItem(Part{ PartType::Decor, { 0, 0, 0 }, (uint8_t)0, 0 }), "oak_planks");
    EXPECT_STREQ(PartItem(Part{ PartType::DecorTall, { 0, 0, 0 }, (uint8_t)0, 8 }), "iron_plate");
    EXPECT_STREQ(PartItem(Part{ PartType::Decor, { 0, 0, 0 }, (uint8_t)0, 200 }), "stone_brick"); // out of range
}

// (#3244 E3) The five non-shape types draw as their material, not as machine parts.
TEST(PlotsNewParts, DecorPattern) {
    const auto pat = [](PartType t, int material) { return PartPatternOf(Part{ t, { 0, 0, 0 }, (uint8_t)0, (uint8_t)material }); };
    EXPECT_EQ(pat(PartType::Arch, 6), PatPlanks);        // kBuildMaterials[6] = oak_planks
    EXPECT_EQ(pat(PartType::WindowFrame, 3), PatGlass); // glass
    EXPECT_EQ(pat(PartType::Decor, 0), PatPlanks);      // catalog index 0 = table = oak_planks
    EXPECT_EQ(pat(PartType::DecorTall, 8), PatMetal);   // catalog index 8 = cargo_container = iron_plate
    EXPECT_EQ(pat(PartType::Decor, 200), PatConcrete);  // out of range: no entry to read
    for (PartType t : { PartType::Arch, PartType::Column, PartType::WindowFrame, PartType::Decor, PartType::DecorTall })
        EXPECT_NE(pat(t, 0), PatMachine) << "type " << (int)t;
}

TEST(AnchorStone, PartAndSaveName) {
    EXPECT_STREQ(PartSaveName(PartType::AnchorStone), "AnchorStone");
    EXPECT_EQ(PartFromSaveName("AnchorStone"), PartType::AnchorStone);
    EXPECT_STREQ(PartName(PartType::AnchorStone), "anchor stone");
    EXPECT_STREQ(PartCostItem(PartType::AnchorStone), "anchor_stone");
    EXPECT_EQ(PartS0Water(PartType::AnchorStone), S0Water::AsBefore);
    EXPECT_FALSE(IsMachine(PartType::AnchorStone));
}

TEST(GlyphCrusher, PartAndData) { // (#3794)
    EXPECT_EQ((int)PartType::GlyphCrusher, (int)PartType::StorageTerminal + 1);
    EXPECT_STREQ(PartSaveName(PartType::GlyphCrusher), "GlyphCrusher");
    EXPECT_EQ(PartFromSaveName("GlyphCrusher"), PartType::GlyphCrusher);
    EXPECT_STREQ(PartName(PartType::GlyphCrusher), "glyph crusher");
    EXPECT_STREQ(PartMachineName(PartType::GlyphCrusher), "glyph_crusher");
    EXPECT_STREQ(PartCostItem(PartType::GlyphCrusher), "glyph_crusher");
    EXPECT_EQ(PartS0Water(PartType::GlyphCrusher), S0Water::Wall);
    EXPECT_TRUE(IsMachine(PartType::GlyphCrusher));
    // A fresh DB: loadExtra on the shared one would add magic recipes to other tests' counts.
    ItemDB db;
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    ASSERT_TRUE(db.loadExtra("resources/data/magic_items.txt"));
    int crushers = 0;
    for (const Recipe& r : db.recipes()) {
        if (r.output != "glyph_crusher") continue;
        ++crushers;
        for (const auto& in : r.inputs)
            EXPECT_TRUE(in.first == "stone" || in.first == "quartz" || in.first == "oak_planks" || in.first == "resonant_crystal")
                << "unexpected input " << in.first;
    }
    EXPECT_EQ(crushers, 0) << "glyph_crusher recipe hidden until the crusher does a job (#3794)";
    const auto splitPipe = [](const std::string& line) {
        std::vector<std::string> cols; std::stringstream ss(line); std::string c;
        while (std::getline(ss, c, '|')) { const auto a = c.find_first_not_of(" \t\r"); const auto b = c.find_last_not_of(" \t\r"); cols.push_back(a == std::string::npos ? "" : c.substr(a, b - a + 1)); }
        return cols;
    };
    bool foundMachine = false;
    std::ifstream machines("resources/data/machines.txt");
    ASSERT_TRUE(machines.good());
    for (std::string line; std::getline(machines, line);) {
        if (line.empty() || line[0] == '#') continue;
        const auto cols = splitPipe(line);
        if (cols.empty() || cols[0] != "glyph_crusher") continue;
        foundMachine = true;
        ASSERT_GE(cols.size(), 4u);
        EXPECT_EQ(cols[1], "0"); // volts
        EXPECT_EQ(cols[2], "none"); // power
        EXPECT_EQ(cols[3], "0"); // EU
    }
    EXPECT_TRUE(foundMachine) << "no glyph_crusher row in machines.txt";
    std::vector<int> materials;
    std::ifstream works("resources/data/glyph_works.txt");
    ASSERT_TRUE(works.good());
    for (std::string line; std::getline(works, line);) {
        if (line.empty() || line[0] == '#') continue;
        const auto cols = splitPipe(line);
        ASSERT_EQ(cols.size(), 4u) << line;
        if (cols[0] != "glyph_crusher") continue; // later chunks append other machines
        const int mana = std::stoi(cols[3]);
        EXPECT_GT(mana, 0) << line;
        materials.push_back(std::stoi(cols[2]));
    }
    std::sort(materials.begin(), materials.end());
    EXPECT_EQ(materials, (std::vector<int>{ 0, 1, 2 }));
}

TEST(GlyphMover, PartAndData) { // (#3794)
    EXPECT_STREQ(PartSaveName(PartType::GlyphMover), "GlyphMover");
    EXPECT_EQ(PartFromSaveName("GlyphMover"), PartType::GlyphMover);
    EXPECT_STREQ(PartName(PartType::GlyphMover), "glyph mover");
    EXPECT_STREQ(PartMachineName(PartType::GlyphMover), "glyph_mover");
    EXPECT_STREQ(PartCostItem(PartType::GlyphMover), "glyph_mover");
    EXPECT_EQ(PartS0Water(PartType::GlyphMover), S0Water::Wall);
    EXPECT_TRUE(IsMachine(PartType::GlyphMover));
    // A fresh DB: loadExtra on the shared one would add magic recipes to other tests' counts.
    ItemDB db;
    ASSERT_TRUE(db.load("resources/data/items.txt", "resources/data/recipes.txt"));
    ASSERT_TRUE(db.loadExtra("resources/data/magic_items.txt"));
    int movers = 0;
    for (const Recipe& r : db.recipes()) {
        if (r.output != "glyph_mover") continue;
        ++movers;
        for (const auto& in : r.inputs)
            EXPECT_TRUE(in.first == "stone" || in.first == "quartz" || in.first == "oak_planks" || in.first == "resonant_crystal")
                << "unexpected input " << in.first;
    }
    EXPECT_EQ(movers, 0) << "glyph_mover recipe hidden until the mover does a job (#3794)";
    const auto splitPipe = [](const std::string& line) {
        std::vector<std::string> cols; std::stringstream ss(line); std::string c;
        while (std::getline(ss, c, '|')) { const auto a = c.find_first_not_of(" \t\r"); const auto b = c.find_last_not_of(" \t\r"); cols.push_back(a == std::string::npos ? "" : c.substr(a, b - a + 1)); }
        return cols;
    };
    bool foundMachine = false;
    std::ifstream machines("resources/data/machines.txt");
    ASSERT_TRUE(machines.good());
    for (std::string line; std::getline(machines, line);) {
        if (line.empty() || line[0] == '#') continue;
        const auto cols = splitPipe(line);
        if (cols.empty() || cols[0] != "glyph_mover") continue;
        foundMachine = true;
        ASSERT_GE(cols.size(), 4u);
        EXPECT_EQ(cols[1], "0"); // volts
        EXPECT_EQ(cols[2], "none"); // power
        EXPECT_EQ(cols[3], "0"); // EU
    }
    EXPECT_TRUE(foundMachine) << "no glyph_mover row in machines.txt";
    std::vector<int> materials;
    std::ifstream works("resources/data/glyph_works.txt");
    ASSERT_TRUE(works.good());
    for (std::string line; std::getline(works, line);) {
        if (line.empty() || line[0] == '#') continue;
        const auto cols = splitPipe(line);
        ASSERT_EQ(cols.size(), 4u) << line;
        if (cols[0] != "glyph_mover") continue; // later chunks append other machines
        const int mana = std::stoi(cols[3]);
        EXPECT_GT(mana, 0) << line;
        materials.push_back(std::stoi(cols[2]));
    }
    std::sort(materials.begin(), materials.end());
    EXPECT_EQ(materials, (std::vector<int>{ 0, 1, 2 }));
}

// ---- Fuzz (#3526): a damaged plots block loads or is refused; it never crashes, hangs or asks for 64 MB at once ----
#include "fuzz_util.h"
TEST(FuzzSaves, PlotSetLoad) {
    const std::string seeds[2] = {
        "plots7 2\nplot 1 -51872.7500 28941.1387 -8817.6279 3 0.0\n9 0 0 0 0 0\n14 4 0 0 0 0\n4 0 2 0 1 1\nwear 1 0.50 0 0.25\nformed 1 0\nbelts 1\nrun 1 belt basic 1 2 0 0 0 16 0 0\n"
        "plot 2 10.0 60000.0 5.0 2 0.5\n-1\n0 1 1 1 0 0\nwear 0 0.00\nformed 0\nbelts 0\n",
        "plots5 1\nplot 1 -51872.7500 28941.1387 -8817.6279 2 0.0\n9 0 0 0 0 0\n14 4 0 0 0 0\nwear 0 0.00\n" };
    const std::string dir = UnitTest::ScratchDir();
    Fuzz::RunFile("PlotSet::load", dir, 3000, 35263, (size_t)64 << 20,
        [&](std::mt19937& rng) { return Fuzz::MutateText(seeds[rng() % 2], rng); },
        [&](const std::string& path) {
            FILE* f = fopen(path.c_str(), "r");
            if (!f) return;
            struct Close { FILE* f; ~Close() { fclose(f); } } closer{ f };
            PlotSet set;
            if (!set.load(f)) return;
            if (FILE* out = fopen((dir + "/out.txt").c_str(), "w")) { Close c2{ out }; set.save(out); } // what loaded can be written
        });
}

// (#3552) A cell at the int limits in a save is dropped at the reader; a part keeps its slot so later indices do not shift.
TEST(PlotSetSave, LoadDropsCellsAtIntLimits) {
    MicroCell bit;
    bit.setBox(0, 0, 0, 1, 1, 1, 0);
    const std::string micro = MicroCell_Encode(bit);
    const std::string path = UnitTest::ScratchDir() + "/plots.txt";
    FILE* f = fopen(path.c_str(), "w+");
    ASSERT_NE(f, nullptr);
    fprintf(f, "plots9 1\nplot 1 0.0 60000.0 0.0 3 0.0\n0 0 0 2147483646 0 0\n0 -2147483648 0 0 0 0\n0 1 2 3 0 0\n"
               "wear 0 0.00\nformed 0\nbelts 0\nmicro 2\n2147483647 0 0 %s\n4 5 6 %s\n", micro.c_str(), micro.c_str());
    rewind(f);
    PlotSet set;
    const bool ok = set.load(f);
    fclose(f);
    ASSERT_TRUE(ok);
    ASSERT_EQ(set.plots.size(), 1u);
    const Plot& p = *set.plots[0];
    ASSERT_EQ(p.parts.size(), 3u);
    EXPECT_EQ(p.parts[0].type, PartType::Count);
    EXPECT_EQ(p.parts[1].type, PartType::Count);
    EXPECT_EQ(p.partAt({ 1, 2, 3 }), 2);
    EXPECT_EQ(p.micro.size(), 1u);
    EXPECT_EQ(p.micro.count({ 4, 5, 6 }), 1u);
}

TEST(PartPiston, PistonHasItemAndRecipe) {
    EXPECT_STREQ(PartSaveName(PartType::Piston), "Piston");
    EXPECT_EQ(PartFromSaveName("Piston"), PartType::Piston);
    UnitTest::EnsureItemDB();
    EXPECT_NE(itemDB.find("piston"), nullptr) << "no item piston";
    bool rec = false;
    for (const Recipe& r : itemDB.recipes()) rec |= (r.output == "piston");
    EXPECT_TRUE(rec) << "no recipe piston";
}

TEST(PartBearing, AppendedWithSaveNameItemRecipeAndOneCell) {
    EXPECT_STREQ(PartSaveName(PartType::Bearing), "Bearing");
    EXPECT_EQ(PartFromSaveName("Bearing"), PartType::Bearing);
    EXPECT_STREQ(PartCostItem(PartType::Bearing), "bearing");
    EXPECT_TRUE(IsContraptionDrive(PartType::Bearing));
    UnitTest::EnsureItemDB();
    EXPECT_NE(itemDB.find("bearing"), nullptr) << "no item bearing";
    bool rec = false;
    for (const Recipe& r : itemDB.recipes()) rec |= (r.output == "bearing");
    EXPECT_TRUE(rec) << "no recipe bearing";
    std::vector<std::pair<Int3, CellShape>> cells;
    PartCells(PartType::Bearing, cells); // static in this file
    ASSERT_EQ(cells.size(), 1u);
    EXPECT_TRUE(cells[0].second.full);
}

TEST(PartGantry, AppendedWithSaveNamesItemsAndRecipes) {
    EXPECT_EQ((int)PartType::GantryShaft, (int)PartType::Bearing + 1); // (#3839)
    EXPECT_TRUE(IsContraptionDrive(PartType::GantryCarriage));
    EXPECT_TRUE(IsRotationPart(PartType::GantryShaft));
    UnitTest::EnsureItemDB();
    struct Row { PartType t; const char* save; const char* item; bool full; } rows[] = {
        { PartType::GantryShaft, "GantryShaft", "gantry_shaft", false }, { PartType::GantryCarriage, "GantryCarriage", "gantry_carriage", true } };
    for (const Row& r : rows) {
        EXPECT_EQ(PartFromSaveName(r.save), r.t) << r.save;
        EXPECT_STREQ(PartCostItem(r.t), r.item);
        EXPECT_NE(itemDB.find(r.item), nullptr) << "no item " << r.item;
        bool rec = false;
        for (const Recipe& rc : itemDB.recipes()) rec |= (rc.output == r.item);
        EXPECT_TRUE(rec) << "no recipe " << r.item;
        std::vector<std::pair<Int3, CellShape>> cells;
        PartCells(r.t, cells); // static in this file
        ASSERT_EQ(cells.size(), 1u);
        EXPECT_EQ(cells[0].second.full, r.full) << "a load walks into a carriage, never into its rail: " << r.save;
    }
}

TEST(PartLaunchPad, AppendedWithSaveNameItemRecipeAndOneCell) {
    EXPECT_EQ((int)PartType::TreeFarm, (int)PartType::DockingPort + 1); // (#4325)
    EXPECT_EQ((int)PartType::Bearing, (int)PartType::TreeFarm + 1); // (#3839)
    EXPECT_EQ((int)PartType::RockTug, (int)PartType::Alternator + 1); // (#5966, #1279)
    EXPECT_EQ((int)PartType::RockTug + 1, (int)PartType::AnchorStone); // (#6727)
    EXPECT_EQ((int)PartType::StorageTerminal + 1, (int)PartType::GlyphCrusher); // (#3794) appended after
    EXPECT_EQ((int)PartType::GlyphMover, (int)PartType::Count - 1);
    EXPECT_STREQ(PartSaveName(PartType::LaunchPad), "LaunchPad");
    EXPECT_EQ(PartFromSaveName("LaunchPad"), PartType::LaunchPad);
    EXPECT_STREQ(PartCostItem(PartType::LaunchPad), "launch_pad");
    UnitTest::EnsureItemDB();
    EXPECT_NE(itemDB.find("launch_pad"), nullptr) << "no item launch_pad";
    bool rec = false;
    for (const Recipe& r : itemDB.recipes()) rec |= (r.output == "launch_pad");
    EXPECT_TRUE(rec) << "no recipe launch_pad";
    std::vector<std::pair<Int3, CellShape>> cells;
    PartCells(PartType::LaunchPad, cells); // static in this file
    ASSERT_EQ(cells.size(), 1u);
}

TEST(StationParts, HabitatStoragePowerDockingPortRegistered) {
    UnitTest::EnsureItemDB();
    struct Row { PartType t; const char* save; const char* item; } rows[] = {
        { PartType::StationHabitat, "StationHabitat", "station_habitat" }, { PartType::StationStorage, "StationStorage", "station_storage" },
        { PartType::StationPower, "StationPower", "station_power" }, { PartType::DockingPort, "DockingPort", "docking_port" } };
    for (const Row& r : rows) {
        EXPECT_EQ(PartFromSaveName(r.save), r.t) << r.save;
        EXPECT_STREQ(PartSaveName(r.t), r.save);
        EXPECT_STREQ(PartCostItem(r.t), r.item);
        EXPECT_NE(itemDB.find(r.item), nullptr) << "no item " << r.item;
        bool rec = false;
        for (const Recipe& rc : itemDB.recipes()) rec |= (rc.output == r.item);
        EXPECT_TRUE(rec) << "no recipe " << r.item;
        Plot pl;
        const int i = pl.place({ r.t, { 0, 0, 0 }, 0, 0 });
        EXPECT_GE(i, 0) << r.save;
    }
}
TEST(StationParts, DockingPortSocketBitSurvivesPlace) {
    Plot pl;
    const int open = pl.place({ PartType::DockingPort, { 0, 0, 0 }, 0, 1 });
    const int capped = pl.place({ PartType::DockingPort, { 4, 0, 0 }, 0, 0 });
    ASSERT_GE(open, 0);
    ASSERT_GE(capped, 0);
    EXPECT_EQ(pl.parts[open].material & 1, 1);
    EXPECT_EQ(pl.parts[capped].material & 1, 0);
}

TEST(PartFurniture, AppendedWithNamesCostsAndOneCell) {
    EXPECT_EQ((int)PartType::ValleyRoof, (int)PartType::Seat + 1); // (#3727)
    EXPECT_EQ((int)PartType::TreeFarm, (int)PartType::DockingPort + 1); // (#4325)
    EXPECT_EQ((int)PartType::Bearing, (int)PartType::TreeFarm + 1); // (#3839)
    EXPECT_EQ((int)PartType::RockTug, (int)PartType::Alternator + 1); // (#5966, #1279)
    EXPECT_EQ((int)PartType::RockTug + 1, (int)PartType::AnchorStone); // (#6727)
    EXPECT_EQ((int)PartType::StorageTerminal + 1, (int)PartType::GlyphCrusher); // (#3794) appended after
    EXPECT_EQ((int)PartType::GlyphMover, (int)PartType::Count - 1);
    EXPECT_EQ((int)PartType::Table, (int)PartType::Piston + 1);
    EXPECT_EQ(PartFromSaveName("Seat"), PartType::Seat);
    EXPECT_STREQ(PartCostItem(PartType::Table), "table");
    std::vector<std::pair<Int3, CellShape>> cells;
    PartCells(PartType::Shelf, cells); // static in this file
    ASSERT_EQ(cells.size(), 1u);
    EXPECT_TRUE(cells[0].second.full);
}

TEST(PartValleyRoof, UnionShapeNameAndOneCell) {
    EXPECT_STREQ(PartName(PartType::Seat), "seat");
    EXPECT_STREQ(PartName(PartType::ClaimBanner), "claim banner");
    EXPECT_STREQ(PartName(PartType::ClaimBanner2), "bronze claim banner");
    EXPECT_STREQ(PartName(PartType::ValleyRoof), "valley roof");
    std::vector<std::pair<Int3, CellShape>> cells;
    PartCells(PartType::ValleyRoof, cells); // static in this file
    ASSERT_EQ(cells.size(), 1u);
    EXPECT_TRUE(cells[0].first == (Int3{ 0, 0, 0 }));
    const CellShape& s = cells[0].second;
    EXPECT_FALSE(s.full); EXPECT_EQ(s.planes, 2); EXPECT_TRUE(s.unioned);
    EXPECT_FLOAT_EQ(s.n[0].y, 1.0f); EXPECT_FLOAT_EQ(s.n[0].z, 1.0f); EXPECT_FLOAT_EQ(s.d[0], 0.5f);
    EXPECT_FLOAT_EQ(s.n[1].y, 1.0f); EXPECT_FLOAT_EQ(s.n[1].z, -1.0f); EXPECT_FLOAT_EQ(s.d[1], -0.5f);
}

TEST(CellShapeFaces, UnionValleyEmitsBothWedgesAndTrimmedCaps) {
    CellShape s; s.full = false; s.planes = 2;
    s.n[0] = { 0, 1, 1 }; s.d[0] = 0.5f;
    s.n[1] = { 0, 1, -1 }; s.d[1] = -0.5f;
    s.unioned = true;
    std::vector<std::vector<Vector3>> polys;
    CellShapeFaces(s, polys);
    EXPECT_EQ(polys.size(), 10u); // 8 cube-face polygons + 2 caps
    float area = 0.0f; int on0 = 0, on1 = 0;
    for (const std::vector<Vector3>& poly : polys) {
        area += PolyArea(poly); // static in this file
        bool p0 = true, p1 = true;
        for (const Vector3& v : poly) {
            if (fabsf(v.y + v.z - 0.5f) > 1e-4f) p0 = false;
            if (fabsf(v.y - v.z + 0.5f) > 1e-4f) p1 = false;
        }
        if (p0) { on0++; for (const Vector3& v : poly) EXPECT_LE(v.z, 0.5f + 1e-4f); }
        if (p1) { on1++; for (const Vector3& v : poly) EXPECT_GE(v.z, 0.5f - 1e-4f); }
    }
    EXPECT_EQ(on0, 1); EXPECT_EQ(on1, 1); // one cap per plane, trimmed to its half
    EXPECT_NEAR(area, 3.9142136f, 1e-3f); // cube faces 2.5 + the two slope caps sqrt(2)
}

// (#3564) The dirty-section count a parts-scale scenario reads: every part dirties the sections of the cells it takes and
// their neighbours' (markDirty), so one part mid-section and one on a section face give two sections, both still to build.
TEST(PlotStats, DirtySectionsCount) {
    Plot p; p.east = {1,0,0}; p.up = {0,1,0}; p.north = {0,0,1};
    EXPECT_EQ(p.sectionCount(), 0);
    EXPECT_EQ(p.dirtySectionCount(), 0);
    ASSERT_GE(p.place({ PartType::Cube, { 5, 5, 5 }, 0, 0 }), 0); // the middle of section (0,0,0)
    EXPECT_EQ(p.dirtySectionCount(), 1);
    ASSERT_GE(p.place({ PartType::Cube, { 0, 5, 5 }, 0, 0 }), 0); // on the -x face: section (-1,0,0) too
    EXPECT_EQ(p.dirtySectionCount(), 2);
    EXPECT_EQ(p.sectionCount(), 2);
}

// (#3564) The one-cell dirty-section query for the parts-scale scenario: a part in section (0,0,0) leaves its face
// neighbours untouched, and a cell with no section at all reads false rather than creating one.
TEST(PlotStats, SectionDirtyAt) {
    Plot p; p.east = {1,0,0}; p.up = {0,1,0}; p.north = {0,0,1};
    EXPECT_FALSE(p.sectionDirtyAt({ 5, 5, 5 }));
    ASSERT_GE(p.place({ PartType::Cube, { 5, 5, 5 }, 0, 0 }), 0);
    EXPECT_TRUE(p.sectionDirtyAt({ 5, 5, 5 }));
    EXPECT_TRUE(p.sectionDirtyAt({ 15, 0, 0 }));   // the same section (0,0,0)
    EXPECT_FALSE(p.sectionDirtyAt({ 16, 5, 5 }));  // section (1,0,0): untouched
    EXPECT_FALSE(p.sectionDirtyAt({ -1, 5, 5 }));  // section (-1,0,0): untouched
}

TEST(PlotCull, FrustumKeepsStraddlersDropsOutside) {
    const Frustum f = Frustum::fromViewProj(MatrixOrtho(-10, 10, -10, 10, 1, 100));
    EXPECT_TRUE(PlotSphereInFrustum(&f, { 0, 0, -50 }, 1.0f));
    EXPECT_TRUE(PlotSphereInFrustum(&f, { 11, 0, -50 }, 2.0f));       // straddles the +x plane
    EXPECT_FALSE(PlotSphereInFrustum(&f, { 30, 0, -50 }, 1.0f));
    EXPECT_FALSE(PlotSphereInFrustum(&f, { 0, 0, -120 }, 1.0f));      // past the far plane
    EXPECT_TRUE(PlotSphereInFrustum(nullptr, { 1000, 0, -50 }, 1.0f)); // no frustum: never culled
}

TEST(PlotCull, PlotBoundsCoverTheCells) {
    Plot p; p.east = {1,0,0}; p.up = {0,1,0}; p.north = {0,0,1};
    Vector3 c{}; float r = 0.0f;
    EXPECT_FALSE(p.bounds(c, r)); // nothing placed: no sphere
    ASSERT_GE(p.place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    ASSERT_GE(p.place({ PartType::Cube, { 31, 15, 15 }, 0, 0 }), 0);
    ASSERT_TRUE(p.bounds(c, r));
    EXPECT_NEAR(c.x, 8.0f, 1e-3f); // cells 0..31, 0..15, 0..15 are metres 0..16, 0..8, 0..8
    EXPECT_NEAR(c.y, 4.0f, 1e-3f);
    EXPECT_NEAR(c.z, 4.0f, 1e-3f);
    EXPECT_NEAR(r, 9.798f, 1e-2f); // half of |(16,8,8)|
}

// (#3564) The per-section cell index a remesh walks: place and remove keep it in step with the cells, each dirty section
// is listed once however many cells touched it, and a full remesh lists every section the plot has.
TEST(PlotSectionIndex, FollowsPlaceAndRemove) {
    Plot p; p.east = {1,0,0}; p.up = {0,1,0}; p.north = {0,0,1};
    const int a = p.place({ PartType::Cube, { 5, 5, 5 }, 0, 0 });
    const int b = p.place({ PartType::Cube, { 6, 5, 5 }, 0, 0 });
    const int c = p.place({ PartType::Cube, { 20, 5, 5 }, 0, 0 }); // section (1,0,0)
    ASSERT_GE(a, 0); ASSERT_GE(b, 0); ASSERT_GE(c, 0);
    EXPECT_EQ(p.sectionCellCount({ 0, 0, 0 }), 2);
    EXPECT_EQ(p.sectionCellCount({ 1, 0, 0 }), 1);
    EXPECT_EQ(p.sectionCellCount({ 3, 3, 3 }), 0);
    EXPECT_EQ(p.dirtySectionCount(), 2); // each dirty section listed once, however many cells touched it
    ASSERT_TRUE(p.remove(a));
    EXPECT_EQ(p.sectionCellCount({ 0, 0, 0 }), 1);
    ASSERT_TRUE(p.remove(b));
    EXPECT_EQ(p.sectionCellCount({ 0, 0, 0 }), 0);
    EXPECT_EQ(p.sectionCellCount({ 1, 0, 0 }), 1);
    p.remeshAll();
    EXPECT_EQ(p.dirtySectionCount(), p.sectionCount());
}

// (#3564) The box stays exact under removal: the per-axis counts replace the rebuildBox walk without changing
// cellMin/cellMax, so boxOverlaps / plotFor / bounds keep answering as before.
// The comparisons wrap the Int3 in parens: without them the braces' commas would split the macro's arguments.
TEST(PlotBox, BoxTracksPlaceAndRemoveExactly) {
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 0.0f, 100.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    for (int x = 0; x < 5; ++x) ASSERT_GE(p->place(Part{ PartType::Cube, Int3{ x, 0, 0 }, 0, 0 }), 0);
    EXPECT_TRUE((p->cellMin() == (Int3{ 0, 0, 0 })));
    EXPECT_TRUE((p->cellMax() == (Int3{ 4, 0, 0 })));
    EXPECT_TRUE(p->remove(0)); // the min face goes: x's lower bound moves to 1, y/z still hold at 0
    EXPECT_TRUE((p->cellMin() == (Int3{ 1, 0, 0 })));
    EXPECT_TRUE((p->cellMax() == (Int3{ 4, 0, 0 })));
    for (int idx = 1; idx < 5; ++idx) EXPECT_TRUE(p->remove(idx)); // indices stay valid after remove
    EXPECT_TRUE((p->cellMin() == (Int3{ 1, 1, 1 }))); // empty again: the sentinel
    EXPECT_TRUE((p->cellMax() == (Int3{ 0, 0, 0 })));
    ASSERT_GE(p->place(Part{ PartType::Cube, Int3{ 2, 3, 0 }, 0, 0 }), 0); // growBox after the box went empty
    EXPECT_TRUE((p->cellMin() == (Int3{ 2, 3, 0 })));
    EXPECT_TRUE((p->cellMax() == (Int3{ 2, 3, 0 })));
}

// (#3564 B) The far snapshot's colours are the ones the near mesh bakes: a shape reads its build material's colour, the
// pattern id rides in the alpha, and the frame carries the plot's own origin in render floats.
TEST(PlotFarColor, CubeColourMatchesGetBuildMaterial) {
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 0, 100, 0 });
    ASSERT_NE(p, nullptr);
    ASSERT_GE(p->place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    std::vector<FarCell> cells; FarFrame frame;
    PlotFarSnapshot(*p, cells, frame);
    ASSERT_EQ(cells.size(), 1u);
    EXPECT_EQ(cells[0].key, (Int3{ 0, 0, 0 }));
    const Color mc = GetBuildMaterial(0).color;
    EXPECT_EQ(cells[0].color.r, mc.r);
    EXPECT_EQ(cells[0].color.g, mc.g);
    EXPECT_EQ(cells[0].color.b, mc.b);
    EXPECT_EQ(cells[0].color.a, (unsigned char)PartPatternOf(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }));
    EXPECT_FLOAT_EQ(frame.origin.x, p->origin.toFloat().x);
    EXPECT_FLOAT_EQ(frame.origin.y, p->origin.toFloat().y);
    EXPECT_FLOAT_EQ(frame.origin.z, p->origin.toFloat().z);
}

// The same for a Block shape, which buildSection scales its material colour by 0.92 (truncation) before the pattern.
TEST(PlotFarColor, BlockIsScaledPointNineTwo) {
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 0, 100, 0 });
    ASSERT_NE(p, nullptr);
    ASSERT_GE(p->place(Part{ PartType::Block, { 0, 0, 0 }, 0, 0 }), 0);
    // A Block covers the 2x2x2 cells (plots.cpp:599): only cell (0,0,0) carries the part's own colour.
    std::vector<FarCell> cells; FarFrame frame;
    PlotFarSnapshot(*p, cells, frame);
    const auto found = std::find_if(cells.begin(), cells.end(), [](const FarCell& c) { return c.key == (Int3{ 0, 0, 0 }); });
    ASSERT_NE(found, cells.end());
    const Color mc = GetBuildMaterial(0).color;
    EXPECT_EQ(found->color.r, (unsigned char)(mc.r * 0.92f));
    EXPECT_EQ(found->color.g, (unsigned char)(mc.g * 0.92f));
    EXPECT_EQ(found->color.b, (unsigned char)(mc.b * 0.92f));
    EXPECT_EQ(found->color.a, (unsigned char)PartPatternOf(Part{ PartType::Block, { 0, 0, 0 }, 0, 0 }));
}

// (#3564) The probe helper's env writes: same names and platforms as llm.cpp's SetEnv/UnsetEnv.
#include <stdlib.h>
#ifndef _WIN32
#include <unistd.h>
#endif
namespace {
void SetEnv(const std::string& name, const std::string& value) {
#ifdef _WIN32
    _putenv_s(name.c_str(), value.c_str());
#else
    setenv(name.c_str(), value.c_str(), 1);
#endif
}
void UnsetEnv(const std::string& name) {
#ifdef _WIN32
    _putenv((name + "=").c_str());
#else
    unsetenv(name.c_str());
#endif
}
} // namespace

// (#3564) PartsProbe_On() follows RAYLIBGAME_PARTS_PROBE alone: off when it is unset, on once set, off again once unset.
TEST(PlotPartsProbe, GateFollowsEnv) {
    const char* const kName = "RAYLIBGAME_PARTS_PROBE";
    UnsetEnv(kName);
    PartsProbe_Refresh(); // (#4862) the gate is cached; re-read after each env change
    EXPECT_FALSE(PartsProbe_On());
    SetEnv(kName, "1");
    PartsProbe_Refresh();
    EXPECT_TRUE(PartsProbe_On());
    UnsetEnv(kName);
    PartsProbe_Refresh();
    EXPECT_FALSE(PartsProbe_On());
}

// (#3564 B) The section-to-tile map the per-section skip reads: a section's centre (plot metres through the plot's own
// axes, added in double) lands in the far tile that holds it, negative centres floor, and an origin inside a tile moves
// the section over into the next one.
TEST(PlotFarSkip, SectionCentreMapsToItsTile) {
    Plot p; p.origin = DVec3(0, 0, 0); p.east = { 1, 0, 0 }; p.up = { 0, 1, 0 }; p.north = { 0, 0, 1 };
    EXPECT_TRUE((PlotSectionTile(p, Int3{ 0, 0, 0 }) == (Int3{ 0, 0, 0 }))) << "centre 4, 4, 4 m";
    EXPECT_TRUE((PlotSectionTile(p, Int3{ 32, 0, 0 }) == (Int3{ 2, 0, 0 }))) << "centre x = 32 * 8 + 4 = 260 m, 260 / 128 = 2.03";
    EXPECT_TRUE((PlotSectionTile(p, Int3{ -1, 0, 0 }) == (Int3{ -1, 0, 0 }))) << "centre -4 m floors to -1";
    p.origin = DVec3(128.5, 0, 0);
    EXPECT_TRUE((PlotSectionTile(p, Int3{ 0, 0, 0 }) == (Int3{ 1, 0, 0 }))) << "centre 132.5 m";
}

// (#3564 B) A section whose 8 m AABB reaches past a 128 m tile boundary registers the tile across it too: the centre alone
// leaves the neighbour's sections (baked from this plot's quads) unskipped and unregistered. Same plot as the test above.
TEST(PlotFarSkip, SectionStraddlingBoundaryRegistersBothTiles) {
    PlotSet set; // createAt gives the plot an id and the origin the far cache keys by
    Plot* q = set.createAt(1, Vector3{ 0.0f, 0.0f, 0.0f });
    ASSERT_NE(q, nullptr);
    ASSERT_GE(q->place({ PartType::Cube, { 252, 4, 4 }, 0, 0 }), 0); // one cell in section (15,0,0): the section is not empty
    std::unordered_set<Int3> tiles;
    q->farTiles(tiles);
    EXPECT_TRUE(tiles.count(Int3{ 0, 0, 0 }) != 0) << "the section's centre 124 m still lands in tile (0,0,0)";
    EXPECT_TRUE(tiles.count(Int3{ 1, 0, 0 }) != 0) << "its +x face at 128 m reaches into tile (1,0,0)";
}

// (#3564 B) farUpdate reads the set's plots through its own id -> Plot map: 2000 plots cost 0 byId scans per frame, where
// the linear scan cost one per plot (~2000) - the O(plots^2) the parts-scale scenario pays.
TEST(PlotStats, FarUpdateMakesNoByIdCalls) {
    Planetoid body("far-update-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    RenderContext ctx;
    ctx.renderOrigin = DVec3{ 0.0, 0.0, 0.0 };
    PlotSet plots;
    for (int i = 0; i < 2000; ++i) {
        Plot* pl = plots.createAt((uint32_t)(i + 1), Vector3{ 1000.0f + 20.0f * i, 0.0f, 0.0f });
        ASSERT_NE(pl, nullptr);
        ASSERT_GE(pl->place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0); // a section of cells, so the plot registers tiles
    }
    const long before = Plot_Stats().byIdCalls;
    plots.farUpdate(body, ctx);
    EXPECT_EQ(Plot_Stats().byIdCalls, before);
}

// (#5690) A spent budget still builds one section a call, the nearest to the eye first; the rest stay dirty. The
// sections are emptied first, so no mesh is uploaded (no GL here).
TEST(PlotMeshBudget, OneSectionACallNearestFirst) {
    setenv("RAYLIBGAME_SECTION_JOBS", "0", 1);
    Planetoid body("mesh-budget-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    PlotSet plots;
    Plot* p = plots.createAt(1u, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    const Int3 near = { 5, 5, 5 }, far = { 5 + 10 * kSectionCells, 5, 5 };
    const int a = p->place({ PartType::Cube, far, 0, 0 }), b = p->place({ PartType::Cube, near, 0, 0 });
    ASSERT_TRUE(p->remove(a));
    ASSERT_TRUE(p->remove(b));
    ASSERT_EQ(p->dirtySectionCount(), 2);
    const DVec3 origin{ 0.0, 0.0, 0.0 };
    const Vector3 eye = Vector3Transform(PlotSectionCentre(SectionOf(near)), p->cellModel(body, origin));
    plots.meshDirty(body, origin, eye, 0.0);
    EXPECT_EQ(p->dirtySectionCount(), 1);
    EXPECT_FALSE(p->sectionDirtyAt(near));
    EXPECT_TRUE(p->sectionDirtyAt(far));
    plots.meshDirty(body, origin, eye, 0.0);
    EXPECT_EQ(p->dirtySectionCount(), 0);
    unsetenv("RAYLIBGAME_SECTION_JOBS");
}

// (#6693) First builds are capped per call, nearest first; remeshes are not capped.
TEST(PlotMeshBudget, FirstBuildsCappedPerCallNearestFirst) {
    setenv("RAYLIBGAME_SECTION_JOBS", "0", 1);
    Planetoid body("mesh-budget-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    PlotSet plots;
    Plot* p = plots.createAt(1u, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    for (int i = 0; i < 8; ++i) {
        const int id = p->place({ PartType::Cube, { 5 + i * kSectionCells, 5, 5 }, 0, 0 });
        ASSERT_GE(id, 0);
        ASSERT_TRUE(p->remove(id));
    }
    ASSERT_EQ(p->dirtySectionCount(), 8);
    const DVec3 origin{ 0.0, 0.0, 0.0 };
    const Vector3 eye = Vector3Transform(PlotSectionCentre(SectionOf({ 5, 5, 5 })), p->cellModel(body, origin));
    plots.meshDirty(body, origin, eye, 1e9);
    EXPECT_EQ(p->dirtySectionCount(), 8 - 4);
    for (int i = 0; i < 4; ++i) EXPECT_FALSE(p->sectionDirtyAt({ 5 + i * kSectionCells, 5, 5 }));
    EXPECT_TRUE(p->sectionDirtyAt({ 5 + 4 * kSectionCells, 5, 5 }));
    EXPECT_TRUE(p->sectionDirtyAt({ 5 + 7 * kSectionCells, 5, 5 }));
    plots.meshDirty(body, origin, eye, 1e9);
    EXPECT_EQ(p->dirtySectionCount(), 0);
    unsetenv("RAYLIBGAME_SECTION_JOBS");
}

// (#5690) An art swap dirties only the sections holding a part whose answer changed.
TEST(PlotMeshBudget, RemeshWhereDirtiesOnlyMatchingSections) {
    setenv("RAYLIBGAME_SECTION_JOBS", "0", 1);
    Planetoid body("remesh-where-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    PlotSet plots;
    Plot* p = plots.createAt(1u, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    const Int3 cube = { 5, 5, 5 }, chest = { 5 + 10 * kSectionCells, 5, 5 };
    ASSERT_GE(p->place({ PartType::Cube, cube, 0, 0 }), 0);
    ASSERT_GE(p->place({ PartType::Chest, chest, 0, 0 }), 0);
    auto* const hook = gPartArtModelOf;
    gPartArtModelOf = [](const Part&) { return true; }; // every part drawn by a model: empty meshes, no GL upload
    plots.meshDirty(body, DVec3{ 0.0, 0.0, 0.0 }, Vector3{}, 1e9);
    gPartArtModelOf = hook;
    ASSERT_EQ(p->dirtySectionCount(), 0);
    p->remeshWhere([](const Part& q) { return q.type == PartType::Chest; });
    EXPECT_EQ(p->dirtySectionCount(), 1);
    EXPECT_TRUE(p->sectionDirtyAt(chest));
    EXPECT_FALSE(p->sectionDirtyAt(cube));
    unsetenv("RAYLIBGAME_SECTION_JOBS");
}

// (#5870) A PlotSet made where a destroyed one was (a world load) must not draw the dead set's far cache: PlotSetFarDepth
// runs before the new set's first farUpdate. The memory is reused on purpose; game_tests_san reports a stale read.
TEST(PlotFarLifetime, ANewSetAtADeadSetsAddressHasNoFarCache) {
    Planetoid body("far-lifetime-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    Material depth{};
    RenderContext ctx;
    ctx.renderOrigin = DVec3{ 0.0, 0.0, 0.0 };
    ctx.depthMaterial = &depth;
    alignas(PlotSet) unsigned char mem[sizeof(PlotSet)];
    PlotSet* first = new (mem) PlotSet;
    first->farUpdate(body, ctx); // no plots: makes the cache, starts no job that would keep it alive
    first->~PlotSet();
    PlotSet* second = new (mem) PlotSet;
    const long before = Plot_Stats().depthDraws;
    PlotSetFarDepth(*second, body, ctx);
    EXPECT_EQ(Plot_Stats().depthDraws, before);
    second->~PlotSet();
}

// (#5601) A released plot (adopted by another set under a new id) must leave this set's far cache: no state, no bake.
TEST(PlotFarRelease, ReleasedPlotLeavesTheFarCache) {
    Planetoid body("far-release-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    RenderContext ctx;
    ctx.renderOrigin = DVec3{ 0.0, 0.0, 0.0 };
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    ASSERT_GE(p->place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    const uint32_t id = p->id;
    const Int3 tile = FarTileOfD(p->origin);
    set.farUpdate(body, ctx); // syncs the plot into the set's far cache
    ASSERT_NE(set.farCache(), nullptr);
    ASSERT_NE(set.farCache()->plotState(id), nullptr);
    FarMeshData before;
    set.farCache()->bakeTile(tile, before);
    EXPECT_FALSE(before.pos.empty());
    std::unique_ptr<Plot> released = set.release(p);
    ASSERT_NE(released, nullptr);
    ASSERT_NE(set.farPending(), nullptr);
    EXPECT_TRUE(set.farPending()->count(tile) > 0); // (#5601) the tile is queued for re-bake, so farUpdate unloads the drawn mesh
    EXPECT_EQ(set.farCache()->plotState(id), nullptr);
    FarMeshData after;
    set.farCache()->bakeTile(tile, after);
    EXPECT_TRUE(after.pos.empty());
}

TEST(PlotFarRelease, MovedPlotLeavesTheSourceFarCache) {
    Planetoid body("far-move-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    RenderContext ctx;
    ctx.renderOrigin = DVec3{ 0.0, 0.0, 0.0 };
    PlotSet source, dest;
    Plot* p = source.createAt(1, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    ASSERT_GE(p->place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    const uint32_t id = p->id;
    const Int3 tile = FarTileOfD(p->origin);
    source.farUpdate(body, ctx);
    ASSERT_NE(source.farCache()->plotState(id), nullptr);
    Plot* moved = dest.adopt(source.release(p));
    ASSERT_NE(moved, nullptr);
    EXPECT_EQ(source.farCache()->plotState(id), nullptr);
    FarMeshData after;
    source.farCache()->bakeTile(tile, after);
    EXPECT_TRUE(after.pos.empty());
    ASSERT_NE(source.farPending(), nullptr);
    EXPECT_GT(source.farPending()->count(tile), 0u);
    dest.farUpdate(body, ctx);
    ASSERT_NE(dest.farCache()->plotState(moved->id), nullptr);
    FarMeshData destData;
    dest.farCache()->bakeTile(tile, destData);
    EXPECT_FALSE(destData.pos.empty());
}

TEST(PlotFarRelease, RetireIfUnusedErasesOnlyUnusedTiles) {
    FarTileCache cache;
    const Int3 tile{ 3, 0, -2 };
    cache.tiles[tile].farActive = true;
    cache.retireIfUnused(tile, {}); // no remaining plot uses it: erased, so farUpdate stops re-baking it
    EXPECT_EQ(cache.tiles.count(tile), 0u);
    cache.tiles[tile].farActive = true;
    cache.retireIfUnused(tile, { tile }); // a remaining plot still reaches it: kept
    EXPECT_EQ(cache.tiles.count(tile), 1u);
}

// (#5492) One part edit reads the edited section and its face neighbours for the far copy, never the whole plot.
TEST(PlotFarIncremental, OneEditReadsOnlyTheTouchedSections) {
    long read[2] = {};
    const int sizes[2] = { 4, 16 }; // sections per side of a slab: 16x the parts
    for (int i = 0; i < 2; ++i) {
        PlotSet set;
        Plot* p = set.createAt(1, Vector3{ 0.0f, 100.0f, 0.0f });
        ASSERT_NE(p, nullptr);
        for (int x = 0; x < sizes[i] * 16; ++x)
            for (int z = 0; z < sizes[i] * 16; ++z) ASSERT_GE(p->place({ PartType::Cube, { x, 0, z }, 0, 0 }), 0);
        FarTileCache cache;
        std::unordered_set<Int3> tiles, dirty;
        p->farTiles(tiles);
        PlotFarSync(cache, *p, tiles, dirty);
        FarMeshData data;
        cache.bakeTile(FarTileOfD(p->origin), data);
        ASSERT_GE(p->place({ PartType::Cube, { 8, 1, 8 }, 0, 0 }), 0);
        const long before = Plot_Stats().farCellsRead, mergedBefore = cache.cellsMerged;
        PlotFarSync(cache, *p, tiles, dirty);
        read[i] = Plot_Stats().farCellsRead - before;
        cache.bakeTile(FarTileOfD(p->origin), data);
        EXPECT_LE(cache.cellsMerged - mergedBefore, 7 * 16 * 16 * 16) << "a bake after one edit merges only the touched sections";
    }
    EXPECT_EQ(read[0], read[1]) << "what an edit reads must not grow with the plot";
    EXPECT_LE(read[1], 7 * 16 * 16 * 16);
    EXPECT_GT(read[1], 0);
}

// (#5492) Merged section by section the far copy has the faces of the whole plot's merge, after edits too (a cell on a
// section border placed and removed changes the neighbour section's hidden faces).
TEST(PlotFarIncremental, SectionsBakeTheSameSurfaceAsTheWholePlot) {
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 1.0f, 1.0f, 1.0f });
    ASSERT_NE(p, nullptr);
    int border = -1; // the row cell just past the section border, with a neighbour in the first section
    for (int x = 10; x < 22; ++x)
        for (int y = 0; y < 3; ++y) {
            const int part = p->place({ PartType::Cube, { x, y, 3 }, 0, 0 });
            ASSERT_GE(part, 0);
            if (x == 16 && y == 1) border = part;
        }
    auto area = [](const FarMeshData& d) {
        double sum = 0.0;
        for (size_t i = 0; i + 8 < d.pos.size(); i += 9) {
            const Vector3 a{ d.pos[i], d.pos[i + 1], d.pos[i + 2] }, b{ d.pos[i + 3], d.pos[i + 4], d.pos[i + 5] }, c{ d.pos[i + 6], d.pos[i + 7], d.pos[i + 8] };
            sum += 0.5 * Vector3Length(Vector3CrossProduct(Vector3Subtract(b, a), Vector3Subtract(c, a)));
        }
        return sum;
    };
    FarTileCache cache;
    std::unordered_set<Int3> tiles, dirty;
    auto check = [&](const char* when) {
        tiles.clear();
        p->farTiles(tiles);
        PlotFarSync(cache, *p, tiles, dirty);
        std::vector<FarCell> cells; FarFrame frame;
        PlotFarSnapshot(*p, cells, frame);
        FarTileCache whole;
        whole.invalidatePlot(1, 1, frame, cells, tiles, dirty);
        double a = 0.0, b = 0.0;
        for (const Int3& tk : tiles) {
            FarMeshData inc, all;
            cache.bakeTile(tk, inc);
            whole.bakeTile(tk, all);
            a += area(inc);
            b += area(all);
        }
        EXPECT_GT(b, 0.0) << when;
        EXPECT_NEAR(a, b, 1e-3) << when;
    };
    check("first");
    ASSERT_TRUE(p->remove(border));
    check("removed on a border"); // (15,1,3)'s +x face shows: its section must be re-read
    ASSERT_GE(p->place({ PartType::Cube, { 16, 1, 3 }, 0, 0 }), 0);
    check("placed on a border");
}

// (#3652) A fresh cursor (seen 0) reads lost without visiting; an interior place after it delivers just its own
// section, and a cell on a section face delivers that section and the neighbour, each once.
TEST(PlotSectionRing, FreshCursorReadsLost) {
    Plot p; p.east = {1,0,0}; p.up = {0,1,0}; p.north = {0,0,1};
    ASSERT_GE(p.place({ PartType::Cube, { 5, 5, 5 }, 0, 0 }), 0);
    SectionCursor c;
    std::vector<Int3> keys;
    auto read = [&]() { keys.clear(); return p.readSections(c, [&](Int3 k) { keys.push_back(k); }); };
    SectionRead r = read();
    EXPECT_TRUE(r.lost);
    EXPECT_EQ(r.delivered, 0u);
    EXPECT_EQ(keys.size(), 0u);
    EXPECT_EQ(c.seen, p.version);
    ASSERT_GE(p.place({ PartType::Cube, { 7, 5, 5 }, 0, 0 }), 0);
    r = read();
    EXPECT_FALSE(r.lost);
    EXPECT_EQ(r.delivered, 1u); // an interior cell touches only its own section
    EXPECT_EQ((int)std::count(keys.begin(), keys.end(), Int3{ 0, 0, 0 }), 1);
    ASSERT_GE(p.place({ PartType::Cube, { 15, 5, 5 }, 0, 0 }), 0);
    r = read();
    EXPECT_FALSE(r.lost);
    EXPECT_EQ(r.delivered, 2u);
    EXPECT_EQ((int)std::count(keys.begin(), keys.end(), Int3{ 1, 0, 0 }), 1);
}

// (#3652) A wrapped ring (1025 entries in the 1024 one): a cursor older than the oldest entry held reads lost and
// visits nothing; a cursor at the current version still gets the next change.
TEST(PlotSectionRing, WrappedRingLosesCursorOlderThanOldest) {
    Plot p; p.east = {1,0,0}; p.up = {0,1,0}; p.north = {0,0,1};
    for (int i = 0; i < 1025; ++i) // distinct interior cells of section (0,0,0): one ring entry per place
        ASSERT_GE(p.place({ PartType::Cube, { 1 + i % 14, 1 + (i / 14) % 14, 1 + i / 196 }, 0, 0 }), 0);
    SectionCursor c; c.seen = 1; // the first place's version: older than the oldest held entry (2)
    std::vector<Int3> keys;
    auto read = [&]() { keys.clear(); return p.readSections(c, [&](Int3 k) { keys.push_back(k); }); };
    SectionRead r = read();
    EXPECT_TRUE(r.lost);
    EXPECT_EQ(r.delivered, 0u);
    EXPECT_EQ(keys.size(), 0u);
    EXPECT_EQ(c.seen, p.version);
    ASSERT_GE(p.place({ PartType::Cube, { 14, 14, 7 }, 0, 0 }), 0); // an interior cell unused above
    r = read();
    EXPECT_FALSE(r.lost);
    EXPECT_EQ(r.delivered, 1u);
    EXPECT_EQ((int)std::count(keys.begin(), keys.end(), Int3{ 0, 0, 0 }), 1);
}

// (#3652) remove delivers what it touched like place: an interior cell's section, a face cell's two, each once.
TEST(PlotSectionRing, RemoveDeliversTouchedSections) {
    Plot p; p.east = {1,0,0}; p.up = {0,1,0}; p.north = {0,0,1};
    const int a = p.place({ PartType::Cube, { 5, 5, 5 }, 0, 0 });
    const int b = p.place({ PartType::Cube, { 15, 5, 5 }, 0, 0 }); // face cell: sections (0,0,0) and (1,0,0)
    ASSERT_GE(a, 0); ASSERT_GE(b, 0);
    SectionCursor c;
    std::vector<Int3> keys;
    auto read = [&]() { keys.clear(); return p.readSections(c, [&](Int3 k) { keys.push_back(k); }); };
    EXPECT_TRUE(read().lost) << "fresh cursor";
    ASSERT_TRUE(p.remove(a));
    SectionRead r = read();
    EXPECT_FALSE(r.lost);
    EXPECT_EQ(r.delivered, 1u);
    EXPECT_EQ((int)std::count(keys.begin(), keys.end(), Int3{ 0, 0, 0 }), 1);
    ASSERT_TRUE(p.remove(b));
    r = read();
    EXPECT_FALSE(r.lost);
    EXPECT_EQ(r.delivered, 2u);
    EXPECT_EQ(keys.size(), 2u);
    EXPECT_EQ((int)std::count(keys.begin(), keys.end(), Int3{ 1, 0, 0 }), 1);
}

// (#3652) retype delivers its footprint's sections; a retype to the part's own type is refused, touches nothing.
TEST(PlotSectionRing, RetypeDeliversTouchedSections) {
    Plot p; p.east = {1,0,0}; p.up = {0,1,0}; p.north = {0,0,1};
    const int a = p.place({ PartType::Cube, { 5, 5, 5 }, 0, 0 });
    ASSERT_GE(a, 0);
    SectionCursor c;
    std::vector<Int3> keys;
    auto read = [&]() { keys.clear(); return p.readSections(c, [&](Int3 k) { keys.push_back(k); }); };
    EXPECT_TRUE(read().lost);
    ASSERT_TRUE(p.retype(a, PartType::Ladder)); // same single-cell footprint as Cube
    SectionRead r = read();
    EXPECT_FALSE(r.lost);
    EXPECT_EQ(r.delivered, 1u);
    EXPECT_EQ((int)std::count(keys.begin(), keys.end(), Int3{ 0, 0, 0 }), 1);
    EXPECT_FALSE(p.retype(a, PartType::Ladder));
    r = read();
    EXPECT_FALSE(r.lost);
    EXPECT_EQ(r.delivered, 0u);
    EXPECT_EQ(keys.size(), 0u);
}

// (#3652) addBelt and removeBelt raise ringFloor with the version bump, touching no section; a refused
// removeBelt changes nothing.
TEST(PlotSectionRing, BeltEditsRaiseRingFloor) {
    Plot p; p.east = {1,0,0}; p.up = {0,1,0}; p.north = {0,0,1};
    SectionCursor c;
    auto read = [&]() { return p.readSections(c, [](Int3) {}); };
    ConduitRun run; run.material = "basic"; run.points = { { 2, 0, 4 }, { 30, 0, 4 }, { 30, 0, 20 } };
    EXPECT_EQ(p.addBelt(run), 1);
    EXPECT_TRUE(read().lost) << "fresh cursor";
    ConduitRun run2; run2.material = "basic"; run2.points = { { 2, 8, 4 }, { 2, 8, 30 } };
    EXPECT_EQ(p.addBelt(run2), 2);
    EXPECT_TRUE(read().lost) << "below the new ringFloor";
    SectionRead r = read();
    EXPECT_FALSE(r.lost);
    EXPECT_EQ(r.delivered, 0u); // a belt touches no section
    EXPECT_TRUE(p.removeBelt(1));
    EXPECT_TRUE(read().lost) << "removeBelt raised the floor too";
    EXPECT_FALSE(p.removeBelt(99));
    r = read();
    EXPECT_FALSE(r.lost);
    EXPECT_EQ(r.delivered, 0u);
}

// (#3652) PlotSet::adopt bumps the version and sets ringFloor to it: a cursor at the pre-adopt version reads lost.
TEST(PlotSectionRing, AdoptRaisesRingFloor) {
    auto pl = std::make_unique<Plot>();
    pl->up = { 0, 1, 0 }; pl->east = { 1, 0, 0 }; pl->north = { 0, 0, 1 };
    ASSERT_GE(pl->place({ PartType::Cube, { 5, 5, 5 }, 0, 0 }), 0); // version 1
    PlotSet set;
    Plot* p = set.adopt(std::move(pl)); // version 2, ringFloor 2
    ASSERT_NE(p, nullptr);
    SectionCursor c; c.seen = 1; // the version before the adopt
    std::vector<Int3> keys;
    auto read = [&]() { keys.clear(); return p->readSections(c, [&](Int3 k) { keys.push_back(k); }); };
    SectionRead r = read();
    EXPECT_TRUE(r.lost);
    EXPECT_EQ(r.delivered, 0u);
    EXPECT_EQ(c.seen, p->version);
    ASSERT_GE(p->place({ PartType::Cube, { 7, 5, 5 }, 0, 0 }), 0);
    r = read();
    EXPECT_FALSE(r.lost);
    EXPECT_EQ(r.delivered, 1u);
    EXPECT_EQ((int)std::count(keys.begin(), keys.end(), Int3{ 0, 0, 0 }), 1);
}

// (#3652) The section cell index the fluid snapshot reader walks: the cells place made, nullptr for a key
// with no section, and the entry stays with an empty list after a remove.
TEST(PlotSectionCells, AccessorFollowsPlaceAndRemove) {
    Plot p; p.east = {1,0,0}; p.up = {0,1,0}; p.north = {0,0,1};
    EXPECT_EQ(p.sectionCells({ 0, 0, 0 }), nullptr); // no section yet
    const int a = p.place({ PartType::Cube, { 5, 5, 5 }, 0, 0 });
    const int b = p.place({ PartType::Cube, { 20, 0, 0 }, 0, 0 }); // section (1,0,0)
    ASSERT_GE(a, 0); ASSERT_GE(b, 0);
    const std::vector<Int3>* s0 = p.sectionCells({ 0, 0, 0 });
    ASSERT_NE(s0, nullptr);
    ASSERT_EQ(s0->size(), 1u);
    EXPECT_EQ((*s0)[0], (Int3{ 5, 5, 5 })); // Int3 has operator== (voxel.h ~line 36)
    ASSERT_NE(p.sectionCells({ 1, 0, 0 }), nullptr);
    EXPECT_EQ(p.sectionCells({ 1, 0, 0 })->size(), 1u);
    EXPECT_EQ(p.sectionCells({ 3, 3, 3 }), nullptr); // no section there
    ASSERT_TRUE(p.remove(a));
    EXPECT_NE(p.sectionCells({ 0, 0, 0 }), nullptr); // the section entry stays
    EXPECT_EQ(p.sectionCells({ 0, 0, 0 })->size(), 0u);
}

// (#3564) markDirty walks only the 41x41 columns within 20 cells of the edited cell, and the entries it drops are the same
// set the whole-cache sweep of #3405 M12 dropped: two columns hold probes, only the one under the part loses them.
TEST(MicroSky, EditVisitsOnlyNearColumns) {
    gSkyProbes = true;
    Plot p; p.east = {1,0,0}; p.up = {0,1,0}; p.north = {0,0,1};
    for (int cx = 0; cx <= 8; ++cx)
        for (int cz = 0; cz <= 8; ++cz)
            for (int cy = 0; cy <= 2; ++cy) p.microCellSky({ 40 * cx, cy, 40 * cz }); // one column per (cx, cz): 9 x 3 probes
    p.microCellSky({ 0, 5, 0 }); p.microCellSky({ -16, 0, 16 });
    ASSERT_EQ(p.microProbeCount, 245);
    p.microSkyVisitCount = 0;
    ASSERT_GE(p.place(Part{ PartType::Cube, { 0, 3, 0 }, 0, 0 }), 0);
    EXPECT_EQ(p.microSkyVisitCount, 5u) << "columns (0,0) and (-16,16) are the only ones within 20 cells";
    size_t left = 0;
    for (const auto& col : p.microSkyCache) left += col.second.size();
    EXPECT_EQ(left, 241u);
    EXPECT_EQ(p.microSkyCache.size(), 81u);
    auto col0 = p.microSkyCache.find(SkyColKey(0, 0));
    ASSERT_NE(col0, p.microSkyCache.end());
    EXPECT_EQ(col0->second.count(5), 1u) << "y = 5 is above cell.y + 1 = 4, so it stays";
}

TEST(PlotTint, TintRidesSaveAndOldTagsLoadUntinted) {
    EXPECT_FLOAT_EQ(PartTintFactor(0), 1.0f);
    EXPECT_FLOAT_EQ(PartTintFactor(1), 0.95f);
    EXPECT_FLOAT_EQ(PartTintFactor(8), 0.6f);
    EXPECT_FLOAT_EQ(PartTintFactor(15), 0.25f);
    EXPECT_FLOAT_EQ(PartTintFactor(200), 0.25f); // past the floor: the darkest step
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 0.0f, 100.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    ASSERT_GE(p->place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    ASSERT_GE(p->place({ PartType::Cube, { 2, 0, 0 }, 0, 0 }), 1);
    p->parts[1].tint = 5;
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    set.save(f);
    rewind(f);
    char tag[16] = {};
    EXPECT_EQ(fscanf(f, " %15s", tag), 1);
    EXPECT_STREQ(tag, "plots11");
    rewind(f);
    PlotSet back;
    ASSERT_TRUE(back.load(f));
    fclose(f);
    ASSERT_EQ(back.plots.size(), 1u);
    ASSERT_EQ(back.plots[0]->parts.size(), 2u);
    EXPECT_EQ(back.plots[0]->parts[0].tint, 0);
    EXPECT_EQ(back.plots[0]->parts[1].tint, 5);
    PlotSet plain; // an untinted set keeps the old tag
    Plot* q = plain.createAt(1, Vector3{ 0.0f, 100.0f, 0.0f });
    ASSERT_NE(q, nullptr);
    ASSERT_GE(q->place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    FILE* g = UnitTest::ScratchFile();
    ASSERT_NE(g, nullptr);
    plain.save(g);
    rewind(g);
    EXPECT_EQ(fscanf(g, " %15s", tag), 1);
    EXPECT_STREQ(tag, "plots7");
    rewind(g);
    PlotSet oldBack;
    ASSERT_TRUE(oldBack.load(g));
    fclose(g);
    ASSERT_EQ(oldBack.plots.size(), 1u);
    ASSERT_EQ(oldBack.plots[0]->parts.size(), 1u);
    EXPECT_EQ(oldBack.plots[0]->parts[0].tint, 0);
}

TEST(PlotTint, Plots11KeepsContraptionsAndFollowingSections) {
    auto pl = std::make_unique<Plot>();
    pl->id = 4242; // unique: the contraption registry is global
    ASSERT_GE(pl->place({ PartType::Piston, { 0, 0, 0 }, 0, 0 }), 0);
    ASSERT_GE(pl->place({ PartType::Cube, { 0, 0, 1 }, 0, 0 }), 1);
    pl->parts[0].tint = 5;
    Contraption c;
    ASSERT_TRUE(Contraption_Assemble(*pl, 77, 0, c)) << "a piston with a block in front";
    PlotSet set;
    set.plots.push_back(std::move(pl));
    const int before = Contraption_CountFor(set, 77);
    ASSERT_EQ(before, 1) << "the assembled body is the only registry entry";
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    set.save(f, 77);
    fputs("sentinel\n", f); // the file's own section after the plot set
    fflush(f);
    rewind(f);
    PlotSet back;
    ASSERT_TRUE(back.load(f));
    char line[256] = {};
    ASSERT_NE(fgets(line, sizeof line, f), nullptr);
    EXPECT_STREQ(line, "sentinel\n") << "the load stops where the plot set ends";
    EXPECT_EQ(Contraption_CountFor(back, 77), before) << "the load registered the saved drive (same key, once)";
    ASSERT_EQ(back.plots.size(), 1u);
    ASSERT_FALSE(back.plots[0]->parts.empty());
    EXPECT_EQ(back.plots[0]->parts[0].tint, 5);
    Contraption_Disassemble(*back.plots[0], c);
    fclose(f);
}

// (#3289) Furniture carries a free sub-cell transform: a non-furniture part refuses one, a placed part round-trips
// its offsets and yaw through the plots13 section, and a plain set still saves as plots7.
TEST(PlotFreeDecor, FreeTransformRoundTripsAndPlainSavesKeepOldTag) {
    EXPECT_FALSE(IsFreePlaceable(PartType::Cube));
    EXPECT_TRUE(IsFreePlaceable(PartType::Table));
    EXPECT_TRUE(IsFreePlaceable(PartType::Seat));
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 0, 100, 0 });
    ASSERT_NE(p, nullptr);
    EXPECT_EQ(p->placeFree(Part{ PartType::Cube, { 2, 2, 2 }, 0, 0 }, FreeXform{ 5, 9, 1355 }), -1) << "only the furniture takes a free transform";
    const int i0 = p->placeFree(Part{ PartType::Table, { 3, 3, 3 }, 0, 0 }, FreeXform{ 5, 9, 1355 });
    ASSERT_GE(i0, 0);
    FreeXform got = FreeXform{};
    ASSERT_TRUE(p->freeXform(i0, got));
    EXPECT_EQ((int)got.ox, 5);
    EXPECT_EQ((int)got.oz, 9);
    EXPECT_EQ((int)got.yaw10, 1355);
    const int plain = p->place(Part{ PartType::Table, { 5, 3, 3 }, 0, 0 }); // a plain place carries no free transform
    ASSERT_GE(plain, 0);
    EXPECT_FALSE(p->freeXform(plain, got));
    const int i1 = p->placeFree(Part{ PartType::Seat, { 4, 3, 3 }, 0, 0 }, FreeXform{ 99, 200, 4500 });
    ASSERT_GE(i1, 0);
    ASSERT_TRUE(p->freeXform(i1, got));
    EXPECT_EQ((int)got.ox, 15) << "offsets clamp to 1/16-cell steps inside the cell";
    EXPECT_EQ((int)got.oz, 15);
    EXPECT_EQ((int)got.yaw10, 900) << "the yaw wraps within 0..359.9 degrees";
    ASSERT_TRUE(p->remove(i0));
    EXPECT_FALSE(p->freeXform(i0, got)) << "the removed part's transform goes with it";
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    set.save(f);
    rewind(f);
    char tag[16] = {};
    EXPECT_EQ(fscanf(f, " %15s", tag), 1);
    EXPECT_STREQ(tag, "plots13");
    rewind(f);
    PlotSet back;
    ASSERT_TRUE(back.load(f));
    fclose(f);
    ASSERT_EQ(back.plots.size(), 1u);
    Plot* q = back.plots[0].get();
    ASSERT_EQ(q->parts.size(), p->parts.size());
    ASSERT_LT(i1, (int)q->parts.size());
    EXPECT_EQ(q->parts[i1].type, PartType::Seat);
    ASSERT_TRUE(q->freeXform(i1, got));
    EXPECT_EQ((int)got.ox, 15);
    EXPECT_EQ((int)got.oz, 15);
    EXPECT_EQ((int)got.yaw10, 900);
    EXPECT_EQ(q->partAt({ 4, 3, 3 }), i1);
    PlotSet flat; // a set without any free transform keeps the old tag
    Plot* r = flat.createAt(1, Vector3{ 0, 100, 0 });
    ASSERT_NE(r, nullptr);
    ASSERT_GE(r->place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    FILE* g = UnitTest::ScratchFile();
    ASSERT_NE(g, nullptr);
    flat.save(g);
    rewind(g);
    EXPECT_EQ(fscanf(g, " %15s", tag), 1);
    EXPECT_STREQ(tag, "plots7");
    fclose(g);
}

// (#3289) A corrupt free section: offsets clamp instead of wrapping, and a line naming no live part is skipped.
TEST(PlotFreeDecor, LoadClampsCorruptOffsetsAndSkipsBadIndex) {
    FILE* f = UnitTest::ScratchFile();
    ASSERT_NE(f, nullptr);
    fprintf(f, "plots13 1\nplot 1 0.0000 100.0000 0.0000 1 0.0\n%d 4 3 3 0 0 0\n", (int)PartType::Seat);
    fputs("wear 0 0.00\nformed 0\nbelts 0\nfree 2\n0 -5 99 7000\n9 1 1 100\nmicro 0\ncontraptions 0\n", f);
    fflush(f);
    rewind(f);
    PlotSet set;
    ASSERT_TRUE(set.load(f));
    fclose(f);
    ASSERT_EQ(set.plots.size(), 1u);
    Plot* p = set.plots[0].get();
    ASSERT_EQ(p->parts.size(), 1u);
    FreeXform got = FreeXform{};
    ASSERT_TRUE(p->freeXform(0, got));
    EXPECT_EQ((int)got.ox, 0);
    EXPECT_EQ((int)got.oz, 15);
    EXPECT_EQ((int)got.yaw10, 3599);
    EXPECT_FALSE(p->freeXform(9, got)) << "index 9 names no part";
}

// (#3289) placeDecor: type check, offset clamp, yaw wrap (negative too), footprint refusal.
TEST(PlotDecor, PlaceAtFreePosition) {
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 0, 100, 0 });
    ASSERT_NE(p, nullptr);
    EXPECT_EQ(p->placeDecor(PartType::Cube, { 1, 1, 1 }, 3, 3, 100), -1) << "a cube is not decor";
    const int a = p->placeDecor(PartType::Table, { 1, 1, 1 }, 7, 2, 1234);
    ASSERT_GE(a, 0);
    FreeXform x{};
    ASSERT_TRUE(p->freeXform(a, x));
    EXPECT_EQ((int)x.ox, 7);
    EXPECT_EQ((int)x.oz, 2);
    EXPECT_EQ((int)x.yaw10, 1234);
    EXPECT_EQ(p->placeDecor(PartType::Seat, { 1, 1, 1 }, 0, 0, 0), -1) << "the cell is taken";
    const int b = p->placeDecor(PartType::Seat, { 2, 1, 1 }, -4, 40, -100);
    ASSERT_GE(b, 0);
    ASSERT_TRUE(p->freeXform(b, x));
    EXPECT_EQ((int)x.ox, 0);
    EXPECT_EQ((int)x.oz, 15);
    EXPECT_EQ((int)x.yaw10, 3500) << "-10 degrees wraps to 350";
    ASSERT_GE(p->placeDecor(PartType::Table, { 3, 1, 1 }, 0, 0, 7200), 0);
}

// (#3289) moveDecor: in-place turn keeps the index, a cross-cell move re-places it, a blocked or non-decor target refuses.
TEST(PlotDecor, MoveRotateAndRefuse) {
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 0, 100, 0 });
    ASSERT_NE(p, nullptr);
    const int a = p->placeDecor(PartType::Table, { 1, 1, 1 }, 4, 4, 0);
    const int wall = p->place(Part{ PartType::Cube, { 5, 1, 1 }, 0, 0 });
    ASSERT_GE(a, 0);
    ASSERT_GE(wall, 0);
    FreeXform x{};
    EXPECT_EQ(p->moveDecor(a, { 1, 1, 1 }, FreeXform{ 9, 10, 450 }), a) << "turning in place keeps the index";
    ASSERT_TRUE(p->freeXform(a, x));
    EXPECT_EQ((int)x.ox, 9);
    EXPECT_EQ((int)x.yaw10, 450);
    EXPECT_EQ(p->moveDecor(a, { 5, 1, 1 }, FreeXform{ 0, 0, 0 }), -1) << "a cell holding a part refuses";
    EXPECT_EQ(p->partAt({ 1, 1, 1 }), a) << "a refused move leaves the item where it was";
    EXPECT_EQ(p->moveDecor(wall, { 6, 1, 1 }, FreeXform{}), -1) << "a plain part is no decor";
    const int n = p->moveDecor(a, { 3, 1, 1 }, FreeXform{ 2, 3, 3700 });
    ASSERT_GE(n, 0);
    EXPECT_EQ(p->partAt({ 3, 1, 1 }), n);
    EXPECT_EQ(p->partAt({ 1, 1, 1 }), -1);
    ASSERT_TRUE(p->freeXform(n, x));
    EXPECT_EQ((int)x.oz, 3);
    EXPECT_EQ((int)x.yaw10, 100);
    EXPECT_EQ(p->moveDecor(99, { 3, 1, 1 }, FreeXform{}), -1);
}

TEST(PlotDecor, MoveDecorRunCellRefusedAndOutOfRunCellMoves) {
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 0, 100, 0 });
    ASSERT_NE(p, nullptr);
    const int a = p->placeDecor(PartType::Table, { 1, 0, 0 }, 4, 4, 0);
    ASSERT_GE(a, 0);
    ConduitRun run; run.material = "basic";
    run.points = { { 0, 0, 4 }, { 16, 0, 4 } }; // cells x=0,1,2: the decor already sits in a run cell
    ASSERT_EQ(p->addBelt(run), 1);
    EXPECT_EQ(p->moveDecor(a, { 2, 0, 0 }, FreeXform{}), -1) << "into a new run cell refuses";
    EXPECT_EQ(p->partAt({ 1, 0, 0 }), a) << "a refused move leaves the part where it was";
    const int n = p->moveDecor(a, { 5, 0, 0 }, FreeXform{ 2, 3, 100 });
    ASSERT_GE(n, 0) << "moving out of a run cell to a free cell succeeds";
    EXPECT_EQ(p->partAt({ 5, 0, 0 }), n);
    EXPECT_EQ(p->partAt({ 1, 0, 0 }), -1);
    EXPECT_EQ(p->moveDecor(n, { 1, 0, 0 }, FreeXform{}), -1) << "back into a run cell refuses";
    EXPECT_EQ(p->partAt({ 5, 0, 0 }), n);
}

// (#3289) An in-place turn marks the part's cells changed (re-mesh, net diff); a cross-cell move keeps the part's damage.
TEST(PlotDecor, TurnMarksCellsAndMoveKeepsDamage) {
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 0, 100, 0 });
    ASSERT_NE(p, nullptr);
    const int a = p->placeDecor(PartType::Table, { 1, 1, 1 }, 4, 4, 0);
    ASSERT_GE(a, 0);
    p->changedCells.clear();
    const auto v0 = p->version;
    ASSERT_EQ(p->moveDecor(a, { 1, 1, 1 }, FreeXform{ 9, 10, 450 }), a);
    EXPECT_GT(p->version, v0);
    ASSERT_FALSE(p->changedCells.empty());
    EXPECT_TRUE(p->changedCells.front() == (Int3{ 1, 1, 1 }));
    p->damage[a] = 0.5f;
    const int n = p->moveDecor(a, { 3, 1, 1 }, FreeXform{ 2, 3, 100 });
    ASSERT_GE(n, 0);
    ASSERT_EQ(p->damage.count(n), 1u);
    EXPECT_FLOAT_EQ(p->damage.at(n), 0.5f);
}

// (#3289) The free pose the mesher draws: yaw about the cell's middle (900 turns +z to +x), then the 1/16 shift.
TEST(PlotDecor, FreePoseTurnsAboutTheCellMiddleThenShifts) {
    const Vector3 d = FreeDir(FreeXform{ 0, 0, 900 }, { 0, 0, 1 });
    EXPECT_NEAR(d.x, 1.0f, 1e-5f); EXPECT_NEAR(d.z, 0.0f, 1e-5f);
    const Vector3 a = FreePoint(FreeXform{ 8, 4, 0 }, Int3{ 2, 1, 3 }, { 2.0f, 1.5f, 3.0f });
    EXPECT_NEAR(a.x, 2.5f, 1e-5f); EXPECT_NEAR(a.y, 1.5f, 1e-5f); EXPECT_NEAR(a.z, 3.25f, 1e-5f);
    const Vector3 b = FreePoint(FreeXform{ 8, 4, 900 }, Int3{ 2, 1, 3 }, { 3.0f, 2.0f, 4.0f }); // the +x +z corner goes to +x -z
    EXPECT_NEAR(b.x, 3.5f, 1e-5f); EXPECT_NEAR(b.y, 2.0f, 1e-5f); EXPECT_NEAR(b.z, 3.25f, 1e-5f);
    const Vector3 m = FreePoint(FreeXform{ 0, 0, 450 }, Int3{ 0, 0, 0 }, { 1.0f, 0.0f, 1.0f }); // an eighth turn: the corner lands on +x
    EXPECT_NEAR(m.x, 0.5f + 0.70710678f, 1e-5f); EXPECT_NEAR(m.z, 0.5f, 1e-5f);
}

// (#3289) Only a cube that leaves its grid cube stops the neighbours' face culling.
TEST(PlotDecor, FreeMovedCellsAreTheOnesOffTheGridCube) {
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 0, 100, 0 });
    ASSERT_NE(p, nullptr);
    ASSERT_GE(p->placeDecor(PartType::Table, { 1, 1, 1 }, 0, 0, 1800), 0);
    ASSERT_GE(p->placeDecor(PartType::Table, { 2, 1, 1 }, 0, 0, 150), 0);
    ASSERT_GE(p->placeDecor(PartType::Seat, { 3, 1, 1 }, 1, 0, 0), 0);
    ASSERT_GE(p->place(Part{ PartType::Seat, { 4, 1, 1 }, 0, 0 }), 0);
    EXPECT_EQ(p->freeMovedAt({ 1, 1, 1 }), nullptr) << "a half turn without an offset looks the same";
    EXPECT_NE(p->freeMovedAt({ 2, 1, 1 }), nullptr);
    EXPECT_NE(p->freeMovedAt({ 3, 1, 1 }), nullptr);
    EXPECT_EQ(p->freeMovedAt({ 4, 1, 1 }), nullptr);
    EXPECT_EQ(p->freeMovedAt({ 9, 9, 9 }), nullptr);
}

// (#3289) A microblock bit in the target cell refuses placeDecor and moveDecor, and a refused move leaves the plot as it was.
TEST(PlotDecor, MicroBitBlocksPlaceAndMove) {
    PlotSet set;
    Plot* p = set.createAt(1, Vector3{ 0, 100, 0 });
    ASSERT_NE(p, nullptr);
    ASSERT_TRUE(p->microApply(MicroEdit{ { 5 * 16, 16, 16 }, { 6 * 16, 32, 32 }, 2 }).ok); // fills the cell {5,1,1}
    EXPECT_EQ(p->placeDecor(PartType::Table, { 5, 1, 1 }, 8, 8, 0), -1) << "a micro bit blocks placing";
    const int a = p->placeDecor(PartType::Table, { 1, 1, 1 }, 4, 4, 900);
    ASSERT_GE(a, 0);
    const int live = p->partCount();
    EXPECT_EQ(p->moveDecor(a, { 5, 1, 1 }, FreeXform{ 1, 1, 0 }), -1) << "a micro bit blocks moving";
    EXPECT_EQ(p->partCount(), live);
    EXPECT_EQ(p->partAt({ 1, 1, 1 }), a);
    FreeXform x{};
    ASSERT_TRUE(p->freeXform(a, x));
    EXPECT_EQ((int)x.ox, 4);
    EXPECT_EQ((int)x.oz, 4);
    EXPECT_EQ((int)x.yaw10, 900);
}

// (#1771) (#3289) One save that carries both a non-cardinal frame and a free decor section takes the plots14 tag;
// each on its own still keeps its older tag.
TEST(PlotFreeDecor, FramesAndFreeDecorTogetherSaveAsPlots14AndLoad) {
    // a) both sections together -> plots14, frame and free transform both round-trip
    {
        PlotSet set;
        Plot* p = set.createAt(1, Vector3{ 0, 100, 0 }, Vector3{ 1, 0, -1 }); // non-cardinal frame (plots12 side)
        ASSERT_NE(p, nullptr);
        const int i0 = p->placeFree(Part{ PartType::Table, { 3, 3, 3 }, 0, 0 }, FreeXform{ 5, 9, 1355 });
        ASSERT_GE(i0, 0); // free decor (plots13 side)
        const Vector3 east0 = p->east, north0 = p->north;
        FILE* f = UnitTest::ScratchFile();
        ASSERT_NE(f, nullptr);
        set.save(f);
        rewind(f);
        char tag[16] = {};
        int n = 0;
        ASSERT_EQ(fscanf(f, "%15s %d", tag, &n), 2);
        EXPECT_STREQ(tag, "plots14") << "frame lines and free sections in one save";
        EXPECT_EQ(n, 1);
        rewind(f);
        PlotSet back;
        ASSERT_TRUE(back.load(f));
        fclose(f);
        ASSERT_EQ(back.plots.size(), 1u);
        Plot* q = back.plots[0].get();
        EXPECT_FLOAT_EQ(q->east.x, east0.x); EXPECT_FLOAT_EQ(q->east.y, east0.y); EXPECT_FLOAT_EQ(q->east.z, east0.z);
        EXPECT_FLOAT_EQ(q->north.x, north0.x); EXPECT_FLOAT_EQ(q->north.y, north0.y); EXPECT_FLOAT_EQ(q->north.z, north0.z);
        FreeXform got = FreeXform{};
        ASSERT_TRUE(q->freeXform(i0, got));
        EXPECT_EQ((int)got.ox, 5);
        EXPECT_EQ((int)got.oz, 9);
        EXPECT_EQ((int)got.yaw10, 1355);
    }
    // b) frames only -> plots12
    {
        PlotSet set;
        Plot* p = set.createAt(1, Vector3{ 0, 100, 0 }, Vector3{ 1, 0, -1 });
        ASSERT_NE(p, nullptr);
        ASSERT_GE(p->place(Part{ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
        FILE* f = UnitTest::ScratchFile();
        ASSERT_NE(f, nullptr);
        set.save(f);
        rewind(f);
        char tag[16] = {};
        int n = 0;
        ASSERT_EQ(fscanf(f, "%15s %d", tag, &n), 2);
        EXPECT_STREQ(tag, "plots12") << "a frame line alone keeps the plots12 tag";
        fclose(f);
    }
    // c) free decor only -> plots13
    {
        PlotSet set;
        Plot* p = set.createAt(1, Vector3{ 0, 100, 0 }); // cardinal frame: no frame line
        ASSERT_NE(p, nullptr);
        ASSERT_GE(p->placeFree(Part{ PartType::Table, { 3, 3, 3 }, 0, 0 }, FreeXform{ 5, 9, 1355 }), 0);
        FILE* f = UnitTest::ScratchFile();
        ASSERT_NE(f, nullptr);
        set.save(f);
        rewind(f);
        char tag[16] = {};
        int n = 0;
        ASSERT_EQ(fscanf(f, "%15s %d", tag, &n), 2);
        EXPECT_STREQ(tag, "plots13") << "a free section alone keeps the plots13 tag";
        fclose(f);
    }
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
TEST(Plot, MicroPendingCountsDirtySections) {
    Plot pl; EXPECT_EQ(pl.microPending(), 0);
    pl.microDirty.insert({ 0, 0, 0 }); EXPECT_EQ(pl.microPending(), 1);
    pl.microDirty.clear(); pl.microAllDirty = false; EXPECT_EQ(pl.microPending(), 0);
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
TEST(Plot, RestoreAndPutAtKeepPartIndices) {
    Plot pl;
    ASSERT_EQ(pl.place({ PartType::Cube, { 0, 0, 0 }, 0, 0 }), 0);
    ASSERT_EQ(pl.place({ PartType::Cube, { 1, 0, 0 }, 0, 0 }), 1);
    ASSERT_EQ(pl.place({ PartType::Cube, { 2, 0, 0 }, 0, 0 }), 2);
    const Part mid = pl.parts[1];
    ASSERT_TRUE(pl.remove(1));
    EXPECT_FALSE(pl.restore(0, mid)) << "a live slot";
    EXPECT_FALSE(pl.restore(9, mid)) << "no such slot";
    EXPECT_FALSE(pl.restore(1, { PartType::Cube, { 0, 0, 0 }, 0, 0 })) << "blocked";
    ASSERT_TRUE(pl.restore(1, mid));
    EXPECT_EQ(pl.partAt({ 1, 0, 0 }), 1);
    EXPECT_EQ(pl.partCount(), 3);
    Plot empty;
    ASSERT_TRUE(empty.putAt(4, mid));
    EXPECT_EQ(empty.parts.size(), 5u);
    EXPECT_EQ(empty.partAt({ 1, 0, 0 }), 4);
    EXPECT_EQ(empty.partCount(), 1);
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
TEST(PlotSectionSnapshot, GridFlagsAndOwnCells) {
    Plot p; p.east = { 1, 0, 0 }; p.up = { 0, 1, 0 }; p.north = { 0, 0, 1 };
    ASSERT_GE(p.place({ PartType::Cube, { 5, 5, 5 }, 0, 0 }), 0);
    ASSERT_GE(p.place({ PartType::Block, { 20, 5, 5 }, 0, 0 }), 0);
    SectionInput out;
    ASSERT_TRUE(p.testSectionSnapshot({ 0, 0, 0 }, nullptr, out));
    EXPECT_EQ(out.ownCells, (std::vector<Int3>{{ 5, 5, 5 }}));
    auto at = [&](Int3 c) { return out.grid[((size_t)(c.z + 32) * 80 + (c.y + 32)) * 80 + (c.x + 32)]; };
    EXPECT_TRUE(at({ 5, 5, 5 }).flags & kCellOccupied);
    EXPECT_TRUE(at({ 5, 5, 5 }).flags & kCellBlocksSky);
    EXPECT_TRUE(at({ 5, 5, 5 }).flags & kCellMeshed);
    EXPECT_TRUE(at({ 20, 5, 5 }).flags & kCellOccupied);
}
TEST(PlotSectionSnapshot, EmptySectionReturnsFalse) {
    Plot p;
    SectionInput out;
    EXPECT_FALSE(p.testSectionSnapshot({ 3, 3, 3 }, nullptr, out));
}
TEST(PlotSectionGen, TouchBumpsGenEveryEdit) {
    Plot p; p.east = { 1, 0, 0 }; p.up = { 0, 1, 0 }; p.north = { 0, 0, 1 };
    const uint32_t before = p.testSectionGen({ 0, 0, 0 });
    const int idx = p.place({ PartType::Cube, { 5, 5, 5 }, 0, 0 });
    ASSERT_GE(idx, 0);
    ASSERT_TRUE(p.remove(idx));
    EXPECT_GE(p.testSectionGen({ 0, 0, 0 }) - before, 2u);
    EXPECT_TRUE(p.sectionDirtyAt({ 5, 5, 5 }));
    p.rebuildNow(nullptr);
    EXPECT_FALSE(p.sectionDirtyAt({ 5, 5, 5 }));
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
TEST(PlotSectionJobs, DefaultOnWithoutEnv) {
    unsetenv("RAYLIBGAME_SECTION_JOBS");
    Planetoid body("mesh-budget-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    PlotSet plots;
    Plot* p = plots.createAt(1u, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    ASSERT_GE(p->place({ PartType::Cube, { 5, 5, 5 }, 0, 0 }), 0);
    plots.meshDirty(body, DVec3{ 0.0, 0.0, 0.0 }, Vector3{}, 12.0);
    EXPECT_TRUE(p->sectionDirtyAt({ 5, 5, 5 })); // submitted and pending on the worker path, not built synchronously
    EXPECT_EQ(p->dirtySectionCount(), 0);
}
TEST(PlotSectionJobs, WorkerDrainsToClean) {
    setenv("RAYLIBGAME_SECTION_JOBS", "1", 1);
    Planetoid body("mesh-budget-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    PlotSet plots;
    Plot* p = plots.createAt(1u, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    ASSERT_GE(p->place({ PartType::Cube, { 5, 5, 5 }, 0, 0 }), 0);
    plots.meshDirty(body, DVec3{ 0.0, 0.0, 0.0 }, Vector3{}, 12.0);
    EXPECT_TRUE(p->sectionDirtyAt({ 5, 5, 5 })); // pending
    for (int i = 0; i < 2000 && (p->sectionDirtyAt({ 5, 5, 5 }) || p->dirtySectionCount() != 0); ++i) {
        plots.meshDirty(body, DVec3{ 0.0, 0.0, 0.0 }, Vector3{}, 12.0);
        std::this_thread::yield(); // workers run below normal priority: let them run
    }
    EXPECT_FALSE(p->sectionDirtyAt({ 5, 5, 5 }));
    EXPECT_EQ(p->dirtySectionCount(), 0);
    unsetenv("RAYLIBGAME_SECTION_JOBS");
}
// (#6693) First builds are capped per call on the worker path too; submitted sections leave dirtyKeys, pending.
TEST(PlotSectionJobs, FirstBuildsCappedPerCall) {
    setenv("RAYLIBGAME_SECTION_JOBS", "1", 1);
    Planetoid body("mesh-budget-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    PlotSet plots;
    Plot* p = plots.createAt(1u, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    for (int i = 0; i < 8; ++i) {
        const int id = p->place({ PartType::Cube, { 5 + i * kSectionCells, 5, 5 }, 0, 0 });
        ASSERT_GE(id, 0);
        ASSERT_TRUE(p->remove(id));
    }
    ASSERT_EQ(p->dirtySectionCount(), 8);
    const DVec3 origin{ 0.0, 0.0, 0.0 };
    const Vector3 eye = Vector3Transform(PlotSectionCentre(SectionOf({ 5, 5, 5 })), p->cellModel(body, origin));
    plots.meshDirty(body, origin, eye, 1e9);
    EXPECT_EQ(p->dirtySectionCount(), 8 - 4);
    plots.meshDirty(body, origin, eye, 1e9);
    EXPECT_EQ(p->dirtySectionCount(), 0);
    unsetenv("RAYLIBGAME_SECTION_JOBS");
}
TEST(PlotSectionJobs, SecondEditDuringJobKeepsPending) {
    setenv("RAYLIBGAME_SECTION_JOBS", "1", 1);
    Planetoid body("mesh-budget-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    PlotSet plots;
    Plot* p = plots.createAt(1u, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    ASSERT_GE(p->place({ PartType::Cube, { 5, 5, 5 }, 0, 0 }), 0);
    plots.meshDirty(body, DVec3{ 0.0, 0.0, 0.0 }, Vector3{}, 12.0); // submit
    ASSERT_GE(p->place({ PartType::Cube, { 6, 5, 5 }, 0, 0 }), 0); // second edit, same section
    for (int i = 0; i < 20000 && (p->sectionDirtyAt({ 5, 5, 5 }) || p->dirtySectionCount() != 0); ++i) {
        plots.meshDirty(body, DVec3{ 0.0, 0.0, 0.0 }, Vector3{}, 12.0);
        std::this_thread::yield(); // workers run below normal priority: let them run
    }
    EXPECT_FALSE(p->sectionDirtyAt({ 5, 5, 5 }));
    EXPECT_EQ(p->dirtySectionCount(), 0);
    unsetenv("RAYLIBGAME_SECTION_JOBS");
}
TEST(PlotSectionJobs, AtLeastOneSnapshotPerCall) {
    setenv("RAYLIBGAME_SECTION_JOBS", "1", 1);
    Planetoid body("mesh-budget-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    PlotSet plots;
    Plot* p = plots.createAt(1u, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    ASSERT_GE(p->place({ PartType::Cube, { 5, 5, 5 }, 0, 0 }), 0);
    plots.meshDirty(body, DVec3{ 0.0, 0.0, 0.0 }, Vector3{}, 0.0);
    EXPECT_TRUE(p->sectionDirtyAt({ 5, 5, 5 })); // submitted and pending, not built synchronously
    for (int i = 0; i < 2000 && p->sectionDirtyAt({ 5, 5, 5 }); ++i) { // zero budget every call: the result must still land
        plots.meshDirty(body, DVec3{ 0.0, 0.0, 0.0 }, Vector3{}, 0.0);
        std::this_thread::yield();
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    EXPECT_FALSE(p->sectionDirtyAt({ 5, 5, 5 }));
    EXPECT_EQ(p->dirtySectionCount(), 0);
    unsetenv("RAYLIBGAME_SECTION_JOBS");
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
// (#5492) A section build's light probes read a cell of the plot's map once, however many rays pass through it: in a large
// plot each read misses the CPU cache. One hollow 10x10x10 building: no ray leaves the 44^3 cells around it.
TEST(PlotSectionJobs, WorkerPathCountsBuilds) {
    setenv("RAYLIBGAME_SECTION_JOBS", "1", 1);
    Planetoid body("mesh-budget-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    PlotSet plots;
    Plot* p = plots.createAt(1u, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    ASSERT_GE(p->place({ PartType::Cube, { 5, 5, 5 }, 0, 0 }), 0);
    const long buildsBefore = Plot_Stats().sectionBuilds;
    const double msBefore = Plot_Stats().buildMs;
    plots.meshDirty(body, DVec3{ 0.0, 0.0, 0.0 }, Vector3{}, 0.0); // submits a worker build
    for (int i = 0; i < 50 && p->sectionDirtyAt({ 5, 5, 5 }); ++i) {
        plots.meshDirty(body, DVec3{ 0.0, 0.0, 0.0 }, Vector3{}, 1e9);
        std::this_thread::yield();
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    EXPECT_GE(Plot_Stats().sectionBuilds, buildsBefore + 1);
    EXPECT_GT(Plot_Stats().buildMs, msBefore);
    unsetenv("RAYLIBGAME_SECTION_JOBS");
}
TEST(PlotSectionBuild, LightProbesReadEachCellOnce) {
    Plot p; p.east = { 1, 0, 0 }; p.up = { 0, 1, 0 }; p.north = { 0, 0, 1 };
    for (int x = 0; x < 10; ++x)
        for (int y = 0; y < 10; ++y)
            for (int z = 0; z < 10; ++z)
                if (x == 0 || x == 9 || y == 0 || y == 9 || z == 0 || z == 9) {
                    ASSERT_GE(p.place(Part{ PartType::Cube, { x + 3, y + 3, z + 3 }, 0, 0 }), 0);
                }
    const long before = Plot_SkyCellReads();
    p.rebuildNow(nullptr);
    EXPECT_GT(Plot_SkyCellReads(), before);
    EXPECT_LE(Plot_SkyCellReads() - before, 44L * 44 * 44);
}
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
TEST(PlotSectionBuild, ByteForByteAgainstOldPath) {
    // (#3564) The snapshot + Section_Mesh path must produce exactly what the old buildSection path captured.
    const bool skyProbes = gSkyProbes;
    gSkyProbes = false; // same input for both builds: no sky-probe sampling
    Planetoid body("mesh-budget-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    PlotSet plots;
    Plot* p = plots.createAt(1u, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    ASSERT_GE(p->place({ PartType::Cube, { 5, 5, 5 }, 0, 0 }), 0);
    ASSERT_GE(p->place({ PartType::Slope, { 6, 5, 5 }, 0, 0 }), 0);
    ASSERT_GE(p->place({ PartType::Block, { 5, 6, 5 }, 0, 0 }), 0);
    Plot::SectionMeshCapture cap; // old path: buildSection into a capture
    p->testBuildSection({ 0, 0, 0 }, &cap);
    SectionInput in; // new path: snapshot, then mesh it
    ASSERT_TRUE(p->testSectionSnapshot({ 0, 0, 0 }, nullptr, in));
    SectionMeshOut out;
    Section_Mesh(in, out);
    EXPECT_EQ(out.pos, cap.pos);
    EXPECT_EQ(out.nrm, cap.nrm);
    EXPECT_EQ(out.col, cap.col);
    EXPECT_EQ(out.sky, cap.sky);
    EXPECT_EQ(out.glassRanges, cap.glassRanges);
    gSkyProbes = skyProbes;
}
TEST(PlotSectionBuild, ByteForByteProbesOnRoof) {
    // Probes ON (the default): a roof 11 cells above a top-of-section cube must dim its top face in both paths.
    const bool skyProbes = gSkyProbes;
    gSkyProbes = true;
    Planetoid body("mesh-budget-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    PlotSet plots;
    Plot* p = plots.createAt(1u, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    ASSERT_GE(p->place({ PartType::Cube, { 5, 15, 5 }, 0, 0 }), 0);
    ASSERT_GE(p->place({ PartType::Cube, { 5, 26, 5 }, 0, 0 }), 0);
    Plot::SectionMeshCapture cap;
    p->testBuildSection({ 0, 0, 0 }, &cap);
    SectionInput in;
    ASSERT_TRUE(p->testSectionSnapshot({ 0, 0, 0 }, nullptr, in));
    SectionMeshOut out;
    Section_Mesh(in, out);
    EXPECT_EQ(out.pos, cap.pos);
    EXPECT_EQ(out.nrm, cap.nrm);
    EXPECT_EQ(out.col, cap.col);
    EXPECT_EQ(out.sky, cap.sky);
    EXPECT_EQ(out.glassRanges, cap.glassRanges);
    gSkyProbes = skyProbes;
}
TEST(PlotSectionBuild, ByteForByteProbesOnOverhang) {
    // Probes ON: an overhang over only the x=5 column of a wall must dim that column more than x=6.
    const bool skyProbes = gSkyProbes;
    gSkyProbes = true;
    Planetoid body("mesh-budget-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    PlotSet plots;
    Plot* p = plots.createAt(1u, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    for (const Int3 c : { Int3{ 5, 5, 5 }, Int3{ 5, 6, 5 }, Int3{ 5, 7, 5 }, Int3{ 6, 5, 5 }, Int3{ 6, 6, 5 }, Int3{ 5, 8, 5 } })
        ASSERT_GE(p->place({ PartType::Cube, c, 0, 0 }), 0);
    Plot::SectionMeshCapture cap;
    p->testBuildSection({ 0, 0, 0 }, &cap);
    SectionInput in;
    ASSERT_TRUE(p->testSectionSnapshot({ 0, 0, 0 }, nullptr, in));
    SectionMeshOut out;
    Section_Mesh(in, out);
    EXPECT_EQ(out.pos, cap.pos);
    EXPECT_EQ(out.nrm, cap.nrm);
    EXPECT_EQ(out.col, cap.col);
    EXPECT_EQ(out.sky, cap.sky);
    EXPECT_EQ(out.glassRanges, cap.glassRanges);
    gSkyProbes = skyProbes;
}
TEST(PlotSectionBuild, ByteForByteProbesOnDistances15And16) {
    // Probes ON: (6,7,5) is hit only by the 1.5 probe sample and (5,21,5) only by the 16.0 sample,
    // so dropping either distance from the worker table breaks byte equality with the direct path.
    const bool skyProbes = gSkyProbes;
    gSkyProbes = true;
    Planetoid body("mesh-budget-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    PlotSet plots;
    Plot* p = plots.createAt(1u, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    for (const Int3 c : { Int3{ 5, 5, 5 }, Int3{ 6, 7, 5 }, Int3{ 5, 21, 5 } })
        ASSERT_GE(p->place({ PartType::Cube, c, 0, 0 }), 0);
    Plot::SectionMeshCapture cap;
    p->testBuildSection({ 0, 0, 0 }, &cap);
    SectionInput in;
    ASSERT_TRUE(p->testSectionSnapshot({ 0, 0, 0 }, nullptr, in));
    SectionMeshOut out;
    Section_Mesh(in, out);
    EXPECT_EQ(out.pos, cap.pos);
    EXPECT_EQ(out.nrm, cap.nrm);
    EXPECT_EQ(out.col, cap.col);
    EXPECT_EQ(out.sky, cap.sky);
    EXPECT_EQ(out.glassRanges, cap.glassRanges);
    gSkyProbes = skyProbes;
}
TEST(PlotSectionJobs, Random500ConvergesByteEqual) {
    // (#3564) 500 random edits through the worker path converge to byte-equal meshes vs the old path.
    setenv("RAYLIBGAME_SECTION_JOBS", "1", 1);
    const bool skyProbes = gSkyProbes;
    gSkyProbes = false; // deterministic sky for both paths
    Planetoid body("mesh-budget-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    PlotSet plots;
    Plot* p = plots.createAt(1u, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    std::mt19937 rng(6693);
    struct Int3Less { bool operator()(const Int3& a, const Int3& b) const { return a.x != b.x ? a.x < b.x : (a.y != b.y ? a.y < b.y : a.z < b.z); } };
    std::map<Int3, int, Int3Less> tracked; // cell -> part index, so a removal frees exactly that part
    const double budgets[3] = { 0.0, 1.0, 12.0 }; // ms, cycled per edit
    for (int step = 0; step < 500; ++step) {
        const Int3 cell{ (int)(rng() % 32), (int)(rng() % 32), (int)(rng() % 32) };
        if (tracked.count(cell) && (rng() % 2 == 0)) { // remove a tracked part
            ASSERT_TRUE(p->remove(tracked[cell]));
            tracked.erase(cell);
        } else if (!tracked.count(cell)) { // place Cube / Block / Slope, never on an occupied cell
            const PartType types[3] = { PartType::Cube, PartType::Block, PartType::Slope };
            const int idx = p->place({ types[rng() % 3], cell, 0, 0 });
            if (idx >= 0) tracked[cell] = idx;
        }
        plots.meshDirty(body, DVec3{ 0.0, 0.0, 0.0 }, Vector3{}, budgets[step % 3]);
        for (int extra = 0, extraDrains = (int)(rng() % 3); extra < extraDrains; ++extra) {
            plots.meshDirty(body, DVec3{ 0.0, 0.0, 0.0 }, Vector3{}, budgets[(step + extra + 1) % 3]);
            std::this_thread::yield(); // workers run below normal priority: let them run
        }
    }
    for (int i = 0; i < 50; ++i) { // drain: no-budget calls until nothing is dirty
        plots.meshDirty(body, DVec3{ 0.0, 0.0, 0.0 }, Vector3{}, 1e9);
        std::this_thread::yield(); // workers run below normal priority: let them run
        std::this_thread::sleep_for(std::chrono::milliseconds(1)); // yield alone does not schedule lower-priority workers
        bool clean = p->dirtySectionCount() == 0;
        for (const auto& kv : tracked) clean = clean && !p->sectionDirtyAt(kv.first);
        if (clean) break;
    }
    ASSERT_EQ(p->dirtySectionCount(), 0);
    for (const auto& kv : tracked) EXPECT_FALSE(p->sectionDirtyAt(kv.first));
    for (const Int3 key : p->testSectionKeys()) {
        if (p->sectionCellCount(key) <= 0) continue;
        Plot::SectionMeshCapture cap; // old path
        p->testBuildSection(key, &cap);
        SectionInput in; // new path
        ASSERT_TRUE(p->testSectionSnapshot(key, nullptr, in)) << "key " << key.x << "," << key.y << "," << key.z;
        SectionMeshOut out;
        Section_Mesh(in, out);
        EXPECT_EQ(out.pos, cap.pos) << "key " << key.x << "," << key.y << "," << key.z;
        EXPECT_EQ(out.nrm, cap.nrm) << "key " << key.x << "," << key.y << "," << key.z;
        EXPECT_EQ(out.col, cap.col) << "key " << key.x << "," << key.y << "," << key.z;
        EXPECT_EQ(out.sky, cap.sky) << "key " << key.x << "," << key.y << "," << key.z;
        EXPECT_EQ(out.glassRanges, cap.glassRanges) << "key " << key.x << "," << key.y << "," << key.z;
    }
    gSkyProbes = skyProbes;
    unsetenv("RAYLIBGAME_SECTION_JOBS");
}
TEST(PlotSectionJobs, DragEditEveryFrame60) {
    // (#3564) A drag placing one cube per frame for 60 frames drains clean under a 12 ms budget.
    setenv("RAYLIBGAME_SECTION_JOBS", "1", 1);
    Planetoid body("mesh-budget-test", DVec3{ 0.0, 0.0, 0.0 }, Vector3{ 0.0f, 0.0f, 0.0f }, 1.0f, 7u, 20.0f);
    PlotSet plots;
    Plot* p = plots.createAt(1u, Vector3{ 1000.0f, 0.0f, 0.0f });
    ASSERT_NE(p, nullptr);
    Int3 last{ 0, 5, 5 };
    for (int frame = 0; frame < 60; ++frame) {
        const Int3 cell{ frame % 16, 5, 5 };
        const int existing = p->partAt(cell);
        if (existing >= 0) ASSERT_TRUE(p->remove(existing)); // revisiting a cell: clear it first
        ASSERT_GE(p->place({ PartType::Cube, cell, 0, 0 }), 0);
        last = cell;
        plots.meshDirty(body, DVec3{ 0.0, 0.0, 0.0 }, Vector3{}, 12.0);
    }
    for (int i = 0; i < 2000 && (p->dirtySectionCount() != 0 || p->sectionDirtyAt(last)); ++i) {
        plots.meshDirty(body, DVec3{ 0.0, 0.0, 0.0 }, Vector3{}, 12.0);
        std::this_thread::yield(); // workers run below normal priority: let them run
        std::this_thread::sleep_for(std::chrono::milliseconds(1)); // yield alone does not schedule lower-priority workers
    }
    EXPECT_EQ(p->dirtySectionCount(), 0);
    unsetenv("RAYLIBGAME_SECTION_JOBS");
}
#endif
