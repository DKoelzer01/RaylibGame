#include "plots.h"
#include "glcaps.h"
#include "gpumem.h"
#include "worldtypes.h"
#include "machinetiers.h"
#include "multiblock.h"
#include "translucent.h"
#include "freecatalog.h"
#include "freegeom.h"

#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <map>
#include <mutex>
#include <string>
#include <set>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <sstream>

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
        case PartType::Distillery: return "distillery"; case PartType::EssenceTank: return "essence tank"; case PartType::Cauldron: return "cauldron"; // (#1254)
        case PartType::Ladder: return "ladder"; // (#1105)
        case PartType::Lever: return "lever"; // (#1641 slice 2c)
        case PartType::Shrine: return "shrine"; // (#2402)
        case PartType::TransmutationCircle: return "transmutation circle"; // (#2391)
        case PartType::TransmutationChamberLv: return "LV transmutation chamber"; // (#2392)
        case PartType::TransmutationChamberMv: return "MV transmutation chamber";
        case PartType::Hatch: return "hatch"; case PartType::Airlock: return "airlock"; // (#1275)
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
        default: return "?";
    }
}
int PartCostCount(PartType t) {
    switch (t) {
        case PartType::Block: return 4;
        case PartType::Beam2: return 2; // beams are placed as single cubes (#200): one item a cell, as a cube
        case PartType::Beam4: return 4;
        case PartType::Beam8: return 8;
        default: return 1; // cube, slope, corner; connectors and machines: one of their own item
    }
}
const char* PartMachineName(PartType t) {
    switch (t) {
        case PartType::Chest: return "chest";
        case PartType::Generator: return "generator";
        case PartType::Furnace: return "furnace";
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
        case PartType::FusionReactor: return "fusion_reactor";
        case PartType::MassDriver: return "mass_driver";
        case PartType::Millstone: return "millstone"; // (#1269) rotation-driven
        case PartType::Saw: return "mechanical_saw";
        case PartType::Press: return "mechanical_press";
        case PartType::SteamEngine: return "steam_engine"; // (#1271 L3)
        case PartType::Dynamo: return "dynamo";
        case PartType::Motor: return "electric_motor";
        case PartType::ManaMixer: return "mana_mixer"; case PartType::InfusionCoil: return "infusion_coil"; // (#2393)
        case PartType::TransmutationCircle: return "transmutation_circle"; // (#2391)
        case PartType::TransmutationChamberLv: return "transmutation_chamber_lv"; // (#2392)
        case PartType::TransmutationChamberMv: return "transmutation_chamber_mv";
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
        case PartType::Torch: return "torch"; // placed from the hand (#218)
        case PartType::Snare: return "snare"; // placed from the hand (#176)
        case PartType::Bed: return "bed"; // (#800)
        case PartType::Shrine: return "shrine"; // (#2402) placed from the hand
        case PartType::Hatch: return "hatch"; case PartType::Airlock: return "airlock"; // (#1275) placed from the hand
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
    };
}
int BuildMaterialCount() { return (int)(sizeof(kBuildMaterials) / sizeof(kBuildMaterials[0])); }
const BuildMaterial& GetBuildMaterial(int i) { return kBuildMaterials[std::clamp(i, 0, BuildMaterialCount() - 1)]; }
int BuildMaterialForItem(const char* item) {
    for (int i = 0; i < BuildMaterialCount(); ++i) if (strcmp(kBuildMaterials[i].item, item) == 0) return i;
    return -1;
}
const char* PartItem(const Part& p) {
    if (IsShape(p.type)) return GetBuildMaterial(p.material).item;
    if (IsMultiblockPart(p.type)) { const char* id = Multiblock_PartItem(p.type, p.material); if (*id) return id; } // (#1429)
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
        case PartType::Distillery: return { 160, 120, 80, 255 }; case PartType::EssenceTank: return { 170, 190, 200, 255 }; case PartType::Cauldron: return { 60, 60, 66, 255 }; // (#1254) copper, glass, iron
        case PartType::Ladder: return { 160, 115, 70, 255 }; // (#1105) planks
        case PartType::Lever: return { 74, 70, 66, 255 }; // (#1641 slice 2c) dark iron
        case PartType::Shrine: return { 176, 170, 200, 255 }; // (#2402) pale stone with a violet cast
        case PartType::Hatch: return { 150, 156, 164, 255 }; case PartType::Airlock: return { 196, 150, 70, 255 }; // (#1275) pale steel; amber-marked
        case PartType::RuinCache: return { 96, 84, 62, 255 }; // (#2072) old bronze-banded iron
        case PartType::FusionReactor: return { 200, 110, 240, 255 };
        case PartType::MassDriver: return { 150, 160, 185, 255 };
        case PartType::HandPump: return { 120, 90, 60, 255 };
        case PartType::Torch: return { 120, 85, 55, 255 };
        case PartType::Snare: return { 150, 120, 80, 255 };
        case PartType::Bed: return { 150, 62, 52, 255 }; // a red blanket (#800)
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

// Surface pattern of a part (parts.fs draws it procedurally; the id rides in the vertex colour's alpha).
enum PartPattern : unsigned char {
    PatConcrete = 0, PatStone, PatMetal, PatGlass, PatDirt, PatTiles, PatPlanks, PatPolished, PatBrick, PatPlaster,
    PatGem, PatLog, PatClay, PatIce, PatCoal, PatLamp, PatMarble, PatLadder, // PatLadder (#1105): rails and rungs, the rest cut away (parts.fs)
    PatMachine = 20, PatConveyor, PatCable, PatFarmland, PatHull
};
static unsigned char PartPatternOf(const Part& p) {
    if (IsShape(p.type)) {
        const std::string item = GetBuildMaterial(p.material).item;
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
        return PatConcrete;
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
        case PartType::Ladder: return PatLadder; // (#1105)
        case PartType::Lever: return PatMetal; // (#1641 slice 2c)
        case PartType::Shrine: return PatStone; // (#2402)
        case PartType::Hatch: case PartType::Airlock: return PatMetal; // (#1275)
        case PartType::RuinCache: return PatMetal; // (#2072)
        case PartType::ClaimBanner: return PatPlanks; case PartType::ClaimBanner2: case PartType::ClaimBanner3: case PartType::ClaimBanner4: return PatMetal; // (#343)
        case PartType::Meteorite: return PatCoal; // dark, pitted
        case PartType::PressurePlate: return PatStone;
        case PartType::GasVent: return PatMetal;
        case PartType::Gearbox: case PartType::StressGauge: case PartType::Saw: case PartType::Press: case PartType::Lathe: case PartType::Wiremill: case PartType::TripHammer: case PartType::Mixer: case PartType::RotarySieve: case PartType::RotaryPump: case PartType::BoreholeRig: return PatPlanks; // (#1269) wooden frames
        case PartType::Millstone: return PatStone;
        default: return IsRocketPart(p.type) ? PatHull : PatMachine;
    }
}
bool PartBlocksSky(const Part& p) { return IsShape(p.type) && PartPatternOf(p) != PatGlass; } // (#908)

// Cells of a part in part space, each with its shape.
static void PartCells(PartType t, std::vector<std::pair<Int3, CellShape>>& out) {
    out.clear();
    CellShape full;
    switch (t) {
        case PartType::Cube: case PartType::Conveyor: case PartType::Cable: case PartType::Guidance: case PartType::LandingLeg: case PartType::Pipe: case PartType::Outlet:
        case PartType::Gearbox: case PartType::StressGauge: // (#1269)
        case PartType::RuinCache: // (#2072) a 0.5 m strongbox (every kind, for now)
        case PartType::Bellows: case PartType::Anvil: // (#1271 L2) one cell each
            out.push_back({ { 0, 0, 0 }, full }); break;
        case PartType::Shaft: case PartType::Cogwheel: case PartType::LargeCogwheel: case PartType::HandCrank: case PartType::Windmill: { // (#1269) the whole cell, but not "full":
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
            out.push_back({ { 0, 0, 0 }, full });
            break;
        case PartType::Block: case PartType::Chest: case PartType::Generator: case PartType::Furnace: case PartType::Macerator: case PartType::Battery:
        case PartType::Kiln: case PartType::CokeOven: case PartType::BlastFurnace: case PartType::Boiler:
        case PartType::ForgeHammer: case PartType::AlloySmelter: case PartType::SteamMacerator:
        case PartType::RocketEngine: case PartType::FuelTank: case PartType::Cockpit: case PartType::Cabin: case PartType::StationCore:
        case PartType::OreWasher: case PartType::Centrifuge: case PartType::WaterPump: case PartType::MvGenerator: case PartType::Electrolyzer:
        case PartType::ChemicalReactor: case PartType::Miner: case PartType::HvGenerator: case PartType::ArcFurnace: case PartType::Refinery:
        case PartType::PrecisionAssembler: case PartType::FusionReactor: case PartType::MassDriver: case PartType::HandPump: case PartType::Meteorite:
        case PartType::LvLab: case PartType::MvLab: case PartType::HvLab: case PartType::SteamLab: // (#1193; #1271 L6)
        case PartType::ResearchTable: case PartType::ManaSiphon: case PartType::ManaDynamo: // (#1252)
        case PartType::Distillery: case PartType::EssenceTank: case PartType::Cauldron: // (#1254)
        case PartType::ManaMixer: case PartType::InfusionCoil: // (#2393)
        case PartType::TransmutationCircle: // (#2391)
        case PartType::TransmutationChamberLv: case PartType::TransmutationChamberMv: // (#2392)
        case PartType::Millstone: case PartType::Saw: case PartType::Press: case PartType::Lathe: case PartType::Wiremill: case PartType::TripHammer: case PartType::Mixer: case PartType::RotarySieve: case PartType::RotaryPump: // (#1269, #1614, #1734)
        case PartType::Bloomery: // (#1271 L2)
        case PartType::SteamAssembler: // (#1271 L6b-2)
        case PartType::LvAssembler: // (#1271 L6c)
        case PartType::Compressor: case PartType::Cutter: // (#1427 L7e)
        case PartType::BoreholeRig: case PartType::LvBoreholeRig: // (#2071)
        case PartType::SteamEngine: case PartType::Dynamo: case PartType::Motor: // (#1271 L3)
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
    for (const auto& c : fp) out.push_back({ PartType::Cube, c.first, 0, beam.material });
}

bool Plot::canPlace(const Part& p) const {
    std::vector<std::pair<Int3, CellShape>> fp;
    Footprint(p, fp);
    for (const auto& c : fp) if (cells.count(c.first)) return false;
    return true;
}

int Plot::place(const Part& p) {
    if (!canPlace(p)) return -1;
    std::vector<std::pair<Int3, CellShape>> fp;
    Footprint(p, fp);
    const int idx = (int)parts.size();
    parts.push_back(p);
    for (const auto& c : fp) { cells[c.first] = { idx, c.second }; markDirty(c.first); changedCells.push_back(c.first); growBox(c.first); }
    ++livePartCount;
    ++version;
    return idx;
}

bool Plot::remove(int idx) {
    if (idx < 0 || idx >= (int)parts.size() || parts[idx].type == PartType::Count) return false;
    freeDropped.clear(); freeSpilled.clear(); // (#3289) only this call's drops: callers that ignore them must not leave them for the next remover
    std::vector<std::pair<Int3, CellShape>> fp;
    Footprint(parts[idx], fp);
    for (const auto& c : fp) { cells.erase(c.first); markDirty(c.first); changedCells.push_back(c.first); }
    // (#3289 P10) objects resting on the removed part's cells drop with it: into freeDropped for the caller to refund
    const size_t kept0 = freeObjs.size();
    for (size_t i = 0; i < freeObjs.size();) {
        bool rests = false;
        for (const auto& c : fp) if (freeObjs[i].anchor == c.first) { rests = true; break; }
        if (!rests) { ++i; continue; }
        freeDropped.push_back(freeObjs[i]);
        const auto sit = freeStore.find(freeObjs[i].id); // (#3289 P11) the object's cells spill with it
        if (sit != freeStore.end()) {
            for (const InvSlot& s : sit->second) if (!s.empty()) freeSpilled.push_back(s);
            freeStore.erase(sit);
        }
        freeObjs.erase(freeObjs.begin() + (long)i);
    }
    if (freeObjs.size() != kept0) ++freeVersion;
    rebuildBox(); // (#2733) one pass over the cells: removals are rare next to the queries
    parts[idx].type = PartType::Count;
    damage.erase(idx);
    --livePartCount;
    ++version;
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
    for (const auto& c : b) { cells[c.first] = { idx, c.second }; markDirty(c.first); changedCells.push_back(c.first); }
    ++version;
    return true;
}

void Plot::growBox(Int3 c) {
    if (boxMin.x > boxMax.x) { boxMin = boxMax = c; return; }
    boxMin = { std::min(boxMin.x, c.x), std::min(boxMin.y, c.y), std::min(boxMin.z, c.z) };
    boxMax = { std::max(boxMax.x, c.x), std::max(boxMax.y, c.y), std::max(boxMax.z, c.z) };
}
void Plot::rebuildBox() {
    boxMin = { 1, 1, 1 }; boxMax = { 0, 0, 0 };
    for (const auto& kv : cells) growBox(kv.first);
}
bool Plot::boxOverlaps(Vector3 p, float rc) const {
    // Exactly the cell range collideCells and touchesPart loop over, so skipping on false changes no result.
    return (int)floorf(p.x + rc) >= boxMin.x && (int)floorf(p.x - rc) <= boxMax.x &&
           (int)floorf(p.y + rc) >= boxMin.y && (int)floorf(p.y - rc) <= boxMax.y &&
           (int)floorf(p.z + rc) >= boxMin.z && (int)floorf(p.z - rc) <= boxMax.z;
}

int Plot::partAt(Int3 c) const {
    auto it = cells.find(c);
    return it == cells.end() ? -1 : it->second.part;
}

static Int3 SectionOf(Int3 c) {
    auto fd = [](int a) { return a >= 0 ? a / kSectionCells : -((-a + kSectionCells - 1) / kSectionCells); };
    return { fd(c.x), fd(c.y), fd(c.z) };
}

void Plot::markDirty(Int3 cell) {
    // The cell's section, and neighbours' sections when it sits on a section face (face culling).
    for (int a = 0; a < 7; ++a) {
        Int3 c = cell;
        if (a == 1) c.x--; else if (a == 2) c.x++; else if (a == 3) c.y--; else if (a == 4) c.y++; else if (a == 5) c.z--; else if (a == 6) c.z++;
        sections[SectionOf(c)].dirty = true;
    }
}

// The shape of the part cell at c (full cube if none / for full parts).
static bool CellShapeAt(const Plot& plot, Int3 c, CellShape& shape) {
    auto it = plot.cells.find(c);
    if (it == plot.cells.end()) return false;
    shape = it->second.shape;
    return true;
}

namespace {
    // Clip a convex polygon by the half-space dot(n, p) <= d.
    void Clip(std::vector<Vector3>& poly, Vector3 n, float d) {
        if (poly.empty()) return;
        std::vector<Vector3> out;
        for (size_t i = 0; i < poly.size(); ++i) {
            const Vector3 a = poly[i], b = poly[(i + 1) % poly.size()];
            const float da = Vector3DotProduct(n, a) - d, db = Vector3DotProduct(n, b) - d;
            if (da <= 0.0f) out.push_back(a);
            if ((da < 0.0f && db > 0.0f) || (da > 0.0f && db < 0.0f)) out.push_back(Vector3Lerp(a, b, da / (da - db)));
        }
        poly.swap(out);
    }
    const Vector3 kFaceN[6] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };
    const Int3 kFaceD[6] = { { -1, 0, 0 }, { 1, 0, 0 }, { 0, -1, 0 }, { 0, 1, 0 }, { 0, 0, -1 }, { 0, 0, 1 } };
    std::vector<Vector3> CubeFace(int f) {
        // Corners of face f of the unit cube, counter-clockwise seen from outside.
        switch (f) {
            case 0: return { { 0, 0, 0 }, { 0, 0, 1 }, { 0, 1, 1 }, { 0, 1, 0 } };
            case 1: return { { 1, 0, 0 }, { 1, 1, 0 }, { 1, 1, 1 }, { 1, 0, 1 } };
            case 2: return { { 0, 0, 0 }, { 1, 0, 0 }, { 1, 0, 1 }, { 0, 0, 1 } };
            case 3: return { { 0, 1, 0 }, { 0, 1, 1 }, { 1, 1, 1 }, { 1, 1, 0 } };
            case 4: return { { 0, 0, 0 }, { 0, 1, 0 }, { 1, 1, 0 }, { 1, 0, 0 } };
            default: return { { 0, 0, 1 }, { 1, 0, 1 }, { 1, 1, 1 }, { 0, 1, 1 } };
        }
    }
    float PolyArea(const std::vector<Vector3>& p) {
        Vector3 s = { 0, 0, 0 };
        for (size_t i = 0; i < p.size(); ++i) s = Vector3Add(s, Vector3CrossProduct(p[i], p[(i + 1) % p.size()]));
        return 0.5f * Vector3Length(s);
    }
    void EmitPoly(const std::vector<Vector3>& poly, Vector3 n, Vector3 base, Color col,
                  std::vector<float>& pos, std::vector<float>& nrm, std::vector<unsigned char>& colr) {
        if (poly.size() < 3) return;
        // Order the fan so its winding faces n in render space. The plot frame (east, up, north =
        // up x east) is left-handed, which mirrors winding, so the fan winds clockwise about n here.
        Vector3 cr = Vector3CrossProduct(Vector3Subtract(poly[1], poly[0]), Vector3Subtract(poly[2], poly[0]));
        const bool flip = Vector3DotProduct(cr, n) > 0.0f;
        for (size_t i = 1; i + 1 < poly.size(); ++i) {
            const Vector3 tri[3] = { poly[0], flip ? poly[i + 1] : poly[i], flip ? poly[i] : poly[i + 1] };
            for (const Vector3& v : tri) {
                const Vector3 p = Vector3Scale(Vector3Add(base, v), kCellSize);
                pos.insert(pos.end(), { p.x, p.y, p.z });
                nrm.insert(nrm.end(), { n.x, n.y, n.z });
                colr.insert(colr.end(), { col.r, col.g, col.b, col.a });
            }
        }
    }
}

void CellShapeFaces(const CellShape& shape, std::vector<std::vector<Vector3>>& out) {
    out.clear();
    // The cube's faces clipped by the shape's planes, then the caps on those planes (as Plot::buildSection meshes them).
    for (int f = 0; f < 6; ++f) {
        std::vector<Vector3> poly = CubeFace(f);
        for (int i = 0; i < shape.planes; ++i) Clip(poly, shape.n[i], shape.d[i]);
        if (poly.size() >= 3) out.push_back(poly);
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
        for (int j = 0; j < shape.planes; ++j) if (j != i) Clip(poly, shape.n[j], shape.d[j]);
        if (poly.size() >= 3) out.push_back(poly);
    }
}

void Plot::remeshAll() {
    for (auto& kv : sections) kv.second.dirty = true;
}

void Plot::rebuildDirty(const PlanetField* field) {
    std::unordered_map<Int3, std::vector<Int3>> byDirty;
    bool any = false;
    for (auto& kv : sections) if (kv.second.dirty) { byDirty[kv.first]; any = true; }
    if (!any) return;
    for (const auto& kv : cells) {
        auto it = byDirty.find(SectionOf(kv.first));
        if (it != byDirty.end()) it->second.push_back(kv.first);
    }
    for (auto& kv : byDirty) buildSection(kv.first, sections[kv.first], kv.second, field);
}

// A section mesh in the parts' vertex format (parts.vs): positions and normals, colour (alpha = pattern), texcoord = buried.
static void UploadPartsMesh(Mesh& m, const std::vector<float>& p, const std::vector<float>& n, const std::vector<unsigned char>& cl, const std::vector<float>& sk) {
    if (p.empty()) return;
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
}

void Plot::buildSection(Int3 key, Section& s, const std::vector<Int3>& sectionCells, const PlanetField* field) {
    if (s.mesh.vaoId) UnloadMesh(s.mesh);
    if (s.glass.vaoId) UnloadMesh(s.glass);
    s.mesh = Mesh{};
    s.glass = Mesh{};
    s.dirty = false;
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
                    auto it = cells.find(qc);
                    if (it == cells.end()) continue;
                    const Part& bp = parts[it->second.part];
                    if (IsShape(bp.type) && PartPatternOf(bp) != PatGlass) { blocked = true; break; }
                }
                if (!blocked) open += w;
            }
            return std::min(cellSky, total > 0.0f ? open / total : 1.0f);
        };
        size_t emitted = pos.size() / 3;
        auto pushSky = [&](float fs) { for (size_t v = emitted; v < pos.size() / 3; ++v) { sky.push_back(1.0f - fs); sky.push_back(1.0f - cellSky); } emitted = pos.size() / 3; };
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
            auto it = cells.find(Int3{ (int)floorf(q.x), (int)floorf(q.y), (int)floorf(q.z) });
            if (it == cells.end()) return false;
            const Part& bp = parts[it->second.part];
            return IsShape(bp.type) && PartPatternOf(bp) != PatGlass;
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
            const bool axis = fabsf(fabsf(n.x) + fabsf(n.y) + fabsf(n.z) - 1.0f) < 1e-3f; // an axis-aligned face
            const Vector3 t1 = fabsf(n.x) > 0.5f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 };
            const Vector3 t2 = Vector3CrossProduct(n, t1);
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
                fs *= cornerAo(vp, faceMid, n); // (#933)
                sky.push_back(1.0f - fs); sky.push_back(1.0f - cellSky);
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
        Color color = IsShape(pp.type) ? GetBuildMaterial(pp.material).color : PartColor(pp.type);
        if (!IsShape(pp.type) && pp.material > 0 && IsMachine(pp.type)) { // (#1427 L7d) a tiered variant: tinted toward its tier's colour
            const Color tc = MachineTiers_Color(MachineTiers_PartTier(pp.type, pp.material, 0));
            color = { (unsigned char)((color.r + tc.r) / 2), (unsigned char)((color.g + tc.g) / 2), (unsigned char)((color.b + tc.b) / 2), color.a };
        }
        if (GateSolid(pp)) color = GatePortcullis(pp) ? Color{ 52, 52, 58, 255 } : Color{ 74, 70, 66, 255 }; // (#1641) a vault door: dark iron; a portcullis: darker bars
        if (pp.type == PartType::Block && IsShape(pp.type)) color = { (unsigned char)(color.r * 0.92f), (unsigned char)(color.g * 0.92f), (unsigned char)(color.b * 0.92f), 255 };
        color.a = PartPatternOf(pp); // the surface pattern id (parts.fs)
        const Vector3 base = { (float)(c.x - lo.x), (float)(c.y - lo.y), (float)(c.z - lo.z) };
        const bool glassCell = splitGlass && isGlassCell(c);
        // Cube faces, clipped by the shape's planes; full faces against a full neighbour are hidden, except (#2581) an
        // opaque face behind a glass neighbour, which is seen through it.
        for (int f = 0; f < 6; ++f) {
            std::vector<Vector3> poly = CubeFace(f);
            for (int i = 0; i < shape.planes; ++i) Clip(poly, shape.n[i], shape.d[i]);
            if (poly.size() < 3) continue;
            if (PolyArea(poly) > 0.999f) {
                CellShape ns;
                const Int3 nc = { c.x + kFaceD[f].x, c.y + kFaceD[f].y, c.z + kFaceD[f].z };
                if (CellShapeAt(*this, nc, ns) && ns.full && (glassCell || !splitGlass || !isGlassCell(nc))) continue;
            }
            const float shade = f == 3 ? 1.0f : f == 2 ? 0.7f : 0.85f + 0.05f * (f & 1);
            Color fc = { (unsigned char)(color.r * shade), (unsigned char)(color.g * shade), (unsigned char)(color.b * shade), color.a };
            const Vector3 faceMid = Vector3Add(cellLo, polyCentre(poly));
            if (partAo && poly.size() == 4) {
                // (#933) A quad's fan runs along the 0-2 diagonal; when the other pair of corners is the less occluded one,
                // start the fan one corner on so the diagonal joins those (else the AO spreads into a wedge over the quad).
                float ao[4];
                for (int k = 0; k < 4; ++k) ao[k] = cornerAo(Vector3Add(cellLo, poly[k]), faceMid, kFaceN[f]);
                if (ao[1] + ao[3] > ao[0] + ao[2]) std::rotate(poly.begin(), poly.begin() + 1, poly.end());
            }
            EmitPoly(poly, kFaceN[f], base, fc, pos, nrm, col);
            pushSkyVerts(faceMid, kFaceN[f]);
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
            for (int j = 0; j < shape.planes; ++j) if (j != i) Clip(poly, shape.n[j], shape.d[j]);
            EmitPoly(poly, n, base, color, pos, nrm, col);
            if (!poly.empty()) pushSkyVerts(Vector3Add(cellLo, polyCentre(poly)), n); else pushSky(cellSky);
        }
        pushSky(cellSky); // anything emitted without a face of its own; "buried" = 1 - sky (meshes without it read 0 = open)
        if (glassCell && pos.size() / 3 > firstVertex) glassRanges.push_back({ firstVertex, pos.size() / 3 });
    }
    if (pos.empty()) return;
    // Split the vertices (whole triangles: cells emit triangle lists) into the opaque and the glass mesh.
    const auto upload = UploadPartsMesh;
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
    for (auto& kv : freeSections) if (kv.second.mesh.vaoId) UnloadMesh(kv.second.mesh);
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

namespace { FreeDrawStats gFreeStats; } // (#3289 P7) FreeDraw_Stats

void Plot::draw(const Planetoid& body, const RenderContext& ctx, Shader shader) {
    static Material material = LoadMaterialDefault();
    material.shader = shader;
    const Texture2D tiles = PartTiles();
    if (tiles.id) material.maps[MATERIAL_MAP_DIFFUSE].texture = tiles;
    rebuildDirty(dynamic_cast<const PlanetField*>(body.field.get()));
    const float half = kSectionCells * kCellSize * 0.5f;
    const Matrix view = rlGetMatrixModelview();
    const Matrix inv = MatrixInvert(view);
    const Vector3 eye = { inv.m12, inv.m13, inv.m14 }; // render space
    for (auto& kv : sections) {
        if (!kv.second.mesh.vaoId && !kv.second.glass.vaoId) continue;
        const Matrix model = PlotSectionModel(*this, body, ctx, kv.first);
        // Cull sections outside the view (a big factory has hundreds of them).
        const Vector3 centre = Vector3Transform({ half, half, half }, model);
        if (ctx.frustum && frustumCullingEnabled && !ctx.frustum->sphereVisible(centre, half * 1.7321f)) continue;
        if (kv.second.mesh.vaoId) {
            DrawMesh(kv.second.mesh, material, model);
            if (ctx.drawCalls) ++*ctx.drawCalls;
        }
        if (kv.second.glass.vaoId) {
            // (#2581) Drawn later, sorted with the other translucent items. The flush runs after other passes changed the
            // shader's texture units, so it binds the lighting again; parts.fs blends while `translucent` is 1.
            const Mesh glass = kv.second.glass;
            const std::function<void(Shader&)> bind = ctx.bindSunLighting;
            int* calls = ctx.drawCalls;
            Translucent_Submit(Vector3DistanceSqr(centre, eye), [glass, shader, bind, model, calls] {
                Shader sh = shader;
                material.shader = sh;
                rlEnableShader(sh.id);
                if (bind) bind(sh);
                const int on = 1, off = 0;
                const int loc = GetShaderLocation(sh, "translucent");
                SetShaderValue(sh, loc, &on, SHADER_UNIFORM_INT);
                DrawMesh(glass, material, model);
                SetShaderValue(sh, loc, &off, SHADER_UNIFORM_INT);
                if (calls) ++*calls;
            });
        }
    }
    // (#3289 P7) Free objects: their section meshes, lit as the parts are (same shader, same section matrix built in double).
    if (freeBuiltVersion != freeVersion) rebuildFree(dynamic_cast<const PlanetField*>(body.field.get()));
    for (auto& kv : freeSections) {
        const Matrix model = PlotSectionModel(*this, body, ctx, kv.first);
        const Vector3 centre = Vector3Transform({ half, half, half }, model);
        // An object belongs to the section its centre is in and reaches up to ~1 m out of it (the largest catalog box).
        if (ctx.frustum && frustumCullingEnabled && !ctx.frustum->sphereVisible(centre, half * 1.7321f + 1.0f)) continue;
        DrawMesh(kv.second.mesh, material, model);
        if (ctx.drawCalls) ++*ctx.drawCalls;
        ++gFreeStats.drawCalls;
        gFreeStats.trianglesDrawn += kv.second.mesh.triangleCount;
    }
}

void Plot::drawDepth(const Planetoid& body, const RenderContext& ctx, Material& depth) {
    rebuildDirty(dynamic_cast<const PlanetField*>(body.field.get()));
    for (auto& kv : sections) { // (#2581) the opaque mesh only: glass casts no sun shadow (GUESS on #2479)
        if (kv.second.mesh.vaoId) DrawMesh(kv.second.mesh, depth, PlotSectionModel(*this, body, ctx, kv.first));
    }
    // (#3289 P7) Free objects cast into the near cascade only (the design study: small decor; ~3 cm texels).
    if (ctx.shadowCascade != 0) return;
    if (freeBuiltVersion != freeVersion) rebuildFree(dynamic_cast<const PlanetField*>(body.field.get()));
    const float half = kSectionCells * kCellSize * 0.5f;
    for (auto& kv : freeSections) {
        const Matrix model = PlotSectionModel(*this, body, ctx, kv.first);
        if (ctx.frustum && !ctx.frustum->sphereVisible(Vector3Transform({ half, half, half }, model), half * 1.7321f + 1.0f)) continue;
        DrawMesh(kv.second.mesh, depth, model);
        ++gFreeStats.depthCalls;
    }
}

// ---------------------------------------------------------------------------------------------
// (#3289 P7) Free objects: meshes
// ---------------------------------------------------------------------------------------------

namespace {

// The shape a free object draws as, in its own frame (metres, centred on its position): for version 1 its catalog box as
// six quads with outward normals. A per-kind .glb (art work, later) replaces this one function.
void FreeKindShape(const FreeKind& k, std::vector<std::array<Vector3, 4>>& quads, std::vector<Vector3>& normals) {
    quads.clear();
    normals.clear();
    for (int f = 0; f < 6; ++f) {
        const std::vector<Vector3> unit = CubeFace(f); // the unit cube [0, 1]^3
        std::array<Vector3, 4> q;
        for (int i = 0; i < 4; ++i) q[i] = { (unit[i].x - 0.5f) * k.box[0], (unit[i].y - 0.5f) * k.box[1], (unit[i].z - 0.5f) * k.box[2] };
        quads.push_back(q);
        normals.push_back(kFaceN[f]);
    }
}

// Its colour, with the parts' surface pattern id (parts.fs) in alpha. GUESS colours until the art pass gives models.
Color FreeKindLook(const FreeKind& k) {
    struct Look { const char* name; Color c; };
    static const Look kLooks[] = {
        { "crate", { 150, 108, 64, PatPlanks } },  { "barrel", { 118, 80, 48, PatPlanks } }, { "lantern", { 64, 64, 70, PatMetal } },
        { "candle", { 236, 228, 204, PatConcrete } }, { "table", { 136, 96, 58, PatPlanks } }, { "book_pile", { 132, 42, 38, PatConcrete } },
    };
    for (const Look& l : kLooks) if (k.name == l.name) return l.c;
    return { 168, 166, 158, PatConcrete };
}

// v turned by the unit quaternion q (x, y, z, w).
Vector3 QRotate(const float q[4], Vector3 v) {
    const Vector3 u = { q[0], q[1], q[2] };
    const Vector3 t = Vector3Scale(Vector3CrossProduct(u, v), 2.0f);
    return Vector3Add(Vector3Add(v, Vector3Scale(t, q[3])), Vector3CrossProduct(u, t));
}
}

const FreeDrawStats& FreeDraw_Stats() { return gFreeStats; }

void Plot::rebuildFree(const PlanetField* field) {
    const bool had = !freeSections.empty();
    for (auto& kv : freeSections) if (kv.second.mesh.vaoId) UnloadMesh(kv.second.mesh);
    freeSections.clear();
    freeBuiltVersion = freeVersion;
    if (freeObjs.empty()) { if (had) ++gFreeStats.rebuilds; return; }
    const auto t0 = std::chrono::steady_clock::now();
    struct Buf { std::vector<float> pos, nrm, sky; std::vector<unsigned char> col; int objects = 0; };
    std::unordered_map<Int3, Buf> bufs;
    std::vector<std::array<Vector3, 4>> quads;
    std::vector<Vector3> normals;
    std::vector<Vector3> poly(4);
    const float sec = kSectionCells * kCellSize;
    for (const FreeObj& o : freeObjs) {
        const FreeKind* k = FreeCatalog_Get(o.kind);
        if (!k) continue;
        const Vector3 c = { o.pos[0] / 128.0f, o.pos[1] / 128.0f, o.pos[2] / 128.0f }; // plot metres
        const Int3 key = SectionOf(cellAt(c));
        Buf& b = bufs[key];
        const Vector3 rel = { c.x - key.x * sec, c.y - key.y * sec, c.z - key.z * sec }; // section-local, as parts.vs wants
        float q[4];
        FreeRot_Decode(o.rot, q);
        // Sky exposure at the centre, the parts' rule (#216): buried objects take no sky ambient.
        float cellSky = 1.0f;
        if (field) {
            const Vector3 bc = toBody(c);
            const float len = Vector3Length(bc);
            if (len > 1.0f) field->materialSky(bc, 1.0f, 1.0f, Vector3Scale(bc, 1.0f / len), cellSky);
        }
        const Color base = FreeKindLook(*k);
        FreeKindShape(*k, quads, normals);
        for (size_t i = 0; i < quads.size(); ++i) {
            const Vector3 n = QRotate(q, normals[i]);
            for (int j = 0; j < 4; ++j) poly[j] = Vector3Scale(Vector3Add(rel, QRotate(q, quads[i][j])), 1.0f / kCellSize); // EmitPoly works in cells
            const float shade = 0.85f + 0.15f * n.y; // the parts' face shades: top 1, sides 0.85, bottom 0.7
            const Color fc = { (unsigned char)(base.r * shade), (unsigned char)(base.g * shade), (unsigned char)(base.b * shade), base.a };
            const size_t before = b.pos.size() / 3;
            EmitPoly(poly, n, { 0, 0, 0 }, fc, b.pos, b.nrm, b.col);
            for (size_t v = before; v < b.pos.size() / 3; ++v) { b.sky.push_back(1.0f - cellSky); b.sky.push_back(1.0f - cellSky); }
        }
        ++b.objects;
        ++gFreeStats.objectsBuilt;
    }
    for (auto& kv : bufs) {
        FreeSection& fs = freeSections[kv.first];
        UploadPartsMesh(fs.mesh, kv.second.pos, kv.second.nrm, kv.second.col, kv.second.sky);
        fs.objects = kv.second.objects;
        if (!fs.mesh.vaoId) { freeSections.erase(kv.first); continue; }
        ++gFreeStats.sectionsBuilt;
    }
    ++gFreeStats.rebuilds;
    gFreeStats.buildMs += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

// ---------------------------------------------------------------------------------------------
// Collision and picking
// ---------------------------------------------------------------------------------------------

// Closest point of a cell's solid (box [lo, lo+1] in cell units, cut by its planes) to q.
static Vector3 ClosestInCell(Vector3 q, Int3 c, const CellShape& s) {
    const Vector3 lo = { (float)c.x, (float)c.y, (float)c.z };
    auto clampBox = [&](Vector3 v) { return Vector3{ std::clamp(v.x, lo.x, lo.x + 1), std::clamp(v.y, lo.y, lo.y + 1), std::clamp(v.z, lo.z, lo.z + 1) }; };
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

Plot* PlotSet::plotFor(Vector3 b, float reach, bool create) {
    Plot* best = nullptr;
    float bestD = reach;
    for (auto& pl : plots) {
        if (pl->cells.empty()) continue;
        const Int3 c = pl->cellAt(pl->toPlot(b));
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
    return createAt(nextId, b);
}

Plot* PlotSet::createAt(uint32_t id, Vector3 b) {
    if (byId(id)) return nullptr;
    auto pl = std::make_unique<Plot>();
    pl->id = id;
    nextId = std::max(nextId, id + 1);
    pl->origin = DVec3(b);
    pl->up = Vector3Normalize(b);
    pl->east = Vector3CrossProduct({ 0, 1, 0 }, pl->up);
    if (Vector3Length(pl->east) < 0.1f) pl->east = { 1, 0, 0 };
    pl->east = Vector3Normalize(pl->east);
    pl->north = Vector3CrossProduct(pl->up, pl->east);
    plots.push_back(std::move(pl));
    return plots.back().get();
}

int Plot::addBelt(ConduitRun run) {
    run.kind = ConduitKind::Belt;
    run.size = kBeltWidth;
    if (!Conduit_ValidRun(run, nullptr)) return 0;
    int id = 1;
    for (const ConduitRun& b : belts) id = std::max(id, b.id + 1);
    run.id = id;
    belts.push_back(std::move(run));
    ++version;
    return id;
}

bool Plot::removeBelt(int id) {
    const auto it = std::find_if(belts.begin(), belts.end(), [id](const ConduitRun& b) { return b.id == id; });
    if (it == belts.end()) return false;
    belts.erase(it);
    ++version;
    return true;
}

// (#3289 P11) a guard against a corrupt save; the catalog's slots are 8
constexpr int kFreeStoreMaxCells = 64;

uint32_t Plot::addFree(FreeObj o) {
    o.id = nextFreeId++;
    freeObjs.push_back(o);
    ++freeVersion;
    return o.id;
}

bool Plot::removeFree(uint32_t id) {
    const auto it = std::find_if(freeObjs.begin(), freeObjs.end(), [id](const FreeObj& f) { return f.id == id; });
    if (it == freeObjs.end()) return false;
    freeSpilled.clear(); // (#3289) only this call's spill: callers that ignore it must not leave it for the next remover
    const auto sit = freeStore.find(id); // (#3289 P11) the object's cells spill with it
    if (sit != freeStore.end()) {
        for (const InvSlot& s : sit->second) if (!s.empty()) freeSpilled.push_back(s);
        freeStore.erase(sit);
    }
    freeObjs.erase(it);
    ++freeVersion;
    return true;
}

uint32_t Plot::addFreeWithId(FreeObj o) {
    if (o.id == 0) return 0; // no id: not the server's (as NetClient_ApplyBeltEdit refuses a belt edit with id 0)
    for (const FreeObj& f : freeObjs) if (f.id == o.id) return 0; // that id already exists: do nothing
    freeObjs.push_back(o); // keeps o.id
    if (o.id >= nextFreeId) nextFreeId = o.id + 1;
    ++freeVersion;
    return o.id;
}

bool Plot::freeFits(const FreeObj& o, const float box[3], float tol) const {
    const float c[3] = { o.pos[0] / 128.0f, o.pos[1] / 128.0f, o.pos[2] / 128.0f }; // plot metres
    const float h[3] = { 0.5f * box[0], 0.5f * box[1], 0.5f * box[2] };
    float q[4];
    FreeRot_Decode(o.rot, q);
    // The cells the box's axis-aligned bounds touch (each axis' reach is the box's extent along it), then the exact test.
    Int3 lo, hi;
    int* los[3] = { &lo.x, &lo.y, &lo.z };
    int* his[3] = { &hi.x, &hi.y, &hi.z };
    for (int i = 0; i < 3; ++i) {
        const float axis[3] = { i == 0 ? 1.0f : 0.0f, i == 1 ? 1.0f : 0.0f, i == 2 ? 1.0f : 0.0f };
        const float r = FreeBox_Extent(h, q, axis);
        *los[i] = (int)floorf((c[i] - r) / kCellSize);
        *his[i] = (int)floorf((c[i] + r) / kCellSize);
    }
    for (int x = lo.x; x <= hi.x; ++x)
        for (int y = lo.y; y <= hi.y; ++y)
            for (int z = lo.z; z <= hi.z; ++z) {
                if (cells.find({ x, y, z }) == cells.end()) continue;
                const float clo[3] = { x * kCellSize, y * kCellSize, z * kCellSize };
                const float chi[3] = { (x + 1) * kCellSize, (y + 1) * kCellSize, (z + 1) * kCellSize };
                if (FreeBox_OverlapsAabb(c, h, q, clo, chi, tol)) return false;
            }
    return true;
}

bool Plot::storePut(uint32_t freeId, int cell, const InvSlot& s, int maxSlots) {
    if (s.hasData()) return false; // (#3289 P11) a record does not fit the save's plain stack lines
    const auto fit = std::find_if(freeObjs.begin(), freeObjs.end(), [freeId](const FreeObj& f) { return f.id == freeId; });
    if (fit == freeObjs.end() || cell < 0 || cell >= maxSlots) return false; // no such object, or cell outside [0, maxSlots)
    const auto sit = freeStore.find(freeId);
    if (sit != freeStore.end() && cell < (int)sit->second.size() && !sit->second[(size_t)cell].empty()) return false; // cell not empty
    auto& cells = freeStore[freeId];
    if ((int)cells.size() < maxSlots) cells.resize((size_t)maxSlots);
    cells[(size_t)cell] = s;
    ++storeVersion; // (#3289 P11b: not freeVersion, which rebuilds the plot's free meshes and light sources)
    return true;
}

InvSlot Plot::storeTake(uint32_t freeId, int cell) {
    const auto sit = freeStore.find(freeId);
    if (sit == freeStore.end() || cell < 0 || cell >= (int)sit->second.size() || sit->second[(size_t)cell].empty()) return InvSlot{};
    const InvSlot s = sit->second[(size_t)cell];
    sit->second[(size_t)cell] = InvSlot{};
    ++storeVersion;
    return s;
}

Plot* PlotSet::byId(uint32_t id) {
    for (auto& p : plots) if (p->id == id) return p.get();
    return nullptr;
}

int PlotSet::partCount() const {
    int n = 0;
    for (const auto& p : plots) n += p->partCount();
    return n;
}

void PlotSet::save(FILE* f) const {
    int live = 0;
    for (const auto& p : plots) if (p->partCount() > 0 || !p->belts.empty() || !p->freeObjs.empty()) ++live;
    // plots4: every part slot, removed ones as "-1" placeholders, so part indices (what the factory
    // saves machine contents by) survive a reload; parts carry their material and plots their rocket
    // fuel. (plots3: live parts only; plots2: no fuel; plots: no materials.)
    // plots5: plots4 plus a "wear" line per plot (rocket part damage by part index).
    // plots6 (#1429 PR 3): plots5 plus a "formed <n> <part index>..." line after the wear line (the multiblock controllers whose structure is formed).
    // plots7 (#1735 PR 3): plots6 plus a "belts <n>" line after the formed line and n belt runs, one per line, in the conduit
    // save format ("run <id> belt <material> <size> <points> x y z ...").
    // plots8 (#3289 P3): plots7 plus a "free <n> <nextFreeId>" line and n free-object lines after the belt runs.
    fprintf(f, "plots8 %d\n", live);
    for (const auto& p : plots) {
        if (p->partCount() == 0 && p->belts.empty() && p->freeObjs.empty()) continue;
        fprintf(f, "plot %u %.4f %.4f %.4f %d %.1f\n", p->id, p->origin.x, p->origin.y, p->origin.z, (int)p->parts.size(), p->fuel);
        for (const Part& part : p->parts) {
            if (part.type == PartType::Count) fprintf(f, "-1\n");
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
        fprintf(f, "free %d %u\n", (int)p->freeObjs.size(), p->nextFreeId);
        for (const auto& o : p->freeObjs)
            fprintf(f, "%u %u %d %d %d %d %d %d %d %d %d\n", o.id, (unsigned)o.kind,
                    o.pos[0], o.pos[1], o.pos[2],
                    (int)o.rot[0], (int)o.rot[1], (int)o.rot[2],
                    o.anchor.x, o.anchor.y, o.anchor.z);
        // (#3289 P11) the stored cells of this plot's free objects: one header line with count, then one line per occupied cell.
        int fstoreCount = 0;
        for (const auto& o : p->freeObjs) {
            const auto sit = p->freeStore.find(o.id);
            if (sit == p->freeStore.end()) continue;
            for (int c = 0; c < (int)sit->second.size(); ++c) {
                const InvSlot& s = sit->second[(size_t)c];
                if (s.empty()) continue;
                ++fstoreCount;
            }
        }
        fprintf(f, "fstore %d\n", fstoreCount);
        for (const auto& o : p->freeObjs) {
            const auto sit = p->freeStore.find(o.id);
            if (sit == p->freeStore.end()) continue;
            for (int c = 0; c < (int)sit->second.size(); ++c) {
                const InvSlot& s = sit->second[(size_t)c];
                if (s.empty()) continue;
                fprintf(f, "%u %d %s %lld %.3f\n", o.id, c, s.id.c_str(), (long long)s.centi, s.heat);
            }
        }
    }
}

bool PlotSet::load(FILE* f) {
    plots.clear();
    int n = 0;
    char tag[16] = {};
    if (fscanf(f, " %15s %d", tag, &n) != 2 || (strcmp(tag, "plots") != 0 && strcmp(tag, "plots2") != 0 && strcmp(tag, "plots3") != 0 && strcmp(tag, "plots4") != 0 && strcmp(tag, "plots5") != 0 && strcmp(tag, "plots6") != 0 && strcmp(tag, "plots7") != 0 && strcmp(tag, "plots8") != 0)) return false;
    const bool hasBelts = strcmp(tag, "plots7") == 0 || strcmp(tag, "plots8") == 0;               // (#1735 PR 3)
    const bool hasFree = strcmp(tag, "plots8") == 0;                                              // (#3289 P3)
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
        const Vector3 ob = { (float)ox, (float)oy, (float)oz };
        p->up = Vector3Normalize(ob);
        p->east = Vector3CrossProduct({ 0, 1, 0 }, p->up);
        if (Vector3Length(p->east) < 0.1f) p->east = { 1, 0, 0 };
        p->east = Vector3Normalize(p->east);
        p->north = Vector3CrossProduct(p->up, p->east);
        std::vector<Part> extraCubes;
        for (int k = 0; k < count; ++k) {
            int t, x, y, z, o, m = 0;
            if (fscanf(f, " %d", &t) != 1) return false;
            if (slots && t < 0) { p->parts.push_back(dead); continue; } // a removed part's slot
            if (fscanf(f, " %d %d %d %d", &x, &y, &z, &o) != 4) return false;
            if (materials && fscanf(f, " %d", &m) != 1) return false;
            // Old saves: beams were iron.
            // (#1881) the saved number through the file's palette; a type this build doesn't have keeps its slot, empty
            const PartType type = PartPalette_Map(t);
            if (type == PartType::Count) { p->parts.push_back(dead); continue; }
            if (!materials && IsBeam(type)) m = BuildMaterialForItem("iron_plate");
            // A part that no longer fits still keeps its slot, so the indices after it don't shift.
            Part part{ type, { x, y, z }, (uint8_t)o, (uint8_t)std::clamp(m, 0, BuildMaterialCount() - 1) };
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
        if (hasBelts) { // (#1735 PR 3) a run per line; a run that is no valid belt any more is dropped
            int nb = 0;
            char line[4096];
            if (fscanf(f, " belts %d", &nb) != 1 || nb < 0 || !fgets(line, sizeof line, f)) return false; // (the rest of that line)
            std::string text;
            for (int k = 0; k < nb; ++k) { if (!fgets(line, sizeof line, f)) return false; text += line; }
            std::vector<ConduitRun> runs;
            if (!Conduit_LoadRuns(text, runs, nullptr)) return false;
            for (ConduitRun& r : runs)
                if (r.kind == ConduitKind::Belt && Conduit_ValidRun(r, nullptr) && std::none_of(p->belts.begin(), p->belts.end(), [&](const ConduitRun& b) { return b.id == r.id; }))
                    p->belts.push_back(std::move(r));
        }
        if (hasFree) { // (#3289 P3) free-placed objects
            int nf = 0;
            unsigned int savedNextFree = 0;
            if (fscanf(f, " free %d %u", &nf, &savedNextFree) != 2 || nf < 0) return false;
            uint32_t largestId = 0;
            for (int k = 0; k < nf; ++k) {
                unsigned int oid = 0; unsigned int kind = 0;
                int px = 0, py = 0, pz = 0;
                int r0 = 0, r1 = 0, r2 = 0;
                int ax = 0, ay = 0, az = 0;
                if (fscanf(f, " %u %u %d %d %d %d %d %d %d %d %d", &oid, &kind, &px, &py, &pz, &r0, &r1, &r2, &ax, &ay, &az) != 11) return false;
                FreeObj o;
                o.id = oid;
                o.kind = (uint16_t)kind;
                o.pos[0] = px; o.pos[1] = py; o.pos[2] = pz;
                o.rot[0] = (int16_t)r0; o.rot[1] = (int16_t)r1; o.rot[2] = (int16_t)r2;
                o.anchor = { ax, ay, az };
                p->freeObjs.push_back(o);
                if (oid > largestId) largestId = oid;
            }
            p->nextFreeId = std::max(savedNextFree, largestId + 1);
            // (#3289 P11) "fstore <count>" header followed by exactly count lines of "<id> <cell> <itemId> <centi> <heat>"
            int fstoreCount = 0;
            if (fscanf(f, " fstore %d", &fstoreCount) != 1) return false;
            for (int k = 0; k < fstoreCount; ++k) {
                unsigned int sid = 0; int cell = 0;
                char item[64] = {}; long long centi = 0; float heat = 0.0f;
                if (fscanf(f, " %u %d %63s %lld %f", &sid, &cell, item, &centi, &heat) != 5) return false;
                if (cell < 0 || cell >= kFreeStoreMaxCells) continue; // a guard against a corrupt save
                const auto fit = std::find_if(p->freeObjs.begin(), p->freeObjs.end(), [sid](const FreeObj& o) { return o.id == sid; });
                if (fit == p->freeObjs.end()) continue; // an id this plot does not have: ignore the line
                auto& cells = p->freeStore[sid];
                if ((int)cells.size() <= cell) cells.resize((size_t)cell + 1); // maxSlots is the catalog's, not saved
                InvSlot s; s.id = item; s.centi = centi; s.heat = heat;
                cells[(size_t)cell] = s;
            }
        }
        Multiblock_Recheck(*p); // a definition that changed between versions loads unformed (also sorts and dedupes)
        nextId = std::max(nextId, id + 1);
        plots.push_back(std::move(p));
    }
    return true;
}

Plot* PlotSet::adopt(std::unique_ptr<Plot> plot) {
    plot->id = nextId++;
    plot->version++;
    plots.push_back(std::move(plot));
    return plots.back().get();
}

std::unique_ptr<Plot> PlotSet::release(Plot* plot) {
    for (auto it = plots.begin(); it != plots.end(); ++it)
        if (it->get() == plot) { std::unique_ptr<Plot> p = std::move(*it); plots.erase(it); return p; }
    return nullptr;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1098): stone buildings need bricks; loose ground and raw stone are terrain only ----
#include "unit_helpers.h"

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

// #3289: free-placed objects take sequential ids, are removed by id, and change only freeVersion.
TEST(PlotFree, AddRemoveIds) {
    Plot p;
    const uint32_t v0 = p.version;
    FreeObj a; a.kind = 0; a.pos[0] = 16; a.anchor = { 1, 2, 3 };
    FreeObj b; b.kind = 1; b.pos[2] = -8;
    FreeObj c; c.kind = 2;
    EXPECT_EQ(p.addFree(a), 1u);
    EXPECT_EQ(p.addFree(b), 2u);
    EXPECT_EQ(p.addFree(c), 3u);
    ASSERT_EQ(p.freeObjs.size(), 3u);
    EXPECT_TRUE(p.freeObjs[0].anchor == (Int3{ 1, 2, 3 }));
    EXPECT_TRUE(p.removeFree(2));
    ASSERT_EQ(p.freeObjs.size(), 2u);
    EXPECT_EQ(p.freeObjs[0].id, 1u);
    EXPECT_EQ(p.freeObjs[1].id, 3u);
    EXPECT_FALSE(p.removeFree(2));
    EXPECT_EQ(p.freeVersion, 4u) << "3 adds + 1 remove";
    EXPECT_EQ(p.version, v0) << "must not touch the factory resync version";
}

// #3289 P3: free objects survive a save/load round trip.
TEST(PlotFree, SaveLoadRoundTrip) {
    auto plot = std::make_unique<Plot>();
    plot->id = 1; plot->origin = DVec3(0.0, 100.0, 0.0);
    plot->up = { 0, 1, 0 }; plot->east = { 1, 0, 0 }; plot->north = { 0, 0, 1 };

    FreeObj x; x.kind = 2; x.pos[0] = 16; x.pos[1] = -8; x.pos[2] = 300;
    x.rot[0] = 100; x.rot[1] = -200; x.rot[2] = 300; x.anchor = { 1, 2, 3 };
    EXPECT_EQ(plot->addFree(x), 1u);

    FreeObj y; // kind 5, zeros
    y.kind = 5;
    EXPECT_EQ(plot->addFree(y), 2u);

    EXPECT_TRUE(plot->removeFree(2));

    FreeObj z; z.kind = 7; z.pos[0] = 1; z.pos[1] = 2; z.pos[2] = 3;
    EXPECT_EQ(plot->addFree(z), 3u);

    PlotSet set;
    set.plots.push_back(std::move(plot));
    const char* path = "plot_free_test.tmp";
    FILE* f = fopen(path, "w");
    ASSERT_NE(f, nullptr);
    set.save(f);
    fclose(f);

    // file starts with plots8
    f = fopen(path, "r");
    ASSERT_NE(f, nullptr);
    char tag[16] = {};
    int n = 0;
    ASSERT_EQ(fscanf(f, " %15s %d", tag, &n), 2);
    EXPECT_STREQ(tag, "plots8");
    fclose(f);

    PlotSet back;
    f = fopen(path, "r");
    ASSERT_NE(f, nullptr);
    ASSERT_TRUE(back.load(f));
    fclose(f);
    std::remove(path);

    ASSERT_EQ(back.plots.size(), 1u);
    ASSERT_EQ(back.plots[0]->freeObjs.size(), 2u);

    // [0] id 1 with x's kind/pos/rot/anchor
    const FreeObj& got0 = back.plots[0]->freeObjs[0];
    EXPECT_EQ(got0.id, 1u);
    EXPECT_EQ((unsigned)got0.kind, 2u);
    EXPECT_EQ(got0.pos[0], 16);
    EXPECT_EQ(got0.pos[1], -8);
    EXPECT_EQ(got0.pos[2], 300);
    EXPECT_EQ((int)got0.rot[0], 100);
    EXPECT_EQ((int)got0.rot[1], -200);
    EXPECT_EQ((int)got0.rot[2], 300);
    EXPECT_TRUE(got0.anchor == (Int3{ 1, 2, 3 }));

    // [1] id 3 with kind 7 and pos {1,2,3}
    const FreeObj& got1 = back.plots[0]->freeObjs[1];
    EXPECT_EQ(got1.id, 3u);
    EXPECT_EQ((unsigned)got1.kind, 7u);
    EXPECT_EQ(got1.pos[0], 1);
    EXPECT_EQ(got1.pos[1], 2);
    EXPECT_EQ(got1.pos[2], 3);

    EXPECT_EQ(back.plots[0]->nextFreeId, 4u);
}

// #3289 P6: a client applying the server's FreeAdd keeps the server's ids.
TEST(PlotFree, ClientApplyKeepsServerIds) {
    Plot p;
    const uint32_t v0 = p.version;

    FreeObj a; a.id = 10; a.kind = 2; a.pos[0] = 16; a.pos[2] = 300; a.rot[1] = -200; a.anchor = { 1, 2, 3 };
    EXPECT_EQ(p.addFreeWithId(a), 10u);
    ASSERT_EQ(p.freeObjs.size(), 1u);
    EXPECT_EQ(p.freeObjs[0].id, 10u);
    EXPECT_EQ((unsigned)p.freeObjs[0].kind, 2u);
    EXPECT_EQ(p.freeObjs[0].pos[0], 16);
    EXPECT_EQ(p.freeObjs[0].pos[1], 0);
    EXPECT_EQ(p.freeObjs[0].pos[2], 300);
    EXPECT_EQ((int)p.freeObjs[0].rot[1], -200);
    EXPECT_TRUE(p.freeObjs[0].anchor == (Int3{ 1, 2, 3 }));

    EXPECT_EQ(p.addFreeWithId(a), 0u) << "the same id twice"; // nothing added
    EXPECT_EQ(p.freeObjs.size(), 1u);

    FreeObj b; b.id = 0;
    EXPECT_EQ(p.addFreeWithId(b), 0u);
    EXPECT_EQ(p.freeObjs.size(), 1u);

    FreeObj c; c.id = 3; c.kind = 7;
    EXPECT_EQ(p.addFreeWithId(c), 3u);
    EXPECT_EQ(p.freeObjs.size(), 2u);

    EXPECT_EQ(p.nextFreeId, 11u) << "max(1, 10 + 1); adding id 3 did not lower it";
    EXPECT_EQ(p.freeVersion, 2u) << "two accepts";
    EXPECT_EQ(p.version, v0) << "the factory resync version untouched";
}

TEST(PlotFree, DropOnAnchorRemoved) {
    Plot p;
    const uint32_t fv0 = p.freeVersion;
    Part b{ PartType::Block, { 2, 3, 4 }, (uint8_t)0, 0 }; // 2x2x2
    ASSERT_EQ(p.place(b), 0);
    FreeObj onIt; onIt.kind = 0; onIt.anchor = { 3, 4, 5 }; // a Block footprint cell
    FreeObj away; away.kind = 1; away.anchor = { 7, 7, 7 };
    FreeObj away2; away2.kind = 2; away2.anchor = { 8, 8, 8 };
    EXPECT_EQ(p.addFree(onIt), 1u);
    EXPECT_EQ(p.addFree(away), 2u);
    EXPECT_EQ(p.addFree(away2), 3u);
    EXPECT_TRUE(p.remove(0));
    ASSERT_EQ(p.freeObjs.size(), 2u);
    EXPECT_EQ(p.freeObjs[0].id, 2u);
    EXPECT_EQ(p.freeObjs[1].id, 3u);
    ASSERT_EQ(p.freeDropped.size(), 1u);
    EXPECT_EQ(p.freeDropped[0].id, 1u);
    EXPECT_TRUE(p.freeDropped[0].anchor == (Int3{ 3, 4, 5 }));
    EXPECT_EQ(p.freeVersion, fv0 + 4u);
}

// (#3289) the drop lists report only the last call's drops: a caller that ignores them must not leave them behind.
TEST(PlotFree, DropListsHoldOnlyLastCall) {
    Plot p;
    Part a{ PartType::Block, { 2, 3, 4 }, (uint8_t)0, 0 }; // 2x2x2
    Part b{ PartType::Block, { 10, 3, 4 }, (uint8_t)0, 0 };
    ASSERT_EQ(p.place(a), 0);
    ASSERT_EQ(p.place(b), 1);
    FreeObj o1; o1.kind = 0; o1.anchor = { 3, 4, 5 }; // a Block footprint cell of a
    FreeObj o2; o2.kind = 1; o2.anchor = { 11, 4, 5 }; // a Block footprint cell of b
    EXPECT_EQ(p.addFree(o1), 1u);
    EXPECT_EQ(p.addFree(o2), 2u);
    InvSlot stone; stone.id = "stone"; stone.centi = 500;
    ASSERT_TRUE(p.storePut(1, 0, stone, 8));

    ASSERT_TRUE(p.remove(0));
    ASSERT_EQ(p.freeDropped.size(), 1u);
    EXPECT_EQ(p.freeDropped[0].id, 1u);
    ASSERT_EQ(p.freeSpilled.size(), 1u);
    EXPECT_EQ(p.freeSpilled[0].id, "stone");

    ASSERT_TRUE(p.remove(1)); // nothing cleared in between: the lists hold this call's drops only
    ASSERT_EQ(p.freeDropped.size(), 1u);
    EXPECT_EQ(p.freeDropped[0].id, 2u);
    EXPECT_TRUE(p.freeSpilled.empty());

    EXPECT_FALSE(p.remove(1)); // a failed remove leaves both lists untouched
    ASSERT_EQ(p.freeDropped.size(), 1u);
    EXPECT_EQ(p.freeDropped[0].id, 2u);

    FreeObj o3; o3.kind = 2; o3.anchor = { 30, 30, 30 };
    EXPECT_EQ(p.addFree(o3), 3u);
    ASSERT_TRUE(p.removeFree(3));
    EXPECT_TRUE(p.freeSpilled.empty());
    ASSERT_EQ(p.freeDropped.size(), 1u) << "removeFree does not touch the P10 list";
}

// (#3289 P11) a storage object holds its cells; removal spills them for the caller.
TEST(PlotFree, StorePutTakeSpill) {
    Plot p;
    const uint32_t id = p.addFree(FreeObj{});
    ASSERT_EQ(id, 1u);
    InvSlot a; a.id = "iron_plate"; a.centi = 25000;
    InvSlot b; b.id = "copper_ingot"; b.centi = 300; b.heat = 0.5f;
    EXPECT_TRUE(p.storePut(id, 0, a, 8));
    EXPECT_TRUE(p.storePut(id, 7, b, 8));
    EXPECT_FALSE(p.storePut(id, 8, a, 8)) << "cell 8 is outside [0, 8)";
    EXPECT_FALSE(p.storePut(id + 777, 0, a, 8)) << "no object has that id";
    EXPECT_FALSE(p.storePut(id, 0, b, 8)) << "cell 0 holds a stack";
    InvSlot tool; tool.id = "hammer"; tool.centi = 100; tool.data = "{\"x\":1}";
    EXPECT_FALSE(p.storePut(id, 1, tool, 8)) << "a stack with a record is refused";
    const InvSlot got = p.storeTake(id, 0);
    EXPECT_EQ(got.id, "iron_plate");
    EXPECT_EQ(got.centi, 25000);
    EXPECT_TRUE(p.storeTake(id, 0).empty()) << "cell 0 is empty now";
    EXPECT_TRUE(p.storeTake(id, 5).empty()) << "an empty cell gives an empty InvSlot";
    EXPECT_TRUE(p.storeTake(id + 777, 0).empty()) << "unknown id";
    EXPECT_EQ(p.freeVersion, 1u) << "(#3289 P11b) stored items move storeVersion only: no free mesh or light rebuild";
    EXPECT_EQ(p.storeVersion, 3u) << "two puts and one take changed cells";
    const uint32_t fv = p.freeVersion;
    ASSERT_TRUE(p.removeFree(id));
    ASSERT_EQ(p.freeSpilled.size(), 1u) << "only cell 7 held a stack";
    EXPECT_EQ(p.freeSpilled[0].id, "copper_ingot");
    EXPECT_EQ(p.freeSpilled[0].centi, 300);
    EXPECT_FLOAT_EQ(p.freeSpilled[0].heat, 0.5f);
    EXPECT_EQ(p.freeStore.count(id), 0u) << "the removed object's entry is gone";
    EXPECT_EQ(p.freeVersion, fv + 1u);
    // the P10 drop path spills too: an object on the removed part takes its cells with it
    Plot q;
    Part blk{ PartType::Block, { 2, 3, 4 }, (uint8_t)0, 0 }; // as PlotFree.DropOnAnchorRemoved
    ASSERT_EQ(q.place(blk), 0);
    FreeObj onIt; onIt.kind = 0; onIt.anchor = { 3, 4, 5 };
    const uint32_t oid = q.addFree(onIt);
    InvSlot c; c.id = "stone"; c.centi = 700;
    ASSERT_TRUE(q.storePut(oid, 2, c, 8));
    ASSERT_TRUE(q.remove(0));
    ASSERT_EQ(q.freeSpilled.size(), 1u);
    EXPECT_EQ(q.freeSpilled[0].id, "stone");
    EXPECT_EQ(q.freeStore.count(oid), 0u);
}

// (#3289 P11) stored cells survive a save/load round trip; the tag stays plots8.
TEST(PlotFree, StoreSaveLoad) {
    auto plot = std::make_unique<Plot>();
    plot->id = 1; plot->origin = DVec3(0.0, 100.0, 0.0);
    plot->up = { 0, 1, 0 }; plot->east = { 1, 0, 0 }; plot->north = { 0, 0, 1 };
    FreeObj x; x.kind = 0; x.pos[0] = 16;
    ASSERT_EQ(plot->addFree(x), 1u);
    FreeObj y; y.kind = 2; y.pos[2] = -8;
    ASSERT_EQ(plot->addFree(y), 2u);
    InvSlot a; a.id = "iron_plate"; a.centi = 25000;
    InvSlot b; b.id = "copper_ingot"; b.centi = 350; b.heat = 0.25f;
    ASSERT_TRUE(plot->storePut(1, 0, a, 8));
    ASSERT_TRUE(plot->storePut(2, 3, b, 8));
    // A second plot with no free objects exercises the header with count 0
    auto plot2 = std::make_unique<Plot>();
    plot2->id = 2; plot2->origin = DVec3(100.0, 0.0, 0.0);
    plot2->up = { 1, 0, 0 }; plot2->east = { 0, 1, 0 }; plot2->north = { 0, 0, 1 };
    Part part; part.type = PartType::Cube; part.origin = { 0, 0, 0 }; part.orient = 0; part.material = 0;
    plot2->place(part);
    PlotSet set;
    set.plots.push_back(std::move(plot));
    set.plots.push_back(std::move(plot2));
    const char* path = "plot_fstore_test.tmp";
    FILE* f = fopen(path, "w");
    ASSERT_NE(f, nullptr);
    set.save(f);
    fclose(f);
    f = fopen(path, "r"); // the file still starts with plots8 and holds one fstore header line, then data lines
    ASSERT_NE(f, nullptr);
    char tag[16] = {}; int n = 0;
    ASSERT_EQ(fscanf(f, " %15s %d", tag, &n), 2);
    EXPECT_STREQ(tag, "plots8");
    // Read lines to find the "fstore 2\n" header line, then read the next two lines
    char line[256] = {};
    bool foundHeader = false;
    std::string data1, data2;
    while (fgets(line, sizeof line, f)) {
        if (!foundHeader) {
            if (strcmp(line, "fstore 2\n") == 0) foundHeader = true;
        } else {
            if (data1.empty()) data1 = line;
            else { data2 = line; break; }
        }
    }
    fclose(f);
    ASSERT_TRUE(foundHeader) << "expected 'fstore 2\\n' header line";
    EXPECT_EQ(data1, "1 0 iron_plate 25000 0.000\n");
    EXPECT_EQ(data2, "2 3 copper_ingot 350 0.250\n");
    PlotSet back;
    f = fopen(path, "r");
    ASSERT_NE(f, nullptr);
    ASSERT_TRUE(back.load(f));
    fclose(f);
    std::remove(path);
    ASSERT_EQ(back.plots.size(), 2u);
    ASSERT_EQ(back.plots[0]->freeObjs.size(), 2u);
    const auto& st = back.plots[0]->freeStore;
    ASSERT_EQ(st.count(1u), 1u);
    ASSERT_EQ(st.at(1u).size(), 1u) << "grown to the highest saved cell (0), not to maxSlots";
    EXPECT_EQ(st.at(1u)[0].id, "iron_plate");
    EXPECT_EQ(st.at(1u)[0].centi, 25000);
    ASSERT_EQ(st.count(2u), 1u);
    ASSERT_EQ(st.at(2u).size(), 4u) << "cells 0..2 empty up to the saved cell 3";
    EXPECT_TRUE(st.at(2u)[0].empty());
    EXPECT_EQ(st.at(2u)[3].id, "copper_ingot");
    EXPECT_EQ(st.at(2u)[3].centi, 350);
    EXPECT_NEAR(st.at(2u)[3].heat, 0.25f, 1e-3f);
    EXPECT_EQ(back.plots[0]->nextFreeId, 3u);
}
#endif
