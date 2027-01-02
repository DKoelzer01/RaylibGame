#include "machinemodels.h"
#include "artdraw.h"
#include "artregistry.h"
#include "belttool.h"
#include "conduit.h"
#include "multiblockmodels.h"
#include "rotationmodels.h"
#include "rotationplot.h"
#include "factory.h"
#include "inventory.h"
#include "particles.h"
#include "magic.h"          // (#2773) the mana field: a siphon's glow
#include "magicmachines.h"
#include "mana.h"
#include "trapping.h"
#include "instancebatch.h"
#include "plots.h"
#include "scene.h"
#include "world.h"
#include "worldtypes.h"
#include "profiler.h"
#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <new>
#include <vector>
#include <unordered_map>

namespace {

// The machine's frame: x along the plot's east, y up, z along its north, origin at the centre of the
// footprint's floor; w, h, d its size (m); front = the part's facing in that frame (unit, horizontal).
struct Frame {
    float w, h, d; Vector3 front; float yawDeg;
    // Free space over the casing and under its intake corner (m, whole cells; 1e9 = open), from the plot's other parts
    // (#221): details that would reach into a neighbouring block are dropped (stacked machines, no z-fighting).
    float roomAbove = 1e9f, roomBelow = 1e9f;
};

Color Shade(Color c, float light, float m = 1.0f) {
    return { (unsigned char)std::clamp(c.r * light * m, 0.0f, 255.0f), (unsigned char)std::clamp(c.g * light * m, 0.0f, 255.0f), (unsigned char)std::clamp(c.b * light * m, 0.0f, 255.0f), c.a };
}

struct Painter {
    float light;
    void cube(Vector3 c, Vector3 s, Color col, float m = 1.0f) const { IB_Cube(c, s, Shade(col, 1.0f, m)); } // lit by the batch shader
    void glow(Vector3 c, Vector3 s, Color col) const { IB_Cube(c, s, col, true); } // unlit (lit doors, hot coils)
    void cyl(Vector3 base, float rTop, float rBottom, float h, Color col, float m = 1.0f, int = 10) const { IB_Cylinder(base, rTop, rBottom, h, Shade(col, 1.0f, m)); }
};

constexpr float kTorchStick = 0.05f; // a placed torch's stick centre from its cell's low x/z corner (plots.cpp: 0.1 m thick, #558)
const Color kSteel = { 140, 144, 150, 255 }, kDarkSteel = { 70, 72, 78, 255 }, kBrick = { 150, 80, 60, 255 }, kCopper = { 190, 110, 60, 255 };
const Color kGlowOrange = { 255, 150, 50, 255 }, kGlass = { 120, 200, 230, 255 }, kPaint = { 200, 170, 50, 255 };

// (#1613) The piece on an anvil: a bar on its face, in its metal's colour (from the item's name: no item has a colour of
// its own). GUESS: 0.36 x 0.10 x 0.12 m, a little longer for a finished head (it reads as "done"). Full colour, not
// darkened like the casing details: all instanced details render too dark today (#1962).
// (#2577) The piece's shape ("bloom", "head" or "bar", the models.txt "workpiece:<shape>" ids) and colour; null: none.
// A bloom is tested before the metals: iron_bloom is a slaggy rust-brown lump, not an iron bar.
const char* WorkpieceLook(const std::string& item, Color* colour) {
    if (item.empty()) return nullptr;
    static const struct { const char* metal; Color c; } kMetals[] = {
        { "bloom", { 120, 82, 62, 255 } }, // a bloom: slaggy, rust-brown
        { "copper", { 196, 112, 64, 255 } }, { "bronze", { 176, 130, 62, 255 } }, { "tin", { 190, 192, 196, 255 } },
        { "gold", { 222, 180, 60, 255 } }, { "tungsten", { 96, 98, 108, 255 } }, { "steel", { 150, 156, 166, 255 } },
        { "iron", { 150, 146, 142, 255 } },
    };
    auto word = [&](const char* w) { // a whole _-separated word of the id ("tin" isn't in "casting")
        const std::string k = std::string("_") + w + "_", id = "_" + item + "_";
        return id.find(k) != std::string::npos;
    };
    Color c = kSteel;
    for (const auto& m : kMetals) if (word(m.metal)) { c = m.c; break; }
    if (colour) *colour = c;
    return word("bloom") ? "bloom" : word("head") ? "head" : "bar";
}

void DrawWorkpiece(const std::string& item, const Frame& f, const Painter& p) {
    Color c;
    const char* shape = WorkpieceLook(item, &c);
    if (!shape) return;
    p.cube({ 0.0f, f.h + 0.05f, 0.0f }, { !strcmp(shape, "head") ? 0.42f : 0.36f, 0.10f, 0.12f }, c);
}

int voxelsLastFrame = 0, marksLastFrame = 0, sparksEmitted = 0, hammersLastFrame = 0;
Color voxelColourLastFrame = BLANK;
constexpr double kForgeHitS = 0.3; // GUESS: how long the hammer's rebound shows
struct { uint64_t body = 0; uint32_t plot = 0; int part = -1, cx = 0, cy = 0; double at = -1e9; } forgeHit; // (#5123) the last stroke seen
struct { bool on = false; uint64_t body = 0; uint32_t plot = 0; int part = -1, cx = 0, cy = 0; std::array<uint8_t, kForgeW * kForgeH> target{}; } forgeCursor; // (#5123)

void DrawForgeVoxels(const std::array<uint8_t, kForgeW * kForgeH>& h, const std::string& item, int heat, const Frame& f, const Painter& p) {
    Color c = kSteel;
    WorkpieceLook(item, &c);
    bool glows = false;
    c = Machines_ForgeTint(c, heat, glows);
    voxelColourLastFrame = c;
    const float s = kForgeVoxelM * 0.94f; // a seam between voxels
    for (const Vector3& at : Machines_ForgeVoxels(h, f.front, f.h)) {
        const int layer = (int)((at.y - f.h) / kForgeVoxelM);
        const float shade = layer % 2 ? 1.0f : 0.82f; // alternate layers shaded, so the heights read
        if (glows) p.glow(at, { s, s, s }, Shade(c, 1.0f, shade));
        else p.cube(at, { s, s, s }, c, shade);
        ++voxelsLastFrame;
    }
}

void Chimney(const Painter& p, const Frame& f, float x, float z, float r, float h, Color c) {
    p.cyl({ x, f.h, z }, r, r * 1.15f, h, c);
    p.cyl({ x, f.h + h, z }, r * 1.2f, r * 1.2f, 0.06f, kDarkSteel);
}

// Each machine's chimneys (frame metres: x east, z north from the floor centre; r, h; colour). One table for the
// model and the smoke (Machine_SmokePoints, #220).
struct Stack { float x, z, r, h; Color c; };
int StacksAll(PartType type, const Frame& f, Stack* out) {
    const float x0 = -f.w * 0.5f, z0 = -f.d * 0.5f;
    switch (type) {
    case PartType::Kiln:           out[0] = { x0 + 0.2f, z0 + 0.2f, 0.1f, 0.6f, kBrick }; return 1;
    case PartType::CokeOven:       out[0] = { x0 + 0.2f, z0 + 0.2f, 0.09f, 0.7f, kBrick }; out[1] = { -x0 - 0.2f, z0 + 0.2f, 0.09f, 0.7f, kBrick }; return 2;
    case PartType::BlastFurnace:   out[0] = { 0, 0, 0.16f, 1.2f, kBrick }; return 1;
    case PartType::Boiler:         out[0] = { x0 + 0.15f, z0 + 0.15f, 0.07f, 0.8f, kDarkSteel }; return 1;
    case PartType::SteamMacerator: out[0] = { x0 + 0.15f, z0 + 0.15f, 0.06f, 0.5f, kDarkSteel }; return 1;
    default: return 0;
    }
}
// The chimneys with room over the casing (#221): one under another block is left out (no model, smoke or hit box).
int Stacks(PartType type, const Frame& f, Stack* out) {
    int n = StacksAll(type, f, out), k = 0;
    for (int i = 0; i < n; ++i) if (out[i].h + 0.06f <= f.roomAbove) out[k++] = out[i];
    return k;
}

// The door on the front face (front = +z after the yaw): dark when idle, glowing when working.
void Door(const Painter& p, const Frame& f, bool working, float wFrac = 0.45f, float hFrac = 0.45f) {
    rlPushMatrix();
    rlRotatef(f.yawDeg, 0, 1, 0);
    const float depth = (fabsf(f.front.x) > 0.5f ? f.w : f.d) * 0.5f;
    const Vector3 c = { 0, f.h * 0.35f, depth + 0.01f }, s = { f.w * wFrac, f.h * hFrac, 0.03f };
    p.cube({ c.x, c.y, c.z - 0.005f }, { s.x + 0.08f, s.y + 0.08f, 0.02f }, kDarkSteel);
    if (working) p.glow(c, s, Color{ (unsigned char)(220 + 35 * sinf((float)GameClock() * 7.0f)), 120, 40, 255 });
    else p.cube(c, s, { 30, 28, 26, 255 });
    rlPopMatrix();
}

// How far each machine's top details (not its chimneys or pump pipe) reach over the casing (m), as DrawMachine draws them.
float TopReach(PartType type) {
    switch (type) {
    case PartType::BlastFurnace: return 0.6f;
    case PartType::Furnace: return 0.04f;
    case PartType::ArcFurnace: return 0.55f;
    case PartType::AlloySmelter: return 0.2f;
    case PartType::Boiler: return 0.46f;
    case PartType::ForgeHammer: return 0.86f;
    case PartType::Macerator: case PartType::SteamMacerator: return 0.39f;
    case PartType::Generator: case PartType::MvGenerator: case PartType::HvGenerator: return 0.08f;
    case PartType::Battery: return 0.12f;
    case PartType::OreWasher: return 0.47f;
    case PartType::Centrifuge: return 0.3f;
    case PartType::HandPump: return 0.71f;
    case PartType::WaterPump: return 0.45f;
    case PartType::RotaryPump: return 0.56f; // (#1734) its wheel on top (rotationmodels: 0.32 up, 0.24 round)
    case PartType::Electrolyzer: return 0.5f;
    case PartType::ChemicalReactor: return 0.6f;
    case PartType::Refinery: return 1.85f;
    case PartType::Miner: return 0.93f;
    case PartType::BoreholeRig: case PartType::LvBoreholeRig: return 1.25f; // (#2071) the derrick
    case PartType::PrecisionAssembler: return 0.95f;
    case PartType::LvLab: case PartType::MvLab: case PartType::HvLab: case PartType::SteamLab: return 0.42f; // (#1193) the dish on its mast
    case PartType::ResearchTable: return 0.25f; case PartType::ManaSiphon: return 0.7f; case PartType::ManaDynamo: return 0.3f; // (#1252)
    case PartType::Distillery: return 0.55f; case PartType::EssenceTank: return 0.1f; case PartType::Cauldron: return 0.2f; // (#1254)
    case PartType::FusionReactor: return 0.29f;
    case PartType::MassDriver: return 1.3f;
    case PartType::Torch: return 0.25f;
    default: return 0.0f; // Kiln, CokeOven, Chest: nothing over the top but chimneys
    }
}

// (#1254) An essence tank's essence: a pulsing block. (#2465) Code-drawn also when its .glb draws the frame round it.
static void DrawEssence(const Frame& f, const Painter& p) {
    const float pulse = 0.55f + 0.15f * sinf((float)GameClock() * 1.7f);
    p.cube({ 0, f.h * 0.5f, 0 }, { f.w * 0.84f, f.h * 0.86f, f.d * 0.84f }, Color{ (unsigned char)(205 * pulse), (unsigned char)(190 * pulse), (unsigned char)(255 * pulse), 255 });
}

// (#2672) What still draws in code over a part drawn by its .glb: the state the model can't show. The models leave room
// for it (Z:\art-sources\machines\early_build.py): a working furnace's or kiln's door glows in the door's frame (as Door()
// places it, 2 cm proud of the front so it covers the model's door face); a burning campfire's embers; a tank's essence.
static void DrawLive(PartType type, const Frame& f, const Painter& p, bool working) {
    switch (type) {
    case PartType::EssenceTank: DrawEssence(f, p); break;
    case PartType::Furnace: case PartType::Kiln:
        if (working) {
            rlPushMatrix();
            rlRotatef(f.yawDeg, 0, 1, 0);
            const float depth = (fabsf(f.front.x) > 0.5f ? f.w : f.d) * 0.5f;
            p.glow({ 0, f.h * 0.35f, depth + 0.02f }, { f.w * 0.45f, f.h * 0.45f, 0.01f }, Color{ (unsigned char)(220 + 35 * sinf((float)GameClock() * 7.0f)), 120, 40, 255 });
            rlPopMatrix();
        }
        break;
    case PartType::Campfire:
        if (working) p.glow({ 0, 0.165f, 0 }, { 0.22f, 0.06f, 0.22f }, Color{ 255, 120, 30, 255 }); // embers, as DrawMachine
        break;
    case PartType::Cauldron: { // the brew just over the model's rim top (1.12 m), inside its lip; the fire under the pot
        const float bub = working ? 0.8f + 0.2f * sinf((float)GameClock() * 6.0f) : 0.25f;
        p.glow({ 0, f.h + 0.125f, 0 }, { 0.56f, 0.01f, 0.56f }, Color{ (unsigned char)(150 * bub), (unsigned char)(230 * bub), (unsigned char)(160 * bub), 255 });
        if (working) p.glow({ 0, 0.05f, 0 }, { 0.3f, 0.06f, 0.3f }, kGlowOrange);
        break;
    }
    case PartType::Snare: // with a catch: the hare in the noose, as DrawMachine (the frame's slab is half the cell)
        if (working) {
            const float slab = f.h * 0.5f;
            p.cube({ 0.05f, slab + 0.08f, 0.02f }, { 0.16f, 0.1f, 0.24f }, { 130, 105, 80, 255 });
            p.cube({ 0.05f, slab + 0.14f, 0.15f }, { 0.08f, 0.08f, 0.08f }, { 140, 112, 86, 255 });
            p.cube({ 0.03f, slab + 0.21f, 0.15f }, { 0.02f, 0.08f, 0.02f }, { 150, 120, 95, 255 });
            p.cube({ 0.07f, slab + 0.21f, 0.15f }, { 0.02f, 0.08f, 0.02f }, { 150, 120, 95, 255 });
        }
        break;
    case PartType::Torch: // the glowing core over the model's head at the stick (the flame is particles), as DrawMachine
        p.glow({ -f.w * 0.5f + kTorchStick, f.h + 0.03f, -f.d * 0.5f + kTorchStick }, { 0.07f, 0.05f, 0.07f }, Color{ 255, 190, 80, 255 });
        break;
    case PartType::Distillery: // essence dripping on the condenser's front, as DrawMachine
        p.glow({ 0.26f, f.h + 0.15f, 0.101f }, { 0.08f, 0.12f, 0.01f }, working ? Color{ 205, 190, 255, 255 } : Color{ 45, 40, 60, 255 });
        break;
    // (#2672 batch D) The steam tier (Z:\art-sources\machines\steam_build.py). Their models turn with the facing, so these
    // turn too (a code-drawn machine's details stay in plot axes, as before).
    case PartType::CokeOven:
        if (working) {
            rlPushMatrix(); rlRotatef(f.yawDeg, 0, 1, 0);
            p.glow({ 0, f.h * 0.35f, f.d * 0.5f + 0.02f }, { f.w * 0.6f, f.h * 0.35f, 0.01f }, Color{ (unsigned char)(220 + 35 * sinf((float)GameClock() * 7.0f)), 120, 40, 255 });
            rlPopMatrix();
        }
        break;
    case PartType::AlloySmelter: // the melt in each crucible
        if (working) {
            rlPushMatrix(); rlRotatef(f.yawDeg, 0, 1, 0);
            for (float x : { -0.22f, 0.22f }) p.glow({ x, f.h + 0.19f, 0 }, { 0.2f, 0.02f, 0.2f }, kGlowOrange);
            rlPopMatrix();
        }
        break;
    case PartType::ForgeHammer: { // the head, rising and falling between the model's posts
        const float lift = working ? 0.25f * (0.5f + 0.5f * sinf((float)GameClock() * 5.0f)) : 0.25f;
        rlPushMatrix(); rlRotatef(f.yawDeg, 0, 1, 0);
        p.cube({ 0, f.h + 0.2f + lift, 0 }, { 0.35f, 0.18f, 0.3f }, kSteel);
        rlPopMatrix();
        break;
    }
    case PartType::SteamMacerator: case PartType::Macerator: { // the grinder wheel on the front, over the hopper's foot
        rlPushMatrix(); rlRotatef(f.yawDeg, 0, 1, 0); rlTranslatef(0, f.h + 0.12f, f.d * 0.5f + 0.02f); rlRotatef((working ? (float)GameClock() : 0.0f) * 400.0f, 0, 0, 1);
        p.cube({ 0, 0, 0 }, { 0.3f, 0.05f, 0.04f }, kDarkSteel); p.cube({ 0, 0, 0 }, { 0.05f, 0.3f, 0.04f }, kDarkSteel);
        rlPopMatrix();
        break;
    }
    case PartType::SteamLab: case PartType::LvLab: case PartType::MvLab: case PartType::HvLab: { // the dish on its mast, turning while it works, and the screen in the model's bezel
        rlPushMatrix(); rlRotatef(f.yawDeg, 0, 1, 0);
        p.glow({ 0, f.h * 0.3f, f.d * 0.5f + 0.02f }, { f.w * 0.5f, f.h * 0.18f, 0.01f }, working ? Color{ 120, 200, 255, 255 } : Color{ 20, 40, 60, 255 });
        rlTranslatef(-0.25f, f.h, -0.2f); rlRotatef(working ? (float)GameClock() * 45.0f : 0.0f, 0, 1, 0);
        p.cyl({ 0, 0, 0 }, 0.025f, 0.025f, 0.3f, kDarkSteel);
        p.cyl({ 0, 0.3f, 0 }, 0.02f, 0.14f, 0.1f, kSteel);
        rlPopMatrix();
        break;
    }
    // (#2672 batch E) The electric tiers (Z:\art-sources\machines\electric_build.py), turned with their models like the steam tier.
    case PartType::Generator: case PartType::MvGenerator: case PartType::HvGenerator: { // the fan over the model's shroud; each coil drum's end glows
        const float spin = working ? (float)GameClock() : 0.0f;
        rlPushMatrix(); rlRotatef(f.yawDeg, 0, 1, 0);
        if (working) {
            p.glow({ -f.w * 0.5f - 0.005f, f.h * 0.5f, 0 }, { 0.02f, 0.26f, 0.26f }, { 120, 200, 255, 255 }); // over the drum's end cap
            if (type != PartType::Generator) p.glow({ f.w * 0.5f + 0.005f, f.h * 0.5f, 0 }, { 0.02f, 0.26f, 0.26f }, { 120, 200, 255, 255 }); // MV and HV: a drum each side
        }
        rlTranslatef(0, f.h + 0.05f, 0); rlRotatef(spin * 720.0f, 0, 1, 0);
        p.cube({ 0, 0, 0 }, { 0.6f, 0.03f, 0.1f }, kDarkSteel); p.cube({ 0, 0, 0 }, { 0.1f, 0.03f, 0.6f }, kDarkSteel);
        rlPopMatrix();
        break;
    }
    case PartType::OreWasher: { // the washing drum between the model's stands, over its trough; slats to see it turn
        rlPushMatrix(); rlRotatef(f.yawDeg, 0, 1, 0); rlTranslatef(0, f.h + 0.25f, 0); rlRotatef(90, 0, 0, 1);
        rlRotatef((working ? (float)GameClock() : 0.0f) * 180.0f, 0, 1, 0);
        p.cyl({ 0, -f.w * 0.4f, 0 }, 0.22f, 0.22f, f.w * 0.8f, kSteel);
        p.cube({ 0.22f, 0, 0 }, { 0.03f, f.w * 0.78f, 0.06f }, kDarkSteel); p.cube({ -0.22f, 0, 0 }, { 0.03f, f.w * 0.78f, 0.06f }, kDarkSteel);
        rlPopMatrix();
        break;
    }
    case PartType::Centrifuge: // the drum on the model's bearing ring, a marker to see it spin
        rlPushMatrix(); rlRotatef(f.yawDeg, 0, 1, 0); rlTranslatef(0, f.h + 0.02f, 0); rlRotatef((working ? (float)GameClock() : 0.0f) * 900.0f, 0, 1, 0);
        p.cyl({ 0, 0, 0 }, 0.4f, 0.4f, 0.3f, kSteel);
        p.cube({ 0.3f, 0.15f, 0 }, { 0.14f, 0.12f, 0.14f }, kPaint);
        rlPopMatrix();
        break;
    case PartType::WaterPump: case PartType::HandPump: { // the intake pipe through the model's flange, cut at a block below or above (#221), as DrawMachine
        const float lo = -std::min(0.6f, f.roomBelow), hi = f.h + std::min(0.3f, f.roomAbove);
        const float r = type == PartType::HandPump ? 0.07f : 0.08f;
        rlPushMatrix(); rlRotatef(f.yawDeg, 0, 1, 0);
        p.cyl({ -f.w * 0.5f + 0.2f, lo, -f.d * 0.5f + 0.2f }, r, r, hi - lo, kSteel);
        rlPopMatrix();
        break;
    }
    case PartType::Electrolyzer: // the cell between the model's electrodes
        if (working) p.glow({ 0, f.h + 0.05f, 0 }, { 0.1f, 0.1f, 0.1f }, { 150, 220, 255, 255 });
        break;
    case PartType::ArcFurnace: // the arcs where the electrodes enter the model's roof, and the door
        if (working) {
            rlPushMatrix(); rlRotatef(f.yawDeg, 0, 1, 0);
            for (int k = 0; k < 3; ++k) p.glow({ 0.18f * cosf(k * 2.094f), f.h + 0.11f, 0.18f * sinf(k * 2.094f) }, { 0.1f, 0.03f, 0.1f }, { 200, 230, 255, 255 });
            const float depth = (fabsf(f.front.x) > 0.5f ? f.w : f.d) * 0.5f;
            p.glow({ 0, f.h * 0.35f, depth + 0.02f }, { f.w * 0.4f, f.h * 0.3f, 0.01f }, Color{ (unsigned char)(220 + 35 * sinf((float)GameClock() * 7.0f)), 120, 40, 255 });
            rlPopMatrix();
        }
        break;
    case PartType::Miner: // the drill bit under the model's chuck, turning while it works
        rlPushMatrix(); rlRotatef(f.yawDeg, 0, 1, 0); rlTranslatef(0, f.h + 0.1f, 0); rlRotatef((working ? (float)GameClock() : 0.0f) * 300.0f, 0, 1, 0);
        p.cyl({ 0, 0, 0 }, 0.12f, 0.02f, 0.7f, kDarkSteel);
        rlPopMatrix();
        break;
    case PartType::BoreholeRig: case PartType::LvBoreholeRig: { // the drill string down the model's derrick, as DrawMachine
        const bool lv = type == PartType::LvBoreholeRig;
        const float t = (float)GameClock(), stroke = working ? 0.08f * sinf(t * (lv ? 6.0f : 3.0f)) : 0.0f;
        rlPushMatrix(); rlRotatef(f.yawDeg, 0, 1, 0); rlTranslatef(0, f.h + stroke, 0); rlRotatef((working ? t : 0.0f) * (lv ? 360.0f : 180.0f), 0, 1, 0);
        p.cyl({ 0, 0, 0 }, 0.04f, 0.04f, 1.15f, kSteel);
        p.cube({ 0, 0.3f, 0 }, { 0.24f, 0.06f, 0.06f }, kDarkSteel);
        rlPopMatrix();
        break;
    }
    case PartType::PrecisionAssembler: { // the arm on the model's turret and the screen in its bezel, as DrawMachine
        const float t = (float)GameClock(), a = working ? 40.0f * sinf(t * 1.6f) : 0.0f;
        rlPushMatrix(); rlRotatef(f.yawDeg, 0, 1, 0);
        p.glow({ 0, f.h * 0.6f, f.d * 0.5f + 0.02f }, { f.w * 0.4f, f.h * 0.25f, 0.01f }, working ? Color{ 80, 230, 140, 255 } : Color{ 20, 50, 40, 255 });
        rlTranslatef(-f.w * 0.5f + 0.2f, f.h + 0.1f, 0); rlRotatef(a, 0, 1, 0);
        p.cube({ 0, 0.2f, 0 }, { 0.08f, 0.4f, 0.08f }, kPaint);
        rlTranslatef(0, 0.4f, 0); rlRotatef(-60.0f + (working ? 20.0f * sinf(t * 2.3f) : 0.0f), 0, 0, 1);
        p.cube({ 0.22f, 0, 0 }, { 0.44f, 0.06f, 0.06f }, kPaint);
        rlPopMatrix();
        break;
    }
    case PartType::FusionReactor: { // the plasma inside the model's ring of magnets, pulsing while it works, as DrawMachine
        const float pulse = working ? 0.6f + 0.4f * sinf((float)GameClock() * 3.0f) : 0.25f;
        for (int k = 0; k < 16; ++k) {
            const float a = k * 0.3927f;
            p.glow({ 0.31f * cosf(a), f.h + 0.18f, 0.31f * sinf(a) }, { 0.08f, 0.08f, 0.08f }, Color{ (unsigned char)(200 * pulse), (unsigned char)(120 * pulse), (unsigned char)(255 * pulse), 255 });
        }
        break;
    }
    case PartType::MassDriver: // a working driver's coils light over the model's copper ones, as DrawMachine
        if (working) {
            rlPushMatrix(); rlTranslatef(0, f.h + 0.1f, 0); rlRotatef(f.yawDeg, 0, 1, 0); rlRotatef(-35.0f, 1, 0, 0);
            for (int k = 0; k < 5; ++k) p.cube({ 0, 0, 0.1f + 0.35f * k }, { 0.31f, 0.31f, 0.07f }, kGlass);
            rlPopMatrix();
        }
        break;
    default: break;
    }
}

void DrawMachine(PartType type, const Frame& f, const Painter& p, bool working) {
    const float t = (float)GameClock();
    const float spin = working ? t : 0.0f;
    const float x0 = -f.w * 0.5f, z0 = -f.d * 0.5f, top = f.h;
    {   // chimneys (one table with the smoke, #220)
        Stack st[4];
        for (int i = 0, n = Stacks(type, f, st); i < n; ++i) Chimney(p, f, st[i].x, st[i].z, st[i].r, st[i].h, st[i].c);
    }
    if (type == PartType::HandPump || type == PartType::WaterPump || type == PartType::RotaryPump) { // the intake pipe, cut at a block below or above (#221; #1734 the rotary pump)
        const float lo = -std::min(0.6f, f.roomBelow), hi = top + std::min(0.3f, f.roomAbove);
        p.cyl({ x0 + 0.2f, lo, z0 + 0.2f }, type == PartType::HandPump ? 0.07f : 0.08f, type == PartType::HandPump ? 0.07f : 0.08f, hi - lo, kSteel);
    }
    if (f.roomAbove + 1e-3f < TopReach(type)) { // a block sits on it (#221): only the details on the casing's sides
        switch (type) {
        case PartType::BlastFurnace: Door(p, f, working, 0.35f, 0.3f); break;
        case PartType::Furnace: Door(p, f, working); break;
        case PartType::ArcFurnace: Door(p, f, working, 0.4f, 0.3f); break;
        case PartType::Generator: case PartType::MvGenerator: case PartType::HvGenerator: {
            const Color coil = type == PartType::HvGenerator ? Color{ 200, 60, 60, 255 } : type == PartType::MvGenerator ? Color{ 200, 120, 50, 255 } : kCopper;
            rlPushMatrix(); rlTranslatef(x0 - 0.01f, top * 0.5f, 0); rlRotatef(90, 0, 0, 1);
            p.cyl({ 0, -0.02f, 0 }, 0.28f, 0.28f, 0.18f, coil);
            rlPopMatrix();
            if (working) p.glow({ x0 - 0.12f, top * 0.5f, 0 }, { 0.02f, 0.3f, 0.3f }, { 120, 200, 255, 255 });
            break;
        }
        case PartType::Battery: p.cube({ 0, top * 0.5f, f.d * 0.5f + 0.01f }, { f.w * 0.7f, 0.08f, 0.02f }, kPaint); break;
        default: break; // the rest have only top details
        }
        return;
    }
    switch (type) {
    case PartType::Kiln:
        Door(p, f, working);
        break;
    case PartType::CokeOven:
        Door(p, f, working, 0.6f, 0.35f);
        break;
    case PartType::BlastFurnace:
        p.cyl({ 0, top + 0.5f, 0 }, 0.22f, 0.22f, 0.1f, kDarkSteel); // a charging ring
        Door(p, f, working, 0.35f, 0.3f);
        break;
    case PartType::Furnace:
        Door(p, f, working);
        for (int k = 0; k < 3; ++k) p.cube({ x0 + 0.25f + k * 0.25f, top + 0.02f, 0 }, { 0.12f, 0.04f, f.d * 0.6f }, kDarkSteel);
        break;
    case PartType::ArcFurnace:
        for (int k = 0; k < 3; ++k) {
            const float a = k * 2.094f;
            p.cyl({ 0.18f * cosf(a), top, 0.18f * sinf(a) }, 0.04f, 0.04f, 0.55f, { 60, 60, 66, 255 });
            if (working) p.glow({ 0.18f * cosf(a), top + 0.02f, 0.18f * sinf(a) }, { 0.1f, 0.04f, 0.1f }, { 200, 230, 255, 255 });
        }
        Door(p, f, working, 0.4f, 0.3f);
        break;
    case PartType::AlloySmelter:
        for (int k = 0; k < 2; ++k) {
            p.cyl({ (k ? 0.22f : -0.22f), top, 0 }, 0.17f, 0.12f, 0.2f, kBrick);
            if (working) p.glow({ (k ? 0.22f : -0.22f), top + 0.19f, 0 }, { 0.2f, 0.02f, 0.2f }, kGlowOrange);
        }
        break;
    case PartType::Boiler:
        rlPushMatrix(); rlTranslatef(0, top + 0.22f, 0); rlRotatef(90, 0, 0, 1);
        p.cyl({ 0, -f.w * 0.42f, 0 }, 0.2f, 0.2f, f.w * 0.84f, kCopper);    // a horizontal tank
        rlPopMatrix();
        p.cyl({ -x0 - 0.2f, top + 0.42f, 0 }, 0.06f, 0.06f, 0.04f, { 230, 230, 230, 255 }); // gauge
        break;
    case PartType::ForgeHammer: {
        p.cube({ x0 + 0.08f, top + 0.4f, 0 }, { 0.08f, 0.8f, 0.12f }, kDarkSteel);
        p.cube({ -x0 - 0.08f, top + 0.4f, 0 }, { 0.08f, 0.8f, 0.12f }, kDarkSteel);
        p.cube({ 0, top + 0.82f, 0 }, { f.w, 0.08f, 0.14f }, kDarkSteel);
        const float lift = working ? 0.25f * (0.5f + 0.5f * sinf(t * 5.0f)) : 0.25f;
        p.cube({ 0, top + 0.2f + lift, 0 }, { 0.35f, 0.18f, 0.3f }, kSteel);   // the hammer head
        p.cube({ 0, top + 0.03f, 0 }, { 0.45f, 0.06f, 0.4f }, kDarkSteel);      // anvil
        break;
    }
    case PartType::Macerator:
    case PartType::SteamMacerator:
        p.cyl({ 0, top, 0 }, 0.38f, 0.18f, 0.35f, kSteel);                       // hopper
        p.cyl({ 0, top + 0.35f, 0 }, 0.4f, 0.4f, 0.04f, kDarkSteel);
        rlPushMatrix(); rlTranslatef(0, top + 0.12f, f.d * 0.5f + 0.02f); rlRotatef(spin * 400.0f, 0, 0, 1);
        p.cube({ 0, 0, 0 }, { 0.3f, 0.05f, 0.04f }, kDarkSteel); p.cube({ 0, 0, 0 }, { 0.05f, 0.3f, 0.04f }, kDarkSteel); // grinder wheel
        rlPopMatrix();

        break;
    case PartType::Generator:
    case PartType::MvGenerator:
    case PartType::HvGenerator: {
        const Color coil = type == PartType::HvGenerator ? Color{ 200, 60, 60, 255 } : type == PartType::MvGenerator ? Color{ 200, 120, 50, 255 } : kCopper;
        rlPushMatrix(); rlTranslatef(x0 - 0.01f, top * 0.5f, 0); rlRotatef(90, 0, 0, 1);
        p.cyl({ 0, -0.02f, 0 }, 0.28f, 0.28f, 0.18f, coil);                     // the coil drum on the side
        rlPopMatrix();
        rlPushMatrix(); rlTranslatef(0, top + 0.05f, 0); rlRotatef(spin * 720.0f, 0, 1, 0);
        p.cube({ 0, 0, 0 }, { 0.6f, 0.03f, 0.1f }, kDarkSteel); p.cube({ 0, 0, 0 }, { 0.1f, 0.03f, 0.6f }, kDarkSteel); // fan
        rlPopMatrix();
        p.cyl({ 0, top, 0 }, 0.34f, 0.34f, 0.02f, kSteel);
        if (working) p.glow({ x0 - 0.12f, top * 0.5f, 0 }, { 0.02f, 0.3f, 0.3f }, { 120, 200, 255, 255 });
        break;
    }
    case PartType::Battery:
        p.cyl({ -0.2f, top, 0 }, 0.07f, 0.07f, 0.12f, { 200, 40, 40, 255 });
        p.cyl({ 0.2f, top, 0 }, 0.07f, 0.07f, 0.12f, { 30, 30, 30, 255 });
        p.cube({ 0, top * 0.5f, f.d * 0.5f + 0.01f }, { f.w * 0.7f, 0.08f, 0.02f }, kPaint);
        break;
    case PartType::OreWasher:
        rlPushMatrix(); rlTranslatef(0, top + 0.25f, 0); rlRotatef(90, 0, 0, 1); rlRotatef(spin * 180.0f, 0, 1, 0);
        p.cyl({ 0, -f.w * 0.4f, 0 }, 0.22f, 0.22f, f.w * 0.8f, kSteel);        // the washing drum, turning
        rlPopMatrix();
        p.cube({ 0, top + 0.03f, 0 }, { f.w * 0.9f, 0.06f, 0.5f }, kDarkSteel);
        break;
    case PartType::Centrifuge:
        rlPushMatrix(); rlTranslatef(0, top, 0); rlRotatef(spin * 900.0f, 0, 1, 0);
        p.cyl({ 0, 0, 0 }, 0.4f, 0.4f, 0.3f, kSteel);
        p.cube({ 0.3f, 0.15f, 0 }, { 0.14f, 0.12f, 0.14f }, kPaint);           // a marker to see it spin
        rlPopMatrix();
        break;
    case PartType::HandPump: // (#280) a wooden post with a lever and a spout, its intake pipe down into the water
        p.cube({ 0.0f, top + 0.35f, 0.0f }, { 0.16f, 0.7f, 0.16f }, { 110, 80, 55, 255 });
        p.cube({ 0.22f, top + 0.68f, 0.0f }, { 0.55f, 0.05f, 0.06f }, kSteel);
        p.cyl({ -0.1f, top + 0.45f, 0.0f }, 0.04f, 0.04f, 0.18f, kSteel);
        break;
    case PartType::WaterPump:
        p.cyl({ 0.1f, top, 0.1f }, 0.28f, 0.28f, 0.45f, { 70, 120, 190, 255 }); // tank
        break;
    case PartType::Electrolyzer:
        p.cyl({ -0.22f, top, 0 }, 0.16f, 0.16f, 0.5f, { 230, 230, 230, 255 }); // oxygen
        p.cyl({ 0.22f, top, 0 }, 0.16f, 0.16f, 0.5f, { 120, 160, 230, 255 });  // hydrogen
        if (working) p.glow({ 0, top + 0.05f, 0 }, { 0.1f, 0.1f, 0.1f }, { 150, 220, 255, 255 });
        break;
    case PartType::ChemicalReactor:
        p.cyl({ 0, top, 0 }, 0.3f, 0.36f, 0.45f, { 120, 170, 120, 255 });
        p.cyl({ 0, top + 0.45f, 0 }, 0.12f, 0.3f, 0.15f, { 120, 170, 120, 255 }, 0.9f);
        p.cyl({ x0 + 0.12f, top, 0 }, 0.05f, 0.05f, 0.6f, kSteel);
        break;
    case PartType::Refinery:
        p.cyl({ 0, top, 0 }, 0.22f, 0.26f, 1.6f, kSteel);                      // the distillation column
        for (int k = 1; k <= 4; ++k) p.cyl({ 0, top + 0.35f * k, 0 }, 0.29f, 0.29f, 0.04f, kDarkSteel);
        p.cyl({ 0, top + 1.6f, 0 }, 0.05f, 0.05f, 0.25f, kDarkSteel);
        break;
    case PartType::Miner: {
        // A derrick and a drill bit under the casing's front edge, turning while it works.
        for (int k = 0; k < 4; ++k) p.cube({ (k & 1 ? 0.35f : -0.35f), top + 0.45f, (k & 2 ? 0.35f : -0.35f) }, { 0.05f, 0.9f, 0.05f }, kPaint);
        p.cube({ 0, top + 0.9f, 0 }, { 0.8f, 0.06f, 0.8f }, kPaint);
        rlPushMatrix(); rlTranslatef(0, top + 0.1f, 0); rlRotatef(spin * 300.0f, 0, 1, 0);
        p.cyl({ 0, 0, 0 }, 0.12f, 0.02f, 0.7f, kDarkSteel);
        rlPopMatrix();
        break;
    }
    case PartType::BoreholeRig: case PartType::LvBoreholeRig: { // (#2071) a derrick: four legs leaning in to a crown block, the drill string down its middle
        const bool lv = type == PartType::LvBoreholeRig;
        const Color leg = lv ? kPaint : Color{ 120, 88, 56, 255 }; // steel, or timber
        for (int k = 0; k < 4; ++k) {
            const float sx = k & 1 ? 1.0f : -1.0f, sz = k & 2 ? 1.0f : -1.0f;
            rlPushMatrix(); rlTranslatef(sx * 0.27f, top + 0.6f, sz * 0.27f); rlRotatef(-sz * 10.0f, 1, 0, 0); rlRotatef(sx * 10.0f, 0, 0, 1);
            p.cube({ 0, 0, 0 }, { 0.06f, 1.22f, 0.06f }, leg);
            rlPopMatrix();
        }
        p.cube({ 0, top + 0.55f, 0 }, { 0.62f, 0.05f, 0.62f }, leg);             // a brace ring halfway up
        p.cube({ 0, top + 1.2f, 0 }, { 0.22f, 0.1f, 0.22f }, kDarkSteel);         // the crown block
        const float stroke = working ? 0.08f * sinf(t * (lv ? 6.0f : 3.0f)) : 0.0f; // the string rises and falls with each turn
        rlPushMatrix(); rlTranslatef(0, top + stroke, 0); rlRotatef(spin * (lv ? 360.0f : 180.0f), 0, 1, 0);
        p.cyl({ 0, 0, 0 }, 0.04f, 0.04f, 1.15f, kSteel);                          // the drill string
        p.cube({ 0, 0.3f, 0 }, { 0.24f, 0.06f, 0.06f }, kDarkSteel);             // the rotary table's dogs, to see it turn
        rlPopMatrix();
        if (lv) p.cube({ 0, top * 0.5f, f.d * 0.5f + 0.01f }, { f.w * 0.6f, 0.08f, 0.02f }, { 200, 200, 205, 255 }); // an LV band
        break;
    }
    case PartType::PrecisionAssembler: {
        p.cube({ 0, top + 0.02f, 0 }, { f.w * 0.8f, 0.04f, f.d * 0.8f }, kDarkSteel);
        const float a = working ? 40.0f * sinf(t * 1.6f) : 0.0f;
        rlPushMatrix(); rlTranslatef(x0 + 0.2f, top, 0); rlRotatef(a, 0, 1, 0);
        p.cube({ 0, 0.25f, 0 }, { 0.08f, 0.5f, 0.08f }, kPaint);
        rlTranslatef(0, 0.5f, 0); rlRotatef(-60.0f + (working ? 20.0f * sinf(t * 2.3f) : 0.0f), 0, 0, 1);
        p.cube({ 0.22f, 0, 0 }, { 0.44f, 0.06f, 0.06f }, kPaint);               // the arm
        rlPopMatrix();
        rlPushMatrix(); rlRotatef(f.yawDeg, 0, 1, 0);
        p.glow({ 0, top * 0.6f, (fabsf(f.front.x) > 0.5f ? f.w : f.d) * 0.5f + 0.01f }, { f.w * 0.4f, f.h * 0.25f, 0.02f }, working ? Color{ 80, 230, 140, 255 } : Color{ 20, 50, 40, 255 }); // screen
        rlPopMatrix();
        break;
    }
    case PartType::LvLab: case PartType::MvLab: case PartType::HvLab: case PartType::SteamLab: { // (#1193; #1271 L6: the steam lab too) a research lab: a white bench, flasks, a dish on a mast
        const Color band = type == PartType::SteamLab ? Color{ 190, 150, 90, 255 } : type == PartType::LvLab ? Color{ 90, 150, 220, 255 } : type == PartType::MvLab ? Color{ 230, 150, 60, 255 } : Color{ 180, 90, 210, 255 }; // its tier's colour
        p.cube({ 0, top * 0.55f, 0 }, { f.w * 1.01f, 0.06f, f.d * 1.01f }, band);
        for (int k = -1; k <= 1; ++k) p.cyl({ k * 0.18f, top, 0.12f }, 0.05f, 0.03f, 0.16f, kGlass);  // flasks
        rlPushMatrix(); rlTranslatef(-0.25f, top, -0.2f); rlRotatef(working ? t * 45.0f : 0.0f, 0, 1, 0);
        p.cyl({ 0, 0, 0 }, 0.025f, 0.025f, 0.3f, kDarkSteel);                                  // the mast
        p.cyl({ 0, 0.3f, 0 }, 0.02f, 0.14f, 0.1f, kSteel);                                      // the dish
        rlPopMatrix();
        rlPushMatrix(); rlRotatef(f.yawDeg, 0, 1, 0);
        p.glow({ 0, top * 0.3f, (fabsf(f.front.x) > 0.5f ? f.w : f.d) * 0.5f + 0.01f }, { f.w * 0.5f, f.h * 0.18f, 0.02f }, working ? Color{ 120, 200, 255, 255 } : Color{ 20, 40, 60, 255 }); // its screen
        rlPopMatrix();
        break;
    }
    case PartType::ResearchTable: { // (#1252, #1327) a wooden table: an open tome and a crystal on it
        p.cube({ 0.1f, top + 0.02f, 0.0f }, { 0.36f, 0.04f, 0.26f }, Color{ 225, 215, 190, 255 });                 // the open tome
        p.cube({ 0.1f, top + 0.045f, 0.0f }, { 0.02f, 0.01f, 0.26f }, Color{ 120, 70, 50, 255 });                 // its spine
        p.glow({ -0.28f, top + 0.08f, 0.15f }, { 0.07f, 0.14f, 0.07f }, Color{ 170, 230, 255, 255 });             // a resonant crystal
        break;
    }
    case PartType::ManaSiphon: { // (#1252) a stone base and a violet crystal column that pulses while it draws
        const float pulse = working ? 0.6f + 0.4f * sinf(t * 2.5f) : 0.2f;
        p.cyl({ 0, top, 0 }, 0.12f, 0.06f, 0.55f, kDarkSteel);
        p.glow({ 0, top + 0.62f, 0 }, { 0.1f, 0.16f, 0.1f }, Color{ (unsigned char)(170 * pulse), (unsigned char)(130 * pulse), (unsigned char)(255 * pulse), 255 });
        break;
    }
    case PartType::Distillery: { // (#1254) a copper still: its pot, a swan neck over to a cooling coil, a glow while it boils
        p.cyl({ -0.15f, top, 0 }, 0.08f, 0.22f, 0.3f, kCopper);                                  // the pot's dome
        p.cyl({ -0.15f, top + 0.3f, 0 }, 0.03f, 0.04f, 0.15f, kCopper);                          // the neck
        p.cube({ 0.05f, top + 0.44f, 0 }, { 0.42f, 0.04f, 0.04f }, kCopper);                      // the arm
        p.cyl({ 0.26f, top, 0 }, 0.1f, 0.1f, 0.42f, kDarkSteel);                                  // the condenser
        p.glow({ 0.26f, top + 0.15f, 0.101f }, { 0.08f, 0.12f, 0.01f }, working ? Color{ 205, 190, 255, 255 } : Color{ 45, 40, 60, 255 }); // essence dripping
        break;
    }
    case PartType::EssenceTank: { // (#1254) a glass tank on a steel band; its essence shimmers
        DrawEssence(f, p);
        p.cube({ 0, top + 0.03f, 0 }, { f.w * 1.01f, 0.06f, f.d * 1.01f }, kSteel);
        break;
    }
    case PartType::Cauldron: { // (#1254) an iron pot on legs; the brew glows and bubbles while it works
        p.cyl({ 0, top, 0 }, 0.42f, 0.36f, 0.12f, kDarkSteel);                                   // the rim
        const float bub = working ? 0.8f + 0.2f * sinf(t * 6.0f) : 0.25f;
        p.glow({ 0, top + 0.1f, 0 }, { 0.6f, 0.02f, 0.6f }, Color{ (unsigned char)(150 * bub), (unsigned char)(230 * bub), (unsigned char)(160 * bub), 255 });
        if (working) p.glow({ 0, 0.02f, 0 }, { 0.5f, 0.04f, 0.5f }, kGlowOrange);                // its fire under it
        break;
    }
    case PartType::ManaDynamo: { // (#1252) a coil that spins while it turns mana into power
        rlPushMatrix(); rlTranslatef(0, top + 0.12f, 0); rlRotatef(working ? t * 120.0f : 0.0f, 0, 1, 0);
        for (int k = 0; k < 4; ++k) p.cube({ 0.16f * cosf(k * 1.5708f), 0, 0.16f * sinf(k * 1.5708f) }, { 0.08f, 0.2f, 0.08f }, kCopper);
        rlPopMatrix();
        p.glow({ 0, top + 0.26f, 0 }, { 0.08f, 0.04f, 0.08f }, working ? Color{ 160, 140, 255, 255 } : Color{ 40, 30, 70, 255 });
        break;
    }
    case PartType::FusionReactor: {
        const float pulse = working ? 0.6f + 0.4f * sinf(t * 3.0f) : 0.25f;
        for (int k = 0; k < 16; ++k) {
            const float a = k * 0.3927f;
            const Vector3 c = { 0.42f * cosf(a), top + 0.18f, 0.42f * sinf(a) };
            p.cube(c, { 0.16f, 0.22f, 0.16f }, kSteel);
            p.glow({ c.x * 0.8f, c.y, c.z * 0.8f }, { 0.06f, 0.06f, 0.06f }, Color{ (unsigned char)(200 * pulse), (unsigned char)(120 * pulse), (unsigned char)(255 * pulse), 255 });
        }
        break;
    }
    case PartType::MassDriver:
        rlPushMatrix(); rlTranslatef(0, top + 0.1f, 0); rlRotatef(f.yawDeg, 0, 1, 0); rlRotatef(-35.0f, 1, 0, 0);
        p.cube({ 0, 0, 0.8f }, { 0.22f, 0.22f, 1.8f }, kSteel);                // the launch rail, raised
        for (int k = 0; k < 5; ++k) p.cube({ 0, 0, 0.1f + 0.35f * k }, { 0.3f, 0.3f, 0.06f }, working ? kGlass : kCopper);
        rlPopMatrix();
        break;
    case PartType::Snare: { // (#176) a bent sapling and a noose on the frame; with a catch, a small furry animal in it
        const float slab = top * 0.5f; // the frame is a half-cell slab
        const Color wood = { 120, 90, 55, 255 }, cord = { 200, 180, 130, 255 };
        p.cube({ x0 + 0.06f, slab + 0.18f, 0 }, { 0.04f, 0.36f, 0.04f }, wood);               // the spring pole
        p.cube({ x0 + 0.2f, slab + 0.36f, 0 }, { 0.3f, 0.03f, 0.03f }, wood);                 // bent over
        p.cube({ 0.05f, slab + 0.2f, 0 }, { 0.015f, 0.32f, 0.015f }, cord);                   // the line
        p.cube({ 0.05f, slab + 0.03f, 0 }, { 0.14f, 0.02f, 0.14f }, cord);                    // the noose
        if (working) {
            p.cube({ 0.05f, slab + 0.08f, 0.02f }, { 0.16f, 0.1f, 0.24f }, { 130, 105, 80, 255 });   // a hare-sized body
            p.cube({ 0.05f, slab + 0.14f, 0.15f }, { 0.08f, 0.08f, 0.08f }, { 140, 112, 86, 255 });  // head
            p.cube({ 0.03f, slab + 0.21f, 0.15f }, { 0.02f, 0.08f, 0.02f }, { 150, 120, 95, 255 });  // ears
            p.cube({ 0.07f, slab + 0.21f, 0.15f }, { 0.02f, 0.08f, 0.02f }, { 150, 120, 95, 255 });
        }
        break;
    }
    case PartType::LaunchPad: { // (#4326) a hazard-striped rim and a flame plate on the half-cell slab; flat, so pads tile into a deck
        const float slab = top * 0.5f;
        for (float side : { -1.0f, 1.0f }) {
            p.cube({ 0, slab + 0.005f, side * (f.d * 0.5f - 0.03f) }, { f.w - 0.02f, 0.01f, 0.04f }, kPaint);
            p.cube({ side * (f.w * 0.5f - 0.03f), slab + 0.005f, 0 }, { 0.04f, 0.01f, f.d - 0.1f }, kPaint);
        }
        p.cube({ 0, slab + 0.008f, 0 }, { f.w * 0.44f, 0.016f, f.d * 0.44f }, kDarkSteel);
        break;
    }
    case PartType::Torch: { // (#218) the wrapped head on the thin stick (its low x/z corner: placed torches aren't turned)
        // #558: the flame is particles (ambience.cpp, from Machine_SmokePoints); only a small glowing core stays here, so
        // the head reads lit where no particles are drawn.
        p.cube({ x0 + kTorchStick, top - 0.03f, z0 + kTorchStick }, { 0.13f, 0.08f, 0.13f }, kDarkSteel);
        p.glow({ x0 + kTorchStick, top + 0.03f, z0 + kTorchStick }, { 0.07f, 0.05f, 0.07f }, Color{ 255, 190, 80, 255 });
        break;
    }
    case PartType::Campfire: { // #552: a firepit - a ring of stones round the ash bed, logs leaning in a teepee (flames: ambience.cpp)
        const Color stone = { 150, 145, 138, 255 }, stoneDark = { 122, 117, 110, 255 }, bark = { 92, 64, 40, 255 }, charred = { 40, 32, 28, 255 };
        const float bed = 0.125f;
        for (int k = 0; k < 10; ++k) {
            const float a = 2.0f * PI * k / 10.0f + 0.13f * (k % 3);
            const float s = 0.13f + 0.03f * ((k * 7) % 3);                                        // a little irregular
            p.cube({ 0.4f * cosf(a), bed + s * 0.35f, 0.4f * sinf(a) }, { s, s * 0.75f, s * 0.9f }, (k & 1) ? stone : stoneDark);
        }
        for (int k = 0; k < 5; ++k) { // tilted 32 degrees in, feet on a 0.24 m circle, tops meeting over the middle
            const float a = 360.0f * k / 5.0f + 15.0f;
            rlPushMatrix();
            rlRotatef(a, 0, 1, 0);
            rlTranslatef(0.24f, bed, 0.0f);
            rlRotatef(32.0f, 0, 0, 1); // leans toward -x: the centre
            p.cyl({ 0, 0, 0 }, 0.035f, 0.045f, 0.5f, k == 0 ? charred : bark);
            p.cube({ 0, 0.02f, 0 }, { 0.1f, 0.06f, 0.1f }, charred);                              // the burnt foot
            rlPopMatrix();
        }
        if (working) p.glow({ 0, bed + 0.04f, 0 }, { 0.22f, 0.06f, 0.22f }, Color{ 255, 120, 30, 255 }); // embers
        break;
    }
    case PartType::Chest:
        p.cube({ 0, top - 0.06f, 0 }, { f.w * 1.02f, 0.06f, f.d * 1.02f }, kDarkSteel);  // a banded lid
        rlPushMatrix(); rlRotatef(f.yawDeg, 0, 1, 0);
        p.cube({ 0, top * 0.7f, (fabsf(f.front.x) > 0.5f ? f.w : f.d) * 0.5f + 0.02f }, { 0.12f, 0.14f, 0.04f }, kPaint); // the latch
        rlPopMatrix();
        break;
    default: break;
    }
}

} // namespace

// Per plot, rebuilt when its version changes: each machine's floor centre (plot metres), size and facing.
namespace {
    struct MachineSpot { int part; PartType type; Vector3 floorPlot; Frame f; float buried = 0.0f; bool artOnly = false; }; // buried: 1 - sky exposure (#284); artOnly: no machine, only its .glb (#2465)
    struct PlotCache { uint32_t version = 0xFFFFFFFFu; uint64_t serial = 0; std::vector<MachineSpot> spots; std::vector<Part> snap; std::vector<std::pair<int, FreeXform>> snapFree; };
    std::unordered_map<uint64_t, PlotCache> plotCache; // key: body id ^ plot id

    // A machine's frame from its footprint: the floor centre in plot metres, size and facing.
    bool SpotOf(const Plot& plot, size_t i, MachineSpot& s) {
        static thread_local std::vector<std::pair<Int3, CellShape>>* fpP = nullptr; if (!fpP) fpP = new std::vector<std::pair<Int3, CellShape>>(); auto& fp = *fpP; // (#1133, #485: MinGW frees thread_local storage before running its destructor at thread exit: never destroyed)
        const Part& part = plot.parts[i];
        Plot::Footprint(part, fp);
        if (fp.empty()) return false;
        Int3 lo = fp[0].first, hi = fp[0].first;
        for (auto& c : fp) { lo = { std::min(lo.x, c.first.x), std::min(lo.y, c.first.y), std::min(lo.z, c.first.z) }; hi = { std::max(hi.x, c.first.x), std::max(hi.y, c.first.y), std::max(hi.z, c.first.z) }; }
        s.part = (int)i; s.type = part.type;
        s.floorPlot = { (lo.x + hi.x + 1) * 0.5f * kCellSize, lo.y * kCellSize, (lo.z + hi.z + 1) * 0.5f * kCellSize };
        s.f.w = (hi.x - lo.x + 1) * kCellSize; s.f.h = (hi.y - lo.y + 1) * kCellSize; s.f.d = (hi.z - lo.z + 1) * kCellSize;
        const int* m = Orientation(part.orient);
        Vector3 front = { (float)m[2], 0.0f, (float)m[8] };              // the part's +z, flattened
        if (Vector3LengthSqr(front) < 0.5f) front = { 0, 0, 1 };
        s.f.front = Vector3Normalize(front);
        s.f.yawDeg = atan2f(s.f.front.x, s.f.front.z) * RAD2DEG;
        if (FreeXform x; plot.freeXform((int)i, x)) { // (#3289) free decor drawn by a .glb: the model stands at the free pose
            s.floorPlot.x += x.ox / 16.0f * kCellSize;
            s.floorPlot.z += x.oz / 16.0f * kCellSize;
            s.f.front = FreeDir(x, { 0, 0, 1 });
            s.f.yawDeg = x.yaw10 * 0.1f;
        }
        // Room for details (#221): whole free cell layers over the footprint (4 = open), and under its intake
        // corner (the pump pipes stand at the footprint's low x/z corner).
        auto other = [&](int x, int y, int z) { const int q = plot.partAt({ x, y, z }); return q >= 0 && q != (int)i; };
        for (int k = 1; k <= 4; ++k) {
            bool hit = false;
            for (int x = lo.x; x <= hi.x && !hit; ++x)
                for (int z = lo.z; z <= hi.z && !hit; ++z) hit = other(x, hi.y + k, z);
            if (hit) { s.f.roomAbove = (k - 1) * kCellSize; break; }
        }
        for (int k = 1; k <= 2; ++k)
            if (other(lo.x, lo.y - k, lo.z)) { s.f.roomBelow = (k - 1) * kCellSize; break; }
        return true;
    }
}

static std::shared_ptr<const art::ArtModel> PartArt(const Part& p, const art::ModelEntry** entry);

int Machine_SmokePoints(const Plot& plot, size_t part, Vector3* outBody, int max) {
    MachineSpot s;
    if (max <= 0 || part >= plot.parts.size() || !SpotOf(plot, part, s)) return 0;
    Stack st[4];
    const int n = Stacks(s.type, s.f, st);
    // (#2685) A .glb turns with the part's facing and carries its chimney: its stacks turn too (x along R, z along the
    // front F; R = (F.z, 0, -F.x), the turn Machines_SubmitArt gives the model). The code model's chimneys stay put.
    const bool turned = n > 0 && PartArt(plot.parts[part], nullptr) != nullptr;
    const Vector3 F = s.f.front, R = { F.z, 0.0f, -F.x };
    int k = 0;
    for (int i = 0; i < n && k < max; ++i) { // the chimney tops (#220: the smoke came off the wrong corner, in the air)
        const float dx = turned ? st[i].x * R.x + st[i].z * F.x : st[i].x, dz = turned ? st[i].x * R.z + st[i].z * F.z : st[i].z;
        outBody[k++] = plot.toBody({ s.floorPlot.x + dx, s.floorPlot.y + s.f.h + st[i].h + 0.06f, s.floorPlot.z + dz });
    }
    if (k == 0 && n == 0 && StacksAll(s.type, s.f, st) > 0) return 0; // chimneys capped by a block above: no smoke (#221)
    if (s.type == PartType::Torch) { // the flame's foot, just over the head on the stick (#558)
        outBody[0] = plot.toBody({ s.floorPlot.x - s.f.w * 0.5f + kTorchStick, s.floorPlot.y + s.f.h + 0.05f, s.floorPlot.z - s.f.d * 0.5f + kTorchStick });
        return 1;
    }
    if (k == 0) { // no chimney: off the middle of the top (the campfire: just over its flames)
        const float up = s.type == PartType::Campfire ? 0.5f : s.f.h + 0.05f;
        outBody[k++] = plot.toBody({ s.floorPlot.x, s.floorPlot.y + up, s.floorPlot.z });
    }
    return k;
}

static int spotsRecomputed = 0; // BuildSpot calls since reset: the tests read how much a rebuild did
int Machines_SpotsRecomputed() { return spotsRecomputed; }
void Machines_ResetSpotCount() { spotsRecomputed = 0; }

// Sky exposure 1 m over the floor: the terrain's rule, as plot cells (#216, #284). Terrain edits do not
// bump plot.version, so reused spots re-run just this probe on a partial update.
static void RefreshBuried(const Planetoid& body, const Plot& plot, MachineSpot& s) {
    if (!body.field) return;
    const Vector3 at = plot.toBody({ s.floorPlot.x, s.floorPlot.y + 1.0f, s.floorPlot.z });
    const float len = Vector3Length(at);
    if (len <= 1.0f) return; // inside the body: no sky probe, leave buried unchanged
    float sky = 1.0f;
    body.field->materialSky(at, 1.0f, 1.0f, Vector3Scale(at, 1.0f / len), sky);
    s.buried = 1.0f - sky;
}

static bool BuildSpot(const Planetoid& body, const Plot& plot, size_t i, MachineSpot& out) {
    ++spotsRecomputed;
    const Part& part = plot.parts[i];
    // (#2465) A part that is no machine gets a spot while a .glb draws it (models.txt): only that model, no details.
    const bool detailed = IsMachine(part.type) || part.type == PartType::HandPump || part.type == PartType::Torch || part.type == PartType::Snare || part.type == PartType::LaunchPad;
    const bool artOnly = !detailed && (gPartArtModelOf ? gPartArtModelOf(part) : gPartArtModel && gPartArtModel(part.type));
    if (part.type == PartType::Count || (!detailed && !artOnly)) return false;
    if (!SpotOf(plot, i, out)) return false;
    out.artOnly = artOnly;
    RefreshBuried(body, plot, out);
    return true;
}

// The plot's machine spots, rebuilt when the plot changed: only the spots a version change can affect.
static const PlotCache& SpotsOf(const Planetoid& body, const Plot& plot) {
    PlotCache& pc = plotCache[(body.id * 1315423911ull) ^ plot.id];
    if (pc.version == plot.version && pc.serial == plot.serial.v) return pc;
    if (pc.serial != plot.serial.v) { pc.snap.clear(); pc.snapFree.clear(); pc.spots.clear(); } // a new Plot instance under the same key: no snapshot to diff against
    const bool probeOn = PartsProbe_On(); // (#3564) gate on the env flag: Windows test processes read GetTime() ~0 (kb core.gotcha-headless-gettime)
    const double probeSpots0 = probeOn ? GetTime() : 0.0; // (#3564)
    std::vector<MachineSpot> spots;
    if (pc.snap.empty()) { // first build / after Machines_ArtChanged: nothing cached to diff against
        for (size_t i = 0; i < plot.parts.size(); ++i) { MachineSpot s; if (BuildSpot(body, plot, i, s)) spots.push_back(s); }
    } else {
        // Part indices never move (remove tombstones, place appends), so a snapshot diff names exactly what changed.
        std::vector<char> changed(std::max(pc.snap.size(), plot.parts.size()), 0);
        auto snapFreeAt = [&](size_t i, FreeXform& x) { // snapFree is sorted by index
            auto it = std::lower_bound(pc.snapFree.begin(), pc.snapFree.end(), (int)i, [](const std::pair<int, FreeXform>& p, int v) { return p.first < v; });
            if (it != pc.snapFree.end() && it->first == (int)i) { x = it->second; return true; }
            return false;
        };
        for (size_t i = 0; i < changed.size(); ++i) {
            if (i >= plot.parts.size() || i >= pc.snap.size()) { changed[i] = 1; continue; } // a removed or new index
            const Part& a = pc.snap[i]; const Part& b = plot.parts[i];
            if (a.type != b.type || a.origin.x != b.origin.x || a.origin.y != b.origin.y || a.origin.z != b.origin.z || a.orient != b.orient || a.material != b.material || a.tint != b.tint) { changed[i] = 1; continue; }
            FreeXform xa{}, xb{}; const bool ha = snapFreeAt(i, xa), hb = plot.freeXform((int)i, xb);
            if (ha != hb || (ha && (xa.ox != xb.ox || xa.oz != xb.oz || xa.yaw10 != xb.yaw10))) changed[i] = 1;
        }
        std::unordered_set<Int3> dirtyCells; // cells a changed part used to cover or covers now: only probes reaching them can move
        std::vector<std::pair<Int3, CellShape>> fp;
        auto addFootprint = [&](const Part& p) { Plot::Footprint(p, fp); for (auto& c : fp) dirtyCells.insert(c.first); };
        for (size_t i = 0; i < changed.size() && !changed.empty(); ++i) if (changed[i]) {
            if (i < pc.snap.size() && pc.snap[i].type != PartType::Count) addFootprint(pc.snap[i]);
            if (i < plot.parts.size() && plot.parts[i].type != PartType::Count) addFootprint(plot.parts[i]);
        }
        std::unordered_map<int, const MachineSpot*> byPart; // the cached spot for a part index, by part
        for (const MachineSpot& s : pc.spots) byPart[s.part] = &s;
        auto probeHitsDirty = [&](const MachineSpot& s) { // the cells SpotOf's roomAbove/roomBelow probes (kCellSize cells, whole layers)
            Plot::Footprint(plot.parts[s.part], fp); if (fp.empty()) return false;
            Int3 lo = fp[0].first, hi = fp[0].first;
            for (auto& c : fp) { lo = { std::min(lo.x, c.first.x), std::min(lo.y, c.first.y), std::min(lo.z, c.first.z) }; hi = { std::max(hi.x, c.first.x), std::max(hi.y, c.first.y), std::max(hi.z, c.first.z) }; }
            for (int k = 1; k <= 4; ++k) for (int x = lo.x; x <= hi.x; ++x) for (int z = lo.z; z <= hi.z; ++z) if (dirtyCells.count({ x, hi.y + k, z })) return true;
            for (int k = 1; k <= 2; ++k) if (dirtyCells.count({ lo.x, lo.y - k, lo.z })) return true;
            return false;
        };
        for (size_t i = 0; i < changed.size(); ++i) {
            if (i >= plot.parts.size()) continue; // removed index: no part to build
            auto it = byPart.find((int)i);
            if (!changed[i] && it != byPart.end() && !probeHitsDirty(*it->second)) { MachineSpot copy = *it->second; RefreshBuried(body, plot, copy); spots.push_back(copy); continue; }
            MachineSpot s; if (BuildSpot(body, plot, i, s)) spots.push_back(s);
        }
    }
    pc.spots = std::move(spots);
    pc.snap = plot.parts; // snapshot for the next diff, sorted free transforms included
    pc.snapFree.clear();
    for (const auto& kv : plot.freeX) pc.snapFree.emplace_back(kv.first, kv.second);
    std::sort(pc.snapFree.begin(), pc.snapFree.end(), [](const std::pair<int, FreeXform>& a, const std::pair<int, FreeXform>& b) { return a.first < b.first; });
    pc.version = plot.version; pc.serial = plot.serial.v;
    if (probeOn) Profiler_Sample("probe:machinemodels spots", (GetTime() - probeSpots0) * 1000.0); // (#3564)
    return pc;
}

// The spot's frame (x east, y up, z north, origin on its floor centre) -> render space, the translation in double (#284).
static Matrix SpotModel(const Planetoid& body, const Plot& pl, const MachineSpot& s, const DVec3& renderOrigin) {
    const Vector3 off = Vector3Add(Vector3Add(Vector3Scale(pl.east, s.floorPlot.x), Vector3Scale(pl.up, s.floorPlot.y)), Vector3Scale(pl.north, s.floorPlot.z));
    Matrix axes = MatrixIdentity();
    axes.m0 = pl.east.x; axes.m4 = pl.up.x; axes.m8 = pl.north.x;
    axes.m1 = pl.east.y; axes.m5 = pl.up.y; axes.m9 = pl.north.y;
    axes.m2 = pl.east.z; axes.m6 = pl.up.z; axes.m10 = pl.north.z;
    return MatrixMultiply(axes, body.localModel(DVec3(pl.origin.x + off.x, pl.origin.y + off.y, pl.origin.z + off.z), renderOrigin));
}

void Machines_ArtChanged() { // (#2465) the spot lists depend on which parts a model draws
    for (auto& kv : plotCache) { kv.second.version = 0xFFFFFFFFu; kv.second.snap.clear(); kv.second.snapFree.clear(); }
}

std::string Machines_PartArtId(PartType t) {
    switch (t) { // (#2465) placed by the world, their cost item is what they break into ("stone"): their own name
    case PartType::Meteorite: return "part:meteorite";
    case PartType::RuinCache: return "part:ruin_cache";
    case PartType::PressurePlate: return "part:pressure_plate";
    case PartType::GasVent: return "part:gas_vent";
    case PartType::Lever: return "part:lever"; // (#2672 batch F) pulled: "part:lever_pulled"; a gate's states likewise (PartArt)
    default: break;
    }
    const char* item = PartCostItem(t);
    return item && *item ? std::string("part:") + item : std::string();
}

// (#2452) The art model drawing a spot's part type (models.txt "part:<item>"), with its entry; null: the code model.
static std::shared_ptr<const art::ArtModel> SpotArt(PartType t, const art::ModelEntry** entry) {
    const std::string id = Machines_PartArtId(t);
    return id.empty() ? nullptr : art::ArtModelFor(id, entry);
}

// (#2465) The art model drawing one part: a part whose item varies tries "part:<its item>" first (a multiblock casing's
// material, a tiered machine's variant), then its type's model. A multiblock part has no shared fallback: each material
// is its own look (user, 2026-11-29: colours = casing material). A tiered variant falls back to its family's base model.
static std::shared_ptr<const art::ArtModel> PartArt(const Part& p, const art::ModelEntry** entry) {
    if (IsShape(p.type)) return nullptr;
    if (IsMetalPart(p)) return art::ArtModelFor(std::string("part:") + PartItem(p), entry); // (#5636) its own model or the tinted mesh, never the wooden one
    const bool multiblock = IsMultiblockPart(p.type);
    if (multiblock || (p.material > 0 && IsMachine(p.type))) {
        const char* item = PartItem(p);
        if (item && *item)
            if (auto m = art::ArtModelFor(std::string("part:") + item, entry)) return m;
        if (multiblock) return nullptr;
    }
    // (#2672 batch F) A part whose state is its material has a model per state; a missing one draws the code model, not
    // the base state's (a vault door must not look like a fence gate).
    const char* state = p.type == PartType::Lever && p.material == 1 ? "part:lever_pulled" // pulled (Dungeon_PullLever)
                      : GateLocked(p) ? "part:gate_vault" : GatePortcullis(p) ? "part:gate_portcullis" : nullptr;
    if (state) return art::ArtModelFor(state, entry);
    return SpotArt(p.type, entry);
}

bool Machines_PartHasArt(const Part& p) { return PartArt(p, nullptr) != nullptr; }

static int adaptersLastFrame = 0;
int Machines_AdaptersDrawn() { return adaptersLastFrame; }

// (#2558) Adapters (models.txt "attach"): where an attached part (a bellows) touches a host (a bloomery) on a side face,
// the adapter (a tuyere) is drawn on the shared cell face in line with the attached part's joint (its nozzle tip), its +z
// out of the host. Touching is the sim's rule (factory.cpp: a neighbouring cell); a face the attached part's front meets
// is taken first. Both parts must be drawn by their models: a code-model host has no room made for it.
static void SubmitAdapters(const Planetoid& body, const Plot& plot, const MachineSpot& s, const DVec3& renderOrigin) {
    const std::string id = Machines_PartArtId(s.type);
    if (id.empty()) return;
    static std::vector<std::pair<Int3, CellShape>> fp; // main thread only (the art pass)
    const Part& part = plot.parts[s.part];
    for (const art::AttachRule& rule : art::ArtAttachRules()) {
        if (rule.attached != id) continue;
        const art::ModelEntry* entry = nullptr;
        auto adapter = art::ArtModelFor(rule.adapter, &entry);
        if (!adapter) continue;
        Plot::Footprint(part, fp);
        const int* m = Orientation(part.orient); // columns: the part's x, y, z in plot axes
        const Int3 front{ (int)lroundf(s.f.front.x), 0, (int)lroundf(s.f.front.z) };
        const Int3 sides[4] = { front, { -front.z, 0, front.x }, { front.z, 0, -front.x }, { -front.x, 0, -front.z } };
        bool drawn = false;
        for (const Int3& d : sides) {
            for (const auto& [c, shape] : fp) {
                const int q = plot.partAt({ c.x + d.x, c.y, c.z + d.z });
                if (q < 0 || q == s.part) continue;
                if (rule.host != Machines_PartArtId(plot.parts[q].type) || !PartArt(plot.parts[q], nullptr)) continue;
                // The joint in plot metres, moved onto the shared face and kept inside this cell's face.
                const Vector3 a = rule.anchor;
                Vector3 p = { s.floorPlot.x + m[0] * a.x + m[1] * a.y + m[2] * a.z,
                              s.floorPlot.y + m[3] * a.x + m[4] * a.y + m[5] * a.z,
                              s.floorPlot.z + m[6] * a.x + m[7] * a.y + m[8] * a.z };
                const Vector3 lo = { c.x * kCellSize, c.y * kCellSize, c.z * kCellSize };
                p.x = d.x ? (c.x + 0.5f + 0.5f * d.x) * kCellSize : std::clamp(p.x, lo.x, lo.x + kCellSize);
                p.z = d.z ? (c.z + 0.5f + 0.5f * d.z) * kCellSize : std::clamp(p.z, lo.z, lo.z + kCellSize);
                p.y = std::clamp(p.y, lo.y, lo.y + kCellSize);
                MachineSpot at = s;
                at.floorPlot = p;
                at.f.front = { (float)-d.x, 0.0f, (float)-d.z }; // out of the host
                const float yaw = atan2f(at.f.front.x, -at.f.front.z); // as a machine's model: see Machines_SubmitArt
                const Matrix local = MatrixMultiply(MatrixMultiply(entry->placement(), MatrixRotateY(yaw)), MatrixScale(1, 1, -1));
                ArtDraw_Submit(adapter, MatrixMultiply(local, SpotModel(body, plot, at, renderOrigin)));
                ++adaptersLastFrame;
                drawn = true;
                break;
            }
            if (drawn) break; // one adapter per rule: the sim takes air from one furnace face too
        }
    }
}

std::vector<Vector3> Machines_ForgeVoxels(const std::array<uint8_t, kForgeW * kForgeH>& h, Vector3 front, float top) {
    std::vector<Vector3> out;
    const Vector3 right = { -front.z, 0.0f, front.x }; // the viewer's right, looking at the front
    for (int y = 0; y < kForgeH; ++y)
        for (int x = 0; x < kForgeW; ++x) {
            const float a = (x - (kForgeW - 1) * 0.5f) * kForgeVoxelM, b = (y - (kForgeH - 1) * 0.5f) * kForgeVoxelM;
            for (int z = 0; z < h[y * kForgeW + x]; ++z)
                out.push_back({ right.x * a + front.x * b, top + (z + 0.5f) * kForgeVoxelM, right.z * a + front.z * b });
        }
    return out;
}
int Machines_VoxelsDrawn() { return voxelsLastFrame; }

// The middle of the top of cell (x, y)'s column, frame metres.
static Vector3 ForgeCellTop(const std::array<uint8_t, kForgeW * kForgeH>& h, Vector3 front, float top, int x, int y) {
    const Vector3 right = { -front.z, 0.0f, front.x };
    const float a = (x + 0.5f - kForgeW * 0.5f) * kForgeVoxelM, b = (y + 0.5f - kForgeH * 0.5f) * kForgeVoxelM;
    return { right.x * a + front.x * b, top + h[y * kForgeW + x] * kForgeVoxelM, right.z * a + front.z * b };
}

bool Machines_ForgeRayCell(const std::array<uint8_t, kForgeW * kForgeH>& h, Vector3 front, float top, Vector3 origin, Vector3 dir, int& x, int& y) {
    const Vector3 right = { -front.z, 0.0f, front.x };
    // Into grid metres: u along the columns, v along the rows, w up from the face.
    const float o[3] = { Vector3DotProduct(origin, right), Vector3DotProduct(origin, front), origin.y - top };
    const float d[3] = { Vector3DotProduct(dir, right), Vector3DotProduct(dir, front), dir.y };
    float best = 1e30f;
    for (int cy = 0; cy < kForgeH; ++cy)
        for (int cx = 0; cx < kForgeW; ++cx) {
            const float lo[3] = { (cx - kForgeW * 0.5f) * kForgeVoxelM, (cy - kForgeH * 0.5f) * kForgeVoxelM, 0.0f };
            const float hi[3] = { lo[0] + kForgeVoxelM, lo[1] + kForgeVoxelM, std::max(h[cy * kForgeW + cx] * kForgeVoxelM, 0.001f) };
            float t0 = 0.0f, t1 = best;
            for (int a = 0; a < 3 && t0 <= t1; ++a) { // slabs
                if (fabsf(d[a]) < 1e-8f) { if (o[a] < lo[a] || o[a] > hi[a]) t1 = -1.0f; continue; }
                float n = (lo[a] - o[a]) / d[a], f = (hi[a] - o[a]) / d[a];
                if (n > f) std::swap(n, f);
                t0 = std::max(t0, n); t1 = std::min(t1, f);
            }
            if (t0 <= t1 && t0 < best) { best = t0; x = cx; y = cy; }
        }
    return best < 1e30f;
}

std::vector<ForgeBar> Machines_ForgeMarks(const std::array<uint8_t, kForgeW * kForgeH>& h, const std::array<uint8_t, kForgeW * kForgeH>& target,
                                          int cx, int cy, Vector3 front, float top) {
    std::vector<ForgeBar> out;
    const Vector3 right = { -front.z, 0.0f, front.x };
    constexpr float v = kForgeVoxelM, thin = 0.005f; // GUESS: the bars' thickness
    // A bar centred (a, b) grid metres from the face's middle at height w, running along the columns or the rows.
    auto bar = [&](float a, float b, float w, bool alongColumns, bool cursor) {
        const Vector3 run = alongColumns ? right : front, cross = alongColumns ? front : right;
        out.push_back({ { right.x * a + front.x * b, top + w, right.z * a + front.z * b },
                        { fabsf(run.x) * v + fabsf(cross.x) * thin, thin, fabsf(run.z) * v + fabsf(cross.z) * thin }, cursor });
    };
    auto at = [](const std::array<uint8_t, kForgeW * kForgeH>& g, int x, int y) { return x < 0 || y < 0 || x >= kForgeW || y >= kForgeH ? 0 : (int)g[y * kForgeW + x]; };
    // The outline: every cell edge between shape and no shape (or two target heights), over the metal or the target,
    // whichever is higher, so it is never buried.
    auto edge = [&](int ax, int ay, int bx, int by, float a, float b, bool alongColumns) {
        const int p = at(target, ax, ay), q = at(target, bx, by);
        if (p != q) bar(a, b, std::max({ p, q, at(h, ax, ay), at(h, bx, by) }) * v + thin * 0.5f, alongColumns, false);
    };
    for (int y = 0; y <= kForgeH; ++y) for (int x = 0; x < kForgeW; ++x) edge(x, y - 1, x, y, (x + 0.5f - kForgeW * 0.5f) * v, (y - kForgeH * 0.5f) * v, true);
    for (int x = 0; x <= kForgeW; ++x) for (int y = 0; y < kForgeH; ++y) edge(x - 1, y, x, y, (x - kForgeW * 0.5f) * v, (y + 0.5f - kForgeH * 0.5f) * v, false);
    const float a = (cx + 0.5f - kForgeW * 0.5f) * v, b = (cy + 0.5f - kForgeH * 0.5f) * v;
    // The frame goes over every outline bar on its four sides: those stand at the higher of both cells' metal and target.
    int level = 0;
    for (const auto& [dx, dy] : { std::pair{ 0, 0 }, { -1, 0 }, { 1, 0 }, { 0, -1 }, { 0, 1 } }) level = std::max({ level, at(h, cx + dx, cy + dy), at(target, cx + dx, cy + dy) });
    const float w = level * v + thin * 1.5f;
    bar(a, b - v * 0.5f, w, true, true); bar(a, b + v * 0.5f, w, true, true);
    bar(a - v * 0.5f, b, w, false, true); bar(a + v * 0.5f, b, w, false, true);
    return out;
}

void Machines_SetForgeCursor(uint64_t body, uint32_t plot, int part, int cx, int cy, const std::array<uint8_t, kForgeW * kForgeH>& target) {
    forgeCursor = { true, body, plot, part, cx, cy, target };
}
void Machines_ClearForgeCursor() { forgeCursor.on = false; }
int Machines_ForgeMarksDrawn() { return marksLastFrame; }

Color Machines_ForgeTint(Color metal, int heat, bool& glows) {
    auto mix = [](Color a, Color b, float t) { return Color{ (unsigned char)(a.r + (b.r - a.r) * t), (unsigned char)(a.g + (b.g - a.g) * t), (unsigned char)(a.b + (b.b - a.b) * t), 255 }; };
    glows = heat >= kForgeWorkingHeat;
    if (!glows) return mix(metal, { 150, 20, 5, 255 }, 0.5f * std::max(heat, 0) / kForgeWorkingHeat); // GUESS: the dull red's share
    const float t = std::min(1.0f, (float)(heat - kForgeWorkingHeat) / (kForgeHeatFull - kForgeWorkingHeat));
    return mix(metal, Item_GlowOf("", 0.35f + 0.65f * t).color, 0.8f); // GUESS: orange at working heat, yellow-white at full
}
Color Machines_VoxelColourDrawn() { return voxelColourLastFrame; }

void Machines_ForgeStrike(Planetoid& body, const Plot& plot, int part, const std::array<uint8_t, kForgeW * kForgeH>& h, int x, int y) {
    MachineSpot s;
    if (x < 0 || y < 0 || x >= kForgeW || y >= kForgeH || part < 0 || part >= (int)plot.parts.size() || !SpotOf(plot, part, s)) return;
    forgeHit = { body.id, plot.id, part, x, y, GameClock() };
    const art::ModelEntry* entry = nullptr;
    const auto art = PartArt(plot.parts[part], &entry);
    const float top = art ? art->bounds.max.y * entry->scale + entry->offset.y : s.f.h; // as Machines_Draw3D
    const Vector3 cell = ForgeCellTop(h, s.f.front, top, x, y);
    ParticleBurst sparks; // GUESS: all of its numbers
    sparks.kind = ParticleKind::Spark; sparks.color = { 255, 190, 80, 255 };
    sparks.count = kForgeSparks; sparks.size = 0.02f; sparks.life = 0.45f; sparks.speed = 1.2f; sparks.spread = 0.85f;
    Particles_Emit(body, plot.toBody(Vector3Add(s.floorPlot, cell)), sparks);
    sparksEmitted += kForgeSparks;
}
int Machines_ForgeSparksEmitted() { return sparksEmitted; }
int Machines_ForgeHammersDrawn() { return hammersLastFrame; }

bool Machines_ForgeAim(const Plot& plot, int part, const std::array<uint8_t, kForgeW * kForgeH>& h, const DVec3& origin, Vector3 dir, int& x, int& y) {
    MachineSpot s;
    if (part < 0 || part >= (int)plot.parts.size() || !SpotOf(plot, part, s)) return false;
    const art::ModelEntry* entry = nullptr;
    const auto art = PartArt(plot.parts[part], &entry);
    const float top = art ? art->bounds.max.y * entry->scale + entry->offset.y : s.f.h; // as Machines_Draw3D
    return Machines_ForgeRayCell(h, s.f.front, top, Vector3Subtract(plot.toPlot(origin), s.floorPlot),
                                 { Vector3DotProduct(dir, plot.east), Vector3DotProduct(dir, plot.up), Vector3DotProduct(dir, plot.north) }, x, y);
}

static int workpiecesLastFrame = 0;
int Machines_WorkpiecesDrawn() { return workpiecesLastFrame; }

// (#2577) The piece on an anvil drawn by models.txt "workpiece:<shape>" (bloom, bar, head): on the anvil model's top
// face, along the anvil's front, its "metal" material tinted by the metal colour (as the pickaxe head). The code bar
// (DrawWorkpiece) draws a shape with no model.
static void SubmitWorkpiece(const Planetoid& body, const Plot& plot, const MachineSpot& s, const art::ArtModel& anvil,
                            const art::ModelEntry& anvilEntry, const DVec3& renderOrigin) {
    Factory::ForgeHeights grid;
    if (Factory::ForgeGrid(body.id, plot.id, s.part, grid)) return; // (#5123) a session: Machines_Draw3D draws its voxels
    Color c;
    const char* shape = WorkpieceLook(Factory::Workpiece(body.id, plot.id, s.part), &c);
    if (!shape) return;
    const art::ModelEntry* entry = nullptr;
    auto piece = art::ArtModelFor(std::string("workpiece:") + shape, &entry);
    if (!piece) return;
    MachineSpot at = s;
    at.floorPlot.y += anvil.bounds.max.y * anvilEntry.scale + anvilEntry.offset.y; // the anvil model's face
    const float yaw = atan2f(s.f.front.x, -s.f.front.z); // as Machines_SubmitArt's machines
    const Matrix local = MatrixMultiply(MatrixMultiply(entry->placement(), MatrixRotateY(yaw)), MatrixScale(1, 1, -1));
    auto lin = [](unsigned char v) { return powf(v / 255.0f, 2.2f); }; // sRGB byte -> the linear factor ArtTint multiplies
    ArtTint tint;
    tint.add(piece->materialIndex("metal"), lin(c.r), lin(c.g), lin(c.b));
    ArtDraw_Submit(piece, MatrixMultiply(local, SpotModel(body, plot, at, renderOrigin)), tint);
    ++workpiecesLastFrame;
}

static int portsLastFrame = 0;
int Machines_PortsDrawn() { return portsLastFrame; }

// (#2559) Conduit mini-ports (models.txt "port:belt"): where a belt run ends at a machine's side port (the sim's rule,
// Conduit_BeltEndAtPort), a chute on the machine face, centred on the belt's centreline and sitting on the cell floor,
// its +z out of the face. Drawn on code-model machines too: it marks the join either way.
bool RunEndGetsChute(const ConduitRun& run, CInt3 end, CInt3 next, const ConduitPortAt& port) {
    return port.face >= 0 && port.face <= 3 && Conduit_BeltEndAtPort(end, next, port, run.kind);
}

static void SubmitBeltPorts(const Planetoid& body, const Plot& plot, const DVec3& renderOrigin) {
    if (plot.belts.empty()) return;
    const art::ModelEntry* entry = nullptr;
    auto chute = art::ArtModelFor("port:belt", &entry);
    if (!chute) return;
    const std::vector<ConduitPortAt> ports = BeltTool_Ports(plot);
    const Int3 out[4] = { { 0, 0, -1 }, { 1, 0, 0 }, { 0, 0, 1 }, { -1, 0, 0 } }; // faces N E S W (conduit.h)
    constexpr float kSlotM = kCellSize / 8.0f, kSillY = 0.15f; // m: a slot; the model's origin over its sill
    for (const ConduitRun& r : plot.belts) {
        if (r.points.size() < 2) continue;
        const std::pair<CInt3, CInt3> ends[2] = { { r.points.front(), r.points[1] }, { r.points.back(), r.points[r.points.size() - 2] } };
        for (const auto& [end, next] : ends)
            for (const ConduitPortAt& p : ports) {
                if (!RunEndGetsChute(r, end, next, p)) continue;
                const CInt3 cell = Conduit_CellOf(p.slot);
                const Int3 n = out[p.face];
                MachineSpot at{};
                at.floorPlot = { n.x ? (cell.x + 0.5f + 0.5f * n.x) * kCellSize : (end.x + 0.5f) * kSlotM,
                                 cell.y * kCellSize + kSillY,
                                 n.z ? (cell.z + 0.5f + 0.5f * n.z) * kCellSize : (end.z + 0.5f) * kSlotM };
                const float yaw = atan2f((float)n.x, (float)n.z); // as Machines_SubmitArt's, front = n
                const Matrix local = MatrixMultiply(MatrixMultiply(entry->placement(), MatrixRotateY(yaw)), MatrixScale(1, 1, -1));
                ArtDraw_Submit(chute, MatrixMultiply(local, SpotModel(body, plot, at, renderOrigin)));
                ++portsLastFrame;
                break;
            }
    }
}

// (#2749) Shaft bearings (models.txt "port:shaft"): where a rotation part's shaft port meets a rotation machine's port face
// (both ports present, so the solver joins them: rotationparts.h), a flange and bearing collar on the machine's face round
// the shaft. The model is symmetric through the face, so only the axis matters. Drawn on code-model machines too.
struct ShaftJoin { Vector3 at; int axis; }; // plot metres: the face centre of the machine's port cell; plot axis 0 x, 1 y, 2 z
struct ShaftJoins { uint32_t version = 0xFFFFFFFFu; std::vector<ShaftJoin> joins; };
static std::unordered_map<uint64_t, ShaftJoins> shaftJoinCache; // by body id ^ plot id
static int shaftPortsLastFrame = 0;
int Machines_ShaftPortsDrawn() { return shaftPortsLastFrame; }

static const std::vector<ShaftJoin>& ShaftJoinsOf(const Planetoid& body, const Plot& plot) {
    ShaftJoins& sj = shaftJoinCache[(body.id * 1315423911ull) ^ plot.id];
    if (sj.version == plot.version) return sj.joins;
    sj.version = plot.version;
    sj.joins.clear();
    for (size_t i = 0; i < plot.parts.size(); ++i) {
        const Part& m = plot.parts[i];
        if (!IsRotationPart(m.type) || !IsMachine(m.type)) continue;
        RotationPartMsg rm;
        if (!RotationPlot_Describe(m, (int)i, rm)) continue;
        for (const Rotation::Port& p : rm.geom.ports) {
            const Rotation::Cell n = Rotation::Neighbour(p.cell, p.face);
            const int j = plot.partAt({ n.x, n.y, n.z });
            if (j < 0 || j == (int)i || !IsRotationPart(plot.parts[j].type)) continue;
            RotationPartMsg other;
            if (!RotationPlot_Describe(plot.parts[j], j, other)) continue;
            bool joins = false;
            for (const Rotation::Port& q : other.geom.ports)
                if (q.cell == n && q.face == Rotation::Opposite(p.face)) { joins = true; break; }
            if (!joins) continue;
            const int ax = Rotation::FaceAxis(p.face), sg = Rotation::FaceSign(p.face);
            Vector3 at = { (p.cell.x + 0.5f) * kCellSize, (p.cell.y + 0.5f) * kCellSize, (p.cell.z + 0.5f) * kCellSize };
            (ax == 0 ? at.x : ax == 1 ? at.y : at.z) += 0.5f * kCellSize * sg;
            sj.joins.push_back({ at, ax });
        }
    }
    return sj.joins;
}

static void SubmitShaftPorts(const Planetoid& body, const Plot& plot, const DVec3& renderOrigin) {
    const art::ModelEntry* entry = nullptr;
    auto bearing = art::ArtModelFor("port:shaft", &entry);
    if (!bearing) return;
    for (const ShaftJoin& j : ShaftJoinsOf(body, plot)) {
        MachineSpot at{};
        at.floorPlot = j.at;
        const Matrix turn = j.axis == 0 ? MatrixRotateY(PI / 2) : j.axis == 1 ? MatrixRotateX(PI / 2) : MatrixIdentity(); // its shaft (model z) onto the axis
        const Matrix local = MatrixMultiply(MatrixMultiply(entry->placement(), turn), MatrixScale(1, 1, -1));
        ArtDraw_Submit(bearing, MatrixMultiply(local, SpotModel(body, plot, at, renderOrigin)));
        ++shaftPortsLastFrame;
    }
}

// ---- (#2773) Machine looks: the factory's status on a machine's .glb (the contract on #2773) ----

const char* MachineLook_Name(MachineLook l) {
    switch (l) {
    case MachineLook::Working: return "working";
    case MachineLook::Blocked: return "blocked";
    case MachineLook::Unpowered: return "unpowered";
    default: return "idle";
    }
}
MachineLook MachineLook_Of(bool working, bool stalled, bool unpowered) {
    return working ? MachineLook::Working : unpowered ? MachineLook::Unpowered : stalled ? MachineLook::Blocked : MachineLook::Idle;
}
float MachineLook_Emissive(MachineLook l, double t) { // GUESS values (#2479)
    switch (l) {
    case MachineLook::Working: return 1.0f;
    case MachineLook::Blocked: return 0.65f + 0.35f * sinf((float)fmod(t * 1.5, 1.0) * 2.0f * PI); // 0.3..1 at 1.5 Hz
    case MachineLook::Unpowered: return 0.0f;
    default: return 0.3f;
    }
}

static int testLook = -1;
void Machines_TestLook(int look) { testLook = look >= 0 && look <= (int)MachineLook::Unpowered ? look : -1; }
static int looksLastFrame[4] = {}, posedLastFrame = 0;
int Machines_LookCount(MachineLook l) { return looksLastFrame[(int)l]; }
int Machines_PosedCount() { return posedLastFrame; }

namespace {
// Per machine drawn by a .glb: its look, the one before it, when it changed (the crossfade), its mana glow (cached).
struct LookState { MachineLook look = MachineLook::Idle, prev = MachineLook::Idle; double since = -1e9; uint32_t seen = 0; int glowKind = -2; };
std::unordered_map<uint64_t, LookState> lookStates;
uint32_t lookFrame = 0;
uint64_t LookKey(uint64_t body, uint32_t plot, int part) { return (body * 0x9E3779B97F4A7C15ull) ^ ((uint64_t)plot << 20) ^ (uint64_t)(uint32_t)part; }

// The mana kind a siphon's glow shows: its jar's (the node it draws from); -1 none. Other machines: none for now.
int GlowKind(Scene& world, const Planetoid& body, const Plot& plot, const MachineSpot& s) {
    if (s.type != PartType::ManaSiphon) return -1;
    const ManaField* f = Magic_Field(world);
    if (!f || world.objects.empty() || world.objects[0].get() != &body) return -1; // (the field is the start planet's)
    const std::string jar = MagicMachines_SiphonJar(*f, plot.toBody(s.floorPlot));
    return jar.size() > 4 ? Mana_Find(jar.substr(4)) : -1;
}

// The pose of a machine's model in look `ls` at time t; false: the rest pose (no clip for its looks).
bool LookPose(const art::ArtModel& m, const art::ModelEntry* entry, const LookState& ls, double t, float phase, art::Pose& out) {
    static art::Pose a, b;
    auto sample = [&](MachineLook l, art::Pose& p) {
        const int c = art::ClipFor(m, entry, MachineLook_Name(l));
        art::RestPose(m, p);
        if (c >= 0 && m.clips[c].duration > 0.0f) art::SampleClip(m, c, (float)fmod(t + phase, (double)m.clips[c].duration), true, p);
        return c >= 0;
    };
    const bool now = sample(ls.look, a);
    const float w = std::clamp((float)((t - ls.since) / kMachineLookBlendS), 0.0f, 1.0f);
    if (w >= 1.0f) { if (!now) return false; out.local.swap(a.local); return true; }
    const bool before = sample(ls.prev, b);
    if (!now && !before) return false;
    art::BlendPoses(b, a, w, out);
    return true;
}
} // namespace

void Machines_SubmitArt(Scene& world) {
    adaptersLastFrame = 0;
    workpiecesLastFrame = 0;
    portsLastFrame = 0;
    shaftPortsLastFrame = 0;
    for (int& n : looksLastFrame) n = 0;
    posedLastFrame = 0;
    ++lookFrame;
    const double now = GameClock();
    for (const auto& obj : world.objects) {
        Planetoid* body = dynamic_cast<Planetoid*>(obj.get());
        if (!body || !body->isActive || !body->plots) continue;
        const Vector3 camBody = body->toLocal(world.camera.position);
        for (auto& plot : body->plots->plots) {
            if (Vector3Distance(plot->toBody({ 0, 0, 0 }), camBody) > 500.0f) continue;
            const PlotCache& pc = SpotsOf(*body, *plot);
            const Vector3 camPlot = plot->toPlot(camBody);
            SubmitBeltPorts(*body, *plot, world.renderOrigin);
            SubmitShaftPorts(*body, *plot, world.renderOrigin);
            bool stallsRead = false; // (#2773) the plot's stalled machines, read once when a machine model needs them
            std::vector<int> stalled, unpowered;
            for (const MachineSpot& s : pc.spots) {
                const art::ModelEntry* entry = nullptr;
                auto model = PartArt(plot->parts[s.part], &entry);
                if (!model || Vector3DistanceSqr(s.floorPlot, camPlot) > 96.0f * 96.0f) continue; // ArtDraw culls the frustum
                if (HatchOpen(plot->parts[s.part])) continue; // (#1275) a swung-open hatch or airlock door leaves its doorway empty (the plot mesh skips it too)
                ArtTint tint;
                art::Pose pose;
                bool posed = false;
                if (IsMachine(s.type)) { // (#2773) its look: clip, emissive, mana glow
                    MachineLook look;
                    if (testLook >= 0) look = (MachineLook)testLook;
                    else {
                        if (!stallsRead) { stalled = Factory::StalledParts(body->id, plot->id); unpowered = Factory::UnpoweredParts(body->id, plot->id); stallsRead = true; }
                        const bool working = Factory::Working(body->id, plot->id, s.part);
                        auto has = [&](const std::vector<int>& v) { return std::find(v.begin(), v.end(), s.part) != v.end(); };
                        look = MachineLook_Of(working, has(stalled), has(unpowered));
                    }
                    LookState& ls = lookStates[LookKey(body->id, plot->id, s.part)];
                    if (ls.seen == 0) { ls.look = ls.prev = look; ls.since = -1e9; } // (first seen: no fade in)
                    else if (look != ls.look) { ls.prev = ls.look; ls.look = look; ls.since = now; }
                    ls.seen = lookFrame;
                    ++looksLastFrame[(int)look];
                    tint.emissive = MachineLook_Emissive(look, now);
                    const int glowMat = model->materialIndex("mana_glow");
                    if (glowMat >= 0) {
                        if (ls.glowKind == -2) ls.glowKind = GlowKind(world, *body, *plot, s);
                        if (ls.glowKind >= 0) {
                            const uint32_t c = Mana_Kind(ls.glowKind).colour;
                            tint.glowMaterial = glowMat;
                            tint.glowRgb[0] = (float)((c >> 16) & 255) / 255.0f; tint.glowRgb[1] = (float)((c >> 8) & 255) / 255.0f; tint.glowRgb[2] = (float)(c & 255) / 255.0f;
                        }
                    }
                    posed = LookPose(*model, entry, ls, now, (float)(s.part % 17) * 0.53f, pose); // (machines side by side out of step)
                    if (posed) ++posedLastFrame;
                }
                Matrix local;
                if (IsMachine(s.type)) {
                    // The plot frame (east, up, north) is left-handed: a z mirror makes it right-handed for the .glb (its
                    // winding and handedness), and the yaw is taken in the mirrored frame so the model's +z still meets the
                    // part's front. Machines stand upright: their facing is a yaw.
                    const float yaw = atan2f(s.f.front.x, -s.f.front.z);
                    local = MatrixMultiply(MatrixMultiply(entry->placement(), MatrixRotateY(yaw)), MatrixScale(1, 1, -1));
                } else {
                    // (#2465) Other parts turn every way (a gearbox on an upright shaft): the part's whole orientation, about
                    // its footprint's centre (cubic footprints: one cell or 2x2x2). An x mirror keeps the model's +z on the
                    // part's +z, which the orientation then carries to the plot.
                    const int* o = Orientation(plot->parts[s.part].orient);
                    Matrix r = MatrixIdentity();
                    r.m0 = (float)o[0]; r.m4 = (float)o[1]; r.m8 = (float)o[2];
                    r.m1 = (float)o[3]; r.m5 = (float)o[4]; r.m9 = (float)o[5];
                    r.m2 = (float)o[6]; r.m6 = (float)o[7]; r.m10 = (float)o[8];
                    const float half = 0.5f * s.f.h;
                    local = MatrixMultiply(MatrixMultiply(MatrixMultiply(MatrixMultiply(entry->placement(), MatrixTranslate(0, -half, 0)), MatrixScale(-1, 1, 1)), r), MatrixTranslate(0, half, 0));
                }
                ArtDraw_Submit(model, MatrixMultiply(local, SpotModel(*body, *plot, s, world.renderOrigin)), tint, posed ? &pose : nullptr);
                SubmitAdapters(*body, *plot, s, world.renderOrigin);
                if (s.type == PartType::Anvil) SubmitWorkpiece(*body, *plot, s, *model, *entry, world.renderOrigin);
            }
        }
    }
}

static int drawnLastFrame = 0;
int Machines_DrawnCount() { return drawnLastFrame; }

void Machines_Draw3D(Scene& world) {
    rlDrawRenderBatchActive();
    rlDisableBackfaceCulling(); // the plot frame (east, up, north) is left-handed: mirrored winding
    drawnLastFrame = 0;
    voxelsLastFrame = 0;
    marksLastFrame = 0;
    hammersLastFrame = 0;
    voxelColourLastFrame = BLANK;
    const Vector3 sun = Vector3Normalize(world.sunDirection);
    std::vector<std::pair<Int3, CellShape>> fp;
    struct Pending { float d2; Planetoid* body; Plot* plot; const MachineSpot* spot; Vector3 e, u, n; float light; };
    static std::vector<Pending> pending;
    pending.clear();
    for (const auto& obj : world.objects) {
        Planetoid* body = dynamic_cast<Planetoid*>(obj.get());
        if (!body || !body->isActive || !body->plots) continue;
        const Vector3 camPlotBody = body->toLocal(world.camera.position);
        for (auto& plot : body->plots->plots) {
            if (Vector3Distance(plot->toBody({ 0, 0, 0 }), camPlotBody) > 500.0f) continue;
            if (!gOcclusionSkipPlots.empty() && gOcclusionSkipPlots.count(plot->id)) continue; // #134 experiment
            const PlotCache& pc = SpotsOf(*body, *plot);
            if (pc.spots.empty()) continue;
            const Vector3 camPlot = plot->toPlot(camPlotBody);                     // camera in plot metres: cheap culling
            const Vector3 e = body->dirToWorld(plot->east), u = body->dirToWorld(plot->up), n = body->dirToWorld(plot->north);
            Painter p;
            p.light = 0.45f + 0.55f * std::clamp(Vector3DotProduct(sun, u) * 2.0f + 0.5f, 0.0f, 1.0f);
            for (const MachineSpot& s : pc.spots) {
                if (s.artOnly) continue; // (#2465) nothing to detail: Machines_SubmitArt draws it, out of the detail budget
                const float d2 = Vector3DistanceSqr(s.floorPlot, camPlot);
                if (d2 > 32.0f * 32.0f) continue; // the casings read on their own beyond this
                {   // (#2140) Out of view (before the nearest-kMaxDetailed cut, so the budget goes to machines in view): the details
                    // stand on the machine's floor cell within a few metres of it (the largest machines are 3 x 3 cells).
                    const Matrix at = body->localModel(DVec3(plot->toBody({ s.floorPlot.x, s.floorPlot.y + 1.0f, s.floorPlot.z })), world.renderOrigin);
                    if (!world.inView({ at.m12, at.m13, at.m14 }, 4.0f)) continue;
                }
                Pending q; q.d2 = d2; q.body = body; q.plot = plot.get(); q.spot = &s; q.e = e; q.u = u; q.n = n; q.light = p.light;
                pending.push_back(q);
            }
        }
    }
    // The nearest kMaxDetailed only: a huge factory in view costs a bounded amount.
    constexpr size_t kMaxDetailed = 120;
    if (pending.size() > kMaxDetailed) {
        std::nth_element(pending.begin(), pending.begin() + kMaxDetailed, pending.end(), [](const Pending& a, const Pending& b) { return a.d2 < b.d2; });
        pending.resize(kMaxDetailed);
    }
    for (const Pending& q : pending) {
        const MachineSpot& s = *q.spot;
        const bool working = s.type == PartType::Snare ? Trapping_HasCatch(q.body->id, q.plot->id, s.part) : Factory::Working(q.body->id, q.plot->id, s.part); // a snare: "working" = holding a catch (#176)
        // The plot's own model, its translation in double (#284): placed through the float toWorld ~60 km from the
        // planet's centre (~4 mm steps, float trig every frame) the details shook against the casing, which is drawn
        // with the double localModel. Plot axes in body space, then the body's rotation and the anchor's offset.
        const Matrix mm = SpotModel(*q.body, *q.plot, s, world.renderOrigin);
        Painter pp; pp.light = q.light;
        rlPushMatrix();
        rlMultMatrixf(MatrixToFloat(mm));
        IB_SetBuried(s.buried);
        const art::ModelEntry* entry = nullptr;
        const auto art = PartArt(q.plot->parts[s.part], &entry); // (#2452) its .glb draws the casing (Machines_SubmitArt)
        if (!art) DrawMachine(s.type, s.f, pp, working);
        else DrawLive(s.type, s.f, pp, working); // (#2465, #2672) the .glb draws the part; its live state still draws here
        if (s.type == PartType::Anvil) { // (#1613) the piece on the face: the model's top when a .glb draws the anvil
            Frame f = s.f;
            if (art) f.h = art->bounds.max.y * entry->scale + entry->offset.y;
            const std::string item = Factory::Workpiece(q.body->id, q.plot->id, s.part);
            const char* shape = WorkpieceLook(item, nullptr);
            Factory::ForgeHeights grid;
            int heat = 0;
            if (Factory::ForgeGrid(q.body->id, q.plot->id, s.part, grid, &heat)) { // (#5123) being forged
                DrawForgeVoxels(grid, item, heat, f, pp);
                const double age = GameClock() - forgeHit.at;
                if (age >= 0.0 && age < kForgeHitS && forgeHit.body == q.body->id && forgeHit.plot == q.plot->id && forgeHit.part == s.part) { // the hammer rebounds off the struck column
                    Vector3 at = ForgeCellTop(grid, f.front, f.h, forgeHit.cx, forgeHit.cy);
                    at.y += 0.04f + 0.08f * (float)(age / kForgeHitS); // GUESS: the hammer's size and rise
                    pp.cube(at, { 0.05f, 0.05f, 0.05f }, kDarkSteel, 1.3f);
                    pp.cube(Vector3Add(at, Vector3Scale(f.front, 0.09f)), { 0.016f + 0.11f * fabsf(f.front.x), 0.016f, 0.016f + 0.11f * fabsf(f.front.z) }, { 130, 90, 50, 255 }, 1.3f);
                    ++hammersLastFrame;
                }
                if (forgeCursor.on && forgeCursor.body == q.body->id && forgeCursor.plot == q.plot->id && forgeCursor.part == s.part)
                    for (const ForgeBar& b : Machines_ForgeMarks(grid, forgeCursor.target, forgeCursor.cx, forgeCursor.cy, f.front, f.h)) {
                        if (b.cursor) pp.glow(b.at, b.size, YELLOW); else pp.cube(b.at, b.size, SKYBLUE, 1.3f);
                        ++marksLastFrame;
                    }
            }
            else if (!(art && shape && art::ArtModelFor(std::string("workpiece:") + shape))) DrawWorkpiece(item, f, pp); // (#2577) else its .glb
        }
        IB_SetBuried(0.0f);
        ++drawnLastFrame;
        rlPopMatrix();
    }
    rlDrawRenderBatchActive();
    rlEnableBackfaceCulling();
    RotationModels_Draw3D(world); // (#1269) shafts, cogs, cranks and the rotation machines' turning parts
    MultiblockModels_Draw3D(world); // (#1429 PR 6) multiblock status lamps and seams
}

// Chimneys stand out of the casing's cells (#285): a box round each, in plot metres (slab test).
namespace {
    struct ChimneyBox { int part; Vector3 lo, hi; };
    // (#4863) Every machine's chimney boxes, in part order. Cached per plot (see ChimneyBoxesOf): the footprint work runs only when the plot changed.
    void BuildChimneyBoxes(const Plot& plot, std::vector<ChimneyBox>& out) {
        out.clear();
        for (size_t i = 0; i < plot.parts.size(); ++i) {
            if (plot.parts[i].type == PartType::Count || (!IsMachine(plot.parts[i].type) && plot.parts[i].type != PartType::HandPump)) continue;
            MachineSpot s;
            Stack st[4];
            if (!SpotOf(plot, i, s)) continue;
            const int n = Stacks(s.type, s.f, st);
            for (int k = 0; k < n; ++k) {
                const float r = st[k].r * 1.25f;
                out.push_back({ (int)i,
                    { s.floorPlot.x + st[k].x - r, s.floorPlot.y + s.f.h, s.floorPlot.z + st[k].z - r },
                    { s.floorPlot.x + st[k].x + r, s.floorPlot.y + s.f.h + st[k].h + 0.06f, s.floorPlot.z + st[k].z + r } });
            }
        }
    }
    bool RaycastChimneyBoxes(const std::vector<ChimneyBox>& boxes, Vector3 o, Vector3 d, float maxDist, int& part, float& dist) {
        bool hit = false;
        for (const ChimneyBox& b : boxes) {
            float t0 = 0.0f, t1 = maxDist;
            const float oa[3] = { o.x, o.y, o.z }, da[3] = { d.x, d.y, d.z }, la[3] = { b.lo.x, b.lo.y, b.lo.z }, ha[3] = { b.hi.x, b.hi.y, b.hi.z };
            bool miss = false;
            for (int a = 0; a < 3 && !miss; ++a) {
                if (fabsf(da[a]) < 1e-8f) { miss = oa[a] < la[a] || oa[a] > ha[a]; continue; }
                float ta = (la[a] - oa[a]) / da[a], tb = (ha[a] - oa[a]) / da[a];
                if (ta > tb) std::swap(ta, tb);
                t0 = std::max(t0, ta); t1 = std::min(t1, tb);
                miss = t0 > t1;
            }
            if (!miss && t0 < maxDist) { maxDist = t0; part = b.part; dist = t0; hit = true; }
        }
        return hit;
    }
    // Keyed by the plot's instance serial (never reused, unlike an address a replaced plot can take over); an entry is reused only
    // while the plot's id, version and part count match (place / remove bump the version). The map is cleared when it outgrows
    // the plots a session holds, so plots that are gone do not pile up.
    struct ChimneyCache { uint32_t id = 0, version = 0; size_t parts = 0; bool valid = false; std::vector<ChimneyBox> boxes; };
    std::unordered_map<uint64_t, ChimneyCache> chimneyCache;
    uint64_t chimneyBuilds = 0;
    constexpr size_t kChimneyCacheMax = 256;
    const std::vector<ChimneyBox>& ChimneyBoxesOf(const Plot& plot) {
        if (chimneyCache.size() >= kChimneyCacheMax && !chimneyCache.count(plot.serial.v)) chimneyCache.clear();
        ChimneyCache& c = chimneyCache[plot.serial.v];
        if (!c.valid || c.id != plot.id || c.version != plot.version || c.parts != plot.parts.size()) {
            BuildChimneyBoxes(plot, c.boxes);
            c.id = plot.id; c.version = plot.version; c.parts = plot.parts.size(); c.valid = true;
            ++chimneyBuilds;
        }
        return c.boxes;
    }
}

bool Machine_RaycastDetails(const Plot& plot, Vector3 o, Vector3 d, float maxDist, int& part, float& dist) {
    return RaycastChimneyBoxes(ChimneyBoxesOf(plot), o, d, maxDist, part, dist);
}

bool Machines_TestStack() {
    // --test-machine-stack (#221): a block over a kiln caps its chimney (no model, smoke or hit box), freed again on removal;
    // a pump on a block keeps its pipe out of it.
    Plot plot;
    plot.east = { 1, 0, 0 }; plot.up = { 0, 1, 0 }; plot.north = { 0, 0, 1 };
    const int kiln = plot.place({ PartType::Kiln, { 0, 0, 0 }, 0 });
    Vector3 pts[4];
    int part = -1; float dist = 0.0f;
    auto chimneyHit = [&] { MachineSpot s; Stack st[4]; SpotOf(plot, (size_t)kiln, s); StacksAll(s.type, s.f, st);
        const Vector3 o = { s.floorPlot.x + st[0].x, s.floorPlot.y + s.f.h + 0.3f, s.floorPlot.z + st[0].z - 2.0f };
        return Machine_RaycastDetails(plot, o, { 0, 0, 1 }, 4.0f, part, dist); };
    const int free0 = Machine_SmokePoints(plot, (size_t)kiln, pts, 4);
    const bool hit0 = chimneyHit();
    const int cap = plot.place({ PartType::Battery, { 0, 3, 0 }, 0 }); // one free layer, then a block: 0.5 m < the 0.66 m chimney
    const int capped = Machine_SmokePoints(plot, (size_t)kiln, pts, 4);
    const bool hit1 = chimneyHit();
    plot.remove(cap);
    const int freed = Machine_SmokePoints(plot, (size_t)kiln, pts, 4);
    MachineSpot pump;
    const int pumpIdx = plot.place({ PartType::WaterPump, { 0, 2, 0 }, 0 });
    SpotOf(plot, (size_t)pumpIdx, pump);
    MachineSpot k2; SpotOf(plot, (size_t)kiln, k2);
    Stack kst[4];
    const bool ok = kiln >= 0 && cap >= 0 && pumpIdx >= 0 && free0 == 1 && hit0 && capped == 0 && !hit1 && freed == 1
        && pump.f.roomBelow == 0.0f && k2.f.roomAbove == 0.0f && Stacks(k2.type, k2.f, kst) == 0;
    printf("bench: machine-stack: smoke free %d capped %d freed %d, chimney hit %d/%d, pump roomBelow %.2f, kiln roomAbove %.2f: %s\n",
        free0, capped, freed, (int)hit0, (int)hit1, pump.f.roomBelow, k2.f.roomAbove, ok ? "PASS" : "FAIL");
    return ok;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
TEST(ForgeVoxels, CountAndShapeFollowTheGrid) { // (#5123)
    ForgeState s = Forge_Start(1, kForgeHeatFull);
    const Vector3 south = { 0, 0, -1 };
    auto at = [](const std::vector<Vector3>& v, float x, float y, float z) {
        return std::any_of(v.begin(), v.end(), [&](const Vector3& p) { return fabsf(p.x - x) < 1e-4f && fabsf(p.y - y) < 1e-4f && fabsf(p.z - z) < 1e-4f; });
    };
    auto cell = [](int x, int y, int z) { return Vector3{ (x - 5.5f) * kForgeVoxelM, 0.5f + (z + 0.5f) * kForgeVoxelM, (3.5f - y) * kForgeVoxelM }; }; // seen facing north
    auto matches = [&](const std::vector<Vector3>& v) {
        size_t units = 0;
        for (int y = 0; y < kForgeH; ++y) for (int x = 0; x < kForgeW; ++x)
            for (int z = 0; z < s.h[y * kForgeW + x]; ++z, ++units) { const Vector3 p = cell(x, y, z); if (!at(v, p.x, p.y, p.z)) return false; }
        return units == v.size();
    };
    std::vector<Vector3> v = Machines_ForgeVoxels(s.h, south, 0.5f);
    EXPECT_EQ(v.size(), 36u) << "a 4 x 3 block, 3 high";
    EXPECT_TRUE(matches(v));
    ASSERT_TRUE(Forge_Apply(s, ForgeMove{ ForgeStroke::Punch, 4, 2, 0, 0, 0 }, 0, 1, 1));
    v = Machines_ForgeVoxels(s.h, south, 0.5f);
    EXPECT_EQ(v.size(), 35u) << "a punch takes one unit out";
    EXPECT_TRUE(matches(v));
    ForgeState one{};
    one.h[0] = 1; // the north-west cell, on an anvil facing east
    const std::vector<Vector3> e = Machines_ForgeVoxels(one.h, { 1, 0, 0 }, 0.0f);
    ASSERT_EQ(e.size(), 1u);
    EXPECT_NEAR(e[0].x, -3.5f * kForgeVoxelM, 1e-4f) << "row 0 is away from the front";
    EXPECT_NEAR(e[0].z, -5.5f * kForgeVoxelM, 1e-4f) << "column 0 is the viewer's left";
}
TEST(ForgeAim, ARayPicksTheColumnItHitsFirst) { // (#5123)
    const ForgeState s = Forge_Start(1, kForgeHeatFull);
    constexpr float v = kForgeVoxelM, top = 0.5f;
    for (const Vector3 front : { Vector3{ 0, 0, -1 }, Vector3{ 1, 0, 0 }, Vector3{ 0, 0, 1 }, Vector3{ -1, 0, 0 } }) { // the four turns
        const Vector3 right = { -front.z, 0.0f, front.x };
        auto point = [&](float a, float b, float up) { return Vector3{ right.x * a + front.x * b, top + up, right.z * a + front.z * b }; };
        for (int cy = 0; cy < kForgeH; ++cy) for (int cx = 0; cx < kForgeW; ++cx) { // straight down on every cell, empty or not
            int x = -1, y = -1;
            const Vector3 o = point((cx + 0.5f - kForgeW * 0.5f) * v, (cy + 0.5f - kForgeH * 0.5f) * v, 1.0f);
            ASSERT_TRUE(Machines_ForgeRayCell(s.h, front, top, o, { 0, -1, 0 }, x, y));
            EXPECT_EQ(x, cx);
            EXPECT_EQ(y, cy);
        }
    }
    const Vector3 south = { 0, 0, -1 }; // columns go east, rows south
    int x = -1, y = -1;
    // Level with the block's middle, from the west: the block's side (its first column, 4), not the face behind it.
    ASSERT_TRUE(Machines_ForgeRayCell(s.h, south, top, { -1.0f, top + 1.5f * v, 1.5f * v }, { 1, 0, 0 }, x, y));
    EXPECT_EQ(x, 4);
    EXPECT_EQ(y, 2);
    // Slanting down into that side: the tall column, though the ray would reach the face further on.
    const Vector3 from = { -8.0f * v, top + 6.0f * v, 1.5f * v }, to = { -2.0f * v, top + 1.0f * v, 1.5f * v };
    ASSERT_TRUE(Machines_ForgeRayCell(s.h, south, top, from, Vector3Normalize(Vector3Subtract(to, from)), x, y));
    EXPECT_EQ(x, 4);
    x = y = -1;
    EXPECT_FALSE(Machines_ForgeRayCell(s.h, south, top, { 0, 1.5f, 0 }, { 0, 1, 0 }, x, y)) << "looking away";
    EXPECT_FALSE(Machines_ForgeRayCell(s.h, south, top, { 7.0f * v, 1.5f, 0 }, { 0, -1, 0 }, x, y)) << "past the grid's side";
    EXPECT_FALSE(Machines_ForgeRayCell(s.h, south, top, { -1.0f, top + 4.0f * v, 0 }, { 1, 0, 0 }, x, y)) << "over the metal";
    EXPECT_EQ(x, -1);
    EXPECT_EQ(y, -1);
}
TEST(ForgeAim, MarksOutlineTheTargetAndFrameTheCursor) { // (#5123)
    std::array<uint8_t, kForgeW * kForgeH> h{}, target{};
    target[2 * kForgeW + 3] = 2; // one cell
    h[2 * kForgeW + 3] = 3;      // more metal than it asks: the outline stays on top of it
    for (const Vector3 front : { Vector3{ 0, 0, -1 }, Vector3{ 1, 0, 0 } }) {
        const std::vector<ForgeBar> bars = Machines_ForgeMarks(h, target, 3, 2, front, 0.0f);
        ASSERT_EQ(bars.size(), 8u) << "4 outline edges, 4 round the cursor";
        for (const ForgeBar& b : bars) {
            EXPECT_GT(b.at.y, 3 * kForgeVoxelM);
            int x = -1, y = -1; // each bar lies on the cell's border: a point just inside it picks the cell
            std::array<uint8_t, kForgeW * kForgeH> flat{};
            const Vector3 right = { -front.z, 0.0f, front.x };
            const Vector3 mid = { right.x * -2.5f * kForgeVoxelM + front.x * -1.5f * kForgeVoxelM, 0.0f, right.z * -2.5f * kForgeVoxelM + front.z * -1.5f * kForgeVoxelM };
            const Vector3 p = Vector3Lerp({ b.at.x, 1.0f, b.at.z }, { mid.x, 1.0f, mid.z }, 0.1f);
            ASSERT_TRUE(Machines_ForgeRayCell(flat, front, 0.0f, p, { 0, -1, 0 }, x, y));
            EXPECT_EQ(x, 3);
            EXPECT_EQ(y, 2);
        }
    }
}
TEST(ForgeAim, TheCursorFrameIsAboveEveryOutlineBarOnItsSides) { // (#5123) a taller target beside the cursor
    std::array<uint8_t, kForgeW * kForgeH> h{}, target{};
    h[2 * kForgeW + 3] = 1;
    target[2 * kForgeW + 4] = 3;
    float outline = 0.0f, frame = 1.0f;
    for (const ForgeBar& b : Machines_ForgeMarks(h, target, 3, 2, { 0, 0, -1 }, 0.0f))
        if (b.cursor) frame = std::min(frame, b.at.y - b.size.y * 0.5f); else outline = std::max(outline, b.at.y + b.size.y * 0.5f);
    EXPECT_GE(frame, outline - 1e-6f);
}
TEST(ForgeTint, GlowsFromWorkingHeatAndIsDullBelowIt) { // (#5123)
    const Color iron = { 150, 146, 142, 255 };
    bool glows = true;
    const Color cold = Machines_ForgeTint(iron, 0, glows);
    EXPECT_FALSE(glows);
    EXPECT_EQ(cold.r, iron.r); EXPECT_EQ(cold.b, iron.b);
    Machines_ForgeTint(iron, kForgeWorkingHeat - 1, glows);
    EXPECT_FALSE(glows);
    const Color working = Machines_ForgeTint(iron, kForgeWorkingHeat, glows);
    EXPECT_TRUE(glows);
    const Color full = Machines_ForgeTint(iron, kForgeHeatFull, glows);
    EXPECT_GT(working.r, working.b + 80);
    EXPECT_GT(full.g, working.g + 40) << "yellower when hotter";
}
TEST(MachineLook, FromTheFactoryStatusAndItsGlow) { // (#2773)
    EXPECT_EQ(MachineLook_Of(true, false, false), MachineLook::Working);
    EXPECT_EQ(MachineLook_Of(false, false, false), MachineLook::Idle);
    EXPECT_EQ(MachineLook_Of(false, true, false), MachineLook::Blocked);
    EXPECT_EQ(MachineLook_Of(false, true, true), MachineLook::Unpowered) << "no power is the unpowered look, not blocked";
    EXPECT_STREQ(MachineLook_Name(MachineLook::Working), "working");
    EXPECT_STREQ(MachineLook_Name(MachineLook::Unpowered), "unpowered");
    EXPECT_FLOAT_EQ(MachineLook_Emissive(MachineLook::Working, 3.0), 1.0f);
    EXPECT_FLOAT_EQ(MachineLook_Emissive(MachineLook::Unpowered, 3.0), 0.0f);
    EXPECT_FLOAT_EQ(MachineLook_Emissive(MachineLook::Idle, 3.0), 0.3f);
    float lo = 2.0f, hi = -1.0f;
    for (int i = 0; i < 200; ++i) { const float e = MachineLook_Emissive(MachineLook::Blocked, i * 0.01); lo = std::min(lo, e); hi = std::max(hi, e); }
    EXPECT_NEAR(lo, 0.3f, 0.01f) << "a blocked machine's glow pulses down to idle's";
    EXPECT_NEAR(hi, 1.0f, 0.01f) << "and up to working's";
}
TEST(Machines, ALaunchPadIsGivenDrawnDetails) { // (#4326)
    Planetoid body("padmodel", DVec3(0, 0, 0), Vector3{ 0, 0, 0 }, 1.0f, 7u, 1000.0f);
    Plot plot;
    plot.east = { 1, 0, 0 }; plot.up = { 0, 1, 0 }; plot.north = { 0, 0, 1 };
    ASSERT_GE(plot.place({ PartType::LaunchPad, { 0, 0, 0 }, 0 }), 0);
    const PlotCache& pc = SpotsOf(body, plot);
    ASSERT_EQ(pc.spots.size(), 1u);
    EXPECT_FALSE(pc.spots[0].artOnly) << "drawn by DrawMachine, not only by a .glb";
}
// (#4863) The cached chimney boxes give the same hit as boxes rebuilt for every ray, across an edit, and rebuild only on a change.
TEST(Machines, RaycastDetailsCacheMatchesFreshBoxesAcrossAnEdit) {
    Plot plot;
    plot.east = { 1, 0, 0 }; plot.up = { 0, 1, 0 }; plot.north = { 0, 0, 1 };
    for (int i = 0; i < 6; ++i) plot.place({ i % 2 ? PartType::Furnace : PartType::Kiln, { i * 3, 0, 0 }, 0 });
    int hits = 0;
    auto sameAsFresh = [&](const char* when) {
        std::vector<ChimneyBox> fresh;
        hits = 0;
        for (int i = 0; i < 6; ++i) for (int zi = 0; zi < 8; ++zi) {
            const Vector3 o = { i * 3 * kCellSize + 0.5f, 0.5f + 0.25f * (float)zi, -2.0f };
            int pa = -1, pb = -1; float da = 0.0f, db = 0.0f;
            BuildChimneyBoxes(plot, fresh);
            const bool a = RaycastChimneyBoxes(fresh, o, { 0, 0, 1 }, 6.0f, pa, da);
            const bool b = Machine_RaycastDetails(plot, o, { 0, 0, 1 }, 6.0f, pb, db);
            ASSERT_EQ(a, b) << when;
            if (a) { ++hits; EXPECT_EQ(pa, pb) << when; EXPECT_EQ(da, db) << when; }
        }
        BuildChimneyBoxes(plot, fresh); // plus a ray through the centre of every chimney box, which must hit
        for (const ChimneyBox& cb : fresh) {
            const Vector3 o = { (cb.lo.x + cb.hi.x) * 0.5f, (cb.lo.y + cb.hi.y) * 0.5f, -2.0f };
            int pa = -1, pb = -1; float da = 0.0f, db = 0.0f;
            const bool a = RaycastChimneyBoxes(fresh, o, { 0, 0, 1 }, 6.0f, pa, da);
            const bool b = Machine_RaycastDetails(plot, o, { 0, 0, 1 }, 6.0f, pb, db);
            ASSERT_EQ(a, b) << when;
            if (a) { ++hits; EXPECT_EQ(pa, pb) << when; EXPECT_EQ(da, db) << when; }
        }
    };
    // A ray through part 0's chimney (its box's centre height and x), from in front of the plot.
    auto rayThroughPart0 = [&](int& part) {
        std::vector<ChimneyBox> fresh;
        BuildChimneyBoxes(plot, fresh);
        for (const ChimneyBox& b : fresh) if (b.part == 0) {
            const Vector3 o = { (b.lo.x + b.hi.x) * 0.5f, (b.lo.y + b.hi.y) * 0.5f, -2.0f };
            float dist = 0.0f;
            return Machine_RaycastDetails(plot, o, { 0, 0, 1 }, 6.0f, part, dist);
        }
        return false;
    };
    const uint64_t b0 = chimneyBuilds;
    sameAsFresh("before the edit");
    EXPECT_GT(hits, 0) << "some of the rays must hit a chimney, or the comparison proves nothing";
    EXPECT_EQ(chimneyBuilds, b0 + 1) << "48 rays on an unchanged plot build the boxes once";
    int part = -1;
    ASSERT_TRUE(rayThroughPart0(part)) << "a ray through the first kiln's chimney hits before the edit";
    EXPECT_EQ(part, 0);
    plot.place({ PartType::Battery, { 0, 3, 0 }, 0 }); // caps the first kiln's chimney
    sameAsFresh("after the edit");
    EXPECT_EQ(chimneyBuilds, b0 + 2) << "the edit rebuilt them once";
    {
        std::vector<ChimneyBox> fresh;
        BuildChimneyBoxes(plot, fresh);
        bool any0 = false;
        for (const ChimneyBox& b : fresh) any0 = any0 || b.part == 0;
        EXPECT_FALSE(any0) << "the Battery over the first kiln removes its chimney box";
    }
    plot.remove(0);
    sameAsFresh("after a removal");
    EXPECT_EQ(chimneyBuilds, b0 + 3);
}
// (#4863) A plot replaced in the same storage with the same id, version and part count is not served the old plot's boxes.
TEST(Machines, RaycastDetailsCacheIgnoresAReplacedPlotAtTheSameAddress) {
    auto fill = [](Plot& p, PartType t) {
        p.east = { 1, 0, 0 }; p.up = { 0, 1, 0 }; p.north = { 0, 0, 1 };
        p.place({ t, { 0, 0, 0 }, 0 });
    };
    alignas(Plot) unsigned char storage[sizeof(Plot)];
    Plot* p = new (storage) Plot;
    fill(*p, PartType::Kiln);
    const uint32_t id = p->id, version = p->version; const size_t n = p->parts.size();
    const std::vector<ChimneyBox> first = ChimneyBoxesOf(*p);
    ASSERT_FALSE(first.empty());
    p->~Plot();
    Plot* q = new (storage) Plot; // the same address
    ASSERT_EQ(q, p);
    fill(*q, PartType::Battery); // a part with no chimney: same id, version and part count as before
    ASSERT_EQ(q->id, id); ASSERT_EQ(q->version, version); ASSERT_EQ(q->parts.size(), n);
    std::vector<ChimneyBox> fresh;
    BuildChimneyBoxes(*q, fresh);
    EXPECT_EQ(ChimneyBoxesOf(*q).size(), fresh.size()) << "the new plot's boxes, not the old plot's";
    EXPECT_NE(fresh.size(), first.size());
    q->~Plot();
}
TEST(Machines, PartialSpotsMatchFreshAfterRandomEdits) {
    Planetoid body("partialspots", DVec3(0, 0, 0), Vector3{ 0, 0, 0 }, 1.0f, 7u, 1000.0f);
    Plot plot;
    plot.east = { 1, 0, 0 }; plot.up = { 0, 1, 0 }; plot.north = { 0, 0, 1 };
    const PartType types[5] = { PartType::Furnace, PartType::Kiln, PartType::HandPump, PartType::Torch, PartType::Block };
    // A grid with varied y, some stacked, so roomAbove/roomBelow matter.
    plot.place({ PartType::Furnace, { 0, 0, 0 }, 0 });
    plot.place({ PartType::Kiln, { 2, 0, 0 }, 0 });
    plot.place({ PartType::HandPump, { 4, 0, 0 }, 0 });
    plot.place({ PartType::Torch, { 6, 0, 0 }, 0 });
    plot.place({ PartType::Block, { 0, 1, 0 }, 0 });
    plot.place({ PartType::Block, { 2, 1, 0 }, 0 });
    plot.place({ PartType::Block, { 4, 2, 0 }, 0 });
    auto fresh = [&]() { // the same detailed filter as BuildSpot; body.field is null, so buried stays 0
        std::vector<MachineSpot> out;
        for (size_t i = 0; i < plot.parts.size(); ++i) {
            const Part& part = plot.parts[i];
            const bool detailed = IsMachine(part.type) || part.type == PartType::HandPump || part.type == PartType::Torch || part.type == PartType::Snare || part.type == PartType::LaunchPad;
            if (part.type == PartType::Count || !detailed) continue;
            MachineSpot s; if (SpotOf(plot, i, s)) { s.artOnly = false; out.push_back(s); }
        }
        return out;
    };
    auto same = [&](int step) {
        const PlotCache& pc = SpotsOf(body, plot);
        const std::vector<MachineSpot> want = fresh();
        ASSERT_EQ(pc.spots.size(), want.size()) << "step " << step;
        for (size_t j = 0; j < want.size(); ++j) {
            const MachineSpot& a = pc.spots[j]; const MachineSpot& b = want[j];
            ASSERT_EQ(a.part, b.part) << "step " << step;
            EXPECT_EQ(a.type, b.type); EXPECT_FLOAT_EQ(a.floorPlot.x, b.floorPlot.x); EXPECT_FLOAT_EQ(a.floorPlot.y, b.floorPlot.y); EXPECT_FLOAT_EQ(a.floorPlot.z, b.floorPlot.z);
            EXPECT_FLOAT_EQ(a.f.w, b.f.w); EXPECT_FLOAT_EQ(a.f.h, b.f.h); EXPECT_FLOAT_EQ(a.f.d, b.f.d);
            EXPECT_FLOAT_EQ(a.f.front.x, b.f.front.x); EXPECT_FLOAT_EQ(a.f.front.y, b.f.front.y); EXPECT_FLOAT_EQ(a.f.front.z, b.f.front.z);
            EXPECT_FLOAT_EQ(a.f.yawDeg, b.f.yawDeg); EXPECT_FLOAT_EQ(a.f.roomAbove, b.f.roomAbove); EXPECT_FLOAT_EQ(a.f.roomBelow, b.f.roomBelow);
            EXPECT_FLOAT_EQ(a.buried, b.buried); EXPECT_EQ(a.artOnly, b.artOnly);
        }
    };
    same(-1);
    uint32_t lcg = 12345u; // deterministic LCG
    auto next = [&]() { lcg = lcg * 1664525u + 1013904223u; return lcg >> 16; };
    for (int step = 0; step < 200; ++step) {
        if (next() % 2) { // place a random type at a random free cell
            const Part p{ types[next() % 5], { (int)(next() % 10), (int)(next() % 4), (int)(next() % 4) }, (uint8_t)(next() % 24) };
            plot.place(p); // skip failures: place returns -1
        } else { // remove a random live part
            std::vector<int> live;
            for (size_t i = 0; i < plot.parts.size(); ++i) if (plot.parts[i].type != PartType::Count) live.push_back((int)i);
            if (!live.empty()) plot.remove(live[next() % live.size()]); // skip failures: remove returns false
        }
        same(step);
    }
}
TEST(Machines, OnePlacementRecomputesOnlyAffectedSpots) {
    Planetoid body("onespot", DVec3(0, 0, 0), Vector3{ 0, 0, 0 }, 1.0f, 7u, 1000.0f);
    Plot plot;
    plot.east = { 1, 0, 0 }; plot.up = { 0, 1, 0 }; plot.north = { 0, 0, 1 };
    for (int i = 0; i < 40; ++i) ASSERT_GE(plot.place({ PartType::Furnace, { i * 4, 0, 0 }, 0 }), 0);
    Machines_ResetSpotCount();
    SpotsOf(body, plot);
    Machines_ResetSpotCount();
    ASSERT_GE(plot.place({ PartType::Block, { 0, 2, 0 }, 0 }), 0); // directly above furnace 0 (a 2-high part)
    SpotsOf(body, plot);
    EXPECT_LE(Machines_SpotsRecomputed(), 3) << "one placement above furnace 0 rebuilds only the affected spots (a base rebuild does all 40)";
}
TEST(Machines, ReplacedPlotWithSameIdsGetsFreshSpots) {
    Planetoid body("onespot", DVec3(0, 0, 0), Vector3{ 0, 0, 0 }, 1.0f, 7u, 1000.0f);
    Plot plot1;
    plot1.east = { 1, 0, 0 }; plot1.up = { 0, 1, 0 }; plot1.north = { 0, 0, 1 };
    ASSERT_GE(plot1.place({ PartType::Furnace, { 0, 0, 0 }, 0 }), 0);
    ASSERT_GE(plot1.place({ PartType::Block, { 0, 2, 0 }, 0 }), 0); // directly above the 2-high furnace
    const PlotCache& first = SpotsOf(body, plot1);
    ASSERT_EQ(first.spots.size(), 1u);
    EXPECT_FLOAT_EQ(first.spots[0].f.roomAbove, 0.0f);
    Plot plot2;
    plot2.east = { 1, 0, 0 }; plot2.up = { 0, 1, 0 }; plot2.north = { 0, 0, 1 };
    plot2.id = plot1.id; // same cache key, a new instance (different serial)
    ASSERT_GE(plot2.place({ PartType::Furnace, { 0, 0, 0 }, 0 }), 0);
    const PlotCache& second = SpotsOf(body, plot2);
    ASSERT_EQ(second.spots.size(), 1u);
    EXPECT_EQ(second.spots[0].part, 0);
    EXPECT_FLOAT_EQ(second.spots[0].f.roomAbove, 1e9f);
}
TEST(Machines, BuriedRefreshesAfterTerrainRoofRemoved) {
    struct Stub : DensityField {
        mutable bool roofed = true;
        float baseDensity(Vector3) const override { return 0.0f; }
        VoxelMaterial material(Vector3, float) const override { return VoxelMaterial{}; }
        Vector3 fallbackUp(Vector3) const override { return { 0, 1, 0 }; }
        float maxRadius() const override { return 1000.0f; }
        VoxelMaterial materialSky(Vector3, float, float, Vector3, float& sky) const override { sky = roofed ? 0.0f : 1.0f; return VoxelMaterial{}; }
    };
    Planetoid body("buriedroof", DVec3(0, 0, 0), Vector3{ 0, 0, 0 }, 1.0f, 7u, 1000.0f);
    auto stub = std::make_shared<Stub>();
    body.field = stub;
    Plot plot;
    plot.east = { 1, 0, 0 }; plot.up = { 0, 1, 0 }; plot.north = { 0, 0, 1 };
    ASSERT_GE(plot.place({ PartType::Furnace, { 0, 0, 0 }, 0 }), 0);
    const PlotCache& first = SpotsOf(body, plot);
    ASSERT_EQ(first.spots.size(), 1u);
    EXPECT_FLOAT_EQ(first.spots[0].buried, 1.0f);
    stub->roofed = false; // terrain roof dug away, no plot change
    ASSERT_GE(plot.place({ PartType::Block, { 20, 0, 0 }, 0 }), 0); // unrelated placement bumps plot.version
    const PlotCache& second = SpotsOf(body, plot);
    ASSERT_EQ(second.spots.size(), 1u);
    EXPECT_EQ(second.spots[0].part, 0);
    EXPECT_FLOAT_EQ(second.spots[0].buried, 0.0f);
}
TEST(BeltPorts, ChuteFollowsRunKind) { // (#5387) E face (1) of cell (1,0,0); port slot (8,0,4)
    ConduitPortAt port;
    port.slot = { 8, 0, 4 };
    port.face = 1;
    ConduitRun tube;
    tube.kind = ConduitKind::Tube;
    EXPECT_TRUE(RunEndGetsChute(tube, { 8, 1, 4 }, { 0, 1, 4 }, port)) << "tube at floor+1";
    ConduitRun belt;
    belt.kind = ConduitKind::Belt;
    EXPECT_TRUE(RunEndGetsChute(belt, { 8, 0, 4 }, { 0, 0, 4 }, port)) << "belt at floor";
    EXPECT_FALSE(RunEndGetsChute(belt, { 8, 1, 4 }, { 0, 1, 4 }, port)) << "belt at floor+1";
    port.face = 4;
    EXPECT_FALSE(RunEndGetsChute(tube, { 8, 1, 4 }, { 0, 1, 4 }, port)) << "face out of range";
}
#endif
