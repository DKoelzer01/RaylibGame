#include "terraintool.h"
#include "terrainmaterial.h"
#include "biomevariants.h"
#include "gamerng.h"
#include "net.h"
#include "world.h"
#include "playerinput.h"
#include "inventory.h"
#include "audio.h"
#include "playercues.h"
#include "particles.h"
#include "player.h"
#include "worldtypes.h"
#include "tools.h"
#include "plots.h"
#include "fluid.h"
#include "factorywater.h"
#include "s0world.h"
#include "ores.h"
#include "plantedfault.h"

#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cstring>
#include <map>
#include <unordered_map>
#include <string>
#include <vector>


// (terrainTool: the local PlayerSession's, src/space/playersession.cpp, #313)

namespace {
    TerrainHit hit;
    bool hasHit = false;
    bool digging = false, adding = false;
    double nextStrokeAt = 0.0;   // the next swing may start then (SimTime, #315)
    Vector3 aimLocal{};          // the view direction, body-local, at the last hit (digs go into the ground along it)
    float strokeLength = 0.5f;   // the current cooldown's length (the HUD bar)
    std::string toast;
    double toastUntil = 0.0;
    // The plant under the crosshair (closer than the terrain hit), and progress chopping it.
    bool hasPlant = false;
    PlantHit plantHit{};
    Planetoid* plantBody = nullptr;
    uint64_t chopId = 0;
    // (#1094) The share of the aimed plant already cut (0..1): each swing adds 1 / the swings the tool in hand would take,
    // so switching tools changes only what the next swings add (as a hit count over the tool's total, the bar jumped).
    float chopWork = 0.0f;
    // The tool in hand and what it does to the aimed material.
    ToolSpec tool;
    DigRule rule;
    std::string hitItem;
    double whyShownAt = -10.0;

    void Toast(const std::string& msg);
    void GiveDrops(const PlantDrops& d);
    void ShowDrops(const PlantDrops& d);
    uint64_t pendingFell = 0;      // joined (#335): the plant asked to come down, until the server's answer
    double pendingFellUntil = 0.0;
    int HitsToFell(const Plant& p) { return TerrainTool_HitsToFell(p, tool); }

    ToolSpec HeldTool() {
        if (terrainTool.heldTool.empty() || inventory.held(terrainTool.heldTool) <= 0) return ToolSpec{}; // (#1449) copies with data count
        return ToolOf(terrainTool.heldTool);
    }

    const char* ItemAt(Planetoid& p, Vector3 local, VoxelMaterial m) {
        if (m == VoxelMaterial::Ore) return OreKindOf(p, local);
        // The moon's rock is anorthite (M24: smelted into aluminium on Terra).
        if (m == VoxelMaterial::Rock) if (const auto* pf = dynamic_cast<const PlanetField*>(p.field.get()); pf && pf->moon) return "anorthite";
        return ItemForMaterial(m, HasSoil(p));
    }

    // One swing at the aimed plant; true when it came down (items into the inventory).
    bool Chop() {
        if (!hasPlant || !plantBody || !plantBody->trees) return false;
        const Plant& p = plantHit.plant;
        if (p.id == pendingFell && GetTime() < pendingFellUntil) return false;
        if (p.id != chopId) { chopId = p.id; chopWork = 0.0f; }
        Audio_Play(Sfx::Chop, 0.45f, p.tree() ? 0.6f : 1.4f);
        ++terrainTool.swings;
        {   // Chips off the trunk (leaves off a bush, grit off a stone).
            ParticleBurst chips;
            chips.kind = ParticleKind::Debris;
            chips.color = p.tree() ? Color{ 196, 160, 110, 255 } : p.stone() ? Color{ 130, 128, 124, 255 } : Color{ 70, 110, 45, 255 };
            chips.count = 6; chips.size = p.tree() ? 0.06f : 0.05f; chips.life = 1.4f; chips.speed = 2.5f; chips.spread = 0.8f;
            Particles_Emit(*plantBody, Vector3Add(p.base, Vector3Scale(p.up, p.tree() ? std::min(1.2f, p.height * 0.3f) : p.height * 0.5f)), chips);
        }
        chopWork += 1.0f / (float)HitsToFell(p);
        if (chopWork < 1.0f - 1e-4f) return false; // (the slack: n swings of 1/n each make 1 despite rounding)
        if (!p.stone()) {
            // It comes down: a burst of leaves from the crown.
            ParticleBurst leaves;
            leaves.kind = ParticleKind::Debris; leaves.color = { 60, 105, 40, 255 };
            leaves.count = p.tree() ? 40 : 14; leaves.size = 0.09f; leaves.life = 2.5f; leaves.speed = 2.0f; leaves.spread = 1.0f;
            Particles_Emit(*plantBody, Vector3Add(p.base, Vector3Scale(p.up, p.height * (p.tree() ? 0.8f : 0.5f))), leaves);
        }
        if (gPlantRequest) { // joined (#335): the server fells it for everyone and credits the drops; its removal comes back
            gPlantRequest(*plantBody, p.id);
            pendingFell = p.id; pendingFellUntil = GetTime() + 1.5; // (no new swings at it while the answer is on its way)
            gPrimaryLatch.consume(); // (#895) it came down: the held swing is used up
            chopId = 0; chopWork = 0.0f; hasPlant = false;
            return true;
        }
        plantBody->trees->remove(p.id);
        { // (#919) Woodcutting: logs; Foraging: fibre from bushes, stones off the ground (joined, the server credits them: #920)
            PlantDrops d = TerrainTool_PlantDrops(*plantBody, p);
            TerrainTool_ScalePlantDrops(d, p);
            GiveDrops(d);
        }
        if (gSkillEvent) { // (#883) XP: chops at a tree, a tree down, a bush, a loose stone
            if (p.tree()) { gSkillEvent("chop", (double)HitsToFell(p), p.base); gSkillEvent("tree_felled", 1.0, p.base); }
            else gSkillEvent(p.stone() ? "loose_stone" : "bush", 1.0, p.base);
        }
        gPrimaryLatch.consume(); // (#895) it came down: the held swing is used up
        chopId = 0; chopWork = 0.0f;
        hasPlant = false;
        return true;
    }

    void GiveDrops(const PlantDrops& d) {
        for (const auto& [item, n] : d.items) inventory.pickUp(item, n); // (#5637)
        ShowDrops(d);
    }
    void ShowDrops(const PlantDrops& d) {
        if (!d.toast.empty()) Toast(d.toast);
        if (d.sound == 1) Audio_Play(Sfx::TreeFall, 0.6f, 0.5f);
        else Audio_Play(Sfx::Pickup, 0.5f, d.sound == 2 ? 0.8f : 1.0f);
    }

    void Toast(const std::string& msg) {
        toast = msg;
        toastUntil = GetTime() + 2.5;
    }
}

// A built part nearer along the ray than the terrain hit blocks it: no digging, tilling or placing
// ground through walls and floors (breaking parts is the build tool's).
static bool PartInFront(Scene& world, Vector3 dir, const TerrainHit& h) {
    const Planetoid* body = h.planetoid;
    if (!body || !body->plots) return false;
    const DVec3 lo = body->toLocalRenderD(world.camera.position, world.renderOrigin); // (#1277) double into the plots
    const Vector3 ld = body->dirToLocal(dir);
    for (auto& pl : body->plots->plots) {
        Int3 c, f; float d;
        if (pl->raycast(lo, ld, h.distance / std::max(body->scale, 1e-6f), c, f, d)) return true;
    }
    return false;
}

// The bucket in hand (Plan 4, F5): empty, it scoops 1 m^3 from the first water along the view within
// reach (static or flowing); full, it pours where you look. Uses the aim of the last TerrainTool_Update.
// (#4176) The S0 window decides a scoop or a pour in its next step: what the bucket is waiting for.
struct BucketWait {
    bool waiting = false, scoop = false, offHand = false;
    uint64_t body = 0;
    Vector3 at{};
};
static BucketWait gBucketWait;
static bool gOffHandUse = false; // the bucket in use is the off hand's
// Water the bucket still owes: refused pours that go back into an empty bucket, and cancelled scoops that go back to
// where they were taken. Kept until that works (the bucket may have been moved, the player may be away). A save cannot
// hold it, so S0's ForSave takes it back into the window's columns (#5947).
struct OwedWater { uint64_t body = 0; Vector3 at{}; int64_t um = 0; };
static std::vector<std::pair<uint64_t, Vector3>> gOwedPours; // refused pours: body and place, one bucketful each
static bool gOwedOffHand = false;
static std::vector<OwedWater> gOwedWater;

static void GiveOwedToSave(s0world::World& w) {
    gOwedPours.erase(std::remove_if(gOwedPours.begin(), gOwedPours.end(), [&](const auto& p) { return w.GiveBack(p.first, p.second, factorywater::kUmPerM3); }), gOwedPours.end());
    gOwedWater.erase(std::remove_if(gOwedWater.begin(), gOwedWater.end(), [&](const OwedWater& o) { return w.GiveBack(o.body, o.at, o.um); }), gOwedWater.end());
}
static const bool gOwedHooked = (s0world::gOwedWater = GiveOwedToSave, true);

// Runs act with the off hand's `off` as the bucket in hand.
template <class Act> static bool WithOffHand(const std::string& off, Act act) {
    auto& g = inventory.grid();
    std::vector<std::pair<int, InvSlot>> aside;
    for (int i = 0; i < Inventory::kCells; ++i) if (i != Inventory::kOffHand && g[i].id == off) { aside.push_back({ i, g[i] }); g[i] = InvSlot{}; }
    const auto before = inventory.all();
    const std::string held = terrainTool.heldTool;
    terrainTool.heldTool = off;
    const bool used = act();
    terrainTool.heldTool = held;
    // What it turned into: the item that grew (into a free cell): back to the off hand, if that is empty now.
    std::string result;
    for (const auto& [id, n] : inventory.all()) { auto it = before.find(id); if (n > (it == before.end() ? 0 : it->second)) result = id; }
    if (!result.empty() && g[Inventory::kOffHand].empty())
        for (int i = 0; i < Inventory::kCells; ++i)
            if (i != Inventory::kOffHand && g[i].id == result) { g[Inventory::kOffHand] = InvSlot{ result, 100, g[i].heat }; g[i].centi -= 100; if (g[i].centi <= 0) g[i] = InvSlot{}; break; }
    for (auto& [i, s] : aside) { if (g[i].empty()) g[i] = s; else inventory.addAmount(s.id, s.centi / 100.0); } // (back where they were)
    return used;
}

// (#836) The off hand's bucket, used where the player aims (the off-hand key) while the main hand holds something else.
// Its own bucket is the one used: other stacks of it are set aside for the action. What it turns into (a water bucket,
// an empty bucket, another fluid's bucket) goes back into the off hand.
bool TerrainTool_BucketFromOffHand(Scene& world) {
    const std::string off = inventory.grid()[Inventory::kOffHand].id;
    if (off != "bucket" && Fluid::BucketKind(off) < 0) return false;
    gOffHandUse = true;
    const bool used = WithOffHand(off, [&] { return TerrainTool_Bucket(world); });
    gOffHandUse = false;
    return used;
}

static bool ScoopDone(bool got) { // true: a bucket took the water
    const bool filled = got && inventory.remove("bucket", 1);
    if (filled) {
        inventory.add("water_bucket", 1);
        terrainTool.heldTool = "water_bucket";
        PlayerCue_Play(PlayerCue::WaterScoop);
        Toast("Bucket filled (1 m^3): RMB pours it");
        if (terrainTool.swapHeld) terrainTool.swapHeld("bucket", "water_bucket", "scoop");
    } else Toast("Too little water here to fill the bucket");
    return filled;
}

// An empty bucket takes back a refused pour. false: none to be had (or no room for the full one).
static bool RefillBucket() {
    if (!inventory.remove("bucket", 1)) return false;
    if (inventory.addAmount("water_bucket", 1) > 0) { inventory.add("bucket", 1); return false; }
    if (terrainTool.heldTool == "bucket") terrainTool.heldTool = "water_bucket";
    if (terrainTool.swapHeld) terrainTool.swapHeld("bucket", "water_bucket", "scoop");
    return true;
}

static void PayOwed() {
    if (!gOwedPours.empty()) {
        const bool off = gOwedOffHand && inventory.grid()[Inventory::kOffHand].id == "bucket";
        if (off ? WithOffHand("bucket", RefillBucket) : RefillBucket()) gOwedPours.pop_back();
    }
    for (OwedWater& w : gOwedWater) {
        Planetoid* body = Planetoid::find(w.body);
        if (!body) continue;
        const int64_t added = factorywater::Pour(*body, w.at, w.um, 1);
        if (added != factorywater::kNotS0) w.um -= added;
    }
    gOwedWater.erase(std::remove_if(gOwedWater.begin(), gOwedWater.end(), [](const OwedWater& w) { return w.um <= 0; }), gOwedWater.end());
}

// Once a frame: the window's answer to a scoop or a pour, and what is still owed.
static void PollBucket() {
    PayOwed();
    if (!gBucketWait.waiting) return;
    Planetoid* body = Planetoid::find(gBucketWait.body);
    if (!body) { gBucketWait.waiting = false; return; }
    const int64_t um = gBucketWait.scoop ? factorywater::Scoop(*body, gBucketWait.at) : factorywater::Tip(*body, gBucketWait.at);
    if (um == factorywater::kPending) return;
    gBucketWait.waiting = false;
    if (gBucketWait.scoop) {
        auto finish = [&] { return ScoopDone(um > 0 && inventory.count("bucket") > 0); };
        const bool off = gBucketWait.offHand && inventory.grid()[Inventory::kOffHand].id == "bucket"; // still there
        // no bucket to put it in any more: the water goes back
        if (!(off ? WithOffHand("bucket", finish) : finish()) && um > 0) gOwedWater.push_back({ body->id, gBucketWait.at, um - factorywater::DropTopUp() });
    } else if (um == 0) { // refused: the water is still the player's
        Toast("No room to pour here");
        gOwedPours.push_back({ body->id, gBucketWait.at });
        gOwedOffHand = gBucketWait.offHand;
    }
    PayOwed();
}

const std::string& TerrainTool_ToastText() { return toast; }

bool TerrainTool_Bucket(Scene& world) {
    Planetoid* bodyP = player.nearest ? player.nearest : (hasHit ? hit.planetoid : nullptr); // nearest is set by the next update after a teleport
    if (!bodyP || (terrainTool.heldTool != "bucket" && Fluid::BucketKind(terrainTool.heldTool) < 0)) return false;
    if (gBucketWait.waiting) return true;
    const Vector3 dir = Vector3Normalize(Vector3Subtract(world.camera.target, world.camera.position));
    {
    Planetoid& body = *bodyP;
    const std::string from = terrainTool.heldTool;
    const int kindHere = from == "bucket" && hasHit ? Fluid::KindAt(body, hit.local, 1.5f) : -1;
    if (kindHere > 0 && Fluid::FluidAt(body, hit.local, 1.5f, kindHere) >= 0.5f) {
        // Another fluid (fluids.txt): a bucketful yields the kind's bucket item; the bucket comes back empty.
        const Fluid::Kind& fk = Fluid::KindInfo(kindHere);
        if (!fk.bucketItem.empty() && itemDB.find(fk.bucketItem) && Fluid::Take(body, hit.local, 1.0f, 1.5f, kindHere) >= 0.5f) {
            if (Fluid::BucketKind(fk.bucketItem) == kindHere && inventory.remove("bucket", 1)) {
                // A filled-bucket kind (lava_bucket, #1469): the empty bucket becomes the full one, and RMB pours it.
                inventory.add(fk.bucketItem, 1);
                terrainTool.heldTool = fk.bucketItem;
                Audio_Play(Sfx::FluidScoop, 0.6f, 0.5f);
                Toast(TextFormat("Bucket filled with %s (1 m^3): RMB pours it", fk.name.c_str()));
                if (terrainTool.swapHeld) terrainTool.swapHeld(from, fk.bucketItem, "scoop");
            } else {
                // A raw-item kind (crude oil): the bucket stays and the item is added.
                inventory.add(fk.bucketItem, fk.bucketCount);
                Audio_Play(Sfx::FluidScoop, 0.6f, 0.5f);
                Toast(TextFormat("+%d %s", fk.bucketCount, fk.name.c_str()));
            }
        } else Toast("Not enough to scoop here");
        return true;
    }
    if (from == "bucket") {
        const float maxD = hasHit ? hit.distance + 1.0f : terrainTool.reach; // the water may start just past a shallow bed
        bool found = false;
        for (float s = 0.4f; s <= maxD && !found; s += 0.25f) {
            const Vector3 q = Vector3Add(world.camera.position, Vector3Scale(dir, s));
            if (!IsUnderwater(world, q)) continue;
            found = true;
            const Vector3 at = body.toLocal(q);
            const int64_t um = factorywater::Scoop(body, at); // (#5768) S0's water first
            if (um == factorywater::kPending) gBucketWait = { true, true, gOffHandUse, body.id, at };
            else ScoopDone(um == factorywater::kNotS0 ? Fluid::Take(body, at, 1.0f, factorywater::kBucketReachM) >= 0.5f : um > 0);
        }
        if (!found) Toast("No water within reach");
    } else if (!hasHit) {
        Toast("Look at the ground to pour");
    } else {
        const Vector3 up = Vector3Normalize(hit.local);
        const int poured = Fluid::BucketKind(from); // the kind the bucket holds
        const Vector3 at = Vector3Add(hit.local, Vector3Scale(up, 0.6f));
        // (#5768) S0 takes water only; other kinds stay in the old sim.
        const int64_t um = poured == 0 ? factorywater::Tip(*hit.planetoid, at) : factorywater::kNotS0;
        if (um == 0) { Toast("No room to pour here"); return true; }
        // pending: poured as far as the player sees; PollBucket gives it back if the window refuses it
        if (um == factorywater::kPending) gBucketWait = { true, false, gOffHandUse, hit.planetoid->id, at };
        if (um == factorywater::kNotS0 && Fluid::Pour(*hit.planetoid, at, 1.0f, poured) <= 0 && s0world::Owns(*hit.planetoid)) {
            Toast("Cannot pour here: no S0 water"); // (#4176) S0 only: the bucket keeps its water
            return true;
        }
        ParticleBurst splash;
        splash.kind = ParticleKind::Splash; splash.color = poured > 0 ? Color{ 255, 140, 40, 230 } : Color{ 150, 190, 235, 220 };
        splash.count = 18; splash.size = 0.08f; splash.life = 0.9f; splash.speed = 2.5f; splash.spread = 0.7f;
        Particles_Emit(*hit.planetoid, Vector3Add(hit.local, Vector3Scale(up, 0.3f)), splash);
        if (inventory.remove(from, 1)) inventory.add("bucket", 1);
        terrainTool.heldTool = "bucket";
        if (poured > 0) Audio_Play(Sfx::FluidPour, 0.5f, 1.6f); // (#5252: the splash is water's)
        else PlayerCue_Play(PlayerCue::WaterPour);
        if (terrainTool.swapHeld) terrainTool.swapHeld(from, "bucket", "pour");
    }
    }
    return true;
}

static int FillerMaterial(const std::string& item); // below
static bool HitOre();
static void SetToolSphere(const Scene& world); // (#1089) below
void TerrainTool_Update(Scene& world, const PlayerInput& in, bool editEnabled) {
    PROFILE_FUNCTION();
    PollBucket();
    const Vector3 dir = Vector3Normalize(Vector3Subtract(world.camera.target, world.camera.position));
    // (#1573, user) A weapon in hand (knife, sword, greatsword, spear, mace: weapon_*) is for fighting only: no aim at the
    // ground, so no dig / place / till / chop and no preview; LMB / RMB are combat's. Tools (the axe included) keep theirs.
    const bool weaponHeld = terrainTool.heldTool.rfind("weapon_", 0) == 0;
    // (#1564) No terrain aim while the crosshair is on a creature, a part or a cockpit.
    const bool aimOff = terrainTool.noAim || terrainTool.aimHeldOff || weaponHeld;
    hasHit = !aimOff && RaycastTerrain(world, Ray{ world.camera.position, dir }, player.flyMode ? 150.0f : terrainTool.reach, hit) && !PartInFront(world, dir, hit);
    hasPlant = false;
    plantBody = player.nearest;
    if (plantBody && plantBody->trees && !player.flyMode && !aimOff) {
        const Vector3 lo = plantBody->toLocalRenderD(world.camera.position, world.renderOrigin).toFloat(), ld = plantBody->dirToLocal(dir); // (#1277)
        const float reach = std::min(terrainTool.reach, 6.0f); // arm's length for an axe
        hasPlant = plantBody->trees->raycast(lo, ld, hasHit ? std::min(reach, hit.distance) : reach, plantHit);
    }
    // (Looking away keeps the chopping progress: it resets only on a stroke at another tree, #576.)
    tool = HeldTool();
    if (hasHit) {
        aimLocal = hit.planetoid->dirToLocal(dir);
        hitItem = ItemAt(*hit.planetoid, hit.local, hit.material);
        rule = DigRuleFor(tool, hit.material, hitItem.c_str());
    }
    SetToolSphere(world);

    if (!in.enabled) { digging = adding = false; return; }

    if (in.hit(Act::Save)) // (#6244) may land a few frames later
        RequestSaveWorld(world, [](bool ok) { Toast(ok ? TextFormat("Saved to %s", WorldSavePath()) : "Save failed"); });
    if (in.hit(Act::Load)) { // (#5668) via main.cpp's menu block (enterGame's loading screen), not a direct load
        if (!gInGameLoadRequested) gInGameLoadRequested = true;
        hasHit = false; return;
    }
    if (!editEnabled) { digging = adding = false; return; } // e.g. piloting: save/load only

    if (terrainTool.terraform) {
        const float wheel = in.wheel;
        const bool modWheel = in.down(Act::Down) || in.down(Act::FreeLook) || in.down(Act::AltMod); // Ctrl, free look or Alt (#227: the plain wheel scrolls the hotbar)
        if (modWheel && wheel != 0.0f) terrainTool.brushRadius = std::clamp(terrainTool.brushRadius * (wheel > 0 ? 1.15f : 1.0f / 1.15f), 1.0f, 24.0f);
    }

    // Fill shapes (#228, user 2026-11-15): with a filler in hand, Ctrl+wheel steps through the shapes RMB places, as it
    // does through build shapes: the soft blob, then exact spheres of 0.5-3 m (paid by the volume they fill).
    if (!terrainTool.terraform && FillerMaterial(terrainTool.heldTool) >= 0) {
        static const float kFillShapes[] = { 0.0f, 0.5f, 1.0f, 1.5f, 2.0f, 3.0f }; // 0: the blob
        constexpr int kN = (int)(sizeof(kFillShapes) / sizeof(kFillShapes[0]));
        const bool modWheel = in.down(Act::Down) || in.down(Act::FreeLook) || in.down(Act::AltMod); // Ctrl, free look or Alt
        if (modWheel && in.wheel != 0.0f) {
            int k = 0;
            if (terrainTool.sphereFill) for (int i = 1; i < kN; ++i) if (fabsf(kFillShapes[i] - terrainTool.fillRadius) < 0.01f) k = i;
            k = (k + (in.wheel > 0 ? 1 : kN - 1)) % kN;
            terrainTool.sphereFill = k > 0;
            if (k > 0) terrainTool.fillRadius = kFillShapes[k];
            Toast(k > 0 ? TextFormat("Fill shape: sphere %.1f m", kFillShapes[k]) : "Fill shape: soft blob");
        }
    }
    // Buckets (Plan 4, F5): RMB with an empty bucket scoops 1 m^3 of water (static or flowing) from
    // the first water along the view within reach; RMB with a full one pours it where you look.
    const bool bucket = terrainTool.heldTool == "bucket" || Fluid::BucketKind(terrainTool.heldTool) >= 0; // (#5567) lava_bucket too
    if (bucket && in.hit(Act::Secondary)) TerrainTool_Bucket(world);

    digging = gPrimaryLatch.allows(in.down(Act::Primary)) && !terrainTool.aimingThrow; // (#895: not after a break, until the button is pressed again; #1221: LMB throws)
    // (#1098, the user) RMB places ground only with a terrain material in hand (dirt, sand, clay, gravel, regolith, raw stone:
    // each as itself) or a block stack in the off hand (#836); a tool or bare hands never place what is carried. The terraform
    // tool places freely; creative places for free, but only with ground in hand too (#1577: bare hands or a tool placed).
    const bool terrainInHand = FillerMaterial(terrainTool.heldTool) >= 0 || FillerMaterial(inventory.offHand().id) >= 0 || terrainTool.terraform;
    // (#1085) A hoe tills with RMB: its stroke runs (TerrainTool_Stroke tills, and never places ground with it).
    const bool tiller = tool.type == ToolType::Hoe && terrainTool.till; // (#1085: a hoe tills; a shovel only digs)
    adding = !bucket && !terrainTool.holdingItem && !terrainTool.rmbBlocks && !digging && (terrainInHand || tiller) && in.down(Act::Secondary); // food / feed in hand never builds (#201); nor does a block (#165)
    // One swing per cooldown, and the cooldown runs whether the button is held or not, so clicking
    // fast is no faster than holding (it was: a release reset the timer). The swing animation lasts
    // exactly the cooldown (terrainTool.swingTime), and the HUD bar under the crosshair shows it.
    const double now = SimTime();
    if (!(digging || adding) || !(hasHit || (digging && hasPlant))) return;
    if (now < nextStrokeAt) return;
    const double base = now - nextStrokeAt < 0.1 ? nextStrokeAt : now; // held on: keep the beat (frame-rate independent)
    if (digging && hasPlant) {
        const float chop = 0.3f / std::max(0.2f, SkillStat("chop_speed")); // an axe (or hand) swing at a trunk or bush (#919: Woodcutting)
        const bool felled = Chop();
        terrainTool.swingTime = chop;
        nextStrokeAt = base + (felled ? 0.45 : chop);
        strokeLength = (float)(nextStrokeAt - now);
        return;
    }
    const float rate = TerrainTool_StrokeRate();
    const float interval = 1.0f / rate;
    if (!TerrainTool_Stroke(digging)) { nextStrokeAt = now + 0.4; strokeLength = 0.4f; return; }
    terrainTool.swingTime = interval;
    nextStrokeAt = base + interval;
    strokeLength = (float)(nextStrokeAt - now);
}

// The ground a filler item makes when placed (-1: not a filler).
static int FillerMaterial(const std::string& item) {
    static const struct { const char* item; VoxelMaterial m; } kFillers[] = {
        { "dirt", VoxelMaterial::Regolith }, { "regolith", VoxelMaterial::Regolith }, { "gravel", VoxelMaterial::Gravel },
        { "sand", VoxelMaterial::Sand }, { "clay", VoxelMaterial::Clay }, { "stone", VoxelMaterial::Rock },
        // Rock strata (#587): placed rock keeps its kind.
        { "granite", VoxelMaterial::Granite }, { "basalt", VoxelMaterial::Basalt }, { "limestone", VoxelMaterial::Limestone },
        { "marble", VoxelMaterial::Marble }, { "sandstone", VoxelMaterial::Sandstone },
    };
    for (const auto& f : kFillers) if (item == f.item) return (int)f.m;
    return -1;
}

// (#1097) What a soft placing blob costs: 2 of the filler a m^3 of ground it adds (the lattice points it raises from air to
// solid), as a sphere fill pays (FillCost) and as digging gives back. A flat item a stroke made more ground than digging it
// back cost: a loop that made something from nothing.
float TerrainTool_PlaceCost(const Planetoid& p, const TerrainEdit& e) {
    const float r = e.radius;
    int added = 0;
    const int x0 = (int)floorf((e.center.x - r) / kVoxelSize), x1 = (int)ceilf((e.center.x + r) / kVoxelSize);
    const int y0 = (int)floorf((e.center.y - r) / kVoxelSize), y1 = (int)ceilf((e.center.y + r) / kVoxelSize);
    const int z0 = (int)floorf((e.center.z - r) / kVoxelSize), z1 = (int)ceilf((e.center.z + r) / kVoxelSize);
    for (int z = z0; z <= z1; ++z)
        for (int y = y0; y <= y1; ++y)
            for (int x = x0; x <= x1; ++x) {
                const Vector3 q = { x * kVoxelSize, y * kVoxelSize, z * kVoxelSize };
                const float dist = Vector3Distance(q, e.center);
                if (dist >= r) continue;
                const float d = p.densityAt(q);
                if (d >= ISO_LEVEL) continue;
                const float t = 1.0f - dist / r; // TerrainDeltas::apply's soft brush
                if (d + e.strength * t * t * (3.0f - 2.0f * t) >= ISO_LEVEL) ++added;
            }
    const float s = p.scale;
    return added * kVoxelSize * kVoxelSize * kVoxelSize * s * s * s * 2.0f;
}

// Building consumes bulk material: the filler in hand when there is one (it is what gets placed),
// else the best one carried. `paint` = the material the placed ground is made of; `cost` = items (#1097: by volume).
static bool PayFiller(int& paint, float cost) {
    const std::string& held = terrainTool.heldTool;
    if (FillerMaterial(held) >= 0 && (terrainTool.creative || inventory.removeAmount(held, cost))) { paint = FillerMaterial(held); return true; }
    // (#836) A block stack in the off hand: RMB places it while the main hand holds a tool.
    const std::string off = inventory.offHand().id;
    if (FillerMaterial(off) >= 0 && (terrainTool.creative || inventory.removeAmount(off, cost))) { paint = FillerMaterial(off); return true; }
    if (terrainTool.creative) { paint = -1; return true; }
    // (#1098) no longer "the best one carried": only what is in hand (or the off hand) is placed
    Toast(FillerMaterial(held) >= 0 || FillerMaterial(off) >= 0 ? TextFormat("Need %.1f of it for this", cost)
                                                                 : "Hold dirt, sand, clay, gravel or stone to place ground");
    Audio_Play(Sfx::Error, 0.5f);
    return false;
}

// Ore veins (#207): once a deposit is ~92% mined, the rest comes out by itself (into the inventory, no tool wear). A deposit
// is sampled once (1.5 m grid over its blob: the points that were ore, and their original density); later checks only
// add the edits, so a check is ~1 ms. Noise pockets (small) are left as they are.
namespace {
    struct VeinSamples { std::vector<Vector3> pts; std::vector<float> base; bool done = false; };
    std::unordered_map<uint64_t, VeinSamples> veinCache;
}
static void CheckOreVein(Planetoid& p, Vector3 local) {
    const auto* pf = dynamic_cast<const PlanetField*>(p.field.get());
    Vector3 c; float rad; int kind;
    if (!pf || !pf->depositAt(local, c, rad, kind)) return;
    const uint64_t key = p.id * 0x9e3779b97f4a7c15ull ^ ((uint64_t)(int64_t)floorf(c.x) * 73856093u) ^ ((uint64_t)(int64_t)floorf(c.y) * 19349663u) ^ ((uint64_t)(int64_t)floorf(c.z) * 83492791u);
    VeinSamples& v = veinCache[key];
    if (v.done) return;
    constexpr float kStep = 1.5f;
    if (v.pts.empty()) {
        const float reach = rad * 1.4f;
        for (float z = -reach; z <= reach; z += kStep)
            for (float y = -reach; y <= reach; y += kStep)
                for (float x = -reach; x <= reach; x += kStep) {
                    if (x * x + y * y + z * z > reach * reach) continue;
                    const Vector3 q = Vector3Add(c, { x, y, z });
                    const float d = Vector3Length(q);
                    if (d < 1.0f) continue;
                    const float depth = pf->radius + pf->elevation(Vector3Scale(q, 1.0f / d)) - d;
                    if (pf->oreKind(q, depth) != kind) continue;
                    const float base = p.field->density(q, nullptr, 0.0f);
                    if (base < ISO_LEVEL) continue; // a cave through it: never ore to mine
                    v.pts.push_back(q);
                    v.base.push_back(base);
                }
        if (v.pts.empty()) { v.done = true; return; }
    }
    std::vector<Vector3> left;
    for (size_t i = 0; i < v.pts.size(); ++i)
        if (v.base[i] + (p.edits ? p.edits->sample(v.pts[i]) : 0.0f) >= ISO_LEVEL) left.push_back(v.pts[i]);
    if (v.pts.size() < 12 || (float)left.size() > 0.08f * (float)v.pts.size()) return;
    v.done = true;
    if (left.empty()) return;
    std::vector<TerrainEdit> edits;
    for (const Vector3& q : left) { TerrainEdit e{}; e.center = q; e.radius = 1.3f; e.carve = true; edits.push_back(e); } // 1.3 m: the whole 1.5 m cell (its diagonal), no ore left between
    ApplyTerrainEdits(p, edits.data(), edits.size(), EditCause::Player);
    const char* item = PlanetField::OreKindName(kind);
    const float amount = (float)left.size() * kStep * kStep * kStep * 2.0f * p.scale * p.scale * p.scale; // 2 items a m^3, as digging
    if (item) {
        if (const double got = inventory.pickUpFractional(item, amount); got > 0.0)
            Toast(TextFormat("The rest of the vein comes loose: %.0f %s", got, item));
    }
    Audio_Play(Sfx::Dig, 0.7f, 0.7f);
}

bool TerrainTool_TestVein(Planetoid& p, Vector3 home) {
    // #207: the first deposit within ~400 m of `home` (a body-local direction) with enough ore: mine 93% of its ore samples
    // directly, run the check: the rest must come loose and land in the inventory.
    const auto* pf = dynamic_cast<const PlanetField*>(p.field.get());
    if (!pf) return false;
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), t2 = Vector3CrossProduct(t1, home);
    for (int a = -4; a <= 4; ++a)
        for (int b = -4; b <= 4; ++b) {
            const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Add(Vector3Scale(t1, a * 96.0f / pf->radius), Vector3Scale(t2, b * 96.0f / pf->radius))));
            for (float depth = 6.0f; depth < 90.0f; depth += 12.0f) {
                const Vector3 q = Vector3Scale(d, pf->radius + pf->elevation(d) - depth);
                Vector3 c; float rad; int kind;
                if (!pf->depositAt(q, c, rad, kind)) continue;
                const float cd = Vector3Length(c);
                const float cdepth = pf->radius + pf->elevation(Vector3Scale(c, 1.0f / cd)) - cd;
                if (pf->oreKind(c, cdepth) != kind) continue; // its middle is ore (deep enough for the kind)
                veinCache.clear();
                CheckOreVein(p, c); // samples it (nothing mined: nothing happens)
                const uint64_t key = p.id * 0x9e3779b97f4a7c15ull ^ ((uint64_t)(int64_t)floorf(c.x) * 73856093u) ^ ((uint64_t)(int64_t)floorf(c.y) * 19349663u) ^ ((uint64_t)(int64_t)floorf(c.z) * 83492791u);
                VeinSamples& v = veinCache[key];
                if (v.pts.size() < 40) continue;
                std::vector<TerrainEdit> mine;
                for (size_t i = 0; i < v.pts.size() * 93 / 100; ++i) { TerrainEdit e{}; e.center = v.pts[i]; e.radius = 0.8f; e.carve = true; mine.push_back(e); }
                ApplyTerrainEdits(p, mine.data(), mine.size(), EditCause::Test);
                const char* item = PlanetField::OreKindName(kind);
                const double before = inventory.amount(item);
                CheckOreVein(p, c);
                const double got = inventory.amount(item) - before;
                size_t left = 0;
                for (size_t i = 0; i < v.pts.size(); ++i) left += v.base[i] + (p.edits ? p.edits->sample(v.pts[i]) : 0.0f) >= ISO_LEVEL;
                const bool ok = v.done && got > 0.0 && left == 0;
                printf("bench: vein (#207): a %s deposit (r %.1f m, %zu ore samples), 93%% mined by hand: the rest came loose %s (+%.1f %s, %zu left) -> %s\n",
                       item, rad, v.pts.size(), v.done ? "yes" : "NO", got, item, left, ok ? "PASS" : "FAIL");
                return ok;
            }
        }
    printf("bench: vein (#207): no deposit near the start -> FAIL\n");
    return false;
}

// The old brush (debug): any material, soft-edged, yield by the brush volume.
static bool BrushStroke(bool digging) {
    Planetoid& p = *hit.planetoid;
    const float r3 = terrainTool.brushRadius * terrainTool.brushRadius * terrainTool.brushRadius;
    if (digging) {
        inventory.pickUpFractional(hitItem, terrainTool.digStrength * r3 * 0.15f);
        Audio_Play(Sfx::Dig, 0.5f, 0.85f + 0.3f * (float)GetRandomValue(0, 100) / 100.0f);
        ++terrainTool.swings;
    } else {
        int paint = -1;
        if (!PayFiller(paint, 1.0f)) return false;
        Audio_Play(Sfx::Build, 0.6f);
    }
    TerrainEdit e;
    e.radius = terrainTool.brushRadius / p.scale;
    e.strength = digging ? -terrainTool.digStrength : terrainTool.digStrength;
    // Centre the brush slightly into (dig) or out of (add) the surface so strokes bite immediately.
    const Vector3 localNormal = Vector3Normalize(Vector3Subtract(p.toLocal(Vector3Add(hit.point, hit.normal)), hit.local));
    e.center = Vector3Add(hit.local, Vector3Scale(localNormal, (digging ? -0.35f : 0.35f) * e.radius));
    ApplyTerrainEdit(p, e, EditCause::Player);
    return true;
}

// The mining sphere for the current hit: centred on the surface point, the tool's radius.
// Rock and ore under the crosshair (skills: Mining's perks act on a pickaxe there, #883).
static bool HitRock() { return hasHit && VoxelMaterialBedrock(hit.material); }
static bool HitOre() { return hasHit && hit.material == VoxelMaterial::Ore; }
int SkillScaled(int n, const char* stat, const std::function<float(const char*)>& by) {
    const double v = n * (double)(by ? by(stat) : SkillStat(stat));
    const int whole = (int)std::floor(v);
    return whole + (GameRng_Unit() < v - whole ? 1 : 0);
}

// Strokes a second for the aimed ground with the tool in hand: the tool's rule, and (#883) Mining's perks on a pick at rock
// and ore (Quick Pick, Vein Follower); (#919) Digging's on soil.
DigPerkScale TerrainTool_DigPerkScale(bool pickaxe, int material, const std::function<float(const char*)>& stat) {
    const VoxelMaterial m = (VoxelMaterial)material;
    const bool ore = m == VoxelMaterial::Ore;
    const bool rock = VoxelMaterialBedrock(m);
    const auto s = [&](const char* name) { return stat ? stat(name) : 1.0f; };
    DigPerkScale k;
    if (pickaxe && (rock || ore)) { k.rate = s("rock_speed") * (ore ? s("ore_speed") : 1.0f); k.radius = s("rock_radius"); }
    else if (!rock && !ore) { k.rate = s("soil_speed"); k.radius = s("soil_radius"); } // (#919) Digging
    return k;
}
static DigPerkScale AimedPerks() {
    if (terrainTool.terraform || !hasHit) return {};
    return TerrainTool_DigPerkScale(tool.type == ToolType::Pickaxe, (int)hit.material, SkillStat);
}
float TerrainTool_StrokeRate() {
    if (terrainTool.terraform) return terrainTool.strokesPerSecond;
    return std::max(rule.strokesPerSecond, 2.0f) * AimedPerks().rate * (gTerrainStrokeScale ? gTerrainStrokeScale() : 1.0f); // (#1254) mining haste
}
static float MiningRadius() {
    const float r = rule.radius > 0.0f ? rule.radius : DigRuleFor(tool, VoxelMaterial::Regolith, nullptr).radius;
    return r * AimedPerks().radius;
}
void TerrainTool_ScaleYield(DigYield& got, float oreMul, float stoneMul) {
    for (auto& kv : got.items) {
        bool ore = false;
        for (int k = 0; k < PlanetField::OreKindCount() && !ore; ++k) if (const char* o = PlanetField::OreKindName(k); o && kv.first == o) ore = true;
        const bool kind = kv.first == "granite" || kv.first == "basalt" || kv.first == "limestone" || kv.first == "marble" || kv.first == "sandstone";
        if (ore) kv.second *= oreMul; else if (kind) kv.second *= stoneMul;
    }
    for (const auto& kv : got.placed) got.items[kv.first] += kv.second; // (#1097) placed ground: what it cost, unscaled
    got.placed.clear();
    if (PlantedFault("terrain-yield-half")) for (auto& kv : got.items) kv.second *= 0.5f; // (#3715) planted fault: every stroke pays half
}

// Where a dig's sphere sits: half its radius into the ground along the view (or straight down), so
// the hole is where the crosshair is and the circle drawn on the surface is exactly its mouth
// (radius sqrt(1 - 0.25) = 0.87 of the sphere's). Centred on the surface point, half of it was air
// and how deep it bit depended on the angle.
static constexpr float kDigSink = 0.5f;
static Vector3 DigCentre(float r) {
    const Vector3 d = Vector3LengthSqr(aimLocal) > 0.5f ? Vector3Normalize(aimLocal) : Vector3Negate(Vector3Normalize(hit.local));
    return Vector3Add(hit.local, Vector3Scale(d, kDigSink * r));
}

TerrainToolNetEdit gTerrainToolNetEdit;
int TerrainTool_FillerMaterial(const std::string& item) { return FillerMaterial(item); }
const char* TerrainTool_ItemAt(Planetoid& p, Vector3 local, int material) { return ItemAt(p, local, (VoxelMaterial)material); }

// Collect what the sphere holds: sample it on a grid (solid samples by material, two items per cubic metre), counting
// only what the tool can dig (softOnly: hands and shovels leave rock in place).
DigYield TerrainTool_DigYield(Planetoid& p, Vector3 centre, float r, Vector3 hitLocal, bool softOnly) {
    DigYield out;
    std::map<std::string, float>& got = out.items;
    const float step = r / 4.0f;
    const float cell = step * step * step * p.scale * p.scale * p.scale;
    const Vector3 surfN = p.field->normal(hitLocal, p.edits.get()); // the face being dug: materials as drawn (#636)
    std::shared_ptr<const TerrainDeltas> after; // the ground once this stroke is folded in (the caller applies the stroke itself)
    {
        TerrainEdit e{};
        e.center = centre; e.radius = r; e.carve = true; e.softOnly = softOnly;
        TerrainDeltasBuilder b(p.edits ? *p.edits : TerrainDeltas{});
        b.apply(e, *p.field);
        after = b.finish();
    }
    bool grass = false;
    const char* stoneKindAt = nullptr;
    bool swampHere = false; // Plan 5 B: digging swamp ground turns up peat
    if (const auto* pfb = dynamic_cast<const PlanetField*>(p.field.get()); pfb && itemDB.find("peat")) {
        const float r0 = Vector3Length(hitLocal);
        if (r0 > 1.0f) swampHere = pfb->biomeAt(Vector3Scale(hitLocal, 1.0f / r0), pfb->elevation(Vector3Scale(hitLocal, 1.0f / r0))) == Biome::Swamp;
    }
    for (int z = -4; z <= 4; ++z)
        for (int y = -4; y <= 4; ++y)
            for (int x = -4; x <= 4; ++x) {
                if (x * x + y * y + z * z > 16) continue;
                const Vector3 q = Vector3Add(centre, { x * step, y * step, z * step });
                // (#1718) Only what the stroke takes out pays: solid now and air once it is folded in. A sample the carve can't
                // reach (ground it doesn't edit, rock under a shovel) yields nothing however often it is swung at.
                const float d = p.densityAt(q);
                if (d < ISO_LEVEL || !p.field->editable(q) || p.field->density(q, after.get()) >= ISO_LEVEL) continue;
                const VoxelMaterial m = p.materialAt(q, surfN);
                if (softOnly && !IsSoft(m)) continue;
                // (#1097) Placed ground gives back at most what it cost (2 of its filler a m^3, as a fill pays) and nothing more:
                // no stones in placed dirt, no stone kinds, peat, gems or seeds, no perks. Placing and digging it back can't
                // make anything.
                if (const int pm = p.edits ? p.edits->placedAt(q) : -1; pm >= 0) {
                    if (VoxelMaterialTranslucent(pm)) continue; // (#2581) a spell's mana field cost no item: it gives none back
                    // (#1846) The filler item for that ground, never ItemAt's body specials: placed stone on the moon gave
                    // back anorthite (aluminium from free stone). Dirt and regolith both place as Regolith, so that one comes
                    // back as the body's own (dirt where there is soil, regolith where there isn't).
                    out.placed[ItemForMaterial((VoxelMaterial)pm, HasSoil(p))] += cell * 1.8f; // a tenth crumbles away: the sample grid never pays back more than the fill cost
                    continue;
                }
                const char* item = ItemAt(p, q, m);
                got[item] += cell * 2.0f * (m == VoxelMaterial::Ore ? Ores_YieldOfItem(item) : 1.0f); // (#1474: gem kinds pay a few per formation)
                if (!stoneKindAt && m >= VoxelMaterial::Granite && m <= VoxelMaterial::Marble) stoneKindAt = item; // #587: the stratum's rock
                if (strcmp(item, "stone") == 0) { // the kind of stone the rock is here (building variety), one look per stroke
                    if (!stoneKindAt) { const auto* pfk = dynamic_cast<const PlanetField*>(p.field.get()); stoneKindAt = pfk ? pfk->stoneKind(hitLocal) : "stone"; }
                    if (strcmp(stoneKindAt, "stone") != 0) got[stoneKindAt] += cell * 0.8f;
                }
                if (strcmp(item, "dirt") == 0) got["gravel"] += cell * 0.4f; // stones in the soil (enough for the first stone tools)
                if (m == VoxelMaterial::Grass) grass = true;
                if (swampHere && (m == VoxelMaterial::Grass || m == VoxelMaterial::Regolith)) got["peat"] += cell * 0.8f; // Plan 5 B: swamp ground is peat
            }
    // (#1474, user 2026-11-28) No gem at random from rock: gems come only from their formations (ores.txt gem kinds, mined
    // as ore above). A rock stroke on a ley line can still turn up a resonant crystal (#1250).
    if (stoneKindAt && gRockFind) if (const char* find = gRockFind(p, hitLocal); find && itemDB.find(find)) out.gem = find;
    if (grass && GameRng_Int(0, 99) < 6) { // grass now and then turns up a seed
        static const char* seeds[3] = { "grain_seeds", "root_seeds", "flax_seeds" };
        const char* s = seeds[GameRng_Int(0, 2)];
        if (itemDB.find(s)) out.seed = s;
    }
    if (!softOnly) for (int k = 0; k < PlanetField::OreKindCount(); ++k)
        if (const char* oreName = PlanetField::OreKindName(k); oreName && got.count(oreName)) { out.ore = true; break; }
    return out;
}

// Particles for a stroke (particles.h): a puff of dust in the ground's colour and a few clods thrown
// out of the hole, toward the camera side.
static void StrokeParticles(const Planetoid& p, Vector3 local, VoxelMaterial m, bool dig) {
    const Color c = TerrainMaterial_Get(m).dust; // (#2785) terrain_materials.txt `dust`
    ParticleBurst dust;
    dust.kind = ParticleKind::Dust; dust.color = { c.r, c.g, c.b, 200 }; dust.count = dig ? 10 : 7;
    dust.size = 0.35f; dust.life = 1.1f; dust.speed = 1.2f; dust.spread = 0.9f;
    Particles_Emit(p, local, dust);
    if (!dig) return;
    ParticleBurst clods;
    clods.kind = ParticleKind::Debris; clods.color = c; clods.count = 7;
    clods.size = 0.07f; clods.life = 1.6f; clods.speed = 3.2f; clods.spread = 0.5f;
    Particles_Emit(p, local, clods);
}

// Sphere fill (#228): the sphere sits on the aimed surface (its centre 0.4 radius out along the normal, so it joins
// the ground), and costs what it adds: the lattice points inside it that are air now, 2 items a cubic metre (as digging
// yields).
static constexpr float kFillOut = 0.4f;
static Vector3 FillCentre(const Planetoid& p, float r) {
    const Vector3 localNormal = Vector3Normalize(Vector3Subtract(p.toLocal(Vector3Add(hit.point, hit.normal)), hit.local));
    return Vector3Add(hit.local, Vector3Scale(localNormal, kFillOut * r));
}
static float FillCost(const Planetoid& p, Vector3 c, float r, int stride = 1) { // stride 2: every other lattice point (the HUD estimate, 8x cheaper)
    int air = 0;
    const int x0 = (int)floorf((c.x - r) / kVoxelSize), x1 = (int)ceilf((c.x + r) / kVoxelSize);
    const int y0 = (int)floorf((c.y - r) / kVoxelSize), y1 = (int)ceilf((c.y + r) / kVoxelSize);
    const int z0 = (int)floorf((c.z - r) / kVoxelSize), z1 = (int)ceilf((c.z + r) / kVoxelSize);
    for (int z = z0; z <= z1; z += stride)
        for (int y = y0; y <= y1; y += stride)
            for (int x = x0; x <= x1; x += stride) {
                const Vector3 q = { x * kVoxelSize, y * kVoxelSize, z * kVoxelSize };
                if (Vector3DistanceSqr(q, c) >= r * r) continue;
                if (p.densityAt(q) < ISO_LEVEL) ++air;
            }
    const float s = p.scale;
    return air * (float)(stride * stride * stride) * kVoxelSize * kVoxelSize * kVoxelSize * s * s * s * 2.0f;
}
static bool FillStroke(Planetoid& p) {
    const float r = terrainTool.fillRadius / p.scale;
    const Vector3 c = FillCentre(p, r);
    // Pay with the filler in hand (what gets placed), by the volume added.
    const std::string held = terrainTool.heldTool;
    const int paint = FillerMaterial(held);
    if (paint < 0) return false;
    const float cost = FillCost(p, c, r);
    if (cost < 0.05f) { Toast("Already solid there"); return false; }
    if (!terrainTool.creative && !inventory.removeAmount(held, cost)) {
        Toast(TextFormat("Need %.1f %s for this fill (have %.1f)", cost, held.c_str(), inventory.amount(held)));
        Audio_Play(Sfx::Error, 0.5f);
        return false;
    }
    TerrainEdit e{};
    e.center = c; e.radius = r; e.fill = true; e.paint = paint;
    StrokeParticles(p, hit.local, hit.material, false);
    ApplyTerrainEdit(p, e, EditCause::Player);
    if (gSkillEvent) gSkillEvent("fill", 0.0, e.center); // (#883) ground we placed: dug out again soon, it pays little XP
    Audio_Play(Sfx::Build, 0.6f, 0.8f);
    return true;
}

// One stroke at the current crosshair hit (also used by scripted tests). Tools carve exactly the
// sphere shown (what lies inside it, of what the tool can dig, is collected); RMB places soil.
bool TerrainTool_Stroke(bool dig) {
    if (!hasHit) return false;
    Planetoid& p = *hit.planetoid;
    if (!p.field->editable(hit.local)) {
        // A planet's mantle: edits there would have no effect, so refuse before charging anything.
        Toast("The mantle is too hard to dig into");
        Audio_Play(Sfx::Error, 0.5f);
        return false;
    }
    if (terrainTool.terraform) return BrushStroke(dig);

    const float radius = MiningRadius();
    if (!dig && tool.type == ToolType::Hoe && IsTillable(hit.material) && terrainTool.till) {
        // A hoe tills soil into farmland (#1085: a state of dirt, painted as a free brush where it aims; no soil
        // placed). The brush is the tool's (TillRadius: an iron or better hoe tills a wide patch at once).
        if (terrainTool.till(p, hit.local, TillRadius(tool) / p.scale)) { Audio_Play(Sfx::Dig, 0.5f, 0.7f); ++terrainTool.swings; return true; }
        return false;
    }
    // (#1098, #1085) Past the till, RMB places ground only with a ground item in hand or in the off hand: a shovel or hoe on
    // ground that doesn't till (rock) places nothing; in creative too (#1577: free, but with ground in hand).
    if (!dig && FillerMaterial(terrainTool.heldTool) < 0 && FillerMaterial(inventory.offHand().id) < 0 && !terrainTool.terraform) return false;
    if (!dig && terrainTool.sphereFill && FillerMaterial(terrainTool.heldTool) >= 0) return FillStroke(p); // #228
    if (!dig) {
        TerrainEdit e{};
        e.radius = radius * 1.3f / p.scale;
        e.strength = 0.6f;
        const Vector3 localNormal = Vector3Normalize(Vector3Subtract(p.toLocal(Vector3Add(hit.point, hit.normal)), hit.local));
        e.center = Vector3Add(hit.local, Vector3Scale(localNormal, 0.3f * e.radius));
        const float cost = TerrainTool_PlaceCost(p, e); // (#1097) by the ground it adds
        if (cost < 0.05f) { Toast("Already solid there"); return false; }
        if (gTerrainToolNetEdit) { // joined (#329): the server charges the filler in hand (#1098: never the best carried)
            std::string pay = FillerMaterial(terrainTool.heldTool) >= 0 ? terrainTool.heldTool : std::string();
            if (pay.empty() && FillerMaterial(inventory.offHand().id) >= 0) pay = inventory.offHand().id; // (#836) the off hand's stack next
            if (pay.empty()) { Toast("Hold dirt, sand, clay, gravel or stone to place ground"); Audio_Play(Sfx::Error, 0.5f); return false; }
            if (inventory.amount(pay) < cost) { Toast(TextFormat("Need %.1f of it for this", cost)); Audio_Play(Sfx::Error, 0.5f); return false; }
            gTerrainToolNetEdit(p, false, hit.local, e.center, e.radius, pay);
            StrokeParticles(p, hit.local, hit.material, false);
            Audio_Play(Sfx::Build, 0.6f);
            return true;
        }
        int paint = -1;
        if (!PayFiller(paint, cost)) return false;
        e.paint = paint;
        StrokeParticles(p, hit.local, hit.material, false);
        ApplyTerrainEdit(p, e, EditCause::Player);
        if (gSkillEvent) gSkillEvent("fill", 0.0, e.center); // (#883) ground we placed: dug out again soon, it pays little XP
        Audio_Play(Sfx::Build, 0.6f);
        return true;
    }
    if (!rule.can) {
        if (GetTime() - whyShownAt > 1.5) { Toast(rule.why); whyShownAt = GetTime(); }
        Audio_Play(Sfx::Error, 0.3f);
        return false;
    }
    const bool softOnly = tool.type != ToolType::Pickaxe; // hands and shovels leave rock in place
    const float r = radius / p.scale;
    const Vector3 centre = DigCentre(r);
    if (gTerrainToolNetEdit) { // joined to a server (#329): it digs, in its order, and sends the yield
        gTerrainToolNetEdit(p, true, hit.local, centre, r, terrainTool.heldTool);
        StrokeParticles(p, hit.local, hit.material, true);
        Audio_Play(Sfx::Dig, 0.5f, 0.85f + 0.3f * (float)GetRandomValue(0, 100) / 100.0f);
        ++terrainTool.swings;
        return true;
    }
    const bool rockHit = HitRock() || HitOre(); // (before the edit changes what is there)
    DigYield got = TerrainTool_DigYield(p, centre, r, hit.local, softOnly);
    // (#883) Mining's perks: more ore, more stone of the rock's own kind
    TerrainTool_ScaleYield(got, SkillStat("ore_yield"), SkillStat("stone_yield"));
    for (auto& kv : got.items) inventory.pickUpFractional(kv.first, kv.second); // (#5637)
    if (gSkillEvent) { // (#883) XP: the stroke's kind, and a gem
        gSkillEvent(got.ore ? "ore_stroke" : rockHit && !softOnly ? "rock_stroke" : "soil_stroke", 1.0, hit.local);
        if (got.gem) gSkillEvent("gem", 1.0, hit.local);
    }
    if (got.gem && inventory.wanted(got.gem, 1) > 0.0) { inventory.pickUp(got.gem, 1); Toast(TextFormat("+1 %s!", got.gem)); }
    if (got.seed && inventory.wanted(got.seed, 1) > 0.0) { inventory.pickUp(got.seed, 1); Toast(TextFormat("+1 %s from the grass", got.seed)); }
    TerrainEdit e{};
    e.center = centre;
    e.radius = r;
    e.carve = true;
    e.softOnly = softOnly;
    StrokeParticles(p, hit.local, hit.material, true);
    ApplyTerrainEdit(p, e, EditCause::Player);
    if (got.ore) CheckOreVein(p, hit.local); // a stroke that took ore: the vein may be nearly done (#207)
    Audio_Play(Sfx::Dig, 0.5f, 0.85f + 0.3f * (float)GetRandomValue(0, 100) / 100.0f);
    ++terrainTool.swings;
    return true;
}

// (#1089, user 2026-11-20) The dig / fill preview: the terrain shader draws where the sphere that will be carved or filled
// cuts the ground (a line on the real surface, over bumps, ledges and cave walls, and a faint tint inside), from this hint
// set every update. Not while terraforming (its wire sphere), aiming at a plant, or with the camera in the sphere.
// RAYLIBGAME_DIG_PREVIEW=ring: the old outline ring (#533 / #705) and fill wire sphere instead.
static bool RingPreview() { static const bool ring = getenv("RAYLIBGAME_DIG_PREVIEW") && strcmp(getenv("RAYLIBGAME_DIG_PREVIEW"), "ring") == 0; return ring; }
static void SetToolSphere(const Scene& world) {
    gToolSphere.body = nullptr;
    if (RingPreview() || !hasHit || hasPlant || terrainTool.terraform || !hit.planetoid) return;
    Planetoid& p = *hit.planetoid;
    if (terrainTool.sphereFill && FillerMaterial(terrainTool.heldTool) >= 0 && !digging) {
        const float r = terrainTool.fillRadius / p.scale;
        const Vector3 c = FillCentre(p, r);
        if (Vector3Distance(p.toWorld(c), world.camera.position) < terrainTool.fillRadius * 1.05f) return;
        gToolSphere = { &p, c, terrainTool.fillRadius, adding ? Color{ 120, 255, 160, 210 } : Color{ 120, 220, 255, 200 }, GetTime() };
        return;
    }
    // (#1085, the user: the hoe's preview showed the dig's size, not what it tills) A hoe on tillable ground shows its till: the
    // brush TerrainTool_Stroke tills, centred on the aimed ground (its mouth on the surface is the patch).
    if (tool.type == ToolType::Hoe && terrainTool.till && IsTillable(hit.material) && !digging) {
        const float tr = TillRadius(tool);
        gToolSphere = { &p, hit.local, tr, Color{ 150, 110, 60, 220 }, GetTime() };
        return;
    }
    const float R = MiningRadius();
    const Vector3 c = DigCentre(R);
    if (Vector3Distance(p.toWorld(c), world.camera.position) < R * 1.05f) return;
    gToolSphere = { &p, c, R, !rule.can ? Color{ 255, 80, 60, 220 } : digging ? Color{ 255, 220, 120, 220 } : Color{ 120, 220, 255, 200 }, GetTime() };
}

void TerrainTool_Draw3D() {
    if (!hasHit || hasPlant) return;
    if (terrainTool.terraform) {
        if (hit.distance < terrainTool.brushRadius * 1.1f) return; // don't engulf the camera
        const Color c = digging ? RED : adding ? GREEN : Fade(WHITE, 0.6f);
        DrawSphereWires(hit.point, terrainTool.brushRadius, 8, 12, c);
        return;
    }
    if (!RingPreview()) return; // (#1089) the terrain shader draws the preview
    if (terrainTool.sphereFill && FillerMaterial(terrainTool.heldTool) >= 0 && !digging) { // #228: the sphere it will add
        Planetoid& p = *hit.planetoid;
        const float r = terrainTool.fillRadius / p.scale;
        const Vector3 c = p.toWorld(FillCentre(p, r));
        if (Vector3Distance(c, hit.point) + 0.3f > hit.distance && hit.distance < terrainTool.fillRadius * 1.2f) return; // round the camera
        DrawSphereWires(c, terrainTool.fillRadius, 8, 14, Fade(adding ? Color{ 120, 255, 160, 255 } : Color{ 120, 220, 255, 255 }, 0.8f));
        return;
    }
    // The dig's sphere as the camera sees it (#533): its outline, the ring where the view grazes the sphere that will be
    // carved (DigCentre: half a radius into the ground). Where the ground hides the ring it is drawn faint, so the ring
    // shows the whole 3D volume; where it is in the open it is drawn bright (depth-tested).
    Planetoid& p = *hit.planetoid;
    const float R = MiningRadius();
    const bool aimed = Vector3LengthSqr(aimLocal) > 0.5f;
    const Vector3 view = aimed ? p.dirToWorld(Vector3Normalize(aimLocal)) : Vector3Negate(Vector3Normalize(hit.normal));
    const Vector3 centre = Vector3Add(hit.point, Vector3Scale(view, kDigSink * R)); // DigCentre in render space (no 60 km floats)
    const Vector3 eye = Vector3Subtract(hit.point, Vector3Scale(view, hit.distance));
    const Vector3 toC = Vector3Subtract(centre, eye);
    const float d = Vector3Length(toC);
    if (d <= R * 1.05f) return; // the camera is in it: no outline to draw
    const Vector3 w = Vector3Scale(toC, 1.0f / d);
    const Vector3 ringC = Vector3Subtract(centre, Vector3Scale(w, R * R / d)); // the silhouette circle's centre and radius
    const float rho = R * sqrtf(1.0f - (R * R) / (d * d));
    Vector3 u = Vector3CrossProduct(w, fabsf(w.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 });
    u = Vector3Normalize(u);
    const Vector3 v = Vector3CrossProduct(w, u);
    const Color c = !rule.can ? Color{ 255, 80, 60, 255 } : digging ? Color{ 255, 220, 120, 255 } : Color{ 120, 220, 255, 255 };
    constexpr int kSeg = 48;
    auto at = [&](int k) { const float a = 2.0f * PI * k / kSeg; return Vector3Add(ringC, Vector3Add(Vector3Scale(u, cosf(a) * rho), Vector3Scale(v, sinf(a) * rho))); };
    rlDrawRenderBatchActive();
    rlDisableDepthTest(); // behind the ground: faint
    for (int k = 0; k < kSeg; ++k) DrawLine3D(at(k), at(k + 1), Fade(c, 0.35f));
    rlDrawRenderBatchActive();
    rlEnableDepthTest(); // in the open: bright
    for (int k = 0; k < kSeg; ++k) DrawLine3D(at(k), at(k + 1), Fade(c, 0.95f));
    rlDrawRenderBatchActive();
}

void TerrainTool_DrawHUD() {
    const int y = GetScreenHeight() - 60; // hints and toast below use it whether or not the aim is hidden
    if (!gHideAim) { // (#6474) crosshair and aim text only; hints and toast below stay visible
    const int cx = GetScreenWidth() / 2, cy = GetScreenHeight() / 2;
    DrawLine(cx - 8, cy, cx + 8, cy, RAYWHITE);
    DrawLine(cx, cy - 8, cx, cy + 8, RAYWHITE);

    const std::string held = tool.type == ToolType::Hands ? std::string("hands") : std::string(ToolTierName(tool.tier)) + " " + ToolTypeName(tool.type);
    const float hs = gHudScale; // (#891) the crosshair's text at the interface scale
    const int fsL = (int)(20 * hs), fsS = (int)(18 * hs), ox = cx + (int)(14 * hs), oy1 = cy + (int)(10 * hs), oy2 = cy + (int)(34 * hs), oy3 = cy + (int)(58 * hs);
    if (hasPlant) {
        const Plant& p = plantHit.plant;
        std::string what = p.tree() ? "tree" : p.stone() ? "stones" : "bush";
        if (p.tree()) { // (#528, the user) its size class (#274) and species: "large oak"
            static const char* kSize[] = { "small", "medium", "large", "giant" };
            std::string species = WoodSpeciesInfo(SpeciesOfVariant(p.variant)).name;
            for (char& ch : species) ch = (char)tolower((unsigned char)ch);
            what = std::string(kSize[std::clamp(SizeClassOfVariant(p.variant), 0, 3)]) + " " + species;
        } else { // (#1995 phase 3) the small flora's size class
            static const char* kStone[] = { "pebbles", "stones", "rock", "boulder" }, *kBush[] = { "small bush", "bush", "large bush", "thicket" };
            const int cls = std::max(0, std::min(p.smallClass(), 3));
            what = (p.stone() ? kStone : kBush)[cls];
        }
        const bool breaks = p.stone() && p.smallClass() >= kBoulderClass;
        DrawText(TextFormat("%s  %.1f m   LMB %s (%s)", what.c_str(), plantHit.distance, p.tree() ? "chop" : breaks ? "break" : p.stone() ? "pick up" : "harvest", held.c_str()), ox, oy1, fsL, RAYWHITE);
        if (chopId == p.id && chopWork > 0.0f) {
            const float f = std::min(chopWork, 1.0f);
            DrawRectangle(ox, oy2, (int)(120 * hs), (int)(6 * hs), Fade(BLACK, 0.5f));
            DrawRectangle(ox, oy2, (int)(120 * hs * f), (int)(6 * hs), ORANGE);
        }
    } else if (hasHit) {
        const char* name = hit.material == VoxelMaterial::Regolith && HasSoil(*hit.planetoid) ? "dirt" : VoxelMaterialName(hit.material);
        if (terrainTool.terraform)
            DrawText(TextFormat("%s  %.1f m   brush %.1f (debug terraform)", name, hit.distance, terrainTool.brushRadius), ox, oy1, fsL, RAYWHITE);
        else {
            DrawText(TextFormat("%s  %.1f m   %s", hit.material == VoxelMaterial::Ore ? hitItem.c_str() : name, hit.distance, held.c_str()), ox, oy1, fsL, RAYWHITE);
            if (!rule.can) DrawText(rule.why.c_str(), ox, oy2, fsS, Color{ 255, 120, 90, 255 });
            if (FillerMaterial(terrainTool.heldTool) >= 0) { // #228: the fill mode, and what a sphere here costs
                if (terrainTool.sphereFill) {
                    Planetoid& p = *hit.planetoid;
                    const float r = terrainTool.fillRadius / p.scale;
                    static double costAt = -1.0; static float cost = 0.0f;
                    if (GetTime() - costAt > 0.2) { costAt = GetTime(); cost = FillCost(p, FillCentre(p, r), r, 2); } // an estimate (the stroke counts exactly)
                    DrawText(TextFormat("sphere fill %.2f m: %.1f %s (have %.1f)   Ctrl+wheel: shape", terrainTool.fillRadius, cost, terrainTool.heldTool.c_str(), inventory.amount(terrainTool.heldTool)),
                             ox, oy3, fsS, Color{ 140, 230, 255, 255 });
                } else DrawText("fill shape: soft blob   Ctrl+wheel: shape", ox, oy3, fsS, Fade(RAYWHITE, 0.6f));
            }
        }
    }
    } // !gHideAim
    // The key hints (#827): the game draws them (its bindings, the interface size, faded after the first hours); a bare
    // engine use falls back to the fixed line.
    if (gKeyHintsHook) gKeyHintsHook(10, y + 30);
    else DrawText(TextFormat("%s  G build  1-0 hotbar  Tab inventory  T telescope  L lamp%s  F5 save  F1 debug",
                             terrainTool.terraform ? "LMB dig  RMB fill  Ctrl+wheel brush" : "LMB mine/chop  RMB place soil",
                             terrainTool.creative ? "  F fly" : ""), // fly is creative only (#531)
                  10, y + 30, 20, Fade(RAYWHITE, 0.7f));
    if (GetTime() < toastUntil) DrawText(toast.c_str(), 10, y, 20, YELLOW);
}

bool TerrainTool_Chop() { tool = HeldTool(); return Chop(); }

int TerrainTool_HitsToFell(const Plant& p, const ToolSpec& t) {
    if (p.stone() && p.smallClass() >= kBoulderClass) return 6; // (#1995 phase 3) a boulder takes a few blows to break (GUESS)
    if (!p.tree()) return 1;
    return std::max(1, (int)lroundf((4.0f + 9.0f * p.trunkVolume()) * ChopFactor(t))); // the trunk's volume (#274, user 2026-11-15): a giant oak ~190 stone-axe hits (~1 min), a medium tree 10-25, a sapling ~5; better axes proportionally faster
}

void TerrainTool_ScalePlantDrops(PlantDrops& d, const Plant& p, const std::function<float(const char*)>& stat) {
    for (auto& [item, n] : d.items) {
        const char* name = p.tree() ? (item != "rubber" ? "log_yield" : nullptr) : p.stone() ? "stone_find" : item == "fibre" ? "fibre_yield" : nullptr;
        if (name) n = SkillScaled(n, name, stat);
    }
}
PlantDrops TerrainTool_PlantDrops(const Planetoid& body, const Plant& p) {
    PlantDrops d;
    auto add = [&](const char* item, int n) { d.items.push_back({ item, n }); };
    // The biome it grew in (Plan 5 B resources): desert scrub is cactus, jungle trees give rubber; (#2012) so does a
    // share of the trees in variants with a `rubber` percent (biomes.txt: old growth, mangrove, acacia).
    Biome biome = Biome::Forest;
    int rubberPercent = 0;
    if (const auto* pf = dynamic_cast<const PlanetField*>(body.field.get())) {
        const float r = Vector3Length(p.base);
        if (r > 1.0f) {
            const Vector3 dir = Vector3Scale(p.base, 1.0f / r);
            biome = pf->biomeAt(dir, r - pf->radius);
            if (p.tree()) {
                const int v = pf->variantAt(dir, r - pf->radius);
                const auto& defs = BiomeVariants().defs;
                if (v >= 0 && v < (int)defs.size()) rubberPercent = defs[v].rubber;
            }
        }
    }
    if (!p.tree() && !p.stone() && (biome == Biome::Desert || biome == Biome::Badlands) && itemDB.find("cactus")) {
        add("cactus", 2); d.toast = "+2 cactus";
        return d;
    }
    if (p.tree()) {
        const bool rubber = (biome == Biome::Jungle || BiomeVariants_RubberRoll(rubberPercent, p.id)) && itemDB.find("rubber");
        if (rubber) add("rubber", 1);
        // Logs of its species (saw them into planks: recipes take any planks).
        const WoodSpeciesDef& sp = WoodSpeciesInfo(SpeciesOfVariant(p.variant));
        const int logs = std::clamp((int)lroundf(3.0f * p.chopSize()), 1, 48); // the trunk (#274): 3-5 from a medium tree, ~26 from a giant
        d.items.push_back({ sp.log, logs });
        const ItemDef* logDef = itemDB.find(sp.log); // (#1995 phase 2) the new species drop existing logs: name the item
        const bool sapling = itemDB.find("sapling") != nullptr; // (#4325) every felled wild tree gives one sapling to plant
        if (sapling) add("sapling", 1);
        d.toast = TextFormat("+%d %s%s%s%s", logs, logDef ? logDef->name.c_str() : sp.log.c_str(), logs > 1 && logDef ? "s" : "", rubber ? "  +1 rubber" : "", sapling ? "  +1 sapling" : "");
        d.sound = 1;
    } else if (p.stone()) {
        // A stone or two picked up off the ground; by size class (#1995 phase 3, GUESS): pebbles 1, a rock 3, a boulder 6.
        static const int kStones[4] = { 1, 1, 3, 6 };
        const int n = kStones[std::clamp(p.smallClass(), 0, 3)] + (int)((p.id >> 3) & 1);
        add("stone", n); d.toast = TextFormat("+%d stone", n); d.sound = 2;
    } else {
        static const int kFibre[4] = { 1, 2, 3, 5 }; // by size class (#1995 phase 3, GUESS): a thicket gives the most
        const int fibre = kFibre[std::clamp(p.smallClass(), 0, 3)];
        add("fibre", fibre);
        const bool berries = (p.id & 1) == 0;
        if (berries) add("berries", 1);
        // Seeds for farming: one of grain, roots or flax from half the bushes.
        static const char* seeds[3] = { "grain_seeds", "root_seeds", "flax_seeds" };
        const char* seed = ((p.id >> 1) & 1) == 0 ? seeds[(p.id >> 2) % 3] : nullptr;
        if (seed && !itemDB.find(seed)) seed = nullptr;
        if (seed) add(seed, 1);
        // (#1374) Bitterroot, the poison cure: under one bush in 4, one in 2 in wet country (swamp, jungle).
        const bool wet = biome == Biome::Swamp || biome == Biome::Jungle;
        const bool root = ((p.id >> 5) & (wet ? 1u : 3u)) == 0 && itemDB.find("bitterroot");
        if (root) add("bitterroot", 1);
        d.toast = TextFormat("+%d fibre%s%s%s", fibre, berries ? "  +1 berries" : "", seed ? "  +1 seeds" : "", root ? "  +1 bitterroot" : "");
    }
    return d;
}

void TerrainTool_PlantRemoved(Planetoid& body, uint64_t id, double when, bool mine) {
    if (!body.trees) return;
    Plant p;
    const bool standing = body.trees->findPlant(id, p);
    if (standing && !mine && !p.stone()) { // another player's: it comes down here too (a burst of leaves)
        ParticleBurst leaves;
        leaves.kind = ParticleKind::Debris; leaves.color = { 60, 105, 40, 255 };
        leaves.count = p.tree() ? 40 : 14; leaves.size = 0.09f; leaves.life = 2.5f; leaves.speed = 2.0f; leaves.spread = 1.0f;
        Particles_Emit(body, Vector3Add(p.base, Vector3Scale(p.up, p.height * (p.tree() ? 0.8f : 0.5f))), leaves);
    }
    if (mine && standing) ShowDrops(TerrainTool_PlantDrops(body, p)); // (the items themselves came as inventory deltas)
    if (id == pendingFell) pendingFell = 0;
    body.trees->remove(id, when);
}
bool TerrainTool_PlantSaplingFor(Inventory& inv, Planetoid& body, Vector3 local, std::string* why) {
    auto refuse = [&](const char* m) { if (why) *why = m; return false; };
    if (gNetRole == NetRole::Client) return refuse("Only the host can plant trees for now");
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf || !body.trees || !body.edits) return refuse("Nothing grows here");
    if (inv.count("sapling") <= 0) return refuse("No sapling");
    const float len = Vector3Length(local);
    if (len < 1.0f) return refuse("Can't plant there");
    const Vector3 up = Vector3Scale(local, 1.0f / len);
    const VoxelMaterial m = body.materialAt(Vector3Subtract(local, Vector3Scale(up, 0.3f)));
    if (m != VoxelMaterial::Grass && m != VoxelMaterial::Regolith) return refuse("Saplings need soil: grass or dirt");
    uint64_t id = 0; Vector3 ground{};
    if (!PlantedLocate(*pf, *body.edits, local, id, ground) || Vector3Distance(ground, local) > 1.5f) return refuse("Can't plant there");
    std::vector<Plant> near;
    body.trees->plantsNear(ground, 3.0f, near);
    if (!near.empty() || PlantedNearStored(body.netId, ground, pf->radius, 3.0f)) return refuse("Too close to another plant");
    // The species: one of the wild trees around, so the local mix (a dominant species, two others) decides.
    std::vector<Plant> wood;
    body.trees->plantsNear(ground, 40.0f, wood);
    wood.erase(std::remove_if(wood.begin(), wood.end(), [](const Plant& p) { return !p.tree() || IsPlantedId(p.id); }), wood.end());
    const WoodSpecies sp = wood.empty() ? WoodSpecies::Oak : SpeciesOfVariant(wood[GameRng_Int(0, (int)wood.size() - 1)].variant);
    PlantedTree rec; rec.id = id; rec.variant = (int)sp * kTreeClasses + 1; rec.plantedAt = WorldTime(); // medium class when grown
    if (!gTreePlants.Add(body.netId, rec)) return refuse("A tree is already growing there");
    if (!inv.remove("sapling", 1)) { gTreePlants.Remove(body.netId, id); return refuse("No sapling"); }
    return true;
}
float TerrainTool_ChopProgress() { return hasPlant && chopId == plantHit.plant.id ? std::min(chopWork, 1.0f) : 0.0f; }
bool TerrainTool_AimingPlant(uint64_t* id) {
    if (hasPlant && id) *id = plantHit.plant.id;
    return hasPlant;
}
bool TerrainTool_AimedGround(Planetoid** body, Vector3* local) {
    if (!hasHit || !hit.planetoid) return false;
    if (body) *body = hit.planetoid;
    if (local) *local = hit.local;
    return true;
}

// Scripted gathering (tests): dig at a body-local point with the held tool's rules (one item of
// whatever is there per call, if the tool can dig it), and chop / harvest the nearest plant.
bool TerrainTool_DigAt(Planetoid& p, Vector3 local) {
    if (!p.field->editable(local)) return false;
    const float base = p.field->baseDensity(local);
    if (base < ISO_LEVEL) return false; // air
    const VoxelMaterial m = p.field->material(local, base);
    const char* item = ItemAt(p, local, m);
    if (!terrainTool.terraform && !DigRuleFor(HeldTool(), m, item).can) return false;
    if (const float y = m == VoxelMaterial::Ore ? Ores_YieldOfItem(item) : 1.0f; y < 1.0f) inventory.pickUpFractional(item, y); // (#1474) gems
    else inventory.pickUp(item, 1);
    if (strcmp(item, "dirt") == 0) inventory.pickUpFractional("gravel", 0.2f); // stones in the soil
    const bool stratum = m >= VoxelMaterial::Granite && m <= VoxelMaterial::Marble; // #587: the item is its rock already
    if (strcmp(item, "stone") == 0 && !stratum) if (const auto* pfk = dynamic_cast<const PlanetField*>(p.field.get())) { // its kind of stone
        const char* k = pfk->stoneKind(local);
        if (strcmp(k, "stone") != 0) inventory.pickUpFractional(k, 0.4f);
    }
    ApplyTerrainEdit(p, TerrainEdit{ local, 1.2f, -0.6f }, EditCause::Test);
    return true;
}

bool TerrainTool_HarvestNearest(Planetoid& p, Vector3 local, bool tree, bool stone) {
    if (!p.trees) return false;
    Plant plant;
    // Trees: the smallest class first (#532: seed 42's new start has giant trees nearest, ~200 hits each since #274),
    // then any; within 400 m, then wider (loaded tree tiles only).
    bool found = false;
    for (int cls : { tree ? 0 : -1, -1 }) {
        for (float r : { 400.0f, 1200.0f, 3000.0f }) if ((found = p.trees->nearestPlant(local, r, tree, plant, stone, cls))) break;
        if (found) break;
    }
    if (!found) return false;
    tool = HeldTool();
    hasPlant = true;
    plantBody = &p;
    plantHit.plant = plant;
    plantHit.distance = 1.0f;
    for (int i = 0; i < 600; ++i) if (Chop()) return true; // a giant takes ~200 hits with an axe, more bare-handed
    return false;
}

bool TerrainTool_IsFiller(const std::string& item) { return FillerMaterial(item) >= 0; }

float TerrainTool_Cooldown() {
    const double left = nextStrokeAt - SimTime();
    return left <= 0.0 ? 0.0f : std::min(1.0f, (float)(left / std::max(strokeLength, 0.01f)));
}

bool TerrainTool_LastHit(Planetoid*& body, Vector3& local, Vector3& normalWorld) {
    if (!hasHit || !hit.planetoid) return false;
    body = hit.planetoid; local = hit.local; normalWorld = hit.normal;
    return true;
}

bool TerrainTool_TestFill() {
    // --test-fill (#228): a 1 m sphere of dirt on the aimed ground: it costs exactly the air it fills (2 a m^3), leaves no
    // air inside, and has a sharp edge (air 0.35 m outside it, solid 0.2 m inside).
    if (!hasHit || !hit.planetoid) { printf("bench: fill: nothing aimed at -> FAIL\n"); return false; }
    Planetoid& p = *hit.planetoid;
    terrainTool.heldTool = "dirt";
    inventory.add("dirt", 30);
    terrainTool.sphereFill = true;
    terrainTool.fillRadius = 1.0f;
    const float r = 1.0f / p.scale;
    const Vector3 c = FillCentre(p, r);
    const Vector3 n = Vector3Normalize(Vector3Subtract(c, hit.local));
    const float cost = FillCost(p, c, r);
    const double before = inventory.amount("dirt");
    const bool stroke = TerrainTool_Stroke(false);
    const double paid = before - inventory.amount("dirt");
    const float left = FillCost(p, c, r);
    const bool edge = p.densityAt(Vector3Add(c, Vector3Scale(n, r + 0.35f))) < ISO_LEVEL;
    const bool inside = p.densityAt(Vector3Add(c, Vector3Scale(n, r - 0.2f))) >= ISO_LEVEL;
    const bool ok = stroke && fabs(paid - cost) < 0.02 && cost > 0.5f && cost < 8.5f && left < 0.05f && edge && inside;
    printf("bench: fill: a 1 m sphere of dirt cost %.2f (paid %.2f; a whole sphere would be 8.38), air left inside %.2f, sharp edge %d, solid inside %d -> %s\n",
           cost, paid, left, (int)edge, (int)inside, ok ? "PASS" : "FAIL");
    terrainTool.sphereFill = false;
    return ok;
}

bool TerrainTool_TestFillOffHand() {
    // (#836) A tool in hand, gravel in the off hand, stone carried (stone comes first in the carried order): RMB places
    // the off hand's gravel, and the stone is not touched.
    if (!hasHit || !hit.planetoid) { printf("bench: fill (off hand): nothing aimed at -> FAIL\n"); return false; }
    terrainTool.heldTool = "stone_pickaxe";
    if (inventory.count("stone_pickaxe") <= 0) inventory.add("stone_pickaxe", 1);
    inventory.add("stone", 5);
    inventory.grid()[Inventory::kOffHand] = InvSlot{ "gravel", 1000 };
    const int gravel0 = inventory.count("gravel"), stone0 = inventory.count("stone");
    const bool stroke = TerrainTool_Stroke(false);
    const int gravelUsed = gravel0 - inventory.count("gravel"), stoneUsed = stone0 - inventory.count("stone");
    const bool ok = stroke && gravelUsed == 1 && stoneUsed == 0;
    printf("bench: fill (off hand, #836): a pickaxe in hand, gravel in the off hand: placed %d, gravel used %d, stone used %d -> %s\n",
           (int)stroke, gravelUsed, stoneUsed, ok ? "PASS" : "FAIL");
    terrainTool.heldTool.clear();
    return ok;
}

int64_t TerrainTool_OwedWaterUm() {
    int64_t um = (int64_t)gOwedPours.size() * factorywater::kUmPerM3;
    for (const OwedWater& w : gOwedWater) um += w.um;
    return um;
}

// The world is going (#902): the last hit and the plant under the crosshair point into its bodies - drawing goes on while the
// next world loads, and TerrainTool_Draw3D drew the old hit on a freed planet.
void TerrainTool_ForgetWorld() {
    hit = TerrainHit{}; hasHit = false; digging = adding = false; gToolSphere = ToolSphereHint{}; // (#1089: never a freed body)
    hasPlant = false; plantHit = PlantHit{}; plantBody = nullptr; chopId = 0; chopWork = 0.0f;
    gBucketWait = {};
    gOwedPours.clear();
    gOwedWater.clear();
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"
#include "saveversion.h"
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <thread>

TEST(PlantedFault, TerrainYieldHalfHalvesScaleYield) {
    DigYield g; g.items["gravel"] = 2.0f;
    TerrainTool_ScaleYield(g, 1.0f, 1.0f);
    EXPECT_FLOAT_EQ(g.items["gravel"], 2.0f);
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_PLANT", "terrain-yield-half");
#else
    ASSERT_EQ(setenv("RAYLIBGAME_PLANT", "terrain-yield-half", 1), 0);
#endif
    DigYield h; h.items["gravel"] = 2.0f;
    TerrainTool_ScaleYield(h, 1.0f, 1.0f);
    EXPECT_FLOAT_EQ(h.items["gravel"], 1.0f);
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_PLANT", "");
#else
    unsetenv("RAYLIBGAME_PLANT");
#endif
    TerrainTool_ScaleYield(g, 1.0f, 1.0f);
    EXPECT_FLOAT_EQ(g.items["gravel"], 2.0f); // after the plant is removed the stroke pays in full again
}

TEST(PlantDrops, FelledWildTreeDropsExactlyOneSapling) {
    UnitTest::EnsureItemDB(); // loads resources/data/items.txt; run from the repo root
    Planetoid body("sapling-drop", DVec3(0, 0, 0), std::make_shared<EmptyField>(1.0f), 1.0f);
    Plant p{};
    p.id = 7; p.base = { 0, 0, 0 }; p.up = { 0, 1, 0 };
    p.height = 5.2f; p.radius = 0.3f; p.scale = 1.0f; p.variant = 1; // medium oak: a tree, volume 1, 3 logs
    int saplings = 0, logs = 0;
    for (const auto& [item, n] : TerrainTool_PlantDrops(body, p).items) {
        if (item == "sapling") saplings += n; else logs += n;
    }
    EXPECT_EQ(saplings, 1);
    EXPECT_EQ(logs, 3); // the log drop is unchanged
}

namespace {
    int64_t gFakeBucket = 0, gFakePoured = 0; // what the window answers, and what it took back
    bool gFakeAway = false;
    int64_t BucketFakePour(const Planetoid&, Vector3, int64_t um, uint64_t) {
        if (gFakeAway) return factorywater::kNotS0;
        gFakePoured += um;
        return um;
    }
    int64_t BucketFakeAnswer(const Planetoid&, Vector3) { return gFakeBucket; }
    const factorywater::S0Side kBucketFake = { nullptr, BucketFakePour, nullptr, BucketFakeAnswer, BucketFakeAnswer };

    struct BucketRig {
        Planetoid body{ "bucket", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 7u, 20.0f };
        BucketRig() {
            TerrainTool_ForgetWorld();
            inventory.clear();
            factorywater::SetS0Side(&kBucketFake);
            gFakeBucket = factorywater::kPending;
            gFakePoured = 0;
            gFakeAway = false;
        }
        ~BucketRig() {
            factorywater::SetS0Side(nullptr);
            TerrainTool_ForgetWorld();
            inventory.clear();
        }
    };
}

TEST(S0Bucket, ARefusedPourAfterTheBucketMovedMakesNoWater) { // (#4176)
    BucketRig rig;
    gBucketWait = { true, false, false, rig.body.id, {} }; // the pour is pending and the empty bucket has been put away
    PollBucket();
    gFakeBucket = 0; // refused
    PollBucket();
    PollBucket();
    EXPECT_EQ(inventory.count("water_bucket"), 0) << "no bucket to put it in";
    inventory.add("bucket", 1);
    PollBucket();
    PollBucket();
    EXPECT_EQ(inventory.count("water_bucket"), 1);
    EXPECT_EQ(inventory.count("bucket"), 0);
}

TEST(S0Bucket, ACancelledScoopWaitsUntilTheWindowTakesItsWaterBack) { // (#4176)
    BucketRig rig;
    gBucketWait = { true, true, false, rig.body.id, {} }; // no bucket any more
    gFakeBucket = factorywater::kUmPerM3;
    gFakeAway = true; // the player left the window
    PollBucket();
    PollBucket();
    EXPECT_EQ(gFakePoured, 0);
    gFakeAway = false;
    PollBucket();
    PollBucket();
    EXPECT_EQ(gFakePoured, factorywater::kUmPerM3);
    EXPECT_EQ(inventory.count("water_bucket"), 0);
}

namespace {
    // (#5947) a real window: a lake, 2 m of water over the middle of a flat region
    constexpr float kOwedR = 60000.0f;
    struct OwedLake : s0sites::ColumnSource {
        void chunk(int cx, int cy, s0sites::Column* out) const override {
            for (int j = 0; j < s0sites::kChunk; ++j)
                for (int i = 0; i < s0sites::kChunk; ++i) {
                    const int x = cx * s0sites::kChunk + i - 256, y = cy * s0sites::kChunk + j - 256;
                    const bool lake = x >= -10 && x < 10 && y >= -10 && y < 10;
                    s0sites::Column c;
                    c.bedUm = lake ? 2000000 : 5000000;
                    c.depthUm = lake ? 2000000 : 0;
                    out[j * s0sites::kChunk + i] = c;
                }
        }
    };
    s0world::World* gOwedWorld = nullptr;
    int64_t OwedPour(const Planetoid& b, Vector3 at, int64_t um, uint64_t who) { return gOwedWorld->Pour(b, at, um, who); }
    int64_t OwedScoop(const Planetoid& b, Vector3 at) { return gOwedWorld->Scoop(b, at, factorywater::kBucketReachM, factorywater::kUmPerM3, 1); }
    int64_t OwedTip(const Planetoid& b, Vector3 at) { return gOwedWorld->Tip(b, at, factorywater::kUmPerM3, 1); }
    const factorywater::S0Side kOwedSide = { nullptr, OwedPour, nullptr, OwedScoop, OwedTip };

    struct OwedRig {
        Planetoid body{ "owed", DVec3{ 0, 0, 0 }, Vector3{ 0, 0, 0 }, 1.0f, 42u, kOwedR };
        const Vector3 player{ 0, kOwedR + 6.0f, 0 }, lake{ 0.5f, kOwedR + 4.5f, -0.5f };
        s0world::World world{ [](const Planetoid&, const s0world::Anchor&) -> s0world::Job {
            return [](s0world::Region& r, std::string&) {
                r.source = std::make_shared<OwedLake>();
                r.cfg.regionNx = r.cfg.regionNy = 512;
                r.cfg.layers = 16;
                r.cfg.window = 64;
                r.cfg.moveAt = 16;
                r.floorRadius = kOwedR;
                return true;
            };
        } };
        OwedRig() {
            body.field = std::make_shared<PlanetField>(42u, kOwedR, false);
            TerrainTool_ForgetWorld();
            inventory.clear();
            gOwedWorld = &world;
            factorywater::SetS0Side(&kOwedSide);
            world.Step(body, player, 0.0);
        }
        ~OwedRig() {
            factorywater::SetS0Side(nullptr);
            gOwedWorld = nullptr;
            TerrainTool_ForgetWorld();
            inventory.clear();
        }
        void step() { world.Step(body, player, 0.03); world.Wait(); }
        int64_t saved() {
            int64_t um = 0;
            world.ForSave([&](uint64_t, s0sites::Site& site) { um += site.totalUm(); });
            return um;
        }
        // a scoop answered when there is no bucket left and no window to pour back into
        void oweAScoop() {
            gBucketWait = { true, true, false, body.id, lake };
            PollBucket();
            step();
            world.Leave();
            PollBucket();
            step(); // the player is back over the region
        }
    };
}

TEST(S0Bucket, ASaveTakesBackAnOwedScoop) { // (#5947)
    OwedRig rig;
    const int64_t had = rig.world.site()->totalUm();
    rig.oweAScoop();
    ASSERT_EQ(rig.world.site()->totalUm(), had - factorywater::kUmPerM3) << "the bucket code holds it";
    EXPECT_EQ(rig.saved(), had);
    EXPECT_EQ(rig.saved(), had) << "once";
    EXPECT_EQ(rig.world.heldUm(), 0);
    rig.step(); // nothing left to pour
    PollBucket();
    rig.step();
    EXPECT_EQ(rig.world.site()->totalUm(), had);
}

TEST(S0Bucket, AToppedUpScoopWithNoBucketOwesOnlyWhatWasThere) { // (#6427)
    OwedRig rig;
    factorywater::S0Side side{};
    side.pour = [](const Planetoid&, Vector3, int64_t, uint64_t) { return factorywater::kNotS0; }; // stays owed
    side.scoop = [](const Planetoid&, Vector3) { return factorywater::kUmPerM3; };
    side.dropTopUp = [] { return factorywater::kUmPerM3 * 3 / 10; };
    factorywater::SetS0Side(&side);
    gBucketWait = { true, true, false, rig.body.id, rig.lake };
    PollBucket();
    ASSERT_EQ(gOwedWater.size(), 1u);
    EXPECT_EQ(gOwedWater[0].um, factorywater::kUmPerM3 * 7 / 10);
}

TEST(S0Bucket, ASaveTakesBackARefusedPour) { // (#5947)
    OwedRig rig;
    const int64_t had = rig.world.site()->totalUm(), m3 = factorywater::kUmPerM3;
    rig.world.Pour(rig.body, rig.lake, 3000 * m3, 5); // fills the column: the tip is refused
    gBucketWait = { true, false, false, rig.body.id, rig.lake };
    PollBucket();
    rig.step();
    PollBucket(); // refused, no empty bucket to refill
    EXPECT_EQ(rig.saved(), had + 3001 * m3);
    EXPECT_EQ(rig.world.heldUm(), 0);
    inventory.add("bucket", 1);
    PollBucket();
    EXPECT_EQ(inventory.count("water_bucket"), 0) << "the water is in the save, not owed any more";
}

TEST(S0Bucket, AnUnloadForgetsWhatTheOldWorldOwed) { // (#5947)
    OwedRig rig;
    const int64_t had = rig.world.site()->totalUm();
    rig.oweAScoop();
    EXPECT_EQ(TerrainTool_OwedWaterUm(), factorywater::kUmPerM3);
    TerrainTool_ForgetWorld();
    EXPECT_EQ(TerrainTool_OwedWaterUm(), 0);
    EXPECT_EQ(rig.saved(), had - factorywater::kUmPerM3) << "not written into the next world's save";
}

TEST(S0Bucket, ALoadThatIsRefusedKeepsTheS0Water) { // (#5947) the session goes on: the window must not unload
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_WATER_S0", "1");
#else
    setenv("RAYLIBGAME_WATER_S0", "1", 1);
#endif
    OwedRig rig; // its body, player and lake; the water here is the game's own World
    factorywater::SetS0Side(nullptr);
    s0world::SetMaker([](const Planetoid&, const s0world::Anchor&) -> s0world::Job {
        return [](s0world::Region& r, std::string&) {
            r.source = std::make_shared<OwedLake>();
            r.cfg.regionNx = r.cfg.regionNy = 512;
            r.cfg.layers = 16;
            r.cfg.window = 64;
            r.cfg.moveAt = 16;
            r.floorRadius = kOwedR;
            return true;
        };
    });
    const auto until = std::chrono::steady_clock::now() + std::chrono::seconds(20);
    while ((!s0world::Active() || !s0world::Active()->view().now) && std::chrono::steady_clock::now() < until) {
        s0world::Frame(&rig.body, rig.player, 0.03);
        s0world::Wait();
        std::this_thread::yield();
    }
    const auto total = [] {
        int64_t um = 0;
        s0world::ForSave([&](uint64_t, s0sites::Site& site) { um += site.totalUm(); });
        return um;
    };
    const int64_t had = total();
    ASSERT_GT(had, 0);
    const std::string was = WorldSavePath();
    const auto bad = std::filesystem::temp_directory_path() / "s0owed_bad.sav";
    std::ofstream(bad) << "RAYLIBGAME_SAVE " << kSaveVersion << "\nbroken\n";
    SetWorldSavePath(bad.string().c_str());
    static Scene* const scene = new Scene(Scene::NoGpu{}); // never destroyed (scene.h)
    EXPECT_FALSE(LoadWorldSave(*scene));
    EXPECT_EQ(total(), had);
    SetWorldSavePath(was.c_str());
    std::filesystem::remove(bad);
    s0world::SetMaker(nullptr);
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_WATER_S0", "");
#else
    unsetenv("RAYLIBGAME_WATER_S0");
#endif
}

TEST(S0Bucket, ASaveFromAwayTakesBackAnOwedScoop) { // (#5947) the player left and did not come back
    OwedRig rig;
    const int64_t had = rig.world.site()->totalUm();
    gBucketWait = { true, true, false, rig.body.id, rig.lake };
    PollBucket();
    rig.step();
    rig.world.Leave();
    PollBucket();
    ASSERT_EQ(gOwedWater.size(), 1u);
    EXPECT_EQ(rig.saved(), had);
    EXPECT_TRUE(gOwedWater.empty());
}

TEST(S0Bucket, WaterNoRegionHasAColumnForStaysOwed) { // (#5947)
    OwedRig rig;
    EXPECT_FALSE(rig.world.GiveBack(rig.body.id + 1, rig.lake, 1)) << "another body";
    EXPECT_FALSE(rig.world.GiveBack(rig.body.id, { 0, -kOwedR, 0 }, 1)) << "the far side";
    EXPECT_FALSE(rig.world.GiveBack(rig.body.id, { 200.0f, kOwedR + 4.5f, 0 }, 1)) << "a column no window has seen";
    EXPECT_EQ(rig.world.heldUm(), 0);
}
#endif
