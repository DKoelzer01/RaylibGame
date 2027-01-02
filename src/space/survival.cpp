#include "survival.h"
#include "../engine/factory.h"
#include "uipalette.h"
#include "colourcues.h"
#include "magicdiscovery.h" // (#1250) the First Sight page is read like a consumable is used
#include "potions.h" // (#1254) drunk like a consumable; their effects on the suit's figures
#include "alchemy.h" // (#5294) PotionEffect, for the HUD cold test
#include "researchtab.h"
#include "research.h"
#include "net.h"
#include "gamerng.h"
#include "playerinput.h"
#include "suit.h"
#include "questtree.h"
#include "../engine/headless.h" // (#2358) a dedicated server never mirrors into a team
#include "teamquests.h" // (#2358) mirroring the host's own events into its team's book
#include "playerrecord.h" // Teams_Of, PlayerId_Local
#include "weather.h"
#include "rocket.h"
#include "structures.h" // (#1692) map_fragment
#include "station.h"
#include "inventory.h"
#include "player.h"
#include "ship.h"
#include "audio.h"
#include "playercues.h"
#include "music.h"
#include "particles.h"
#include "gameui.h"
#include "world.h"
#include "worldtypes.h"
#include <cstring>
#include <string>
#include "voxel.h"
#include "biomevariants.h"
#include "scene.h"
#include "combat.h"
#include "playersession.h"
#include "skills.h"
#include "terraintool.h"
#include "plots.h"
#include "menus.h" // (#575) settings.showVitals
#include <fstream>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>
#include "dungeontraps.h"
#include "cavegas.h"

// (survival: the local PlayerSession's, src/space/playersession.cpp, #313)
int worldDifficulty = 1;
float Difficulty_HungerScale() { return worldDifficulty == 0 ? 0.6f : worldDifficulty == 3 ? 0.8f : worldDifficulty == 2 ? 1.25f : 1.0f; }
float Difficulty_ThreatScale() { return worldDifficulty == 0 ? 0.0f : worldDifficulty == 3 ? 0.6f : worldDifficulty == 2 ? 1.5f : 1.0f; }
const char* Difficulty_Name(int d) { return d == 0 ? "Peaceful" : d == 3 ? "Easy" : d == 2 ? "Hard" : "Normal"; }
const char* Difficulty_Blurb(int d) {
    return d == 0 ? "No hostile creatures, slower hunger, extra food to start."
         : d == 3 ? "Hostiles appear but hit softer and react slowly; gentler hunger."
         : d == 2 ? "No Map to start, hungrier, fiercer nights and sharper creatures."
         : "The intended game.";
}
int Difficulty_MenuOrder(int slot) { static const int map[] = {0, 3, 1, 2}; return slot >= 0 && slot <= 3 ? map[slot] : 1; }
int Difficulty_MenuSlot(int d) { return d == 0 ? 0 : d == 3 ? 1 : d == 1 ? 2 : d == 2 ? 3 : 2; }

// ---------------------------------------------------------------------------------------------
// Food (resources/data/foods.txt: item | food | note) and the air temperature
// ---------------------------------------------------------------------------------------------

namespace {
    struct Food { float value = 0.0f; bool raw = false; bool cure = false; int shelfDays = 0; }; // cure (#1374): cures poison, eaten even when full
    std::unordered_map<std::string, Food> foods;
    bool foodsLoaded = false;

    void LoadFoods() {
        if (foodsLoaded) return;
        foodsLoaded = true;
        FILE* f = fopen("resources/data/foods.txt", "r");
        if (!f) return;
        char line[512];
        while (fgets(line, sizeof line, f)) {
            if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') continue;
            char id[64] = {}, flag[32] = {};
            float v = 0.0f;
            // "id | value | raw/cure | shelf days" (the third column optional; #3802: the fourth column is the shelf days)
            int days = 0;
            if (sscanf(line, " %63[^ |] | %f | %31[^ |\r\n] | %d", id, &v, flag, &days) >= 2) foods[id] = { v, strcmp(flag, "raw") == 0, strcmp(flag, "cure") == 0, days > 0 ? days : 0 };
        }
        fclose(f);
    }

    // The air temperature where the player stands (deg C), or NaN in vacuum (the suit regulates):
    // 32 at the equator falling to about -25 at the poles, 6.5 colder per km of height, +-7 between
    // noon and midnight, and underground drifting toward a cave's steady 12.
    Biome hereBiome = Biome::Count; // where the player stands, as of the last update (Count: none)
    int hereVariant = -1;           // ...its variant (BiomeVariants() id; -1 none)
    // (#337: for a given player - the local one, or a remote one a server simulates; only the local one sets the HUD's biome)
    float AirTemperature(Scene& world, const Player& player, const SurvivalState& survival, bool isLocal) {
        Planetoid* p = player.nearest;
        if (!p || !world.atmosphere.enabled) return NAN;
        const auto* pf = dynamic_cast<const PlanetField*>(p->field.get());
        if (!pf || pf->moon) return NAN;
        const Vector3 local = p->toLocalOf(player.position, world.renderOrigin);
        const float d = Vector3Length(local);
        if (d < 1.0f) return NAN;
        const Vector3 up = Vector3Scale(local, 1.0f / d);
        const float height = d - pf->radius;                  // above sea level
        if (height > survival.breathableAltitude) return NAN; // above the air: the suit regulates
        const float sun = Vector3DotProduct(Vector3Normalize(world.sunDirection), player.up); // -1 midnight .. 1 noon
        // The biome climate (Plan 5 B) at the ground here, colder with height above it; dry places swing
        // more between day and night (deserts: +-14 C, jungles and swamps: +-5).
        const float ground = pf->elevation(up);
        const PlanetField::Climate c = pf->climateAt(up, ground);
        if (isLocal) { // the variant (#1977) and its type
            hereVariant = pf->variantAt(up, ground);
            hereBiome = hereVariant >= 0 ? BiomeVariants().defs[hereVariant].type : pf->biomeAt(up, ground);
        }
        float t = c.temp - 6.5f * std::max(height - std::max(ground, 0.0f), 0.0f) / 1000.0f + (5.0f + 9.0f * (1.0f - c.moist)) * sun;
        const float depth = ground - height;                  // below the surface here
        if (depth > 3.0f) t += (12.0f - t) * std::min(1.0f, (depth - 3.0f) / 12.0f);
        // (#1591) A volcano's heat: warmer toward the vent (GUESS +25 C at it), and the lava crust underfoot is hot to stand
        // on (felt 60 C: the heat harm, ~1.25 health a second once the body has warmed; walkable, not instant death)
        const float vw = pf->volcanoWeight(Vector3Scale(up, pf->radius));
        if (vw > 0.0f) t += 25.0f * vw * vw;
        if (vw > 0.9f && p->materialAt(Vector3Subtract(local, Vector3Scale(up, 0.4f))) == VoxelMaterial::Lava) t = std::max(t, 60.0f);
        return t;
    }
}

const char* Survival_BiomeName() {
    if (hereBiome == Biome::Count) return "";
    // "Birch grove (Forest)": the variant, then its type (#1977; the user: variant names show in the UI).
    const char* v = BiomeVariantName(hereVariant);
    if (!v[0] || !strcmp(v, BiomeName(hereBiome))) return BiomeName(hereBiome);
    // A plain char buffer: a thread_local with a destructor breaks the w64devkit link (#2015, as #1802).
    static thread_local char label[96];
    snprintf(label, sizeof label, "%s (%s)", v, BiomeName(hereBiome));
    return label;
}

// (#1987) The parts the caption draws separately: the variant's own name ("" where Survival_BiomeName shows the
// type alone: off-planet, or the variant named after its type), and the type's name.
const char* Survival_VariantLabel() {
    if (hereBiome == Biome::Count) return "";
    const char* v = BiomeVariantName(hereVariant);
    return (!v[0] || !strcmp(v, BiomeName(hereBiome))) ? "" : v;
}
const char* Survival_BiomeTypeLabel() {
    return hereBiome == Biome::Count ? "" : BiomeName(hereBiome);
}

// (#1099) The felt temperature eases toward the air's (the sun angle, rain and the position jitter it frame to frame:
// the readout flickered between cold and fine at 5 C), and the band the readout shows changes only 1 C past each edge.
constexpr float kFeelSeconds = 4.0f;            // time constant of the body's temperature
constexpr float kColdBelow = 5.0f, kHotAbove = 35.0f, kBandHysteresis = 1.0f;
void Survival_FeelTemperature(SurvivalState& s, float air, float dt) {
    if (std::isnan(air)) { s.temperature = NAN; s.tempBand = 0; return; }
    s.temperature = std::isnan(s.temperature) ? air : s.temperature + (air - s.temperature) * (1.0f - expf(-std::max(0.0f, dt) / kFeelSeconds));
    const float T = s.temperature;
    if (s.tempBand < 0) { if (T > kColdBelow + kBandHysteresis) s.tempBand = T > kHotAbove + kBandHysteresis ? 1 : 0; }
    else if (s.tempBand > 0) { if (T < kHotAbove - kBandHysteresis) s.tempBand = T < kColdBelow - kBandHysteresis ? -1 : 0; }
    else if (T < kColdBelow - kBandHysteresis) s.tempBand = -1;
    else if (T > kHotAbove + kBandHysteresis) s.tempBand = 1;
}

// (#1472) Heat with depth: the bands, rates, damage and hot-air levels are the user's (2026-11-27).
constexpr float kHeatBand1Depth = 250.0f, kHeatBand2Depth = 500.0f; // m under the generated surface
constexpr float kHotAirLevel2 = 50.0f;                               // C
constexpr float kHeatFillOneShort = 100.0f / 180.0f, kHeatFillTwoShort = 100.0f / 30.0f, kHeatCool = 100.0f / 90.0f; // per s
int Survival_HeatLevel(float depth, float airC) {
    int level = depth >= kHeatBand2Depth ? 2 : depth >= kHeatBand1Depth ? 1 : 0;
    if (!std::isnan(airC)) level = std::max(level, airC > kHotAirLevel2 ? 2 : airC > kHotAbove ? 1 : 0); // (was: heat damage over 35 C)
    return level;
}
float Survival_HeatStep(float heat, int level, int rating, float dt) {
    const int shortBy = level - rating;
    const float rate = shortBy >= 2 ? kHeatFillTwoShort : shortBy == 1 ? kHeatFillOneShort : -kHeatCool;
    return std::clamp(heat + rate * std::max(0.0f, dt), 0.0f, 100.0f);
}
bool Survival_IsFood(const std::string& id) { LoadFoods(); return foods.count(id) > 0; }
float Survival_FoodValue(const std::string& id) { LoadFoods(); auto it = foods.find(id); return it == foods.end() ? 0.0f : it->second.value; }
int Survival_ShelfDays(const std::string& id) { LoadFoods(); auto it = foods.find(id); return it == foods.end() ? 0 : it->second.shelfDays; }
namespace { struct ShelfHook { ShelfHook() { gFoodShelfDays = &Survival_ShelfDays; } } gShelfHook; } // (#3802)

// Fall damage from the speed into the floor at touchdown (#263). On Terra (g 5.9): a 3 m drop is safe, 20 m takes
// ~79, 30 m ~108 (fatal); servo legs make ~6 m safe. A landing that would take 15 or less takes nothing (#536: minor
// falls are ignored), so on Terra about 5 m is safe.
bool Survival_OnLandingFor(SurvivalState& survival, const SuitStats& stats, float impactSpeed, bool local, const SkillState* skills, double* lastSoft) {
    const SkillState* sk = local ? &LocalSession().skills : skills;
    const float safe = (stats.servo ? 8.5f : 6.0f) * (sk ? (float)Skills_Stat(*sk, "fall_safe") : 1.0f); // servo legs soften landings; (#919) Athletics too
    constexpr float kGrace = 15.0f; // health points
    const float damage = (impactSpeed - safe) * 8.5f;
    // (#919) Athletics XP: a real drop (over 6 m/s: ~3 m on Terra) landed without harm, at most one every 10 s (no hopping).
    // Due: the local player's is paid here; a server's remote player's (lastSoft given, #3907) by the caller.
    static double localLastSoft = -1e9;
    double* last = local ? &localLastSoft : lastSoft;
    const bool soft = last && damage <= kGrace && impactSpeed > 6.0f && SimTime() - *last > 10.0;
    if (soft) *last = SimTime();
    if (soft && local && gSkillEvent) gSkillEvent("soft_landing", 1.0, Vector3{});
    if (damage <= kGrace || survival.dead || survival.invulnerable) return soft; // (#1561: creative)
    survival.health -= damage;
    survival.lastHarm = "fall";
    survival.lastFallSpeed = impactSpeed;
    survival.fallDamageTaken += damage;
    if (local) Audio_Play(Sfx::Error, 0.6f, 0.6f);
    return soft;
}
void Survival_OnLanding(float impactSpeed) { Survival_OnLandingFor(survival, Suit_Stats(), impactSpeed, true); }

void Survival_Respawn(Scene& world) { Survival_RespawnFor(world, survival, player, true); }
void Survival_RespawnFor(Scene& world, SurvivalState& survival, Player& player, bool local) {
    survival.oxygen = survival.health = 100.0f;
    // Power is kept as it was (#256): respawning used to refill it, and with it the jetpack (which recharges from it on
    // the ground). Whether the starting suit has power or a jetpack at all is #217.
    survival.food = std::max(survival.food, 60.0f);
    survival.sickUntil = 0.0f;
    survival.vacuumTime = 0.0f;
    survival.heat = 0.0f; survival.heatWarned = false; // (#1472)
    survival.dead = false;
    survival.status = StatusState{}; // death ends every effect: burn, poison, bleed, chill, frozen, shock
    player.flyMode = false; // otherwise the free-fly camera would put the player back where they died
    // Wake on your bed if it still stands (#800), else at the start, at rest with the ground there (spawnOn / placeAt set
    // the velocity to the surface's: nothing of the fall or flight that killed you carries over).
    Planetoid* bedBody = nullptr; Vector3 bedFeet{};
    if (survival.hasBed && Survival_BedSpawnFor(survival, bedBody, bedFeet)) {
        player.placeAt(world, *bedBody, bedFeet);
        player.impactSpeed = player.landingSpeed = 0.0f;
        if (local) GameUI_Toast("Respawned at your bed");
        return;
    }
    const bool lostBed = survival.hasBed;
    survival.hasBed = false; // gone or blocked: forgotten (set it again on a new bed)
    Planetoid* start = world.objects.empty() ? nullptr : dynamic_cast<Planetoid*>(world.objects[0].get());
    if (start) {
        const auto* pf = dynamic_cast<const PlanetField*>(start->field.get());
        player.spawnOn(world, *start, start->dirToWorld(pf ? pf->findSpawnDir(start->seed) : Vector3{ 0, 1, 0 }));
    } else {
        player.velocity = { 0, 0, 0 };
    }
    player.impactSpeed = player.landingSpeed = 0.0f; // a landing from before the death must not hurt the respawn
    if (local) GameUI_Toast(lostBed ? "Your bed is gone or blocked: respawned at the start" : "Respawned at the start");
}

// Beds (#800) ----------------------------------------------------------------------------------------------------------
bool Survival_SetBedFor(SurvivalState& survival, const Planetoid& body, const Plot& plot, int part, bool local) {
    if (part < 0 || part >= (int)plot.parts.size() || plot.parts[part].type != PartType::Bed) return false;
    const Int3 o = plot.parts[part].origin;
    const bool same = survival.hasBed && survival.bedBody == body.name && survival.bedPlot == plot.id
                   && survival.bedCell[0] == o.x && survival.bedCell[1] == o.y && survival.bedCell[2] == o.z;
    survival.hasBed = true;
    survival.bedBody = body.name;
    survival.bedPlot = plot.id;
    survival.bedCell[0] = o.x; survival.bedCell[1] = o.y; survival.bedCell[2] = o.z;
    if (local) {
        GameUI_Toast(same ? "This is already your bed" : "Spawn set: you will wake at this bed");
        if (!same) Audio_Play(Sfx::BedSet, 0.4f, 0.8f);
    }
    return true;
}

bool Survival_BedSpawnFor(const SurvivalState& survival, Planetoid*& body, Vector3& renderFeet) {
    if (!survival.hasBed) return false;
    body = nullptr;
    for (Planetoid* p : Planetoid::All()) if (p->name == survival.bedBody) { body = p; break; }
    if (!body || !body->plots) return false;
    const Plot* plot = body->plots->byId(survival.bedPlot);
    if (!plot) return false;
    const int part = plot->partAt({ survival.bedCell[0], survival.bedCell[1], survival.bedCell[2] });
    if (part < 0 || plot->parts[part].type != PartType::Bed || plot->parts[part].origin.x != survival.bedCell[0]
        || plot->parts[part].origin.y != survival.bedCell[1] || plot->parts[part].origin.z != survival.bedCell[2]) return false;
    // On top of it, at the middle of its cells, with room to stand (2 m of free cells over the middle).
    std::vector<std::pair<Int3, CellShape>> fp;
    Plot::Footprint(plot->parts[part], fp);
    if (fp.empty()) return false;
    float cx = 0.0f, cz = 0.0f; int top = fp[0].first.y;
    for (const auto& c : fp) { cx += c.first.x + 0.5f; cz += c.first.z + 0.5f; top = std::max(top, c.first.y); }
    cx /= (float)fp.size(); cz /= (float)fp.size();
    const Int3 mid = { (int)floorf(cx), top + 1, (int)floorf(cz) };
    for (int k = 0; k < (int)(2.0f / kCellSize); ++k)
        if (plot->partAt({ mid.x, mid.y + k, mid.z }) >= 0) return false;
    const Vector3 feetPlot = { cx * kCellSize, (top + 1) * kCellSize + 0.02f, cz * kCellSize };
    renderFeet = body->toWorld(plot->toBody(feetPlot));
    return true;
}

float Survival_GasDrain(bool ventGas, uint8_t caveGas, const SuitStats& stats, const ArmourWorn& worn) {
    const float drain = ventGas || caveGas == (uint8_t)CaveGasKind::CO2 ? 3.0f : caveGas == (uint8_t)CaveGasKind::Methane ? 1.5f : 1.0f;
    return drain > 1.0f && (stats.gasFilter || Armour_Totals(worn).gasFilter) ? 1.0f : drain;
}
int Survival_HeatRating(const SuitStats& stats, const ArmourWorn& worn) { return std::max(stats.heat, Armour_Totals(worn).heat); }
bool Survival_VacuumRated(const SuitStats& stats, const ArmourWorn& worn) { return stats.vacuum || Armour_Totals(worn).vacuum; }
float Survival_ColdShare(const SuitStats& stats, const ArmourWorn& worn) { // (#3668) the smaller of the suit's share and worn armour's capped coldShare (floor 0.5, never immunity)
    return std::min(stats.cold, Armour_Totals(worn).coldShare);
}

// #337: one player's survival step - the local player (Survival_Update), or a remote one a server simulates (local false: no
// UI, sounds, quests, rocket or ship; the weather and temperature at that player). Single player runs exactly as before.
void Survival_Update(Scene& world, float dt, const PlayerInput& in) {
    survival.invulnerable = LocalSession().terrainTool.creative; // (#1561) creative: no damage, no death (a server sets its players')
    Survival_StepFor(world, dt, in, survival, player, inventory, Potion_Suit(Potion_Local(), Suit_Stats()), true); // (#1254) potions: water breathing, cold resistance
}
void Survival_StepFor(Scene& world, float dt, const PlayerInput& in, SurvivalState& survival, Player& player, Inventory& inventory, const SuitStats& stats, bool local, const SkillState* skills) {
    (void)inventory;
    if (survival.dead) {
        if (SimTime() - survival.deathTime > 3.0) Survival_RespawnFor(world, survival, player, local);
        return;
    }
    // (#1561) Creative: whatever this step would take (vacuum, suffocation, hunger, heat, cold, a ship's crash) it gives back,
    // and the player never dies; hits and falls already pass by (Combat_DamageFor, Survival_OnLandingFor).
    const float health0 = std::max(survival.health, 1.0f);
    const Vector3 pr = (player.position - world.renderOrigin).toFloat();
    survival.breathable = false;
    survival.underwater = false;
    // Life support: a rocket's pressurised cockpit (the placeholder ship that also gave it is gone).
    // Life support: a cockpit in breathable air uses the air outside; elsewhere it spends the air loaded
    // into the rocket (oxygen canisters), and when that is gone the suit's own oxygen takes over (the
    // hull still holds pressure, so no vacuum clock).
    {
        const auto& atm0 = world.atmosphere;
        const bool airOutside = atm0.enabled && Vector3Distance(pr, atm0.centre) < atm0.radius + survival.breathableAltitude;
        survival.inLifeSupport = (local && Rocket_Boarded()) && (airOutside || Rocket_BreatheAboard(dt));
    }
    survival.inVacuum = false;
    if (survival.inLifeSupport) survival.vacuumTime = 0.0f;
    if (survival.inLifeSupport) {
        survival.oxygen = std::min(100.0f, survival.oxygen + survival.lifeSupportRefillPerSec * dt);
        survival.power = std::min(100.0f, survival.power + survival.lifeSupportRefillPerSec * dt);
        survival.health = std::min(100.0f, survival.health + 2.0f * dt);
        player.jetpackFuel = std::min(1.0f, player.jetpackFuel + 0.5f * dt); // refill the suit's thruster tank
    } else {
        // A planet's air is breathable up to ~15 km: the suit tops up its oxygen from it instead.
        const auto& atm = world.atmosphere;
        const Vector3 head = Vector3Add(pr, Vector3Scale(player.up, player.eyeHeight));
        const bool ventGas = DungeonTraps_InGas(world, head); // (#719) a dungeon's gas vent
        const CaveGasKind caveGas = CaveGas_At(world, player.nearest, head); // (#1472) a cave's gas pocket
        survival.caveGas = (uint8_t)caveGas;
        survival.inGas = ventGas || caveGas != CaveGasKind::None;
        const float gasDrain = Survival_GasDrain(ventGas, survival.caveGas, stats, survival.worn); // (#3668)
        // (#1472) A methane blast near this player (the authority's step; clients take the health the host sends).
        if (Net_IsAuthority()) {
            if (const float blast = CaveGas_BlastDamage(head, survival.lastGasBlast); blast > 0.0f) {
                DamageEvent e;
                e.amount = blast; e.kind = DamageKind::Other; e.knockback = 6.0f;
                Combat_DamageFor(survival, player, e);
                survival.lastHarm = "methane blast";
            }
        }
        survival.breathable = atm.enabled && Vector3Distance(pr, atm.centre) < atm.radius + survival.breathableAltitude && !IsUnderwater(world, head) && !survival.inGas;
        // Vacuum (outside the air): a suit not rated for it holds 60 s, then it hurts (4 a second).
        survival.inVacuum = !(atm.enabled && Vector3Distance(pr, atm.centre) < atm.radius + survival.breathableAltitude);
        if (survival.inVacuum && !Survival_VacuumRated(stats, survival.worn)) { survival.vacuumTime += dt; if (survival.vacuumTime > 60.0f) { survival.health -= 4.0f * std::min(dt, survival.vacuumTime - 60.0f); survival.lastHarm = "vacuum"; } }
        else survival.vacuumTime = 0.0f;
        if ((local && Rocket_Boarded())) { survival.vacuumTime = 0.0f; survival.inVacuum = false; } // inside a pressurised hull, out of air
        // (#1275) In a sealed room of a station: air to breathe and no vacuum clock. A wall missing or destroyed makes it no room.
        if (!survival.inGas && Station_BreathableAt(player.position + DVec3(player.up) * (double)player.eyeHeight)) {
            survival.breathable = true;
            survival.inVacuum = false;
            survival.vacuumTime = 0.0f;
        }
        if (survival.breathable) survival.oxygen = std::min(100.0f, survival.oxygen + survival.airRefillPerSec * dt);
        else {
            // Underwater drains it faster (a rebreather slows that); bigger tanks last longer.
            const bool underwater = atm.enabled && IsUnderwater(world, head);
            survival.underwater = underwater;
            survival.oxygen = std::max(0.0f, survival.oxygen - survival.oxygenDrainPerSec * (underwater ? stats.underwater : 1.0f) * gasDrain / stats.oxygen * dt);
        }
        survival.power = std::max(0.0f, survival.power - (1.0f / stats.power) * (survival.powerDrainPerSec
                                                          + (survival.headlamp && !(local && ship.piloted) ? survival.headlampPowerPerSec : 0.0f)) * dt);
        // Flight pack hover (#163): a slow, steady drain in the air (~7 min of the full bar), three times that
        // boosting (Shift); at zero it cuts out.
        if (player.hovering && !player.grounded)
            survival.power = std::max(0.0f, survival.power - (in.down(Act::Sprint) ? 0.75f : 0.25f) / stats.power * dt);
        player.hoverPowered = survival.power > 0.0f;
        // Firing the jetpack only burns fuel; recharging the tank (on the ground) is what costs suit
        // power, and only as far as the power left can pay for.
        const float refilled = player.jetpackFuel - survival.lastJetpackFuel;
        if (refilled > 0.0f) {
            const float perTank = survival.jetpackPowerPerTank / stats.power;
            const float affordable = survival.power / perTank;
            const float paid = std::min(refilled, affordable);
            player.jetpackFuel = survival.lastJetpackFuel + paid;
            survival.power = std::max(0.0f, survival.power - paid * perTank);
        }
    }
    if (!stats.powered) { survival.power = 0.0f; player.hoverPowered = false; } // #217: no battery pack, no suit power at all
    survival.lastJetpackFuel = player.jetpackFuel;
    if (survival.power <= 0.0f && survival.headlamp && !(local && ship.piloted)) { survival.headlamp = false; if (local) GameUI_Toast("Headlamp out: no suit power"); }
    if (in.hit(Act::Headlamp)) {
        if (survival.power > 0.0f || (local && ship.piloted)) {
            survival.headlamp = !survival.headlamp;
            if (local) Audio_Play(Sfx::Headlamp, 0.25f, survival.headlamp ? 1.8f : 1.5f);
        } else if (local) GameUI_Toast(stats.powered ? "No suit power for the headlamp" : "The headlamp needs suit power: fit a battery pack (LV)");
    }
    if (survival.oxygen <= 0.0f) { survival.health -= survival.suffocationDamagePerSec * dt; survival.lastHarm = "suffocation"; }
    // Temperature and hunger. Food drains faster running or on the jetpack, in the cold, and
    // while sick; the cockpit's life support feeds you. Heat does slow damage.
    float air = AirTemperature(world, player, survival, local);
    if (!std::isnan(air)) { // rain and snow chill the air
        WeatherState w = local ? Weather_Here() : WeatherState{};
        if (!local && player.nearest) {
            w = Weather_At(world, Vector3Normalize(player.nearest->toLocalOf(player.position, world.renderOrigin)), WorldTime());
            Weather_ApplyRitual(w); // (#5561) the called weather, as Weather_Update's here sees it
        }
        if (w.kind == WeatherKind::Rain || w.kind == WeatherKind::Storm) air -= 4.0f * w.precipitation;
        else if (w.kind == WeatherKind::Snow) air -= 3.0f * w.precipitation;
    }
    Survival_FeelTemperature(survival, air, dt);
    {
        const Vector3 flat = Vector3Subtract(player.velocity, Vector3Scale(player.up, Vector3DotProduct(player.velocity, player.up)));
        const bool active = player.jetpackFiring || (player.grounded && Vector3Length(flat) > player.walkSpeed * 1.1f);
        const SkillState* sk = local ? &LocalSession().skills : skills; // (#919) Survival's perks stack with the suit's (#5539: a remote's own)
        float drain = survival.foodDrainPerSec * (active ? 1.6f : 1.0f) * stats.food * (sk ? (float)Skills_Stat(*sk, "hunger") : 1.0f) * Difficulty_HungerScale();
        const float T = survival.temperature;
        if (!std::isnan(T) && T < 5.0f) drain *= 1.0f + Survival_ColdShare(stats, survival.worn) * (sk ? (float)Skills_Stat(*sk, "cold") : 1.0f) * (5.0f - T) / 15.0f; // insulation, the regulator, worn armour (#3668)
        if (SimTime() < survival.sickUntil) drain *= 2.0f;
        if (!survival.inLifeSupport) survival.food = std::max(0.0f, survival.food - drain * dt);
        if (survival.food <= 0.0f) { survival.health -= survival.starvationDamagePerSec * dt; survival.lastHarm = "starvation"; }
        else if (survival.food > 80.0f && survival.oxygen > 0.0f) survival.health = std::min(100.0f, survival.health + survival.wellFedHealPerSec * dt);
    }
    { // (#1472) Heat: the depth band (and hot air) against the suit's heat rating fills the heat bar; full, it hurts.
        float depth = 0.0f; // m under the generated surface (negative above it)
        if (player.nearest) if (const auto* pf = dynamic_cast<const PlanetField*>(player.nearest->field.get())) {
            const DVec3 p = player.nearest->toLocalD(player.position); // body-local, in doubles (Plan 11)
            depth = pf->radius + pf->elevation(Vector3Normalize(p.toFloat())) - (float)p.length();
        }
        survival.heatLevel = Survival_HeatLevel(depth, survival.temperature);
        const int heatRating = Survival_HeatRating(stats, survival.worn);
        survival.heat = Survival_HeatStep(survival.heat, survival.heatLevel, heatRating, dt);
        if (survival.heat >= 100.0f) { survival.health -= kHeatDamagePerSec * dt; survival.lastHarm = "heat"; }
        if (survival.heat >= 50.0f && !survival.heatWarned) {
            survival.heatWarned = true;
            if (local) { GameUI_Toast(survival.heatLevel - heatRating >= 2 ? "Heat: the suit can't stand this - get higher, fast" : "Heat building up: the suit can't stand this depth"); Audio_Play(Sfx::Error, 0.4f); }
        } else if (survival.heat < 25.0f) survival.heatWarned = false;
    }

    if (in.enabled) {
    }

    if (local) { // A night survived (the quest tree): dark fell and day came back without a death.
        static bool inNight = false;
        static int deathsAtDusk = 0;
        const bool dark = Vector3DotProduct(Vector3Normalize(world.sunDirection), player.up) < -0.1f && player.nearest != nullptr;
        if (dark && !inNight) { inNight = true; deathsAtDusk = survival.deaths; }
        else if (!dark && inNight) { inNight = false; if (survival.deaths == deathsAtDusk) QuestBook_Count("nights"); }
    }
    // (#337) a client process's player dies only when the server says (Vitals): its own drains here just keep the bars moving
    // between the server's numbers, and never cost the inventory it mirrors.
    if (survival.invulnerable) survival.health = std::max(survival.health, health0); // (#1561) creative: nothing taken, no death
    if (local && gNetRole == NetRole::Client) survival.health = std::max(survival.health, 0.0f);
    else if (survival.health <= 0.0f) {
        survival.health = 0.0f;
        survival.dead = true;
        survival.deathTime = SimTime();
        survival.deaths++;
        player.autoWalk = false;
        if (local) { Combat_OnDeath(LocalSession()); Skills_OnDeath(LocalSession().skills); } // (#883: some XP toward the next level, never a level) // what is lost, by difficulty (#165; a server's remote player: #337 slice 2)
    }
}

static float hudS = 1.0f; // (#827) the interface size, for the vitals

// (#1017) The vitals bar colours follow the colour vision setting: 0 O2, 1 PWR, 2 HP, 3 FOOD.
static Color VitalColour(int role) {
    const RolePalette& r = UiRoles();
    return role == 0 ? r.o2 : role == 1 ? r.pwr : role == 2 ? r.hp : r.food;
}

static void Bar(int x, int y, int w, const char* label, float value, Color c, bool warn) {
    const int bh = (int)(16 * hudS);
    DrawRectangle(x, y, w, bh, Fade(BLACK, 0.55f));
    const bool flash = warn && fmodf((float)GetTime(), 0.8f) < 0.4f;
    DrawRectangle(x, y, (int)(w * value / 100.0f), bh, flash ? Ui().bad : c);
    DrawRectangleLines(x, y, w, bh, Fade(RAYWHITE, 0.4f));
    const char* text = TextFormat("%s %3.0f", label, value);
    const int tx = x + (int)(6 * hudS), ty = y + (int)hudS, size = (int)(14 * hudS), edge = std::max(1, (int)hudS);
    for (const Vector2& o : UiCue_LabelShadowOffsets()) DrawText(text, tx + (int)o.x * edge, ty + (int)o.y * edge, size, UiCue_LabelShadow()); // (#5306)
    DrawText(text, tx, ty, size, RAYWHITE);
}

bool Survival_VitalsShown() { return settings.showVitals; } // (#575)
int Survival_HudHeatRating() { return Survival_HeatRating(Potion_Suit(Potion_Local(), Suit_Stats()), LocalSession().survival.worn); } // (#3668) the rating the survival step uses
SuitStats Survival_HudSuit() { return Potion_Suit(Potion_Local(), Suit_Stats()); } // (#5294) the figures the survival step uses

void Survival_DrawHUD() {
    if (!Survival_VitalsShown()) return; // (#575) the Interface tab's toggle hides the vitals bars
    hudS = GameUI_HudScale(); // (#925) the bars at the HUD's size
    const float s = hudS;
    // (#575) the bars' top-left sits at settings.hudPos[kHudVitals] (screen fractions).
    const int x = (int)(settings.hudPos[kHudVitals][0] * GetScreenWidth()), y = (int)(settings.hudPos[kHudVitals][1] * GetScreenHeight());
    // The oxygen and power bars grow with the suit's capacity (basic suit: 260 px).
    const int wO2 = (int)((180.0f + 80.0f * std::min(Suit_Stats().oxygen, 2.5f)) * s), wPwr = (int)((180.0f + 80.0f * std::min(Suit_Stats().power, 2.5f)) * s), w260 = (int)(260 * s);
    // Full oxygen in breathable air (#277): no O2 bar and no "BREATHABLE AIR" label; the rows close up from the bottom.
    const bool showO2 = !(survival.oxygen >= 99.9f && survival.breathable && !survival.underwater);
    if (showO2) Bar(x, y, wO2, "O2", survival.oxygen, VitalColour(0), survival.oxygen < 20.0f);
    if (Suit_Stats().powered) Bar(x, y + (int)(22 * s), wPwr, "PWR", survival.power, VitalColour(1), survival.power < 15.0f); // hidden with no battery pack (#217)
    Bar(x, y + (int)(44 * s), w260, "HP", survival.health, VitalColour(2), survival.health < 30.0f);
    Bar(x, y + (int)(66 * s), w260, "FOOD", survival.food, VitalColour(3), survival.food < 15.0f);
    // Stamina (#165): spent by blocks; only while it is below full, under the others.
    const bool showSta = survival.stamina < 99.9f;
    if (showSta) Bar(x, y + (int)(88 * s), w260, "STA", survival.stamina, { 235, 235, 235, 255 }, survival.stamina < 20.0f);
    // (#1472) Heat: while the suit is short of the heat here or the bar has not cooled yet; it warns from half full.
    const int heatRating = Survival_HudHeatRating();
    if (survival.heat > 0.5f || survival.heatLevel > heatRating) {
        const int hy = y + (int)((showSta ? 110 : 88) * s);
        Bar(x, hy, w260, "HEAT", survival.heat, { 255, 140, 70, 255 }, survival.heat >= 50.0f);
        const bool shortNow = survival.heatLevel > heatRating;
        DrawText(shortNow ? TextFormat("heat %d, suit stands %d", survival.heatLevel, heatRating) : "cooling", x + w260 + (int)(10 * s), hy + (int)hudS, (int)(14 * s), shortNow ? Color{ 255, 140, 70, 255 } : Fade(RAYWHITE, 0.7f));
    }
    // The air temperature, coloured when it costs you (cold: hunger; heat: health).
    const float T = survival.temperature;
    if (!std::isnan(T)) {
        const int band = survival.tempBand; // (#1099: with hysteresis, not the raw 5 C / 35 C edges)
        const Color tc = band < 0 ? Color{ 130, 190, 255, 255 } : band > 0 ? Color{ 255, 140, 70, 255 } : Fade(RAYWHITE, 0.8f);
        const SuitStats st = Survival_HudSuit();
        const float cold = Survival_ColdShare(st, survival.worn); // (#3668) worn cold_share armour counts in the note, as in the hunger drain
        const char* note = band < 0 ? (cold <= 0.0f ? "  cold: regulated" : cold < 1.0f ? "  cold: insulated" : "  cold: hungrier") : band > 0 ? (heatRating >= survival.heatLevel ? "  heat: suit rated" : "  heat") : "";
        DrawText(TextFormat("%.0f C%s", T, note), x + std::max(wO2, wPwr) + (int)(20 * s), y + (int)(68 * s), (int)(16 * s), tc);
    }
    const int tx = x + std::max(wO2, wPwr) + (int)(20 * s), fs = (int)(16 * s);
    if (SimTime() < survival.sickUntil) DrawText("SICK", tx, y + (int)(46 * s), fs, ORANGE);
    if (survival.inLifeSupport) DrawText("LIFE SUPPORT", tx, y + (int)(2 * s), fs, SKYBLUE);
    else if (survival.inGas) DrawText("TOXIC GAS", tx, y + (int)(2 * s), fs, Fade({ 170, 220, 80, 255 }, 0.9f));
    else if (survival.breathable && showO2) DrawText("BREATHABLE AIR", tx, y + (int)(2 * s), fs, Fade(SKYBLUE, 0.7f));
    else if (survival.inVacuum) {
        if (Survival_VacuumRated(Survival_HudSuit(), survival.worn)) DrawText("VACUUM: suit rated", tx, y + (int)(2 * s), fs, Fade(SKYBLUE, 0.7f));
        else { const bool flash = survival.vacuumTime > 50.0f && fmodf((float)GetTime(), 0.6f) < 0.3f; DrawText(survival.vacuumTime < 60.0f ? TextFormat("VACUUM: suit not rated, %.0f s", 60.0f - survival.vacuumTime) : "VACUUM: suit failing - get to air or a cockpit", tx, y + (int)(2 * s), fs, flash ? RED : ORANGE); }
    }
    if (survival.dead) {
        DrawRectangle(0, 0, GetScreenWidth(), GetScreenHeight(), Fade(BLACK, 0.6f));
        const char* msg = survival.oxygen <= 0.0f ? "You suffocated" : "You died";
        DrawText(msg, GetScreenWidth() / 2 - MeasureText(msg, 40) / 2, GetScreenHeight() / 2 - 30, 40, Ui().bad);
        DrawText("Respawning...", GetScreenWidth() / 2 - MeasureText("Respawning...", 20) / 2, GetScreenHeight() / 2 + 20, 20, RAYWHITE);
    }
}

// Current Objectives (resources/data/tiers.txt): the tier ladder from bare hands to orbit, each
// tier a short list of tasks that tick themselves off. A tier opens the next once every task is
// done (a tier with no tasks: once its gate item is made or placed).
//   get <item> <n>   n of the item obtained, ever (crafted, mined, taken from a machine)
//   place <item>     a machine of that item placed
//   orbit            a rocket in orbit
//   visit moon|ring  near the moon / a ring rock or one of the huge rocks
// ---------------------------------------------------------------------------------------------

namespace {
    struct Task { std::string kind, target; double n = 1.0; std::string text; };
    struct Tier { std::string name, gate, text; std::vector<Task> tasks; };
    std::vector<Tier> tiers;
    // (#338) the selected book: the local game's, or (on a server) the team being counted or evaluated
    QuestBookState localBook;
    QuestBookState* book = &localBook;
    QuestBookState& Q() { return *book; }
    double MapTotal(const std::unordered_map<std::string, double>& m, const std::string& id) {
        if (id.rfind("any_", 0) == 0) { double t = 0.0; for (const auto& kv : m) if (ItemMatches(id, kv.first)) t += kv.second; return t; }
        auto it = m.find(id); return it == m.end() ? 0.0 : it->second;
    }
    // (#1728) What "get" counts: the larger of what was obtained (crafted, mined, taken) and what the book's machines finished
    // (each map summed over a wildcard first), so an item both made and later taken counts once.
    double ObtainedTotal(const std::string& id) {
        const double got = Q().ownObtained ? MapTotal(Q().obtained, id) : inventory.obtainedTotal(id);
        return std::max(got, MapTotal(Q().made, id));
    }
    bool Done(int tier, int task) { return Q().tasksDone.count({ tier, task }) > 0; }

    std::vector<std::string> Columns(const std::string& line) {
        std::vector<std::string> cols;
        size_t start = 0, bar;
        while ((bar = line.find('|', start)) != std::string::npos) { cols.push_back(line.substr(start, bar - start)); start = bar + 1; }
        cols.push_back(line.substr(start));
        for (auto& c : cols) { const size_t a = c.find_first_not_of(" \t"), b = c.find_last_not_of(" \t\r\n"); c = a == std::string::npos ? "" : c.substr(a, b - a + 1); }
        return cols;
    }

    // (#3770) A tier header: 4+ columns and not a line ResearchGate_LoadMilestonesText owns ("task", "milestone" -- which
    // gained the optional track column -- or "gate").
    bool IsTierHeader(const std::vector<std::string>& cols) { return cols.size() >= 4 && cols[0] != "task" && cols[0] != "milestone" && cols[0] != "gate"; }

    void LoadTiers() {
        if (!tiers.empty()) return;
        FILE* f = fopen("resources/data/tiers.txt", "r");
        if (!f) return;
        char buf[1024];
        while (fgets(buf, sizeof buf, f)) {
            std::string line = buf;
            const size_t a = line.find_first_not_of(" \t");
            if (a == std::string::npos || line[a] == '#' || line[a] == '\n' || line[a] == '\r') continue;
            const std::vector<std::string> cols = Columns(line);
            if (cols[0] == "task") {
                if (tiers.empty() || cols.size() < 3) continue;
                Task t;
                char kind[32] = {}, target[64] = {};
                double n = 1.0;
                const int got = sscanf(cols[1].c_str(), "%31s %63s %lf", kind, target, &n);
                if (got < 1) continue;
                t.kind = kind;
                t.target = got >= 2 ? target : "";
                t.n = got >= 3 ? n : 1.0;
                t.text = cols[2];
                tiers.back().tasks.push_back(t);
            } else if (IsTierHeader(cols)) { // (#3770)
                tiers.push_back({ cols[1], cols[2], cols[3], {} });
            }
        }
        fclose(f);
    }

    bool TaskMet(const Task& t) {
        if (t.kind == "get") return ObtainedTotal(t.target) >= t.n - 1e-6;
        if (t.kind == "place") return Q().placed.count(t.target) > 0;
        if (t.kind == "orbit") return Q().reachedOrbit;
        if (t.kind == "tier") return Q().tier >= atoi(t.target.c_str()); // (#1271 L6b) "tier N": the book has reached tier N (a tier's milestone handed over)
        if (t.kind == "visit") return t.target == "moon" ? Q().visitedMoon : Q().visitedRing;
        if (t.kind == "do") { auto it = Q().counts.find(t.target); return it != Q().counts.end() && it->second >= t.n - 1e-6; }
        return false;
    }
    // A counted task's text with how far along it is (#563: "Hammer 4 bronze plates (2/4)"); tasks of one thing as written.
    std::string TaskLine(const Task& t, bool done) {
        if ((t.kind != "get" && t.kind != "do") || t.n < 2.0 - 1e-6) return t.text;
        double have = 0.0;
        if (t.kind == "get") have = ObtainedTotal(t.target);
        else if (auto it = Q().counts.find(t.target); it != Q().counts.end()) have = it->second;
        if (done) have = t.n;
        return TextFormat("%s (%d/%d)", t.text.c_str(), (int)std::min(floor(have + 1e-6), t.n), (int)t.n);
    }
}

void Objectives_MarkVisitedBody(int i) { Q().visitedBodies.insert(i); }

int HostQuestTeam(); // defined below, before the QuestBook_* mutators

void Objectives_Update(Scene& world) {
    if (Rocket_Telemetry(world).periapsis > kRocketOrbitAltitude && Rocket_Boarded()) Q().reachedOrbit = true;
    // Visiting: within 2 radii of any body other than the start one.
    const Vector3 pr = (player.position - world.renderOrigin).toFloat();
    int index = 0;
    for (auto& obj : world.objects) {
        if (auto* p = dynamic_cast<Planetoid*>(obj.get())) {
            if (index > 0 && Vector3Distance(pr, p->position) < p->radius * p->scale * 2.0f) {
                Q().visitedBodies.insert(index);
                if (p->kind == BodyKind::Moon) Q().visitedMoon = true;
                else if (p->kind == BodyKind::Asteroid) Q().visitedRing = true;
            }
            index++;
        }
    }
    if (const int team = HostQuestTeam()) { // (#2358) the host's orbit/visits count for its team too
        QuestBookState& tb = TeamQuests_Book(team);
        tb.reachedOrbit = tb.reachedOrbit || Q().reachedOrbit;
        tb.visitedBodies.insert(Q().visitedBodies.begin(), Q().visitedBodies.end());
        tb.visitedMoon = tb.visitedMoon || Q().visitedMoon;
        tb.visitedRing = tb.visitedRing || Q().visitedRing;
    }
    QuestBook_Update();
}

QuestBookState& QuestBook_LocalState() { return localBook; }
void QuestBook_Select(QuestBookState* b) { book = b ? b : &localBook; }
QuestBookState& QuestBook_Selected() { return Q(); }
// (#2358) A listen host's own events also count for its team: the team id when the local book is selected on a
// host, else 0 (a TeamQuests_* call selects a team book, so this never re-mirrors; single player has no host).
int HostQuestTeam() {
    if (Headless() || gNetRole != NetRole::Host || &QuestBook_Selected() != &QuestBook_LocalState()) return 0;
    return Teams_Of(PlayerId_Local());
}
void QuestBook_NotePlaced(const std::string& item) {
    Q().placed.insert(item);
    if (const int team = HostQuestTeam()) TeamQuests_NotePlaced(team, item);
}
// (#1728) Only what some "get" asks for, and only up to the most it asks: a factory finishes thousands of crafts, and every
// change to a team's book is resent to its members.
double QuestBook_MadeCap(const std::string& item) {
    static std::unordered_map<std::string, double> caps; // (main thread: Factory::Sync's hook; the data doesn't change in a run)
    auto it = caps.find(item);
    if (it != caps.end()) return it->second;
    LoadTiers();
    double cap = QuestTree_GetCap(item);
    for (const Tier& t : tiers) for (const Task& k : t.tasks) if (k.kind == "get" && ItemMatches(k.target, item)) cap = std::max(cap, k.n);
    caps[item] = cap;
    return cap;
}
void QuestBook_NoteMade(const std::string& item, double n, bool fromFactory) {
    if (n <= 0.0) return;
    // (#3771) a7/a8: a jar filled (the mana siphon), a draught brewed (the cauldron). AtLeast: a met count never changes again.
    if (item.rfind("jar_", 0) == 0) QuestBook_AtLeast("arcane_jar", 1.0);
    else if (item.rfind("potion_", 0) == 0) QuestBook_AtLeast("arcane_brew", 1.0);
    const double cap = QuestBook_MadeCap(item);
    double& m = Q().made[item];
    if (m < cap) m = std::min(cap, m + n);
    if (!fromFactory) if (const int team = HostQuestTeam()) TeamQuests_Made(team, item, n); // (#2358) factory output: Host_Start credits the claim's team only
}
bool QuestBook_Met(const std::string& kind, const std::string& target, double n) { Task t; t.kind = kind; t.target = target; t.n = n; return TaskMet(t); }
void QuestBook_Count(const std::string& event, double n) {
    Q().counts[event] += n;
    if (const int team = HostQuestTeam()) TeamQuests_Count(team, event, n);
}
void QuestBook_AtLeast(const std::string& event, double v) {
    double& c = Q().counts[event]; c = std::max(c, v);
    if (const int team = HostQuestTeam()) TeamQuests_AtLeast(team, event, v);
}
double QuestBook_CountOf(const std::string& event) { auto it = Q().counts.find(event); return it == Q().counts.end() ? 0.0 : it->second; }
int QuestBook_Tier() { return Q().tier; }
void QuestBook_SetTier(int t) { Q().tier = std::max(0, t); }

namespace { double clockLast = -1.0; }
constexpr double kTierClockMaxStep = 5.0; // s: a longer gap between frames is a jump (a load, a skip), not play
void QuestBook_TickClock(double simTime) {
    if (simTime < 0.0) { clockLast = -1.0; return; } // (loading: not counted; it starts again after)
    const double d = simTime - clockLast;
    if (clockLast >= 0.0 && d > 0.0 && d <= kTierClockMaxStep) Q().tierSeconds[Q().tier] += d;
    clockLast = simTime;
}
double QuestBook_TierSeconds(int tier) { auto it = Q().tierSeconds.find(tier); return it == Q().tierSeconds.end() ? 0.0 : it->second; }

void QuestBook_Reset() {
    LoadTiers();
    Q().tier = 0;
    Q().tierSeconds.clear();
    clockLast = -1.0;
    Q().placed.clear();
    Q().visitedBodies.clear();
    Q().reachedOrbit = Q().visitedMoon = Q().visitedRing = false;
    Q().counts.clear();
    QuestTree_Reset();
    Q().tasksDone.clear();
    Q().made.clear(); // (#1728)
    if (Q().ownObtained) Q().obtained.clear(); // (#338) a team book's own totals (the local book's live in the inventory)
}

void QuestBook_Update() {
    LoadTiers();
    // (#338, #816) a joined client's book is its team's, decided and paid on the server (NetMsg QuestBook): nothing here
    if (gNetRole == NetRole::Client && book == &localBook) return;
    while (Q().tier < (int)tiers.size()) {
        Tier& t = tiers[Q().tier];
        bool open;
        if (gQuestTierOnMilestones && gQuestTierOnMilestones(Q().tier)) open = true; // (#3770) a milestones tier: gQuestTierGate below decides
        else if (t.tasks.empty()) {
            open = t.gate != "-" && (ObtainedTotal(t.gate) > 0.0 || (!Q().ownObtained && inventory.count(t.gate) > 0) || Q().placed.count(t.gate));
        } else {
            open = true;
            for (int k = 0; k < (int)t.tasks.size(); ++k) {
                if (!Done(Q().tier, k) && TaskMet(t.tasks[k])) Q().tasksDone.insert({ Q().tier, k });
                open = open && Done(Q().tier, k);
            }
        }
        if (open && gQuestTierGate && !gQuestTierGate(Q().tier)) open = false; // (#1271 L6b-2) from tier 3, the research milestone too
        if (!open) break;
        ++Q().tier;
        if (Q().tier < (int)tiers.size()) {
            const char* news = TextFormat("Tier %d: %s", Q().tier, tiers[Q().tier].name.c_str());
            if (gQuestNews) gQuestNews(news); // (a server: the team hears it)
            else { // (#226) the player's own book: a banner, a fanfare and a burst of golden sparkles round the player
                GameUI_TierBanner(Q().tier);
                Audio_Play(Sfx::Fanfare, 0.8f); Music_Event(MusicEvent::Achievement); // (#1245)
                if (player.nearest) {
                    ParticleBurst b;
                    b.kind = ParticleKind::Spark; b.color = { 255, 214, 110, 255 };
                    b.count = 60; b.size = 0.06f; b.life = 1.6f; b.speed = 3.5f; b.spread = 1.0f;
                    Particles_EmitWorld(*player.nearest, player.position + DVec3(Vector3Scale(player.up, 1.2f)), b, player.up, Vector3{ 0, 0, 0 }); // (no base velocity: a grounded player's is surface-relative)
                }
            }
        }
    }
    QuestTree_Update(); // the side lines
}

int QuestBook_TierCount() { LoadTiers(); return (int)tiers.size(); }
const char* QuestBook_TierName(int i) { LoadTiers(); return i >= 0 && i < (int)tiers.size() ? tiers[i].name.c_str() : ""; }
const char* QuestBook_TierText(int i) { LoadTiers(); return i >= 0 && i < (int)tiers.size() ? tiers[i].text.c_str() : ""; }
int QuestBook_TaskCount(int i) { LoadTiers(); return i >= 0 && i < (int)tiers.size() ? (int)tiers[i].tasks.size() : 0; }
const char* QuestBook_TaskText(int i, int k) { // with its count (#563)
    static std::string s;
    if (k < 0 || k >= QuestBook_TaskCount(i)) return "";
    s = TaskLine(tiers[i].tasks[k], QuestBook_TaskDone(i, k));
    return s.c_str();
}
bool QuestBook_TaskDone(int i, int k) { return k >= 0 && k < QuestBook_TaskCount(i) && (Done(i, k) || i < Q().tier); }

void QuestBook_Save(FILE* f) {
    fprintf(f, "quest %d\n", Q().tier);
    for (const auto& [t, s] : Q().tierSeconds) fprintf(f, "tier_time %d %.0f\n", t, s); // (#1199) the tier clock
    for (size_t i = 0; i < tiers.size(); ++i)
        for (size_t k = 0; k < tiers[i].tasks.size(); ++k)
            if (Done((int)i, (int)k)) fprintf(f, "quest_done %zu %zu\n", i, k);
    for (const std::string& p : Q().placed) fprintf(f, "placed %s\n", p.c_str());
    for (const auto& kv : Q().made) if (kv.second > 0.0) fprintf(f, "made %s %.2f\n", kv.first.c_str(), kv.second); // (#1728)
    // (#1881) by name: the map is unordered, and a save loaded and saved again wrote its lines in another order
    const auto& got = Q().ownObtained ? Q().obtained : inventory.obtained;
    for (const auto& kv : std::map<std::string, double>(got.begin(), got.end())) if (kv.second > 0.0) fprintf(f, "obtained %s %.2f\n", kv.first.c_str(), kv.second);
    for (int b : Q().visitedBodies) fprintf(f, "quest_body %d\n", b); // (#1844)
    fprintf(f, "quest_flags %d %d %d\n", Q().reachedOrbit ? 1 : 0, Q().visitedMoon ? 1 : 0, Q().visitedRing ? 1 : 0);
    for (const auto& kv : Q().counts) fprintf(f, "quest_count %s %.2f\n", kv.first.c_str(), kv.second);
    QuestTree_Save(f);
}

bool QuestBook_LoadLine(const char* tok, FILE* f) {
    LoadTiers();
    char id[64] = {};
    if (strcmp(tok, "quest") == 0) { int t = 0; if (fscanf(f, " %d", &t) == 1) Q().tier = std::max(0, t); return true; }
    if (strcmp(tok, "tier_time") == 0) { int t = 0; double s = 0; if (fscanf(f, " %d %lf", &t, &s) == 2 && t >= 0) Q().tierSeconds[t] = s; return true; } // (#1199)
    if (strcmp(tok, "quest_done") == 0) {
        int i = 0, k = 0;
        if (fscanf(f, " %d %d", &i, &k) == 2 && i >= 0 && i < (int)tiers.size() && k >= 0 && k < (int)tiers[i].tasks.size()) Q().tasksDone.insert({ i, k });
        return true;
    }
    if (strcmp(tok, "quest_body") == 0) { int b = 0; if (fscanf(f, " %d", &b) == 1) Q().visitedBodies.insert(b); return true; } // (#1844)
    if (strcmp(tok, "placed") == 0) { if (fscanf(f, " %63s", id) == 1) Q().placed.insert(id); return true; }
    if (QuestTree_LoadLine(tok, f)) return true;
    if (strcmp(tok, "quest_count") == 0) { double n = 0; if (fscanf(f, " %63s %lf", id, &n) == 2) Q().counts[id] = n; return true; }
    if (strcmp(tok, "obtained") == 0) { double n = 0; if (fscanf(f, " %63s %lf", id, &n) == 2) (Q().ownObtained ? Q().obtained : inventory.obtained)[id] = n; return true; }
    if (strcmp(tok, "made") == 0) { double n = 0; if (fscanf(f, " %63s %lf", id, &n) == 2) Q().made[id] = n; return true; } // (#1728)
    if (strcmp(tok, "quest_flags") == 0) {
        int a = 0, b = 0, c = 0;
        if (fscanf(f, " %d %d %d", &a, &b, &c) == 3) { Q().reachedOrbit = a; Q().visitedMoon = b; Q().visitedRing = c; }
        return true;
    }
    return false;
}

// Wraps text at `chars` characters, drawing each line; returns the y after it.
// draw false: only measure (wrapMaxW: the widest line so far, for a backing)
static int wrapMaxW = 0;
static int DrawWrapped(const std::string& text, int x, int y, int chars, int size, Color col, bool draw = true) {
    std::string line;
    auto put = [&](const std::string& l) { if (draw) DrawText(l.c_str(), x, y, size, col); wrapMaxW = std::max(wrapMaxW, MeasureText(l.c_str(), size)); };
    size_t pos = 0;
    while (pos < text.size()) {
        size_t sp = text.find(' ', pos);
        if (sp == std::string::npos) sp = text.size();
        const std::string w = text.substr(pos, sp - pos);
        if (!line.empty() && line.size() + w.size() + 1 > (size_t)chars) { put(line); y += size + 3; line.clear(); }
        line += (line.empty() ? "" : " ") + w;
        pos = sp + 1;
    }
    if (!line.empty()) { put(line); y += size + 3; }
    return y;
}

// Pinned quests (#825): up to 3 tasks (tier, task) the player picked on the Quests screen; the HUD shows them. A player's
// own (saved in their record), the quest book itself the team's. A finished task drops out of the pins.
namespace { std::vector<std::pair<int, int>> pins; }
const std::vector<std::pair<int, int>>& QuestBook_Pins() { return pins; }
bool QuestBook_Pinned(int tier, int task) { return std::find(pins.begin(), pins.end(), std::make_pair(tier, task)) != pins.end(); }
std::string QuestBook_PinnedNeed(const std::string& item, double kept) {
    for (const auto& [t, k] : pins) {
        if (k >= QuestBook_TaskCount(t) || QuestBook_TaskDone(t, k)) continue;
        const Task& task = tiers[t].tasks[k];
        if (task.kind != "get" && task.kind != "place") continue;
        const double n = task.kind == "get" ? task.n : 1.0;
        bool needs = task.kind == "get" && ItemMatches(task.target, item) && n > kept;
        for (const Recipe& r : itemDB.recipes())
            if (!needs && r.output == task.target)
                for (const auto& in : r.inputs) needs = needs || (ItemMatches(in.first, item) && in.second * std::ceil(n / std::max(1, r.outputCount)) > kept);
        if (needs) return task.text;
    }
    return "";
}
bool QuestBook_Pin(int tier, int task, bool on) {
    const auto it = std::find(pins.begin(), pins.end(), std::make_pair(tier, task));
    if (!on) { if (it != pins.end()) pins.erase(it); return true; }
    if (it != pins.end()) return true;
    if ((int)pins.size() >= kMaxPins || task < 0 || task >= QuestBook_TaskCount(tier)) return false;
    pins.push_back({ tier, task });
    return true;
}
void QuestBook_ClearPins() { pins.clear(); }
void QuestBook_SavePins(FILE* f) { for (const auto& [t, k] : pins) fprintf(f, "quest_pin %d %d\n", t, k); }
bool QuestBook_LoadPinLine(const char* tok, FILE* f) {
    if (strcmp(tok, "quest_pin") != 0) return false;
    int t = 0, k = 0;
    if (fscanf(f, " %d %d", &t, &k) == 2) QuestBook_Pin(t, k, true);
    return true;
}

void Objectives_DrawHUD() {
    LoadTiers();
    // Finished pins drop out (the next ones are the player's to pick).
    pins.erase(std::remove_if(pins.begin(), pins.end(), [](const std::pair<int, int>& p) { return QuestBook_TaskDone(p.first, p.second); }), pins.end());
    // (#827) Laid out twice: measured, then drawn over a dark backing (white text over bright sky was hard to read); the
    // interface size scales it.
    const float s = GameUI_HudScale(); // (#925, the user: the 2x tracker "looks out of place now") the HUD's size
    const int x = (int)(12 * s), top = (int)(64 * s), big = (int)(16 * s), mid = (int)(15 * s), small = (int)(13 * s);
    auto layout = [&](bool draw) {
        int y = top;
        wrapMaxW = 0;
        auto text = [&](const char* t, int size, Color c) { if (draw) DrawText(t, x, y, size, c); wrapMaxW = std::max(wrapMaxW, MeasureText(t, size)); y += size + (int)(6 * s); };
        if (Q().tier >= (int)tiers.size() && pins.empty()) { text("QUESTS   all done", big, Fade(GOLD, 0.9f)); return y; }
        if (!pins.empty()) { // the pinned ones, each with its tier
            text("PINNED QUESTS", big, Fade(GOLD, 0.9f));
            for (const auto& [ti, ki] : pins) {
                if (ti < 0 || ti >= (int)tiers.size() || ki < 0 || ki >= (int)tiers[ti].tasks.size()) continue;
                y = DrawWrapped(TextFormat("%s", TaskLine(tiers[ti].tasks[ki], false).c_str()), x, y, 58, mid, RAYWHITE, draw);
                y = DrawWrapped(TextFormat("    tier %d: %s", ti, tiers[ti].name.c_str()), x, y, 64, small, Fade(RAYWHITE, 0.55f), draw);
                y += (int)(2 * s);
            }
            return y;
        }
        // Nothing pinned: the current tier's first three open tasks (pin others on the Quests screen).
        const Tier& t = tiers[Q().tier];
        text(TextFormat("QUESTS   tier %d: %s", Q().tier, t.name.c_str()), big, Fade(GOLD, 0.9f));
        if (t.tasks.empty() && t.gate != "-") {
            const ItemDef* d = itemDB.find(t.gate);
            text(TextFormat("Make a %s", d ? d->name.c_str() : t.gate.c_str()), big, RAYWHITE);
        }
        int shown = 0, more = 0;
        for (int ki = 0; ki < (int)t.tasks.size(); ++ki) {
            if (Done(Q().tier, ki)) continue;
            if (shown >= kMaxPins) { ++more; continue; }
            y = DrawWrapped(TextFormat("%s", TaskLine(t.tasks[ki], false).c_str()), x, y, 58, mid, RAYWHITE, draw);
            y += (int)(1 * s);
            ++shown;
        }
        if (more > 0) text(TextFormat("+%d more (pin the ones you want: Quests)", more), small, Fade(RAYWHITE, 0.55f));
        return y;
    };
    const int bottom = layout(false);
    const int pad = (int)(6 * s);
    DrawRectangleRounded({ (float)(x - pad), (float)(top - pad), (float)(wrapMaxW + 2 * pad), (float)(bottom - top + pad) }, 0.12f, 6, Fade(BLACK, 0.42f));
    layout(true);
}

bool Survival_IsUsable(const std::string& id) { return id == "oxygen_canister" || id == "power_cell" || id == "repair_kit" || id == "map_fragment" || Survival_IsFood(id) || MagicDiscovery_IsPage(id) || Potion_IsPotion(id) || !ResearchNote_NodeFor(id).empty(); } // (#1254) potions (#1614) research notes; (#1692) the map fragment

// #337: using an item - the local player's (a client process asks the server instead: its inventory and vitals are the
// server's; nothing changes here until the server's deltas come back), or a remote player's on a server (local false: no
// UI, sounds or quests).
// (#3361) Food a campfire makes: what the Cooking perk food_value counts.
static bool IsCooked(const std::string& id) {
    for (const Factory::RecipeInfo& r : Factory::RecipeList())
        if (r.machine == PartType::Campfire && !r.out.empty() && r.out[0].first == id) return Survival_IsFood(id);
    return false;
}
bool Survival_UseItem(const std::string& id) {
    if (gNetRole == NetRole::Client && id == "map_fragment") return Structures_ReadFragment(); // (#1692) a client's discovery is its own: reveal locally, not consumed, no request
    if (gNetRole == NetRole::Client && gSurvivalUseRequest && id != "repair_kit") {
        LoadFoods(); // a cure food clears the client's own copy at once: the host cures its copy, MsgVitals has no status
        const auto it = foods.find(id);
        if (it != foods.end() && it->second.cure && survival.status.poison > 0.0f) Status_CurePoison(survival.status);
        gSurvivalUseRequest(id); return true; }
    return Survival_UseItemFor(id, survival, inventory, Suit_Stats(), true, (float)Skills_Stat(LocalSession().skills, "food_value"));
}
int Survival_ReadNoteFor(const std::string& id, Inventory& inventory, ResearchState& team) {
    if (inventory.count(id) <= 0) return 0;
    const int take = Research_GrantNoteItem(team, id);
    if (take > 0) inventory.remove(id, 1);
    return take;
}
bool Survival_UseItemFor(const std::string& id, SurvivalState& survival, Inventory& inventory, const SuitStats& stats, bool local, float cookedScale) {
    if (MagicDiscovery_IsPage(id)) return local && MagicDiscovery_ReadPage(); // (#1250) the First Sight page: read it (a server's players: with the magic multiplayer step)
    if (Potion_IsPotion(id)) return local && Potion_UseLocal(id); // (#1254) drink it (a server's players: the UseItem case drinks, #5327)
    if (id == "map_fragment") return local && Structures_ReadFragment(); // (#1692) a reusable pointer: the fragment is NOT consumed (a server's players: with the multiplayer step, as #1250)
    const std::string noteNode = ResearchNote_NodeFor(id); // (#1614) a research note names its node
    if (!noteNode.empty()) {
        if (!local) return false; // a server's remote player: the team grant is the host's UseItem case (#1614)
        if (inventory.count(id) <= 0) { Audio_Play(Sfx::Error, 0.4f); return false; }
        const int take = Survival_ReadNoteFor(id, inventory, Research_Team(ResearchTab_Team()));
        if (take <= 0) { GameUI_Toast("This note teaches no more: your team has all it can from it"); Audio_Play(Sfx::Error, 0.4f); return false; }
        GameUI_Toast(("Your notes on " + Research_Find(noteNode)->name + ": " + std::to_string(take) + " research unit" + (take == 1 ? "" : "s")).c_str());
        Audio_Play(Sfx::NoteRead, 0.5f, 0.9f);
        return true;
    }
    if (id == "repair_kit") { // mends the most damaged part of the rocket in reach (rocket.h)
        if (local && inventory.count(id) > 0 && Rocket_UseRepairKit()) { inventory.remove(id, 1); return true; }
        return false;
    }
    if (Survival_IsFood(id)) {
        // Eat: not when full (no waste). Raw meat may make you sick: food drains twice as fast a minute.
        const Food& food = foods[id];
        // (#1374) A curing herb is eaten even when full while poisoned: the cure is the point.
        const bool curing = food.cure && survival.status.poison > 0.0f;
        if ((survival.food < 98.0f || curing) && inventory.remove(id, 1)) {
            survival.food = std::min(100.0f, survival.food + food.value * (IsCooked(id) ? cookedScale : 1.0f)); // (#3361)
            if (food.cure) {
                if (curing && local) GameUI_Toast("The poison fades");
                Status_CurePoison(survival.status);
            }
            if (local) { QuestBook_Count("eat"); if (gSkillEvent) gSkillEvent("eat", 1.0, Vector3{}); } // (#919) Survival XP
            if (food.raw && GameRng_Int(0, 99) < 30) { survival.sickUntil = (float)SimTime() + 60.0f; if (local) GameUI_Toast("You feel sick: cook your meat"); }
            if (local) PlayerCue_Play(PlayerCue::Eat);
            return true;
        }
        if (survival.food >= 98.0f) if (local) GameUI_Toast("You are full");
        if (local) Audio_Play(Sfx::Error, 0.4f);
        return false;
    }
    if (id == "oxygen_canister") {
        if (survival.oxygen < 99.0f && inventory.remove("oxygen_canister", 1)) { survival.oxygen = std::min(100.0f, survival.oxygen + 50.0f); if (local) Audio_Play(Sfx::ItemUse); return true; }
    } else if (id == "power_cell") {
        if (!stats.powered) { if (local) GameUI_Toast("A power cell needs a battery pack in the suit (#217)"); if (local) Audio_Play(Sfx::Error, 0.4f); return false; }
        // Don't waste a cell on a full store (ship while piloting, otherwise the suit).
        const bool full = survival.power >= 99.0f;
        if (!full && inventory.remove("power_cell", 1)) {
            survival.power = std::min(100.0f, survival.power + 50.0f);
            if (local) Audio_Play(Sfx::ItemUse);
            return true;
        }
    }
    if (local) Audio_Play(Sfx::Error, 0.4f);
    return false;
}

bool Survival_ApplySickFlag(SurvivalState& survival, bool sick) {
    if (!sick || SimTime() < survival.sickUntil) return false; // already sick locally: a repeat vitals must not extend the window
    survival.sickUntil = (float)SimTime() + 60.0f; // the same 60 s the raw-meat eat starts (above)
    return true;
}

// (#1199) --tier-report <save>: each quest book's tier clock in a world save (single player: one; a server: one per team).
int QuestBook_TierReport(const char* path) {
    FILE* f = fopen(path, "r");
    if (!f) { printf("tier-report: can't open %s\n", path); return 1; }
    char tok[128];
    int books = 0, lastTier = 1 << 30;
    double total = 0.0;
    while (fscanf(f, " %127s", tok) == 1) {
        if (strcmp(tok, "tier_time") != 0) continue;
        int t = 0; double s = 0.0;
        if (fscanf(f, " %d %lf", &t, &s) != 2) break;
        if (t <= lastTier) { if (books) printf("  total: %.2f h\n", total / 3600.0); printf("quest book %d:\n", ++books); total = 0.0; } // (each book saves its tiers in order)
        lastTier = t; total += s;
        printf("  tier %d %-28s %7.2f h\n", t, QuestBook_TierName(t), s / 3600.0);
    }
    if (books) printf("  total: %.2f h\n", total / 3600.0);
    else printf("tier-report: no tier clock in %s (saved before #1199?)\n", path);
    fclose(f);
    return 0;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1099): the temperature readout does not flicker at the cold edge ----
#include "unit_helpers.h"
#include "../engine/itemdata.h" // (#3668) ItemData::Set in the ColdShare test

TEST(Survival, VitalsHiddenByTheirSetting) {
    EXPECT_TRUE(Survival_VitalsShown()) << "the vitals bars show by default";
    settings.showVitals = false;
    EXPECT_FALSE(Survival_VitalsShown()) << "the Interface tab's toggle hides the vitals bars";
    settings.showVitals = true;
    EXPECT_TRUE(Survival_VitalsShown());
}

TEST(Survival, SickFlagFromServerStartsTheSixtySecondWindow) {
    SurvivalState s;
    EXPECT_FALSE(Survival_ApplySickFlag(s, false)) << "not sick: nothing starts";
    EXPECT_EQ(s.sickUntil, 0.0f);
    ASSERT_TRUE(Survival_ApplySickFlag(s, true)) << "the sick flag starts the window";
    EXPECT_GT(s.sickUntil, (float)SimTime());
    EXPECT_LT(s.sickUntil, (float)SimTime() + 61.0f);
    const float until = s.sickUntil;
    EXPECT_FALSE(Survival_ApplySickFlag(s, true)) << "a repeat vitals while sick must not extend it";
    EXPECT_EQ(s.sickUntil, until);
    s.sickUntil = 0.0f; // window over: a fresh flag starts a new one
    EXPECT_TRUE(Survival_ApplySickFlag(s, true));
}

// (#1692) The map fragment is usable and reading it does not consume it.
TEST(Survival, MapFragmentUsableAndNotConsumed) {
    ASSERT_TRUE(Survival_IsUsable("map_fragment")) << "right-click must reach Survival_UseItem";
    SurvivalState s; Inventory inv; SuitStats st;
    inv.add("map_fragment", 1);
    EXPECT_FALSE(Survival_UseItemFor("map_fragment", s, inv, st, true)) << "no world in a unit test: nothing to reveal";
    EXPECT_EQ(inv.count("map_fragment"), 1) << "the fragment is a reusable pointer: not consumed";
}

TEST(Survival, TheFeltTemperatureEasesAndItsBandDoesNotFlickerAtTheEdge) {
    SurvivalState s;
    s.temperature = NAN;
    // The air jitters +-0.8 C around the cold edge (5 C) every frame for a minute, as the sun angle, rain and the position
    // moved it: the band settles once and stays.
    uint32_t seed = 1099;
    int changes = 0, band = 99;
    for (int f = 0; f < 60 * 60; ++f) {
        seed = seed * 1664525u + 1013904223u;
        const float jitter = ((seed >> 8) % 1601) / 1000.0f - 0.8f;
        Survival_FeelTemperature(s, 5.0f + jitter, 1.0f / 60.0f);
        if (s.tempBand != band) { ++changes; band = s.tempBand; }
    }
    EXPECT_LE(changes, 1) << "the band settled once and did not flicker";
    EXPECT_NEAR(s.temperature, 5.0f, 0.5f) << "the felt temperature follows the air's mean";
    // A real change still shows within seconds: 2 C of air goes cold after a few seconds, not at once.
    Survival_FeelTemperature(s, 2.0f, 0.5f);
    EXPECT_GT(s.temperature, 3.5f) << "eased, not jumped";
    for (int f = 0; f < 10 * 60; ++f) Survival_FeelTemperature(s, 2.0f, 1.0f / 60.0f);
    EXPECT_EQ(s.tempBand, -1);
    EXPECT_NEAR(s.temperature, 2.0f, 0.3f);
    // Back to 5.5 C: still cold (inside the hysteresis), 6.5 C: fine.
    for (int f = 0; f < 30 * 60; ++f) Survival_FeelTemperature(s, 5.5f, 1.0f / 60.0f);
    EXPECT_EQ(s.tempBand, -1);
    for (int f = 0; f < 30 * 60; ++f) Survival_FeelTemperature(s, 6.5f, 1.0f / 60.0f);
    EXPECT_EQ(s.tempBand, 0);
    // No air (vacuum, above the air): none.
    Survival_FeelTemperature(s, NAN, 1.0f / 60.0f);
    EXPECT_TRUE(std::isnan(s.temperature));
}

 // (#3668) Worn cold_share armour slows the cold's extra hunger, capped at 0.5; suit insulation (0.4) and the regulator (0) still win.
TEST(Survival, ColdShareArmourCapsButNeverBeatsTheSuit) {
    ASSERT_TRUE(Armour_Load());
    ArmourWorn w;
    Armour_Dress(w, "leather");
    SuitStats plain;
    EXPECT_FLOAT_EQ(Survival_ColdShare(plain, w), 1.0f) << "plain suit, plain armour";
    w.data[0] = ItemData::Set(w.data[0], "a", "cold_share:200");
    EXPECT_NEAR(Survival_ColdShare(plain, w), 0.8f, 1e-4f) << "one piece slows it";
    w.data[1] = ItemData::Set(w.data[1], "a", "cold_share:200");
    w.data[2] = ItemData::Set(w.data[2], "a", "cold_share:200");
    EXPECT_NEAR(Survival_ColdShare(plain, w), 0.5f, 1e-4f) << "three pieces stop at the cap and still cost something";
    SuitStats insulated = plain; insulated.cold = 0.4f;
    EXPECT_NEAR(Survival_ColdShare(insulated, w), 0.4f, 1e-4f) << "insulation beats the armour cap";
    SuitStats regulated = plain; regulated.cold = 0.0f;
    EXPECT_FLOAT_EQ(Survival_ColdShare(regulated, w), 0.0f) << "the regulator stays full immunity";
}

// (#5294) The HUD's cold note reads the suit with potions on it, as hunger does: a Hearth draught regulates the cold.
TEST(Survival, HudColdFigureCountsTheHearthDraught) {
    Potion_Local() = PotionState{};
    EXPECT_FLOAT_EQ(Survival_HudSuit().cold, Suit_Stats().cold);
    Potion_Local().left[(int)PotionEffect::ColdResist] = 10.0f;
    EXPECT_FLOAT_EQ(Survival_HudSuit().cold, 0.0f);
    Potion_Local() = PotionState{};
}

// (#1472) Heat with depth: the bands, and the bar's times against the suit's rating (the user's numbers, 2026-11-27).
TEST(Survival, HeatLevelByDepthAndHotAir) {
    EXPECT_EQ(Survival_HeatLevel(0.0f, 20.0f), 0);
    EXPECT_EQ(Survival_HeatLevel(249.0f, NAN), 0);
    EXPECT_EQ(Survival_HeatLevel(250.0f, NAN), 1);
    EXPECT_EQ(Survival_HeatLevel(499.0f, 20.0f), 1);
    EXPECT_EQ(Survival_HeatLevel(500.0f, 20.0f), 2);
    EXPECT_EQ(Survival_HeatLevel(-30.0f, 40.0f), 1) << "hot surface air (over 35 C) counts as level 1";
    EXPECT_EQ(Survival_HeatLevel(10.0f, 55.0f), 2);
    EXPECT_EQ(Survival_HeatLevel(600.0f, 40.0f), 2) << "the deeper of the two";
}

// (#1987) The caption's biome line in parts: the variant's own name, the type's name, "" for both off-planet.
TEST(Survival, VariantLabelParts) {
    const Biome savedB = hereBiome; const int savedV = hereVariant;
    const int birch = BiomeVariants().find("forest.birch_grove");
    ASSERT_GE(birch, 0) << "resources/data/biomes.txt (tests run from the repo root)";
    hereBiome = Biome::Forest; hereVariant = birch;
    EXPECT_STREQ(Survival_VariantLabel(), "Birch grove");
    EXPECT_STREQ(Survival_BiomeTypeLabel(), "Forest");
    hereVariant = -1; // no variant: the type alone
    EXPECT_STREQ(Survival_VariantLabel(), "");
    EXPECT_STREQ(Survival_BiomeTypeLabel(), "Forest");
    hereBiome = Biome::Count; hereVariant = -1; // off-planet
    EXPECT_STREQ(Survival_VariantLabel(), "");
    EXPECT_STREQ(Survival_BiomeTypeLabel(), "");
    hereBiome = savedB; hereVariant = savedV;
}

// (#1987) Survival_BiomeName keeps its behaviour: "Birch grove (Forest)" on a variant.
TEST(Survival, VariantLabelLeavesBiomeNameAlone) {
    const Biome savedB = hereBiome; const int savedV = hereVariant;
    const int birch = BiomeVariants().find("forest.birch_grove");
    ASSERT_GE(birch, 0);
    hereBiome = Biome::Forest; hereVariant = birch;
    EXPECT_STREQ(Survival_BiomeName(), "Birch grove (Forest)");
    hereBiome = savedB; hereVariant = savedV;
}

// (#1017) The vitals bars take their colours from the current colour vision palette, not from fixed literals.
TEST(Survival, VitalColoursFollowThePalette) {
    const Color o2 = VitalColour(0), pwr = VitalColour(1), hp = VitalColour(2), food = VitalColour(3);
    const RolePalette& r = UiRoles();
    EXPECT_EQ(o2.r, r.o2.r); EXPECT_EQ(o2.g, r.o2.g); EXPECT_EQ(o2.b, r.o2.b); EXPECT_EQ(o2.a, r.o2.a);
    EXPECT_EQ(pwr.r, r.pwr.r); EXPECT_EQ(pwr.g, r.pwr.g); EXPECT_EQ(pwr.b, r.pwr.b); EXPECT_EQ(pwr.a, r.pwr.a);
    EXPECT_EQ(hp.r, r.hp.r); EXPECT_EQ(hp.g, r.hp.g); EXPECT_EQ(hp.b, r.hp.b); EXPECT_EQ(hp.a, r.hp.a);
    EXPECT_EQ(food.r, r.food.r); EXPECT_EQ(food.g, r.food.g); EXPECT_EQ(food.b, r.food.b); EXPECT_EQ(food.a, r.food.a);
    UiPalette_Set(ColorVision::RedGreen);
    EXPECT_EQ(VitalColour(2).r, 213); EXPECT_EQ(VitalColour(2).g, 94); // the vermillion hp
    EXPECT_EQ(VitalColour(3).r, 86); // the sky food
    UiPalette_Set(ColorVision::Normal);
    EXPECT_EQ(VitalColour(2).r, 230); EXPECT_EQ(VitalColour(2).g, 70); EXPECT_EQ(VitalColour(2).b, 70); EXPECT_EQ(VitalColour(2).a, 255);
}
TEST(Survival, HeatBarFillsIn3MinOneShortAnd30sTwoShortAndCoolsTwiceAsFast) {
    auto run = [](float heat, int level, int rating, float seconds) {
        for (int f = 0; f < (int)(seconds * 60.0f + 0.5f); ++f) heat = Survival_HeatStep(heat, level, rating, 1.0f / 60.0f);
        return heat;
    };
    EXPECT_NEAR(run(0.0f, 1, 0, 90.0f), 50.0f, 0.5f) << "one short: half in 90 s (the HUD's warning)";
    EXPECT_LT(run(0.0f, 1, 0, 179.0f), 100.0f);
    EXPECT_EQ(run(0.0f, 1, 0, 181.0f), 100.0f) << "one short: full in 3 min";
    EXPECT_LT(run(0.0f, 2, 0, 29.5f), 100.0f);
    EXPECT_EQ(run(0.0f, 2, 0, 30.5f), 100.0f) << "two short: full in 30 s";
    EXPECT_EQ(run(0.0f, 2, 1, 181.0f), 100.0f) << "a vest in the deep band is one short";
    EXPECT_EQ(run(0.0f, 2, 2, 600.0f), 0.0f) << "rated: it never fills";
    EXPECT_EQ(run(0.0f, 0, 0, 600.0f), 0.0f);
    EXPECT_NEAR(run(100.0f, 0, 0, 45.0f), 50.0f, 0.5f) << "cooling: half in 45 s, twice the one-short fill";
    EXPECT_EQ(run(100.0f, 1, 1, 91.0f), 0.0f) << "a band the suit stands cools it too";
}

// (#1374) Bitterroot cures poison and is eaten even when full while poisoned; full and well, it waits like other food.
TEST(Survival, BitterrootCuresPoisonEvenWhenFull) {
    UnitTest::EnsureItemDB();
    ASSERT_TRUE(Survival_IsFood("bitterroot"));
    EXPECT_GT(Survival_FoodValue("bitterroot"), 0.0f);
    SurvivalState s;
    Inventory inv;
    inv.add("bitterroot", 3);
    const SuitStats stats{};
    s.food = 100.0f;
    EXPECT_FALSE(Survival_UseItemFor("bitterroot", s, inv, stats, false)) << "full and not poisoned: not eaten";
    EXPECT_EQ(inv.count("bitterroot"), 3);
    Status_Apply(s.status, StatusKind::Poison);
    ASSERT_GT(s.status.poison, 0.0f);
    EXPECT_TRUE(Survival_UseItemFor("bitterroot", s, inv, stats, false)) << "poisoned: eaten even when full";
    EXPECT_EQ(s.status.poison, 0.0f);
    EXPECT_EQ(inv.count("bitterroot"), 2);
    // Hungry: eaten as food, poisoned or not.
    s.food = 50.0f;
    EXPECT_TRUE(Survival_UseItemFor("bitterroot", s, inv, stats, false));
    EXPECT_GT(s.food, 50.0f);
    // Berries do not cure.
    Status_Apply(s.status, StatusKind::Poison);
    inv.add("berries", 1);
    EXPECT_TRUE(Survival_UseItemFor("berries", s, inv, stats, false));
    EXPECT_GT(s.status.poison, 0.0f);
}

// (#5861) A joined client clears its own poison when eating bitterroot, before the UseItem request reaches the host.
TEST(Survival, ClientBitterrootCuresLocalCopy) {
    UnitTest::EnsureItemDB();
    const NetRole was = gNetRole; gNetRole = NetRole::Client;
    const SurvivalState saved = survival;
    std::string requested;
    gSurvivalUseRequest = [&](const std::string& id) { requested = id; };
    survival.status = StatusState{}; Status_Apply(survival.status, StatusKind::Poison);
    ASSERT_GT(survival.status.poison, 0.0f);
    EXPECT_TRUE(Survival_UseItem("bitterroot"));
    EXPECT_EQ(requested, "bitterroot");
    EXPECT_EQ(survival.status.poison, 0.0f);
    gSurvivalUseRequest = nullptr; survival = saved; gNetRole = was;
}

// (#1692) A joined client's map_fragment reveals on the client: no UseItem request reaches the host (which would refuse it, local=false).
TEST(Survival, ClientMapFragmentRevealsLocally) {
    UnitTest::EnsureItemDB();
    const NetRole was = gNetRole; gNetRole = NetRole::Client;
    std::string requested;
    gSurvivalUseRequest = [&](const std::string& id) { requested = id; };
    Survival_UseItem("map_fragment"); // (no world in the test: the reveal returns false, but it must not ask the host)
    EXPECT_TRUE(requested.empty()) << "map_fragment must not be sent as a UseItem request";
    gSurvivalUseRequest = nullptr; gNetRole = was;
}

// (#5861) Respawn clears every status effect (empty Scene: the start path).
TEST(Survival, RespawnClearsAllStatus) {
    Scene& world = UnitTest::FieldOnlyScene(); // empty: no objects, so the start path runs
    SurvivalState s; Player p;
    s.health = 0.0f; s.dead = true;
    s.status.burn = 2.0f; s.status.poison = 3.0f; s.status.bleed = 4.0f; s.status.bleedStacks = 2;
    s.status.chill = 1.0f; s.status.chillStacks = 2; s.status.frozen = 1.0f; s.status.interrupted = true;
    Survival_RespawnFor(world, s, p, false);
    EXPECT_EQ(s.health, 100.0f);
    EXPECT_FALSE(s.dead);
    EXPECT_FALSE(s.status.any());
    EXPECT_EQ(s.status.bleedStacks, 0); EXPECT_EQ(s.status.chillStacks, 0); EXPECT_FALSE(s.status.interrupted);
}

// (#1614) Every research node of the shipped table has a note item in items.txt.
// (#3361) food_value raises what a campfire's food fills, nothing else.
TEST(Survival, CookingPerkFillsMoreFromCookedFood) {
    SurvivalState s;
    Inventory inv;
    const SuitStats stats = Suit_StatsOf(SuitState{});
    inv.add("cooked_meat", 1); inv.add("berries", 1);
    s.food = 10.0f;
    ASSERT_TRUE(Survival_UseItemFor("cooked_meat", s, inv, stats, false, 1.5f));
    EXPECT_NEAR(s.food, 10.0f + 30.0f * 1.5f, 1e-3);
    ASSERT_TRUE(Survival_UseItemFor("berries", s, inv, stats, false, 1.5f));
    EXPECT_NEAR(s.food, 55.0f + 4.0f, 1e-3);
}

TEST(Survival, EveryResearchNodeHasANoteItem) {
    UnitTest::EnsureItemDB();
    ASSERT_TRUE(Research_Load());
    int notes = 0;
    for (const ResearchNode& n : Research_Nodes()) {
        const std::string id = n.id + "_note";
        EXPECT_NE(itemDB.find(id), nullptr) << id << " is missing from resources/data/items.txt";
        ++notes;
    }
    EXPECT_GT(notes, 40);
}

// (#1614) Reading a note: consumes one, grants units to the team's research.
TEST(Survival, ReadingANoteConsumesItAndGrantsItsUnits) {
    UnitTest::EnsureItemDB();
    ASSERT_TRUE(Research_Load());
    World_SetLength(WorldLength::Normal);
    Research_Reset();
    const char* kNote = "wire_drawing_note"; // core, units 20: a note grants 2, cap 5
    SurvivalState s; Inventory inv; const SuitStats stats{};
    const int team = ResearchTab_Team();
    inv.add(kNote, 2);
    EXPECT_TRUE(Survival_UseItemFor(kNote, s, inv, stats, true));
    EXPECT_EQ(inv.count(kNote), 1);
    EXPECT_EQ(Research_Team(team).progress["wire_drawing"], 2);
    EXPECT_TRUE(Survival_UseItemFor(kNote, s, inv, stats, true));
    EXPECT_EQ(inv.count(kNote), 0);
    EXPECT_EQ(Research_Team(team).progress["wire_drawing"], 4);
    inv.add(kNote, 1);
    EXPECT_FALSE(Survival_UseItemFor(kNote, s, inv, stats, false)) << "a server's remote player";
    EXPECT_TRUE(Survival_IsUsable(kNote));
    Research_Reset();
}

// (#1614) The host's path for a remote player's note: their inventory, their team's research, not the host's own team.
TEST(Survival, ARemotePlayersNoteGrantsTheirTeamAndStaysAtTheCap) {
    UnitTest::EnsureItemDB();
    ASSERT_TRUE(Research_Load());
    World_SetLength(WorldLength::Normal);
    Research_Reset();
    const char* kNote = "wire_drawing_note"; // core, units 20: a note grants 2, cap 5
    Inventory inv;
    ResearchState& theirs = Research_Team(7);
    EXPECT_EQ(Survival_ReadNoteFor(kNote, inv, theirs), 0) << "none held";
    EXPECT_EQ(theirs.progress["wire_drawing"], 0);
    inv.add(kNote, 4);
    EXPECT_EQ(Survival_ReadNoteFor(kNote, inv, theirs), 2);
    EXPECT_EQ(Survival_ReadNoteFor(kNote, inv, theirs), 2);
    EXPECT_EQ(Survival_ReadNoteFor(kNote, inv, theirs), 1);
    EXPECT_EQ(Survival_ReadNoteFor(kNote, inv, theirs), 0) << "at the cap";
    EXPECT_EQ(inv.count(kNote), 1) << "a refused note is kept";
    EXPECT_EQ(theirs.progress["wire_drawing"], 5);
    Research_Reset();
}

// (#2358) A host's own events count once in the local book and once in its team's; offline, the team gets nothing.
TEST(Survival, HostLocalEventsMirrorIntoTeamBook) {
    const NetRole before = gNetRole;
    TeamQuests_Reset();
    int team = Teams_Of(PlayerId_Local());
    if (!team) team = Teams_CreateSolo(PlayerId_Local(), "Host");
    QuestBook_Reset();
    gNetRole = NetRole::Host;
    QuestBook_Count("host_mirror_eat", 2.0);
    QuestBook_NotePlaced("host_mirror_kiln");
    QuestBook_AtLeast("host_mirror_pen", 3.0);
    EXPECT_DOUBLE_EQ(QuestBook_CountOf("host_mirror_eat"), 2.0);
    QuestBookState& tb = TeamQuests_Book(team);
    EXPECT_DOUBLE_EQ(tb.counts["host_mirror_eat"], 2.0) << "the team's book sees the host's event";
    EXPECT_EQ(tb.counts["host_mirror_pen"], 3.0);
    EXPECT_TRUE(tb.placed.count("host_mirror_kiln"));
    QuestBook_Count("host_mirror_eat", 1.0);
    EXPECT_DOUBLE_EQ(tb.counts["host_mirror_eat"], 3.0) << "once per event, not twice";
    gNetRole = NetRole::Offline;
    QuestBook_Count("host_mirror_eat", 1.0);
    EXPECT_DOUBLE_EQ(tb.counts["host_mirror_eat"], 3.0) << "offline: no mirror";
    gNetRole = before;
    TeamQuests_Reset();
    QuestBook_Reset();
}

 // (#2358) Factory output must not mirror: Host_Start's gFactoryMade wrapper credits the plot's claim team, so a
// factory-flagged NoteMade updates only the local book; hand-made output mirrors once; a headless host mirrors nothing.
TEST(Survival, HostFactoryMadeCountsOnceNotThroughMirror) {
    const NetRole before = gNetRole; const bool wasHeadless = gHeadless;
    TeamQuests_Reset();
    int team = Teams_Of(PlayerId_Local());
    if (!team) team = Teams_CreateSolo(PlayerId_Local(), "Host");
    QuestBook_Reset();
    gNetRole = NetRole::Host; gHeadless = false;
    QuestBook_NoteMade("fired_crucible", 1.0, true); // factory: local only, Host_Start's claim path does the team
    QuestBookState& tb = TeamQuests_Book(team);
    EXPECT_DOUBLE_EQ(tb.made["fired_crucible"], 0.0) << "factory output is not mirrored to the host's team";
    EXPECT_DOUBLE_EQ(QuestBook_Selected().made["fired_crucible"], 1.0);
    QuestBook_NoteMade("fired_crucible", 1.0); // hand-made: mirrors exactly once
    EXPECT_DOUBLE_EQ(tb.made["fired_crucible"], 1.0);
    gHeadless = true; // a dedicated server: no mirror at all
    QuestBook_NoteMade("fired_crucible", 1.0);
    EXPECT_DOUBLE_EQ(tb.made["fired_crucible"], 1.0);
    gNetRole = before; gHeadless = wasHeadless;
    TeamQuests_Reset();
    QuestBook_Reset();
}

// (#1728) A "get" task counts the larger of what was obtained and what the book's machines finished, per item (a wildcard sums
// each map first), so a fired crucible counts without anyone taking it, and made-then-taken is not counted twice.
TEST(Survival, AGetTaskCountsTheLargerOfObtainedAndMade) {
    UnitTest::EnsureItemDB();
    QuestBookState team;
    team.ownObtained = true; // a team's book: its own totals
    QuestBook_Select(&team);
    EXPECT_FALSE(QuestBook_Met("get", "fired_crucible", 1.0));
    QuestBook_NoteMade("fired_crucible", 1.0);
    EXPECT_TRUE(QuestBook_Met("get", "fired_crucible", 1.0)) << "finished in a machine, never taken";
    EXPECT_FALSE(QuestBook_Met("get", "fired_crucible", 2.0));
    team.obtained["fired_crucible"] = 1.0; // and then taken: still one, not two
    EXPECT_FALSE(QuestBook_Met("get", "fired_crucible", 2.0)) << "max, not the sum";
    team.obtained["fired_crucible"] = 3.0;
    EXPECT_TRUE(QuestBook_Met("get", "fired_crucible", 3.0)) << "the larger side";
    QuestBook_NoteMade("oak_log", 2.0); QuestBook_NoteMade("birch_log", 2.0);
    team.obtained["oak_log"] = 1.0;
    EXPECT_TRUE(QuestBook_Met("get", "any_log", 4.0)) << "a wildcard sums each map, then the larger: made 4 vs obtained 1";
    EXPECT_FALSE(QuestBook_Met("get", "any_log", 5.0));
    QuestBook_NoteMade("oak_log", 0.0); QuestBook_NoteMade("oak_log", -3.0);
    EXPECT_DOUBLE_EQ(team.made["oak_log"], 2.0) << "nothing for zero or negative";
    // Capped at the most any "get" asks (a factory's thousands of crafts must not churn the team book's resends).
    QuestBook_NoteMade("fired_crucible", 500.0);
    EXPECT_LE(team.made["fired_crucible"], std::max(1.0, QuestBook_MadeCap("fired_crucible")));
    EXPECT_GE(QuestBook_MadeCap("fired_crucible"), 1.0) << "tier 0 asks for one";
    QuestBook_NoteMade("unit_test_nothing_asks", 5.0);
    EXPECT_DOUBLE_EQ(team.made["unit_test_nothing_asks"], 0.0) << "nobody asks for it: not recorded";
    QuestBook_Select(nullptr);
}

// (#3802) foods.txt's 4th column: how many days a food stays on the shelf (0: not food), and the rot item exists.
TEST(Survival, FoodShelfLifeAndRotItem) {
    EXPECT_EQ(Survival_ShelfDays("berries"), 8);
    EXPECT_EQ(Survival_ShelfDays("bread"), 40);
    EXPECT_EQ(Survival_ShelfDays("raw_meat"), 4);
    EXPECT_EQ(Survival_ShelfDays("bitterroot"), 120);
    EXPECT_EQ(Survival_ShelfDays("cooked_fish"), 16);
    EXPECT_EQ(Survival_ShelfDays("egg"), 56);
    EXPECT_EQ(Survival_ShelfDays("milk"), 20);
    EXPECT_EQ(Survival_ShelfDays("cactus"), 80);
    EXPECT_EQ(Survival_ShelfDays("roasted_roots"), 80);
    EXPECT_EQ(Survival_ShelfDays("stone"), 0);
    EXPECT_EQ(Survival_ShelfDays("rot"), 0); // rot is not food
    EXPECT_FLOAT_EQ(Survival_FoodValue("berries"), 4.0f); // column 4 did not break values
    ASSERT_TRUE(gFoodShelfDays);
    EXPECT_EQ(gFoodShelfDays("berries"), 8);
    EXPECT_EQ(gFoodShelfDays("stone"), 0); // hook assigned
    UnitTest::EnsureItemDB();
    EXPECT_NE(itemDB.find("rot"), nullptr);
}

// (#3770) The book's tiers.txt reader must not read a milestone's track column or a gate line as a tier header.
TEST(Survival, TierHeaderCheckSkipsMilestoneAndGateLines) {
    EXPECT_TRUE(IsTierHeader({ "3", "Steam", "vacuum_tube", "text" }));
    EXPECT_FALSE(IsTierHeader({ "milestone", "deliver steel_plate 50", "text", "TEC" }));
    EXPECT_FALSE(IsTierHeader({ "gate", "milestones" }));
    EXPECT_FALSE(IsTierHeader({ "task", "get coal 1", "text" }));
}

// (#3693) The tier-7 orbit task names the new 40 km orbit threshold, not the old 35 km air top.
TEST(Survival, TierSevenOrbitTaskTextNamesFortyKm) {
    LoadTiers();
    const Tier* rocketry = nullptr;
    for (const Tier& tier : tiers) if (tier.name == "Rocketry") rocketry = &tier;
    ASSERT_NE(rocketry, nullptr) << "resources/data/tiers.txt has no tier named Rocketry";
    for (const Task& t : rocketry->tasks) {
        if (t.kind != "orbit") continue;
        EXPECT_NE(t.text.find("40 km"), std::string::npos) << "the tier-7 orbit task text: " << t.text;
        EXPECT_EQ(t.text.find("35 km"), std::string::npos) << "the tier-7 orbit task text still says 35 km";
        return;
    }
    FAIL() << "tier Rocketry has no orbit task";
}

// (#3219) The tier-0 guide text names the item ids the game actually ships (legacy targets stay).
TEST(Survival, Tier0TaskTextNamesCraftableIds) {
    LoadTiers();
    ASSERT_FALSE(tiers.empty());
    EXPECT_EQ(tiers[0].tasks.size(), 7);
    EXPECT_NE(tiers[0].text.find("clay"), std::string::npos) << "the tier-0 hint: " << tiers[0].text;
    EXPECT_EQ(tiers[0].tasks[3].target, "stone_pickaxe");
    EXPECT_NE(tiers[0].tasks[3].text.find("stone_pick_head"), std::string::npos) << "the tier-0 pickaxe task text: " << tiers[0].tasks[3].text;
    EXPECT_NE(tiers[0].tasks[3].text.find("tool_pickaxe"), std::string::npos) << "the tier-0 pickaxe task text: " << tiers[0].tasks[3].text;
    EXPECT_EQ(tiers[0].tasks[6].target, "fired_crucible");
    EXPECT_NE(tiers[0].tasks[6].text.find("crucible_mold"), std::string::npos) << "the tier-0 crucible task text: " << tiers[0].tasks[6].text;
    EXPECT_NE(tiers[0].tasks[6].text.find("fired_crucible"), std::string::npos) << "the tier-0 crucible task text: " << tiers[0].tasks[6].text;
}

// (#1614) The motor blueprint item exists, and the rare loot tables (ruin caches, dungeons) yield it.
TEST(Survival, TheMotorBlueprintIsARareLootFind) {
    UnitTest::EnsureItemDB();
    ASSERT_NE(itemDB.find("blueprint_lv_motor"), nullptr) << "missing from resources/data/items.txt";
    std::ifstream loot("resources/data/loot.txt");
    ASSERT_TRUE(loot.is_open());
    std::string line; bool inRare = false, inDungeon = false;
    while (std::getline(loot, line)) {
        if (line.empty() || line[0] == '#') continue;
        if (line.find("blueprint_lv_motor") == std::string::npos) continue;
        if (line.rfind("ruin_rare", 0) == 0) inRare = true;
        if (line.rfind("dungeon_rare", 0) == 0) inDungeon = true;
    }
    EXPECT_TRUE(inRare) << "blueprint_lv_motor is not in the ruin_rare loot table";
    EXPECT_TRUE(inDungeon) << "blueprint_lv_motor is not in the dungeon_rare loot table";
}
#endif
