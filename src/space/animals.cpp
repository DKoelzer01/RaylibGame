#include "fluid.h"
#include "s0world.h" // (#6269) s0world::Query / s0spot::Sample for Ground()
#include "factory.h"
#include "animals.h"
#include "creaturephys.h" // (#2787) mass, counter-magic data and pushes
#include "simclock.h"
#include "gamerng.h"
#include "netid.h"
#include "playerinput.h"
#include "instancebatch.h"
#include "audio.h"
#include "playercues.h"
#include "creaturecues.h"   // (#5255)
#include "creaturesounds.h" // (#5255) wildlife voices, footfalls, which cue
#include "combat.h"
#include "damagenumbers.h"
#include "melee.h"
#include "creatures.h" // (#1223)
#include "menace.h"    // (#3690) the cave menace director
#include "settlers.h"   // (#3776 slice 1) Settler_GoalsFor: the settlement's beds, tables and workstations
#include "elites.h"    // (#3355) Elites_Count: the saved elite id is kept within the table
#include "elitefx.h"   // (#3355) Elite_StrikeStatus, Elite_Leech
#include "eliteshield.h" // (#3355) EliteShield_Absorb
#include "uipalette.h"   // (#1017) UiRoles: the telegraph colour the sentinel's eye ramps from
#include "particles.h"  // (#3355 PR C) Particles_Emit: the elite's rising tell puff
#include "magic.h"     // (#2405) Magic_Enabled: essence drops
#include "subtitles.h" // (#1635) the telegraph captions
#include "profiler.h" // (#1649) zones in the update
#include "jobsystem.h" // (#1650 slice 3) the probes on the pool
#include "footsteps.h" // (#1240) step noise for creature hearing
#include "avatar.h" // (#1225) humanoid creatures
#include "artdraw.h"     // (#2452) species drawn by a .glb
#include "artregistry.h"
#include "creaturelegs.h" // (#3088) foot IK
#include "legik.h"
#include "locallights.h"
#include "lightlevel.h"
#include "toolwear.h" // (#1226) an ooze corrodes tools
#include "skillplay.h" // (#3358) the held item's skill multipliers on the swing
#include "ability.h" // (#3433) the active ability's window, cooldown and numbers
#include "claims.h"
#include "gearloot.h" // (#3352) creature gear drops
#include "creaturetier.h" // (#3355) Creature_LootTier: the loot tier an elite falls back to
#include "skills.h"   // (#3352) Skills_CombatLevel
#include "research.h"     // (#3666) kInsightPerKillTier
#include "researchgate.h" // (#3770) ResearchGate_MarkKill
#include "researchlabs.h" // (#3666) a kill gives research insight
#include "researchtab.h"  // (#3666) its test: the local team
#include "plantedfault.h"
#include "headless.h"
#include "net.h"
#include "netproto.h" // (#1343, #1364) creature shots and events to clients
#include "playersession.h"
#include "projectiles.h" // (#1221) the flight of creature shots
#include "ranged.h"      // (#1221) the player's throws
#include "buildtool.h"
#include "gameui.h"
#include "hotbar.h"
#include "rocket.h"
#include "weather.h"
#include "inventory.h"
#include "player.h"
#include "plots.h"
#include "survival.h"
#include "terraintool.h"
#include "tools.h"
#include "underground.h" // (#1740) cave spawns by region
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"

#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <atomic>
#include <functional>
#include <memory>
#include <mutex>
#include <thread>
#include <chrono>
#include <sstream>
#include <cmath>
#include <cstring>
#include <cstdlib>
#include <map>
#include <random>
#include <optional>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <queue>
#include <vector>

namespace {

// ---------------------------------------------------------------------------------------------
// Species (resources/data/animals.txt)
// ---------------------------------------------------------------------------------------------

struct Species {
    std::string id, name;
    Vector3 size{ 1, 1, 1 };                         // length, height, width (m)
    Color body = WHITE, head = GRAY;
    float walk = 1.0f, run = 4.0f, health = 10.0f;
    Resistances resist;                              // (#1215) per damage type and flat armour (species data later, #1223)
    CreaturePhysics phys;                            // (#2787) mass (always > 0 once loaded) and counter-magic data
    std::vector<std::string> diet;
    std::vector<std::pair<std::string, int>> drops;
    std::string product, productTool;                // "-" none / no tool needed
    float regrow = 600.0f;                           // world seconds until the product is ready again
    bool wild = false;                               // flees the player at 25 m
    bool hostile = false;                            // charges the player within 12 m (by day too)
    bool night = false;                              // a night hunter: spawns near the player after dark, leaves at dawn
    int herdMin = 2, herdMax = 5;
    float latMin = 0.0f, latMax = 0.8f;
    std::vector<Biome> biomes;         // Plan 5 B: where herds live (empty: by latitude)
    bool biped = false, wool = false, horns = false, spikes = false, beak = false, tail = false, ears = false, longBody = false; // model (Plan 5 A)
    bool nest = false;                                // (#1223) a creature nest: a still mound, no legs or head
    bool hexa = false;                                // (#1224) six legs (the tunnel lurker)
    bool humanoid = false;                            // (#1225) drawn with the avatar rig (cave scavengers)
    std::string held;                                 // (#1227) a humanoid's item in hand (model held:<item>; default a torch)
    bool plankShield = false;                         // (#1227) a humanoid with a plank shield on its arm (model plankshield)
    bool blob = false;                                // (#1226) a mineral ooze: a wobbling heap, the colour of its ore
    bool turret = false;                              // (#1228) a ruin sentinel: a pedestal, a turning head and a barrel; its eye glows as it charges
};
std::vector<Species> species;
bool speciesLoaded = false;

std::vector<std::string> Split(const std::string& s, char sep) {
    std::vector<std::string> out;
    size_t start = 0, at;
    while ((at = s.find(sep, start)) != std::string::npos) { out.push_back(s.substr(start, at - start)); start = at + 1; }
    out.push_back(s.substr(start));
    for (auto& c : out) { const size_t a = c.find_first_not_of(" \t"), b = c.find_last_not_of(" \t\r\n"); c = a == std::string::npos ? "" : c.substr(a, b - a + 1); }
    return out;
}

void LoadSpecies() {
    if (speciesLoaded) return;
    speciesLoaded = true;
    FILE* f = fopen("resources/data/animals.txt", "r");
    if (!f) return;
    char buf[1024];
    while (fgets(buf, sizeof buf, f)) {
        if (buf[0] == '#' || buf[0] == '\n' || buf[0] == '\r') continue;
        const auto c = Split(buf, '|');
        if (c.size() < 13) continue;
        Species s;
        s.id = c[0]; s.name = c[1];
        sscanf(c[2].c_str(), "%f %f %f", &s.size.x, &s.size.y, &s.size.z);
        int r, g, b;
        if (sscanf(c[3].c_str(), "%d,%d,%d", &r, &g, &b) == 3) s.body = { (unsigned char)r, (unsigned char)g, (unsigned char)b, 255 };
        if (sscanf(c[4].c_str(), "%d,%d,%d", &r, &g, &b) == 3) s.head = { (unsigned char)r, (unsigned char)g, (unsigned char)b, 255 };
        sscanf(c[5].c_str(), "%f %f", &s.walk, &s.run);
        s.health = (float)atof(c[6].c_str());
        for (const auto& d : Split(c[7], ',')) if (!d.empty()) s.diet.push_back(d);
        for (const auto& d : Split(c[8], ',')) { char id[64] = {}; int n = 1; if (sscanf(d.c_str(), "%63s %d", id, &n) >= 1) s.drops.push_back({ id, n }); }
        char prod[64] = {}, tool[64] = {};
        if (sscanf(c[9].c_str(), "%63s %63s %f", prod, tool, &s.regrow) >= 1) { s.product = prod; s.productTool = tool; }
        s.wild = c[10] == "wild";
        s.hostile = c[10] == "hostile" || c[10] == "night";
        s.night = c[10] == "night";
        sscanf(c[11].c_str(), "%d %d", &s.herdMin, &s.herdMax);
        sscanf(c[12].c_str(), "%f %f", &s.latMin, &s.latMax);
        if (c.size() > 13) for (const auto& bn : Split(c[13], ',')) for (int b = 0; b < (int)Biome::Count; ++b) if (bn == BiomeName((Biome)b)) s.biomes.push_back((Biome)b);
        if (c.size() > 14) { // the model (Plan 5 A): quad or biped, then features
            std::istringstream ms(c[14]); std::string w;
            while (ms >> w) { if (w == "biped") s.biped = true; else if (w == "wool") s.wool = true; else if (w == "horns") s.horns = true; else if (w == "spikes") s.spikes = true; else if (w == "beak") s.beak = true; else if (w == "tail") s.tail = true; else if (w == "ears") s.ears = true; else if (w == "long") s.longBody = true; else if (w == "nest") s.nest = true; else if (w == "hexa") s.hexa = true; else if (w == "humanoid") s.humanoid = true; else if (w.rfind("held:", 0) == 0) s.held = w.substr(5); else if (w == "plankshield") s.plankShield = true; else if (w == "blob") s.blob = true; else if (w == "turret") s.turret = true; }
        }
        if (std::string why; c.size() > 15 && !CreaturePhys_Parse(c[15], s.phys, &why)) fprintf(stderr, "animals.txt: %s: %s\n", s.id.c_str(), why.c_str()); // (#2787)
        if (s.phys.mass <= 0.0f) s.phys.mass = CreaturePhys_DefaultMass(s.size);
        species.push_back(s);
    }
    fclose(f);
    // (#1635) A creature's telegraph sound is captioned with its own wind-up ("Lost miner raises its pick").
    for (const Species& s : species)
        if (const CreatureSpec* cs = Creature_Spec(s.id); cs && !cs->sayWindup.empty())
            Subtitles_SetCaption(cs->sounds[(int)CreatureEvent::Telegraph], s.name + " " + cs->sayWindup, true);
}
int SpeciesIndex(const std::string& id) { LoadSpecies(); for (size_t i = 0; i < species.size(); ++i) if (species[i].id == id) return (int)i; return -1; }

// ---------------------------------------------------------------------------------------------
// Animals
// ---------------------------------------------------------------------------------------------

enum class State : uint8_t { Graze, Walk, Flee, Follow, Rest, Hunt };

struct Animal {
    int species = 0;
    uint64_t netId = 0;          // stable, saved (netid.h, #317)
    DVec3 prevPos;               // pos and heading before the last simulation step: drawing blends them by SimAlpha (#315)
    float prevHeading = 0.0f;
    bool prevValid = false;
    int simFrame = -1;           // the update (frameNo) that last simulated it (#318 tests)
    std::string body;            // the body's name (saves); its pointer is looked up by id each frame
    DVec3 pos;                   // body-local metres, on the surface; doubles: a float has ~4 mm steps 60 km out, so it moved in visible jumps (#1698)
    float heading = 0.0f;        // radians from east toward north, in the local tangent frame
    float health = 10.0f;
    float age = 1.0f;            // 0 newborn .. 1 adult
    bool fed = false;
    double followUntil = -1.0;   // world time
    double lastBred = -1e9;
    double productReady = 0.0;   // world time the product (wool, milk, eggs) is ready
    State state = State::Graze;
    float timer = 0.0f, fleeTimer = 0.0f;
    Vector3 fleeFrom{};
    bool fleeFromPlayer = false; // (#1850) the threat is the player: fleeFrom follows them each step (else it stays put: a predator, a fire)
    uint32_t rng = 1;
    uint8_t elite = 0;                 // (#3355) 0 = plain, else the elite mod's id (1..Elites_Count())
    double xpPaid = 0.0; // (#3477) the combat-XP hit share already paid for hits on this creature (0..kHitShare); caps healers and chip farming
    float leeched = 0.0f;              // (#3355) Vampiric: health healed this fight, capped per fight
    float dmgScale = 1.0f;             // (#3355) Splitting pieces hit at 0.6; plain creatures at 1
    float shieldHp = -1.0f;            // (#3355) Shielded: -1 = full barrier
    double shieldHitAt = -1e9; // (#3355) Shielded: when the barrier was last hit (simClock); not saved, a load refills it
    bool noDrops = false;              // (#3355) Splitting piece: drops nothing
    double angryUntil = -1.0, lastBite = -1.0; // hostile: charging until (world time); the last bite
    double windUpAt = -1.0;      // an attack winding up since (simClock; #165), -1 none
    float windUpHeading = 0.0f;  // (#1227) its heading when the wind-up began: held until the strike
    float windLen = 0.5f; // (#3092) length of its running melee wind-up (a heavy one is longer): the avatar's arm rise follows it
    bool charging = false; double lastCharge = -1e9; // (#3250) a horn charge under way (from windUpAt: the wind-up, then the rush); when the last one ended (simClock)
    Vector3 home{};              // (#1227) a cave creature's spawn floor (body-local): where it goes back to
    bool hasHome = false;
    StatusState status;          // (#1215) burn, chill, bleed, poison
    PoiseState poise;            // (#1217) worn down by hits; broken, it staggers (set up on its first hit)
    Vector3 knock{};             // (#2787) body-local m/s an impulse gave it; while knocked it is carried by this and does nothing
    bool knocked = false;        //   else. Neither is saved or sent (a client hears the positions)
    BrainState brain;            // (#1223) a creature's mind (creatures.txt rows only)
    bool hurtPending = false;    // (#1223) hit since its last update: by hurtBy (a player: kPlayerPercept | session), from hurtFrom
    uint32_t hitSession = 0; bool hitLocal = false; // (#3474) who hit it last: a joined player's session, or the host's own player
    std::vector<GearContrib> dealt; // (#3421) damage by player, for their own gear rolls; runtime only, never saved
    uint64_t hurtBy = 0;
    Vector3 hurtFrom{};
    double heardPlayerAt = -1e9; // (#1224) sim time it last heard a player (a blind hunter tracks by this)
    bool clinging = false;       // (#1224) on a cave ceiling (pos), waiting over clingFloor
    bool dropOnSteps = false;    // (#1224) this drop was set off by prey walking under it (not hunting)
    float dropIn = -1.0f, clingWait = 0.0f; // the drop's telegraph left (s, -1 none); s it has heard prey not under it
    Vector3 clingFloor{};
    uint64_t group = 0;          // (#1225) its group (the first member's net id; 0: alone)
    double lastDecideAt = -1.0;  // (#1650) simClock of its last brain decision (AI tiers); -1: none yet
    int turnFrame = 0;           // (#5278) the update (frameNo) the mind plan last gave it a turn
    double roofCheckAt = 0.0;    // (#1650) a ceiling clinger's next look for a ceiling (simClock)
    BrainOut lastBo;             // (#1650) that decision, reused until the next
    bool thrower = false;        // (#1225) the group's thrower: keeps its distance and throws
    double throwWindAt = -1.0, lastThrow = -1e9; // (#1225) a throw winding up since (simClock), the last throw
    bool squadDenied = false; // (#3252) no attack token was free at its last decision (squad species only)
    std::vector<InvSlot> carried; // (#1225) what a thief took (dropped when it falls)
    std::string ore;             // (#1226) an ooze: the ore it ate (its colour, its drop); set from where it lives
    int generation = 0;          // (#1226) an ooze: 0 whole, 1-2 split off
    float daylight = 0.0f;                     // night hunters: seconds of daylight seen (they leave)
    bool haunt = false;                        // (#2496) a burden's shade: minds only player hauntSession, is never saved
    uint32_t hauntSession = 0;                 // (the local player: 0, as in the targets list)
    // Plan 5 A: needs (0..1) that drive the choice between grazing, wandering and resting; the herd; a
    // chase target (predators); the gait for the walk animation.
    float hunger = 0.3f, fatigue = 0.2f;
    int chase = -1;                             // predators: the animal index being chased (this update)
    Vector3 herdCentre{}; int herdSize = 0;
    float gait = 0.0f, moveSpeed = 0.0f;        // leg cycle (radians) and the last speed (m/s)
    float stuckTime = 0.0f;                     // seconds without progress while trying to move
    float settleIn = 0.0f;                      // seconds to the next ground check (#223)
    float detourSide = 0.0f;                    // +1 / -1: the side it goes round an obstacle on (0: none)
    float detourHeading = 0.0f, detourTime = 0.0f;   // the detour being followed, and for how much longer (s)
    std::vector<Vector3> path;                  // a planned route (#253): body-local ground points, next first
    Vector3 pathGoal{};                         // where the route was planned to (replanned when the goal moves on)
    float pathAge = 0.0f, planWait = 0.0f;      // seconds on this route; no new plan before this runs out (s)
    // #334 a client's copy (replicated mode): the server's latest state of it, eased toward; when it was last heard of.
    Vector3 netPos{}; float netHeading = 0.0f; double netSeen = -1.0;
    // (#1108) where it was lately (sim time, body-local; the last kTrailSeconds): a server checks a joined player's hit against
    // where the animal was when that player saw it, not where it is by the time the hit arrives
    std::vector<std::pair<double, Vector3>> trail;
};
constexpr double kTrailSeconds = 0.3;
std::vector<Animal> animals;

// (#3689) The mind scheduler's world side: which creatures are engaged, and where the round-robin cursor is. The #1650
// slice 2 distance tiers (15 / 60 / 96 m) are gone: over budget a mind decides later, so the frame stays inside
// MindSched::kBudgetMs and the cost shows as reaction delay, never as frame time.
inline bool AiTiersOn() { static const bool on = !(getenv("RAYLIBGAME_AI_TIERS") && getenv("RAYLIBGAME_AI_TIERS")[0] == '0'); return on; }
double gMindMeanMs = 0.0;  // (#3689) ms one mind cost last update: this plan's price per mind
double gMindIdleCredit = 0.0;  // (#5278) the saved-up fraction of a non-engaged turn
// (#5278) The clock that prices a decision, in ms; tests put a counting one here.
double SteadyMs() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
double (*gMindClockMs)() = SteadyMs;
// (#3689) Engaged: chasing or attacking something, winding up, hit since its last update, or never decided yet. No world
// query, so the plan can be made before the loop; these are the minds the budget keeps.
bool Mind_Engaged(const Animal& a) {
    return a.brain.target != 0 || a.brain.mood == Mood::Attack || Motor_Winding(a.brain.motor) || a.hurtPending || a.lastDecideAt < 0.0;
}
long long gAiReused = 0; // decisions reused (tests)
// (#1649, #5278) How often a creature is simulated at `dist` m from the nearest interest centre: every Nth update.
int Mind_TierStride(float dist) { return dist > 80.0f ? 4 : dist > 40.0f ? 2 : 1; }
bool Mind_Due(int i, float dist, int frame) { return dist <= 300.0f && (frame + i) % Mind_TierStride(dist) == 0; }
// (#1650) Who is near whom: the creatures in 40 m cells (body-local), so perceiving others looks at the 27 cells around a
// creature instead of every creature (that scan was O(n^2) a frame). Rebuilt once an update, and again after a removal
// shifted the indices (gAiGridDirty).
bool gAiGridDirty = true;
namespace AiGrid {
    constexpr float kCell = 40.0f;
    std::unordered_map<uint64_t, std::vector<int>> cells;
    uint64_t Key(const std::string& body, int x, int y, int z) {
        return (((uint64_t)(uint32_t)(x & 0x1FFFFF)) | ((uint64_t)(uint32_t)(y & 0x1FFFFF) << 21) | ((uint64_t)(uint32_t)(z & 0x1FFFFF) << 42)) ^ (std::hash<std::string>()(body) * 0x9E3779B97F4A7C15ull);
    }
    void Build() {
        for (auto& kv : cells) kv.second.clear();
        for (size_t i = 0; i < animals.size(); ++i) {
            const Vector3 p = animals[i].pos.toFloat();
            cells[Key(animals[i].body, (int)floorf(p.x / kCell), (int)floorf(p.y / kCell), (int)floorf(p.z / kCell))].push_back((int)i);
        }
        if (cells.size() > 4096) { std::unordered_map<uint64_t, std::vector<int>> keep; for (auto& kv : cells) if (!kv.second.empty()) keep.emplace(kv.first, std::move(kv.second)); cells.swap(keep); }
        gAiGridDirty = false;
    }
    template <class F> void Near(const Animal& a, F f) {
        if (gAiGridDirty) Build();
        const int cx = (int)floorf(a.pos.x / kCell), cy = (int)floorf(a.pos.y / kCell), cz = (int)floorf(a.pos.z / kCell);
        for (int dz = -1; dz <= 1; ++dz) for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
            auto it = cells.find(Key(a.body, cx + dx, cy + dy, cz + dz));
            if (it == cells.end()) continue;
            for (int j : it->second) if (j < (int)animals.size()) f(j);
        }
    }
}
constexpr uint64_t kPlayerPercept = kPlayerSource; // (#1223) a player's id among a creature's percepts (| its session)
std::map<uint32_t, Menace> gMenace; // (#3690) per player session; the host's alone, not saved
int IndexOfNet(uint64_t id) { for (size_t i = 0; i < animals.size(); ++i) if (animals[i].netId == id) return (int)i; return -1; }
// (#1223) Its faction: its creatures.txt row's; a plain animal is livestock (calm) or wild.
int AnimalFaction(const Animal& a) {
    const Species& s = species[a.species];
    if (const CreatureSpec* c = Creature_Spec(s.id)) return c->factionIdx;
    return Factions().find(s.wild ? "wild" : "livestock");
}
struct CreatureHit { uint64_t target, attacker; Vector3 from; DamageEvent e; }; // (#1223) one creature's strike on another
std::vector<CreatureHit> creatureHits;
int shieldBlocks = 0; // (#1227) hits a front shield took (tests)
// (#1343, #1364) A server's creature shots and events since the host last took them (Animals_TakeFx), for its clients.
std::vector<MsgCreatureFx::Shot> fxShots;
std::vector<uint32_t> fxEnded;
std::vector<MsgCreatureFx::Event> fxEvents;
// (#3690) A cave creature's alert call is its warning: captioned (important) where it is heard, on the host and a client.
void CaveAlertCaption(const CreatureSpec& c, const std::string& name, CreatureEvent e, uint64_t bodyId, Vector3 pos) {
    if (e != CreatureEvent::Alert || c.habitat != Habitat::Cave || !Menace_On()) return;
    const Planetoid* b = Planetoid::find(bodyId);
    if (!b) return;
    const DVec3 at = b->toWorldD(DVec3(pos));
    if ((at - Audio_GetListener().pos).length() < 45.0) Subtitles_Event("The " + name + " is agitated", true, &at, Audio_GetListener());
}
void FxEvent(const Animal& a, const CreatureSpec& c, CreatureEvent e, uint64_t bodyId, Vector3 pos) {
    Creature_Event(c, e, bodyId, pos); // here (sounds through gCreatureEvent)
    CaveAlertCaption(c, species[a.species].name, e, bodyId, pos);
    if (gNetRole != NetRole::Host || fxEvents.size() >= 256) return;
    if (Planetoid* b = Planetoid::find(bodyId)) fxEvents.push_back({ a.netId, (uint8_t)e, (uint8_t)a.species, b->netId, DVec3(pos) });
}
// (#5255) Passive wildlife has no creatures.txt row, so no framework events: its voice goes straight to the hook (and to
// a host's clients). Nothing for any other species.
void WildEvent(const Animal& a, CreatureEvent e, uint64_t bodyId, Vector3 pos) {
    const std::string& id = species[a.species].id;
    if (!CreatureSound_PassiveVoice(id) || Creature_Spec(id)) return;
    if (gCreatureEvent) gCreatureEvent(id, e, bodyId, pos, std::string());
    if (gNetRole != NetRole::Host || fxEvents.size() >= 256) return;
    if (Planetoid* b = Planetoid::find(bodyId)) fxEvents.push_back({ a.netId, (uint8_t)e, (uint8_t)a.species, b->netId, DVec3(pos) });
}
std::unordered_map<std::string, std::unordered_set<uint64_t>> spawnedTiles; // body -> herd tiles decided
int aimed = -1;
// (#1856 M1) After animals[i] is erased: the aimed one keeps being aimed (one place down), or none if it was i.
void AimAfterErase(int i) { if (aimed == i) aimed = -1; else if (aimed > i) --aimed; }
static bool hitLatch = false; // LMB went to an animal: the terrain tool waits for its release (#222)
double lastSpawnCheck = -1.0, lastHit = -1.0, lastPenCheck = -10.0, lastFireScan = -10.0, lastNightSpawn = -10.0;
double simClock = 0.0; // seconds of animal steps (the sum of Animals_Update's dt): the bite wind-up and cooldown (#165), so tests that step animals many times in a frame still see time pass
std::vector<Vector3> fires; // light sources near the players (body-local): placed lights, and (#560) players carrying one
// (#560, the user: dusk stalkers fear any light source, not only campfires) Placed: campfires, torches, lamp blocks, and fire
// machines while they burn. Carried: a torch, fibre torch or lantern in hand (or the local player's off hand).
// RAYLIBGAME_STALKER_ANY_LIGHT=0: campfires only, as before (A/B).
bool AnyLightScares() { static const bool on = !(getenv("RAYLIBGAME_STALKER_ANY_LIGHT") && atoi(getenv("RAYLIBGAME_STALKER_ANY_LIGHT")) == 0); return on; }
bool IsCarriedLight(const std::string& id) { return id == "torch" || id == "fibre_torch" || id == "lantern"; }
bool threatsOn = true;     // off in bench runs except --test-threats
bool naturalSpawns = true;  // herds placed around the player (SpawnHerds); tests that measure their own animals turn it off
bool NearFire(Vector3 p, float r, Vector3& at) { for (const Vector3& f : fires) if (Vector3Distance(f, p) < r) { at = f; return true; } return false; }
int pennedNow = 0;
double lastUpdateMs = 0.0;
int frameNo = 0;
int simulatedNow = 0; // animals within reach of an interest centre in the last update (#318)

float Rand01(uint32_t& s) { s = s * 1664525u + 1013904223u; return (s >> 8) * (1.0f / 16777216.0f); }

bool TangentFrame(Vector3 up, Vector3& east, Vector3& north) {
    const Vector3 c = Vector3CrossProduct({ 0, 1, 0 }, up);
    if (Vector3Length(c) < 1e-3f) { east = { 1, 0, 0 }; north = Vector3Normalize(Vector3CrossProduct(up, east)); return false; }
    east = Vector3Normalize(c);
    north = Vector3CrossProduct(up, east);
    return true;
}

Planetoid* BodyNamed(Scene& world, const std::string& name) {
    for (auto& o : world.objects) if (auto* p = dynamic_cast<Planetoid*>(o.get()); p && p->name == name) return p;
    return nullptr;
}
uint64_t BodyIdOf(const std::string& name) { for (Planetoid* p : Planetoid::All()) if (p->name == name) return p->id; return 0; } // (#1223) creature events
// (#5255) A large creature's footfall, as its walk cycle turns over (the host's and a client's alike).
void Footfall(const Animal& a, float gaitBefore) {
    if (!CreatureSound_Stepped(gaitBefore, a.gait)) return;
    const Species& s = species[a.species];
    const CreatureSpec* cs = Creature_Spec(s.id);
    const float side = std::max(s.size.x, std::max(s.size.y, s.size.z));
    if (!CreatureSound_IsLarge(side, a.age, cs ? cs->faction : std::string())) return;
    if (Planetoid* b = Planetoid::find(BodyIdOf(a.body))) CreatureSounds_Footfall(b->toWorldD(a.pos), side);
}
// Its facing (body-local, level): heading from east toward north.
Vector3 AnimalForward(const Animal& a) {
    Vector3 east, north;
    TangentFrame(Vector3Normalize(a.pos.toFloat()), east, north);
    return Vector3Add(Vector3Scale(east, cosf(a.heading)), Vector3Scale(north, sinf(a.heading)));
}

// (#1226) An ooze's ore: the deposit where it lives (iron ore where there is none), set the first time it is asked.
const std::string& OozeOre(Animal& a) {
    if (a.ore.empty()) {
        const char* k = nullptr;
        for (Planetoid* p : Planetoid::All()) if (p->name == a.body) { k = OreKindOf(*p, a.pos.toFloat()); break; }
        a.ore = k && *k ? k : "iron_ore";
    }
    return a.ore;
}

// Solid enough to block an animal (a wall, an overhang): ~0.4 m into rock. Thin near-iso films hover just over the
// ground in places (density within ~0.06 of iso); they must not stop a walk.
constexpr float kRockMargin = 0.1f;
constexpr double kBiteWindUp = 0.5; // s from the warning to the strike (#165): time to step back or raise a shield
int gMovesPicked[(int)MoveKind::Count] = {}; // (#3092 tests) moves picked so far, per (int)MoveKind

// (#3092 tests) One row of the fight log (RAYLIBGAME_FIGHT_LOG, CSV, header on the first row): a move picked, the
// distance to its target, what the fight memory holds and its share of health left.
void FightLog(double t, const std::string& sp, uint64_t id, MoveKind k, float dist, const FightMemory& m, float health01) {
    static const char* path = getenv("RAYLIBGAME_FIGHT_LOG");
    if (!path || !*path) return;
    FILE* f = fopen(path, "ab");
    if (!f) return;
    fseek(f, 0, SEEK_END); // (append mode: ftell reads 0 until the first write on Windows)
    if (ftell(f) == 0) fprintf(f, "t,species,id,move,dist,swings,avoided,health\n");
    fprintf(f, "%.2f,%s,%llu,%s,%.2f,%.2f,%.2f,%.2f\n", t, sp.c_str(), (unsigned long long)id, Move_Name(k), dist, m.swings, m.avoided, health01);
    fclose(f);
}

// The S0/generated water decision for Ground() (#6269): when s0world::Query answers, S0's own depth
// (more than 0.3 m from bed to surface; a dry column's NaN surfM compares false) decides, by depth
// alone -- underwater is false when the probe sits above S0's surface; otherwise the generated branch.
bool GroundWaterBlocked(bool s0Answered, const s0spot::Sample& s0, bool generatedBlocked) {
    if (s0Answered) return s0.surfM - s0.bedM > 0.3f;
    return generatedBlocked;
}
// The surface point under a body-local direction, and whether an animal may stand there. The ground is the
// density field (#223: the height map ignored the 3D band, crags, tors, digs and builds, so animals walked
// through them): searched down from `above` metres over radius `ref` to `below` under it, in 0.25 m steps
// with the crossing interpolated. ref < 0 (spawning): around the height map, the whole 3D band. Fails where
// the start is inside rock (a wall or overhang) or nothing solid is in reach (a cliff or a hole).
bool Ground(const Planetoid& body, const PlanetField& pf, Vector3 dir, Vector3& at, float& elevation,
            float ref = -1.0f, float above = 0.0f, float below = 0.0f) {
    if (ref < 0.0f) { ref = pf.radius + pf.elevation(dir); above = 30.0f; below = 16.0f; }
    auto dens = [&](float r) { return body.densityAt(Vector3Scale(dir, r)); };
    float prevR = ref + above, prevD = dens(prevR);
    if (prevD >= ISO_LEVEL + kRockMargin) return false;
    bool found = false;
    for (float r = prevR - 0.25f; r >= ref - below - 1e-4f; r -= 0.25f) {
        const float d = dens(r);
        // Air above, solid here (a start inside a thin film looks on down). The air must be real: 0.3 m over the crossing
        // still open, not a hairline seam in rock where the density dips a hair under the iso level (#373: animals
        // were set into such seams, 'inside the ground' for seconds, where the 3D terrain's density hovers near it).
        if (d >= ISO_LEVEL && prevD < ISO_LEVEL && dens(r + (prevR - r) * 0.5f + 0.3f) < ISO_LEVEL) {
            const float t = std::clamp((ISO_LEVEL - prevD) / std::max(d - prevD, 1e-6f), 0.0f, 1.0f);
            at = Vector3Scale(dir, prevR + (r - prevR) * t);
            found = true;
            break;
        }
        prevR = r; prevD = d;
    }
    if (!found) return false;
    elevation = Vector3Length(at) - pf.radius;
    // (#1223) Under the surface (a cave floor, 3 m or more down): no sea or river there, whatever the height.
    if (pf.elevation(dir) - elevation > 3.0f) return true;
    if (elevation < 0.3f) return false; // the sea
    if (pf.inlandWaterNear(dir, 0.0f)) {
        const float w = pf.waterElevation(dir);
        if (w != PlanetField::kNoWater && w > elevation + 0.3f) {
            const bool generatedBlocked = Fluid::GeneratedWaterValid(body.id, Vector3Scale(dir, pf.radius + w - 0.2f));
            s0spot::Sample s0; // (#6269) probe at the generated level; S0 answers where it owns the column
            if (GroundWaterBlocked(s0world::Query(body, Vector3Scale(dir, pf.radius + w - 0.2f), s0), s0, generatedBlocked))
                return false; // a river or pond deeper than 0.3 m (not one the simulation drained, #360)
        }
    }
    return true;
}

bool BlockedByParts(const Planetoid& body, Vector3 at, Vector3 up, float height) {
    if (!body.plots) return false;
    for (const auto& pl : body.plots->plots)
        for (float h = 0.3f; h < height + 0.3f; h += 0.5f)
            if (pl->partAt(pl->cellAt(pl->toPlot(Vector3Add(at, Vector3Scale(up, h))))) >= 0) return true;
    return false;
}

// Every 0.2 m along a step (a long step, far away or at a low frame rate, must not hop a wall).
bool BlockedAlong(const Planetoid& body, Vector3 from, Vector3 to, float height) {
    if (!body.plots || body.plots->plots.empty()) return false;
    const int n = std::max(1, (int)ceilf(Vector3Distance(from, to) / 0.2f));
    for (int k = 1; k <= n; ++k) {
        const Vector3 at = Vector3Lerp(from, to, (float)k / n);
        if (BlockedByParts(body, at, Vector3Normalize(at), height)) return true;
    }
    return false;
}

// Pathfinding (#253): A* on a 1 m grid in the tangent plane around the animal (+-kPathCells), each cell's ground
// found with the same probe and limits as a step (ledge up/down from the cell it is reached from, headroom, build
// parts). Cells are probed lazily. One search runs at a time and is resumed across updates: at most kPathFrameMs a
// frame and kPathTotalMs in all (on eroded terrain a probe costs more, and getting out of a pocket first leads away
// from the goal, so a single 3 ms slice found nothing). Without a full route it returns the part of the way that gets
// closest, if that is real progress.
constexpr int kPathCells = 40;          // grid half-width (m): 81 x 81 cells
constexpr int kPathMaxExpand = 3000;
constexpr double kPathFrameMs = 1.0, kPathTotalMs = 60.0; // (#1649: 3 ms slices ran to 4-5 ms and were the creature step's p99)
int gPathPlans = 0, gPathFound = 0;     // tests: plans made and routes found
double gPathMs = 0.0, gPathWorstMs = 0.0; // total ms over all searches; the worst single frame's slice

struct PathSearch {
    static constexpr int W = 2 * kPathCells + 1;
    bool active = false;
    int owner = -1;
    long long lastFrame = 0;
    const Planetoid* body = nullptr;
    const PlanetField* pf = nullptr;
    Vector3 from{}, east{}, north{};
    float height = 1.0f, reachUp = 0.35f, reachDown = 0.35f;
    int gx = 0, gy = 0, start = 0, goalI = 0, best = 0, expanded = 0;
    float bestH = 0.0f;
    double spentMs = 0.0;
    std::vector<float> cost, failR;
    std::vector<int> parent;
    std::vector<Vector3> ground;
    std::vector<uint8_t> state; // 0 unseen, 1 ground known, 2 probe failed (from failR), 3 closed
    struct Node { float f; int i; bool operator<(const Node& o) const { return f > o.f; } };
    std::priority_queue<Node> open;
    int idx(int x, int y) const { return (y + kPathCells) * W + (x + kPathCells); }
    float heur(int x, int y) const { return sqrtf((float)((x - gx) * (x - gx) + (y - gy) * (y - gy))); }
};
PathSearch gSearch;

void PathBegin(const Planetoid& body, const PlanetField& pf, Vector3 from, Vector3 goal, float height, float reachUp, float reachDown, int owner, long long frame) {
    PathSearch& S = gSearch;
    ++gPathPlans;
    S.active = true; S.owner = owner; S.lastFrame = frame;
    S.body = &body; S.pf = &pf; S.from = from; S.height = height; S.reachUp = reachUp; S.reachDown = reachDown;
    TangentFrame(Vector3Normalize(from), S.east, S.north);
    const Vector3 g = Vector3Subtract(goal, from);
    S.gx = std::clamp((int)lroundf(Vector3DotProduct(g, S.east)), -kPathCells, kPathCells);
    S.gy = std::clamp((int)lroundf(Vector3DotProduct(g, S.north)), -kPathCells, kPathCells);
    constexpr int N = PathSearch::W * PathSearch::W;
    S.cost.assign(N, 1e30f); S.parent.assign(N, -1); S.ground.assign(N, Vector3{}); S.state.assign(N, 0); S.failR.assign(N, 0.0f);
    S.open = {};
    S.start = S.idx(0, 0); S.goalI = S.idx(S.gx, S.gy);
    S.cost[S.start] = 0.0f; S.ground[S.start] = from; S.state[S.start] = 1;
    S.open.push({ S.heur(0, 0), S.start });
    S.best = S.start; S.bestH = S.heur(0, 0); S.expanded = 0; S.spentMs = 0.0;
}

// One slice of the search: false while it goes on; true when finished (`out`: the route, empty if none worth taking).
bool PathStep(std::vector<Vector3>& out, long long frame) {
    PathSearch& S = gSearch;
    const auto t0 = std::chrono::steady_clock::now();
    S.lastFrame = frame;
    const Planetoid& body = *S.body;
    const PlanetField& pf = *S.pf;
    bool done = false;
    while (true) {
        if (S.open.empty() || S.expanded >= kPathMaxExpand) { done = true; break; }
        if ((S.expanded & 3) == 3 && std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count() > kPathFrameMs) break; // (#1649) checked every 4: an expansion probes 8 cells
        const PathSearch::Node n = S.open.top(); S.open.pop();
        if (S.state[n.i] == 3) continue;
        S.state[n.i] = 3;
        ++S.expanded;
        const int x = n.i % PathSearch::W - kPathCells, y = n.i / PathSearch::W - kPathCells;
        const float h = S.heur(x, y);
        if (h < S.bestH) { S.bestH = h; S.best = n.i; }
        if (n.i == S.goalI) { done = true; break; }
        const Vector3 at = S.ground[n.i];
        const float r = Vector3Length(at);
        for (int dy = -1; dy <= 1; ++dy)
            for (int dx = -1; dx <= 1; ++dx) {
                if (!dx && !dy) continue;
                const int nx = x + dx, ny = y + dy;
                if (nx < -kPathCells || nx > kPathCells || ny < -kPathCells || ny > kPathCells) continue;
                const int j = S.idx(nx, ny);
                if (S.state[j] == 3) continue;
                Vector3 gj; float e;
                // A cell's ground is probed once and reused from other neighbours within their ledge reach; a failed
                // probe is retried only from a height over 0.8 m different (a cell under a cliff may be reached from below).
                if (S.state[j] == 1) {
                    gj = S.ground[j];
                    const float dz = Vector3Length(gj) - r;
                    if (dz > S.reachUp || dz < -S.reachDown || BlockedAlong(body, at, gj, S.height)) continue;
                } else {
                    if (S.state[j] == 2 && fabsf(S.failR[j] - r) < 0.8f) continue;
                    const Vector3 dir = Vector3Normalize(Vector3Add(S.from, Vector3Add(Vector3Scale(S.east, (float)nx), Vector3Scale(S.north, (float)ny))));
                    if (!Ground(body, pf, dir, gj, e, r, S.reachUp, S.reachDown) || body.densityAt(Vector3Add(gj, Vector3Scale(dir, S.height * 0.8f))) >= ISO_LEVEL + kRockMargin ||
                        BlockedAlong(body, at, gj, S.height)) { S.state[j] = 2; S.failR[j] = r; continue; }
                    S.ground[j] = gj; S.state[j] = 1;
                }
                const float c = S.cost[n.i] + Vector3Distance(at, gj) + 0.5f * fabsf(Vector3Length(gj) - r);
                if (c < S.cost[j]) { S.cost[j] = c; S.parent[j] = n.i; S.open.push({ c + S.heur(nx, ny), j }); }
            }
    }
    const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    S.spentMs += ms; gPathMs += ms; gPathWorstMs = std::max(gPathWorstMs, ms);
    if (!done && S.spentMs < kPathTotalMs) return false;
    out.clear();
    const bool reached = S.best == S.goalI || S.bestH < 1.5f;
    // Partial routes only when they get at least 4 m closer: otherwise the local detour does as well.
    if (S.best != S.start && (reached || S.heur(0, 0) - S.bestH > 4.0f)) {
        for (int i = S.best; i != S.start && i >= 0; i = S.parent[i]) out.push_back(S.ground[i]);
        std::reverse(out.begin(), out.end());
    }
    if (reached) ++gPathFound;
    S.active = false;
    return true;
}

// An animal at `pos` is penned when build parts stand within 30 m in all eight directions, from 1.7 m under its feet
// to 2.3 m over them: on sloping ground a fence 8 m away stands a metre or more above or below the animal (#477: the
// old 0.3-1.3 m band at its own height missed fences on eroded terrain).
bool IsPenned(const Planetoid& body, Vector3 pos) {
    if (!body.plots || body.plots->plots.empty()) return false;
    const Vector3 up = Vector3Normalize(pos);
    Vector3 east, north;
    TangentFrame(up, east, north);
    const float r = Vector3Length(pos);
    for (int k = 0; k < 8; ++k) {
        const float ang = k * PI / 4.0f;
        const Vector3 dirT = Vector3Add(Vector3Scale(east, cosf(ang)), Vector3Scale(north, sinf(ang)));
        bool hit = false;
        for (float s = 0.25f; s <= 30.0f && !hit; s += 0.25f) {
            const Vector3 at = Vector3Scale(Vector3Normalize(Vector3Add(pos, Vector3Scale(dirT, s))), r - 2.0f);
            hit = BlockedByParts(body, at, Vector3Normalize(at), 4.0f);
        }
        if (!hit) return false;
    }
    return true;
}

constexpr float kTileSize = 256.0f;
uint64_t TileKey(Vector3 dir, float radius, Vector3& centreDir) {
    static const Vector3 kN[6] = { { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 }, { 0, 0, 1 }, { 0, 0, -1 } };
    static const Vector3 kU[6] = { { 0, 1, 0 }, { 0, 1, 0 }, { 0, 0, 1 }, { 0, 0, 1 }, { 1, 0, 0 }, { 1, 0, 0 } };
    static const Vector3 kV[6] = { { 0, 0, 1 }, { 0, 0, -1 }, { 1, 0, 0 }, { -1, 0, 0 }, { 0, 1, 0 }, { 0, -1, 0 } };
    int face = 0; float best = -2.0f;
    for (int f = 0; f < 6; ++f) { const float d = Vector3DotProduct(dir, kN[f]); if (d > best) { best = d; face = f; } }
    const int n = std::max(1, (int)ceilf(0.5f * PI * radius / kTileSize));
    const float da = 0.5f * PI / n;
    const float a = atanf(Vector3DotProduct(dir, kU[face]) / best), b = atanf(Vector3DotProduct(dir, kV[face]) / best);
    const int i = std::clamp((int)floorf((a + 0.25f * PI) / da), 0, n - 1), j = std::clamp((int)floorf((b + 0.25f * PI) / da), 0, n - 1);
    const float ca = -0.25f * PI + (i + 0.5f) * da, cb = -0.25f * PI + (j + 0.5f) * da;
    centreDir = Vector3Normalize(Vector3Add(kN[face], Vector3Add(Vector3Scale(kU[face], tanf(ca)), Vector3Scale(kV[face], tanf(cb)))));
    return ((uint64_t)face << 48) | ((uint64_t)i << 24) | (uint64_t)j;
}
uint32_t Hash(uint64_t k, uint32_t seed) {
    uint32_t h = (uint32_t)(k ^ (k >> 32)) ^ seed * 2654435761u;
    h ^= h >> 16; h *= 0x7feb352du; h ^= h >> 15; h *= 0x846ca68bu; h ^= h >> 16;
    return h;
}

// New herds in tiles near the player the first time they come within 300 m (planets with life).
Vector3 StartDir(const Planetoid& body, const PlanetField& pf) {
    static std::unordered_map<std::string, Vector3> cache;
    auto it = cache.find(body.name);
    if (it != cache.end()) return it->second;
    return cache[body.name] = pf.findSpawnDir(body.seed);
}

constexpr double kHerdSpawnMinPlayerDistM = 80.0; // GUESS (#3692): no herd within 80 m of a player
constexpr double kHerdSpreadM = 18.0;             // (#3692) Animals_Spawn scatters a herd up to this far from its centre

// (#3692) True when `at` (body-local m) is >= minDist (3D) from every player in `players`. The default is for a herd
// centre (the herd's spread on top of the distance); each member is checked too, as slopes change its 3D distance. Double math (#1698).
bool HerdSpawnClearOfPlayers(const DVec3& at, const std::vector<DVec3>& players, double minDist = kHerdSpawnMinPlayerDistM + kHerdSpreadM) {
    for (const DVec3& p : players) if ((at - p).length() < minDist) return false;
    return true;
}

// (#3692, ruling 2026-12-21) Night hunters keep the same 80 m. Both ring radii and the hunt range are GUESS; the hunt range
// (also dusk_stalker's range= and chase= in creatures.txt) must reach past the spawn spot, or the hunter lies down and waits.
constexpr float kNightSpawnMinM = 85.0f, kNightSpawnMaxM = 95.0f, kNightHuntRangeM = 100.0f;

// True when a hunter may appear at `at` for the player at `prey`: 80 m from every player, and near enough to hunt that one.
bool NightHunterSpotOk(const DVec3& at, const DVec3& prey, const std::vector<DVec3>& players) {
    return HerdSpawnClearOfPlayers(at, players, kHerdSpawnMinPlayerDistM) && (at - prey).length() < kNightHuntRangeM;
}

void SpawnHerds(Scene& world, Planetoid& body, const PlanetField& pf, Vector3 up, const std::vector<DVec3>& players) {
    if (!pf.foliage || species.empty()) return;
    auto& done = spawnedTiles[body.name];
    Vector3 east, north;
    TangentFrame(up, east, north);
    for (float a = -300.0f; a <= 300.0f; a += 128.0f)
        for (float b = -300.0f; b <= 300.0f; b += 128.0f) {
            const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(up, pf.radius), Vector3Add(Vector3Scale(east, a), Vector3Scale(north, b))));
            Vector3 centre;
            const uint64_t key = TileKey(d, pf.radius, centre);
            if (!done.insert(key).second) continue;
            uint32_t h = Hash(key, body.seed ^ 0xa11a7u);
            if (Rand01(h) > 0.35f) continue; // about a third of the tiles hold a herd
            const float lat = fabsf(centre.y);
            const Biome tileBiome = pf.biomeAt(centre, pf.elevation(centre, 16.0f)); // Plan 5 B: herds by biome
            auto livesHere = [&](const Species& sp) {
                if (sp.biomes.empty()) return lat >= sp.latMin && lat <= sp.latMax;
                return std::find(sp.biomes.begin(), sp.biomes.end(), tileBiome) != sp.biomes.end();
            };
            std::vector<int> fit;
            for (size_t i = 0; i < species.size(); ++i)
                if (livesHere(species[i]) && species[i].herdMax > 0 && !species[i].night && !(species[i].hostile && worldDifficulty == 0) &&
                    (!body.profile || body.profile->allowsCreature(species[i].id))) // the world file's creatures (#1274)
                    fit.push_back((int)i);
            if (fit.empty()) continue;
            const Species& s = species[fit[(size_t)(Rand01(h) * fit.size()) % fit.size()]];
            if (s.hostile && Vector3Distance(Vector3Scale(centre, pf.radius), Vector3Scale(StartDir(body, pf), pf.radius)) < 500.0f) continue; // a safe start
            Vector3 at; float e;
            if (!Ground(body, pf, centre, at, e) || e > 900.0f) continue; // no herds at sea or above the tree line
            const int n = s.herdMin + (int)(Rand01(h) * (s.herdMax - s.herdMin + 1));
            if (!HerdSpawnClearOfPlayers(DVec3(at), players)) continue; // (#3692) no herd centred near a player
            const size_t first = animals.size();
            Animals_Spawn(world, body, s.id, at, n);
            animals.erase(std::remove_if(animals.begin() + first, animals.end(), [&](const Animal& a) { // (#3692) nor any member
                return !HerdSpawnClearOfPlayers(a.pos, players, kHerdSpawnMinPlayerDistM); }), animals.end());
        }
}

// (#3355) The spawn kind an elite rolls at. Depth stands in for the POI tier until POIs carry one.
EliteSource EliteSourceForSite(const SpawnSite* site) {
    if (!site) return EliteSource::Cave;
    if (site->depth >= 40.0f) return EliteSource::PoiT3;
    if (!site->nearMouth && site->depth >= 15.0f) return EliteSource::PoiT1;
    return EliteSource::Cave;
}

// (#3355) Roll this spawn's elite from the body's foliage seed and its net id (ruincache.cpp keys gear the same way).
void RollElite(Animal& a, const Planetoid& body, EliteSource source) {
    if (!Creature_CanBeElite(Creature_Spec(species[a.species].id))) return;
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    const uint64_t seed = pf ? (uint64_t)pf->foliageSeed : 0;
    a.elite = Elite_Roll(seed, a.netId, EliteSite{ source, worldDifficulty == 2 }); // worldDifficulty 2 = Hard
}

// (#3355) The name the HUD and toasts show: the elite mod's name ahead of the species' when it is an elite.
std::string DisplayName(const Animal& a) {
    if (a.elite == 0) return species[a.species].name;
    return std::string(Elites_Label(a.elite)) + " " + species[a.species].name;
}

struct EliteTag { Vector2 at; std::string text; Color colour; float shield; };
static std::vector<EliteTag> gEliteTags; // (#3355) this frame's tags, built in Animals_Draw3D (it has the camera), drawn in Animals_DrawHUD
static std::unordered_map<uint64_t, double> gEliteFx; // (#3355 PR C) by netId: when each elite's next puff is due

// (#3355 PR C) The tell's colour: the elite mod's row colour; plain white when its row is missing.
static Color EliteTell(const Animal& a) {
    const EliteMod* m = a.elite ? Elites_Mod(a.elite) : nullptr;
    return m ? Color{ m->r, m->g, m->b, 255 } : WHITE;
}

// (#3355 PR C) The tell's pulse: a 0.5-1.0 sine at ~3 rad/s.
static float ElitePulse(float t) { return 0.5f + 0.5f * sinf(t * 3.0f); }

// (#3355) Shade `c` 35% toward the tell colour `tell`.
static Color EliteShadeToward(Color c, Color tell) {
    auto mix = [](unsigned char a, unsigned char b) { return (unsigned char)(a + (b - a) * 0.35f); };
    return Color{ mix(c.r, tell.r), mix(c.g, tell.g), mix(c.b, tell.b), c.a };
}

// (#3355 PR C) The elite's pulsing wire aura: two boxes in the tell colour, drawn at the current matrix.
static void DrawEliteAura(const Species& s, const Animal& a, bool humanoid) {
    if (!a.elite) return;
    const Color tc = EliteTell(a);
    const unsigned char al = (unsigned char)(120 + 135 * ElitePulse((float)GameClock()));
    for (float g : { 1.18f, 1.30f }) {
        if (humanoid)
            DrawCubeWires({ 0, 1.0f, 0 }, 0.9f * g, 1.9f * g, 0.9f * g, Color{ tc.r, tc.g, tc.b, al });
        else
            DrawCubeWires({ 0, s.size.y * 0.5f, 0 }, s.size.z * g, s.size.y * (g + 0.05f), s.size.x * g, Color{ tc.r, tc.g, tc.b, al });
    }
}

// (#3355 PR C) The name tag's shield bar fraction: the barrier's share of 0.40 x its species' health; 2.0 = no bar.
float EliteShieldFull(const Animal& a) {
    if (!(Elites_Mod(a.elite) && Elites_Mod(a.elite)->key == "shielded")) return 2.0f;
    if (a.shieldHp < 0.0f) return 1.0f;
    return std::clamp(a.shieldHp / (0.4f * species[a.species].health), 0.0f, 1.0f);
}

// (#3355 PR B) Volatile: an instant blast queued on death (no fuse). Kill can run inside other loops, so the blast waits
// here; ResolveBlasts applies it after them.
struct Blast {
    std::string body;
    DVec3 pos;
    float radius = 0.0f, damage = 0.0f, burnS = 0.0f;
    uint64_t source = 0;
    uint32_t hitSession = 0; bool hitLocal = false;
};
std::vector<Blast> pendingBlasts;

// (#3421) Record a player's damage. local: the host's own player (a dedicated server has none).
void Contribute(Animal& a, uint32_t session, bool local, float amount) {
    if (session != 0 || (local && !Headless())) GearContrib_Add(a.dealt, session, amount);
}

// toGround (#1223): killed by another creature, its drops lie where it fell (a pile anyone picks up), no quest counts.
void Kill(int i, std::vector<std::pair<std::string, int>>* dropsTo = nullptr, bool toGround = false, uint32_t player = 0, int combatLevel = -1, std::vector<InvSlot>* gearTo = nullptr) { // dropsTo (#334): a server's, for the hitting player
    const Animal& a = animals[i];
    const Species& s = species[a.species];
    const CreatureSpec* cs = Creature_Spec(s.id);
    if (cs) FxEvent(a, *cs, CreatureEvent::Death, BodyIdOf(a.body), a.pos.toFloat());
    else WildEvent(a, CreatureEvent::Death, BodyIdOf(a.body), a.pos.toFloat()); // (#5255)
    if (!dropsTo && !toGround) QuestBook_Count("slain"); // (a server's kill isn't its own player's quest)
    if (!dropsTo && !toGround && s.night) QuestBook_Count("stalker");
    if (!toGround && !a.noDrops) { // (#3666) a player's kill: research insight by the creature's tier
        const bool hostile = s.hostile || (cs && cs->aggro != Aggro::Passive); // (#3770) a hostile kill credits "any"
        const int tier = Creature_Tier(s.id, s.health);
        if (!dropsTo && a.hitLocal) { ResearchInsight_Local(tier * kInsightPerKillTier); ResearchGate_MarkKill(s.id, hostile); }
        else if (dropsTo && player != 0) { if (gAnimalKillInsight) gAnimalKillInsight(player, tier); if (gAnimalKillMilestone) gAnimalKillMilestone(player, s.id, hostile); }
    }
    std::vector<std::pair<std::string, int>> all = s.drops;
    if (a.noDrops) all.clear(); // (#3355) a splitting piece drops nothing
    if (cs && !a.noDrops) all.insert(all.end(), cs->loot.begin(), cs->loot.end()); // (#1223) the creature's extra loot
    if (cs && !a.noDrops) { uint32_t r = a.rng ^ 0x9e3779b9u; for (const CreatureSpec::Rare& rr : cs->rare) { const float roll = Rand01(r); if (roll < rr.chance && (!rr.magicOnly || Magic_Enabled())) all.push_back({ rr.item, rr.n }); } } // (#1227) sometimes
    if (cs && cs->split && !a.noDrops) all.push_back({ OozeOre(animals[i]), a.generation == 0 ? 3 : 1 }); // (#1226) the ore an ooze ate
    // (#5294) plain loot into the local bag; what does not fit lies where the animal fell
    const auto takeOrDrop = [&a](InvSlot st, int n) {
        if (const double left = inventory.addAmount(st.id, n, st.heat, true, st.freshLeft); left > 0.0) { // (#3802) stolen food keeps its age
            st.centi = (int64_t)llround(left * 100.0);
            Combat_DropFor(a.body, a.pos, st, "");
        }
    };
    for (const auto& d : all) {
        const int n = std::max(1, (int)lroundf(d.second * (0.4f + 0.6f * a.age) * (a.elite ? 1.5f : 1.0f))); // (#3355) an elite drops its normal loot x1.5 (GUESS)
        if (!itemDB.find(d.first)) continue;
        if (toGround) { InvSlot st; st.id = d.first; st.centi = (int64_t)n * 100; Combat_DropFor(a.body, a.pos, st, ""); continue; }
        if (dropsTo) { dropsTo->push_back({ d.first, n }); continue; }
        takeOrDrop(InvSlot{ d.first, 0 }, (int)inventory.wanted(d.first, n)); // (#5637) left loot is not created
    }
    if (a.elite && !a.noDrops) { // (#3669) an elite's own drop (elites.txt elite_drop): one, not scaled by age
        uint32_t r = a.rng ^ 0x3669a5c3u;
        for (const auto& [item, pct] : Elites_Drops()) {
            if (Rand01(r) * 100.0f >= pct) continue;
            if (toGround) { InvSlot st; st.id = item; st.centi = 100; Combat_DropFor(a.body, a.pos, st, ""); }
            else if (dropsTo) dropsTo->push_back({ item, 1 });
            else inventory.pickUp(item, 1);
        }
    }
    // (#3352) gear drop roll
    std::string gsrc;
    const int gtier = Creature_LootTier(s.id, s.health, a.elite != 0, gsrc); // (#3355) an elite with no loot row still drops
    if (gtier >= 0 && !a.noDrops) {
        if (combatLevel < 0) combatLevel = dropsTo || toGround ? 0 : Skills_CombatLevel(LocalSession().skills);
        const std::string key = "kill:" + std::to_string(a.netId);
        GearDrop drop = GearLoot_Roll(gsrc, gtier, (uint64_t)a.rng, key, player, LootOdds{ combatLevel, worldDifficulty, (int)a.elite });
        if (!drop.cls.empty()) {
            InvSlot st; st.id = drop.cls; st.centi = 100; st.data = drop.data;
            if (toGround) {
                Combat_DropFor(a.body, a.pos, st, "");
            } else if (gearTo) {
                gearTo->push_back(st);
            } else if (dropsTo) {
                // a server's kill with no gear list: nothing
            } else {
                if (inventory.addInstance(st.id, st.data) < 0) Combat_Drop(LocalSession(), st);
            }
        }
    }
    // (#3421) every other player who dealt the share rolls their own drop, seeded by their id
    if (gtier >= 0 && !a.noDrops)
        for (const uint32_t p : GearContrib_Others(a.dealt, s.health, !toGround, player)) {
            const int lvl = p == 0 ? Skills_CombatLevel(LocalSession().skills) : gAnimalSessionLevel ? gAnimalSessionLevel(p) : 0;
            const GearDrop drop = GearLoot_Roll(gsrc, gtier, (uint64_t)a.rng, "kill:" + std::to_string(a.netId), p, LootOdds{ lvl, worldDifficulty, (int)a.elite });
            if (drop.cls.empty()) continue;
            InvSlot st; st.id = drop.cls; st.centi = 100; st.data = drop.data;
            if (p == 0) { if (inventory.addInstance(st.id, st.data) < 0) Combat_Drop(LocalSession(), st); }
            else if (!gAnimalGearCredit || !gAnimalGearCredit(p, st)) // they left: a pile of theirs where it fell
                Combat_DropFor(a.body, a.pos, st, gAnimalSessionName ? gAnimalSessionName(p) : std::string());
        }
    for (const InvSlot& st : a.carried) { // (#1225) what a thief took comes back
        const int n = std::max(1, (int)((st.centi + 50) / 100));
        if (toGround) { Combat_DropFor(a.body, a.pos, st, ""); continue; }
        if (st.hasData()) { // (#3555) a record comes back whole; dropsTo never carries one
            if (dropsTo) {
                if (gearTo) gearTo->push_back(st);
                else Combat_DropFor(a.body, a.pos, st, ""); // no gear list: it lies where the thief fell
                continue;
            }
            if (inventory.addInstance(st.id, st.data, st.heat) < 0) Combat_Drop(LocalSession(), st); // no room: as the gear above
            continue;
        }
        if (dropsTo) { // (#5637) returned goods are not loot: the gear list, which a server credits unfiltered
            if (gearTo) gearTo->push_back(st);
            else dropsTo->push_back({ st.id, n });
            continue;
        }
        takeOrDrop(st, n);
    }
    // (#4024) The fall reads by its death caption (subtitles.txt creature_death*) and the pickup feed (#208): no toast.
    // (#3355 PR B) Splitting: the elite bursts into pieces that scatter around it. A piece is elite 0 and never splits again.
    std::vector<Animal> pieces;
    if (a.elite && Elites_Mod(a.elite) && Elites_Mod(a.elite)->key == "splitting" && !(cs && cs->split) && a.generation == 0) {
        const int count = std::max(1, (int)lroundf(Elites_Mod(a.elite)->Num("pieces", 2.0f)));
        const Vector3 up = Vector3Normalize(a.pos.toFloat());
        const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        for (int k = 0; k < count; ++k) {
            Animal b = a;
            b.elite = 0;
            b.generation = 1;
            b.health = Elites_Mod(a.elite)->Num("piece_health", 0.35f) * species[a.species].health;
            b.dmgScale = Elites_Mod(a.elite)->Num("piece_dmg", 0.6f);
            b.noDrops = true;
            b.shieldHp = -1.0f;
            b.leeched = 0.0f;
            b.status = StatusState{};
            b.windUpAt = -1.0;
            const float ang = (float)k * 2.0f * (float)M_PI / (float)count;
            const Vector3 dir = Vector3Add(Vector3Scale(side, cosf(ang)), Vector3Scale(Vector3Normalize(Vector3CrossProduct(up, side)), sinf(ang)));
            b.pos = a.pos + DVec3(dir) * 1.0; // 1 m from the death spot
            b.prevPos = b.pos;
            b.netId = NetId_Allocate(NetKind::Animal);
            b.brain = BrainState{}; b.poise = PoiseState{}; b.knocked = false; b.knock = {}; b.hurtPending = false; b.carried.clear(); b.dealt.clear();
            pieces.push_back(b);
        }
    }
    // (#3355 PR B) Volatile: the blast on its own body, at its death spot; it hurts no other creature itself.
    if (a.elite && Elites_Mod(a.elite) && Elites_Mod(a.elite)->key == "volatile") {
        const EliteMod* m = Elites_Mod(a.elite);
        pendingBlasts.push_back({ a.body, a.pos, m->Num("blast_radius", 3.5f), m->Num("blast_dmg", 0.9f) * (cs ? cs->damage : 8.0f) * Difficulty_ThreatScale(), m->Num("burn_s", 4.0f), a.netId, a.hitSession, a.hitLocal });
    }
    animals.erase(animals.begin() + i); gAiGridDirty = true; // (#1650) indices shifted
    for (const Animal& b : pieces) animals.push_back(b); // (#3355) after the erase, indices are stable again
    gAiGridDirty = true;
    AimAfterErase(i);
}

// (#1223) The resistances a hit meets: its creatures.txt row's, else the species'.
const Resistances& ResistOf(const Animal& a) {
    if (const CreatureSpec* cs = Creature_Spec(species[a.species].id)) return cs->resist;
    return species[a.species].resist;
}

// A typed hit's damage on an animal (#1215 types and status, #1217 poise): what to take off its health.
float TypedAmount(Animal& a, const DamageEvent& e) {
    float amount = e.amount;
    float extra = e.extraAmount; // (#3368) the added elemental damage that rides along with the hit
    // (#1227) A front shield (the lost miner's plank shield) takes most of a non-blunt hit that comes at its face.
    if (const CreatureSpec* sh = Creature_Spec(species[a.species].id); sh && sh->frontShield > 0.0f && e.fromFront && e.type != DamageType::Blunt) {
        amount *= 1.0f - sh->frontShield;
        extra *= 1.0f - sh->frontShield;
        ++shieldBlocks;
    }
    // (#1217) Poise: the hit wears it (its poise damage; none given: its amount); broken, the creature staggers (its attack
    // cancelled), and the first hit while it staggers does x1.5. Small creatures stagger on any heavy hit.
    if (Combat3_On()) {
        const Species& sp = species[a.species];
        if (a.poise.max <= 0.0f) Poise_Init(a.poise, Poise_CreatureMax(sp.health));
        const bool small = std::max(sp.size.x, std::max(sp.size.y, sp.size.z)) * (0.6f + 0.4f * a.age) <= PoiseTune::kSmallSize;
        const PoiseHit ph = Poise_Hit(a.poise, e.poise > 0.0f ? e.poise : e.amount + e.extraAmount, e.heavy, small);
        amount *= ph.damageScale;
        extra *= ph.damageScale; // (#3368) the added part is worn down with the primary
        if (ph.staggered) { a.windUpAt = -1.0; Motor_Cancel(a.brain.motor); }
    }
    if (Combat1_On()) {
        amount = Damage_ApplyEvent(amount, e.type, extra, e.extraType, ResistOf(a)); // (#3368) the added part is resisted like the primary
        amount *= Elite_TakenMul(a.elite); // (#3355) Armoured takes 30% less, after the species' resists
        Status_Apply(a.status, Status_FromHit(e.type, e.status, e.heavy, e.fromBehind, e.kind == DamageKind::Bite));
        if (const CreatureSpec* im = Creature_Spec(species[a.species].id)) { // (#1228) a construct neither bleeds nor is poisoned
            if (im->immuneBleed) { a.status.bleed = 0.0f; a.status.bleedStacks = 0; }
            if (im->immunePoison) a.status.poison = 0.0f;
        }
    } else amount += extra; // (#3368) combat 1 off: the added part lands unresisted
    const float unshielded = amount;
    amount = EliteShield_Absorb(a.elite, species[a.species].health, a.shieldHp, a.shieldHitAt, simClock, amount); // (#3355) Shielded: the barrier takes damage first
    if (const CreatureCue cue = CreatureSound_ShieldCue(a.shieldHp, unshielded - amount); cue != CreatureCue::Count) // (#5255)
        if (Planetoid* b = Planetoid::find(BodyIdOf(a.body))) CreatureCue_PlayAt(cue, b->toWorldD(a.pos));
    return amount;
}


// (#1226) An ooze cut (a slashing or piercing hit) splits in two: the half it loses becomes a second ooze beside it, of
// the same ore (two generations at most). Blunt hits don't split it, nor does anything while it burns.
int oozeSplits = 0;
void MaybeSplit(int i, DamageType type) {
    Animal& a = animals[i];
    const CreatureSpec* cs = Creature_Spec(species[a.species].id);
    if (!cs || !cs->split || (type != DamageType::Slash && type != DamageType::Pierce) || a.status.burn > 0.0f || a.generation >= 2 || a.health <= 6.0f) return;
    OozeOre(a);
    Animal b = a;
    b.health = a.health * 0.5f;
    a.health -= b.health;
    b.generation = ++a.generation;
    const Vector3 up = Vector3Normalize(a.pos.toFloat());
    const Vector3 side = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    b.pos = b.prevPos = a.pos + DVec3(side) * 0.9;
    b.netId = NetId_Allocate(NetKind::Animal);
    b.brain = BrainState{}; b.poise = PoiseState{}; b.knocked = false; b.knock = {}; b.hurtPending = false; b.carried.clear(); b.dealt.clear();
    animals.push_back(b);
    ++oozeSplits;
}

// (#3515) The departed hitter's loot lies where it fell: one pile per drop count and the gear, owned by `who`.
void DropPileAt(const std::string& body, const DVec3& pos, const std::string& who, const std::vector<std::pair<std::string, int>>& drops, const std::vector<InvSlot>& gear) {
    for (const auto& [item, n] : drops) { InvSlot st; st.id = item; st.centi = (int64_t)n * 100; Combat_DropFor(body, pos, st, who); }
    for (const InvSlot& g : gear) Combat_DropFor(body, pos, g, who);
}

// (#3474) A death by effect (burn, bleed, poison) or a blast: the last hitter gets the drops. A joined player's go through
// gAnimalKillCredit; no hitter (or the host's own) is the plain Kill.
void KillBy(int i, uint32_t session) {
    if (session != 0 && gAnimalKillCredit) {
        std::vector<std::pair<std::string, int>> drops; std::vector<InvSlot> gear;
        const uint64_t id = animals[i].netId;
        const std::string body = animals[i].body; // (#3515) a credit refused (the hitter left) leaves the loot where the animal fell
        const DVec3 pos = animals[i].pos;
        Kill(i, &drops, false, session, gAnimalSessionLevel ? gAnimalSessionLevel(session) : 0, &gear);
        if (!gAnimalKillCredit(session, id, drops, gear))
            DropPileAt(body, pos, gAnimalSessionName ? gAnimalSessionName(session) : std::string(), drops, gear);
    } else if (session == 0 && Headless() && !animals[i].hitLocal) Kill(i, nullptr, true); // (#3515) a dedicated server: no host player to credit
    else Kill(i);
}

// (#1223) One creature's strike on another: typed damage; the struck one learns who hit it (a creature turns on it, a plain
// animal runs); a kill leaves its loot on the ground.
void HitByCreature(int i, const DamageEvent& e, uint64_t attacker, Vector3 from) {
    Animal& a = animals[i];
    DamageEvent ef = e; // (#1227) at its face or not, from where the attacker stood
    { const CreatureSpec* fs = Creature_Spec(species[a.species].id);
      ef.fromFront = Vector3DotProduct(AnimalForward(a), Vector3Normalize(Vector3Subtract(from, a.pos.toFloat()))) > cosf((fs ? fs->shieldArcDeg : 60.0f) * DEG2RAD); }
    a.health -= TypedAmount(a, ef);
    if (const CreatureSpec* cs = Creature_Spec(species[a.species].id)) {
        a.hurtPending = true; a.hurtBy = attacker; a.hurtFrom = from;
        FxEvent(a, *cs, CreatureEvent::Hurt, BodyIdOf(a.body), a.pos.toFloat());
    } else { a.fleeTimer = 5.0f; a.fleeFrom = from; a.fleeFromPlayer = false; a.state = State::Flee; WildEvent(a, CreatureEvent::Hurt, BodyIdOf(a.body), a.pos.toFloat()); }
    if (a.health <= 0.0f) Kill(i, nullptr, true);
    else MaybeSplit(i, e.type); // (#1226)
}

// (#3355 PR B) The blast's share: every animal on b.body within b.radius of it but its source takes a heat hit that burns.
// The deaths found here are killed after the loop, looked up by net id (each Kill shifts the indices).
int ApplyBlastToAnimals(const Blast& b) {
    int hurt = 0;
    std::vector<uint64_t> dead;
    for (size_t j = 0; j < animals.size(); ++j) {
        Animal& a = animals[j];
        if (a.body != b.body || a.netId == b.source) continue;
        if ((a.pos - b.pos).length() > (double)b.radius) continue;
        DamageEvent e;
        e.amount = b.damage;
        e.type = DamageType::Heat;
        e.status = StatusKind::Burn;
        const float blast = TypedAmount(a, e);
        a.health -= blast;
        Contribute(a, b.hitSession, b.hitLocal, blast); // (#3421)
        a.status.burn = std::max(a.status.burn, b.burnS);
        ++hurt;
        if (a.health <= 0.0f) dead.push_back(a.netId);
    }
    for (uint64_t id : dead)
        for (size_t j = 0; j < animals.size(); ++j)
            if (animals[j].netId == id) { if (b.hitSession != 0 && gAnimalKillCredit) KillBy((int)j, b.hitSession); else if (b.hitLocal) Kill((int)j); else Kill((int)j, nullptr, true); break; }
    return hurt;
}

// (#3355 PR B) Resolve the queued blasts: creatures first, then players - the local one where here matches, every joined
// one through its client (gAnimalDamageRemote). Drained with std::move: a Kill inside adds to a fresh list, not this one.
void ResolveBlasts(Planetoid* here, Vector3 playerLocal) {
    while (!pendingBlasts.empty()) {
        auto list = std::move(pendingBlasts);
        pendingBlasts.clear();
        for (const Blast& b : list) {
            ApplyBlastToAnimals(b);
            DamageEvent e;
            e.amount = b.damage;
            e.type = DamageType::Heat;
            e.status = StatusKind::Burn;
            e.sourceId = b.source;
            // The local player is not in gAnimalTargets (that lists the joined players only): its place is playerLocal.
            if (here && here->name == b.body && Vector3Distance(playerLocal, b.pos.toFloat()) < b.radius) Combat_Damage(LocalSession(), e);
            for (const AnimalTarget& t : gAnimalTargets) {
                Planetoid* body = Planetoid::findNet(t.body);
                if (t.session == 0 || !body || body->name != b.body || Vector3Distance(t.local, b.pos.toFloat()) >= b.radius) continue;
                if (gAnimalDamageRemote) gAnimalDamageRemote(t.session, e);
            }
        }
    }
}

} // namespace

// (#3776) exported wrappers: the settler schedule walks on the A* search above.
void Animals_PathBegin(const Planetoid& body, const PlanetField& pf, Vector3 from, Vector3 goal, float height, float reachUp, float reachDown, int owner, long long frame) { PathBegin(body, pf, from, goal, height, reachUp, reachDown, owner, frame); }
bool Animals_PathStep(std::vector<Vector3>& out, long long frame) { return PathStep(out, frame); }
int Animals_PathPlanCount() { return gPathPlans; } // tests: searches started so far
int Animals_Frame() { return frameNo; }
bool Animals_PathBusy(long long frame) { return gSearch.active && frame - gSearch.lastFrame <= 30; } // older ones are dropped, as in the update
bool Animals_PathHeldBy(const Planetoid& body, int owner) { return gSearch.active && gSearch.owner == owner && gSearch.body == &body; }
void Animals_PathCancel(int owner) { if (gSearch.owner == owner) { gSearch.active = false; gSearch.body = nullptr; } }

// ---------------------------------------------------------------------------------------------

void Animals_Reset() { gMenace.clear(); Crit_Seed(0x5eed1234u); Animals_ResetCaveSpawns(); Projectiles_Reset(); animals.clear(); spawnedTiles.clear(); aimed = -1; gSearch.active = false; gSearch.body = nullptr; pendingBlasts.clear(); } // (#902: the search held the old world's body)
int Animals_Count() { return (int)animals.size(); }
Vector3 Animals_Position(int i) { return i >= 0 && i < (int)animals.size() ? animals[i].pos.toFloat() : Vector3{ 0, 0, 0 }; }
bool Animals_FrontHit(int i, Vector3 from) { // (#3433) host's e.fromFront for a joined hit: the same test MeleeFrame makes
    if (i < 0 || i >= (int)animals.size()) return false;
    const Animal& a = animals[i];
    const CreatureSpec* fs = Creature_Spec(species[a.species].id);
    return Vector3DotProduct(AnimalForward(a), Vector3Normalize(Vector3Subtract(from, a.pos.toFloat()))) > cosf((fs ? fs->shieldArcDeg : 60.0f) * DEG2RAD);
}
double Animals_LastUpdateMs() { return lastUpdateMs; }
int Animals_PennedCount() { return pennedNow; }
void Animals_SetThreats(bool on) { threatsOn = on; }
void Animals_SetNaturalSpawns(bool on) { naturalSpawns = on; }
void Animals_RefreshNow() { lastFireScan = -100.0; lastNightSpawn = -100.0; lastPenCheck = -100.0; }
int Animals_NightCount() { int n = 0; for (const Animal& a : animals) n += species[a.species].night ? 1 : 0; return n; }
bool Animals_IsFeed(const std::string& id) { LoadSpecies(); for (const Species& s : species) for (const std::string& d : s.diet) if (d == id) return true; return false; }
const std::string& Animals_Body(int i) { static const std::string none; return i >= 0 && i < (int)animals.size() ? animals[i].body : none; }
bool Animals_Wild(int i) { return i >= 0 && i < (int)animals.size() && species[animals[i].species].wild; }
bool Animals_Hostile(int i) { return i >= 0 && i < (int)animals.size() && species[animals[i].species].hostile; }
int Animals_AimedIndex() { return aimed >= 0 && aimed < (int)animals.size() ? aimed : -1; }
std::pair<std::string, std::string> Animals_SpeciesOf(int i) {
    LoadSpecies();
    if (i < 0 || i >= (int)animals.size() || animals[i].species < 0 || animals[i].species >= (int)species.size()) return {};
    const Species& s = species[animals[i].species];
    return { s.id, s.name };
}
int Animals_EliteOf(int index) { // (#3355) the elite modifier id of animal `index` (0: plain or out of range)
    return index >= 0 && index < (int)animals.size() ? animals[index].elite : 0;
}
float Animals_HealthOf(int index) { return index >= 0 && index < (int)animals.size() ? animals[index].health : 0.0f; } // (#3477) health of animal `index` (0 out of range)
double Animals_XpPaidOf(int index) { // (#3477) its Animal::xpPaid (0 out of range)
    return index >= 0 && index < (int)animals.size() ? animals[index].xpPaid : 0.0;
}
void Animals_SetXpPaid(int index, double paid) { // (#3477) no-op out of range
    if (index >= 0 && index < (int)animals.size()) animals[index].xpPaid = paid;
}
bool Animals_SpeciesStats(const std::string& id, float& health, float& walk, float& run) {
    LoadSpecies();
    const int i = SpeciesIndex(id);
    if (i < 0) return false;
    const Species& s = species[i];
    health = s.health;
    walk = s.walk;
    run = s.run;
    return true;
}
bool Animals_Aiming() { return aimed >= 0 || hitLatch || Animals_MeleeBusy(); }
int Animals_YoungCount() { int n = 0; for (const Animal& a : animals) n += a.age < 1.0f ? 1 : 0; return n; }

double Animals_BiteWindUp() { return kBiteWindUp; }
int Animals_MovesPicked(int kind) { return kind >= 0 && kind < (int)MoveKind::Count ? gMovesPicked[kind] : 0; }

std::vector<std::pair<std::string, std::string>> Animals_SpeciesList() {
    LoadSpecies();
    std::vector<std::pair<std::string, std::string>> out;
    for (const Species& s : species) out.push_back({ s.id, s.name });
    return out;
}

int Animals_Spawn(Scene& world, Planetoid& body, const std::string& id, Vector3 local, int count, bool young, float spread) {
    (void)world;
    const int si = SpeciesIndex(id);
    if (PlantedFault("animals-skip-lost-miner") && id == "lost_miner") return 0; // (#3715) planted fault: no lost miner spawns
    const auto* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (si < 0 || !pf) return 0;
    const Vector3 up = Vector3Normalize(local);
    Vector3 east, north;
    TangentFrame(up, east, north);
    uint32_t h = Hash((uint64_t)(local.x * 7.0f) ^ ((uint64_t)(local.z * 13.0f) << 20), (uint32_t)animals.size() + 17u);
    int made = 0;
    for (int k = 0; k < count; ++k) {
        const float r = spread >= 18.0f ? 4.0f + 14.0f * Rand01(h) : spread * Rand01(h), t = 2.0f * PI * Rand01(h);
        const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(up, pf->radius), Vector3Add(Vector3Scale(east, r * cosf(t)), Vector3Scale(north, r * sinf(t)))));
        Vector3 at; float e;
        if (!Ground(body, *pf, d, at, e)) continue;
        Animal a;
        a.species = si;
        a.body = body.name;
        a.pos = DVec3(at);
        a.heading = 2.0f * PI * Rand01(h);
        a.health = species[si].health;
        a.age = young ? 0.0f : 1.0f;
        a.rng = h ^ (uint32_t)(animals.size() * 7919u);
        a.timer = 1.0f + 4.0f * Rand01(h);
        a.settleIn = Rand01(h); // first ground check spread over a second: a herd spawned together doesn't all probe in one update (#476)
        a.productReady = WorldTime();
        a.netId = NetId_Allocate(NetKind::Animal);
        RollElite(a, body, EliteSource::Surface); // (#3355)
        animals.push_back(a);
        ++made;
    }
    return made;
}

uint64_t Animals_SpawnHaunt(Scene& world, const std::string& id, float dist) {
    return Animals_SpawnHauntAt(world, player.nearest, player.position, id, dist);
}
uint64_t Animals_SpawnHauntAt(Scene& world, Planetoid* here, const DVec3& worldPos, const std::string& id, float dist, uint32_t session) {
    const auto* pf = here ? dynamic_cast<const PlanetField*>(here->field.get()) : nullptr;
    const int si = SpeciesIndex(id);
    if (!pf || si < 0) return 0;
    (void)world;
    const Vector3 local = here->toLocalD(worldPos).toFloat(); // (body-local doubles, not render space: Plan 11 #1412)
    const Vector3 up = Vector3Normalize(local);
    Vector3 east, north;
    TangentFrame(up, east, north);
    uint32_t h = Hash((uint64_t)(local.x * 7.0f) ^ ((uint64_t)(local.z * 13.0f) << 20), (uint32_t)(WorldTime() * 10.0));
    for (int tries = 0; tries < 6; ++tries) { // a ring round the player: the first bearing with ground
        const float t = 2.0f * PI * Rand01(h);
        const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(up, pf->radius), Vector3Add(Vector3Scale(east, dist * cosf(t)), Vector3Scale(north, dist * sinf(t)))));
        Vector3 at; float e;
        if (!Ground(*here, *pf, d, at, e)) continue;
        Animal a;
        a.species = si;
        a.body = here->name;
        a.pos = DVec3(at);
        a.heading = t + PI; // facing the player
        a.health = species[si].health;
        a.rng = h ^ 0x5bd1e995u;
        a.productReady = WorldTime();
        a.haunt = true;
        a.hauntSession = session;
        a.netId = NetId_Allocate(NetKind::Animal);
        animals.push_back(a);
        gAiGridDirty = true;
        return a.netId;
    }
    return 0;
}

bool Animals_Despawn(uint64_t netId) {
    const int i = Animals_FindNet(netId);
    if (i < 0) return false;
    animals.erase(animals.begin() + i); gAiGridDirty = true;
    AimAfterErase(i);
    return true;
}

float Animals_DistanceToPlayer(uint64_t netId) {
    return Animals_DistanceTo(netId, player.nearest, player.position);
}
float Animals_DistanceTo(uint64_t netId, Planetoid* here, const DVec3& worldPos) {
    const int i = Animals_FindNet(netId);
    if (i < 0 || !here || animals[i].body != here->name) return -1.0f;
    return (float)(animals[i].pos - here->toLocalD(worldPos)).length(); // (doubles: 60 km out a float is ~4 mm coarse)
}

int Animals_Nearest(Vector3 local, float range) {
    int best = -1;
    float bestD = range;
    for (size_t i = 0; i < animals.size(); ++i) {
        const float d = Vector3Distance(animals[i].pos.toFloat(), local);
        if (d < bestD) { bestD = d; best = (int)i; }
    }
    return best;
}

// (#3340 diagnostics) While on, every hit on a hornhide is logged to stderr and kept: net id, amount, health after, SimTick.
static bool gHitTrace = false;
static int gHitTraceCount = 0;
static std::string gHitTraceLog;
static void TraceHit(const Animal& a, const char* what, float amount, float healthAfter, const char* extra) {
    if (!gHitTrace || species[a.species].id != "hornhide") return;
    const bool raw = std::string(what) != "Animals_HitEvent"; // (HitEvent calls Animals_Hit: count the one that takes the health)
    char line[200];
    snprintf(line, sizeof line, "[%s #%d] net=%llu amount=%.2f health=%.2f tick=%lld %s;", what, gHitTraceCount + (raw ? 1 : 0), (unsigned long long)a.netId, amount, healthAfter, (long long)SimTick(), extra);
    fprintf(stderr, "hornhide-hit-trace %s\n", line);
    gHitTraceLog += line;
    gHitTraceLog += ' ';
    if (raw) ++gHitTraceCount;
}
void Animals_HitTrace(bool on) { gHitTrace = on; gHitTraceCount = 0; gHitTraceLog.clear(); }
int Animals_HitTraceCount() { return gHitTraceCount; }
const std::string& Animals_HitTraceLog() { return gHitTraceLog; }

bool Animals_Hit(int i, float damage) {
    if (i < 0 || i >= (int)animals.size()) return false;
    Animal& a = animals[i];
    TraceHit(a, "Animals_Hit", damage, a.health - damage, "");
    a.hitLocal = true; a.hitSession = 0;
    a.health -= damage;
    Contribute(a, 0, true, damage); // (#3421)
    if (const CreatureSpec* cs = Creature_Spec(species[a.species].id)) {
        // (#1223) A creature: its brain hears who hit it (the local player) and decides (turn on them, retreat, run).
        a.hurtPending = true; a.hurtBy = kPlayerPercept; a.hurtFrom = a.pos.toFloat();
        FxEvent(a, *cs, CreatureEvent::Hurt, BodyIdOf(a.body), a.pos.toFloat());
    } else {
    WildEvent(a, CreatureEvent::Hurt, BodyIdOf(a.body), a.pos.toFloat()); // (#5255)
    // Hostile ones fight back until badly hurt; the rest run.
    a.fleeTimer = !species[a.species].hostile || a.health < 0.35f * species[a.species].health ? 5.0f : 0.0f;
    if (species[a.species].hostile && a.fleeTimer <= 0.0f) a.angryUntil = WorldTime() + 20.0;
    a.fleeFrom = a.pos.toFloat(); a.fleeFromPlayer = true; // refined to the player's position in the update
    a.state = State::Flee;
    }
    PlayerCue_Play(PlayerCue::HitMelee);
    if (a.health <= 0.0f) { Kill(i); return true; }
    return false;
}

// (#1215) A typed hit: through the species' resistances and armour (the 10% floor), its status effect, then the hit itself.
// RAYLIBGAME_COMBAT1=0: the amount as it is (today).
bool Animals_HitEvent(int i, const DamageEvent& e, float* dealtOut) {
    if (i < 0 || i >= (int)animals.size()) return false;
    const float amount = TypedAmount(animals[i], e); // (#1215, #1217; #1223: a creature's own resistances)
    if (dealtOut) *dealtOut = amount;
    { char x[80]; snprintf(x, sizeof x, "type=%d source=%llu raw=%.2f", (int)e.type, (unsigned long long)e.sourceId, e.amount); TraceHit(animals[i], "Animals_HitEvent", amount, animals[i].health, x); }
    const bool fell = Animals_Hit(i, amount);
    if (!fell) MaybeSplit(i, e.type); // (#1226) an ooze cut in two
    return fell;
}

const StatusState* Animals_Status(int i) { return i >= 0 && i < (int)animals.size() ? &animals[i].status : nullptr; } // (#1215 tests)
const PoiseState* Animals_Poise(int i) { return i >= 0 && i < (int)animals.size() ? &animals[i].poise : nullptr; } // (#1217 tests)

void Animals_NoteRemoteStrike(uint64_t netId, const RemoteHit& rh, float raw) { // (#3685) a held strike, resolved: as the strike site does
    const int i = Animals_FindNet(netId);
    if (i < 0 || !rh.known) return;
    Animal& a = animals[i];
    LoadSpecies();
    if (a.species < 0 || a.species >= (int)species.size()) return;
    const Species& s = species[a.species];
    const CreatureSpec* cs = Creature_Spec(s.id);
    if (cs && Creature_HasMoves(*cs)) Move_NoteBite(a.brain.mem, rh.parried, rh.dodged, rh.blocked, rh.dealt, raw);
    if (a.elite && rh.dealt > 0.0f) a.health = std::min(s.health, a.health + Elite_Leech(a.elite, rh.dealt, s.health, a.leeched));
}

bool Animals_StaggerNet(uint64_t netId, float seconds) { // (#3433) a joined player's parry staggers the attacker, as the local path does
    const int i = Animals_FindNet(netId);
    if (i < 0) return false;
    Animal& a = animals[i];
    LoadSpecies();
    if (a.poise.max <= 0.0f && a.species >= 0 && a.species < (int)species.size()) Poise_Init(a.poise, Poise_CreatureMax(species[a.species].health));
    const CreatureSpec* cs = a.species >= 0 && a.species < (int)species.size() ? Creature_Spec(species[a.species].id) : nullptr;
    Poise_Parry(a.poise, a.poise.max * PoiseTune::kParryPoiseShare, cs && cs->parryResist, seconds); // (#3686) a boss or heavy wears down under parries (host-side decision, no wire change)
    return true;
}

// (#2787) The masses and counter-magic data of animals.txt, and the push itself.
float Animals_MassOf(uint64_t netId) {
    const int i = Animals_FindNet(netId);
    return i < 0 ? -1.0f : CreaturePhys_MassAt(species[animals[i].species].phys.mass, animals[i].age);
}

bool Animals_PhysicsOf(uint64_t netId, CreaturePhysics& out) {
    const int i = Animals_FindNet(netId);
    if (i < 0) return false;
    out = species[animals[i].species].phys;
    out.mass = CreaturePhys_MassAt(out.mass, animals[i].age);
    return true;
}

bool Animals_Impulse(uint64_t netId, Vector3 dv) {
    const int i = Animals_FindNet(netId);
    if (i < 0 || gAnimalsReplicated) return false; // (a client's copy: the server pushes, and it hears the positions)
    Animal& a = animals[i];
    a.knock = Knock_Add(a.knock, dv);
    if (Vector3Length(a.knock) < KnockTune::kRest) return true;
    a.knocked = true;
    a.clinging = false; a.dropIn = -1.0f; // off the ceiling
    a.windUpAt = a.throwWindAt = -1.0; Motor_Cancel(a.brain.motor); // its attack is broken off
    a.path.clear(); a.detourTime = 0.0f;
    return true;
}

void Animals_BumpCaution(Scene& world, uint64_t netId, float seconds) { // (#3799) forbidden magic: witnesses of a cast grow wary
    (void)world; // only the flee timer rises: no scene state, no new fields, no save change
    if (seconds <= 0.0f) return;
    const int i = Animals_FindNet(netId);
    if (i < 0) return;
    animals[i].fleeTimer = std::max(animals[i].fleeTimer, seconds);
}

int Animals_FactionOf(uint64_t netId) { // (#3799)
    const int i = Animals_FindNet(netId);
    return i < 0 ? -1 : AnimalFaction(animals[i]);
}

float Animals_FleeTimerOf(uint64_t netId) { // (#3799 tests)
    const int i = Animals_FindNet(netId);
    return i < 0 ? -1.0f : animals[i].fleeTimer;
}

namespace {
constexpr double kBreedWait = 300.0; // s of world time between an animal's young
// (#3361) A fed animal. True when it was not fed before: only that feed pays Husbandry XP and takes the feeder's breed_speed
// off the rest of its wait (kept in lastBred, which saves), so topping up a fed animal gives neither.
bool FeedAnimal(Animal& a, double now, double breedSpeed) {
    const bool fresh = !a.fed;
    a.fed = true;
    a.followUntil = now + 30.0;
    a.fleeTimer = 0.0f;
    const double left = kBreedWait - (now - a.lastBred);
    if (fresh && left > 0.0 && breedSpeed > 1.0) a.lastBred -= left * (1.0 - 1.0 / breedSpeed);
    return fresh;
}
// (#3361) Wool, milk or eggs into inv, with the collector's animal_yield.
void TakeProduct(Animal& a, const Species& s, double now, Inventory& inv, const std::function<float(const char*)>& stat) {
    inv.add(s.product, SkillScaled(s.product == "wool" ? 2 : 1, "animal_yield", stat));
    a.productReady = now + s.regrow;
}
}

bool Animals_Feed(int i) {
    if (i < 0 || i >= (int)animals.size()) return false;
    Animal& a = animals[i];
    const Species& s = species[a.species];
    for (const std::string& food : s.diet)
        if (inventory.count(food) > 0 && inventory.remove(food, 1)) {
            if (FeedAnimal(a, WorldTime(), SkillStat("breed_speed")) && gSkillEvent) gSkillEvent("animal_feed", 1.0, Vector3{}); // (#3361)
            QuestBook_Count("feed");
            Audio_Play(Sfx::AnimalFeed, 0.4f, 1.3f);
            return true;
        }
    std::string want;
    for (const std::string& f : s.diet) want += (want.empty() ? "" : " or ") + f;
    // (#4024) What it would eat reads by caption at the creature, not by toast.
    Planetoid* b = Planetoid::find(BodyIdOf(a.body));
    const DVec3 at = b ? b->toWorldD(DVec3(a.pos)) : DVec3(a.pos);
    Subtitles_Event(TextFormat("The %s eats %s", s.name.c_str(), want.c_str()), true, b ? &at : nullptr, Audio_GetListener());
    return false;
}

const char* Animals_ShotCaption(uint8_t shot, bool parried, bool dodged, bool blocked) {
    const bool dart = shot == (uint8_t)ProjKind::Dart + 1;
    if (parried) return dart ? "You parry a dart" : "You parry a thrown stone";
    if (dart) return dodged ? "You dodge a dart" : blocked ? "Your shield takes a dart" : "A dart hits you!";
    return dodged ? "You dodge a thrown stone" : blocked ? "Your shield takes a thrown stone" : shot == (uint8_t)ProjKind::Spear + 1 ? "A spear hits you!" : "A thrown stone hits you!";
}

// ---- (#1225) Thrown projectiles and humanoid creatures ----
// A creature's throw (a rock or spear) flies on a ballistic arc under the planet's pull (~9.8 m/s^2 along the local down),
// hits the first player whose body it passes within 0.45 m of (through Combat_Damage: a raised shield facing it blocks; a
// dodge passes through; never parried), and stops in rock. Gone after 6 s. The flight is the projectile core's (#1221,
// projectiles.h); the rules of a creature shot's hits are here (listener 0).
namespace {
int projectileHits = 0, projectilesThrown = 0;
Animals_LastShot lastShot; // (#3296) read-only snapshot of the last throw (tests read it via Animals_LastShotInfo)
// (#5255) Creature shots not yet heard going past the listener.
std::vector<uint32_t> unheardShots;
void ShotLaunched(uint32_t id, const Planetoid& b, const DVec3& from, ProjKind kind) {
    CreatureCue_PlayAt(kind == ProjKind::Dart ? CreatureCue::ShotDart : kind == ProjKind::Spear ? CreatureCue::ShotSpear : CreatureCue::ShotStone, b.toWorldD(from));
    if (unheardShots.size() < 64) unheardShots.push_back(id);
}
void HearShotsPass() {
    const float range = 4.0f; // m: close enough to hear it go by (GUESS)
    for (size_t k = 0; k < unheardShots.size();) {
        DVec3 pos;
        const Planetoid* b = Projectiles_Where(unheardShots[k], pos) ? Planetoid::findNet(Projectiles_BodyOf(unheardShots[k])) : nullptr;
        if (b) {
            const DVec3 at = b->toWorldD(pos);
            if ((float)(at - Audio_GetListener().pos).length() >= range) { ++k; continue; }
            CreatureCue_PlayAt(CreatureCue::ShotPass, at);
        }
        unheardShots.erase(unheardShots.begin() + k); // heard, or gone
    }
}
// A projectile's hit on a player (local or remote, #1856 M2: a remote player's was blunt for spears and darts too), from `from`.
DamageEvent ProjectileDamage(const ProjHit& h, const DVec3& from) {
    DamageEvent e;
    e.amount = h.damage * Difficulty_ThreatScale();
    e.kind = DamageKind::Projectile; e.type = h.kind != ProjKind::Stone ? DamageType::Pierce : DamageType::Blunt;
    e.parryable = true; e.hasSource = true; e.source = from; // (#1776) a parry turns it (no damage, no stagger)
    e.knockback = 2.0f; e.sourceId = h.owner;
    e.shot = (uint8_t)((uint8_t)h.kind + 1); // (#3907)
    if (h.addedAmount > 0.0f) { e.extraAmount = h.addedAmount * Difficulty_ThreatScale(); e.extraType = h.addedType; } // (#3386) a shot that carries added damage hits a player with it too
    return e;
}

// Listener 0: a creature shot's events. A player hit hurts them (the local one here, a remote one through its client);
// every end of a server's shot goes to its clients (#1343).
ProjNext CreatureShotEvent(const ProjHit& h) {
    if ((h.what == ProjEvent::Terrain || h.what == ProjEvent::Part) && CreatureSound_FromCreature(h.owner)) // (#5255) a client's copy too; players' shots fly here as well on a client
        if (const Planetoid* b = Planetoid::findNet(h.body)) CreatureCue_PlayAt(CreatureCue::ShotImpact, b->toWorldD(h.pos));
    if (!h.authoritative) return ProjNext::Stop; // (a client's copy: the server decides)
    if (h.what == ProjEvent::Player) {
        Planetoid* body = Planetoid::findNet(h.body);
        const DVec3 from = body ? body->toWorldD(h.from) : h.from;
        const DamageEvent e = ProjectileDamage(h, from);
        if (h.session == 0) {
            const DamageResult r = Combat_Damage(LocalSession(), e);
            CreatureCue_Play(CreatureSound_ShotCue(r.parried, r.dodged, r.blocked)); // (#5255)
            // (#4024) The hit on you reads by caption from where the shot came, not by toast.
            Subtitles_Event(Animals_ShotCaption(e.shot, r.parried, r.dodged, r.blocked), true, &from, Audio_GetListener());
        } else if (gAnimalDamageRemote) gAnimalDamageRemote(h.session, e);
        ++projectileHits;
    }
    if (gNetRole == NetRole::Host && fxEnded.size() < 128) fxEnded.push_back(h.id);
    return ProjNext::Stop;
}

void ThrowAt(const std::string& body, Vector3 from, Vector3 target, float damage, uint64_t owner, bool spear, float speed = 16.0f, bool dart = false, Vector3 targetVel = { 0, 0, 0 }, uint32_t* aimRng = nullptr) {
    Planetoid* b = nullptr;
    for (Planetoid* p : Planetoid::All()) if (p->name == body) { b = p; break; }
    if (!b) return;
    Vector3 vel;
    // (#3296) A creature that aims (aimRng given) leads a moving target and then errs by its difficulty's sigma; without one
    // (a beast, an instinct) the shot goes straight at the point, as before.
    const float g = 9.81f * Fluid::GravityScale(*b); // m/s^2 under this body's gravity
    const Vector3 up = Vector3Normalize(from);
    Vector3 aimAt = aimRng ? Throw_Lead(from, target, targetVel, up, speed, g) : target;
    Throw_Aim(from, aimAt, up, speed, g, vel); // (the pull it will fly under)
    if (aimRng) {
        float yaw, pitch;
        Aim_Error(*aimRng, Aim_SigmaDeg(worldDifficulty), yaw, pitch);
        vel = Aim_Apply(vel, up, yaw, pitch);
    }
    lastShot = { true, aimRng != nullptr, from, target, targetVel, vel, speed }; // (#3296) final vel, before spawning
    ProjSpawn s;
    s.body = b->netId; s.pos = DVec3(from); s.vel = vel; s.kind = dart ? ProjKind::Dart : spear ? ProjKind::Spear : ProjKind::Stone;
    s.owner = owner; s.damage = damage; s.listener = 0;
    const uint32_t id = Projectiles_Spawn(s);
    ShotLaunched(id, *b, s.pos, s.kind); // (#5255)
    if (gNetRole == NetRole::Host && fxShots.size() < 128) // (#1343) its clients fly it too
        fxShots.push_back({ id, b->netId, DVec3(from), vel, (uint8_t)(dart ? 2 : spear ? 1 : 0), owner });
    ++projectilesThrown;
}

void StepProjectiles(Scene& world, float dt) {
    static bool listening = false;
    if (!listening) { listening = true; Projectiles_SetListener(0, CreatureShotEvent); }
    Projectiles_Step(world, dt);
    HearShotsPass(); // (#5255)
}

void DrawProjectiles(Scene& world) { Projectiles_Draw(world); }
} // namespace


// (#1343, #1364) The host: what happened since the last call (shots launched, shots ended, creature events), moved out.
void Animals_TakeFx(MsgCreatureFx& out) {
    out.shots.swap(fxShots); fxShots.clear();
    out.ended.swap(fxEnded); fxEnded.clear();
    out.events.swap(fxEvents); fxEvents.clear();
}
// (#1222) A player's shot on the host goes to the clients with the creatures' (one flight path), and its end.
void Animals_FxShot(uint32_t id, uint64_t body, const DVec3& pos, Vector3 vel, ProjKind kind, uint64_t owner) {
    if (gNetRole == NetRole::Host && fxShots.size() < 128) fxShots.push_back({ id, body, pos, vel, (uint8_t)kind, owner });
}
void Animals_FxEnded(uint32_t id) { if (gNetRole == NetRole::Host && fxEnded.size() < 128) fxEnded.push_back(id); }

// (#1343, #1364) A client: the server's shots fly here too (a flight only: hits are the server's), ended ones go, and creature
// events reach this machine's hook (the sounds and captions, #1363).
void Animals_ApplyFx(const MsgCreatureFx& m) {
    LoadSpecies();
    for (const MsgCreatureFx::Shot& s : m.shots) {
        const Planetoid* b = Planetoid::findNet(s.body);
        if (!b) continue;
        // (#2682) our own shot: it flies here already (Ranged_Frame); the server's copy only tells us its id
        if (s.owner && s.owner == gFireSession && Ranged_Predictor().Claim(s.id, s.kind, SimTime())) continue;
        ProjSpawn p;
        p.body = s.body; p.pos = s.pos; p.vel = s.vel;
        p.kind = s.kind < Proj_KindCount() ? (ProjKind)s.kind : ProjKind::Stone; // (#1222: a projectiles.txt row; players' shots too)
        p.owner = s.owner; p.id = s.id; p.listener = 0; p.authoritative = false; // (a flight only)
        Projectiles_End(s.id); // (#2786) a resent shot (a bounce) replaces the copy flying here
        Projectiles_Spawn(p);
        if (CreatureSound_FromCreature(s.owner)) ShotLaunched(s.id, *b, s.pos, p.kind); // (#5255) players' shots sound in ranged.cpp
    }
    for (uint32_t id : m.ended) {
        const uint32_t ours = Ranged_Predictor().Ended(id); // (#2682) the server's end of our own shot ends ours
        Projectiles_End(ours ? ours : id);
    }
    for (const MsgCreatureFx::Event& e : m.events) {
        if (e.species >= species.size()) continue;
        const CreatureSpec* cs = Creature_Spec(species[e.species].id);
        const Planetoid* b = Planetoid::findNet(e.body);
        if (cs && b) { Creature_Event(*cs, (CreatureEvent)e.kind, b->id, e.pos.toFloat()); CaveAlertCaption(*cs, species[e.species].name, (CreatureEvent)e.kind, b->id, e.pos.toFloat()); }
        else if (b && CreatureSound_PassiveVoice(species[e.species].id) && gCreatureEvent) // (#5255) wildlife has no row
            gCreatureEvent(species[e.species].id, (CreatureEvent)e.kind, b->id, e.pos.toFloat(), std::string());
    }
}

void Animals_LastShotInfo(Animals_LastShot* out) { if (out) *out = lastShot; }
int Animals_ProjectilesThrown() { return projectilesThrown; }
int Animals_ProjectileHits() { return projectileHits; }

namespace {
// (#1698) A body-local double point in render space: through the body's double path, not its float toWorld (at planet scale a
// float local has ~4 mm steps, and the animal stepped with it).
Vector3 RenderPos(const Scene& world, const Planetoid& body, const DVec3& local) { return (body.toWorldD(local) - world.renderOrigin).toFloat(); }
}

// (#1225) Torches carried by creatures (torch=1): a warm light each, for the frame's local lights (render space).
void Animals_AddLights(Scene& world) {
    for (const Animal& a : animals) {
        const CreatureSpec* cs = Creature_Spec(species[a.species].id);
        if (cs && cs->ranged && cs->dart && a.throwWindAt >= 0.0) { // (#1228) a sentinel charging: its eye lights the room red
            if (Planetoid* sb = BodyNamed(world, a.body)) {
                const float ch = std::clamp((float)((simClock - a.throwWindAt) / std::max(0.1f, cs->throwWindUp)), 0.0f, 1.0f);
                LocalLight L; L.position = RenderPos(world, *sb, a.pos + DVec3(Vector3Normalize(a.pos.toFloat())) * 1.0); L.range = 4.0f + 4.0f * ch;
                L.color = { 1.0f, 0.3f + 0.5f * ch, 0.2f + 0.5f * ch }; L.intensity = 0.6f + 1.2f * ch;
                if (Vector3Distance(L.position, world.camera.position) < 70.0f) world.localLights.push_back(L);
            }
            continue;
        }
        if (!cs || !cs->torch || a.thrower) continue; // (the thrower's hands hold stones)
        Planetoid* body = BodyNamed(world, a.body);
        if (!body) continue;
        const Vector3 w = RenderPos(world, *body, a.pos + DVec3(Vector3Normalize(a.pos.toFloat())) * 1.5);
        if (Vector3Distance(w, world.camera.position) > 70.0f) continue;
        LocalLight L;
        L.position = w; L.range = 9.0f; L.color = { 1.0f, 0.62f, 0.32f }; L.intensity = 1.3f;
        world.localLights.push_back(L);
    }
}

// ---- (#1223) Cave creatures: spawning ----
// Every 2 s around each interest centre (players) on a planet with graph caves: the cave segments within 64 m give spawn
// sites (their floors, found down from the axis), each with its depth, light and whether an entrance is near. Each cave
// species (creatures.txt habitat=cave or mouth) fills each 64 m chunk where it fits up to its cap on the first visit, then
// adds one every respawn seconds while below it; a species with nests gets a nest in a chunk's large chamber, and once that
// nest is destroyed the chunk stays clear (decided). None on peaceful, none inside claims, none within 24 m of the player.
namespace {
struct ChunkId { int x, y, z, species; bool operator<(const ChunkId& o) const { return std::tie(x, y, z, species) < std::tie(o.x, o.y, o.z, o.species); } };
std::map<ChunkId, SpawnChunk> spawnChunks;
double lastCaveSpawn = -1e9;
int caveSpawned = 0, caveSites = 0;
int lurkerDrops = 0; // (#1224) drops that landed on a player (tests)
int thefts = 0;      // (#1225) piles taken by thieves (tests)

ChunkId ChunkOf(Vector3 p, int si) {
    return { (int)floorf(p.x / SpawnTune::kChunk), (int)floorf(p.y / SpawnTune::kChunk), (int)floorf(p.z / SpawnTune::kChunk), si };
}

// (#1633) Populations: a cave creature (cave or mouth habitat, and the nests) belongs to the chunk of its home, wherever it
// has wandered (one that chased the player out was no longer counted, so its chunk spawned another every respawn: a save
// gathered 294 around the spawn). Around each player a species also has an area budget, and creatures far from every
// player are let go (their chunk fills again on the next visit).
bool CavePopulation(int si) {
    if (si < 0 || si >= (int)species.size()) return false;
    if (species[si].id == "creature_nest") return true;
    const CreatureSpec* c = Creature_Spec(species[si].id);
    return c && (c->habitat == Habitat::Cave || c->habitat == Habitat::Mouth);
}
ChunkId HomeChunk(const Animal& a) { return ChunkOf(a.hasHome ? a.home : a.pos.toFloat(), a.species); }
// (#1740) The cave-creature lifecycle (user rules): spawn only for an underground player, 24-64 m away, unseen, dark; gone home
// past 96 m and back one at a time; ordinary cave creatures not saved. RAYLIBGAME_CAVE_LIFECYCLE=0: the rules before (A/B).
bool CaveLifecycleOn() { static const bool on = !(getenv("RAYLIBGAME_CAVE_LIFECYCLE") && getenv("RAYLIBGAME_CAVE_LIFECYCLE")[0] == '0'); return on; }
// (#1717) RAYLIBGAME_CAVE_SETTLE=0: the old settle (a cave creature off its feet could be put on the surface; A/B)
bool CaveSettleFix() { static const bool on = !(getenv("RAYLIBGAME_CAVE_SETTLE") && getenv("RAYLIBGAME_CAVE_SETTLE")[0] == '0'); return on; }
namespace PopTune {
    constexpr float kAreaRange = 128.0f;  // the area budget's radius around a player (GUESS)
    constexpr int kAreaPerSpecies = 8;    // at most this many of one cave species within it (GUESS: four chunks' worth)
    constexpr float kReleaseRange = 320.0f; // farther than this from every player (past the 300 m simulation): let go
}
bool gPopulationCleanup = false; // set by a load: trim the loaded cave creatures once (Animals_Update)

// (#1227) No rock within 40 m over a body-local point (2 m steps): under the open sky.
// (#1227) The creature facing rules (wind-up holds facing, a turn rate, strikes only in front); RAYLIBGAME_CREATURE_TURN=0: off (A/B).
static int CreatureTurnMask() { static const int m = getenv("RAYLIBGAME_CREATURE_TURN") ? atoi(getenv("RAYLIBGAME_CREATURE_TURN")) : 7; return m; } // bits: 1 the wind-up hold, 2 the turn rate, 4 strikes in front only
static bool CreatureTurnRules() { return CreatureTurnMask() != 0; }
// (#1649) Column probes (open sky over a point, no roof within reach) cached per 1 m cell for a few seconds: a crowd asked
// them every step (20-79 density samples each; a lurker idling in the open searched for a ceiling every step).
namespace ColumnCache {
    constexpr double kKeep = 3.0; // s (sim time): a dug or built column is seen within this
    std::unordered_map<uint64_t, std::pair<bool, double>> cells;
    uint64_t Key(const Planetoid& body, Vector3 p, uint64_t kind) {
        const uint64_t x = (uint64_t)(int64_t)floorf(p.x) & 0xFFFFF, y = (uint64_t)(int64_t)floorf(p.y) & 0xFFFFF, z = (uint64_t)(int64_t)floorf(p.z) & 0xFFFFF;
        return (x | (y << 20) | (z << 40) | (kind << 60)) ^ ((uint64_t)(uintptr_t)&body * 0x9E3779B97F4A7C15ull);
    }
    std::mutex m; // (#1650 slice 3) the step's probes run on worker threads too: the map under a lock, the probe outside it
    template <class F> bool Get(const Planetoid& body, Vector3 p, uint64_t kind, F probe) {
        const double now = SimTime();
        const uint64_t key = Key(body, p, kind);
        {
            std::lock_guard<std::mutex> lk(m);
            if (cells.size() > 200000) cells.clear();
            auto it = cells.find(key);
            if (it != cells.end() && now - it->second.second <= kKeep) return it->second.first;
        }
        const bool v = probe();
        std::lock_guard<std::mutex> lk(m);
        cells[key] = { v, now };
        return v;
    }
}
static bool OpenSkyOver(const Planetoid& body, Vector3 p) {
    return ColumnCache::Get(body, p, 0, [&] {
        const Vector3 up = Vector3Normalize(p);
        for (float h = 2.0f; h <= 40.0f; h += 2.0f) if (body.densityAt(Vector3Add(p, Vector3Scale(up, h))) >= ISO_LEVEL) return false;
        return true;
    });
}

// (#1650 slice 3) The step in three passes: the update loop decides and records each mover's step (a MoveReq); the
// terrain probes for all of them run in parallel (each request reads only the terrain, the parts and its own record);
// then the results are applied in the loop's order on the main thread (path plans, positions, the stuck rule). Same
// results whatever the threads: a request never reads another's. RAYLIBGAME_AI_THREADS=0: the probes on one thread.
struct MoveReq {
    uint64_t net = 0;
    const Planetoid* body = nullptr; const PlanetField* field = nullptr;
    Vector3 east{}, north{}, curPos{}; DVec3 pos{};
    float stepLen = 0.0f, height = 0.0f, reachUp = 0.0f, reachDown = 0.0f, speed = 0.0f, step = 0.0f, heading = 0.0f, detourSide = 0.0f, sizeX = 0.0f;
    bool leashed = false, outside = false, steer = false, closeHunt = false; // closeHunt (#1717): sidesteps only, no flip
    Vector3 goalPt{};
    uint32_t rng = 1;
};
struct MoveRes {
    bool ok0 = false; Vector3 at0{}; DVec3 next0{};          // the step straight on
    bool detourTried = false, detourOk = false;              // the detour (steering and blocked), as the serial code ran it
    float detourSideInit = 0.0f, detourTurn = 0.0f, detourSide = 0.0f; uint32_t rngAfter = 1; Vector3 atD{}; DVec3 nextD{};
};
// One step's probe along `heading` (the old tryStep): ground within reach, room for the body, no part in the way, a leashed
// cave creature not stepping out under the open sky.
bool ProbeStep(const MoveReq& r, float heading, Vector3& at, DVec3& nextPos) {
    const Vector3 fwd = Vector3Add(Vector3Scale(r.east, cosf(heading)), Vector3Scale(r.north, sinf(heading)));
    const DVec3 target = r.pos + DVec3(fwd) * (double)r.stepLen; // the stride is added in doubles (#1698)
    const Vector3 nd = Vector3Normalize(target.toFloat());
    float e;
    if (!Ground(*r.body, *r.field, nd, at, e, Vector3Length(r.curPos), r.reachUp, r.reachDown)) return false;
    nextPos = target * (Vector3Length(at) / target.length()); // the probe gives the height; the sideways position stays double
    return r.body->densityAt(Vector3Add(at, Vector3Scale(nd, r.height * 0.8f))) < ISO_LEVEL + kRockMargin &&
           !BlockedAlong(*r.body, r.curPos, at, r.height) &&
           !(r.leashed && !r.outside && OpenSkyOver(*r.body, at)); // (#1227) a cave creature doesn't step out under the sky
}
// The straight step, and the detour a blocked steering creature would take (its side from a copy of its random state: the
// real one moves only if the detour is used, pass 3).
void ProbeMove(const MoveReq& r, MoveRes& o) {
    o.ok0 = ProbeStep(r, r.heading, o.at0, o.next0);
    if (o.ok0 || !r.steer) return;
    o.detourTried = true;
    uint32_t rng = r.rng;
    float side0 = r.detourSide;
    if (side0 == 0.0f) side0 = Rand01(rng) < 0.5f ? 1.0f : -1.0f;
    o.detourSideInit = side0; o.rngAfter = rng;
    for (float turn : { 0.5f, 1.0f, 1.6f, 2.2f, 3.1f }) {
        if (r.closeHunt && turn > 1.05f) break; // (#1717) close in on its prey: sidesteps only
        for (float side : { side0, -side0 })
            if (!o.detourOk && ProbeStep(r, r.heading + side * turn, o.atD, o.nextD)) { o.detourOk = true; o.detourTurn = turn; o.detourSide = side; }
    }
}
// Work items 0..n-1 on the main thread and up to 6 pool workers: the main thread takes items too, so it never waits on a
// worker still busy with a chunk build, only on items already started. Late helpers find nothing left and return.
template <class F> void AiParallelFor(int n, F f) {
    static const bool on = !(getenv("RAYLIBGAME_AI_THREADS") && getenv("RAYLIBGAME_AI_THREADS")[0] == '0');
    if (!on || n < 24) { for (int k = 0; k < n; ++k) f(k); return; }
    struct Shared { std::atomic<int> next{ 0 }, done{ 0 }; int n = 0; std::function<void(int)> fn; };
    auto sh = std::make_shared<Shared>();
    sh->n = n; sh->fn = f;
    constexpr int kChunk = 8;
    auto work = [sh] {
        for (int k; (k = sh->next.fetch_add(kChunk)) < sh->n;) {
            const int e = std::min(k + kChunk, sh->n);
            for (int j = k; j < e; ++j) sh->fn(j);
            sh->done.fetch_add(e - k);
        }
    };
    const int helpers = std::min(6, n / kChunk - 1);
    for (int h = 0; h < helpers; ++h) WorldJobs().submit(-1e30f, work);
    work();
    while (sh->done.load() < n) std::this_thread::yield();
}

// An animal placed at a body-local point as it is (a cave floor), not dropped from above as Animals_Spawn does.
uint64_t SpawnAt(Planetoid& body, int si, Vector3 at, uint32_t seed, const SpawnSite* site = nullptr) {
    Animal a;
    a.species = si;
    a.body = body.name;
    a.pos = a.prevPos = DVec3(at);
    a.home = at; a.hasHome = true; // (#1227) the leash's anchor
    a.heading = 2.0f * PI * Rand01(seed);
    a.health = species[si].health;
    a.age = 1.0f;
    a.rng = seed ^ (uint32_t)(animals.size() * 7919u);
    a.timer = 1.0f + 4.0f * Rand01(seed);
    a.settleIn = 1.0f;
    a.productReady = WorldTime();
    a.netId = NetId_Allocate(NetKind::Animal);
    RollElite(a, body, EliteSourceForSite(site)); // (#3355)
    animals.push_back(a);
    return a.netId;
}

// (#1740) The light grid's level 1 m over a cave site's floor, and whether the site is dark with it (Animals_CaveSiteDark).
int CaveSiteGridLevel(const Planetoid& body, Vector3 floor, Vector3 up) { return LightLevel_At(body, Vector3Add(floor, Vector3Scale(up, 1.0f))).level; }
bool CaveSiteDarkAt(Vector3 floor, int gridLevel) {
    Vector3 lit{};
    return !NearFire(floor, SpawnTune::kDarkFromLight, lit) && gridLevel <= SpawnTune::kDarkLevel;
}

void SpawnCaveCreatures(Planetoid& body, const PlanetField& f, Vector3 centre, Vector3 player) {
    std::vector<std::pair<int, const CreatureSpec*>> kinds;
    for (const CreatureSpec& c : Creature_All())
        if ((c.habitat == Habitat::Cave || c.habitat == Habitat::Mouth) && (!body.profile || body.profile->allowsCreature(c.id))) { // (#1274) the world file's creatures
            const int si = SpeciesIndex(c.id); if (si >= 0) kinds.push_back({ si, &c });
        }
    if (kinds.empty()) return;
    // (#1740, user rules) Only for a player who is underground (rock over their head): walking the surface over caves spawned
    // creatures 200 m down that nobody met, simulated and saved. Sites 24-64 m away in 3D, out of the player's sight, dark.
    if (CaveLifecycleOn() && OpenSkyOver(body, Vector3Add(player, Vector3Scale(Vector3Normalize(player), 1.6f)))) return;
    const float R = SpawnTune::kChunk;
    // Within 64 m sideways of the player, down to 200 m under them (caves run deep under a surface player) and 30 m over;
    // (#1740) within 64 m in 3D.
    const float kDown = CaveLifecycleOn() ? SpawnTune::kMaxFromPlayer : 200.0f, kUp = CaveLifecycleOn() ? SpawnTune::kMaxFromPlayer : 30.0f;
    const Vector3 cu = Vector3Normalize(centre);
    const Vector3 lo = Vector3SubtractValue(centre, kDown), hi = Vector3AddValue(centre, kDown);
    const Vector3 eye = Vector3Add(player, Vector3Scale(Vector3Normalize(player), 1.6f));
    int nSeen = 0, nLit = 0;
    std::vector<PlanetField::CaveSpan> spans;
    std::vector<PlanetField::CaveEntrance> ents;
    f.caveSpansNear(lo, hi, spans);
    f.caveEntrancesNear(Vector3SubtractValue(lo, 20.0f), Vector3AddValue(hi, 20.0f), ents);
    std::vector<SpawnSite> sites;
    int nSolid = 0, nNoFloor = 0, nNear = 0, nClaim = 0, nFar = 0, nSky = 0;
    for (const PlanetField::CaveSpan& sp : spans) {
        if (sp.kind == 2) continue; // rubble is solid
        const float len = Vector3Distance(sp.a, sp.b);
        const int n = std::max(1, (int)(len / 12.0f));
        for (int k = 0; k < n; ++k) {
            const float t = (k + 0.5f) / n;
            const Vector3 axis = Vector3Lerp(sp.a, sp.b, t);
            { const Vector3 rel = Vector3Subtract(axis, centre); const float v = Vector3DotProduct(rel, cu);
              if (Vector3Length(Vector3Subtract(rel, Vector3Scale(cu, v))) > R || v < -kDown || v > kUp) { ++nFar; continue; } }
            const float r = sp.ra + (sp.rb - sp.ra) * t;
            const Vector3 up = Vector3Normalize(sp.up);
            if (body.densityAt(axis) >= ISO_LEVEL) { ++nSolid; continue; }          // the axis itself in rock (a squeezed span): no room
            Vector3 floor{}; bool found = false;
            for (float d = 0.25f; d <= r + 2.0f; d += 0.25f) {
                const Vector3 q = Vector3Subtract(axis, Vector3Scale(up, d));
                if (body.densityAt(q) >= ISO_LEVEL) { floor = Vector3Add(q, Vector3Scale(up, 0.25f)); found = true; break; }
            }
            if (!found || body.densityAt(Vector3Add(floor, Vector3Scale(up, 1.0f))) >= ISO_LEVEL) { ++nNoFloor; continue; } // no headroom
            if (Vector3Distance(floor, player) < SpawnTune::kMinFromPlayer) { ++nNear; continue; }
            const int gridLevel = CaveSiteGridLevel(body, floor, up); // (#1740) read once: the dark rule and the site's light
            if (CaveLifecycleOn()) { // (#1740)
                if (Vector3Distance(floor, player) > SpawnTune::kMaxFromPlayer) { ++nFar; continue; }
                if (!CaveSiteDarkAt(floor, gridLevel)) { ++nLit; continue; }
                // Out of the player's sight: rock somewhere on the line from their eye to the site (1 m steps).
                const Vector3 at = Vector3Add(floor, Vector3Scale(up, 1.0f));
                const float len = Vector3Distance(eye, at);
                bool hidden = false;
                for (float t = 1.0f; t < len - 0.5f && !hidden; t += 1.0f) hidden = body.densityAt(Vector3Lerp(eye, at, t / len)) >= ISO_LEVEL;
                if (!hidden) { ++nSeen; continue; }
            }
            if (Claims_At(body.name, floor)) { ++nClaim; continue; } // never inside claimed land
            SpawnSite s;
            s.floor = floor; s.up = up; s.kind = sp.kind; s.radius = r;
            const Vector3 dir = Vector3Normalize(floor);
            s.depth = f.radius + f.elevation(dir) - Vector3Length(floor);
            for (const PlanetField::CaveEntrance& e : ents) if (Vector3Distance(e.at, floor) < 20.0f) { s.nearMouth = true; break; }
            // (#1592) Under rock? The depth is the smooth field surface over the floor, so a span through an outcrop, an eroded
            // valley or an opened roof put "deep" sites on open ground: lurkers on an Alpine outcrop, slimes on the grass,
            // the Lost Miner walking the surface by day. Up from the floor in 2 m steps to 80 m: no rock, open sky.
            s.openSky = true;
            for (float h = 2.0f; h <= 80.0f; h += 2.0f)
                if (body.densityAt(Vector3Add(floor, Vector3Scale(up, h))) >= ISO_LEVEL) { s.openSky = false; break; }
            if (s.openSky) ++nSky;
            s.light = SpawnSite_Light(s.nearMouth, s.depth, s.openSky, gridLevel); // (#1740) the light grid's level there
            s.region = (uint8_t)Underground_RegionAt(f, floor); // (#1740) creatures.txt region=
            s.wet = f.caveWetColumn(dir, f.elevation(dir)) > 0.3f; // (#1226) wet karst: by the cave water, the sumps
            sites.push_back(s);
        }
    }
    caveSites = (int)sites.size();
    if (getenv("RAYLIBGAME_CAVE_SPAWN_LOG")) printf("cave spawn: spans %d, far %d, solid %d, no floor %d, near %d, claimed %d, sites %d (%d under open sky), seen %d, lit %d\n", (int)spans.size(), nFar, nSolid, nNoFloor, nNear, nClaim, caveSites, nSky, nSeen, nLit);
    if (sites.empty()) return;
    const int nestSi = SpeciesIndex("creature_nest");
    const double now = SimTime();
    for (const auto& kv : kinds) {
        const int si = kv.first; const CreatureSpec& c = *kv.second;
        std::map<ChunkId, std::vector<const SpawnSite*>> byChunk;
        for (const SpawnSite& s : sites) if (Spawn_Fits(c, s)) byChunk[ChunkOf(s.floor, si)].push_back(&s);
        for (auto& ck : byChunk) {
            SpawnChunk& ch = spawnChunks[ck.first];
            int alive = 0, inArea = 0;
            for (const Animal& a : animals) {
                if (a.species != si || a.body != body.name) continue;
                const ChunkId id = HomeChunk(a); // (#1633) by its home, wherever it wandered
                alive += !(id < ck.first) && !(ck.first < id);
                inArea += Vector3Distance(a.pos.toFloat(), centre) < PopTune::kAreaRange ? 1 : 0;
            }
            if (c.nests && nestSi >= 0) {
                if (!ch.hasNest) // (#1859) one nest a chunk: another nesting species' there already is this one's too (two stood in one spot)
                    for (const auto& [id, other] : spawnChunks)
                        if (other.hasNest && id.x == ck.first.x && id.y == ck.first.y && id.z == ck.first.z && id.species != si) {
                            ch.nest = other.nest; ch.hasNest = true; ch.nestDestroyed = other.nestDestroyed;
                            break;
                        }
                if (!ch.hasNest) // the nest in the chunk's large chamber (none without one)
                    for (const SpawnSite* s : ck.second)
                        if (s->kind == 3 && s->radius >= SpawnTune::kNestChamber) { ch.nest = SpawnAt(body, nestSi, s->floor, Hash((uint64_t)ck.first.x * 73856093u ^ (uint64_t)ck.first.z, 3u)); ch.hasNest = true; break; }
                if (ch.hasNest && IndexOfNet(ch.nest) < 0) ch.nestDestroyed = true;
            }
            int due = Spawn_Due(c, ch, alive, now);
            due = std::min(due, std::max(0, PopTune::kAreaPerSpecies - inArea)); // (#1633) the area budget around the player
            inArea += due;
            uint32_t h = Hash(((uint64_t)(uint32_t)ck.first.x << 32) ^ (uint32_t)ck.first.y ^ ((uint64_t)ck.first.z << 16), (uint32_t)(now * 10.0) + (uint32_t)si);
            for (int k = 0; k < due;) {
                const SpawnSite* s = ck.second[std::min((int)ck.second.size() - 1, (int)(Rand01(h) * ck.second.size()))];
                // (#1225) A group species comes as a group at one site: up to `group` together (within what is due), the first
                // its thrower when the species has one.
                const int n = std::max(1, std::min(c.group, due - k));
                uint64_t first = 0;
                for (int m = 0; m < n; ++m) {
                    const uint64_t id = SpawnAt(body, si, s->floor, h, s);
                    if (const int j = IndexOfNet(id); j >= 0 && c.group > 1) {
                        if (!first) first = id;
                        animals[j].group = first;
                        animals[j].thrower = c.thrower && m == 0;
                    }
                    ++caveSpawned;
                }
                k += n;
            }
        }
    }
}
} // namespace

namespace { bool PlayerSwinging(); Senses PlayerSenses(); float SenseReactDelay(); } // (#3092) the player's melee swing runs; (#3248) what they show, and how late they react (defined with the melee state)
SenseBook gSenseBook; // (#3290) one delayed-sense history per target session (was one global history for the local player)

int Animals_CaveSpawned() { return caveSpawned; }
bool Animals_Clinging(int i) { return i >= 0 && i < (int)animals.size() && animals[i].clinging; }
Vector3 Animals_ClingFloor(int i) { return i >= 0 && i < (int)animals.size() ? animals[i].clingFloor : Vector3{ 0, 0, 0 }; }
int Animals_LurkerDrops() { return lurkerDrops; }
int Animals_Thefts() { return thefts; }
int Animals_ShieldBlocks() { return shieldBlocks; }
const char* Animals_MoodName(int i) { return i >= 0 && i < (int)animals.size() ? Mood_Name(animals[i].brain.mood) : "-"; }
int Animals_OozeSplits() { return oozeSplits; }
int Animals_Generation(int i) { return i >= 0 && i < (int)animals.size() ? animals[i].generation : -1; }
const std::string& Animals_Ore(int i) { static const std::string none; return i >= 0 && i < (int)animals.size() ? animals[i].ore : none; }
bool Animals_Thrower(int i) { return i >= 0 && i < (int)animals.size() && animals[i].thrower; }
void Animals_TestSetGroup(int i, uint64_t group, bool thrower) { if (i >= 0 && i < (int)animals.size()) { animals[i].group = group; animals[i].thrower = thrower; } }
int Animals_SquadBusy(uint64_t group) { // (#3252 tests) the members of this group in an attack now (a thrower: throw wind-up; else wind-up through cooldown)
    int busy = 0;
    for (const Animal& a : animals) {
        if (a.group != group || a.health <= 0.0f) continue;
        const CreatureSpec* cs = Creature_Spec(species[a.species].id);
        if (a.thrower ? a.throwWindAt >= 0.0 : Squad_Busy(a.brain.motor, simClock, cs ? cs->cooldown : 1.2f)) ++busy;
    }
    return busy;
}
void Animals_TestProvokeAll(int part, int parts) { for (size_t i = 0; i < animals.size(); ++i) if (parts <= 1 || (int)(i % (size_t)parts) == part) { Animal& a = animals[i]; a.hurtPending = true; a.hurtBy = kPlayerPercept; a.angryUntil = simClock + 30.0; } } // (#1649; #1650: one part of them a call)
float Animals_Heading(int i) { return i >= 0 && i < (int)animals.size() ? animals[i].heading : 0.0f; } // (#1717)
float Animals_StuckTime(int i) { return i >= 0 && i < (int)animals.size() ? animals[i].stuckTime : 0.0f; } // (#3692)
void Animals_TestSetHeading(int i, float h) { if (i >= 0 && i < (int)animals.size()) { animals[i].heading = animals[i].prevHeading = h; } } // (#1717)
uint32_t Animals_TestHauntSession(int index) { return index >= 0 && index < (int)animals.size() ? animals[index].hauntSession : UINT32_MAX; }
double Animals_Clock() { return simClock; }
float Animals_MenaceLevel(uint32_t session, double now) { const auto m = gMenace.find(session); return m == gMenace.end() ? 0.0f : Menace_Level(m->second, now); }
int Animals_CaveSites() { return caveSites; }
bool Animals_CaveSiteDark(const Planetoid& body, Vector3 floor, Vector3 up) { return CaveSiteDarkAt(floor, CaveSiteGridLevel(body, floor, up)); }
float Animals_CaveSiteLight(const Planetoid& body, Vector3 floor, Vector3 up, bool nearMouth, float depth, bool openSky) {
    return SpawnSite_Light(nearMouth, depth, openSky, CaveSiteGridLevel(body, floor, up));
}
void Animals_CaveSpawnNow() { lastCaveSpawn = -1e9; }
void Animals_ResetCaveSpawns() { spawnChunks.clear(); caveSpawned = 0; caveSites = 0; lastCaveSpawn = -1e9; }

static bool AnimalsFrozen() { // (#4268) RAYLIBGAME_ANIMALS=0: the static-look scenarios need no animals moving
    const char* e = getenv("RAYLIBGAME_ANIMALS");
    return e && e[0] == '0';
}

// (#2787) A knocked animal for dt: gravity, the slide along the ground with friction, a fall. A wall, a build part, water or
// a step over 0.5 m ends the level part of it. In short sub-steps (the far ones step a few times less often).
static void StepKnock(Animal& a, const Planetoid& body, const PlanetField& pf, float height, float dt) {
    const float g = 9.81f * Fluid::GravityScale(body);
    const int n = std::max(1, (int)ceilf(dt / 0.02f));
    const float h = dt / n;
    for (int k = 0; k < n && a.knocked; ++k) {
        const Vector3 p = a.pos.toFloat(), up = Vector3Normalize(p);
        const double rNow = a.pos.length();
        a.knock = Vector3Subtract(a.knock, Vector3Scale(up, g * h));
        float vUp = Vector3DotProduct(a.knock, up);
        Vector3 level = Vector3Subtract(a.knock, Vector3Scale(up, vUp));
        double r = rNow + (double)(vUp * h);
        DVec3 next = a.pos + DVec3(level) * (double)h;
        Vector3 dir = Vector3Normalize(next.toFloat()), at{};
        float elevation = 0.0f;
        bool ground = Ground(body, pf, dir, at, elevation, (float)rNow, 0.5f, 30.0f);
        const Vector3 chest = Vector3Scale(dir, (float)r + height * 0.5f);
        if (Vector3Length(level) > 0.0f && (!ground || Vector3Length(at) - r > 0.5 || body.densityAt(chest) >= ISO_LEVEL || BlockedAlong(body, p, next.toFloat(), height))) {
            level = {}; next = a.pos; dir = up;
            ground = Ground(body, pf, dir, at, elevation, (float)rNow, 0.5f, 30.0f);
        }
        if (vUp > 0.0f && body.densityAt(Vector3Scale(dir, (float)r + height)) >= ISO_LEVEL) { vUp = 0.0f; r = rNow; } // a ceiling
        // No ground found (it is over water, or high up): it goes on down unless that is rock.
        double floor = ground ? (double)Vector3Length(at) : -1e30;
        if (!ground && body.densityAt(Vector3Scale(dir, (float)r)) >= ISO_LEVEL) floor = rNow;
        const bool landed = vUp <= 0.0f && r <= floor + 0.15;
        if (landed) { r = floor; vUp = 0.0f; }
        a.pos = next * (r / next.length());
        a.knock = Vector3Add(level, Vector3Scale(up, vUp));
        if (landed) {
            a.knock = Knock_Friction(a.knock, up, h);
            if (Vector3Length(a.knock) < KnockTune::kRest) { a.knock = {}; a.knocked = false; }
        }
    }
}

void Animals_Update(Scene& world, float dt, float worldDt, bool inputEnabled) {
    if (AnimalsFrozen()) return; // (#4268) frozen scene: no animals at all
    const auto t0 = std::chrono::steady_clock::now();
    simClock += dt; // the attack wind-up and the bite cooldown run on it (#165): tests step animals many times a frame
    LoadSpecies();
    ++frameNo;
    simulatedNow = 0; gAiGridDirty = true; // (#1650) positions moved: the grid is rebuilt on its first use this update
    if (gPopulationCleanup && !gAnimalsReplicated) { // (#1633) once after a load: cave creatures from before homes were saved
        gPopulationCleanup = false;                  // (wanderers with no way back) go, and each chunk keeps its cap
        std::map<ChunkId, int> kept;
        int dropped = 0;
        for (size_t i = 0; i < animals.size();) {
            const Animal& a = animals[i];
            bool drop = false;
            if (CavePopulation(a.species)) {
                const CreatureSpec* c = Creature_Spec(species[a.species].id);
                drop = !a.hasHome || ++kept[HomeChunk(a)] > (c ? c->capPerChunk : 1);
            }
            if (drop) { animals.erase(animals.begin() + (long)i); ++dropped; } else ++i;
        }
        if (dropped) { aimed = -1; printf("animals: let %d cave creatures go after the load (#1633: no home saved, or over their chunk's cap)\n", dropped); }
    }
    for (Animal& a : animals) { a.prevPos = a.pos; a.prevHeading = a.heading; a.prevValid = true; } // the pose drawing blends from (#315)
    if (gAnimalsReplicated) { // #334: a client - the server runs the animals; each eases toward its latest state, nothing decides here
        const double now = GetTime();
        const float k = 1.0f - expf(-dt / 0.08f); // ~80 ms to close a gap (states come 10 a second)
        for (size_t i = 0; i < animals.size();) {
            Animal& a = animals[i];
            if (now - a.netSeen > 3.0) { animals.erase(animals.begin() + i); AimAfterErase((int)i); continue; } // out of view (or the removal was lost)
            const DVec3 before = a.pos;
            a.pos += (DVec3(a.netPos) - a.pos) * (double)k;
            float dh = a.netHeading - a.heading; while (dh > PI) dh -= 2 * PI; while (dh < -PI) dh += 2 * PI;
            a.heading += dh * k;
            const float step = (float)(a.pos - before).length();
            a.moveSpeed = dt > 0.0f ? step / dt : 0.0f;
            const float gaitBefore = a.gait;
            if (step > 1e-4f) a.gait += step / std::max(0.25f, species[a.species].size.x * 0.45f) * PI; // the walk cycle, as the AI drives it
            Footfall(a, gaitBefore);
            ++i;
        }
        StepProjectiles(world, dt); // (#1343) the server's shots, flown here (no hits: those are the server's)
        lastUpdateMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        return;
    }
    Planetoid* here = player.nearest;
    const PlanetField* pf = here ? dynamic_cast<const PlanetField*>(here->field.get()) : nullptr;
    Vector3 playerLocal{};
    if (here) playerLocal = here->toLocalOf(player.position, world.renderOrigin);
    ResolveBlasts(here, playerLocal); // (#3355 PR B) the volatile blasts queued by deaths, now resolved
    // (#1223) Players' noise, for creatures' hearing. Footsteps and landings come from the footsteps module (#1240: each step's
    // loudness by surface, pace and posture - crouched and prone are quiet); 1 there (walking on stone) is 0.4 here (a walk is
    // heard within 0.4 x a creature's hearing). Each dig or swing stroke of the local player is loud (melee hits: MeleeFrame).
    {
        static double lastStepTime = -1e9;
        static int lastSwings = 0;
        for (const StepNoise& n : Footsteps_RecentNoises()) {
            if (n.time <= lastStepTime) continue;
            lastStepTime = n.time;
            Planetoid* b = nullptr;
            if (n.who == 0) b = here;
            else for (const AnimalTarget& t : gAnimalTargets) if (t.session == n.who) { b = Planetoid::findNet(t.body); break; }
            if (!b) continue;
            Noise_Emit(b->id, b->toLocalD(n.pos).toFloat(), n.loudness * 0.4f, simClock, kPlayerPercept | n.who);
        }
        if (here && !player.flyMode && !survival.dead && terrainTool.swings != lastSwings) {
            lastSwings = terrainTool.swings;
            Noise_Emit(here->id, playerLocal, NoiseTune::kDig, simClock, kPlayerPercept);
        }
    }
    // (#3690) Player noise with a cave creature near raises that player's menace.
    for (const NoiseEvent& n : Noise_Recent(simClock)) {
        if (n.counted || !(n.source & kPlayerPercept) || !Menace_On()) continue;
        n.counted = true;
        for (const Animal& a : animals) {
            const CreatureSpec* c = Creature_Spec(species[a.species].id);
            if (!c || c->habitat != Habitat::Cave || Vector3Distance(a.pos.toFloat(), n.pos) > MenaceTune::kReach) continue;
            const Planetoid* b = BodyNamed(world, a.body);
            if (!b || b->id != n.body) continue;
            Menace_Noise(gMenace[(uint32_t)(n.source & ~kPlayerPercept)], n.loudness, simClock);
            break;
        }
    }
    // Interest centres (#318): the local player and every other centre (other players on a server). Herds spawn and animals
    // are simulated around all of them; player-specific behaviour (fleeing the player, following food in hand, night
    // hunters, campfires) still looks at the local player only.
    static std::vector<InterestCentre> centres; // (reused: no allocation per update)
    centres.clear();
    if (here) centres.push_back({ here->id, playerLocal });
    for (const InterestCentre& c : gInterestCentres) centres.push_back(c);
    auto nearestCentre = [&](const Planetoid* body, Vector3 at) {
        float best = 1e9f;
        for (const InterestCentre& c : centres) if (body && c.body == body->id) best = std::min(best, Vector3Distance(at, c.local));
        return best;
    };
    if (naturalSpawns && ((here && pf && !player.flyMode) || !gInterestCentres.empty()) && SimTime() - lastSpawnCheck > 1.0) { // naturalSpawns: m56 (#373) // (single-player: as before)
        lastSpawnCheck = SimTime();
        for (size_t k = 0; k < centres.size(); ++k) {
            const InterestCentre& c = centres[k];
            Planetoid* b = Planetoid::find(c.body);
            const PlanetField* cf = b ? dynamic_cast<const PlanetField*>(b->field.get()) : nullptr;
            if (!cf || (here && k == 0 && player.flyMode)) continue; // (the local player flying: no herds under the camera)
            const float d = Vector3Length(c.local);
            std::vector<DVec3> players; // (#3692) every player on this body, body-local metres
            for (const InterestCentre& pc : centres) if (pc.body == b->id) players.push_back(DVec3(pc.local));
            if (d > 1.0f && d - cf->radius < 400.0f) SpawnHerds(world, *b, *cf, Vector3Scale(c.local, 1.0f / d), players);
        }
    }
    const double now = WorldTime();
    // #334 the players animals react to: the local one (not a dedicated server's idle stand-in) and every remote player the
    // host lists (gAnimalTargets). Each animal minds the nearest on its body: flees it, follows its food, hunts it, bites it.
    struct Tgt { Planetoid* body; Vector3 local; uint32_t session; bool vulnerable; std::string held; bool lit; };
    static std::vector<Tgt> targets; targets.clear();
    if (here && !(gHeadless && gNetRole == NetRole::Host)) {
        // (#560) a light in hand, or in the off hand (as the game lights it: main.cpp's held torch)
        const std::string inHand = Hotbar_Selected() >= 0 ? Hotbar_Slot(Hotbar_Selected()) : std::string();
        const std::string& off = inventory.offHand().id;
        const bool lit = (IsCarriedLight(inHand) && inventory.count(inHand) > 0) || (IsCarriedLight(off) && inventory.count(off) > 0);
        targets.push_back({ here, playerLocal, 0, !survival.dead && !player.flyMode && !Rocket_Boarded(), Hotbar_HeldFood(), lit });
    }
    for (const AnimalTarget& t : gAnimalTargets) if (Planetoid* b = Planetoid::findNet(t.body)) targets.push_back({ b, t.local, t.session, t.vulnerable, t.held, IsCarriedLight(t.held) }); // (remote: the main hand only)
    // (#3296) Each target's velocity, from its body-local (surface-relative) position between updates: what a thrower leads.
    struct TgtMotion { Vector3 pos{}, vel{}; double t = -1e9; };
    static std::map<uint32_t, TgtMotion> tgtMotion;
    for (const Tgt& t : targets) {
        TgtMotion& m = tgtMotion[t.session];
        const double dt = simClock - m.t;
        if (dt >= 0.01) {
            Vector3 v = (dt < 0.5) ? Vector3Scale(Vector3Subtract(t.local, m.pos), (float)(1.0 / dt)) : Vector3{ 0, 0, 0 };
            m.vel = Vector3Length(v) < 30.0f ? v : Vector3{ 0, 0, 0 }; // (m/s: a teleport, a respawn, reads as standing still)
            m.pos = t.local; m.t = simClock;
        }
    }
    const Vector3 sun = Vector3Normalize(world.sunDirection);
    // Light sources near the players (placed ones refreshed every second; carried ones every step): night hunters keep away.
    static std::vector<Vector3> placedLights;
    if (!targets.empty() && SimTime() - lastFireScan > 1.0) { // (#334: near every player, on each one's body)
        lastFireScan = SimTime();
        placedLights.clear();
        static int lampMat = -2;
        if (lampMat == -2) lampMat = BuildMaterialForItem("lamp");
        static std::vector<std::pair<Int3, CellShape>> fp;
        std::vector<Planetoid*> scanned;
        for (const Tgt& t : targets) {
            if (!t.body->plots || std::find(scanned.begin(), scanned.end(), t.body) != scanned.end()) continue;
            scanned.push_back(t.body);
            for (const auto& pl : t.body->plots->plots)
                for (size_t i = 0; i < pl->parts.size(); ++i) {
                    const Part& p = pl->parts[i];
                    bool light = p.type == PartType::Campfire;
                    if (!light && AnyLightScares()) {
                        const bool fireMachine = p.type == PartType::Kiln || p.type == PartType::CokeOven || p.type == PartType::BlastFurnace ||
                                                 p.type == PartType::Furnace || p.type == PartType::AlloySmelter || p.type == PartType::ArcFurnace;
                        light = p.type == PartType::Torch || (lampMat >= 0 && IsShape(p.type) && p.material == lampMat) ||
                                (fireMachine && Factory::Working(t.body->id, pl->id, (int)i));
                    }
                    if (!light) continue;
                    Plot::Footprint(p, fp);
                    if (fp.empty()) continue;
                    Vector3 sum{};
                    for (auto& cell : fp) sum = Vector3Add(sum, { (cell.first.x + 0.5f) * kCellSize, (cell.first.y + 0.5f) * kCellSize, (cell.first.z + 0.5f) * kCellSize });
                    const Vector3 c = pl->toBody(Vector3Scale(sum, 1.0f / fp.size()));
                    bool nearOne = false;
                    for (const Tgt& u : targets) nearOne = nearOne || (u.body == t.body && Vector3Distance(c, u.local) < 200.0f);
                    if (nearOne) placedLights.push_back(c);
                }
        }
    }
    fires = placedLights;
    if (AnyLightScares()) for (const Tgt& t : targets) if (t.lit) fires.push_back(t.local); // (#560) a carried light moves with its player
    // Night threats (not on peaceful): every 12 s after dark, a dusk stalker comes out of the dark 85-95 m
    // away (never within 80 m of any player, #3692), up to 2 near the player (3 on hard) - not underground, flying, or by a campfire.
    if (!targets.empty() && threatsOn && Difficulty_ThreatScale() > 0.0f && SimTime() - lastNightSpawn > 12.0) {
        lastNightSpawn = SimTime();
        int hunter = -1;
        for (size_t k = 0; k < species.size(); ++k) if (species[k].night) { hunter = (int)k; break; }
        for (const Tgt& t : targets) { // (#334: around every player out in the dark, as around the local one)
        const PlanetField* tf = dynamic_cast<const PlanetField*>(t.body->field.get());
        if (!tf || !t.vulnerable || hunter < 0) continue;
        if (t.body->profile && !t.body->profile->allowsCreature(species[hunter].id)) continue; // the world file's creatures (#1274)
        const Vector3 up = Vector3Normalize(t.local);
        const bool dark = Vector3DotProduct(Vector3Normalize(world.sunDirection), t.body->dirToWorld(up)) < -0.1f;
        const bool surface = Vector3Length(t.local) > tf->radius + tf->elevation(up) - 6.0f;
        Vector3 fire;
        if (dark && surface && !NearFire(t.local, 10.0f, fire)) {
            int near = 0;
            for (const Animal& a : animals) near += species[a.species].night && a.body == t.body->name && Vector3Distance(a.pos.toFloat(), t.local) < 100.0f ? 1 : 0;
            if (near < (worldDifficulty == 2 ? 3 : 2)) {
                Vector3 east, north;
                TangentFrame(up, east, north);
                std::vector<DVec3> players; // (#3692) every player on this body
                for (const Tgt& u : targets) if (u.body == t.body) players.push_back(DVec3(u.local));
                for (int attempt = 0; attempt < 8; ++attempt) { // a dry spot (not water, not by a fire)
                const float ang = 2.0f * PI * GameRng_Unit(), r = kNightSpawnMinM + (kNightSpawnMaxM - kNightSpawnMinM) * GameRng_Unit();
                const Vector3 d = Vector3Normalize(Vector3Add(t.local, Vector3Add(Vector3Scale(east, r * cosf(ang)), Vector3Scale(north, r * sinf(ang)))));
                const Vector3 at = Vector3Scale(d, tf->radius + tf->elevation(d));
                if (NearFire(at, 14.0f, fire) || Animals_Spawn(world, *t.body, species[hunter].id, at, 1, false, 0.5f) == 0) continue;
                if (NightHunterSpotOk(animals.back().pos, DVec3(t.local), players)) break; // checked where it stands: the ground sets its height
                animals.pop_back();
                }
            }
        }
        }
    }
    // (#1223) Cave creatures around each interest centre, every 2 s (none on peaceful, or with threats off: benches).
    if (Creatures_On() && threatsOn && Difficulty_ThreatScale() > 0.0f && SimTime() - lastCaveSpawn > SpawnTune::kPass) {
        lastCaveSpawn = SimTime();
        for (const InterestCentre& c : centres) {
            Planetoid* b = Planetoid::find(c.body);
            const PlanetField* cf = b ? dynamic_cast<const PlanetField*>(b->field.get()) : nullptr;
            if (cf) SpawnCaveCreatures(*b, *cf, c.local, c.local);
        }
    }
    // Ecology (Plan 5 A), twice a second over the animals near the player: predators (the hostile kinds)
    // pick the nearest prey within 30 m to chase (chase only: no kills yet, per the user); prey that spots a
    // predator within 18 m bolts; each herd's centre (same kind within 40 m) for cohesion.
    static double ecoAt = 0.0;
    if (here && SimTime() > ecoAt) {
        ecoAt = SimTime() + 0.5; PROFILE_SCOPE("creatures: ecology"); // (#1649)
        std::vector<int> near;
        for (size_t i = 0; i < animals.size(); ++i)
            if (animals[i].body == here->name && nearestCentre(here, animals[i].pos.toFloat()) < 300.0f) near.push_back((int)i);
        for (int i : near) {
            Animal& a = animals[i];
            const Species& s = species[a.species];
            a.chase = -1;
            Vector3 centre{}; int herd = 0;
            float bestPrey = 30.0f, bestThreat = 18.0f;
            for (int j : near) {
                if (j == i) continue;
                const Animal& b = animals[j];
                const Vector3 bp = b.pos.toFloat();
                const float d = Vector3Distance(a.pos.toFloat(), bp);
                const Species& t = species[b.species];
                if (b.species == a.species && d < 40.0f) { centre = Vector3Add(centre, bp); ++herd; }
                if (s.hostile && !t.hostile && d < bestPrey && threatsOn) { bestPrey = d; a.chase = j; }
                if (!s.hostile && t.hostile && d < bestThreat && threatsOn && !Creature_Spec(s.id)) /* (#1225: a creature's fears are its faction's) */ { bestThreat = d; a.fleeTimer = std::max(a.fleeTimer, 3.0f); a.fleeFrom = bp; a.fleeFromPlayer = false; }
            }
            a.herdCentre = herd ? Vector3Scale(centre, 1.0f / herd) : a.pos.toFloat();
            a.herdSize = herd;
        }
    }
    static const bool pathsOn = !(getenv("RAYLIBGAME_ANIMAL_PATHS") && getenv("RAYLIBGAME_ANIMAL_PATHS")[0] == '0'); // A/B
    int plansLeft = pathsOn ? 1 : 0; // route plans this update (#253)
    std::vector<MoveReq> moveReqs; // (#1650 slice 3) the steps to probe (pass 2) and apply (pass 3) after the loop
    moveReqs.reserve(animals.size());
    std::vector<int> gone;
    std::unordered_map<std::string, Planetoid*> bodies;
    const auto tLoop0 = std::chrono::steady_clock::now(); // (#1650)
    double accSettle = 0.0, accBrain = 0.0; // (#1650) the loop's settle searches and brain time (the slow-update report)
    double worstBrain = 0.0; std::string worstBrainWho; // (#1650) the slowest single brain block this update, and whose
    // (#5278) The price of a mind: only what a deciding one does. accBrain also holds every creature reusing its decision,
    // so divided by the minds run it priced one mind at the whole population and a stall never ended.
    double accDecide = 0.0;
    struct DecideTimer { double& acc; double t0 = gMindClockMs(); ~DecideTimer() { acc += gMindClockMs() - t0; } };
    struct AccTimer { double& acc; std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now(); ~AccTimer() { acc += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); } };
    // (#3689) This frame's mind plan: engaged first, then the rest, longest without a turn first, cut when the
    // budget MindSched::kBudgetMs of AI time is spent, priced at what a mind cost last update.
    std::vector<uint8_t> mindDecide(animals.size(), 1); // RAYLIBGAME_AI_TIERS=0: every mind every update, as before #1650
    int mindsPlanned = (int)animals.size(), mindsEngaged = 0, mindsRan = 0;
    if (AiTiersOn() && !animals.empty()) {
        // (#5278) Only creatures with a brain that are simulated this update can take a turn: a turn given to one the
        // distance tiers skip is lost, and a plain animal never decides (so it would read as engaged for ever).
        std::vector<int> due;
        for (size_t k = 0; k < animals.size(); ++k) {
            const Animal& a = animals[k];
            if (!Creature_Spec(species[a.species].id)) continue;
            auto bit = bodies.find(a.body);
            Planetoid* body = bit != bodies.end() ? bit->second : (bodies[a.body] = BodyNamed(world, a.body));
            if (body && dynamic_cast<const PlanetField*>(body->field.get()) && Mind_Due((int)k, nearestCentre(body, a.pos.toFloat()), frameNo)) due.push_back((int)k);
        }
        // Longest without a turn first: a cursor over indices can cycle past minds whose tier frames it never meets.
        std::stable_sort(due.begin(), due.end(), [](int x, int y) { return animals[x].turnFrame < animals[y].turnFrame; });
        std::vector<uint8_t> eng(due.size(), 0);
        for (size_t k = 0; k < due.size(); ++k) { eng[k] = Mind_Engaged(animals[due[k]]) ? 1 : 0; if (eng[k]) ++mindsEngaged; }
        MindPlanIn pin;
        pin.count = (int)due.size();
        pin.engaged = eng.data();
        pin.idleCredit = gMindIdleCredit;
        pin.perMindMs = gMindMeanMs > 0.0 ? gMindMeanMs : MindSched::kDefaultMindMs;
        MindPlanOut pout;
        Mind_Plan(pin, &pout);
        gMindIdleCredit = pout.nextIdleCredit;
        mindsPlanned = (int)pout.order.size();
        std::fill(mindDecide.begin(), mindDecide.end(), 0);
        for (int m : pout.order) { mindDecide[due[m]] = 1; animals[due[m]].turnFrame = frameNo; }
    }
    for (size_t i = 0; i < animals.size(); ++i) {
        Animal& a = animals[i];
        const Species& s = species[a.species];
        auto bit = bodies.find(a.body);
        Planetoid* body = bit != bodies.end() ? bit->second : (bodies[a.body] = BodyNamed(world, a.body));
        if (!body) continue;
        const auto* field = dynamic_cast<const PlanetField*>(body->field.get());
        if (!field) continue;
        // Growing up and products run on world time wherever the animal is.
        if (a.age < 1.0f) a.age = std::min(1.0f, a.age + worldDt / 3600.0f);
        // Only near an interest centre (the player, other players: #318) is it simulated; past 80 m a quarter as often.
        const float dist = nearestCentre(body, a.pos.toFloat());
        // (#334) the nearest player on its body: what it flees, follows, hunts (none: it keeps to itself)
        const Tgt* tg = nullptr; float pdist = 1e9f;
        for (const Tgt& t : targets) if (t.body == body && (!a.haunt || t.session == a.hauntSession)) { const float d = Vector3Distance(a.pos.toFloat(), t.local); if (d < pdist) { pdist = d; tg = &t; } }
        const bool sameBody = tg != nullptr;
        const Vector3 tgLocal = tg ? tg->local : Vector3{};
        const bool lifecycle = CaveLifecycleOn();
        if (dist > (lifecycle ? SpawnTune::kReleaseRange : PopTune::kReleaseRange) && CavePopulation(a.species) && (naturalSpawns || (lifecycle && a.hasHome)) &&
            !(lifecycle && s.id == "creature_nest")) { // (#1633) far from every player: let go; (#1740) past 96 m, nests stay (guardians)
            auto ch = spawnChunks.find(HomeChunk(a));
            if (ch != spawnChunks.end() && !ch->second.nestDestroyed) {
                if (lifecycle) { if (ch->second.returned++ == 0) ch->second.returnAt = SimTime() + SpawnTune::kReturnEvery; } // (#1740) gone home: back one at a time
                else ch->second.filled = false; // the next visit fills it again
            }
            gone.push_back((int)i);
            continue;
        }
        if (dist > 300.0f) continue;
        ++simulatedNow; a.simFrame = frameNo;
        float step = dt;
        if (!Mind_Due((int)i, dist, frameNo)) continue; // (#1649) 40-80 m: every other update; past 80 m: every fourth
        step = dt * (float)Mind_TierStride(dist);
        if (Combat1_On() && a.status.any()) { // (#1215) burn, bleed and poison over time (creatures on land: no water to douse)
            const float dot = Status_Step(a.status, step, false, ResistOf(a)); // (#1223: a creature's own resistances)
            a.health -= dot;
            Contribute(a, a.hitSession, a.hitLocal, dot); // (#3421) the last hitter's effect
            if (a.health <= 0.0f) { const uint32_t hitSession = a.hitSession; KillBy((int)i, hitSession); --i; continue; }
        }
        if (a.knocked) { // (#2787) pushed: carried by it, no mind and no legs until it comes to rest (no settle: it may be airborne)
            StepKnock(a, *body, *field, s.size.y * (0.6f + 0.4f * a.age), step);
            a.moveSpeed = 0.0f;
            continue;
        }
        if ((a.settleIn -= step) <= 0.0f && !a.clinging) { AccTimer accSettleT{ accSettle }; // (#1224: not while on a ceiling)
            a.settleIn = 1.0f;
            // Settle (#223): ground dug out from under it drops it onto what is left (up to 3 m); inside rock
            // (an older save, ground built over it) or over a deeper hole, it goes to the surface found from above.
            const Vector3 p0 = a.pos.toFloat();
            const Vector3 d = Vector3Normalize(p0);
            // Still standing on the ground (solid just under its feet, open 0.3 m over them): nothing to do. Two density
            // samples instead of a probe of 15 (and its fallback of ~180 on rough ground): the eroded field costs more a
            // sample, and every animal checked once a second (#476).
            const bool standing = body->densityAt(Vector3Subtract(p0, Vector3Scale(d, 0.15f))) >= ISO_LEVEL &&
                                  body->densityAt(Vector3Add(p0, Vector3Scale(d, 0.3f))) < ISO_LEVEL;
            Vector3 g; float ge;
            // (#1717 / #1227) A cave creature never takes the surface fallback (the field's whole band finds the ground at the TOP): a
            // miner on a sloped cave floor failed the standing test, was put on the surface over its cave and stood there by day,
            // its home straight below (nothing to walk to). No ground near it: back to its home.
            if (!standing) {
                if (Ground(*body, *field, d, g, ge, Vector3Length(p0), 0.6f, 3.0f)) a.pos = DVec3(g);
                else if (CavePopulation(a.species) && CaveSettleFix()) { if (a.hasHome) a.pos = DVec3(a.home); }
                else if (Ground(*body, *field, d, g, ge)) a.pos = DVec3(g);
            }
        }
        const Vector3 up = Vector3Normalize(a.pos.toFloat());
        Vector3 east, north;
        TangentFrame(up, east, north);
        // (#1217) Staggered: its attack is off and it stands where it is until the stagger ends; poise comes back after a rest.
        if (Combat3_On() && a.poise.max > 0.0f) {
            Poise_Step(a.poise, step);
            if (Poise_Staggered(a.poise)) { a.windUpAt = -1.0; a.moveSpeed = 0.0f; continue; } // (#1218) its state kept: it was set to Flee here and read "fleeing"
        }
        // (#5255) Passive wildlife's idle call: rare, not while resting or fleeing. Its own roll: the animal's rng drives
        // its wandering and stays as it was.
        if (a.state != State::Rest && a.fleeTimer <= 0.0f) {
            static std::minstd_rand calls(5255);
            if (std::uniform_real_distribution<float>(0.0f, 1.0f)(calls) < step / kPassiveIdleEvery) WildEvent(a, CreatureEvent::Idle, body->id, a.pos.toFloat());
        }
        // Decide.
        float speed = 0.0f;
        Vector3 toward{};
        bool steer = false;
        const bool dark = Vector3DotProduct(sun, body->dirToWorld(up)) < -0.1f;
        // Night hunters: in daylight they run off, and are gone once out of sight (or after 40 s).
        if (s.night && !dark) {
            a.daylight += step;
            if (a.daylight > 40.0f || (pdist > 70.0f && a.daylight > 5.0f)) { gone.push_back((int)i); continue; }
            a.fleeTimer = std::max(a.fleeTimer, 1.0f);
            a.fleeFrom = sameBody ? tgLocal : a.pos.toFloat(); a.fleeFromPlayer = true;
        }
        // Hostile ones (not on peaceful): thornbacks charge within 12 m (or for 20 s after being hit),
        // dusk stalkers hunt within 100 m after dark (kNightHuntRangeM). A campfire within 10 m keeps the player safe, and
        // stalkers will not come within 14 m of one.
        bool hunting = false;
        bool goingTo = false, ranged = false; // (#1225) going for a pile (a thief); throwing from a distance (a thrower)
        // (#1223) A creature (a creatures.txt row) is driven by the brain (creatures.h): what it perceives (the nearest player,
        // creatures of factions it hunts or fears), whether it was hurt, noise it heard, fire, daylight. A plain animal, or
        // RAYLIBGAME_CREATURES=0: the code below it (the brain's thornback and stalker rows reproduce that code).
        const CreatureSpec* cs = Creature_Spec(s.id);
        if (cs && cs->split) OozeOre(a); // (#1226) an ooze takes the colour of the ore where it lives
        std::optional<CreatureSpec> eliteView; if (cs && a.elite) { eliteView = Elite_Spec(a.elite, *cs); cs = &*eliteView; } // (#3355) Frenzied cooldown and wind-up, Tracker senses: the brain and the strike read this view
        BrainOut bo;
        int preyIdx = -1;                      // another creature it goes for (infighting)
        Vector3 huntAt = tgLocal; float huntDist = pdist;
        if (cs) {
            PROFILE_SCOPE("creatures: brain"); AccTimer accBrainT{ accBrain }; // (#1649)
            struct WorstT { double& w; std::string& who; const Animal& a; const char* sp; std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
                ~WorstT() { const double d = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count(); if (d > w) { w = d; who = std::string(sp) + " mood " + Mood_Name(a.brain.mood) + (a.clinging ? " clinging" : ""); } } } worstT{ worstBrain, worstBrainWho, a, s.id.c_str() };
            const Mood before = a.brain.mood;
            const Vector3 selfPos = a.pos.toFloat(); // (#1698) where it stands, in floats for the senses
            // (#3689) The scheduler gave this mind its turn (mindDecide, planned above); between turns the last decision
            // is reused with its one-shot events cleared, below. The motor still runs at the creature's step rate.
            const bool decide = mindDecide[i] != 0;
            BrainInput bi; // (empty between decisions: a hit makes it engaged, so bi.hurt is always fresh)
            if (decide) {
            DecideTimer decideT{ accDecide };
            const float brainDt = step; // a mind that runs decides at its own step rate: the budget cuts turns, not sim time
            ++mindsRan;
            bi.now = simClock;
            bi.health01 = s.health > 0.0f ? a.health / s.health : 1.0f;
            bi.daylight = !dark;
            bi.peaceful = !threatsOn || Difficulty_ThreatScale() <= 0.0f;
            bi.self = selfPos;
            bi.targetSwinging = sameBody && tg->session == 0 && pdist < 6.0f && PlayerSwinging(); // (#3092) a swing within 6 m: it reads as a threat
            if (sameBody && pdist < kSenseRange) { SenseHistory& sh = gSenseBook.For(tg->session, simClock); bi.sense = Senses_Delayed(sh, tg->session == 0 ? PlayerSenses() : Senses{}, simClock, SenseReactDelay()); } // (#3248, #3290) a history per target; the host has no melee state for a remote player, so its Senses stay known=false (phase, guard, winded, weapon unknown) until the pose byte; the creature's own health01 comes from BrainInput
            Vector3 fire{};
            bi.nearFire = cs->fireScares && NearFire(selfPos, 14.0f, fire);
            bi.fire = fire;
            if (cs->wakeByLight) { Vector3 lf; bi.lightNear = NearFire(selfPos, cs->wakeRange, lf) || (sameBody && tg->lit && pdist < cs->wakeRange); } // (#1227)
            if (sameBody) {
                Percept p;
                p.id = kPlayerPercept | tg->session; p.pos = tgLocal; p.dist = pdist; p.faction = Faction_Player();
                p.seen = Sense_Sees(*cs, pdist, dark && !tg->lit ? 0.0f : 1.0f, true);
                Vector3 f2; p.safe = cs->fireSafe && NearFire(tgLocal, 10.0f, f2); // (#1225: not for torch-bearers)
                p.vulnerable = tg->vulnerable;
                bi.others.push_back(p);
            }
            std::vector<int> squadMates;
            AiGrid::Near(a, [&](int j) { // other creatures it has a stance toward, within its sight (#1650: the 40 m cells around it)
                if (j == (int)i || animals[j].body != a.body) return;
                const Vector3 jp = animals[j].pos.toFloat();
                const float d = Vector3Distance(jp, selfPos);
                if (d > std::min(40.0f, cs->sight)) return;
                if (Squad_On(*cs) && a.group && animals[j].group == a.group && animals[j].health > 0.0f) squadMates.push_back(j);
                const int fj = AnimalFaction(animals[j]);
                if (fj == cs->factionIdx && d < 10.0f) ++bi.sense.alliesNear;
                if (Factions().stance(cs->factionIdx, fj) == Stance::Neutral) return;
                Percept p; p.id = animals[j].netId; p.pos = jp; p.dist = d; p.faction = fj; p.seen = Sense_Sees(*cs, d, dark ? 0.0f : 1.0f, true);
                bi.others.push_back(p);
            });
            if (Squad_On(*cs) && a.group) { // (#3252) roles from the group's ids, and the attack tokens (the thrower's wind-up counts)
                std::vector<SquadMate> mates; int self = 0; // (#3252 finding 10) one table per group: all living members, in or out of sight, so every member reads the same roles
                for (size_t j = 0; j < animals.size(); ++j) { const Animal& o = animals[j]; if (j != i && (o.group != a.group || o.body != a.body || o.health <= 0.0f)) continue; if (j == i) self = (int)mates.size(); mates.push_back({ o.netId, o.thrower, true }); }
                int busy = 0;
                for (int j : squadMates) { const Animal& o = animals[j]; if (o.thrower ? o.throwWindAt >= 0.0 : Squad_Busy(o.brain.motor, simClock, cs->cooldown)) ++busy; }
                std::vector<SquadRole> roles(mates.size());
                Squad_Assign(mates.data(), (int)mates.size(), roles.data());
                bi.role = roles[(size_t)self]; bi.attackDenied = !Squad_TokenFree(Squad_Tokens(*cs, (int)mates.size()), busy);
            }
            a.squadDenied = bi.attackDenied;
            if (Menace_On() && cs->habitat == Habitat::Cave) { // (#3690)
                bi.cave = true;
                bi.home = a.home;
                for (const Tgt& t : targets) {
                    if (t.body != body || !a.hasHome || Vector3Distance(selfPos, t.local) > MenaceTune::kReach) continue;
                    auto m = gMenace.find(t.session);
                    if (m != gMenace.end() && Menace_Withdrawing(m->second, simClock)) bi.withdraw = true;
                }
            }
            if (a.hurtPending) { bi.hurt = true; bi.hurtBy = a.hurtBy; bi.hurtFrom = (a.hurtBy & kPlayerPercept) ? tgLocal : a.hurtFrom; a.hurtPending = false; }
            for (const NoiseEvent& n : Noise_Recent(simClock))
                if (n.body == body->id && n.source != a.netId && Sense_Hears(*cs, Vector3Distance(n.pos, selfPos), n.loudness)) {
                    bi.heardNoise = true; bi.noiseAt = n.pos;
                    if (n.source & kPlayerPercept) a.heardPlayerAt = simClock; // (#1224) the player made it
                }
            for (Percept& p : bi.others) if (p.id & kPlayerPercept) p.heard = simClock - a.heardPlayerAt < 4.0;
            Brain_SeedFromId(a.brain, a.netId); // (#3092) one seed per creature, so a group does not move in lockstep
            Brain_SeedPersonality(a.brain, *cs, a.netId); // (#3249) the individual's knobs, from its id (never saved)
            a.brain.forceMove = (int8_t)Creatures_ForceMove(s.id); // (#3267) debug: RAYLIBGAME_FORCE_MOVE
            bo = Brain_Step(a.brain, *cs, bi, brainDt);
            if (bo.warnStarted) FxEvent(a, *cs, CreatureEvent::Alert, body->id, selfPos); // (#3690) the warning call
            if (bo.mood == Mood::Withdraw && before != Mood::Withdraw) FxEvent(a, *cs, CreatureEvent::Idle, body->id, selfPos);
            a.lastBo = bo; a.lastDecideAt = simClock;
            if (bo.picked && bo.moveKind != MoveKind::Approach) {
                ++gMovesPicked[(int)bo.moveKind]; // (#3092 tests)
                FightLog(simClock, s.id, a.netId, bo.moveKind, pdist, a.brain.mem, a.health / s.health); // (#3092 tests)
            }
            if (bo.picked && Creatures_Reasons()) printf("creature %s %llu: pick %s\n", s.id.c_str(), (unsigned long long)a.netId, a.brain.reason); // (#3267) why (RAYLIBGAME_CREATURE_LOG)
            } else { bo = a.lastBo; bo.windUpStarted = bo.warnStarted = bo.strike = false; bo.feint = bo.picked = false; ++gAiReused; } // (#1650) between decisions
            if (bo.mood == Mood::Idle && Rand01(a.rng) < step / 12.0f) FxEvent(a, *cs, CreatureEvent::Idle, body->id, selfPos); // (#1363) an idle call now and then (~12 s)
            if (getenv("RAYLIBGAME_CREATURE_LOG") && (frameNo % 60) == 0) { const Percept* pp = nullptr; for (const Percept& q : bi.others) if (q.id & kPlayerPercept) pp = &q;
                printf("creature %s %llu: mood %s, player %.1f m seen %d heard %d safe %d, flee %.1f, health %.0f pers %s\n", s.id.c_str(), (unsigned long long)a.netId, Mood_Name(bo.mood), pp ? pp->dist : -1.0f, pp ? (int)pp->seen : -1, pp ? (int)pp->heard : -1, pp ? (int)pp->safe : -1, a.fleeTimer, a.health, Creature_Personality(*cs, a.netId).name.c_str()); }
            if ((bo.mood == Mood::Alert || bo.mood == Mood::Chase) && (before == Mood::Idle || before == Mood::Sleep || before == Mood::Wander)
                && !(Menace_On() && cs->habitat == Habitat::Cave)) // (#3690) a cave creature's Alert call is its warning only
                FxEvent(a, *cs, CreatureEvent::Alert, body->id, selfPos);
            if (bo.mood == Mood::Flee || bo.mood == Mood::Retreat) { a.fleeTimer = std::max(a.fleeTimer, a.brain.timer); a.fleeFrom = bo.goal; a.fleeFromPlayer = false; }
            if ((bo.mood == Mood::Chase || bo.mood == Mood::Attack) && a.fleeTimer <= 0.0f) {
                if (bo.target & kPlayerPercept) hunting = sameBody;
                else if ((preyIdx = IndexOfNet(bo.target)) >= 0) { hunting = true; huntAt = animals[preyIdx].pos.toFloat(); huntDist = Vector3Distance(huntAt, selfPos); }
            }
            if (bo.mood == Mood::Alert && a.fleeTimer <= 0.0f) { // goes to look where the noise was
                a.state = State::Walk;
                toward = Vector3Subtract(bo.goal, selfPos); steer = true; speed = s.walk;
            }
            // (#1224) Ceiling clingers (the tunnel lurker): idle in a cave with a ceiling 2.2-20 m over it (chambers run tall), it climbs up and waits
            // there. Prey heard or seen right under it (within dropRange sideways): a rattle (the telegraph), and 0.35 s later it
            // drops onto them (damage x dropScale, a heavy hit). Prey it hunts but that stays clear for 3 s: it drops anyway
            // and gives chase. Hit or staggered: it falls.
            if (cs->ceiling) {
                const Vector3 aup = Vector3Normalize(selfPos);
                if (getenv("RAYLIBGAME_CREATURE_LOG") && (frameNo % 60) == 0) { float r = -1.0f; for (float h = 0.5f; h <= 20.0f; h += 0.25f) if (body->densityAt(Vector3Add(selfPos, Vector3Scale(aup, h))) >= ISO_LEVEL) { r = h; break; }
                    printf("creature %llu: mood %s, hunting %d, flee %.1f, clinging %d, since bite %.1f, roof %.2f m\n", (unsigned long long)a.netId, Mood_Name(bo.mood), (int)hunting, a.fleeTimer, (int)a.clinging, simClock - a.lastBite, r); }
                if (a.clinging) {
                    // (#1224 playtest: "walking under/near doesn't trigger them to drop, no audio cue") It never heard the
                    // player: it hears from the ceiling (up to 20 m over the floor) and a quiet walk carries a few metres, so
                    // the drop (and its rattle) never started. Prey right under it (within its drop range sideways, 3 m of the
                    // floor) now sets it off as well: it feels the steps.
                    bool preyUnder = false;
                    if (sameBody && preyIdx < 0 && bo.mood != Mood::Withdraw) {
                        const Vector3 d = Vector3Subtract(tgLocal, a.clingFloor);
                        const float vert = Vector3DotProduct(d, aup);
                        preyUnder = Vector3Length(Vector3Subtract(d, Vector3Scale(aup, vert))) < cs->dropRange && fabsf(vert) < 3.0f;
                    }
                    const bool knocked = bi.hurt || (Combat3_On() && Poise_Staggered(a.poise));
                    auto fall = [&]() { a.pos = a.prevPos = DVec3(a.clingFloor); a.clinging = false; a.dropIn = -1.0f; a.clingWait = 0.0f; };
                    if (knocked) fall();
                    else if (a.dropIn >= 0.0f) {
                        a.dropIn -= step;
                        if (a.dropIn <= 0.0f) {
                            const Vector3 below = a.clingFloor;
                            const bool onSteps = a.dropOnSteps; a.dropOnSteps = false;
                            fall();
                            CreatureCue_PlayAt(CreatureCue::Drop, body->toWorldD(DVec3(below))); // (#5255) it lands, on someone or not
                            if (sameBody && preyIdx < 0 && (hunting || onSteps)) { // (#1224) or set off by steps under it
                                // It drops onto its prey: within its drop range sideways of where it hung (and not far above or
                                // below that floor), it lands beside them and the drop hits.
                                const Vector3 d = Vector3Subtract(tgLocal, below);
                                const float vert = Vector3DotProduct(d, aup);
                                const Vector3 flat = Vector3Subtract(d, Vector3Scale(aup, vert));
                                const float side = Vector3Length(flat);
                                if (getenv("RAYLIBGAME_CREATURE_LOG")) printf("creature %llu: drop, prey %.2f m sideways, %.2f m up from the floor below\n", (unsigned long long)a.netId, side, vert);
                                if (side < cs->dropRange + 0.5f && fabsf(vert) < 3.0f) {
                                    if (side > 0.9f) a.pos = a.prevPos = DVec3(below) + DVec3(flat) * (double)((side - 0.9f) / side); // beside them
                                    DamageEvent e;
                                    e.amount = cs->damage * cs->dropScale * Difficulty_ThreatScale();
                                    e.poise = e.amount * PoiseTune::kAttackPoisePerDamage;
                                    e.heavy = true; e.kind = DamageKind::Melee; e.type = cs->type;
                                    e.hasSource = true; e.source = body->toWorldD(DVec3(below)); e.knockback = cs->knockback; e.sourceId = a.netId;
                                    e.faction = (uint8_t)std::max(0, cs->factionIdx);
                                    if (tg->session != 0) { if (gAnimalDamageRemote) gAnimalDamageRemote(tg->session, e); }
                                    else {
                                        const DamageResult r = Combat_Damage(LocalSession(), e);
                                        // (#4024) The drop reads by caption at the spot below it, not by toast.
                                        const DVec3 atBelow = body->toWorldD(DVec3(below));
                                        Subtitles_Event(r.dodged ? TextFormat("The %s drops - you roll clear", s.name.c_str()) : TextFormat("The %s drops on you!", s.name.c_str()), true, &atBelow, Audio_GetListener());
                                    }
                                    ++lurkerDrops;
                                    a.lastBite = simClock;
                                    Motor_StartCooldown(a.brain.motor, simClock); // its cooldown starts with the drop
                                }
                            }
                        }
                    } else if ((hunting && preyIdx < 0) || preyUnder) {
                        const Vector3 d = Vector3Subtract(tgLocal, a.clingFloor);
                        const float side = Vector3Length(Vector3Subtract(d, Vector3Scale(aup, Vector3DotProduct(d, aup))));
                        a.clingWait += step;
                        if (side < cs->dropRange || (hunting && a.clingWait > 3.0f)) {
                            a.dropIn = 0.35f;
                            a.dropOnSteps = preyUnder && !hunting;
                            FxEvent(a, *cs, CreatureEvent::Telegraph, body->id, selfPos);
                            if (tg->session == 0 && side < cs->dropRange) { Audio_Play(Sfx::Error, 0.4f, 1.8f); const DVec3 atRattle = body->toWorldD(a.pos); Subtitles_Event("Something rattles overhead!", true, &atRattle, Audio_GetListener()); } // (#4024) the rattle reads by caption from overhead, not by toast
                        }
                    }
                    if (a.clinging) { a.moveSpeed = 0.0f; a.state = State::Rest; continue; } // hanging on: no walking
                } else if (!hunting && a.fleeTimer <= 0.0f && (bo.mood == Mood::Idle || bo.mood == Mood::Sleep) && simClock - a.lastBite > 5.0 && simClock >= a.roofCheckAt) {
                    // (#1650) at most about once a second (its own phase): a dozen idle lurkers searching 79 samples each in one
                    // update was a 3-5 ms spike in a crowd
                    a.roofCheckAt = simClock + 0.75 + 0.5 * (double)((a.netId * 0x9E3779B97F4A7C15ull) >> 40) / (double)(1ull << 24);
                    float up = 0.0f; bool roof = false;
                    auto findRoof = [&] { for (float h = 0.5f; h <= 20.0f; h += 0.25f) if (body->densityAt(Vector3Add(selfPos, Vector3Scale(aup, h))) >= ISO_LEVEL) { up = h; roof = true; break; } return roof; };
                    // (#1649) "no roof here" is cached per cell (in the open it searched 79 samples every step); a roof is found exactly
                    if (ColumnCache::Get(*body, selfPos, 1, findRoof) && !roof) findRoof();
                    if (roof && up >= 2.2f) {
                        a.clingFloor = selfPos;
                        a.pos = a.prevPos = a.pos + DVec3(aup) * (double)(up - 0.3f);
                        a.clinging = true; a.clingWait = 0.0f; a.dropIn = -1.0f;
                        a.moveSpeed = 0.0f; a.state = State::Rest;
                        continue;
                    }
                }
            }
            // (#1225) Thieves: a dropped pile within 12 m (and nothing carried yet): it goes for it, takes it whole and runs
            // (12 s away from the player). It carries it until it falls (then it drops with its loot).
            if (cs->thief && a.carried.empty() && a.fleeTimer <= 0.0f) {
                Vector3 pile{};
                const Vector3 thiefAt = a.pos.toFloat();
                if (Combat_PileNear(a.body, thiefAt, 12.0f, pile)) {
                    if (Vector3Distance(pile, thiefAt) < 1.4f) {
                        if (Combat_TakePileNear(a.body, thiefAt, 1.6f, a.carried) && !a.carried.empty()) {
                            a.fleeTimer = 12.0f; a.fleeFrom = sameBody ? tgLocal : thiefAt; a.fleeFromPlayer = true; hunting = false;
                            ++thefts;
                            CreatureCue_PlayAt(CreatureCue::Theft, body->toWorldD(a.pos)); // (#5255)
                            if (sameBody && tg->session == 0 && pdist < 40.0f) { // (#4024) the theft reads by caption at the thief, not by toast
                                const DVec3 atThief = body->toWorldD(a.pos);
                                Subtitles_Event(TextFormat("A %s grabs your %s and runs!", s.name.c_str(), a.carried[0].id.c_str()), true, &atThief, Audio_GetListener());
                            }
                        }
                    } else { hunting = true; goingTo = true; preyIdx = -1; huntAt = pile; huntDist = Vector3Distance(pile, thiefAt); }
                }
            }
            // (#1225) The group's thrower keeps its distance from the player it hunts and throws instead of closing in.
            ranged = hunting && !goingTo && preyIdx < 0 && ((a.thrower && cs->thrower) || cs->ranged); // (#1228: every sentinel shoots)
        } else if (s.hostile && threatsOn && Difficulty_ThreatScale() > 0.0f && sameBody && a.fleeTimer <= 0.0f && tg->vulnerable) { // not inside a cockpit
            Vector3 fire;
            const bool playerSafe = NearFire(tgLocal, 10.0f, fire);
            if (s.night && NearFire(a.pos.toFloat(), 14.0f, fire)) { a.fleeTimer = 3.0f; a.fleeFrom = fire; a.fleeFromPlayer = false; }
            else if (s.night) hunting = dark && pdist < kNightHuntRangeM && !playerSafe;
            else hunting = (pdist < 12.0f || now < a.angryUntil) && pdist < 30.0f && !playerSafe;
        }
        if (!hunting) {
            a.windUpAt = -1.0; // a wind-up broken off (the prey gone or safe) never lands later
            if (a.elite && a.windUpAt < 0.0f && a.health >= s.health) a.leeched = 0.0f; // (#3355) lost target, fight over, back to full: reset Vampiric cap
        }
        if (!ranged) a.throwWindAt = -1.0; // (#3304) a throw wind-up broken off (fled, lost the prey, went for a pile) frees the squad attack token; the busy tests (Animals_SquadBusy, the token count) read throwWindAt >= 0
        const Vector3 curPos = a.pos.toFloat(); // where it stands for the rest of the step (a.pos changes only when it moves, at the end)
        if (hunting) {
            a.state = State::Hunt;
            toward = Vector3Subtract(huntAt, a.pos.toFloat());
            steer = true;
            speed = s.run * (s.night ? 0.8f : 1.0f);
            if (cs && cs->burst) speed *= fmodf((float)simClock + (a.rng % 97) * 0.01f, cs->burstOn + cs->burstOff) < cs->burstOn ? 1.0f : 0.33f; // (#1224) bursts
            const float reach = cs ? cs->reach : 0.5f * s.size.x + 1.0f;
            const bool atPlayer = preyIdx < 0;
            // A telegraphed attack (#165): in reach it winds up (a growl, a warning) and strikes kBiteWindUp later; the
            // hit goes through Combat_Damage (a shield block, knockback away from it). Out of reach by then: it missed.
            bool windUp = false, strike = false;
            if (cs) { // (#1223) the brain's timing (the same numbers for the surface hunters)
                if (bo.mood == Mood::Attack) speed = 0.0f;
                windUp = bo.windUpStarted; strike = bo.strike;
                // (#3092) A circle or back-off runs sideways or away instead of closing in, at the brain's own pace.
                if ((bo.moveKind == MoveKind::Circle || bo.moveKind == MoveKind::BackOff) && bo.mood == Mood::Chase) {
                    speed = s.run * bo.speed;
                    const Vector3 up = Vector3Normalize(curPos);
                    Vector3 d = Vector3Subtract(huntAt, curPos);
                    d = Vector3Subtract(d, Vector3Scale(up, Vector3DotProduct(d, up))); // the tangent plane: only the sideways part steers
                    const Vector3 n = Vector3Normalize(d);
                    if (bo.moveKind == MoveKind::BackOff) toward = Vector3Scale(n, -4.0f); // 4 m/s straight away from the target
                    else {
                        const Vector3 tang = Vector3Scale(Vector3CrossProduct(up, n), (float)bo.strafe);
                        toward = Vector3Scale(Vector3Normalize(Vector3Add(Vector3Scale(n, 0.35f), Vector3Scale(tang, 0.9f))), 4.0f); // (0.35, 0.9): mostly round it
                    }
                }
            } else {
                if (pdist < reach) { speed = 0.0f; windUp = a.windUpAt < 0.0 && simClock - a.lastBite > 1.2; } // (on simClock: tests step animals many times in a frame)
                strike = a.windUpAt >= 0.0 && simClock - a.windUpAt >= kBiteWindUp;
            }
            // (#1225) A thief going for a pile walks to it (no attack). A thrower: too close (under throwMin), it backs off; in
            // range, it stands and throws (a telegraphed wind-up, then a stone on an arc at the player's chest); further, it
            // closes in. Neither melees.
            if (goingTo) { a.state = State::Walk; windUp = strike = false; }
            else if (ranged) {
                windUp = strike = false;
                const ThrowerAct act = Squad_ThrowerAct(*cs, pdist);
                if (act == ThrowerAct::Retreat) { toward = Vector3Subtract(a.pos.toFloat(), tgLocal); speed = s.walk * 1.5f; a.throwWindAt = -1.0; }
                else if (act == ThrowerAct::Throw) {
                    speed = 0.0f;
                    if (a.throwWindAt < 0.0 && simClock - a.lastThrow > cs->throwCooldown && !a.squadDenied) {
                        a.throwWindAt = simClock;
                        FxEvent(a, *cs, CreatureEvent::Telegraph, body->id, a.pos.toFloat());
                        if (tg->session == 0) { const DVec3 atWind = body->toWorldD(a.pos); Subtitles_Event(cs->dart ? TextFormat("The %s charges up!", s.name.c_str()) : TextFormat("The %s winds up a throw!", s.name.c_str()), true, &atWind, Audio_GetListener()); } // (#4024, #1228) the charge reads by caption from the creature, not by toast
                    }
                    if (a.throwWindAt >= 0.0 && simClock - a.throwWindAt >= cs->throwWindUp) {
                        const Vector3 throwAt = a.pos.toFloat();
                        const Vector3 aup = Vector3Normalize(throwAt), tup = Vector3Normalize(tgLocal);
                        const Vector3 from = Vector3Add(throwAt, Vector3Scale(aup, cs->dart ? 1.1f : 1.6f)); // (the muzzle)
                        const Vector3 to = Vector3Add(tgLocal, Vector3Scale(tup, 1.1f)); // (its chest)
                        const float speed = cs->dart ? cs->dartSpeed : 16.0f;
                        // (#3296) A creature that aims checks the line first: rock in the way, or an ally standing in it, makes it
                        // hold the throw and try again in 0.5 s.
                        const bool smart = Mind_CunningCap(cs->mind) > 0.0f;
                        bool blocked = false;
                        if (smart) {
                            const bool clear = Throw_LineClear(from, to, [&](Vector3 p) { return body->densityAt(p); }, ISO_LEVEL);
                            std::vector<Vector3> allies;
                            for (size_t k = 0; k < animals.size(); ++k) {
                                const Animal& o = animals[k];
                                if (o.body == a.body && o.health > 0.0f && k != i && AnimalFaction(o) == cs->factionIdx &&
                                    Vector3Distance(o.pos.toFloat(), from) < 45.0f) { // (m: near enough to be in the way)
                                    allies.push_back(Vector3Add(o.pos.toFloat(), Vector3Scale(Vector3Normalize(o.pos.toFloat()), 1.0f))); // (its centre)
                                }
                            }
                            blocked = !clear || Throw_AllyInLine(from, to, allies, 0.8f); // (m: a body radius)
                        }
                        if (blocked) {
                            a.throwWindAt = -1.0; a.lastThrow = simClock - cs->throwCooldown + 0.5; // (retry in 0.5 s)
                        } else {
                            if (smart) ThrowAt(a.body, from, to, cs->throwDamage, a.netId, false, speed, cs->dart, tgtMotion[tg->session].vel, &a.brain.rng);
                            else ThrowAt(a.body, from, to, cs->throwDamage, a.netId, false, speed, cs->dart);
                            a.throwWindAt = -1.0; a.lastThrow = simClock;
                        }
                    }
                } else a.throwWindAt = -1.0;
            }
            // (#3250) The horn charge (creatures.txt charge=): from mid range it stands, head down (the wind-up), then rushes straight
            // along the heading it wound up on; a side step is the counter. It drives windUpAt, so whatever breaks off a wind-up
            // (flight, a stagger, a knock) breaks off the charge, and a joined player gets it in the wind-up flag.
            if (a.charging && a.windUpAt < 0.0) { a.charging = false; a.lastCharge = simClock; }
            bool chargeStart = false, chargeHit = false;
            if (cs && cs->charge > 0.0f && !goingTo && !ranged) {
                if (!a.charging && a.windUpAt < 0.0 && huntDist >= cs->chargeMin && huntDist <= cs->charge && simClock - a.lastCharge >= cs->chargeCooldown &&
                    (bo.mood == Mood::Chase || bo.mood == Mood::Attack) && Motor_Phase(a.brain.motor, simClock, cs->cooldown) == MotorPhase::Ready && !a.squadDenied &&
                    [&] { // the straight line to the target is free of build parts and rock (checked last: only when it would charge)
                        const float tall = s.size.y * (0.6f + 0.4f * a.age), chest = tall * 0.8f;
                        return !BlockedAlong(*body, curPos, huntAt, tall) &&
                               Throw_LineClear(Vector3Add(curPos, Vector3Scale(Vector3Normalize(curPos), chest)), Vector3Add(huntAt, Vector3Scale(Vector3Normalize(huntAt), chest)),
                                               [&](Vector3 p) { return body->densityAt(p); }, ISO_LEVEL);
                    }()) {
                    a.charging = chargeStart = true;
                    a.heading = atan2f(Vector3DotProduct(toward, north), Vector3DotProduct(toward, east)); // aimed now, then held
                    windUp = true; strike = false;
                }
                if (a.charging) {
                    Motor_StartCooldown(a.brain.motor, simClock); // no bite or ram of the brain's under it
                    if (!chargeStart) {
                        windUp = strike = false;
                        a.heading = a.windUpHeading;
                        const double t = simClock - a.windUpAt - cs->chargeWindUp; // s into the rush (< 0: still winding up)
                        speed = t < 0.0 ? 0.0f : cs->chargeSpeed;
                        if (t >= 0.0) {
                            const Vector3 ahead = Vector3Add(Vector3Scale(east, cosf(a.heading)), Vector3Scale(north, sinf(a.heading)));
                            const bool passed = Vector3DotProduct(toward, ahead) < 0.0f;
                            // over when it reaches the target, has run past it, or has run its length (GUESS: 1.5 x the trigger range)
                            if (huntDist < reach || (passed && huntDist > reach) || t > 1.5f * cs->charge / cs->chargeSpeed) { strike = chargeHit = true; speed = 0.0f; }
                        }
                    } else speed = 0.0f;
                    steer = false;
                }
            }
            if (windUp) {
                a.windUpAt = simClock; a.windUpHeading = a.heading; // (#1227) it faces this way until the strike
                if (cs && bo.windUp > 0.0f) a.windLen = bo.windUp; // (#3092) the running wind-up of this move (a heavy one is longer)
                if (chargeStart) a.windLen = cs->chargeWindUp;
                if (cs) FxEvent(a, *cs, CreatureEvent::Telegraph, body->id, curPos);
                if (atPlayer && tg->session == 0) { PlayerCue_Play(bo.heavy || chargeStart ? PlayerCue::WindupHeavy : PlayerCue::Windup); // (#3092) a heavy blow: louder, lower
                const DVec3 at = body->toWorldD(DVec3(a.pos)); // (#1635) a caption, not a toast: "<name> raises its pick", with its direction
                Subtitles_Event(s.name + " " + (cs && bo.heavy ? "raises its weapon high" : cs && !cs->sayWindup.empty() ? cs->sayWindup : std::string(s.night ? "lunges" : "lowers its head")), true, &at, Audio_GetListener()); } // (a remote player sees the wind-up in the animal's flags)
            }
            // (#3092) A feint broke off: the wind-up it had shown is withdrawn, and the player hears it.
            if (bo.feint) {
                a.windUpAt = -1.0;
                if (atPlayer && tg->session == 0) {
                    const DVec3 at = body->toWorldD(DVec3(a.pos));
                    CreatureCue_PlayAt(CreatureCue::Feint, at); // (#5255)
                    Subtitles_Event(s.name + " feints", true, &at, Audio_GetListener());
                }
            }
            if (strike) {
                a.windUpAt = -1.0;
                a.lastBite = simClock;
                if (chargeHit) { a.charging = false; a.lastCharge = simClock; } // (#3250)
                // (#1227) A creature's strike lands only in front of it (within 75 degrees of where it faces, GUESS): with its
                // facing held through the wind-up, stepping round it is the counter.
                bool inFront = true;
                if (cs && (CreatureTurnMask() & 4)) {
                    const Vector3 upA = Vector3Normalize(curPos);
                    Vector3 eA, nA; TangentFrame(upA, eA, nA);
                    const Vector3 fwdA = Vector3Add(Vector3Scale(eA, cosf(a.heading)), Vector3Scale(nA, sinf(a.heading)));
                    Vector3 toT = Vector3Subtract(huntAt, curPos);
                    toT = Vector3Subtract(toT, Vector3Scale(upA, Vector3DotProduct(toT, upA)));
                    if (Vector3Length(toT) > 0.3f) inFront = Vector3DotProduct(Vector3Normalize(toT), fwdA) >= cosf(75.0f * DEG2RAD);
                }
                if (huntDist < reach + 0.4f && inFront) {
                    float leechDealt = 0.0f;
                    DamageEvent e;
                    e.amount = (cs ? cs->damage : 8.0f) * Difficulty_ThreatScale() * a.dmgScale;
                    e.poise = cs && cs->poise > 0.0f ? cs->poise : e.amount * PoiseTune::kAttackPoisePerDamage; // (#1217) a strong bite or ram: 20
                    e.kind = (cs ? cs->bite : s.night) ? DamageKind::Bite : DamageKind::Melee;
                    if (cs) e.type = cs->type;
                    e.hasSource = true;
                    e.source = body->toWorldD(a.pos);
                    e.knockback = cs ? cs->knockback : s.night ? 3.0f : 6.0f; // a ram shoves harder than a bite
                    if (cs && bo.heavy) { e.amount *= cs->heavyDamage; e.poise *= 1.5f; e.knockback *= 1.3f; e.heavy = true; } // (#3092) a heavy blow
                    if (chargeHit) e.knockback *= 1.5f; // (#3250) GUESS: a charge throws further than a standing ram
                    e.sourceId = a.netId;
                    e.creatureStrike = true; // (#3685)
                    e.status = Elite_StrikeStatus(a.elite, e.status); // (#3355) Venomous: every landed hit poisons (the player's Status_Apply path in Combat_Damage reads e.status)
                    if (cs) e.faction = (uint8_t)std::max(0, cs->factionIdx);
                    if (!atPlayer) creatureHits.push_back({ animals[preyIdx].netId, a.netId, curPos, e }); // (#1223) applied after the loop
                    else if (tg->session != 0) { // (#334) a remote player: its client applies the hit (shield, health), the server the shove
                        if (gAnimalDamageRemote) { const RemoteHit rh = gAnimalDamageRemote(tg->session, e); if (rh.known) leechDealt = rh.dealt; if (rh.known && cs && Creature_HasMoves(*cs)) Move_NoteBite(a.brain.mem, rh.parried, rh.dodged, rh.blocked, rh.dealt, e.amount); } // (#3290) the same strike and efficacy memory as against the local player
                    } else {
                        const DamageResult r = Combat_Damage(LocalSession(), e);
                        leechDealt = r.dealt;
                        if (cs && Creature_HasMoves(*cs)) Move_NoteBite(a.brain.mem, r.parried, r.dodged, r.blocked, r.dealt, e.amount); // (#3092, #3280, #3290) what it met and its own-hit efficacy
                        if (cs && cs->corrode > 0 && !r.dodged && !r.parried && ToolOf(terrainTool.heldTool).type != ToolType::Hands) { // (#1226) its touch eats the tool
                            ToolWear_OnStroke(terrainTool.heldTool, cs->corrode);
                            const DVec3 atCorrode = body->toWorldD(DVec3(a.pos)); // (#4024) the corrode reads by caption from the creature, not by toast
                            Subtitles_Event(TextFormat("The %s corrodes your %s", s.name.c_str(), terrainTool.heldTool.c_str()), true, &atCorrode, Audio_GetListener());
                        }
                        bool parryHeld = false; // (#3686) the parry was resisted: the creature holds
                        if (r.parried) { // (#1218) a parry staggers the attacker (2 s, #1217)
                            if (a.poise.max <= 0.0f) Poise_Init(a.poise, Poise_CreatureMax(s.health));
                            const int staggers0 = a.poise.staggers;
                            Poise_Parry(a.poise, a.poise.max * PoiseTune::kParryPoiseShare, cs && cs->parryResist, PoiseTune::kParryStaggerTime); // (#3686) bosses/heavies resist: three parries break them
                            parryHeld = cs && cs->parryResist && a.poise.staggers == staggers0; // (#3686) no fresh stagger from this parry (worn, or mid-stagger/immune): it holds
                        }
                        PlayerCue_PlayHit(r.parried, r.dodged, r.blocked);
                        if (r.parried || r.dodged || r.blocked) { // (#4024) what it met you reads by caption from the creature, not by toast
                            const DVec3 atBlock = body->toWorldD(DVec3(a.pos));
                            Subtitles_Event(r.parried ? TextFormat(parryHeld ? "Parried! The %s holds" : "Parried! The %s staggers", s.name.c_str()) : r.dodged ? TextFormat("You dodge the %s", s.name.c_str()) : TextFormat("You block the %s", s.name.c_str()), true, &atBlock, Audio_GetListener());
                        }
                        else { // (#1635) the hit: a caption with its direction, not a toast
                            const DVec3 at = body->toWorldD(DVec3(a.pos));
                            Subtitles_Event(s.name + " " + (cs && !cs->sayHit.empty() ? cs->sayHit : std::string(s.night ? "bites you" : "hits you")), true, &at, Audio_GetListener());
                        }
                    }
                    if (a.elite && leechDealt > 0.0f) a.health = std::min(s.health, a.health + Elite_Leech(a.elite, leechDealt, s.health, a.leeched)); // (#3355) Vampiric heals half of what it dealt, at most 25% of max health a fight
                } else if (atPlayer && tg->session == 0) { const DVec3 at = body->toWorldD(DVec3(a.pos)); Subtitles_Event(s.name + " misses", false, &at, Audio_GetListener()); } // (#1635)
                else if (atPlayer && gAnimalMissRemote) gAnimalMissRemote(tg->session, a.netId, body->toWorldD(DVec3(a.pos))); // (#3907) a joined player: the same caption, on its client
            }
        } else if (a.fleeTimer > 0.0f) {
            a.fleeTimer -= step;
            a.state = State::Flee;
            if (sameBody && a.fleeFromPlayer) a.fleeFrom = tgLocal; // (#1850) not a predator or a fire: it keeps its place
            toward = Vector3Subtract(curPos, a.fleeFrom);
            steer = true;
            speed = s.run;
        } else if (sameBody && pdist > 2.5f && (now < a.followUntil || (pdist < 16.0f && !tg->held.empty() && std::find(s.diet.begin(), s.diet.end(), tg->held) != s.diet.end()))) {
            // Fed (30 s), or the player holds its food: it follows (wild ones too: the food wins).
            a.state = State::Follow;
            toward = Vector3Subtract(tgLocal, curPos);
            steer = true;
            speed = std::min(s.run, s.walk * 2.0f);
        } else if (s.wild && sameBody && pdist < 25.0f) {
            a.fleeTimer = 4.0f;
            a.fleeFrom = tgLocal;
            a.fleeFromPlayer = true;
            continue;
        } else if (s.hostile && a.chase >= 0 && a.chase < (int)animals.size() && animals[a.chase].body == a.body &&
                   Vector3Distance(animals[a.chase].pos.toFloat(), curPos) < 35.0f && !(s.night && !dark)) {
            // A predator after prey (Plan 5 A; chase only): it runs at it; close in, the prey bolts.
            a.state = State::Hunt;
            const Vector3 preyPos = animals[a.chase].pos.toFloat();
            toward = Vector3Subtract(preyPos, curPos);
            steer = true;
            speed = s.run * 0.75f;
            Animal& prey = animals[a.chase];
            if (Vector3Distance(preyPos, curPos) < 6.0f) { prey.fleeTimer = std::max(prey.fleeTimer, 3.0f); prey.fleeFrom = curPos; prey.fleeFromPlayer = false; }
        } else if (dark || (sameBody && Weather_StormHere())) { // night, or a storm: they shelter and rest
            a.state = State::Rest; // night
            a.fatigue = std::max(0.0f, a.fatigue - step / 90.0f);
        } else {
            // Needs (Plan 5 A): hunger grows (grazing eats it down), so does tiredness (resting sleeps it off);
            // when the current activity runs out, the strongest pull wins - graze, wander (more so when the
            // herd has drifted off: it heads back to it), or lie down for a rest.
            a.hunger = std::min(1.0f, a.hunger + step / 240.0f);
            a.fatigue = std::min(1.0f, a.fatigue + step / (a.state == State::Walk ? 300.0f : 600.0f));
            if (a.state == State::Graze) a.hunger = std::max(0.0f, a.hunger - step / 25.0f);
            if (a.state == State::Rest) a.fatigue = std::max(0.0f, a.fatigue - step / 40.0f);
            const float herdAway = a.herdSize > 0 ? Vector3Distance(a.herdCentre, curPos) : 0.0f;
            a.timer -= step;
            if (a.timer <= 0.0f) {
                const float graze = a.hunger * 1.2f + 0.1f * Rand01(a.rng);
                const float walk = 0.35f + (herdAway > 12.0f ? 0.6f : 0.0f) + 0.25f * Rand01(a.rng);
                const float rest = a.fatigue * 1.1f + 0.05f * Rand01(a.rng);
                a.state = graze >= walk && graze >= rest ? State::Graze : walk >= rest ? State::Walk : State::Rest;
                if (a.state == State::Walk) a.heading += (Rand01(a.rng) - 0.5f) * 2.2f;
                a.timer = a.state == State::Walk ? 2.0f + 5.0f * Rand01(a.rng) : a.state == State::Rest ? 8.0f + 10.0f * Rand01(a.rng) : 2.0f + 6.0f * Rand01(a.rng);
            }
            if (a.state == State::Walk) {
                speed = s.walk;
                if (herdAway > 12.0f) { toward = Vector3Subtract(a.herdCentre, curPos); steer = true; } // back to the herd
            }
        }
        if (cs && (bo.mood == Mood::Warn || bo.mood == Mood::Withdraw)) { // (#3690) stands facing the player, or walks home
            toward = Vector3Subtract(bo.goal, curPos);
            steer = true;
            speed = bo.move ? s.run : 0.0f;
            a.state = bo.mood == Mood::Warn ? State::Hunt : State::Walk;
            a.windUpAt = -1.0; a.fleeTimer = 0.0f;
            if (bo.mood == Mood::Warn && (bo.target == 0 || (bo.target & kPlayerPercept))) a.heardPlayerAt = simClock; // a blind one keeps hold of who it warns
        }
        if (steer) {
            const float x = Vector3DotProduct(toward, east), y = Vector3DotProduct(toward, north);
            if (x * x + y * y > 1e-6f) a.heading = atan2f(y, x);
        }
        // A planned route (#253): head for its next point while the goal stays put (within 6 m) and the route is fresh.
        // Fleeing, the goal is a point 25 m on away from the threat.
        a.planWait = std::max(0.0f, a.planWait - step);
        // (#3776 slice 1) The schedule, not the brain, says where a settler goes. The clock's hour comes from the body's
        // own turn (max |spin|, rad/s -> seconds per day -> hours), the goals from its first plot (settlers.h).
        // GUESS: settlersched.h (Duty, Schedule_Hour, Schedule_Duty, Schedule_Goal) is not in the tree yet, so the day
        // below is local until that header lands: sleep 22:00-06:00, eat 07:00-08:00 and 18:00-19:00, work 08:00-18:00.
        if (cs && cs->id == "settler") { // (cs is null for a species with no creatures.txt row)
            const SettlerGoals& goals = Settler_GoalsFor(*body);
            const float spin = std::max({ fabsf(body->spin.x), fabsf(body->spin.y), fabsf(body->spin.z) });
            const double dayLength = spin > 1e-6f ? 360.0 / (double)spin : 1200.0; // (s for one turn; 1200 s as elsewhere with no spin)
            const double hour = fmod(simClock / dayLength * 24.0, 24.0);
            const bool sleep = hour < 6.0 || hour >= 22.0, eat = (hour >= 7.0 && hour < 8.0) || (hour >= 18.0 && hour < 19.0), work = !sleep && !eat;
            const std::vector<Vector3>& kind = sleep ? goals.bed : eat ? goals.table : work ? goals.work : goals.bed;
            Vector3 goal = curPos; // no point of that kind: it stays where it is
            float best = 1e30f;
            for (size_t k = 0; k < kind.size(); ++k) { // the nearest, `i` breaking ties the same way every frame
                const float d = Vector3Distance(kind[k], curPos) + (float)(k % 64 == i % 64 ? 0 : 1e-6);
                if (d < best) { best = d; goal = kind[k]; }
            }
            if (sleep || Vector3Distance(goal, curPos) < 1.0f) { a.state = State::Rest; steer = false; speed = 0.0f; }
            else { a.state = State::Walk; toward = Vector3Subtract(goal, curPos); steer = true; speed = s.walk; }
        }
        const Vector3 goalPt = !steer ? curPos : a.state == State::Flee && Vector3Length(toward) > 1e-3f
            ? Vector3Add(curPos, Vector3Scale(Vector3Normalize(toward), 25.0f)) : Vector3Add(curPos, toward);
        if (!a.path.empty()) {
            a.pathAge += step;
            if (!steer || speed <= 0.0f || a.pathAge > 10.0f || Vector3Distance(a.pathGoal, goalPt) > 6.0f) a.path.clear();
            while (!a.path.empty() && Vector3Distance(a.path.front(), curPos) < 0.7f) a.path.erase(a.path.begin());
            if (!a.path.empty()) {
                const Vector3 w = Vector3Subtract(a.path.front(), curPos);
                a.heading = atan2f(Vector3DotProduct(w, north), Vector3DotProduct(w, east));
                a.detourTime = 0.0f;
            }
        }
        // (#1227 playtest: "perfectly tracks player, so getting a hit from behind is very hard ... when it starts winding up an
        // attack, it should lock its looking angle") Creatures: a wound-up attack holds the facing it began with (step aside or
        // behind it then), and hunting they turn at most kCreatureTurnRate (GUESS), not straight at the player every step.
        // (#1227, user 2026-11-22) Cave species stay underground: they give up a chase at the cave mouth (a step out under the
        // open sky fails, tryStep below). Only the Lost Miner may come out near a mouth at night; by day, or a cave creature
        // caught outside, it walks back to where it spawned.
        PROFILE_SCOPE("creatures: move"); // (#1649) the leash, the steps, the path plan (to the end of this animal)
        bool leashed = false, outside = false;
        if (cs && cs->habitat == Habitat::Cave && a.hasHome) {
            leashed = true;
            if (s.id == "lost_miner" && dark && field) {
                std::vector<PlanetField::CaveEntrance> ents;
                field->caveEntrancesNear(Vector3SubtractValue(curPos, 30.0f), Vector3AddValue(curPos, 30.0f), ents);
                if (!ents.empty()) leashed = false; // out at night near a mouth: allowed
            }
            outside = leashed && OpenSkyOver(*body, curPos);
            if (outside) { // back under rock: toward its home, at a walk, the chase dropped
                Vector3 h = Vector3Subtract(a.home, curPos);
                h = Vector3Subtract(h, Vector3Scale(up, Vector3DotProduct(h, up)));
                if (Vector3Length(h) > 0.5f) {
                    a.heading = atan2f(Vector3DotProduct(h, north), Vector3DotProduct(h, east));
                    a.windUpAt = -1.0; a.state = State::Walk; steer = true; speed = std::max(speed, s.walk);
                } else if (Vector3Distance(a.home, curPos) > 3.0f) { // (#1717) its home straight below (stranded over its cave by
                    a.pos = a.prevPos = DVec3(a.home);                  // the old surface fallback): back down to it
                    a.windUpAt = -1.0; a.moveSpeed = 0.0f;
                }
            }
        }
        // (#1717) Close in on its prey (the turn-rate rule's case): the detours and the stuck rule turned it up to ~180 degrees at
        // once, past the rule; it then turned back at 180 deg/s, met the same obstacle and flipped again (the user: "turning
        // slowly one way, flipping 180, turning back"). Close in it only sidesteps (up to ~57 degrees) or stands facing its prey.
        static const bool closeHuntOn = !(getenv("RAYLIBGAME_CLOSE_HUNT") && getenv("RAYLIBGAME_CLOSE_HUNT")[0] == '0'); // A/B: 0 the old turns
        const bool closeHunt = closeHuntOn && cs && CreatureTurnRules() && (CreatureTurnMask() & 2) && (a.state == State::Hunt || bo.mood == Mood::Alert) && !goingTo && huntDist < 6.0f; // (#1717: Alert too: it snapped to the noise, then turned back)
        if (cs && CreatureTurnRules()) {
            if ((CreatureTurnMask() & 1) && a.windUpAt >= 0.0 && a.state == State::Hunt) a.heading = a.windUpHeading; // (an attack under way: not a thief turned to a pile)
            else if ((CreatureTurnMask() & 2) && (a.state == State::Hunt || bo.mood == Mood::Alert) && !goingTo && huntDist < 6.0f) { // (#1717: Alert too) // (close in, where getting behind it matters; beyond, it paths and turns freely: a thief at a distance missed its pile)
                constexpr float kCreatureTurnRate = 3.14159265f; // rad/s: 180 degrees a second
                float d = a.heading - a.prevHeading;
                d = atan2f(sinf(d), cosf(d));
                const float maxTurn = kCreatureTurnRate * step;
                if (fabsf(d) > maxTurn) a.heading = a.prevHeading + (d > 0.0f ? maxTurn : -maxTurn);
            }
        }
        if (Combat1_On()) speed *= Status_SpeedFactor(a.status); // (#1215) chilled 0.7, frozen 0
        speed *= Elite_SpeedMul(a.elite); // (#3355) Frenzied x1.25, Armoured x0.9
        if (speed <= 0.0f) { a.moveSpeed = 0.0f; continue; }
        // Move along the surface; turn away from water, cliffs and build parts.
        const float stepLen = speed * step * (0.6f + 0.4f * a.age);
        const float height = s.size.y * (0.6f + 0.4f * a.age);
        // The ground ahead within a 40 degree climb or drop of where it stands (a steeper step is a wall or a
        // cliff), with room for its body above (no walking under overhangs into rock).
        // A small ledge (up to 0.35 m, less for small kinds) can be stepped up or hopped down whatever the stride:
        // the 0.25 m terrain lattice and digs make steps the old height map never had.
        const float reach = std::max(stepLen * 0.84f + 0.05f, std::min(0.35f, height * 0.45f));
        // Going somewhere (chasing, fleeing, following, back to the herd) it leaps ledges up to 1.3x its height (1.2 m at
        // most) and hops down 1.5 m; grazing and wandering it keeps to small steps. Taller cliffs still stop it.
        const float reachUp = steer ? std::max(reach, std::min(1.2f, height * 1.3f)) : reach;
        const float reachDown = steer ? std::max(reach, 1.5f) : reach;
        // Heading somewhere (the player, the herd, away from a threat) and blocked: go round (#223: real terrain has
        // ledges, pits and basins the height map hid). The detour is held for a while - following the obstacle on one
        // side, turning as far as backing off - before aiming at the target again, so a pocket or a long ledge
        // doesn't trap it pushing straight into the same edge.
        if (closeHunt) a.detourTime = 0.0f; // (#1717) no held detour close in: it turned it past the turn-rate rule
        else if (steer && a.detourTime > 0.0f) { a.detourTime -= step; a.heading = a.detourHeading; }
        else if (a.detourTime > 0.0f) a.detourTime = 0.0f;
        // (#1650 slice 3) The step's probes run after this loop for every mover at once (pass 2), and what follows them in
        // the loop's order (pass 3, below the loop).
        MoveReq mr;
        mr.net = a.netId; mr.body = body; mr.field = field; mr.east = east; mr.north = north; mr.curPos = curPos; mr.pos = a.pos;
        mr.stepLen = stepLen; mr.height = height; mr.reachUp = reachUp; mr.reachDown = reachDown; mr.speed = speed; mr.step = step;
        mr.heading = a.heading; mr.detourSide = a.detourSide; mr.sizeX = s.size.x; mr.leashed = leashed; mr.outside = outside;
        mr.steer = steer; mr.goalPt = goalPt; mr.rng = a.rng; mr.closeHunt = closeHunt;
        moveReqs.push_back(mr);
    }
    const auto tProbe0 = std::chrono::steady_clock::now(); // (#1650)
    // (#1650 slice 3) Pass 2: the probes, in parallel.
    std::vector<MoveRes> moveRes(moveReqs.size());
    { PROFILE_SCOPE("creatures: probes"); AiParallelFor((int)moveReqs.size(), [&](int k) { ProbeMove(moveReqs[k], moveRes[k]); }); }
    // Pass 3: applied in the loop's order on this thread (the path search is one shared search).
    std::unordered_map<uint64_t, int> indexOfNet;
    if (!moveReqs.empty()) { indexOfNet.reserve(animals.size()); for (size_t k = 0; k < animals.size(); ++k) indexOfNet[animals[k].netId] = (int)k; }
    const auto tApply0 = std::chrono::steady_clock::now(); // (#1650)
    PROFILE_SCOPE("creatures: apply");
    for (size_t k = 0; k < moveReqs.size(); ++k) {
        const MoveReq& mr = moveReqs[k];
        const MoveRes& res = moveRes[k];
        auto itI = indexOfNet.find(mr.net);
        if (itI == indexOfNet.end()) continue;
        const int i = itI->second;
        Animal& a = animals[i];
        const PlanetField* field = mr.field;
        const Planetoid* body = mr.body;
        const Vector3 curPos = mr.curPos, east = mr.east, north = mr.north, goalPt = mr.goalPt;
        const bool steer = mr.steer;
        const float step = mr.step, speed = mr.speed, stepLen = mr.stepLen, height = mr.height, reachUp = mr.reachUp, reachDown = mr.reachDown;
        Vector3 at = res.at0;
        DVec3 nextPos = res.next0;
        bool headingMoved = false; // a plan turned it: the detour from pass 2 was for the old heading
        bool ok = res.ok0;
        if (ok && a.detourTime <= 0.0f) a.detourSide = 0.0f;
        if (!ok && steer && !a.path.empty()) { a.path.clear(); a.planWait = 1.0f; } // the route's step failed (a thin wall between cells)
        // Blocked on the way somewhere: plan a route round (one plan a frame for all animals, then a 3 s wait after a
        // failed one); the local detour below covers the time between.
        // One search at a time, resumed across updates: its owner continues it (standing while it thinks, a few frames);
        // a search nobody has touched for 30 updates (its animal got going, or was removed) is dropped.
        if (gSearch.active && frameNo - gSearch.lastFrame > 30) gSearch.active = false;
        const bool mySearch = gSearch.active && gSearch.owner == (int)i && Vector3Distance(gSearch.from, curPos) < 3.0f;
        if (!ok && steer && a.path.empty() && (mySearch || (a.planWait <= 0.0f && !gSearch.active)) && plansLeft > 0) {
            --plansLeft; PROFILE_SCOPE("creatures: path"); // (#1649)
            if (!mySearch) PathBegin(*body, *field, curPos, goalPt, height, std::max(reachUp, 0.35f), std::max(reachDown, 0.35f), (int)i, frameNo);
            std::vector<Vector3> route;
            if (!PathStep(route, frameNo)) { a.moveSpeed = 0.0f; continue; } // still searching: wait for it
            if (!route.empty()) {
                a.path = std::move(route);
                a.pathGoal = goalPt; a.pathAge = 0.0f; a.planWait = 1.0f;
                const Vector3 w = Vector3Subtract(a.path.front(), curPos);
                a.heading = atan2f(Vector3DotProduct(w, north), Vector3DotProduct(w, east));
                a.detourTime = 0.0f;
                MoveReq turned = mr; turned.heading = a.heading;
                ok = ProbeStep(turned, a.heading, at, nextPos); // (one creature a frame at most: on this thread)
                headingMoved = true;
            } else a.planWait = 3.0f;
        }
        if (!ok && steer) {
            if (!headingMoved && res.detourTried) { // the detour pass 2 probed, for this heading and side
                a.detourSide = res.detourSideInit; a.rng = res.rngAfter;
                if (res.detourOk) {
                    ok = true; at = res.atD; nextPos = res.nextD;
                    a.heading += res.detourSide * res.detourTurn;
                    a.detourSide = res.detourSide;
                    a.detourHeading = a.heading;
                    a.detourTime = 1.5f;
                }
            } else { // a plan turned it this frame: the detour from the new heading, here
                if (a.detourSide == 0.0f) a.detourSide = Rand01(a.rng) < 0.5f ? 1.0f : -1.0f;
                MoveReq turned = mr; turned.heading = a.heading;
                for (float turn : { 0.5f, 1.0f, 1.6f, 2.2f, 3.1f }) if (!mr.closeHunt || turn < 1.05f) // (#1717) sidesteps only close in
                    for (float side : { a.detourSide, -a.detourSide })
                        if (!ok && ProbeStep(turned, a.heading + side * turn, at, nextPos)) {
                            ok = true;
                            a.heading += side * turn;
                            a.detourSide = side;
                            a.detourHeading = a.heading;
                            a.detourTime = 1.5f;
                        }
            }
        }
        if (ok) {
            a.pos = nextPos;
            a.moveSpeed = speed;
            const float gaitBefore = a.gait;
            a.gait += stepLen / std::max(0.25f, mr.sizeX * 0.45f) * PI; // one stride per ~0.9 body lengths
            Footfall(a, gaitBefore);
            a.stuckTime = 0.0f;
        } else {
            // Blocked (water, a cliff, a wall): turn away; stuck a while, turn harder and pick a new activity.
            a.moveSpeed = 0.0f;
            a.stuckTime += step;
            // (#3250) A blocked rush is over: no turn away (the charge would turn it back every step, facing off and twitching)
            if (a.charging && a.windUpAt >= 0.0) { a.charging = false; a.windUpAt = -1.0; a.lastCharge = simClock; continue; }
            if (mr.closeHunt && a.stuckTime <= 4.0f) continue; // (#1717) close in on its prey: it stands facing it, no flip
            a.heading += PI * (0.6f + 0.6f * Rand01(a.rng)) * (a.stuckTime > 2.0f ? 1.5f : 1.0f);
            a.timer = 1.0f + Rand01(a.rng);
            if (a.stuckTime > 4.0f) { a.state = State::Graze; a.stuckTime = 0.0f; }
        }
        // (#1717) Close in on its prey, its facing keeps the turn rate through this pass too: a sidestep or a planned route turned
        // it up to ~75 degrees in one update. It may step sideways, but it turns at 180 deg/s.
        if (mr.closeHunt) {
            const float d = atan2f(sinf(a.heading - mr.heading), cosf(a.heading - mr.heading)), m = PI * step;
            if (fabsf(d) > m) a.heading = mr.heading + (d > 0.0f ? m : -m);
        }
    }
    const auto tAfter0 = std::chrono::steady_clock::now(); // (#1650)
    // Penned: build parts within 30 m in all eight directions around an animal near the player
    // (checked every 2 s; the quest's "pen two animals").
    // (#1650) A pass over the animals starts every 2 s and is spread over the next updates, 8 animals each: at once it cost
    // 6-7 ms in a crowd (eight 30 m walls probed for each of 200 animals): the creature step's p99.
    {
        static size_t penCursor = 0; static int penCount = 0; static bool penPass = false;
        if (here && !penPass && SimTime() - lastPenCheck > 2.0) { lastPenCheck = SimTime(); penPass = true; penCursor = 0; penCount = 0; }
        if (penPass) {
            if (!here) penPass = false;
            for (int k = 0; penPass && k < 8; ++k, ++penCursor) {
                if (penCursor >= animals.size()) { penPass = false; pennedNow = penCount; QuestBook_AtLeast("penned", penCount); break; }
                const Animal& a = animals[penCursor];
                const Vector3 ap = a.pos.toFloat();
                if (a.body != here->name || Vector3Distance(ap, playerLocal) > 120.0f) continue;
                if (IsPenned(*here, ap)) ++penCount;
            }
        }
    }
    const auto tGone0 = std::chrono::steady_clock::now(); // (#1650)
    // Night hunters gone at daylight.
    for (int k = (int)gone.size() - 1; k >= 0; --k) animals.erase(animals.begin() + gone[k]);
    if (!gone.empty()) aimed = -1;
    // (#1223) Creatures' strikes on each other, gathered in the loop (a kill shifts the list), found again by id.
    for (const CreatureHit& h : creatureHits) { const int t = IndexOfNet(h.target); if (t >= 0) HitByCreature(t, h.e, h.attacker, h.from); }
    creatureHits.clear();
    const auto tProj0 = std::chrono::steady_clock::now(); // (#1650)
    StepProjectiles(world, dt); // (#1225) thrown stones and spears in flight
    const auto tBreed0 = std::chrono::steady_clock::now(); // (#1650)
    // Breeding: two fed adults of a kind within 6 m make a young one (once every 5 min of world time).
    for (size_t i = 0; i < animals.size(); ++i) {
        Animal& a = animals[i];
        if (!a.fed || a.age < 1.0f || now - a.lastBred < kBreedWait) continue;
        for (size_t j = i + 1; j < animals.size(); ++j) {
            Animal& b = animals[j];
            if (b.species != a.species || b.body != a.body || !b.fed || b.age < 1.0f || now - b.lastBred < kBreedWait) continue;
            if ((a.pos - b.pos).length() > 6.0) continue;
            a.fed = b.fed = false;
            a.lastBred = b.lastBred = now;
            Animal young = a;
            young.pos = young.prevPos = (a.pos + b.pos) * 0.5;
            young.age = 0.0f;
            young.health = species[a.species].health * 0.5f;
            young.followUntil = -1.0;
            young.rng = a.rng ^ 0x9e37u;
            young.netId = NetId_Allocate(NetKind::Animal);
            young.dealt.clear(); // (#3421) a newborn has no contributors
            young.knocked = false; young.knock = {}; // (#2787)
            const bool seen = here && here->name == a.body; // before the push: it may move the vector (a, b)
            const std::string kind = species[a.species].name;
            const DVec3 atBirth = seen ? here->toWorldD((a.pos + b.pos) * 0.5) : DVec3{}; // (#4024) before the push: the pair's midpoint
            animals.push_back(young);
            if (seen) Subtitles_Event(TextFormat("A young %s was born", kind.c_str()), true, &atBirth, Audio_GetListener()); // the birth reads by caption at the pair, not by toast
            QuestBook_Count("bred");
            break;
        }
    }
    const auto tTrail0 = std::chrono::steady_clock::now(); // (#1650)
    { // (#1108) the trail: where each animal was, for the server's rewound hit checks
        const double now = SimTime();
        for (Animal& a : animals) {
            if (a.trail.empty() || a.trail.back().first < now) a.trail.push_back({ now, a.pos.toFloat() });
            size_t drop = 0;
            while (drop < a.trail.size() && a.trail[drop].first < now - kTrailSeconds) ++drop;
            if (drop) a.trail.erase(a.trail.begin(), a.trail.begin() + (long)drop);
        }
    }
    if (mindsRan > 0) gMindMeanMs = accDecide / mindsRan; // (#3689) the measured ms one mind cost this update
    lastUpdateMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    { // (#1650) RAYLIBGAME_CREATURE_SLOW=<ms>: an update slower than that prints where its time went
        static const double slowMs = getenv("RAYLIBGAME_CREATURE_SLOW") ? atof(getenv("RAYLIBGAME_CREATURE_SLOW")) : 0.0;
        if (slowMs > 0.0 && lastUpdateMs > slowMs) { auto ms = [](std::chrono::steady_clock::time_point a, std::chrono::steady_clock::time_point b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
            printf("creatures: slow update %.2f ms: before the loop %.2f, loop %.2f (settle %.2f, brain %.2f; %zu movers), probes %.2f, apply %.2f, pens %.2f, removals+hits %.2f, projectiles %.2f, breeding %.2f, trails %.2f\n",
                   lastUpdateMs, ms(t0, tLoop0), ms(tLoop0, tProbe0), accSettle, accBrain, moveReqs.size(), ms(tProbe0, tApply0), ms(tApply0, tAfter0),
                   ms(tAfter0, tGone0), ms(tGone0, tProj0), ms(tProj0, tBreed0), ms(tBreed0, tTrail0), ms(tTrail0, std::chrono::steady_clock::now()));
            printf("creatures:   slowest brain %.2f ms: %s\n", worstBrain, worstBrainWho.c_str());
            printf("creatures:   minds planned %d of %zu, ran %d, engaged %d, %.3f ms each, budget %.1f ms\n",
                   mindsPlanned, animals.size(), mindsRan, mindsEngaged, gMindMeanMs, MindSched::kBudgetMs); }
    }
}

float Animals_RewindDistance(const std::vector<std::pair<double, Vector3>>& trail, Vector3 current, Vector3 from, double now, double window) {
    float best = Vector3Distance(current, from);
    for (const auto& [t, p] : trail) if (t >= now - window) best = std::min(best, Vector3Distance(p, from));
    return best;
}
float Animals_HitDistance(int i, Vector3 from, double window) {
    if (i < 0 || i >= (int)animals.size()) return 1e30f;
    return Animals_RewindDistance(animals[i].trail, animals[i].pos.toFloat(), from, SimTime(), window);
}

// ---- (#1216) Melee in phases (combat step 2, melee.h) ----
// LMB at a creature (aimed at, locked on, or inside the light swing's arc and reach) starts a swing; the rest of LMB stays
// the terrain tool's. The swing runs on sim time with this frame's view: each step of its hit window sweeps the blade
// across the arc against every creature's body capsule, once per creature per swing; terrain and parts in front of a
// creature shield it. Middle mouse toggles a soft lock-on (the view eases toward the creature). RAYLIBGAME_COMBAT2=0: the
// old one-click hit.
namespace {
MeleeState gMelee;
double gMeleeClock = -1.0;
int gMeleeShocks = 0, gMeleeStaggers = 0, gMeleeDodges = 0;
uint64_t gLockNet = 0;              // the soft lock-on's creature (0: none)
Vector2 gLockScreen{ -1.0f, -1.0f }; // where it is on screen (the HUD marker)
WeaponClass gMeleeClass = WeaponClass::Tools;
WeaponSpec gMeleeSpec = Weapon_Spec(WeaponClass::Tools); // (#1219) this swing's spec (the held copy's timing)
int gMeleeHits = 0;                 // hits landed (tests)
bool PlayerSwinging() { return gMelee.phase != MeleePhase::Idle; } // (#3092) the player's melee swing is running
Senses PlayerSenses() { Senses s; s.known = true; s.phase = (uint8_t)gMelee.phase; s.heavy = gMelee.heavy; s.guardUp = survival.blocking || survival.parrying; s.winded = survival.windedLeft > 0.0f; s.weaponClass = (uint8_t)gMeleeClass; s.weaponReach = gMeleeSpec.reach; s.weaponArcDeg = gMeleeSpec.arcDeg; s.shield = Shield_Of(inventory.offHand().id) != nullptr; s.aiming = Ranged_Aiming(); return s; } // (#3248) what the local player shows
float SenseReactDelay() { return Difficulty_ReactDelay(worldDifficulty); } // (#3248, #3265) s the creatures see the player's phase late: resources/data/difficulty.txt, 0.25 / 0.18 / 0.12 by difficulty



// Its body as a capsule along its length (body-local), its radius half its height or width.
void AnimalCapsule(const Animal& a, Vector3& q0, Vector3& q1, float& r) {
    const Species& s = species[a.species];
    const float scale = 0.6f + 0.4f * a.age;
    const Vector3 p = a.pos.toFloat();
    const Vector3 up = Vector3Normalize(p), fwd = AnimalForward(a);
    r = 0.5f * std::max(s.size.x, s.size.y) * scale;
    const Vector3 c = Vector3Add(p, Vector3Scale(up, 0.5f * s.size.y * scale));
    const float hl = std::max(0.0f, 0.5f * s.size.z * scale - r);
    q0 = Vector3Subtract(c, Vector3Scale(fwd, hl)); q1 = Vector3Add(c, Vector3Scale(fwd, hl));
}

Vector3 AnimalCentre(const Animal& a) {
    const Species& s = species[a.species];
    const Vector3 p = a.pos.toFloat();
    return Vector3Add(p, Vector3Scale(Vector3Normalize(p), 0.5f * s.size.y * (0.6f + 0.4f * a.age)));
}

// Where it is drawn this frame: between the last two simulation steps (#315; a jump over 2 m is a teleport).
static DVec3 DrawnPos(const Animal& a) {
    if (a.prevValid && (a.prevPos - a.pos).length() < 2.0) return a.prevPos + (a.pos - a.prevPos) * (double)SimAlpha();
    return a.pos;
}

// (#1712) AnimalCentre where it is drawn, in render space.
Vector3 DrawnCentre(const Scene& world, const Planetoid& body, const Animal& a) {
    const DVec3 p = DrawnPos(a);
    const Vector3 up = Vector3Normalize(p.toFloat());
    return RenderPos(world, body, p + DVec3(up) * (double)(0.5f * species[a.species].size.y * (0.6f + 0.4f * a.age)));
}
} // namespace

Vector3 Animals_CentreOf(int i) { return i >= 0 && i < (int)animals.size() ? AnimalCentre(animals[i]) : Vector3{ 0, 0, 0 }; }
bool Animals_Resists(int i, const DamageEvent& e) { // (#3391) a resistance (not armour, not a weakness) to a component of the hit
    if (i < 0 || i >= (int)animals.size() || !Combat1_On()) return false;
    const Resistances res = ResistOf(animals[i]);
    return res.r[(int)e.type] > 0.0f || (e.extraAmount > 0.0f && res.r[(int)e.extraType] > 0.0f);
}

int Animals_SegmentHit(const std::string& body, Vector3 a, Vector3 b, float radius, Vector3* at) {
    const float len = Vector3Distance(a, b);
    int best = -1; float bestT = 1e30f;
    for (size_t i = 0; i < animals.size(); ++i) {
        const Animal& an = animals[i];
        if (an.body != body) continue;
        Vector3 q0, q1, on; float r;
        AnimalCapsule(an, q0, q1, r);
        if (Vector3Distance(a, q0) > len + r + radius + Vector3Distance(q0, q1)) continue; // (far: skip the segment test)
        if (Melee_SegmentDistance(a, b, q0, q1, &on) >= r + radius) continue;
        const float t = Vector3Distance(a, on);
        if (t < bestT) { bestT = t; best = (int)i; if (at) *at = on; }
    }
    return best;
}

namespace {

// Terrain or a part between the eye and a point (body-local) on `here`.
bool Shielded(Scene& world, Planetoid& here, Vector3 eye, Vector3 at) {
    const Vector3 d = Vector3Subtract(at, eye);
    const float len = Vector3Length(d);
    if (len < 0.2f) return false;
    const Vector3 dir = Vector3Scale(d, 1.0f / len);
    TerrainHit th;
    if (RaycastTerrain(world, Ray{ here.toWorld(eye), here.dirToWorld(dir) }, len, th) && th.distance < len - 0.15f) return true;
    if (here.plots)
        for (auto& pl : here.plots->plots) { Int3 c, f; float dd; if (pl->raycast(eye, dir, len - 0.15f, c, f, dd)) return true; }
    return false;
}

std::string HeldSkillItem() { const std::string& h = terrainTool.heldTool; return Weapon_ClassOf(h) == WeaponClass::Tools && ToolOf(h).type == ToolType::Hands ? std::string() : h; } // (#3358) "" = a fist: a composed weapon is ToolType::Hands too, so only a non-weapon in hand counts

void MeleeFrame(Scene& world, const PlayerInput& in, Planetoid* here, Vector3 dirW) {
    const double now = SimTime();
    const float dt = gMeleeClock < 0.0 ? 0.0f : (float)std::clamp(now - gMeleeClock, 0.0, 0.1);
    gMeleeClock = now;
    if (gMelee.phase == MeleePhase::Idle) { // (#1219) the held copy's own timing: its weight against its class's iron one
        gMeleeClass = Weapon_ClassOf(terrainTool.heldTool);
        gMeleeSpec = Weapon_SpecOf(terrainTool.heldTool, gToolDataOf ? gToolDataOf(terrainTool.heldTool) : std::string());
        const std::string si = HeldSkillItem(); // (#3358) skill perks scale the held copy's timing and reach for this swing
        const float sp = (float)SkillPlay_MeleeStat(si, "speed");
        gMeleeSpec.windUp /= sp;
        gMeleeSpec.hit /= sp;
        gMeleeSpec.recovery /= sp;
        gMeleeSpec.reach *= (float)SkillPlay_MeleeStat(si, "reach");
        gMeleeSpec.arcDeg *= (float)SkillPlay_MeleeStat(si, "arc");
    }
    if (!gAbility.active.empty() && now > gAbility.activeUntil) { gAbility.active.clear(); gAbility.activeKind.clear(); } // (#3433) the window is over; the cooldown stays
    const bool abFast = Ability_Active(gAbility, now, "spin") || Ability_Active(gAbility, now, "flurry");
    WeaponSpec fastSpec = gMeleeSpec; // (#3433) a copy at half the timing inside the window (GUESS)
    if (abFast) { fastSpec.windUp *= 0.5f; fastSpec.hit *= 0.5f; fastSpec.recovery *= 0.5f; }
    const WeaponSpec& w = abFast ? fastSpec : gMeleeSpec;
    const bool live = here && !player.flyMode && in.enabled && !buildTool.active && !survival.dead;
    if (!here || survival.dead || player.flyMode) { gMelee = MeleeState{}; gLockNet = 0; gLockScreen = { -1.0f, -1.0f }; return; }
    const Vector3 eye = here->toLocal(world.camera.position);
    const Vector3 fwd = here->dirToLocal(dirW);
    const Vector3 up = Vector3Length(eye) > 1.0f ? Vector3Normalize(eye) : Vector3{ 0, 1, 0 };

    // The soft lock-on: middle mouse takes the creature nearest the view's centre (within 35 degrees and 12 m), again lets go.
    if (live && in.hit(Act::LockOn)) {
        if (gLockNet) gLockNet = 0;
        else {
            float best = cosf(MeleeTune::kLockConeDeg * DEG2RAD);
            for (const Animal& a : animals) {
                if (a.body != here->name) continue;
                const Vector3 to = Vector3Subtract(AnimalCentre(a), eye);
                const float d = Vector3Length(to);
                if (d > MeleeTune::kLockRange || d < 0.1f) continue;
                const float c = Vector3DotProduct(Vector3Scale(to, 1.0f / d), fwd);
                if (c > best && !Shielded(world, *here, eye, AnimalCentre(a))) { best = c; gLockNet = a.netId; }
            }
            if (!gLockNet) GameUI_Toast("Nothing to lock on to");
        }
    }
    int lockIdx = gLockNet ? IndexOfNet(gLockNet) : -1;
    if (gLockNet && (lockIdx < 0 || animals[lockIdx].body != here->name ||
                     Vector3Distance(AnimalCentre(animals[lockIdx]), eye) > MeleeTune::kLockKeep)) { gLockNet = 0; lockIdx = -1; }
    gLockScreen = lockIdx >= 0 ? GetWorldToScreen(DrawnCentre(world, *here, animals[lockIdx]), world.camera) : Vector2{ -1.0f, -1.0f };

    // A creature the light swing would reach (from the view as it is now).
    auto inArc = [&]() {
        const float half = 0.5f * w.arcDeg * DEG2RAD;
        for (const Animal& a : animals) {
            if (a.body != here->name || Vector3Distance(a.pos.toFloat(), eye) > w.reach + 4.0f) continue;
            Vector3 q0, q1, hit; float r;
            AnimalCapsule(a, q0, q1, r);
            if (Melee_SweepCapsule(eye, fwd, up, w.reach, half, -half, q0, q1, r, &hit) && !Shielded(world, *here, eye, hit)) return true;
        }
        return false;
    };
    // (#1639) A weapon (knife, sword, mace, spear, two-handed) always swings: what it hits is the sweep's reach against the
    // hitboxes below, not the crosshair. Tools and axes still swing only at a creature (else LMB mines, digs or fells).
    const bool weaponInHand = terrainTool.heldTool.rfind("weapon_", 0) == 0 && gMeleeClass != WeaponClass::Axe; // (composed weapons; not parts or machines named like them)
    MeleeInput mi;
    mi.pressed = live && in.hit(Act::Primary) && !gPrimaryLatch.latched && !Ranged_Aiming() &&
                 (weaponInHand || gMelee.phase != MeleePhase::Idle || aimed >= 0 || lockIdx >= 0 || inArc());
    mi.held = live && in.down(Act::Primary) && survival.windedLeft <= 0.0f && !Ranged_Aiming(); // (#1218) winded: no heavies
    mi.noHeavy = Skills_Flag(LocalSession().skills, "no_charge_heavy"); // (#3433) keystone drawback
    mi.block = survival.blocking;
    mi.dodge = survival.dodges != gMeleeDodges; // (#1218) a dodge started
    gMeleeDodges = survival.dodges;
    mi.interrupted = survival.shocks != gMeleeShocks || survival.staggers != gMeleeStaggers; // a shock or (#1217) a stagger
    gMeleeShocks = survival.shocks; gMeleeStaggers = survival.staggers;
    mi.stamina = survival.stamina;
    if (live && in.hit(Act::Ability)) { // (#3433) cast the family's bound ability; wave pulses in a later chunk, rush/leap not wired yet
        const std::string fam = Skills_WeaponSkill(terrainTool.heldTool); // bare hands -> "knives_unarmed"
        const AbilityDef* d = Ability_DefOf(LocalSession().skills, fam);
        AbilityCheck ck = Ability_CanCast(gAbility, d, survival.stamina, now);
        if (!d) GameUI_Toast((fam.empty() ? "No ability for this weapon" : "No ability bound to " + fam).c_str());
        else if (!ck.ok) GameUI_Toast(ck.why.c_str());
        else {
            survival.stamina = std::max(0.0f, survival.stamina - d->stamina * survival.staminaScale);
            survival.staminaUsedAt = now;
            if (Ability_Start(gAbility, *d, now)) {
                PlayerCue_Play(PlayerCue::Ability);
                gMelee = MeleeState{}; // the window starts its swing now
                if (d->kind == "heavy") gAbility.activeUntil = now + w.windUp + w.hit + w.recovery; // (#3433) heavy: this swing's length is its window
                if (d->kind == "wave" && d->params.size() >= 2) { // (#3433) seismic_slam: a stagger wave around you
                    const std::string data = gToolDataOf ? gToolDataOf(terrainTool.heldTool) : std::string();
                    const float radius = (float)d->params[0]; // 4.0 m (GUESS)
                    for (size_t i = animals.size(); i-- > 0;) { // high first: a kill removes its animal (the swing loop sorts the same way, line 2792)
                        const Animal& a = animals[i];
                        if (a.body != here->name || Vector3Distance(a.pos.toFloat(), eye) > radius) continue;
                        if (gAnimalsReplicated) gAnimalHitRequest(a.netId, 1, terrainTool.heldTool, data); // (#334) the host decides; flags 1 = heavy
                        else {
                            DamageEvent e = Weapon_HitEvent(terrainTool.heldTool, data, true); // melee.h:74 heavy: x1.8 damage, x2 poise
                            e.poise *= (float)d->params[1] / MeleeTune::kHeavyPoise; // (#3433) the wave's poise mult (2.0, GUESS) instead of the heavy's x2
                            float dealt = 0.0f;
                            Animals_HitEvent((int)i, e, &dealt); // the host path, like the swing's (lines 2828-2835)
                        }
                    }
                }
            }
        }
    }
    const MeleeStep o = Melee_Step(gMelee, w, mi, dt);
    survival.hyperArmour = Combat3_On() && Melee_HyperArmour(gMelee, w); // (#1217) hits don't stagger this wind-up
    const float swingCost = (Skills_Flag(LocalSession().skills, "free_melee_stamina") && Skills_WeaponSkill(HeldSkillItem()) == "knives_unarmed") ? 0.0f : o.cost; // (#3433) Brawler: unarmed swings free
    if (swingCost > 0.0f) { survival.stamina = std::max(0.0f, survival.stamina - swingCost * survival.staminaScale * Weapon_StaminaScale(terrainTool.heldTool, gToolDataOf ? gToolDataOf(terrainTool.heldTool) : std::string()) * (float)SkillPlay_MeleeStat(HeldSkillItem(), "stamina")); survival.staminaUsedAt = now; }
    if (o.tired) GameUI_Toast("Too tired to swing");
    if (o.started) { hitLatch = true; ++terrainTool.swings; PlayerCue_Play(PlayerCue::Swing); }
    if (!o.sweeping) return;

    // The hit window: the blade from this step's start angle to its end, against every creature on this body.
    const float a0 = Melee_SweepAngle(gMelee, w, o.sweepFrom), a1 = Melee_SweepAngle(gMelee, w, o.sweepTo);
    struct Hit { int i; Vector3 at; };
    std::vector<Hit> hits;
    for (size_t i = 0; i < animals.size(); ++i) {
        const Animal& a = animals[i];
        if (a.body != here->name || Vector3Distance(a.pos.toFloat(), eye) > w.reach + 4.0f || Melee_Struck(gMelee, a.netId)) continue;
        Vector3 q0, q1, at; float r;
        AnimalCapsule(a, q0, q1, r);
        if (!Melee_SweepCapsule(eye, fwd, up, w.reach, a0, a1, q0, q1, r, &at)) continue;
        if (Shielded(world, *here, eye, at)) continue; // terrain or a part takes the blow
        hits.push_back({ (int)i, at });
    }
    const float base = Weapon_BaseDamage(terrainTool.heldTool, gToolDataOf ? gToolDataOf(terrainTool.heldTool) : std::string()); // (#1219) a composed copy: from its head
    std::sort(hits.begin(), hits.end(), [](const Hit& x, const Hit& y) { return x.i > y.i; }); // a kill removes it: high first
    for (const Hit& h : hits) {
        const Animal& a = animals[h.i];
        const float hpBefore = a.health, maxHp = species[a.species].health; // (#3477) what must survive a kill
        const std::string sid = species[a.species].id;
        const bool eliteHit = a.elite != 0;
        const uint64_t netIdHit = a.netId;
        double paid = a.xpPaid;
        gMelee.struck.push_back(a.netId);
        DamageEvent e;
        e.amount = Melee_Damage(base, gMelee);
        e.kind = DamageKind::Melee;
        e.type = Weapon_TypeOf(terrainTool.heldTool);
        e.heavy = gMelee.heavy;
        e.poise = Melee_Poise(gMelee, w);
        e.amount *= (float)SkillPlay_MeleeStat(HeldSkillItem(), "damage"); // (#3358) the held item's skill perks the blow
        e.poise *= (float)SkillPlay_MeleeStat(HeldSkillItem(), "poise");
        if (Ability_Active(gAbility, now)) { // (#3433) the active ability's numbers
            const AbilityDef* ad = Skills_FindAbility(gAbility.active);
            if (ad && ad->kind == "spin" && ad->params.size() >= 2) e.amount *= (float)ad->params[1]; // whirlwind: damage mult
            if (ad && ad->kind == "heavy" && ad->params.size() >= 2) { e.amount *= (float)ad->params[0]; e.poise *= (float)ad->params[1]; e.heavy = true; } // haymaker
        }
        { const GemEffect ge = Weapon_GemEffect(terrainTool.heldTool, gToolDataOf ? gToolDataOf(terrainTool.heldTool) : std::string()); // (#1219) set gems
          if (ge.status != StatusKind::None) e.status = ge.status;
          e.poise *= ge.poiseScale; }
        { const AddedDamage ad = Weapon_AddedDamage(terrainTool.heldTool, gToolDataOf ? gToolDataOf(terrainTool.heldTool) : std::string()); // (#3368) the held copy's added elemental damage
          if (ad.amount > 0.0f) { e.extraAmount = Melee_Damage(ad.amount, gMelee); e.extraType = ad.type; } } // Melee_Damage applies the heavy factor as it does for the primary
        SkillPlay_ApplyRiposte(LocalSession().skills, survival, HeldSkillItem(), e); // (#3362) the first blade hit after a parry; after the added damage, so both parts scale
        Crit_RollAuthoritative(e, SkillPlay_CritStatsOf(LocalSession().skills, HeldSkillItem(), false, Weapon_CritStats(terrainTool.heldTool, gToolDataOf ? gToolDataOf(terrainTool.heldTool) : std::string())), gAnimalsReplicated); // (#3356) one roll per hit, both components (#3473) a replicated client's prediction never rolls
        e.fromBehind = Vector3DotProduct(AnimalForward(a), Vector3Normalize(Vector3Subtract(h.at, eye))) > 0.5f; // its back to the blade
        if (e.fromBehind) e.amount *= (float)SkillPlay_MeleeStat(HeldSkillItem(), "backhit"); // (#3433) Backstab: a hit on its back
        { const CreatureSpec* fs = Creature_Spec(species[a.species].id); // (#1227) at its face: within its shield's arc of its facing
          e.fromFront = Vector3DotProduct(AnimalForward(a), Vector3Normalize(Vector3Subtract(eye, a.pos.toFloat()))) > cosf((fs ? fs->shieldArcDeg : 60.0f) * DEG2RAD); }
        survival.lastDealtAt = now;
        ++gMeleeHits;
        Noise_Emit(here->id, eye, NoiseTune::kHit, simClock, kPlayerPercept); // (#1224) combat is loud
        if (gAnimalsReplicated) {
            if (gAnimalHitRequest) gAnimalHitRequest(a.netId, (e.heavy ? 1 : 0) | (e.fromBehind ? 2 : 0), terrainTool.heldTool, gToolDataOf ? gToolDataOf(terrainTool.heldTool) : std::string()); // (#334) a client: the server decides
            // (#3475) armour once on the sum; (#3477) the predicted total also pays the hit's XP share (the host's MsgSkillState replaces it)
            const float predicted = Damage_ApplyEvent(e.amount, e.type, e.extraAmount, e.extraType, ResistOf(a));
            survival.lastDealtDamage = predicted; // (#3758) for the hit-stop until the host's MsgHitResult replaces it (#3391)
            // (#3391) no predicted number: the host's answer floats it, with its crit (netclient.cpp NetClient_ApplyHitResult)
            SkillPlay_MeleeHitXp(HeldSkillItem(), base, maxHp, sid, eliteHit, false, predicted, hpBefore, &paid); // (#3358) the held weapon's skill pays for the hit; (#3355) elites pay more
        } else {
            const CreatureSpec* hs = Creature_Spec(species[animals[h.i].species].id);
            if (hs && hs->corrode > 0 && ToolOf(terrainTool.heldTool).type != ToolType::Hands) ToolWear_OnStroke(terrainTool.heldTool, std::max(1, hs->corrode / 3)); // (#1226) a tool that strikes an ooze corrodes
            SkillPlay_ApplyKeystoneHit(LocalSession().skills, HeldSkillItem(), e, maxHp > 0.0f ? hpBefore / maxHp : 1.0f, hs ? hs->resist.armour : 0.0f, survival.health / 100.0f, player.airborneOrDodged(survival.dodgeInvuln > 0.0f), e.fromFront); // (#3433) the slotted keystones' conditions on the landed hit
            float dealt = 0.0f;
            const bool fell = Animals_HitEvent(h.i, e, &dealt);
            survival.lastDealtDamage = dealt; // (#3758) record the dealt damage for the hit-stop
            DamageNumbers_FromHit(here->netId, DVec3(h.at), here->dirToWorld(up), e, dealt, e.crit, false);
            SkillPlay_MeleeHitXp(HeldSkillItem(), base, maxHp, sid, eliteHit, fell, dealt, hpBefore, &paid); // (#3358) the held weapon's skill pays for the hit; (#3355) elites pay more
        }
        if (h.i < (int)animals.size() && animals[h.i].netId == netIdHit) animals[h.i].xpPaid = paid; // (a kill removed it)
    }
}
} // namespace

bool Animals_MeleePose(int& phase, float& f, float& charge, bool& back) {
    if (!Combat2_On() || gMelee.phase == MeleePhase::Idle) return false;
    const WeaponSpec& w = gMeleeSpec; // (#1219) the pose follows the swing's own timing
    phase = (int)gMelee.phase;
    back = gMelee.chain == 1;
    charge = gMelee.heavy ? 1.0f : 0.0f;
    switch (gMelee.phase) {
        case MeleePhase::WindUp:
            f = std::min(1.0f, gMelee.t / w.windUp);
            if (gMelee.heavy) charge = std::clamp((gMelee.t - w.windUp) / (w.windUp * (MeleeTune::kHeavyWindUp - 1.0f)), 0.0f, 1.0f);
            break;
        case MeleePhase::Hit: f = gMelee.sweep; break;
        default: f = std::min(1.0f, gMelee.t / w.recovery); break;
    }
    return true;
}

static Vector3 gLockPrevTo{}; static uint64_t gLockPrevNet = 0; // (#1216) the bearing last frame, and to which lock
void Animals_LockOnView(Scene& world, float dt) {
    const int i = gLockNet ? IndexOfNet(gLockNet) : -1;
    Planetoid* here = player.nearest;
    if (i < 0 || !here || player.flyMode) { gLockPrevNet = 0; return; }
    // (#1712) The creature where it is drawn, from the eye as drawn: the last step's position against a camera between steps
    // (or last frame's) made the bearing, and so the view, shake with the frame time.
    const Vector3 to = Vector3Subtract(DrawnCentre(world, *here, animals[i]), world.camera.position);
    // (#1216 playtest: "does not lock to the enemy hard enough when strafing sideways") The ease alone trails a target whose
    // bearing keeps turning (strafing at 5 m/s, 3 m away: ~1.7 rad/s x 0.12 s = ~11 degrees behind). First the view turns
    // with the bearing's own change since last frame, then the ease takes out what is left of the offset.
    Vector3& prevTo = gLockPrevTo; uint64_t& prevLock = gLockPrevNet;
    if (prevLock == gLockNet && Vector3Length(prevTo) > 1e-3f && Vector3Length(to) > 1e-3f) {
        const Vector3 turned = Vector3RotateByQuaternion(player.forward, QuaternionFromVector3ToVector3(Vector3Normalize(prevTo), Vector3Normalize(to)));
        if (fabsf(Vector3DotProduct(Vector3Normalize(turned), Vector3Normalize(player.up))) < 0.985f) player.forward = Vector3Normalize(turned); // the look's pitch clamp
    }
    prevTo = to; prevLock = gLockNet;
    player.forward = Melee_SoftTurn(player.forward, player.up, to, dt);
    // (#1218) A sideways dodge just started (more across the view than along it): it circles the locked creature, the way
    // the dodge was going (player.cpp follows the circle each step).
    if (player.dodgeLeft > 0.0f && player.dodgeOrbitSign == 0.0f && !player.dodgeOrbitDone) {
        player.dodgeOrbitDone = true;
        const Vector3 n = Vector3Normalize(player.up);
        const Vector3 flat = Vector3Normalize(Vector3Subtract(player.forward, Vector3Scale(n, Vector3DotProduct(player.forward, n))));
        if (fabsf(Vector3DotProduct(Vector3Normalize(player.dodgeDir), flat)) < 0.5f) {
            const DVec3 c = here->toWorldD(DVec3(AnimalCentre(animals[i])));
            const Vector3 rel = (player.position - c).toFloat();
            const Vector3 tangent = Vector3CrossProduct(n, Vector3Subtract(rel, Vector3Scale(n, Vector3DotProduct(rel, n))));
            if (Vector3Length(tangent) > 1e-3f) { player.dodgeOrbit = c; player.dodgeOrbitSign = Vector3DotProduct(tangent, player.dodgeDir) >= 0.0f ? 1.0f : -1.0f; }
        }
    }
    if (player.dodgeLeft <= 0.0f) player.dodgeOrbitDone = false;
}

uint64_t Animals_LockOn() { return gLockNet; }
// (#1218) The lock-on creature's centre in the world (doubles), for a dodge that circles it; false: no lock (or it's gone).
bool Animals_LockOnWorld(Scene& world, DVec3& out) {
    if (!gLockNet) return false;
    const int i = Animals_FindNet(gLockNet);
    if (i < 0) return false;
    Planetoid* b = BodyNamed(world, animals[i].body);
    if (!b) return false;
    out = b->toWorldD(DVec3(AnimalCentre(animals[i])));
    return true;
}
int Animals_MeleeHits() { return gMeleeHits; }
const MeleeState& Animals_Melee() { return gMelee; }
bool Animals_MeleeBusy() { return Combat2_On() && gMelee.phase != MeleePhase::Idle; }

// Aim along the crosshair and the player's actions on the aimed animal (#222). Called after the camera is placed
// for this frame (Animals_Update ran on last frame's), right before the terrain tool, which holds off while
// Animals_Aiming(). The nearer of an animal and the ground wins: an animal behind a slope or a rock is not aimed.
// Reach matches the tool's. After a hit LMB stays with the animals until released, so a held button doesn't dig
// the ground behind one that bolted.
// (#3916) The attacker's hit cue for a swing sent to the server: the client does not know the server's verdict, so
// the swing's own sound plays here (prediction, like footsteps); solo and host play it from Animals_Hit (:1139).
static bool SwingCueIsClientPredicted(bool replicated) { return replicated; }
void Animals_Aim(Scene& world, const PlayerInput& in) {
    Planetoid* here = player.nearest;
    const double now = WorldTime();
    if (!in.down(Act::Primary)) hitLatch = false;
    aimed = -1;
    if (here && !player.flyMode) {
        const Vector3 dirW = Vector3Normalize(Vector3Subtract(world.camera.target, world.camera.position));
        const Vector3 o = here->toLocal(world.camera.position);
        const Vector3 d = here->dirToLocal(dirW);
        float best = std::max(5.0f, terrainTool.reach);
        for (size_t i = 0; i < animals.size(); ++i) {
            const Animal& a = animals[i];
            if (a.body != here->name) continue;
            const Species& s = species[a.species];
            const float scale = 0.6f + 0.4f * a.age;
            const Vector3 ap = a.pos.toFloat();
            const Vector3 c = Vector3Add(ap, Vector3Scale(Vector3Normalize(ap), s.size.y * 0.5f * scale));
            const Vector3 oc = Vector3Subtract(c, o);
            const float t = Vector3DotProduct(oc, d);
            // The body's sphere (half its length or height), a little wider with distance: easier to land a hit.
            const float r = 0.5f * std::max(s.size.z, s.size.y) * scale + 0.1f + 0.03f * std::max(t, 0.0f);
            if (t < 0.0f || t > best) continue;
            if (Vector3Length(Vector3Subtract(oc, Vector3Scale(d, t))) > r) continue;
            best = t; aimed = (int)i;
        }
        // Ground in front of it: the terrain is what's aimed at.
        TerrainHit th;
        if (aimed >= 0 && RaycastTerrain(world, Ray{ world.camera.position, dirW }, best, th) && th.distance < best - 0.3f) aimed = -1;
    }
    // (#1216) Melee in phases: LMB at a creature goes to the swing (the old one-click hit below with RAYLIBGAME_COMBAT2=0).
    Ranged_Frame(world, in, here); // (#1221) before the swing: an aimed throw takes LMB
    if (Combat2_On()) MeleeFrame(world, in, here, Vector3Normalize(Vector3Subtract(world.camera.target, world.camera.position)));
    if (aimed >= 0 && in.enabled && !buildTool.active) {
        Animal& a = animals[aimed];
        const Species& s = species[a.species];
        if (!Combat2_On() && in.hit(Act::Primary) && !gPrimaryLatch.latched && SimTime() - lastHit > 0.35) { // (#896: not while eating; #895: not on a used-up hold)
            lastHit = SimTime();
            hitLatch = true;
            const ToolSpec t = ToolOf(terrainTool.heldTool);
            // A swing at a creature costs stamina (#165: 4 with bare hands, 8 with a tool); with too little left, no swing.
            const float cost = t.type == ToolType::Hands ? 4.0f : 8.0f;
            if (survival.stamina < cost) GameUI_Toast("Too tired to swing");
            else {
                survival.stamina -= cost;
                survival.staminaUsedAt = SimTime();
                ++terrainTool.swings;
                if (gAnimalsReplicated) { if (gAnimalHitRequest) gAnimalHitRequest(animals[aimed].netId, 0, terrainTool.heldTool, gToolDataOf ? gToolDataOf(terrainTool.heldTool) : std::string()); } // (#334) a client: the server decides
                else Animals_Hit(aimed, t.type == ToolType::Hands ? 2.0f : 3.0f + 3.0f * t.tier);
                if (SwingCueIsClientPredicted(gAnimalsReplicated)) PlayerCue_Play(PlayerCue::HitMelee); // (#3916) the attacker's own cue
            }
        } else if (in.hit(Act::Insert) && gAnimalsReplicated) {
            if (gAnimalUseRequest) gAnimalUseRequest(a.netId, 1); // (#334) a client: the server feeds it from our inventory
        } else if (in.hit(Act::Extract) && gAnimalsReplicated) {
            if (gAnimalUseRequest) gAnimalUseRequest(a.netId, 2);
        } else if (in.hit(Act::Insert)) {
            Animals_Feed(aimed);
        } else if (in.hit(Act::Extract)) {
            if (s.product.empty() || s.product == "-") GameUI_Toast(TextFormat("A %s gives nothing but meat", s.name.c_str()));
            else if (a.age < 1.0f) GameUI_Toast("Too young");
            else if (now < a.productReady) GameUI_Toast(TextFormat("Not yet (%.0f s)", a.productReady - now));
            else if (s.productTool != "-" && inventory.count(s.productTool) <= 0) GameUI_Toast(TextFormat("You need %s", s.productTool.c_str()));
            else {
                TakeProduct(a, s, now, inventory, nullptr);
                if (gSkillEvent) gSkillEvent("animal_product", 1.0, Vector3{}); // (#3361)
                Audio_Play(Sfx::Pickup, 0.5f);
            }
        }
    }
}

// The animal model (Plan 5 A): built from boxes in the animal's frame (x right, y up, z forward), proportioned
// from animals.txt (length, height, width) and its model features. Legs swing on the gait (trot: diagonal
// pairs; bipeds alternate) with knees bending on the back swing; the head dips to graze; resting folds the
// legs and lowers the body; the tail sways. Box() draws one part rotated about its own top (a joint).
static inline void DrawCubeB(Vector3 p, float w, float h, float l, Color c) { IB_Cube(p, { w, h, l }, c); } // batched, lit (instancebatch.h)
// (#1017) The eye's colour follows the palette: the mode's telegraph colour at rest, ramping to white-hot as the shot charges.
static Color SentinelEye_Colour(float charge) {
    charge = std::clamp(charge, 0.0f, 1.0f);
    const Color t = UiRoles().telegraph;
    return { 255, (unsigned char)(t.g + (255 - t.g) * charge), (unsigned char)(t.b + (255 - t.b) * charge * charge), 255 };
}
// (#1228) A ruin sentinel's eye: dull red to white-hot as a shot charges (the telegraph). Also over its .glb (#2672).
static void SentinelEye(const Species& s, const Animal& a) {
    const Vector3 sz = s.size;
    const CreatureSpec* tc = Creature_Spec(s.id);
    const float charge = a.throwWindAt >= 0.0 && tc ? std::clamp((float)((simClock - a.throwWindAt) / std::max(0.1f, tc->throwWindUp)), 0.0f, 1.0f) : 0.0f;
    const Color eye = SentinelEye_Colour(charge);
    DrawCubeB({ 0, sz.y * 0.72f, sz.x * 0.36f }, sz.z * 0.22f, sz.y * 0.1f, sz.x * 0.04f, eye);
}

// (#3088) The code model's legs for the foot IK (legs::Layout): DrawAnimalModel's proportions, standing.
static void CodeLegLayout(const Species& s, legs::Layout& L) {
    const Vector3 sz = s.size;
    const float legH = sz.y * (s.biped ? 0.45f : 0.42f), bodyH = sz.y - legH, len = sz.x * (s.longBody ? 1.1f : 1.0f);
    L.n = s.biped ? 2 : s.hexa ? 6 : 4;
    for (int l = 0; l < L.n; ++l) {
        const bool right = l & 1, front = s.biped ? true : s.hexa ? (l >> 1) == 0 : (l & 2) != 0;
        const int row = l >> 1;
        const float hipZ = s.biped ? 0.0f : s.hexa ? (0.34f - 0.34f * row) * len : (front ? 0.3f : -0.33f) * len;
        const float w = sz.z * (s.biped ? 0.1f : s.hexa ? 0.1f : 0.16f);
        L.hip[l] = { (right ? 0.32f : -0.32f) * sz.z * (s.hexa ? 1.3f : 1.0f), legH + bodyH * 0.15f, hipZ };
        L.upper[l] = legH * 0.55f; L.lower[l] = legH * 0.5f;
        L.sole[l] = w * 0.25f; // the hoof's half height: its sole on the ground
        L.out[l] = s.hexa ? (right ? 0.45f : -0.45f) * (L.upper[l] + L.lower[l]) : 0.0f; // six legs stand splayed
        L.pole[l] = s.hexa ? Vector3{ right ? 1.0f : -1.0f, 1.0f, 0.0f } : front ? Vector3{ 0, 0, -1 } : Vector3{ 0, 0, 1 }; // as the old knees
        L.side[l] = right ? 1 : -1;
        L.row[l] = s.biped ? 0 : s.hexa ? row : (front ? 0 : 1);
    }
}

// (#3088) A limb box from joint a to joint b in the current frame (its length along a->b, its width across the frame's x).
static void SegB(Vector3 a, Vector3 b, float w, float d, Color c) {
    const Vector3 ab = Vector3Subtract(b, a);
    const float len = Vector3Length(ab);
    if (len < 1e-5f) return;
    const Vector3 y = Vector3Scale(ab, -1.0f / len); // the box hangs along -y from a
    Vector3 x = Vector3Subtract({ 1, 0, 0 }, Vector3Scale(y, y.x));
    if (Vector3Length(x) < 1e-4f) x = Vector3Subtract({ 0, 0, 1 }, Vector3Scale(y, y.z));
    x = Vector3Normalize(x);
    const Vector3 z = Vector3CrossProduct(x, y);
    const Matrix m = { x.x, y.x, z.x, a.x, x.y, y.y, z.y, a.y, x.z, y.z, z.z, a.z, 0, 0, 0, 1 };
    rlPushMatrix();
    rlMultMatrixf(MatrixToFloat(m));
    DrawCubeB({ 0, -len * 0.5f, 0 }, w, len, d, c);
    rlPopMatrix();
}

// ik, lay (#3088): the legs' IK this frame (null, or weight under 0.5: the old cycle).
template <typename ShadeFn>
static void DrawAnimalModel(const Species& s, const Animal& a, ShadeFn shade, const legs::Result* ik = nullptr, const legs::Layout* lay = nullptr) {
    const Vector3 sz = s.size;                       // length (z), height (y), width (x)
    if (s.blob) { // (#1226) a mineral ooze: a wobbling heap, half its own green and half the colour of the ore it ate, with lumps of it
        const ItemDef* od = a.ore.empty() ? nullptr : itemDB.find(a.ore);
        const Color oc = od ? od->color : s.head;
        const Color mix = { (unsigned char)((s.body.r + oc.r) / 2), (unsigned char)((s.body.g + oc.g) / 2), (unsigned char)((s.body.b + oc.b) / 2), 255 };
        const float t = (float)GameClock(), w = 1.0f + 0.07f * sinf(t * 2.3f + (float)(a.rng % 17));
        const float g = a.generation == 0 ? 1.0f : a.generation == 1 ? 0.8f : 0.62f; // the split-off ones are smaller
        DrawCubeB({ 0, sz.y * 0.28f * w * g, 0 }, sz.z * g / w, sz.y * 0.56f * w * g, sz.x * g / w, shade(mix, 1.0f));
        DrawCubeB({ 0, sz.y * 0.6f * w * g, 0 }, sz.z * 0.68f * g, sz.y * 0.4f * g, sz.x * 0.68f * g, shade(mix, 1.12f));
        for (int k = 0; k < 3; ++k) DrawCubeB({ (k - 1) * sz.z * 0.28f * g, sz.y * (0.55f + 0.1f * (k & 1)) * g, (k == 1 ? 0.25f : -0.15f) * sz.x * g }, sz.z * 0.16f * g, sz.y * 0.16f * g, sz.z * 0.16f * g, shade(oc, 0.95f));
        return;
    }
    if (s.turret) { // (#1228) a ruin sentinel: stone pedestal, a bronze head on it facing its heading, a barrel, and an eye that
        // glows from dull red to white-hot as a shot charges (the telegraph you can see)
        DrawCubeB({ 0, sz.y * 0.2f, 0 }, sz.z * 0.9f, sz.y * 0.4f, sz.x * 0.9f, shade(s.body, 0.9f));            // pedestal
        DrawCubeB({ 0, sz.y * 0.42f, 0 }, sz.z * 0.6f, sz.y * 0.08f, sz.x * 0.6f, shade(s.body, 1.1f));          // collar
        DrawCubeB({ 0, sz.y * 0.62f, 0 }, sz.z * 0.7f, sz.y * 0.32f, sz.x * 0.7f, shade(s.head, 1.0f));          // head
        DrawCubeB({ 0, sz.y * 0.64f, sz.x * 0.55f }, sz.z * 0.14f, sz.y * 0.12f, sz.x * 0.5f, shade(s.head, 0.7f)); // barrel
        SentinelEye(s, a);
        return;
    }
    if (s.nest) { // (#1223) a nest: a low mound of lumps, the egg-like pods on top (no legs, no head, never moves)
        DrawCubeB({ 0, sz.y * 0.3f, 0 }, sz.z, sz.y * 0.6f, sz.x, shade(s.body, 1.0f));
        DrawCubeB({ sz.z * 0.2f, sz.y * 0.55f, -sz.x * 0.15f }, sz.z * 0.55f, sz.y * 0.5f, sz.x * 0.5f, shade(s.body, 0.9f));
        for (int k = 0; k < 3; ++k) DrawCubeB({ (k - 1) * sz.z * 0.25f, sz.y * 0.8f, (k % 2 ? 0.15f : -0.1f) * sz.x }, sz.z * 0.18f, sz.y * 0.3f, sz.z * 0.18f, shade(s.head, 1.0f));
        return;
    }
    const float t = (float)GameClock();
    const bool resting = a.state == State::Rest, grazing = a.state == State::Graze && a.moveSpeed <= 0.0f;
    const float legH = sz.y * (s.biped ? 0.45f : 0.42f);
    const float lower = resting ? legH * 0.75f : 0.0f;              // folded legs: the body sinks
    const float swing = std::min(0.75f, a.moveSpeed * 0.22f);       // stride angle grows with speed
    const bool useIk = ik && lay && lay->n > 0 && ik->weight > 0.5f && !resting; // (#3088) feet on the ground, body to them
    if (useIk) { rlPushMatrix(); rlMultMatrixf(MatrixToFloat(ik->figure)); }
    auto box =[&](Vector3 at, Vector3 size, float pitchDeg, float yawDeg, Color c) {
        rlPushMatrix();
        rlTranslatef(at.x, at.y, at.z);
        if (yawDeg != 0.0f) rlRotatef(yawDeg, 0, 1, 0);
        if (pitchDeg != 0.0f) rlRotatef(pitchDeg, 1, 0, 0);
        DrawCubeB({ 0, -size.y * 0.5f, 0 }, size.x, size.y, size.z, c);  // hangs from its joint
        rlPopMatrix();
    };
    // Body: a torso with a deeper chest and a slightly narrower rump.
    const float bodyY = legH - lower, bodyH = sz.y - legH, len = sz.x * (s.longBody ? 1.1f : 1.0f);
    const float breathe = 1.0f + 0.015f * sinf(t * 1.7f + a.rng % 7);
    const Color bodyC = shade(s.body, 1.0f);
    DrawCubeB({ 0, bodyY + bodyH * 0.5f, len * 0.08f }, sz.z * breathe, bodyH * breathe, len * 0.62f, bodyC);
    DrawCubeB({ 0, bodyY + bodyH * 0.45f, -len * 0.28f }, sz.z * 0.9f, bodyH * 0.88f, len * 0.4f, shade(s.body, 0.93f));
    if (s.wool)   // fleece: puffy lumps over the back
        for (int k = 0; k < 3; ++k) DrawCubeB({ (k - 1) * sz.z * 0.18f, bodyY + bodyH * 0.92f, len * (0.2f - 0.22f * k) }, sz.z * 0.6f, bodyH * 0.35f, len * 0.3f, shade(s.body, 1.08f));
    if (s.spikes) // a ridge of spines down the back
        for (int k = 0; k < 5; ++k) box({ 0, bodyY + bodyH + 0.12f * sz.y, len * (0.3f - 0.15f * k) }, { sz.z * 0.08f, sz.y * 0.22f, len * 0.06f }, 180.0f - 20.0f, 0.0f, shade(s.head, 0.8f));
    // Neck and head: forward and up; down to the grass when grazing; a little bob while walking.
    // The neck hangs along -y from its base: a pitch of -125 deg points it forward and up, -55 forward and down.
    const bool lowered = s.horns && a.windUpAt >= 0.0; // (#3250) winding up or charging: head down, horns forward
    const float neckPitch = lowered ? -65.0f : grazing ? -55.0f : resting ? -100.0f : -125.0f + 6.0f * sinf(a.gait * 2.0f) * (swing > 0.0f ? 1.0f : 0.0f);
    const Vector3 neckBase = { 0, bodyY + bodyH * 0.75f, len * 0.36f };
    const float neckLen = sz.y * (s.biped ? 0.35f : 0.5f);
    rlPushMatrix();
    rlTranslatef(neckBase.x, neckBase.y, neckBase.z);
    rlRotatef(neckPitch, 1, 0, 0);                 // the neck hangs "down" from its base, rotated up and forward
    DrawCubeB({ 0, -neckLen * 0.5f, 0 }, sz.z * 0.38f, neckLen, sz.z * 0.38f, shade(s.body, 0.97f));
    rlTranslatef(0, -neckLen, 0);
    rlRotatef(-neckPitch + (grazing || lowered ? 40.0f : 0.0f), 1, 0, 0); // the head held level (nose down when grazing)
    const float hs = std::min(sz.y, sz.z) * (s.biped ? 0.5f : 0.55f);
    const Color headC = shade(s.head, 1.0f);
    DrawCubeB({ 0, 0, hs * 0.25f }, hs * 0.8f, hs * 0.85f, hs * 1.05f, headC);
    DrawCubeB({ 0, -hs * 0.15f, hs * 0.85f }, hs * 0.55f, hs * 0.5f, hs * 0.5f, shade(s.head, 0.9f));            // snout
    if (s.beak) DrawCubeB({ 0, -hs * 0.05f, hs * 0.95f }, hs * 0.3f, hs * 0.22f, hs * 0.45f, shade({ 230, 170, 50, 255 }, 1.0f));
    DrawCubeB({ hs * 0.25f, hs * 0.15f, hs * 0.75f }, hs * 0.1f, hs * 0.1f, hs * 0.05f, shade({ 20, 20, 20, 255 }, 1.0f)); // eyes
    DrawCubeB({ -hs * 0.25f, hs * 0.15f, hs * 0.75f }, hs * 0.1f, hs * 0.1f, hs * 0.05f, shade({ 20, 20, 20, 255 }, 1.0f));
    if (s.ears) {
        const float flick = 8.0f * sinf(t * 2.3f + a.rng % 11);
        box({ hs * 0.32f, hs * 0.45f, 0 }, { hs * 0.18f, hs * 0.4f, hs * 0.08f }, 180.0f + 20.0f + flick, -20.0f, headC);
        box({ -hs * 0.32f, hs * 0.45f, 0 }, { hs * 0.18f, hs * 0.4f, hs * 0.08f }, 180.0f + 20.0f - flick, 20.0f, headC);
    }
    if (s.horns) {
        const Color hc = shade({ 225, 215, 190, 255 }, 1.0f);
        box({ hs * 0.3f, hs * 0.4f, hs * 0.1f }, { hs * 0.12f, hs * 0.55f, hs * 0.12f }, 180.0f + 35.0f, -35.0f, hc);
        box({ -hs * 0.3f, hs * 0.4f, hs * 0.1f }, { hs * 0.12f, hs * 0.55f, hs * 0.12f }, 180.0f + 35.0f, 35.0f, hc);
    }
    rlPopMatrix();
    // Tail: from the rump, swaying.
    if (s.tail) {
        const float sway = 18.0f * sinf(t * 2.5f + a.rng % 13) + (a.moveSpeed > 0.0f ? 10.0f * sinf(a.gait) : 0.0f);
        box({ 0, bodyY + bodyH * 0.8f, -len * 0.48f }, { sz.z * 0.12f, sz.y * (s.biped ? 0.3f : 0.45f), sz.z * 0.12f }, s.biped ? 140.0f : 35.0f, sway, shade(s.body, 0.85f));
    }
    // Legs: two segments, swinging from the hips; diagonal pairs in step (bipeds: alternating).
    // (#1224) Six legs (hexa): three pairs splayed out to the sides, an alternating tripod gait, the body slung low.
    const int legs = s.biped ? 2 : s.hexa ? 6 : 4;
    const Color legC = shade(s.body, 0.8f);
    for (int l = 0; l < legs; ++l) {
        const bool right = l & 1, front = s.biped ? true : s.hexa ? (l >> 1) == 0 : (l & 2) != 0;
        const int row = l >> 1; // hexa: 0 front, 1 middle, 2 back
        const float phase = s.biped ? (right ? PI : 0.0f) : s.hexa ? ((right != (row == 1)) ? PI : 0.0f) : ((right != front) ? PI : 0.0f);
        const float ang = resting ? 80.0f : swing * sinf(a.gait + phase) * RAD2DEG;
        const float knee = resting ? -150.0f : std::max(0.0f, -sinf(a.gait + phase)) * swing * 60.0f;
        const float hipZ = s.biped ? 0.0f : s.hexa ? (0.34f - 0.34f * row) * len : (front ? 0.3f : -0.33f) * len;
        const Vector3 hip = { (right ? 0.32f : -0.32f) * sz.z * (s.hexa ? 1.3f : 1.0f), bodyY + bodyH * 0.15f, hipZ };
        const float upper = legH * 0.55f, lowerLen = legH * 0.5f, w = sz.z * (s.biped ? 0.1f : s.hexa ? 0.1f : 0.16f);
        if (useIk && l < lay->n) { // (#3088) thigh and shin to the foot's target, the hoof flat under it
            const legik::TwoBone sb = legik::SolveTwoBone(lay->hip[l], ik->foot[l], lay->upper[l], lay->lower[l], lay->pole[l]);
            SegB(lay->hip[l], sb.knee, w * 1.15f, w * 1.15f, legC);
            SegB(sb.knee, sb.foot, w, w, legC);
            DrawCubeB({ sb.foot.x, sb.foot.y, sb.foot.z + w * 0.15f }, w * 1.1f, w * 0.5f, w * 1.4f, shade(s.head, 0.6f));
            continue;
        }
        rlPushMatrix();
        rlTranslatef(hip.x, hip.y, hip.z);
        if (s.hexa) rlRotatef(right ? 40.0f : -40.0f, 0, 0, 1); // splayed out sideways
        rlRotatef(ang, 1, 0, 0);
        DrawCubeB({ 0, -upper * 0.5f, 0 }, w * 1.15f, upper, w * 1.15f, legC);
        rlTranslatef(0, -upper, 0);
        rlRotatef(front ? -knee : knee, 1, 0, 0);
        DrawCubeB({ 0, -lowerLen * 0.5f, 0 }, w, lowerLen, w, legC);
        DrawCubeB({ 0, -lowerLen, w * 0.15f }, w * 1.1f, w * 0.5f, w * 1.4f, shade(s.head, 0.6f));   // hoof / foot
        rlPopMatrix();
    }
    if (useIk) rlPopMatrix();
}

static int drawnLast = 0;
int Animals_DrawnCount() { return drawnLast; }

// An animal's frame this frame (render space): its feet, axes (r, u, f; right-handed, f its heading) and size factor.
// False when it isn't drawn: no body, over 160 m away or out of view.
struct AnimalView { DVec3 at; Vector3 base, r, u, f; float k; Vector3 lr, lu, lf; }; // at: body-local, interpolated; lr, lu, lf: the axes body-local (#3088)
static bool ViewOf(Scene& world, const Animal& a, std::unordered_map<std::string, Planetoid*>& bodies, AnimalView& v) {
    auto bit = bodies.find(a.body);
    Planetoid* body = bit != bodies.end() ? bit->second : (bodies[a.body] = BodyNamed(world, a.body));
    if (!body) return false;
    // Between the last two simulation steps (#315): smooth at any frame rate.
    const DVec3 at = DrawnPos(a);
    float heading = a.heading;
    if (a.prevValid && (a.prevPos - a.pos).length() < 2.0) {
        const double al = SimAlpha();
        heading = a.prevHeading + remainderf(a.heading - a.prevHeading, 2.0f * PI) * (float)al;
    }
    v.at = at;
    v.base = RenderPos(world, *body, at); // (#1698)
    if (Vector3Distance(v.base, world.camera.position) > 160.0f) return false;
    const Species& s = species[a.species];
    const Vector3 lup = Vector3Normalize(at.toFloat());
    Vector3 east, north;
    TangentFrame(lup, east, north);
    v.lf = Vector3Add(Vector3Scale(east, cosf(heading)), Vector3Scale(north, sinf(heading)));
    v.lu = a.clinging ? Vector3Negate(lup) : lup; // (#1224) upside down on a ceiling
    v.lr = Vector3CrossProduct(v.lu, v.lf);
    v.f = body->dirToWorld(v.lf);
    v.u = body->dirToWorld(v.lu);
    v.r = Vector3CrossProduct(v.u, v.f); // right-handed (r, u, f)
    v.k = 0.6f + 0.4f * a.age;
    // (#2140) Out of view: the body's box (a humanoid: 2 m tall), with room for swinging limbs, a held torch and a shield.
    const Vector3 ext = s.humanoid ? Vector3{ 1.0f, 2.0f, 1.0f } : Vector3Scale(s.size, v.k);
    return world.inView(Vector3Add(v.base, Vector3Scale(v.u, ext.y * 0.5f)), Vector3Length(ext) * 0.75f + 0.5f);
}

// (#3088) The foot IK is on unless RAYLIBGAME_FOOT_IK=0 (the old leg cycle, for A/B captures).
static bool LegsOn() { static const bool on = !(getenv("RAYLIBGAME_FOOT_IK") && getenv("RAYLIBGAME_FOOT_IK")[0] == '0'); return on; }
// (#3088) The legs' inputs for an animal drawn at v (body-local; no render space).
static legs::Input LegInput(const Animal& a, const Species& s, const Planetoid* body, const AnimalView& v, Vector3 camPos) {
    legs::Input in;
    in.body = body; in.at = v.at; in.r = v.lr; in.u = v.lu; in.f = v.lf; in.k = v.k;
    in.gait = a.gait; in.simCycle = 2.0f * std::max(0.25f, s.size.x * 0.45f); // Animals_Update's gait step: 2 pi per this
    in.speed = std::max(0.0f, a.moveSpeed); in.walk = std::max(s.walk, 0.1f); in.run = std::max(s.run, in.walk + 0.1f);
    in.near = Vector3Distance(v.base, camPos) < legs::kNearRange;
    in.active = a.state != State::Rest && !a.clinging;
    in.clock = GameClock();
    return in;
}

// (#1225) A humanoid creature as an avatar: the avatar rig in its species' colours, a torch in hand (a thrower: a stone).
static AvatarState HumanoidOf(const Animal& a, const Species& s, const Planetoid& body, const AnimalView& v) {
    AvatarState av;
    av.session = 0x40000000u | (uint32_t)(a.netId & 0x3FFFFFFFu);
    av.position = body.toWorldD(v.at); // (absolute world, as player.position)
    av.up = v.u; av.facing = v.f;
    av.velocity = Vector3Scale(v.f, a.moveSpeed);
    av.held = a.thrower ? "stone" : s.held == "none" ? "" : !s.held.empty() ? s.held : "torch"; // (#1227: a miner's rusted pick; #2496 a shade: empty-handed)
    const bool winding = a.windUpAt >= 0.0 || a.throwWindAt >= 0.0;
    av.action = winding ? 1 : 0;
    av.actionPhase = winding ? (float)std::min(1.0, (simClock - std::max(a.windUpAt, a.throwWindAt)) / (a.windUpAt >= a.throwWindAt ? std::max(0.1, a.windLen * 1.2) : 0.6)) : 0.0f; // (#3092) the arm rise follows the melee wind-up's length
    av.suitColor = s.body;
    av.model = "creature:" + s.id; // (#2863) its own model on the avatar's rig if models.txt has one (the shade), else the suit
    // (#3240) The whole-body combat pose, read from its state (nothing here changes it): the wind-up as the arm above, then
    // the strike's hit window (0.12 s from the bite) and the recovery (0.45 s); a hit taken (poise's clock), from which side;
    // a stagger; a cautious personality's low guard while it hunts. GUESS: the strike and recovery lengths, heavy = a wind-up
    // over 0.7 s (the sim has no recovery phase yet, #3091).
    if (a.windUpAt >= 0.0) {
        av.combat = 1;
        av.combatT = (float)std::clamp((simClock - a.windUpAt) / std::max(0.1, a.windLen * 1.2), 0.0, 1.0);
        av.heavy = a.windLen > 0.7f;
    } else if (a.lastBite >= 0.0 && simClock - a.lastBite < 0.57) {
        const double since = simClock - a.lastBite;
        av.combat = since < 0.12 ? 2 : 3;
        av.combatT = (float)(since < 0.12 ? since / 0.12 : (since - 0.12) / 0.45);
    }
    if (a.poise.sinceHit < 1.0f) {
        av.hitAge = a.poise.sinceHit;
        const Vector3 from = Vector3Subtract(a.hurtFrom, v.at.toFloat());
        if (Vector3LengthSqr(from) > 1e-4f) av.hitSide = std::clamp(Vector3DotProduct(Vector3Normalize(from), v.lr), -1.0f, 1.0f);
    }
    if (a.poise.stagger > 0.0f) av.stagger = std::min(1.0f, a.poise.stagger / 0.3f);
    if (a.state == State::Hunt && Creature_Personality(s.id, a.netId).tellStance == "stance_cautious") av.wary = 1.0f;
    return av;
}

// (#2452) The species' .glb (models.txt "creature:<species id>"), or null: its code model.
static std::shared_ptr<const art::ArtModel> SpeciesArt(const Species& s, const art::ModelEntry** entry = nullptr) {
    if (s.humanoid) return nullptr; // drawn through the avatar rig
    return art::ArtModelFor("creature:" + s.id, entry);
}

// (#2452) Animals drawn by a .glb, posed from their state: idle -> walk -> run blended by speed (the species' walk and run
// speeds) on the gait's phase, so the feet keep pace with the ground; graze and rest eased in over 0.3 s. GUESS: the
// blend points and the 0.3 s.
void Animals_SubmitArt(Scene& world) {
    struct Eased { float graze = 0.0f, rest = 0.0f; uint64_t frame = 0; };
    static std::unordered_map<uint64_t, Eased> eased; // by netId
    static uint64_t frame = 0;
    ++frame;
    legs::EndFrame(); // (#3088) the last frame's leg stats; forget creatures gone a while
    if (animals.empty()) { eased.clear(); return; }
    const float dt = GameFrameTime(), ease = std::clamp(dt / 0.3f, 0.0f, 1.0f);
    const float t = (float)GameClock();
    std::unordered_map<std::string, Planetoid*> bodies;
    art::Pose loco, other, pose;
    static std::vector<AvatarState> humanoids; humanoids.clear(); // through the avatar's .glb, if it has one
    for (const Animal& a : animals) {
        const Species& s = species[a.species];
        if (s.humanoid) {
            AnimalView v;
            if (ViewOf(world, a, bodies, v)) humanoids.push_back(HumanoidOf(a, s, *bodies[a.body], v));
            continue;
        }
        const art::ModelEntry* entry = nullptr;
        const auto model = SpeciesArt(s, &entry);
        if (!model) continue;
        AnimalView v;
        if (!ViewOf(world, a, bodies, v)) continue;
        const art::ArtModel& m = *model;
        auto clip = [&](const char* state) { return art::ClipFor(m, entry, state); };
        auto sample = [&](int c, float time, art::Pose& out) {
            art::RestPose(m, out);
            if (c >= 0) art::SampleClip(m, c, time, true, out);
        };
        auto phaseOf = [&](int c) { return c >= 0 ? a.gait / (2.0f * PI) * m.clips[c].duration : 0.0f; };
        // Locomotion: idle (its own clock, offset per animal) to walk at the walk speed, to run at the run speed.
        const int idle = clip("idle"), walk = clip("walk"), run = clip("run");
        const float v0 = std::max(a.moveSpeed, 0.0f), walkV = std::max(s.walk, 0.1f), runV = std::max(s.run, walkV + 0.1f);
        sample(idle, t + (float)(a.rng % 97) * 0.37f, loco);
        if (v0 > 0.02f && walk >= 0) {
            sample(walk, phaseOf(walk), other);
            art::BlendPoses(loco, other, std::min(v0 / walkV, 1.0f), pose); loco.local.swap(pose.local);
            if (v0 > walkV && run >= 0) {
                sample(run, phaseOf(run), other);
                art::BlendPoses(loco, other, std::min((v0 - walkV) / (runV - walkV), 1.0f), pose); loco.local.swap(pose.local);
            }
        }
        Eased& e = eased[a.netId];
        e.frame = frame;
        const bool resting = a.state == State::Rest, grazing = a.state == State::Graze && a.moveSpeed <= 0.0f;
        e.graze += ((grazing ? 1.0f : 0.0f) - e.graze) * ease;
        e.rest += ((resting ? 1.0f : 0.0f) - e.rest) * ease;
        const int graze = clip("graze"), rest = clip("rest");
        if (e.graze > 0.01f && graze >= 0) {
            sample(graze, t + (float)(a.rng % 89) * 0.29f, other);
            art::BlendPoses(loco, other, e.graze, pose); loco.local.swap(pose.local);
        }
        if (e.rest > 0.01f && rest >= 0) {
            sample(rest, t + (float)(a.rng % 83) * 0.31f, other);
            art::BlendPoses(loco, other, e.rest, pose); loco.local.swap(pose.local);
        }
        const Matrix obj = { v.r.x * v.k, v.u.x * v.k, v.f.x * v.k, v.base.x, v.r.y * v.k, v.u.y * v.k, v.f.y * v.k, v.base.y,
                             v.r.z * v.k, v.u.z * v.k, v.f.z * v.k, v.base.z, 0, 0, 0, 1 };
        Matrix local = entry->placement();
        // (#3088) The rig's legs to the ground (stride-locked, planted near), the body tilted to the feet.
        legs::Layout lay;
        if (LegsOn() && !s.blob && legs::RigLayout(m, local, lay)) {
            legs::Result ik;
            legs::Solve(a.netId, lay, LegInput(a, s, bodies[a.body], v, world.camera.position), ik);
            legs::ApplyToRig(m, local, ik, loco);
            local = MatrixMultiply(local, ik.figure);
        }
        // (#3250) A horned animal winding up or charging: its neck pitched down (horns forward); standing, it paws the ground.
        // On a client too (the wind-up is in the animal's net flags). GUESS: 70 degrees, the pawing 12 rad/s up to 35 degrees.
        if (s.horns && a.windUpAt >= 0.0 && loco.local.size() == m.nodes.size()) {
            auto pitch = [&](const char* node, float rad) {
                const int n = m.nodeIndex(node);
                if (n >= 0) loco.local[n].r = QuaternionMultiply(loco.local[n].r, QuaternionFromAxisAngle({ 1, 0, 0 }, rad));
            };
            pitch("neck", 70.0f * DEG2RAD);
            if (a.moveSpeed < 0.5f) pitch("legFR", 35.0f * DEG2RAD * std::max(0.0f, sinf(t * 12.0f)));
        }
        ArtTint tint;
        if (s.blob) { // (#2672) the ooze as its code model: wobbling, smaller once split, its slime and lumps the ore's colours
            const ItemDef* od = a.ore.empty() ? nullptr : itemDB.find(a.ore);
            const Color oc = od ? od->color : s.head;
            const float w = 1.0f + 0.07f * sinf(t * 2.3f + (float)(a.rng % 17));
            const float g = a.generation == 0 ? 1.0f : a.generation == 1 ? 0.8f : 0.62f;
            local = MatrixMultiply(local, MatrixScale(g / w, g * w, g / w));
            auto lin = [](unsigned char c) { return powf(c / 255.0f, 2.2f); }; // sRGB byte -> the linear factor ArtTint multiplies
            tint.add(m.materialIndex("slime"), lin((unsigned char)((s.body.r + oc.r) / 2)), lin((unsigned char)((s.body.g + oc.g) / 2)), lin((unsigned char)((s.body.b + oc.b) / 2)));
            tint.add(m.materialIndex("ore"), lin(oc.r), lin(oc.g), lin(oc.b));
        }
        if (a.elite && !s.blob) {
            const Color tc = EliteTell(a);
            auto lin = [](unsigned char c) { return powf(c / 255.0f, 2.2f); };
            const float k = 0.5f;
            for (int mi = 0; mi < (int)m.materials.size() && mi < 4; ++mi)
                tint.add(mi, 1.0f + (lin(tc.r) - 1.0f) * k, 1.0f + (lin(tc.g) - 1.0f) * k, 1.0f + (lin(tc.b) - 1.0f) * k);
        }
        ArtDraw_Submit(model, MatrixMultiply(local, obj), tint, &loco);
    }
    Avatar_SubmitArt(world, humanoids);
    if (eased.size() > animals.size() * 2 + 64) // forget animals gone for a while
        for (auto it = eased.begin(); it != eased.end();) it = it->second.frame + 600 < frame ? eased.erase(it) : std::next(it);
}

void Animals_Draw3D(Scene& world) {
    DrawProjectiles(world); // (#1225) stones and spears in flight
    Ranged_Draw3D(world);   // (#1221) the aimed throw's arc
    drawnLast = 0;
    gEliteTags.clear(); // (#3355 PR C) rebuilt from this frame's draw pass
    if (gEliteFx.size() > 256) gEliteFx.clear(); // (#3355 PR C) the puff clocks of creatures long gone
    if (animals.empty()) return;
    static std::vector<AvatarState> humanoids; humanoids.clear(); // (#1225) drawn after the loop, through the avatar rig
    static std::vector<Matrix> shieldMats; shieldMats.clear(); // (#1227) plank shields, drawn after the avatars
    std::unordered_map<std::string, Planetoid*> bodies;
    for (size_t i = 0; i < animals.size(); ++i) {
        const Animal& a = animals[i];
        AnimalView v;
        if (!ViewOf(world, a, bodies, v)) continue;
        Planetoid* body = bodies[a.body];
        const Species& s = species[a.species];
        const Vector3 base = v.base, f = v.f, u = v.u, r = v.r;
        const float k = v.k;
        ++drawnLast; ++world.opaqueDrawn; // (#4839) the scene's per-frame count, read where the water begins
        if (a.elite) { // (#3355 PR C) the visible tell: a name tag over the head near the view's centre, and a rising puff close by
            const Vector3 head = body->toWorld(Vector3Add(a.pos.toFloat(), Vector3Scale(Vector3Normalize(a.pos.toFloat()), s.size.y * k * 1.25f + 0.5f)));
            const Vector3 toA = Vector3Subtract(head, world.camera.position);
            const float d = Vector3Length(toA);
            if (d < 40.0f && Vector3DotProduct(toA, Vector3Subtract(world.camera.target, world.camera.position)) > 0.0f) {
                const float full = EliteShieldFull(a);
                gEliteTags.push_back({ GetWorldToScreen(head, world.camera), DisplayName(a), EliteTell(a), full });
            }
            double& nx = gEliteFx[a.netId];
            const double now = GameClock();
            if (now >= nx && GameFrameTime() > 0.0f) {
                nx = now + 0.4; // s between puffs
                if (d < 25.0f) { // m: close enough to see the puff
                    ParticleBurst pb;
                    pb.kind = ParticleKind::Firefly;
                    pb.color = EliteTell(a);
                    pb.count = 2;
                    pb.size = 0.14f;
                    pb.life = 1.4f;
                    pb.speed = 0.7f;
                    pb.spread = 0.5f;
                    Particles_Emit(*body, Vector3Add(a.pos.toFloat(), Vector3Scale(Vector3Normalize(a.pos.toFloat()), s.size.y * k * 0.5f)), pb); // (dir left zero: away from the body centre, "up")
                }
            }
        }
        const float light = 1.0f; // lit by the instance batch shader (sun, shadows, headlamp)
        auto shade = [&](Color c, float m) { Color out{ (unsigned char)(c.r * light * m), (unsigned char)(c.g * light * m), (unsigned char)(c.b * light * m), 255 }; return a.elite ? EliteShadeToward(out, EliteTell(a)) : out; };
        if (s.humanoid) { // (#1225) a cave scavenger: the avatar rig in ragged colours, a torch in hand (the thrower: a stone)
            Matrix m2 = { r.x, u.x, f.x, base.x, r.y, u.y, f.y, base.y, r.z, u.z, f.z, base.z, 0, 0, 0, 1 };
            if (a.elite) {
                rlPushMatrix();
                rlMultMatrixf(MatrixToFloat(m2));
                DrawEliteAura(s, a, true);
                rlPopMatrix();
            }
            humanoids.push_back(HumanoidOf(a, s, *body, v));
            if (s.plankShield) shieldMats.push_back(Matrix{ r.x, u.x, f.x, base.x, r.y, u.y, f.y, base.y, r.z, u.z, f.z, base.z, 0, 0, 0, 1 }); // (#1227)
            continue;
        }
        Matrix m = { r.x, u.x, f.x, base.x, r.y, u.y, f.y, base.y, r.z, u.z, f.z, base.z, 0, 0, 0, 1 };
        rlPushMatrix();
        rlMultMatrixf(MatrixToFloat(m));
        rlScalef(k, k, k);
        if (!SpeciesArt(s)) { // (#2452) else its .glb (Animals_SubmitArt)
            legs::Layout lay; legs::Result ik;
            const bool legged = LegsOn() && !s.blob && !s.turret && !s.nest; // (#3088) foot IK
            if (legged) { CodeLegLayout(s, lay); legs::Solve(a.netId, lay, LegInput(a, s, body, v, world.camera.position), ik); }
            DrawAnimalModel(s, a, shade, legged ? &ik : nullptr, legged ? &lay : nullptr);
        }
        else if (s.turret) SentinelEye(s, a);             // (#2672) the charge glow over the sentinel's .glb
        if ((int)i == aimed) DrawCubeWires({ 0, s.size.y * 0.5f, 0 }, s.size.z * 1.15f, s.size.y * 1.1f, s.size.x * 1.15f, YELLOW);
        DrawEliteAura(s, a, false);
        rlPopMatrix();
    }
    if (!humanoids.empty()) Avatar_Draw3D(world, humanoids); // (#1225)
    for (const Matrix& sm : shieldMats) { // (#1227) the lost miner's plank shield on its arm: three boards and a rusted band, facing out
        rlPushMatrix();
        rlMultMatrixf(MatrixToFloat(sm));
        for (int k = 0; k < 3; ++k) DrawCubeB({ -0.3f + (k - 1) * 0.15f, 1.05f, 0.34f }, 0.14f, 0.7f, 0.05f, Color{ (unsigned char)(120 + 10 * k), 88, 56, 255 });
        DrawCubeB({ -0.3f, 1.2f, 0.37f }, 0.48f, 0.07f, 0.03f, Color{ 105, 70, 48, 255 });
        rlPopMatrix();
    }
}

void Animals_DrawHUD() {
    for (const EliteTag& t : gEliteTags) { // (#3355 PR C) the elite's name tag, and its shield bar when it has one
        const int w = MeasureText(t.text.c_str(), 16);
        DrawText(t.text.c_str(), (int)t.at.x - w / 2 + 1, (int)t.at.y + 1, 16, Color{ 0, 0, 0, 200 });
        DrawText(t.text.c_str(), (int)t.at.x - w / 2, (int)t.at.y, 16, t.colour);
        if (t.shield <= 1.0f) {
            const int x = (int)t.at.x - 30, y = (int)t.at.y + 18;
            DrawRectangle(x, y, 60, 4, Fade(BLACK, 0.6f));
            DrawRectangle(x, y, (int)(60 * t.shield), 4, t.colour);
        }
    }
    if (gLockNet && gLockScreen.x >= 0.0f) { // (#1216) the soft lock-on's marker: a diamond around the creature's centre
        const Vector2 p = gLockScreen; const float r = 14.0f; const Color c = Color{ 255, 200, 90, 230 };
        DrawLineEx({ p.x, p.y - r }, { p.x + r, p.y }, 2.0f, c); DrawLineEx({ p.x + r, p.y }, { p.x, p.y + r }, 2.0f, c);
        DrawLineEx({ p.x, p.y + r }, { p.x - r, p.y }, 2.0f, c); DrawLineEx({ p.x - r, p.y }, { p.x, p.y - r }, 2.0f, c);
    }
    if (aimed < 0 || aimed >= (int)animals.size()) return;
    const Animal& a = animals[aimed];
    const Species& s = species[a.species];
    const int x = GetScreenWidth() / 2 + 20, y = GetScreenHeight() / 2 + 40;
    DrawRectangle(x - 8, y - 6, 380, 74, Fade(BLACK, 0.55f));
    const char* state = Combat3_On() && a.poise.max > 0.0f && Poise_Staggered(a.poise) ? "staggered" : a.state == State::Hunt ? "hunting you" : a.state == State::Flee ? "fleeing" : a.state == State::Follow ? "follows you" : a.state == State::Rest ? "resting" : a.state == State::Walk ? "wandering" : "grazing";
    DrawText(TextFormat("%s%s  (%s%s)", a.age < 1.0f ? "young " : "", DisplayName(a).c_str(), state, a.fed ? ", fed" : ""), x, y, 20, Color{ 240, 220, 160, 255 }); // (#3355)
    DrawRectangle(x, y + 26, 200, 6, Fade(RAYWHITE, 0.2f));
    DrawRectangle(x, y + 26, (int)(200 * std::max(0.0f, a.health) / s.health), 6, RED);
    std::string diet;
    for (const auto& d : s.diet) diet += (diet.empty() ? "" : "/") + d;
    const std::string lockKey = PlayerInput_KeyName(PlayerInput_Binding(Act::LockOn)); // a copy: the name shares one buffer
    const std::string lockHint = Combat2_On() ? (PlayerInput_Binding(Act::LockOn) > 0 ? " (hold: heavy)   " + lockKey + " lock on" : " (hold: heavy)") : "";
    DrawText(TextFormat("I feed (%s)   O %s   LMB attack%s", diet.c_str(), s.product.empty() || s.product == "-" ? "-" : s.product.c_str(), lockHint.c_str()), x, y + 40, 15, Fade(RAYWHITE, 0.75f));
}

void Animals_Save(FILE* f) {
    for (const Animal& a : animals) {
        // (#1740) ordinary cave creatures are not kept: the rules spawn them again where a player goes underground. Nests stay
        // (guardians); tamed, named and boss creatures will be kept when those exist (none are cave species today).
        if (CaveLifecycleOn() && CavePopulation(a.species) && species[a.species].id != "creature_nest") continue;
        if (a.haunt) continue; // (#2496) a shade belongs to the moment: it does not outlive a reload
        fprintf(f, "animal %s %s %f %f %f %f %f %f %d %.2f %.2f\n", species[a.species].id.c_str(), a.body.c_str(), a.pos.x, a.pos.y, a.pos.z,
                a.heading, a.health, a.age, a.fed ? 1 : 0, a.lastBred, a.productReady);
        fprintf(f, "animal_id %llu\n", (unsigned long long)a.netId); // its own line: older builds skip it (#317)
        if (a.hasHome) fprintf(f, "animal_home %f %f %f\n", a.home.x, a.home.y, a.home.z); // (#1633) a cave creature's home (older builds skip it)
        if (a.elite) fprintf(f, "animal_elite %d\n", (int)a.elite); // (#3355) older builds skip the unknown line; the roll is saved, not re-derived: a load reseeds a.rng
    }
    for (const auto& kv : spawnedTiles) {
        fprintf(f, "animal_tiles %s %zu", kv.first.c_str(), kv.second.size());
        for (uint64_t k : kv.second) fprintf(f, " %llu", (unsigned long long)k);
        fprintf(f, "\n");
    }
}

static int lastLoaded = -1; // the animal the next "animal_id" line belongs to
int Animals_SimulatedCount() { return simulatedNow; }
int Animals_SimulatedNear(const Planetoid& body, Vector3 local, float range) {
    int n = 0;
    for (const Animal& a : animals) n += a.body == body.name && a.simFrame == frameNo && Vector3Distance(a.pos.toFloat(), local) < range ? 1 : 0;
    return n;
}
uint64_t Animals_NetId(int index) { return index >= 0 && index < (int)animals.size() ? animals[index].netId : 0; }

bool Animals_LoadLine(const char* tok, FILE* f) {
    LoadSpecies();
    char id[64] = {}, body[128] = {};
    if (strcmp(tok, "animal") == 0) {
        Animal a;
        int fed = 0;
        if (fscanf(f, " %63s %127s %lf %lf %lf %f %f %f %d %lf %lf", id, body, &a.pos.x, &a.pos.y, &a.pos.z, &a.heading, &a.health, &a.age, &fed, &a.lastBred, &a.productReady) == 11) {
            a.species = SpeciesIndex(id);
            if (a.species >= 0) {
                a.body = body; a.fed = fed != 0; a.rng = (uint32_t)animals.size() * 7919u + 1u;
                a.netId = NetId_Allocate(NetKind::Animal); // a save from before #317; its "animal_id" line replaces it
                animals.push_back(a);
                lastLoaded = (int)animals.size() - 1;
                gPopulationCleanup = true; // (#1633)
            } else lastLoaded = -1;
        }
        return true;
    }
    if (strcmp(tok, "animal_id") == 0) {
        unsigned long long id = 0;
        if (fscanf(f, " %llu", &id) == 1 && id != 0 && lastLoaded >= 0 && lastLoaded < (int)animals.size()) {
            animals[lastLoaded].netId = (uint64_t)id;
            NetId_Note((uint64_t)id);
        }
        return true;
    }
    if (strcmp(tok, "animal_home") == 0) { // (#1633)
        Vector3 h{};
        if (fscanf(f, " %f %f %f", &h.x, &h.y, &h.z) == 3 && lastLoaded >= 0 && lastLoaded < (int)animals.size()) { animals[lastLoaded].home = h; animals[lastLoaded].hasHome = true; }
        return true;
    }
    if (strcmp(tok, "animal_elite") == 0) { // (#3355) an id above Elites_Count() is ignored: elite stays 0
        int id = 0;
        if (fscanf(f, " %d", &id) == 1 && lastLoaded >= 0 && lastLoaded < (int)animals.size() && id >= 0 && id <= Elites_Count()) animals[lastLoaded].elite = (uint8_t)id;
        return true;
    }
    if (strcmp(tok, "animal_tiles") == 0) {
        size_t n = 0;
        if (fscanf(f, " %127s %zu", body, &n) != 2) return true;
        auto& set = spawnedTiles[body];
        for (size_t i = 0; i < n; ++i) { unsigned long long k = 0; if (fscanf(f, " %llu", &k) != 1) break; set.insert((uint64_t)k); }
        return true;
    }
    return false;
}

void Animals_PathStats(int& plans, int& found, double& avgMs, double& worstMs) {
    plans = gPathPlans; found = gPathFound; avgMs = gPathPlans ? gPathMs / gPathPlans : 0.0; worstMs = gPathWorstMs;
}

// ---- #334 multiplayer: the server's animals, sent to clients; a client's copies ----
void Animals_CollectNet(Scene& world, std::vector<AnimalNet>& out) {
    LoadSpecies();
    out.clear();
    std::unordered_map<std::string, uint64_t> bodyIds; // name -> NetId, looked up once a call
    for (const Animal& a : animals) {
        auto it = bodyIds.find(a.body);
        if (it == bodyIds.end()) {
            uint64_t id = 0;
            if (Planetoid* p = BodyNamed(world, a.body)) id = p->netId;
            it = bodyIds.emplace(a.body, id).first;
        }
        if (!it->second) continue;
        const Species& s = species[a.species];
        AnimalNet n;
        n.netId = a.netId; n.species = (uint8_t)a.species; n.body = it->second; n.pos = a.pos.toFloat(); n.heading = a.heading;
        n.state = (uint8_t)a.state; n.health = a.health; n.age = a.age;
        n.flags = (uint8_t)((s.hostile ? 1 : 0) | (a.angryUntil > WorldTime() ? 2 : 0) | (a.windUpAt >= 0.0 ? 4 : 0) | Elite_NetBits(a.elite));
        out.push_back(n);
    }
}

int Animals_FindNet(uint64_t netId) {
    for (size_t i = 0; i < animals.size(); ++i) if (animals[i].netId == netId) return (int)i;
    return -1;
}

void Animals_ApplyNet(const std::vector<AnimalNet>& in, const std::vector<uint64_t>& removed) {
    LoadSpecies();
    const double now = GetTime();
    for (uint64_t id : removed) { const int i = Animals_FindNet(id); if (i >= 0) { animals.erase(animals.begin() + i); AimAfterErase(i); } }
    for (const AnimalNet& n : in) {
        if (n.species >= species.size()) continue;
        int i = Animals_FindNet(n.netId);
        if (i < 0) { // first sight: appear where it is
            Planetoid* b = Planetoid::findNet(n.body);
            if (!b) continue;
            Animal a;
            a.netId = n.netId; a.species = n.species; a.body = b->name; a.netPos = n.pos; a.pos = a.prevPos = DVec3(n.pos); a.heading = a.netHeading = a.prevHeading = n.heading;
            a.prevValid = true;
            animals.push_back(a);
            i = (int)animals.size() - 1;
        }
        Animal& a = animals[i];
        a.netPos = n.pos; a.netHeading = n.heading; a.netSeen = now;
        a.state = (State)std::min<uint8_t>(n.state, (uint8_t)State::Hunt); a.health = n.health; a.age = n.age;
        a.angryUntil = (n.flags & 2) ? WorldTime() + 1.0 : -1.0;
        a.windUpAt = (n.flags & 4) ? simClock : -1.0;
        { const int id = Elite_FromNetBits(n.flags); a.elite = (uint8_t)(id <= Elites_Count() ? id : 0); } // (#3355) the tell and the name; a client never rolls
    }
}

// A joined player's hit, up to (not including) the kill.
static void ApplySessionHit(Animal& a, const DamageEvent& e, bool raw, float* dealtOut, uint32_t player) {
    a.hitSession = player; a.hitLocal = false;
    const float damage = raw ? e.amount : TypedAmount(a, e); // (#1509) a client's hit as a local one: resistances, poise, its effect
    if (dealtOut) *dealtOut = damage;
    { char x[80]; snprintf(x, sizeof x, "type=%d source=%llu raw=%.2f session=%u", (int)e.type, (unsigned long long)e.sourceId, e.amount, (unsigned)player); TraceHit(a, "Animals_HitNetEvent", damage, a.health - damage, x); }
    a.health -= damage;
    Contribute(a, player, false, damage); // (#3421)
    if (const CreatureSpec* cs = Creature_Spec(species[a.species].id)) {
        // (#5656) A creature: its brain hears who hit it (the joined player) and decides, like Animals_Hit.
        a.hurtPending = true; a.hurtBy = kPlayerPercept | player; a.hurtFrom = a.pos.toFloat();
        FxEvent(a, *cs, CreatureEvent::Hurt, BodyIdOf(a.body), a.pos.toFloat());
    } else {
    WildEvent(a, CreatureEvent::Hurt, BodyIdOf(a.body), a.pos.toFloat()); // (#5255)
    a.fleeTimer = !species[a.species].hostile || a.health < 0.35f * species[a.species].health ? 5.0f : 0.0f;
    if (species[a.species].hostile && a.fleeTimer <= 0.0f) a.angryUntil = WorldTime() + 20.0;
    a.fleeFrom = a.pos.toFloat(); a.fleeFromPlayer = true; // (a player hit it: refined to the nearest one in the update)
    a.state = State::Flee;
    }
}

bool Animals_HitNet(uint64_t netId, float damage, std::vector<std::pair<std::string, int>>& drops) {
    DamageEvent e; e.amount = damage; e.kind = DamageKind::Melee;
    return Animals_HitNetEvent(netId, e, drops, true);
}
bool Animals_HitNetEvent(uint64_t netId, const DamageEvent& e, std::vector<std::pair<std::string, int>>& drops, bool raw, float* dealtOut, uint32_t player, int combatLevel, std::vector<InvSlot>* gear) {
    const int i = Animals_FindNet(netId);
    if (i < 0) return false;
    Animal& a = animals[i];
    ApplySessionHit(a, e, raw, dealtOut, player);
    if (a.health <= 0.0f) { Kill(i, &drops, false, player, combatLevel, gear); return true; }
    return false;
}

bool Animals_HitBySession(int i, const DamageEvent& e, uint32_t session) {
    if (session == 0) return Animals_HitEvent(i, e);
    if (i < 0 || i >= (int)animals.size()) return false;
    ApplySessionHit(animals[i], e, false, nullptr, session);
    if (animals[i].health <= 0.0f) { KillBy(i, session); return true; }
    MaybeSplit(i, e.type);
    return false;
}

bool Animals_UseNet(uint64_t netId, int action, Inventory& inv, std::string& why, std::map<std::string, double>& before,
                   const std::function<float(const char*)>& stat, const char** xpEvent) {
    if (xpEvent) *xpEvent = nullptr;
    // (#3361) No stat given: 1.0, never the host player's own perks.
    const auto by = [&](const char* name) { return stat ? stat(name) : 1.0f; };
    const int i = Animals_FindNet(netId);
    if (i < 0) { why = "it isn't there"; return false; }
    Animal& a = animals[i];
    const Species& s = species[a.species];
    const double now = WorldTime();
    for (const std::string& food : s.diet) before[food] = inv.amount(food);
    if (!s.product.empty() && s.product != "-") before[s.product] = inv.amount(s.product);
    if (action == 1) { // feed: one of its foods from the player's inventory
        for (const std::string& food : s.diet)
            if (inv.count(food) > 0 && inv.remove(food, 1)) {
                if (FeedAnimal(a, now, by("breed_speed")) && xpEvent) *xpEvent = "animal_feed";
                return true;
            }
        why = "no food it eats"; return false;
    }
    if (action == 2) { // its product (wool, milk, eggs)
        if (s.product.empty() || s.product == "-") { why = "nothing but meat"; return false; }
        if (a.age < 1.0f) { why = "too young"; return false; }
        if (now < a.productReady) { why = "not yet"; return false; }
        if (s.productTool != "-" && inv.count(s.productTool) <= 0) { why = "needs " + s.productTool; return false; }
        TakeProduct(a, s, now, inv, by);
        if (xpEvent) *xpEvent = "animal_product";
        return true;
    }
    why = "unknown action"; return false;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"
// (#7029) restores the global inventory a test found, even on an early ASSERT return.
struct AnimalInventoryGuard {
    Inventory saved;
    AnimalInventoryGuard() : saved(inventory) {}
    ~AnimalInventoryGuard() { inventory = saved; }
};
TEST(AnimalPoise, StaggerNetUnknownReturnsFalse) { // (#3433) an unknown netId staggers nothing
    EXPECT_FALSE(Animals_StaggerNet(0x7FFF000000000000ull, 2.0f));
}
TEST(AnimalPoise, StaggerNetResistersNeedThreeParries) { // (#3686) a flagged species survives two parries, staggers on the third; a plain one staggers on the first
    LoadSpecies();
    const int miner = SpeciesIndex("lost_miner"), thorn = SpeciesIndex("thornback");
    if (miner < 0 || thorn < 0 || !Creature_Spec("lost_miner")) GTEST_SKIP() << "species data not loaded";
    ASSERT_TRUE(Creature_Spec("lost_miner")->parryResist);
    animals.clear();
    for (int k = 0; k < 2; ++k) { Animal a; a.species = k ? thorn : miner; a.health = 100.0f; a.netId = 8801 + k; animals.push_back(a); }
    for (int k = 0; k < 2; ++k) { ASSERT_TRUE(Animals_StaggerNet(8801, 2.0f)); EXPECT_FALSE(Poise_Staggered(animals[0].poise)); }
    ASSERT_TRUE(Animals_StaggerNet(8801, 2.0f));
    EXPECT_TRUE(Poise_Staggered(animals[0].poise));
    ASSERT_TRUE(Animals_StaggerNet(8802, 2.0f));
    EXPECT_TRUE(Poise_Staggered(animals[1].poise));
    animals.clear();
}
TEST(AnimalRemoteStrike, NoteRemoteStrikeRecordsBiteAndLeech) { // (#3685) a held strike, judged: bite memory and Vampiric leech
    LoadSpecies();
    int si = -1; // a species with a creature spec and moves (so Move_NoteBite runs)
    for (int k = 0; k < (int)species.size(); ++k) { const CreatureSpec* cs = Creature_Spec(species[k].id); if (cs && Creature_HasMoves(*cs)) { si = k; break; } }
    ASSERT_GE(si, 0) << "no species with moves";
    int vamp = 0; // the vampiric elite id, by key, not by position
    for (int id = 1; id <= Elites_Count(); ++id) if (Elites_Mod(id) && Elites_Mod(id)->key == "vampiric") vamp = id;
    ASSERT_NE(vamp, 0) << "no vampiric elite";
    animals.clear();
    Animal a; a.species = si; a.netId = 8902; a.health = species[si].health * 0.5f; a.elite = (uint8_t)vamp;
    animals.push_back(a);
    RemoteHit rh; rh.known = true; rh.dealt = 8.0f; // 8 of 10 raw got through
    const float before = animals[0].health;
    Animals_NoteRemoteStrike(8902, rh, 10.0f);
    EXPECT_NEAR(animals[0].brain.mem.efficacy, 0.92f, 1e-4f) << "efficacy = 0.6*1 + 0.4*(8/10)";
    EXPECT_FLOAT_EQ(animals[0].brain.mem.defN, 1.0f);
    EXPECT_GT(animals[0].health, before) << "Vampiric leech heals half of what it dealt";
    EXPECT_LE(animals[0].health, species[si].health);
    EXPECT_GT(animals[0].leeched, 0.0f);
    RemoteHit parried; parried.known = true; parried.parried = true; parried.dealt = 0.0f;
    const float eff = animals[0].brain.mem.efficacy, hp = animals[0].health;
    Animals_NoteRemoteStrike(8902, parried, 10.0f);
    EXPECT_FLOAT_EQ(animals[0].brain.mem.efficacy, eff) << "a parried strike notes no hit";
    EXPECT_NEAR(animals[0].brain.mem.avoided, 0.4f, 1e-4f);
    EXPECT_FLOAT_EQ(animals[0].health, hp) << "nothing dealt: no leech";
    RemoteHit unknown; // not known yet: no-op
    Animals_NoteRemoteStrike(8902, unknown, 10.0f);
    EXPECT_FLOAT_EQ(animals[0].brain.mem.efficacy, eff);
    Animals_NoteRemoteStrike(0x7FFF000000000000ull, rh, 10.0f); // unknown animal: no-op, no crash
    animals.clear();
}
TEST(Animals, BumpCautionRaisesFleeTimerAndIgnoresUnknown) { // (#3799)
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0) << "species data not loaded";
    animals.clear();
    Animal a; a.species = thorn; a.netId = 8901; a.fleeTimer = 1.0f; animals.push_back(a);
    Scene& world = UnitTest::FieldOnlyScene(); // passed through, never used
    Animals_BumpCaution(world, 8901, 20.0f);
    EXPECT_FLOAT_EQ(Animals_FleeTimerOf(8901), 20.0f);
    Animals_BumpCaution(world, 8901, 5.0f);
    EXPECT_FLOAT_EQ(animals[0].fleeTimer, 20.0f) << "a shorter bump never lowers it";
    Animals_BumpCaution(world, 0x7FFF000000000000ull, 20.0f); // unknown: no-op, no crash
    Animals_BumpCaution(world, 8901, -1.0f);                  // non-positive: no-op
    EXPECT_FLOAT_EQ(animals[0].fleeTimer, 20.0f);
    animals.clear();
}
TEST(Animals, SpawnHauntAtCarriesSession) {
    LoadSpecies();
    if (SpeciesIndex("shade") < 0) GTEST_SKIP() << "species data not loaded";
    animals.clear();
    Planetoid body("haunt-test", DVec3{}, Vector3{}, 1.0f, 42u, 1000.0f);
    body.field = std::make_shared<PlanetField>(42u, 1000.0f, false); // SpawnHauntAt needs a PlanetField, not the asteroid field
    uint64_t id = 0;
    for (int k = 0; k < 8 && !id; ++k) {
        const Vector3 dir = Vector3Normalize(Vector3{ cosf(k * PI / 4.0f), sinf(k * PI / 4.0f) * 0.3f, sinf(k * PI / 4.0f) });
        const DVec3 worldPos = body.toWorldD(DVec3(Vector3Scale(dir, body.radius)));
        id = Animals_SpawnHauntAt(UnitTest::FieldOnlyScene(), &body, worldPos, "shade", 18.0f, 7u);
    }
    ASSERT_NE(id, 0u);
    const int i = Animals_FindNet(id);
    ASSERT_GE(i, 0);
    EXPECT_EQ(Animals_TestHauntSession(i), 7u);
    Animals_Despawn(id);
    animals.clear();
}
TEST(AnimalLagCompensation, AHitCountsWhereTheAnimalWasWithinTheRewind) { // (#1108)
    // A deer fleeing at 6 m/s along x, its trail a sample every sim step (60 Hz) for 0.3 s; the hunter stands at x = -4.4,
    // 4.4 m behind where the deer was 0.15 s ago, 5.3 m from where it is now (out of the 4.5 m reach).
    std::vector<std::pair<double, Vector3>> trail;
    const double now = 10.0;
    for (int k = 18; k >= 1; --k) { const double t = now - k / 60.0; trail.push_back({ t, Vector3{ (float)(6.0 * (t - now)), 0.0f, 0.0f } }); }
    const Vector3 current{ 0.0f, 0.0f, 0.0f }, hunter{ -5.3f, 0.0f, 0.0f };
    EXPECT_NEAR(Animals_RewindDistance(trail, current, hunter, now, 0.0), 5.3f, 1e-4f) << "no rewind: where it is now";
    EXPECT_LT(Animals_RewindDistance(trail, current, hunter, now, 0.2), 4.5f) << "within 0.2 s it was in reach";
    EXPECT_GT(Animals_RewindDistance(trail, current, Vector3{ -7.0f, 0.0f, 0.0f }, now, 0.2), 4.5f) << "the rewind is capped: further back doesn't count";
}
// (#1856 M1) Erasing an animal before the aimed one keeps the aim on it (it pointed at the next one, or past the end).
TEST(AnimalAim, StaysOnTheSameAnimalWhenAnEarlierOneGoes) {
    const int saved = aimed;
    aimed = 3; AimAfterErase(1); EXPECT_EQ(aimed, 2);  // an earlier one: one place down
    aimed = 3; AimAfterErase(3); EXPECT_EQ(aimed, -1); // the aimed one itself: none
    aimed = 3; AimAfterErase(5); EXPECT_EQ(aimed, 3);  // a later one: unchanged
    aimed = -1; AimAfterErase(0); EXPECT_EQ(aimed, -1);
    aimed = saved;
}

TEST(HerdSpawnPlayerDistance, KeepsEveryHerdMember80mFromAnyPlayer) { // (#3692) ruling 2026-12-11
    const std::vector<DVec3> players{ DVec3(60000.0, 0.0, 0.0) }; // ~planet-scale body-local m
    EXPECT_FALSE(HerdSpawnClearOfPlayers(DVec3(60081.0, 0.0, 0.0), players)) << "centre 81 m: a member 18 m nearer would be at 63 m";
    EXPECT_FALSE(HerdSpawnClearOfPlayers(DVec3(60097.0, 0.0, 0.0), players)) << "97 m rejected";
    EXPECT_TRUE(HerdSpawnClearOfPlayers(DVec3(60099.0, 0.0, 0.0), players)) << "99 m accepted";
    EXPECT_FALSE(HerdSpawnClearOfPlayers(DVec3(60000.0, 97.0, 0.0), players)) << "97 m other axis rejected";
    EXPECT_TRUE(HerdSpawnClearOfPlayers(DVec3(0.0, 0.0, 0.0), {})) << "no players accepted";
    EXPECT_FALSE(HerdSpawnClearOfPlayers(DVec3(60079.0, 0.0, 0.0), players, kHerdSpawnMinPlayerDistM)) << "member at 79 m";
    EXPECT_TRUE(HerdSpawnClearOfPlayers(DVec3(60081.0, 0.0, 0.0), players, kHerdSpawnMinPlayerDistM)) << "member at 81 m";
}
TEST(NightHunterSpawnDistance, Keeps80mFromEveryPlayerWithinHuntRange) { // (#3692) ruling 2026-12-21
    const DVec3 prey(60000.0, 0.0, 0.0), other(60000.0, 150.0, 0.0);
    const std::vector<DVec3> players{ prey, other };
    EXPECT_TRUE(NightHunterSpotOk(DVec3(60000.0, 0.0, 90.0), prey, players));
    EXPECT_FALSE(NightHunterSpotOk(DVec3(60000.0, 0.0, 79.0), prey, players)) << "79 m from its prey";
    EXPECT_FALSE(NightHunterSpotOk(DVec3(60000.0, 90.0, 0.0), prey, players)) << "60 m from a second player";
    EXPECT_FALSE(NightHunterSpotOk(DVec3(60000.0, 0.0, 101.0), prey, players)) << "out of hunt range";
}
TEST(NightHunterSpawnDistance, HuntRangeReachesTheSpawnRing) { // (#3692) else it spawns, never notices the player and rests
    const CreatureSpec* cs = Creature_Spec("dusk_stalker");
    ASSERT_NE(cs, nullptr) << "creatures.txt not found";
    EXPECT_GT(cs->aggroRange, kNightSpawnMaxM);
    EXPECT_GT(cs->chaseRange, kNightSpawnMaxM);
}
// (#1856 M2) Spears and darts pierce, stones are blunt (a remote player's hits were blunt for all of them).
TEST(AnimalProjectiles, SpearsAndDartsPierceStonesAreBlunt) {
    ProjHit stone; stone.damage = 5.0f; stone.owner = 1;
    ProjHit spear = stone, dart = stone;
    spear.kind = ProjKind::Spear; dart.kind = ProjKind::Dart;
    EXPECT_EQ(ProjectileDamage(stone, {}).type, DamageType::Blunt);
    EXPECT_EQ(ProjectileDamage(spear, {}).type, DamageType::Pierce);
    EXPECT_EQ(ProjectileDamage(dart, {}).type, DamageType::Pierce);
    EXPECT_EQ(ProjectileDamage(dart, {}).kind, DamageKind::Projectile);
    EXPECT_EQ(ProjectileDamage(dart, {}).shot, 3) << "(#3907) the shot is named";
}
// (#3355) The elite roll survives a save/load: the id is written, read back and kept within the table.
TEST(AnimalElite, SaveRoundTrip) {
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    animals.clear();
    for (uint64_t id : { (uint64_t)7001, (uint64_t)7002 }) {
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.pos = DVec3(10, 20, 30);
        a.health = 31.5f;
        a.netId = id;
        if (id == 7001) { a.elite = 3; a.rng = 111; }
        animals.push_back(a);
    }
    FILE* f = tmpfile();
    ASSERT_NE(f, nullptr);
    Animals_Save(f);
    fflush(f);
    rewind(f);
    std::string text;
    for (char buf[256]; fgets(buf, sizeof buf, f);) text += buf;
    int eliteLines = 0;
    for (size_t at = text.find("animal_elite"); at != std::string::npos; at = text.find("animal_elite", at + 1)) ++eliteLines;
    EXPECT_EQ(eliteLines, 1) << text; // the plain animal writes no line: only the first one's roll is in the text
    rewind(f);
    animals.clear();
    char tok[64];
    while (fscanf(f, " %63s", tok) == 1) Animals_LoadLine(tok, f);
    ASSERT_EQ((int)animals.size(), 2);
    EXPECT_EQ((int)animals[0].elite, 3);
    EXPECT_EQ(animals[0].netId, 7001u);
    EXPECT_FLOAT_EQ(animals[0].health, 31.5f);
    EXPECT_EQ((int)animals[1].elite, 0);
    EXPECT_EQ(animals[1].netId, 7002u);
    fclose(f);

    f = tmpfile();
    ASSERT_NE(f, nullptr);
    fprintf(f, "animal thornback earth 1 2 3 0 20 1 0 0 0\nanimal_id 7003\n");
    rewind(f);
    animals.clear();
    while (fscanf(f, " %63s", tok) == 1) Animals_LoadLine(tok, f);
    ASSERT_EQ((int)animals.size(), 1);
    EXPECT_EQ((int)animals[0].elite, 0);
    fclose(f);

    f = tmpfile();
    ASSERT_NE(f, nullptr);
    fprintf(f, "animal thornback earth 1 2 3 0 20 1 0 0 0\nanimal_id 7003\nanimal_elite 99\n");
    rewind(f);
    animals.clear();
    while (fscanf(f, " %63s", tok) == 1) Animals_LoadLine(tok, f);
    ASSERT_EQ((int)animals.size(), 1);
    EXPECT_EQ((int)animals[0].elite, 0);
    fclose(f);
    animals.clear();
}

TEST(AnimalFrontHit, FrontArc) {
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    animals.clear();
    Animal a;
    a.species = thorn;
    a.body = "earth";
    a.pos = DVec3(10, 20, 30);
    a.heading = 0.0f;
    animals.push_back(a);
    const Vector3 fwd = AnimalForward(animals[0]);
    const Vector3 p = a.pos.toFloat();
    EXPECT_TRUE(Animals_FrontHit(0, Vector3Add(p, Vector3Scale(fwd, 2.0f))));
    EXPECT_FALSE(Animals_FrontHit(0, Vector3Subtract(p, Vector3Scale(fwd, 2.0f))));
    EXPECT_FALSE(Animals_FrontHit(9, p));
    animals.clear();
}

// (#3355 PR C) A client copies the server's elite id from the net flags, and never rolls one itself.
TEST(AnimalElite, ApplyNetCopiesElite) {
    LoadSpecies();
    ASSERT_TRUE(Elites_Load());
    ASSERT_EQ(Elites_Count(), 8);
    animals.clear();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    {
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.health = 45.0f;
        a.netId = 7001;
        animals.push_back(a);
    }
    AnimalNet n{};
    n.netId = 7001;
    n.species = (uint8_t)thorn;
    n.health = 45.0f;
    for (int id = 1; id <= 8; ++id) {
        n.flags = (uint8_t)(1 | Elite_NetBits(id));
        Animals_ApplyNet({ n }, {});
        ASSERT_EQ((int)animals.size(), 1);
        EXPECT_EQ((int)animals[0].elite, id);
    }
    n.flags = 1;
    Animals_ApplyNet({ n }, {});
    ASSERT_EQ((int)animals.size(), 1);
    EXPECT_EQ((int)animals[0].elite, 0);
    animals.clear();
}

// (#3355) The spawn kind a site rolls at: depth stands in for the POI tier.
TEST(AnimalElite, SourceForSite) {
    EXPECT_EQ(EliteSourceForSite(nullptr), EliteSource::Cave);
    SpawnSite deep; deep.depth = 50.0f;
    EXPECT_EQ(EliteSourceForSite(&deep), EliteSource::PoiT3);
    SpawnSite shallow; shallow.depth = 20.0f;
    EXPECT_EQ(EliteSourceForSite(&shallow), EliteSource::PoiT1);
    shallow.nearMouth = true;
    EXPECT_EQ(EliteSourceForSite(&shallow), EliteSource::Cave);
    SpawnSite top; top.depth = 10.0f;
    EXPECT_EQ(EliteSourceForSite(&top), EliteSource::Cave);
}

// (#3355) The name and the test hook: an elite's name is the mod's name ahead of the species'.
TEST(AnimalElite, NameAndMake) {
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    animals.clear();
    Animal a;
    a.species = thorn;
    animals.push_back(a);
    const int idx = 0;
    EXPECT_EQ(DisplayName(animals[idx]), std::string("Thornback"));
    EXPECT_EQ((int)animals[idx].elite, 0);
    Animals_TestMakeElite(idx, 1);
    EXPECT_EQ((int)animals[idx].elite, 1);
    EXPECT_EQ(DisplayName(animals[idx]), std::string("Frenzied Thornback"));
    Animals_TestMakeElite(idx, 99);
    EXPECT_EQ((int)animals[idx].elite, Elites_Count());
    ASSERT_EQ(Elites_Count(), 8);
    animals.clear();
}

// (#3355) Elite wiring helpers (Venomous/Vampiric) names.
TEST(AnimalElite, VenomousAndVampiricWiring) {
    ASSERT_TRUE(Elites_Load());
    int venomous = 0, vampiric = 0;
    for (int id = 1; id <= Elites_Count(); ++id) {
        const EliteMod* m = Elites_Mod(id);
        if (!m) continue;
        if (m->key == "venomous") venomous = id;
        if (m->key == "vampiric") vampiric = id;
    }
    ASSERT_GT(venomous, 0);
    ASSERT_GT(vampiric, 0);
    EXPECT_EQ(Elite_StrikeStatus(venomous, StatusKind::None), StatusKind::Poison);
    float l = 0.0f;
    EXPECT_FLOAT_EQ(Elite_Leech(vampiric, 8.0f, 45.0f, l), 4.0f);
    EXPECT_FLOAT_EQ(l, 4.0f);
}

// (#3355 PR B) A Splitting elite drops no loot but leaves pieces behind; each piece drops nothing and never splits again.
TEST(AnimalElite, SplittingLeavesPieces) {
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    ASSERT_TRUE(Elites_Load());
    int splittingId = 0;
    for (int id = 1; id <= Elites_Count(); ++id) {
        const EliteMod* m = Elites_Mod(id);
        if (m && m->key == "splitting") { splittingId = id; break; }
    }
    ASSERT_GT(splittingId, 0);
    animals.clear();
    {
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.pos = DVec3(10, 20, 30);
        a.health = 45.0f;
        a.netId = 8001;
        animals.push_back(a);
        Animals_TestMakeElite(0, splittingId);
    }
    ASSERT_EQ((int)animals.size(), 1);
    std::vector<std::pair<std::string, int>> drops;
    std::vector<InvSlot> gear;
    Kill(0, &drops, false, 0, 0, &gear);
    ASSERT_EQ((int)animals.size(), 2);
    const uint64_t id0 = animals[0].netId, id1 = animals[1].netId;
    for (const Animal& p : animals) {
        EXPECT_EQ(p.species, thorn);
        EXPECT_EQ((int)p.elite, 0);
        EXPECT_EQ(p.generation, 1);
        EXPECT_TRUE(p.noDrops);
        EXPECT_NEAR(p.health, 0.35f * 45.0f, 1e-3f);
        EXPECT_NEAR(p.dmgScale, 0.6f, 1e-3f);
        EXPECT_NE(p.netId, 8001u);
    }
    EXPECT_NE(id0, id1);

    std::vector<std::pair<std::string, int>> drops2;
    std::vector<InvSlot> gear2;
    Kill(0, &drops2, false, 0, 0, &gear2);
    EXPECT_EQ((int)animals.size(), 1);
    EXPECT_TRUE(drops2.empty());
    EXPECT_TRUE(gear2.empty());

    animals.clear();
    {
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.pos = DVec3(10, 20, 30);
        a.health = 45.0f;
        a.netId = 8002;
        animals.push_back(a);
    }
    std::vector<std::pair<std::string, int>> drops3;
    std::vector<InvSlot> gear3;
    Kill(0, &drops3, false, 0, 0, &gear3);
    EXPECT_EQ((int)animals.size(), 0);
    animals.clear();
}

// (#3669) An elite's own drop goes into a joined hitter's list; a plain creature gives none.
TEST(AnimalElite, GuardianKeyDrop) {
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    std::string error;
    ASSERT_TRUE(Elites_LoadText("elite frenzied | Frenzied | 1 2 3\nelite_drop guardian_key | pct 100\n", error)) << error;
    for (int elite : { 1, 0 }) {
        animals.clear();
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.pos = DVec3(10, 20, 30);
        a.netId = 8100 + elite;
        animals.push_back(a);
        Animals_TestMakeElite(0, elite);
        std::vector<std::pair<std::string, int>> drops;
        std::vector<InvSlot> gear;
        Kill(0, &drops, false, 7, 0, &gear);
        int keys = 0;
        for (const auto& [item, n] : drops) if (item == "guardian_key") keys += n;
        EXPECT_EQ(keys, elite) << "elite " << elite;
    }
    EXPECT_FALSE(Elites_LoadText("elite_drop guardian_key | pct 101\n", error));
    animals.clear();
    ASSERT_TRUE(Elites_Load());
    ASSERT_EQ(Elites_Drops().size(), 1u);
    EXPECT_EQ(Elites_Drops()[0].first, "guardian_key");
}

// (#3474) The last hitter is remembered, and a death by effect or blast credits their drops.
TEST(AnimalLoot, HitNetEventRemembersTheHitter) {
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    ASSERT_TRUE(Elites_Load());
    animals.clear();
    {
        Animal a;
        a.species = thorn;
        a.health = 100.0f;
        a.netId = 8001;
        animals.push_back(a);
    }
    DamageEvent e;
    e.amount = 1.0f;
    std::vector<std::pair<std::string, int>> drops;
    EXPECT_FALSE(Animals_HitNetEvent(8001, e, drops, false, nullptr, 9));
    ASSERT_EQ((int)animals.size(), 1);
    EXPECT_EQ(animals[0].hitSession, 9u);
    EXPECT_FALSE(animals[0].hitLocal);
    gAnimalTargets.clear();
    pendingBlasts.clear();
    animals.clear();
}

// (#5656) A joined player's hit on a surviving creature with a spec reaches its brain: hurtPending, the hitter's
// session, and one Hurt event. Before the fix Animals_HitNetEvent always took the plain-animal path.
TEST(AnimalLoot, HitNetEventAlertsBrainDrivenCreature) {
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    ASSERT_NE(Creature_Spec(species[thorn].id), nullptr);
    animals.clear();
    { Animal a; a.species = thorn; a.health = 1000.0f; a.netId = 8003; animals.push_back(a); }
    auto previous = gCreatureEvent;
    int hurts = 0;
    gCreatureEvent = [&](const std::string&, CreatureEvent e, uint64_t, Vector3, const std::string&) {
        if (e == CreatureEvent::Hurt) ++hurts;
    };
    DamageEvent e;
    e.amount = 1.0f;
    std::vector<std::pair<std::string, int>> drops;
    EXPECT_FALSE(Animals_HitNetEvent(8003, e, drops, true, nullptr, 9));
    ASSERT_EQ((int)animals.size(), 1);
    EXPECT_TRUE(animals[0].hurtPending);
    EXPECT_EQ(animals[0].hurtBy, kPlayerPercept | 9u);
    EXPECT_EQ(hurts, 1);
    gCreatureEvent = previous;
    gAnimalTargets.clear();
    pendingBlasts.clear();
    animals.clear();
}

// (#5656) A species without a spec keeps the old behaviour on a joined player's hit: no hurtPending, it flees.
TEST(AnimalLoot, HitNetEventPlainAnimalStillFlees) {
    LoadSpecies();
    const int wool = SpeciesIndex("woolback");
    ASSERT_GE(wool, 0);
    ASSERT_EQ(Creature_Spec(species[wool].id), nullptr);
    animals.clear();
    { Animal a; a.species = wool; a.health = 100.0f; a.netId = 8004; animals.push_back(a); }
    DamageEvent e;
    e.amount = 1.0f;
    std::vector<std::pair<std::string, int>> drops;
    EXPECT_FALSE(Animals_HitNetEvent(8004, e, drops, true, nullptr, 9));
    ASSERT_EQ((int)animals.size(), 1);
    EXPECT_FALSE(animals[0].hurtPending);
    EXPECT_EQ(animals[0].state, State::Flee);
    EXPECT_TRUE(animals[0].fleeFromPlayer);
    gAnimalTargets.clear();
    pendingBlasts.clear();
    animals.clear();
}

// (#3421) A kill shared by three joined players: the killer's roll as before, one of their own for the player over the
// share, none for the one under it.
TEST(AnimalLoot, ContributorsGetTheirOwnRoll) {
    LoadSpecies();
    const int sp = SpeciesIndex("cave_scavenger");
    ASSERT_GE(sp, 0);
    std::string err;
    ASSERT_TRUE(GearLoot_LoadText("source creature_t1 | chance 100 | weights 0 0 1 0 0 0\ncreature cave_scavenger | source creature_t1 | tier 1\npool 1 | weapon_sword bronze - -\n", err)) << err;
    animals.clear();
    const float hp = species[sp].health;
    { Animal a; a.species = sp; a.health = hp; a.netId = 8421; animals.push_back(a); }
    std::vector<std::pair<uint32_t, std::string>> got;
    gAnimalGearCredit = [&](uint32_t session, const InvSlot& g) { got.push_back({ session, g.data }); return true; };
    std::vector<std::pair<std::string, int>> drops;
    std::vector<InvSlot> gear;
    DamageEvent e;
    e.amount = 0.2f * hp;
    EXPECT_FALSE(Animals_HitNetEvent(8421, e, drops, true, nullptr, 5, 0, &gear));
    e.amount = 0.05f * hp;
    EXPECT_FALSE(Animals_HitNetEvent(8421, e, drops, true, nullptr, 6, 0, &gear));
    e.amount = hp;
    EXPECT_TRUE(Animals_HitNetEvent(8421, e, drops, true, nullptr, 9, 0, &gear));
    ASSERT_EQ(gear.size(), 1u);
    ASSERT_EQ(got.size(), 1u);
    EXPECT_EQ(got[0].first, 5u);
    EXPECT_EQ(got[0].second, GearLoot_Roll("creature_t1", 1, 1, "kill:8421", 5, LootOdds{ 0, worldDifficulty, 0 }).data);
    EXPECT_EQ(gear[0].data, GearLoot_Roll("creature_t1", 1, 1, "kill:8421", 9, LootOdds{ 0, worldDifficulty, 0 }).data);
    EXPECT_NE(got[0].second, gear[0].data);
    gAnimalGearCredit = nullptr;
    gAnimalTargets.clear();
    pendingBlasts.clear();
    animals.clear();
    GearLoot_Load();
}

// (#3421) Single player: several hits by the one player still give one gear roll.
TEST(AnimalLoot, SinglePlayerKillRollsOnce) {
    Combat_Reset();
    ASSERT_TRUE(itemDB.load("resources/data/items.txt", "resources/data/recipes.txt"));
    LoadSpecies();
    const int sp = SpeciesIndex("cave_scavenger");
    ASSERT_GE(sp, 0);
    std::string err;
    ASSERT_TRUE(GearLoot_LoadText("source creature_t1 | chance 100 | weights 0 0 1 0 0 0\ncreature cave_scavenger | source creature_t1 | tier 1\npool 1 | weapon_sword bronze - -\n", err)) << err;
    animals.clear();
    inventory.clear();
    const float hp = species[sp].health;
    { Animal a; a.species = sp; a.body = "earth"; a.health = hp; a.netId = 8422; animals.push_back(a); }
    EXPECT_FALSE(Animals_Hit(0, 0.5f * hp));
    EXPECT_TRUE(Animals_Hit(0, hp));
    EXPECT_EQ(inventory.countInstances("weapon_sword"), 1);
    animals.clear();
    inventory.clear();
    pendingBlasts.clear();
    Combat_Reset();
    GearLoot_Load();
}

// (#3474) A joined player's hit that fells a creature by effect credits the drops to their session.
TEST(AnimalLoot, EffectKillCreditsTheAttacker) {
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    ASSERT_TRUE(Elites_Load());
    animals.clear();
    {
        Animal a;
        a.species = thorn;
        a.health = 1.0f;
        a.netId = 8002;
        a.hitSession = 5;
        animals.push_back(a);
    }
    uint32_t gotSession = 0;
    uint64_t gotNetId = 0;
    gAnimalKillCredit = [&](uint32_t session, uint64_t netId, const std::vector<std::pair<std::string, int>>& drops, const std::vector<InvSlot>& gear) {
        gotSession = session; gotNetId = netId;
        return true;
    };
    KillBy(0, 5);
    EXPECT_EQ(gotSession, 5u);
    EXPECT_EQ(gotNetId, 8002u);
    EXPECT_EQ((int)animals.size(), 0);
    gAnimalKillCredit = nullptr;
    gAnimalSessionLevel = nullptr;
    gAnimalTargets.clear();
    pendingBlasts.clear();
    animals.clear();
}

// (#3474) A Volatile blast fells the neighbour: its drops go to the volatile's attacker (the hitSession it carried).
TEST(AnimalLoot, VolatileBlastCreditsTheAttacker) {
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    ASSERT_TRUE(Elites_Load());
    int volatileId = 0;
    for (int id = 1; id <= Elites_Count(); ++id) {
        const EliteMod* m = Elites_Mod(id);
        if (m && m->key == "volatile") { volatileId = id; break; }
    }
    ASSERT_GT(volatileId, 0);
    animals.clear();
    pendingBlasts.clear();
    {
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.pos = DVec3(10, 20, 30);
        a.health = 0.5f;
        a.netId = 8003;
        a.hitSession = 7;
        animals.push_back(a);
        Animal b;
        b.species = thorn;
        b.body = "earth";
        b.pos = DVec3(11, 20, 30);
        b.health = 0.001f;
        b.netId = 8004;
        animals.push_back(b);
        Animals_TestMakeElite(0, volatileId);
    }
    ASSERT_EQ((int)animals.size(), 2);
    uint32_t gotSession = 0;
    uint64_t gotNetId = 0;
    int gotCalls = 0;
    gAnimalKillCredit = [&](uint32_t session, uint64_t netId, const std::vector<std::pair<std::string, int>>& drops, const std::vector<InvSlot>& gear) {
        ++gotCalls; gotSession = session; gotNetId = netId;
        return true;
    };
    std::vector<std::pair<std::string, int>> drops;
    std::vector<InvSlot> gear;
    Kill(0, &drops, false, 7, 0, &gear);
    ResolveBlasts(nullptr, Vector3{});
    EXPECT_EQ(gotCalls, 1);
    EXPECT_EQ(gotSession, 7u);
    EXPECT_EQ(gotNetId, 8004u);
    EXPECT_EQ((int)animals.size(), 0);
    gAnimalKillCredit = nullptr;
    gAnimalSessionLevel = nullptr;
    gAnimalTargets.clear();
    pendingBlasts.clear();
    animals.clear();
}

// (#3515) The hitter left before the death settled: its loot lies in a pile owned by its name.
TEST(AnimalLoot, DepartedHitterMakesAPile) {
    Combat_Reset();
    ASSERT_TRUE(itemDB.load("resources/data/items.txt", "resources/data/recipes.txt")); // (#3515) the loot (raw_meat, hide) is dropped only for items that exist
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    ASSERT_TRUE(Elites_Load());
    animals.clear();
    {
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.pos = DVec3(10, 20, 30);
        a.health = 1.0f;
        a.netId = 8002;
        a.hitSession = 5;
        animals.push_back(a);
    }
    gAnimalKillCredit = [&](uint32_t session, uint64_t netId, const std::vector<std::pair<std::string, int>>& drops, const std::vector<InvSlot>& gear) { return false; };
    gAnimalSessionName = [](uint32_t session) { return std::string("unit-gone"); };
    KillBy(0, 5);
    EXPECT_EQ((int)animals.size(), 0);
    const std::vector<GraveInfo> list = Combat_GraveList();
    ASSERT_FALSE(list.empty());
    EXPECT_EQ(list[0].owner, "unit-gone");
    gAnimalKillCredit = nullptr;
    gAnimalSessionName = nullptr;
    gAnimalSessionLevel = nullptr;
    gAnimalTargets.clear();
    pendingBlasts.clear();
    animals.clear();
    Combat_Reset();
}

// (#3515) The departed hitter's name is unknown: the pile has no owner.
TEST(AnimalLoot, DepartedHitterUnknownNameMakesAnUnownedPile) {
    Combat_Reset();
    ASSERT_TRUE(itemDB.load("resources/data/items.txt", "resources/data/recipes.txt")); // (#3515) the loot (raw_meat, hide) is dropped only for items that exist
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    ASSERT_TRUE(Elites_Load());
    animals.clear();
    {
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.pos = DVec3(10, 20, 30);
        a.health = 1.0f;
        a.netId = 8002;
        a.hitSession = 5;
        animals.push_back(a);
    }
    gAnimalKillCredit = [&](uint32_t session, uint64_t netId, const std::vector<std::pair<std::string, int>>& drops, const std::vector<InvSlot>& gear) { return false; };
    gAnimalSessionName = nullptr;
    KillBy(0, 5);
    EXPECT_EQ((int)animals.size(), 0);
    const std::vector<GraveInfo> list = Combat_GraveList();
    ASSERT_FALSE(list.empty());
    EXPECT_EQ(list[0].owner, "");
    gAnimalKillCredit = nullptr;
    gAnimalSessionName = nullptr;
    gAnimalSessionLevel = nullptr;
    gAnimalTargets.clear();
    pendingBlasts.clear();
    animals.clear();
    Combat_Reset();
}

// (#3515) A dedicated server, no hitter: the loot lies where the animal fell; the credit hook is never asked.
TEST(AnimalLoot, DedicatedServerNoHitterMakesAPile) {
    Combat_Reset();
    ASSERT_TRUE(itemDB.load("resources/data/items.txt", "resources/data/recipes.txt")); // (#3515) the loot (raw_meat, hide) is dropped only for items that exist
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    ASSERT_TRUE(Elites_Load());
    animals.clear();
    {
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.pos = DVec3(10, 20, 30);
        a.health = 1.0f;
        a.netId = 8002;
        animals.push_back(a);
    }
    int gotCalls = 0;
    gAnimalKillCredit = [&](uint32_t session, uint64_t netId, const std::vector<std::pair<std::string, int>>& drops, const std::vector<InvSlot>& gear) { ++gotCalls; return true; };
    const bool wasHeadless = gHeadless;
    gHeadless = true;
    KillBy(0, 0);
    gHeadless = wasHeadless;
    EXPECT_EQ(gotCalls, 0);
    EXPECT_EQ((int)animals.size(), 0);
    EXPECT_FALSE(Combat_GraveList().empty());
    gAnimalKillCredit = nullptr;
    gAnimalSessionName = nullptr;
    gAnimalSessionLevel = nullptr;
    gAnimalTargets.clear();
    pendingBlasts.clear();
    animals.clear();
    Combat_Reset();
}

// (#3515) A listen server, no hitter: the host player gets the drops, no pile is left.
TEST(AnimalLoot, ListenServerNoHitterPaysTheHost) {
    AnimalInventoryGuard guard;
    inventory.clear();
    Combat_Reset();
    ASSERT_TRUE(itemDB.load("resources/data/items.txt", "resources/data/recipes.txt")); // (#3515) the loot (raw_meat, hide) is dropped only for items that exist
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    ASSERT_TRUE(Elites_Load());
    animals.clear();
    {
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.pos = DVec3(10, 20, 30);
        a.health = 1.0f;
        a.netId = 8002;
        animals.push_back(a);
    }
    const bool wasHeadless = gHeadless;
    gHeadless = false;
    KillBy(0, 0);
    gHeadless = wasHeadless;
    EXPECT_EQ((int)animals.size(), 0);
    EXPECT_TRUE(Combat_GraveList().empty());
    gAnimalKillCredit = nullptr;
    gAnimalSessionName = nullptr;
    gAnimalSessionLevel = nullptr;
    gAnimalTargets.clear();
    pendingBlasts.clear();
    animals.clear();
    Combat_Reset();
}

// (#3355) Armoured elite takes 30% less damage from any source.
TEST(AnimalElite, ArmouredTakesLess) {
    LoadSpecies();
    ASSERT_TRUE(Elites_Load());
    int armouredId = 0;
    for (int id = 1; id <= Elites_Count(); ++id) {
        const EliteMod* m = Elites_Mod(id);
        if (m && m->key == "armoured") { armouredId = id; break; }
    }
    ASSERT_GT(armouredId, 0);
    animals.clear();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    {
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.health = 45.0f;
        a.netId = 9001;
        animals.push_back(a);
        Animal b;
        b.species = thorn;
        b.body = "earth";
        b.health = 45.0f;
        b.netId = 9002;
        animals.push_back(b);
        Animals_TestMakeElite(1, armouredId);
    }
    ASSERT_EQ((int)animals.size(), 2);
    DamageEvent e;
    e.amount = 10.0f;
    e.type = DamageType::Slash;
    const float p = TypedAmount(animals[0], e);
    const float q = TypedAmount(animals[1], e);
    EXPECT_NEAR(q, 0.7f * p, 1e-4f);
    animals.clear();
}

// (#3475) A two-part hit on the armoured elite: armour once on the sum, the numbers share it by the parts' share.
TEST(AnimalElite, TwoPartHitChargesArmourOnce) {
    LoadSpecies();
    ASSERT_TRUE(Elites_Load());
    int armouredId = 0;
    for (int id = 1; id <= Elites_Count(); ++id) {
        const EliteMod* m = Elites_Mod(id);
        if (m && m->key == "armoured") { armouredId = id; break; }
    }
    ASSERT_GT(armouredId, 0);
    animals.clear();
    const int miner = SpeciesIndex("lost_miner");
    ASSERT_GE(miner, 0);
    {
        Animal a;
        a.species = miner;
        a.body = "earth";
        a.health = 80.0f;
        a.netId = 9101;
        animals.push_back(a);
        Animal b;
        b.species = miner;
        b.body = "earth";
        b.health = 80.0f;
        b.netId = 9102;
        animals.push_back(b);
        Animals_TestMakeElite(1, armouredId);
    }
    DamageEvent e;
    e.amount = 10.0f;
    e.type = DamageType::Slash;
    e.extraAmount = 4.0f;
    e.extraType = DamageType::Heat;
    const Resistances& rs = ResistOf(animals[0]);
    ASSERT_GT(rs.armour, 0.0f);
    const float expect = std::max(14.0f * 0.1f, 10.0f * (1.0f - rs.r[(int)DamageType::Slash]) + 4.0f * (1.0f - rs.r[(int)DamageType::Heat]) - rs.armour);
    const float p = TypedAmount(animals[0], e);
    const float q = TypedAmount(animals[1], e);
    EXPECT_NEAR(p, expect, 1e-3f);
    EXPECT_NEAR(q, 0.7f * p, 1e-3f);
    animals.clear();
}

// (#3355) Shielded elite's barrier takes damage first; a second hit at once meets the (now empty) barrier.
TEST(AnimalElite, ShieldedAbsorbsFirst) {
    LoadSpecies();
    ASSERT_TRUE(Elites_Load());
    int shieldedId = 0;
    for (int id = 1; id <= Elites_Count(); ++id) {
        const EliteMod* m = Elites_Mod(id);
        if (m && m->key == "shielded") { shieldedId = id; break; }
    }
    ASSERT_GT(shieldedId, 0);
    animals.clear();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    {
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.health = 45.0f;
        a.netId = 9001;
        animals.push_back(a);
        Animal b;
        b.species = thorn;
        b.body = "earth";
        b.health = 45.0f;
        b.netId = 9002;
        animals.push_back(b);
        Animals_TestMakeElite(1, shieldedId);
    }
    ASSERT_EQ((int)animals.size(), 2);
    DamageEvent e;
    e.amount = 100.0f;
    e.type = DamageType::Slash;
    const float p = TypedAmount(animals[0], e);
    const float q = TypedAmount(animals[1], e);
    // The barrier is 0.40 x 45 = 18 HP, so it stops 18 of the hit: p - q is that 18.
    EXPECT_NEAR(p - q, 0.4f * 45.0f, 1e-3f);
    // A second hit at once meets the barrier empty (its regen delay has not run): nothing more is stopped, so it lands
    // for what the plain animal's second hit does (both are staggered by the first).
    const float p2 = TypedAmount(animals[0], e);
    const float q2 = TypedAmount(animals[1], e);
    EXPECT_NEAR(q2, p2, 1e-3f);
    animals.clear();
}

// (#3355 PR B) A Volatile death blasts only within its radius: the near neighbour is hurt and burns, the far one untouched.
TEST(AnimalElite, VolatileBlastsNeighbours) {
    LoadSpecies();
    ASSERT_TRUE(Elites_Load());
    int volatileId = 0;
    for (int id = 1; id <= Elites_Count(); ++id) {
        const EliteMod* m = Elites_Mod(id);
        if (m && m->key == "volatile") { volatileId = id; break; }
    }
    ASSERT_GT(volatileId, 0);
    animals.clear();
    pendingBlasts.clear();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    for (uint64_t id : { (uint64_t)9101, (uint64_t)9102, (uint64_t)9103 }) {
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.health = 45.0f;
        a.netId = id;
        animals.push_back(a);
    }
    animals[0].pos = DVec3(10, 20, 30);
    animals[1].pos = animals[0].pos + DVec3(2, 0, 0); // 2 m from it
    animals[2].pos = animals[0].pos + DVec3(5, 0, 0); // 5 m: beyond the 3.5 m blast
    Animals_TestMakeElite(0, volatileId);
    std::vector<std::pair<std::string, int>> drops;
    std::vector<InvSlot> gear;
    Kill(0, &drops, false, 0, 0, &gear);
    ASSERT_EQ((int)pendingBlasts.size(), 1);
    ASSERT_EQ((int)animals.size(), 2);
    EXPECT_EQ(animals[0].netId, 9102u); // the survivors, in order
    EXPECT_EQ(animals[1].netId, 9103u);
    EXPECT_EQ(ApplyBlastToAnimals(pendingBlasts[0]), 1);
    EXPECT_LT(animals[0].health, 45.0f);
    EXPECT_GE(animals[0].status.burn, 4.0f);
    EXPECT_FLOAT_EQ(animals[1].health, 45.0f);
    animals.clear();
    pendingBlasts.clear();
}

// (#3355 PR C) The name tag's shield bar fraction, for the tag's own rules.
TEST(AnimalElite, ShieldTagFraction) {
    LoadSpecies();
    ASSERT_TRUE(Elites_Load());
    int shieldedId = 0, armouredId = 0;
    for (int id = 1; id <= Elites_Count(); ++id) {
        const EliteMod* m = Elites_Mod(id);
        if (m && m->key == "shielded" && !shieldedId) shieldedId = id;
        if (m && m->key == "armoured" && !armouredId) armouredId = id;
    }
    ASSERT_GT(shieldedId, 0);
    ASSERT_GT(armouredId, 0);
    animals.clear();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    {
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.health = 45.0f;
        a.netId = 9201;
        animals.push_back(a);
        Animal b;
        b.species = thorn;
        b.body = "earth";
        b.health = 45.0f;
        b.netId = 9202;
        animals.push_back(b);
        Animals_TestMakeElite(0, shieldedId);
        Animals_TestMakeElite(1, armouredId);
    }
    ASSERT_EQ((int)animals.size(), 2);
    animals[0].shieldHp = -1.0f; // the barrier whole: the bar is full
    EXPECT_FLOAT_EQ(EliteShieldFull(animals[0]), 1.0f);
    animals[0].shieldHp = 9.0f; // half of 0.40 x 45 = 18
    EXPECT_NEAR(EliteShieldFull(animals[0]), 9.0f / (0.4f * 45.0f), 1e-4f);
    animals[1].shieldHp = 9.0f; // not Shielded: no bar at all
    EXPECT_FLOAT_EQ(EliteShieldFull(animals[1]), 2.0f);
    animals.clear();
}

// (#3355 PR C) The tell's colour and shade helpers.
TEST(AnimalElite, TellColourAndShade) {
    ASSERT_TRUE(Elites_Load());
    int venomous = 0;
    for (int id = 1; id <= Elites_Count(); ++id) {
        const EliteMod* m = Elites_Mod(id);
        if (m && m->key == "venomous") venomous = id;
    }
    ASSERT_GT(venomous, 0);
    const EliteMod* vm = Elites_Mod(venomous);
    ASSERT_EQ(vm->r, 120); ASSERT_EQ(vm->g, 220); ASSERT_EQ(vm->b, 60);
    Animal a; a.elite = 0;
    Color c0 = EliteTell(a);
    EXPECT_EQ(c0.r, 255); EXPECT_EQ(c0.g, 255); EXPECT_EQ(c0.b, 255); EXPECT_EQ(c0.a, 255);
    a.elite = (uint8_t)venomous;
    Color c1 = EliteTell(a);
    EXPECT_EQ(c1.r, 120); EXPECT_EQ(c1.g, 220); EXPECT_EQ(c1.b, 60); EXPECT_EQ(c1.a, 255);
    Color mixed = EliteShadeToward(Color{ 100, 100, 100, 255 }, Color{ 200, 0, 0, 255 });
    EXPECT_NEAR(mixed.r, 135, 1); EXPECT_NEAR(mixed.g, 65, 1); EXPECT_NEAR(mixed.b, 65, 1); EXPECT_EQ(mixed.a, 255);
    EXPECT_FLOAT_EQ(ElitePulse(0.0f), 0.5f);
    EXPECT_NEAR(ElitePulse(PI / 6.0f), 1.0f, 1e-3f);
}

// (#1017) The sentinel eye's ramp: the mode's telegraph colour at rest, white-hot when the shot is charged.
TEST(AnimalTelegraph, EyeRampGoesFromThePaletteColourToWhite) {
    const Color rest = SentinelEye_Colour(0.0f);
    EXPECT_EQ(rest.r, 255);
    EXPECT_EQ(rest.g, UiRoles().telegraph.g);
    EXPECT_EQ(rest.b, UiRoles().telegraph.b);
    const Color hot = SentinelEye_Colour(1.0f);
    EXPECT_EQ(hot.g, 255);
    EXPECT_EQ(hot.b, 255);
    UiPalette_Set(ColorVision::RedGreen);
    const Color rg = SentinelEye_Colour(0.0f);
    EXPECT_EQ(rg.g, 94); EXPECT_EQ(rg.b, 0); // the vermillion telegraph
    UiPalette_Set(ColorVision::Normal);
    EXPECT_EQ(SentinelEye_Colour(-1.0f).g, rest.g); // clamped: no further back
    EXPECT_EQ(SentinelEye_Colour(-1.0f).b, rest.b);
    EXPECT_EQ(SentinelEye_Colour(2.0f).g, hot.g); // clamped: no further charged
    EXPECT_EQ(SentinelEye_Colour(2.0f).b, hot.b);
}

// (#3555) A thief killed locally gives its stolen slot back whole.
TEST(AnimalThief, LocalKillKeepsTheRecordAndHeat) {
    AnimalInventoryGuard guard;
    Combat_Reset();
    ASSERT_TRUE(itemDB.load("resources/data/items.txt", "resources/data/recipes.txt"));
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    animals.clear();
    inventory.clear();
    {
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.pos = DVec3(10, 20, 30);
        a.health = 45.0f;
        a.netId = 9301;
        a.rng = 12345;
        InvSlot st; st.id = "stone"; st.centi = 100; st.heat = 0.5f; st.data = "unit-record-1";
        a.carried.push_back(st);
        animals.push_back(a);
    }
    Kill(0);
    const int cell = inventory.findInstance("stone", "unit-record-1");
    ASSERT_GE(cell, 0);
    EXPECT_EQ(inventory.grid()[cell].centi, 100);
    EXPECT_FLOAT_EQ(inventory.grid()[cell].heat, 0.5f);
    animals.clear();
    inventory.clear();
    Combat_Reset();
}

// (#3802) A thief killed locally gives stolen food back with the freshness it had, not a full shelf life.
TEST(AnimalThief, LocalKillKeepsStolenFoodsFreshness) {
    Combat_Reset();
    ASSERT_TRUE(itemDB.load("resources/data/items.txt", "resources/data/recipes.txt"));
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    animals.clear();
    inventory.clear();
    {
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.pos = DVec3(10, 20, 30);
        a.health = 45.0f;
        a.netId = 9304;
        a.rng = 12345;
        InvSlot st{ "berries", 300 };
        st.freshLeft = 4000;
        a.carried.push_back(st);
        animals.push_back(a);
    }
    Kill(0);
    double amount = 0.0;
    for (const InvSlot& s : inventory.grid())
        if (s.id == "berries") { amount += s.amount(); EXPECT_EQ(s.freshLeft, 4000); }
    EXPECT_DOUBLE_EQ(amount, 3.0);
    animals.clear();
    inventory.clear();
    Combat_Reset();
}

// (#3666) A player's kill gives research insight: the local player's to their team, a joined player's through the host's hook.
TEST(AnimalInsight, APlayersKillGivesResearchInsight) {
    Combat_Reset(); Research_Reset();
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    animals.clear();
    auto put = [&](bool mine) {
        Animal a;
        a.species = thorn; a.body = "earth"; a.pos = DVec3(10, 20, 30); a.netId = 9400; a.hitLocal = mine;
        animals.push_back(a);
    };
    const double want = Creature_Tier(species[thorn].id, species[thorn].health) * kInsightPerKillTier;
    const int team = ResearchTab_Team();
    put(false); Kill(0);
    EXPECT_DOUBLE_EQ(Research_Team(team).insight, 0.0) << "nobody hit it: no insight";
    put(true); Kill(0);
    EXPECT_DOUBLE_EQ(Research_Team(team).insight, want) << "nothing queued: it waits in the pool";
    uint32_t got = 0;
    gAnimalKillInsight = [&](uint32_t session, int) { got = session; };
    std::vector<std::pair<std::string, int>> drops;
    put(false); Kill(0, &drops, false, 7);
    EXPECT_EQ(got, 7u);
    EXPECT_DOUBLE_EQ(Research_Team(team).insight, want) << "a joined player's kill is not the host player's";
    gAnimalKillInsight = nullptr;
    animals.clear(); inventory.clear(); Research_Reset(); Combat_Reset();
}

// (#3770) A joined player's credited kill fires the milestone hook with species and hostile; a toGround kill never does.
TEST(AnimalKillMilestone, KillCreditsSpeciesAndAny) {
    Combat_Reset(); Research_Reset();
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    animals.clear();
    auto put = [&] {
        Animal a; a.species = thorn; a.body = "earth"; a.pos = DVec3(10, 20, 30); a.netId = 9500;
        animals.push_back(a);
    };
    uint32_t gotSession = 0; std::string gotSpecies; bool gotHostile = false; int fired = 0;
    gAnimalKillMilestone = [&](uint32_t session, const std::string& species, bool hostile) { gotSession = session; gotSpecies = species; gotHostile = hostile; ++fired; };
    std::vector<std::pair<std::string, int>> drops;
    put(); Kill(0, &drops, false, 7);
    EXPECT_EQ(fired, 1); EXPECT_EQ(gotSession, 7u); EXPECT_EQ(gotSpecies, "thornback"); EXPECT_TRUE(gotHostile);
    put(); Kill(0, nullptr, true);
    EXPECT_EQ(fired, 1) << "a toGround kill is never credited";
    gAnimalKillMilestone = nullptr;
    animals.clear(); inventory.clear(); Research_Reset(); Combat_Reset();
}

// (#5529) A blast's kill by a joined player is theirs: insight and drops, none to the host's player.
TEST(AnimalInsight, AJoinedPlayersBlastKillIsNotTheHosts) {
    Combat_Reset(); Research_Reset();
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    animals.clear();
    { Animal a; a.species = thorn; a.body = "earth"; a.pos = DVec3(10, 20, 30); a.netId = 9410; a.health = 1.0f; animals.push_back(a); }
    uint32_t insight = 0, credit = 0;
    gAnimalKillInsight = [&](uint32_t session, int) { insight = session; };
    gAnimalKillCredit = [&](uint32_t session, uint64_t, const std::vector<std::pair<std::string, int>>&, const std::vector<InvSlot>&) { credit = session; return true; };
    DamageEvent e; e.amount = 1000.0f; e.kind = DamageKind::Other;
    EXPECT_TRUE(Animals_HitBySession(0, e, 7));
    EXPECT_EQ(insight, 7u);
    EXPECT_EQ(credit, 7u);
    EXPECT_DOUBLE_EQ(Research_Team(ResearchTab_Team()).insight, 0.0);
    gAnimalKillInsight = nullptr; gAnimalKillCredit = nullptr;
    gAnimalTargets.clear(); pendingBlasts.clear();
    animals.clear(); inventory.clear(); Research_Reset(); Combat_Reset();
}

// (#3555) A thief killed locally with a full inventory: the record never merges into a plain stack (as the gear above,
// it would lie on the ground; with no player body here it is simply not added, and the grid keeps what it had).
TEST(AnimalThief, FullInventoryKeepsThePlainStackWhole) {
    AnimalInventoryGuard guard;
    Combat_Reset();
    ASSERT_TRUE(itemDB.load("resources/data/items.txt", "resources/data/recipes.txt"));
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    animals.clear();
    inventory.clear();
    for (InvSlot& s : inventory.grid()) { s.id = "stone"; s.centi = 50; } // every cell holds half a stone: no free cell
    {
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.pos = DVec3(10, 20, 30);
        a.health = 45.0f;
        a.netId = 9302;
        a.rng = 12345;
        InvSlot st; st.id = "stone"; st.centi = 100; st.data = "unit-record-2";
        a.carried.push_back(st);
        animals.push_back(a);
    }
    Kill(0);
    int changed = 0;
    for (const InvSlot& s : inventory.grid()) if (s.centi != 50) ++changed;
    EXPECT_EQ(changed, 0) << "the stolen unit merged into a plain stack";
    EXPECT_EQ(inventory.findInstance("stone", "unit-record-2"), -1);
    animals.clear();
    inventory.clear();
    Combat_Reset();
}

// (#5294) A thief killed locally with a full inventory: its plain stolen stack stays in the world as a pile.
TEST(AnimalThief, FullInventoryLeavesPlainLootInAPile) {
    AnimalInventoryGuard guard;
    Combat_Reset();
    ASSERT_TRUE(itemDB.load("resources/data/items.txt", "resources/data/recipes.txt"));
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    animals.clear();
    inventory.clear();
    for (InvSlot& s : inventory.grid()) { s.id = "stone"; s.centi = 100; s.data = "unit-filler"; } // nothing merges, nothing is free
    Animal a;
    a.species = thorn;
    a.body = "earth";
    a.pos = DVec3(10, 20, 30);
    a.health = 45.0f;
    a.netId = 9305;
    a.rng = 12345;
    a.carried.push_back(InvSlot{ "stone", 300 });
    animals.push_back(a);
    Kill(0);
    std::vector<InvSlot> pile;
    ASSERT_TRUE(Combat_TakePileNear("earth", Vector3{ 10, 20, 30 }, 1.0f, pile));
    int64_t stone = 0;
    for (const InvSlot& s : pile) if (s.id == "stone") stone += s.centi;
    EXPECT_EQ(stone, 300);
    animals.clear();
    inventory.clear();
    Combat_Reset();
}

// (#5294) A local kill with a full inventory: the species' own loot stays in the world as a pile too.
TEST(AnimalKill, FullInventoryLeavesSpeciesLootInAPile) {
    Combat_Reset();
    ASSERT_TRUE(itemDB.load("resources/data/items.txt", "resources/data/recipes.txt"));
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    animals.clear();
    inventory.clear();
    for (InvSlot& s : inventory.grid()) { s.id = "stone"; s.centi = 100; s.data = "unit-filler"; } // nothing merges, nothing is free
    Animal a;
    a.species = thorn;
    a.body = "earth";
    a.pos = DVec3(10, 20, 30);
    a.netId = 9306;
    a.rng = 12345;
    animals.push_back(a);
    Kill(0);
    std::vector<InvSlot> pile;
    ASSERT_TRUE(Combat_TakePileNear("earth", Vector3{ 10, 20, 30 }, 1.0f, pile));
    bool meat = false, hide = false;
    for (const InvSlot& s : pile) { meat |= s.id == "raw_meat"; hide |= s.id == "hide"; }
    EXPECT_TRUE(meat);
    EXPECT_TRUE(hide);
    animals.clear();
    inventory.clear();
    Combat_Reset();
}

// (#3555) A server's kill: the thief's record rides to the gear list whole; the drops never carry a record-less copy.
TEST(AnimalThief, ServerKillCarriesTheRecordToGear) {
    Combat_Reset();
    ASSERT_TRUE(itemDB.load("resources/data/items.txt", "resources/data/recipes.txt"));
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    animals.clear();
    inventory.clear();
    const auto makeThief = [& thorn] { // setup of LocalKillKeepsTheRecordAndHeat, netId 9303
        Animal a;
        a.species = thorn;
        a.body = "earth";
        a.pos = DVec3(10, 20, 30);
        a.health = 45.0f;
        a.netId = 9303;
        a.rng = 12345;
        InvSlot st; st.id = "stone"; st.centi = 100; st.data = "unit-record-3";
        a.carried.push_back(st);
        animals.push_back(a);
    };
    makeThief();
    std::vector<std::pair<std::string, int>> drops; // the species drops (raw_meat, hide) land here too
    std::vector<InvSlot> gear;
    Kill(0, &drops, false, 0, 0, &gear);
    bool inGear = false;
    for (const InvSlot& g : gear) if (g.id == "stone" && g.data == "unit-record-3") inGear = true;
    EXPECT_TRUE(inGear) << "the record must come back whole in the gear list";
    for (const auto& d : drops) EXPECT_NE(d.first, "stone") << "a record-less copy in the drops";
    makeThief(); // (#5637) plain goods ride to the gear list too: a player's pickup rules filter the drops only
    animals.back().carried = { InvSlot{ "stone", 300 } };
    gear.clear(); drops.clear();
    Kill(0, &drops, false, 0, 0, &gear);
    int64_t returned = 0;
    for (const InvSlot& g : gear) if (g.id == "stone") returned += g.centi;
    EXPECT_EQ(returned, 300);
    for (const auto& d : drops) EXPECT_NE(d.first, "stone");
    makeThief(); // a second thief: the same kill with no gear list
    std::vector<std::pair<std::string, int>> drops2;
    Kill(0, &drops2, false, 0, 0, nullptr); // no gear list: the record lies where the thief fell
    for (const auto& d : drops2) EXPECT_NE(d.first, "stone");
    animals.clear();
    inventory.clear();
    Combat_Reset();
}
TEST(AnimalMind, EngagedIsATargetOrCombat) { // (#3689)
    Animal a;
    a.lastDecideAt = 0.0; // decided once
    EXPECT_FALSE(Mind_Engaged(a)) << "idle, no target, decided: not engaged";
    a.brain.target = kPlayerPercept;
    EXPECT_TRUE(Mind_Engaged(a)) << "has a target: engaged";
    a.brain.target = 0;
    a.brain.mood = Mood::Attack;
    EXPECT_TRUE(Mind_Engaged(a)) << "attacking: engaged";
    a.brain.mood = Mood::Idle;
    a.hurtPending = true;
    EXPECT_TRUE(Mind_Engaged(a)) << "hurt since last update: engaged";
    a.hurtPending = false;
    a.lastDecideAt = -1.0; // never decided
    EXPECT_TRUE(Mind_Engaged(a)) << "never decided: engaged";
}
TEST(Creatures, MindPriceCountsOnlyDecidingMinds) { // (#5278) many creatures reusing their decision don't raise it
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    ASSERT_NE(Creature_Spec("thornback"), nullptr);
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.clear();
    auto* body = new Planetoid("price", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 100.0f);
    body->field = std::make_shared<PlanetField>(7u, 100.0f, false);
    world.objects.push_back(std::unique_ptr<Object>(body));
    const bool savedSpawns = naturalSpawns, savedThreats = threatsOn;
    naturalSpawns = threatsOn = false;
    const auto savedCentres = gInterestCentres;
    gInterestCentres = { { body->id, Vector3{ 0.0f, 101.0f, 0.0f } } };
    animals.clear();
    for (int k = 0; k < 20; ++k) {
        Animal a; a.species = thorn; a.body = "price"; a.pos = DVec3(k, 101.0, 0.0); a.health = 45.0f; a.netId = 9500 + k;
        a.lastDecideAt = 0.0; a.settleIn = 1e9f; // decided once (not engaged); no ground probe
        animals.push_back(a);
    }
    static double ticks; // every reading is 1 ms after the last: each timed decision costs exactly 1 ms
    ticks = 0.0;
    gMindClockMs = [] { return ticks += 1.0; };
    gMindMeanMs = 50.0; // a stall: one mind per update
    const long long reused0 = gAiReused;
    Animals_Update(world, 1.0f / 60.0f, 1.0f / 60.0f, false);
    EXPECT_EQ(gAiReused - reused0, 19);
    EXPECT_DOUBLE_EQ(gMindMeanMs, 1.0);
    const long long reused1 = gAiReused;
    Animals_Update(world, 1.0f / 60.0f, 1.0f / 60.0f, false);
    EXPECT_EQ(gAiReused - reused1, 18) << "the plan recovers: the budget pays for two again";
    gMindClockMs = SteadyMs;
    gMindMeanMs = 0.0;
    gInterestCentres = savedCentres;
    naturalSpawns = savedSpawns; threatsOn = savedThreats;
    animals.clear();
    world.objects.clear();
}
TEST(Creatures, MindTurnsReachDistantCreatures) { // (#5278) one mind a frame, far creatures on every 4th update
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    ASSERT_NE(Creature_Spec("thornback"), nullptr);
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.clear();
    auto* body = new Planetoid("turns", DVec3(0.0, 0.0, 0.0), { 0, 0, 0 }, 1.0f, 7u, 100.0f);
    body->field = std::make_shared<PlanetField>(7u, 100.0f, false);
    world.objects.push_back(std::unique_ptr<Object>(body));
    const bool savedSpawns = naturalSpawns, savedThreats = threatsOn;
    naturalSpawns = threatsOn = false;
    const auto savedCentres = gInterestCentres;
    gInterestCentres = { { body->id, Vector3{ 0.0f, 101.0f, 0.0f } } };
    static double ticks; // every timed decision costs 50 ms: one mind per update
    ticks = 0.0;
    gMindClockMs = [] { return ticks += 50.0; };
    // Creatures 0 and 1 are `near` or far, the other 10 the opposite; the first `fighting` are hit before every update.
    auto run = [&](bool firstFar, bool restFar, int fighting) {
        animals.clear();
        for (int k = 0; k < 12; ++k) {
            const bool far = k < fighting ? firstFar : restFar;
            Animal a; a.species = thorn; a.body = "turns"; a.pos = DVec3(k, far ? 201.0 : 101.0, 0.0); a.health = 45.0f; a.netId = 9600 + k;
            a.lastDecideAt = 0.0; a.settleIn = 1e9f;
            animals.push_back(a);
        }
        gMindMeanMs = 50.0; gMindIdleCredit = 0.0;
        for (int f = 0; f < 400; ++f) {
            for (int k = 0; k < fighting; ++k) animals[k].hurtPending = true;
            Animals_Update(world, 1.0f / 60.0f, 1.0f / 60.0f, false);
        }
        EXPECT_EQ(animals.size(), 12u);
        for (size_t k = 0; k < animals.size(); ++k) EXPECT_GT(animals[k].lastDecideAt, 0.0) << "mind " << k;
    };
    run(false, true, 2); // a near fight, far idle creatures
    run(true, false, 1); // one far fighter, near idle creatures
    gMindClockMs = SteadyMs;
    gMindMeanMs = 0.0; gMindIdleCredit = 0.0;
    gInterestCentres = savedCentres;
    naturalSpawns = savedSpawns; threatsOn = savedThreats;
    animals.clear();
    world.objects.clear();
}
// (#3776 slice 1) The settler row of animals.txt: a species of its own, and calm (not wild, so it never bolts at 25 m).
TEST(AnimalSettler, TheSettlerRowLoads) {
    LoadSpecies();
    const int i = SpeciesIndex("settler");
    ASSERT_GE(i, 0);
    EXPECT_FALSE(species[i].wild);
    EXPECT_FALSE(species[i].hostile);
}
TEST(AnimalsSwingCue, ClientSwingCuesLocallySoloStaysSilent) { // (#3916)
    EXPECT_TRUE(SwingCueIsClientPredicted(true));
    EXPECT_FALSE(SwingCueIsClientPredicted(false));
}
// (#4024) The three narrations below read as captions or not at all: no toast, and the caption is on the list.
TEST(AnimalNarration, FeedingTheWrongFoodIsACaptionNotAToast) {
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    animals.clear();
    inventory.clear();
    Animal a;
    a.species = thorn;
    a.body = "earth";
    a.pos = DVec3(10, 20, 30);
    a.netId = 7001;
    animals.push_back(a);
    const SubtitleLevel lvl = Subtitles_Level();
    Subtitles_SetLevel(SubtitleLevel::All);
    const int t0 = GameUI_TestToastCount();
    EXPECT_FALSE(Animals_Feed(0));
    EXPECT_EQ(GameUI_TestToastCount(), t0);
    std::string expected = "The " + species[thorn].name + " eats ";
    for (const std::string& f : species[thorn].diet) expected += (expected.size() > std::string("The " + species[thorn].name + " eats ").size() ? " or " : "") + f;
    float ang = 0.0f;
    bool dir = false;
    EXPECT_TRUE(Subtitles_DebugLine(expected, &ang, &dir));
    Subtitles_SetLevel(lvl);
    animals.clear();
    inventory.clear();
}

TEST(AnimalNarration, AShotThatHitsIsACaptionNotAToast) {
    ProjHit h;
    h.authoritative = true;
    h.what = ProjEvent::Player;
    h.session = 0;
    h.kind = ProjKind::Dart;
    h.damage = 5.0f;
    h.owner = 7;
    h.body = 0;
    h.from = DVec3(1, 2, 3);
    const float hp = LocalSession().survival.health;
    const SubtitleLevel lvl = Subtitles_Level();
    Subtitles_SetLevel(SubtitleLevel::All);
    const int t0 = GameUI_TestToastCount();
    CreatureShotEvent(h);
    EXPECT_EQ(GameUI_TestToastCount(), t0);
    float ang = 0.0f;
    bool dir = false;
    EXPECT_TRUE(Subtitles_DebugLine("A dart hits you!", &ang, &dir));
    LocalSession().survival.health = hp;
    Subtitles_SetLevel(lvl);
}

TEST(AnimalNarration, AKillIsNotANarratedToast) {
    AnimalInventoryGuard guard;
    LoadSpecies();
    const int thorn = SpeciesIndex("thornback");
    ASSERT_GE(thorn, 0);
    animals.clear();
    inventory.clear();
    Animal a;
    a.species = thorn;
    a.body = "earth";
    a.pos = DVec3(10, 20, 30);
    a.netId = 7002;
    animals.push_back(a);
    const int t0 = GameUI_TestToastCount();
    Kill(0);
    EXPECT_EQ(GameUI_TestToastCount(), t0);
    EXPECT_TRUE(animals.empty());
    animals.clear();
}

TEST(AnimalPath, WrappersForwardToTheSearch) { // (#3776)
    auto field = std::make_shared<PlanetField>(91u, 60.0f, false);
    field->setSandbox(); // flat ground at 110 m
    Planetoid body("pathwrap", DVec3{0,0,0}, Vector3{0,0,0}, 1.0f, 91u, 60.0f);
    body.field = field;
    const int before = Animals_PathPlanCount();
    Animals_PathBegin(body, *field, Vector3{0,110,0}, Vector3{10,110,0}, 1.8f, 0.5f, 0.5f, -1, 0);
    std::vector<Vector3> route;
    bool done = false;
    for (int k = 0; k < 600 && !done; ++k) done = Animals_PathStep(route, k);
    EXPECT_TRUE(done);
    EXPECT_EQ(Animals_PathPlanCount(), before + 1);
    EXPECT_FALSE(route.empty()); // 10 m route found on flat ground
}

TEST(AnimalsStaticLook, EnvSwitchFreezesUpdate) { // (#4268)
    auto setV = [](const char* v) {
#ifdef _WIN32
        _putenv_s("RAYLIBGAME_ANIMALS", v); // an empty value removes it
#else
        setenv("RAYLIBGAME_ANIMALS", v, 1);
#endif
    };
    setV("0"); EXPECT_TRUE(AnimalsFrozen());
    setV("1"); EXPECT_FALSE(AnimalsFrozen());
    setV("");  EXPECT_FALSE(AnimalsFrozen()); // empty = unset = default
#ifndef _WIN32
    unsetenv("RAYLIBGAME_ANIMALS"); EXPECT_FALSE(AnimalsFrozen());
#endif
}

// (#3758) The last hit's damage defaults to -1 (none recorded) and round-trips an assignment.
TEST(DealtDamage, FieldDefaultsToZero) {
    SurvivalState sv;
    EXPECT_FLOAT_EQ(sv.lastDealtDamage, -1.0f);
    sv.lastDealtDamage = 12.5f;
    EXPECT_FLOAT_EQ(sv.lastDealtDamage, 12.5f);
}

// (#3361) Husbandry: only a feed of an unfed animal and a ready product pay; perks shorten the wait and add product.
TEST(AnimalHusbandry, PaysOncePerFeedAndProductAndAppliesPerks) {
    AnimalInventoryGuard guard;
    LoadSpecies();
    int k = -1;
    for (size_t i = 0; i < species.size(); ++i) if (species[i].product == "wool" && !species[i].diet.empty()) k = (int)i;
    ASSERT_GE(k, 0);
    animals.clear();
    inventory.clear();
    Animal a;
    a.species = k;
    a.body = "earth";
    a.netId = 7003;
    a.lastBred = WorldTime(); // it has just had young
    animals.push_back(a);
    const std::string food = species[k].diet[0];
    Inventory inv;
    inv.add(food, 3);
    inv.add(species[k].productTool, 1);
    std::string why;
    std::map<std::string, double> before;
    const char* ev = nullptr;
    const auto stat = [](const char* name) { return std::string(name) == "breed_speed" ? 2.0f : std::string(name) == "animal_yield" ? 2.0f : 1.0f; };
    ASSERT_TRUE(Animals_UseNet(7003, 1, inv, why, before, stat, &ev));
    EXPECT_STREQ(ev, "animal_feed");
    const double shortened = animals[0].lastBred;
    EXPECT_NEAR(shortened, WorldTime() - 150.0, 1.0) << "half the wait is gone";
    ASSERT_TRUE(Animals_UseNet(7003, 1, inv, why, before, stat, &ev));
    EXPECT_EQ(ev, nullptr) << "a fed animal pays nothing again";
    EXPECT_EQ(animals[0].lastBred, shortened) << "and the wait is not cut twice";
    ASSERT_TRUE(Animals_UseNet(7003, 2, inv, why, before, stat, &ev));
    EXPECT_STREQ(ev, "animal_product");
    EXPECT_EQ(inv.count("wool"), 4);
    EXPECT_FALSE(Animals_UseNet(7003, 2, inv, why, before, stat, &ev));
    EXPECT_EQ(ev, nullptr);

    // The local player's feed pays through the skill event, once.
    std::vector<std::string> events;
    const auto old = gSkillEvent;
    gSkillEvent = [&](const char* e, double, Vector3) { events.push_back(e); };
    animals[0].fed = false;
    inventory.add(food, 2);
    EXPECT_TRUE(Animals_Feed(0));
    EXPECT_TRUE(Animals_Feed(0));
    gSkillEvent = old;
    EXPECT_EQ(events, std::vector<std::string>{ "animal_feed" });
    animals.clear();
    inventory.clear();
}
TEST(AnimalGround, S0AnswerDecidesWaterBlocking) { // (#6269) S0's depth decides where it answers; else the generated branch
    s0spot::Sample deep; deep.underwater = true; deep.surfM = 5.0f; deep.bedM = 1.0f;
    EXPECT_TRUE(GroundWaterBlocked(true, deep, false)) << "S0 deep blocks even when generated says open";
    s0spot::Sample shallow; shallow.underwater = true; shallow.surfM = 1.2f; shallow.bedM = 1.0f;
    EXPECT_FALSE(GroundWaterBlocked(true, shallow, true)) << "S0 shallow (0.2 m) allows even when generated says blocked";
    s0spot::Sample dry; dry.underwater = false; dry.surfM = NAN; dry.bedM = 0.0f;
    EXPECT_FALSE(GroundWaterBlocked(true, dry, true)) << "S0 dry (NaN surface) allows even when generated says blocked";
    s0spot::Sample aboveSurf; aboveSurf.underwater = false; aboveSurf.surfM = 3.5f; aboveSurf.bedM = 1.0f;
    EXPECT_TRUE(GroundWaterBlocked(true, aboveSurf, false)) << "S0 depth 2.5 m blocks even when probe is above its surface (underwater=false)";
    s0spot::Sample edge; edge.underwater = true; edge.surfM = 1.3f; edge.bedM = 1.0f;
    EXPECT_FALSE(GroundWaterBlocked(true, edge, true)) << "depth exactly 0.3 m is not deeper than 0.3 m";
    EXPECT_TRUE(GroundWaterBlocked(false, deep, true)) << "no S0 answer: generated blocked decides";
    EXPECT_FALSE(GroundWaterBlocked(false, deep, false)) << "no S0 answer: generated open decides";
}

// (#3296) The live throw path leads a moving target: at hard difficulty (sigma 2 deg) the launch
// direction is far more than the error alone from the unled aim, and biased toward the motion.
TEST(Animals, ThrowAtLeadsMovingTarget) {
    const int savedDifficulty = worldDifficulty; worldDifficulty = 2;
    Planetoid body("aim_lead_test_body", DVec3{ 0, 0, 0 }, std::make_shared<EmptyField>(100.0f), 100.0f);
    body.surfaceGravity = 9.81f; // GravityScale is then 1.0 whatever home body exists
    const Vector3 from{ 0, 1.5f, 0 }, target{ 12.0f, 1.5f, 0 }, targetVel{ 0, 0, 6.0f }, up{ 0, 1, 0 };
    Vector3 unled;
    ASSERT_TRUE(Throw_Aim(from, target, up, 16.0f, 9.81f, unled));
    for (uint32_t seed = 1; seed <= 8; ++seed) {
        uint32_t rng = seed;
        ThrowAt(body.name, from, target, 1.0f, 1, false, 16.0f, false, targetVel, &rng);
        Animals_LastShot shot; Animals_LastShotInfo(&shot);
        ASSERT_TRUE(shot.valid && shot.led) << "seed " << seed;
        EXPECT_FLOAT_EQ(shot.speed, 16.0f);
        const float angDeg = acosf(std::clamp(Vector3DotProduct(Vector3Normalize(shot.vel), Vector3Normalize(unled)), -1.0f, 1.0f)) * (180.0f / PI);
        EXPECT_GT(angDeg, 8.0f) << "seed " << seed << ": lead should dwarf the 2 deg sigma";
        EXPECT_GT(Vector3DotProduct(Vector3Normalize(shot.vel), Vector3Normalize(targetVel)), 0.08f) << "seed " << seed << ": aimed ahead of the target";
    }
    worldDifficulty = savedDifficulty;
}
#endif
bool Animals_TestDrawnCentre(Scene& world, int i, Vector3& out) {
    if (i < 0 || i >= (int)animals.size()) return false;
    Planetoid* body = BodyNamed(world, animals[i].body);
    if (!body) return false;
    out = DrawnCentre(world, *body, animals[i]);
    return true;
}
// (#1216 tests) A training dummy: the animal held at `pos` (body-local, on the ground) facing `face` (body-local), at rest.
void Animals_TestSetHome(int i, Vector3 home) { if (i >= 0 && i < (int)animals.size()) { animals[i].home = home; animals[i].hasHome = true; } }
void Animals_TestPin(int i, Vector3 pos, Vector3 face) {
    if (i < 0 || i >= (int)animals.size()) return;
    Animal& a = animals[i];
    Vector3 east, north;
    TangentFrame(Vector3Normalize(pos), east, north);
    a.pos = a.prevPos = DVec3(pos);
    a.heading = a.prevHeading = atan2f(Vector3DotProduct(face, north), Vector3DotProduct(face, east));
    a.state = State::Rest; a.fleeTimer = 0.0f; a.path.clear();
}
void Animals_TestFlee(int i, Vector3 from, float seconds) {
    if (i < 0 || i >= (int)animals.size()) return;
    Animal& a = animals[i];
    a.fleeTimer = seconds; a.fleeFrom = from; a.fleeFromPlayer = false; a.state = State::Flee;
}
// (#3355 tests) makes animal `index` an elite of that modifier id (0: plain)
void Animals_TestMakeElite(int index, int modifierId) {
    if (index < 0 || index >= (int)animals.size()) return;
    animals[index].elite = (uint8_t)std::clamp(modifierId, 0, Elites_Count());
}
