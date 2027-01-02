#ifndef ANIMALS_H
#define ANIMALS_H

// Animals (plan 2, milestone 12): passive placeholder animals - coloured boxes with a head - from
// resources/data/animals.txt. Herds are placed from the world seed in 256 m tiles near the player
// (once seen, an animal is saved); only animals within 300 m are simulated.
//
// Behaviour: wander and graze, rest at night, flee when hit (wild ones also when the player comes
// close). They walk on the terrain surface, avoid water and steep ground, and treat build parts as
// walls, so a ring of blocks or beams is a pen. Look at one: I feeds it its food (it then follows
// you for 30 s - lead it into a pen; two fed adults near each other breed a young one that grows up
// over a day), O collects its product (wool with shears, milk with a bucket, eggs), LMB attacks
// (meat and hide when it falls).

#include "dvec3.h"
#include <cstdint>
#include <functional>
#include <map>
#include <cstdio>
#include <string>
#include <utility>
#include <vector>
#include <raylib.h>

class Scene;
class Planetoid;
class PlanetField;

void Animals_Update(Scene& world, float dt, float worldDt, bool inputEnabled);
void Animals_Draw3D(Scene& world);
void Animals_SubmitArt(Scene& world); // (#2452) species drawn by a .glb (models.txt "creature:<id>"): from Scene::onSubmitModels
int Animals_DrawnCount(); // tests (#2140): creatures past the distance and view culls in the last Animals_Draw3D
void Animals_DrawHUD();
struct PlayerInput;
void Animals_Aim(Scene& world, const PlayerInput& in); // this frame's aim and actions (after the camera is placed, before the terrain tool)
bool Animals_Aiming();                    // the crosshair is on an animal (the terrain tool holds off)
int Animals_AimedIndex();                 // the animal under the crosshair, -1 none (#1249: studying by looking)
std::pair<std::string, std::string> Animals_SpeciesOf(int index); // its species (id, display name); empty if none
int Animals_EliteOf(int index); // (#3355) the elite modifier id of animal `index` (0: plain or out of range)
float Animals_HealthOf(int index); // (#3477) health of animal `index` (0 out of range)
double Animals_XpPaidOf(int index); // (#3477) its Animal::xpPaid (0 out of range)
void Animals_SetXpPaid(int index, double paid); // (#3477) no-op out of range
bool Animals_SpeciesStats(const std::string& id, float& health, float& walk, float& run); // (#3093) a species row's health and walk/run speeds (m/s) from animals.txt; false when the species is unknown
// (#1216) Melee in phases (melee.h): a swing under way (the terrain tool holds off too), its pose for the held tool (phase:
// 1 wind-up, 2 hit window, 3 recovery; f its progress; charge 0..1 the heavy's extra pull; back: the chained light), the soft
// lock-on (the view eases toward it; 0 none), hits landed (tests).
bool Animals_MeleeBusy();
bool Animals_MeleePose(int& phase, float& f, float& charge, bool& back);
void Animals_LockOnView(Scene& world, float dt);
uint64_t Animals_LockOn();
bool Animals_LockOnWorld(Scene& world, DVec3& out); // (#1218) the locked creature's centre (world); false without a lock
int Animals_MeleeHits();
const struct MeleeState& Animals_Melee();
void Animals_TestSetHome(int index, Vector3 bodyLocal); // (#3690 tests) where a cave creature goes back to
void Animals_TestPin(int index, Vector3 bodyLocal, Vector3 faceLocal); // (#1216 tests) a dummy held in place
bool Animals_TestDrawnCentre(Scene& world, int index, Vector3& render);  // (#1712 tests) its centre where it is drawn this frame
void Animals_TestFlee(int index, Vector3 fromLocal, float seconds); // (#1850 tests) it flees a threat at a fixed point (not the player)
void Animals_TestMakeElite(int index, int modifierId); // (#3355 tests) makes animal `index` an elite of that modifier id (0: plain)
// (#1223) Cave creature spawning: spawned so far, the sites found in the last pass; spawn on the next update; forget the chunks.
bool Animals_Clinging(int index);  // (#1224 tests) on a cave ceiling
Vector3 Animals_ClingFloor(int index); // (#1224 tests) the floor under where it hangs (where it climbed from)
int Animals_LurkerDrops();         // (#1224 tests) ceiling drops that landed on a player
double Animals_Clock();            // (#1224 tests) the animals' sim clock (noise events are stamped with it)
float Animals_MenaceLevel(uint32_t session, double now); // (#3690 tests) the menace level for a session, with decay; 0.0f if unseen
// (#1225) Torches creatures carry (lights for the frame, after Events_AddLights); thrown projectiles and thefts (tests).
void Animals_AddLights(Scene& world);
// (#1343, #1364) Creature shots and events for clients: the host takes what happened since its last call; a client applies a
// message (the shots fly here too, the events reach gCreatureEvent).
struct MsgCreatureFx;
void Animals_TakeFx(MsgCreatureFx& out);
void Animals_ApplyFx(const MsgCreatureFx& m);
// (#1222) A host: a player's shot launched (its clients fly it too) and ended. Nothing elsewhere.
enum class ProjKind : uint16_t;
void Animals_FxShot(uint32_t id, uint64_t body, const DVec3& pos, Vector3 vel, ProjKind kind, uint64_t owner);
void Animals_FxEnded(uint32_t id);
struct Animals_LastShot { bool valid = false, led = false; Vector3 from{}, target{}, targetVel{}, vel{}; float speed = 0.0f; };
void Animals_LastShotInfo(Animals_LastShot* out); // (#3296 tests) snapshot of the last ThrowAt launch
int Animals_ProjectilesThrown();
int Animals_ProjectileHits();
int Animals_Thefts();
int Animals_ShieldBlocks();               // (#1227 tests) hits a front shield took
const char* Animals_MoodName(int index);  // (#1227 tests) its brain's mood ("sleep", "chase", ...)
int Animals_OozeSplits();                 // (#1226 tests) oozes cut in two
int Animals_Generation(int index);        // (#1226 tests) 0 whole, 1-2 split off
const std::string& Animals_Ore(int index); // (#1226 tests) an ooze's ore
bool Animals_Thrower(int index);
void Animals_TestSetGroup(int index, uint64_t group, bool thrower); // (#1225 tests) make a group by hand
int Animals_SquadBusy(uint64_t group); // (#3252 tests) the members of this group in an attack now (a thrower: throw wind-up; else wind-up through cooldown)
void Animals_TestProvokeAll(int part = 0, int parts = 1); // (#1649 tests) creatures hurt by the local player (every parts-th from part; default all): they turn on it and chase
float Animals_Heading(int index); // (#1717 tests) radians from east toward north in its local tangent frame
float Animals_StuckTime(int index); // (#3692 tests) s it has tried to move without progress (0 out of range; reset past 4 s)
void Animals_TestSetHeading(int index, float heading); // (#1717 tests) also its previous heading (no turn from the old one)
uint32_t Animals_TestHauntSession(int index); // tests: the haunt's session (UINT32_MAX out of range)
int Animals_CaveSpawned();
int Animals_CaveSites();
// (#1740, #1739) A cave spawn site is dark: no fire, lamp or carried light within 12 m, and the light grid 1 m over its floor
// at most SpawnTune::kDarkLevel (torches and lamps round corners and down tunnels). floor, up: body-local.
bool Animals_CaveSiteDark(const Planetoid& body, Vector3 floor, Vector3 up);
// (#1740) The light (0..1) a cave spawn site gets (SpawnSite::light): SpawnSite_Light with the grid's level 1 m over its floor.
float Animals_CaveSiteLight(const Planetoid& body, Vector3 floor, Vector3 up, bool nearMouth, float depth, bool openSky);
void Animals_CaveSpawnNow();
void Animals_ResetCaveSpawns();
void Animals_Reset();
void Animals_Save(FILE* f);
bool Animals_LoadLine(const char* tok, FILE* f);

// Tests.
int Animals_Count();
void Animals_PathStats(int& plans, int& found, double& avgMs, double& worstMs); // route planning (#253): counts and cost
// (#3776) The A* search of animals.cpp, exported for the settler schedule.
void Animals_PathBegin(const Planetoid& body, const PlanetField& pf, Vector3 from, Vector3 goal, float height, float reachUp, float reachDown, int owner, long long frame);
bool Animals_PathStep(std::vector<Vector3>& out, long long frame);
int Animals_PathPlanCount(); // searches started so far (tests)
int Animals_Frame();         // Animals_Update's counter: the `frame` of a search that shares the planner
bool Animals_PathBusy(long long frame); // a search is in flight and was stepped in the last 30 frames
bool Animals_PathHeldBy(const Planetoid& body, int owner); // the search in flight is still this owner's, on this body
void Animals_PathCancel(int owner);     // drop the search in flight if it is this owner's
uint64_t Animals_NetId(int index);                              // its stable id (netid.h, #317)
int Animals_SimulatedCount();                                   // simulated in the last update: near an interest centre (#318)
int Animals_SimulatedNear(const Planetoid& body, Vector3 local, float range); // of those, within range of a body-local point
int Animals_Spawn(Scene& world, Planetoid& body, const std::string& species, Vector3 bodyLocal, int count, bool young = false, float spread = 18.0f);
// (#2496) A haunting creature (the burden's shade): one `species` on the ground `dist` m from the local player. It minds only
// that player (no other player draws it) and is never saved. Returns its net id (0: no ground found round the player).
uint64_t Animals_SpawnHaunt(Scene& world, const std::string& species, float dist);
uint64_t Animals_SpawnHauntAt(Scene& world, Planetoid* body, const DVec3& worldPos, const std::string& species, float dist, uint32_t session = 0); // (#6995) near worldPos on body; 0: no ground
bool Animals_Despawn(uint64_t netId);           // gone at once, no drops or toast (the caller tells why); false: no such animal
float Animals_DistanceToPlayer(uint64_t netId); // m from the local player; -1: no such animal, or on another body
float Animals_DistanceTo(uint64_t netId, Planetoid* body, const DVec3& worldPos); // (#6995) m from worldPos on body; -1: no such animal, or on another body
// Every species as (id, display name), in animals.txt order: the Creative tab's spawner (#529).
std::vector<std::pair<std::string, std::string>> Animals_SpeciesList();
double Animals_BiteWindUp();            // s from a hostile's warning to its strike (#165)
int Animals_MovesPicked(int kind);      // (#3092 tests) picks so far per (int)MoveKind
int Animals_Nearest(Vector3 bodyLocal, float range);          // index or -1
Vector3 Animals_Position(int index);                           // body-local
// (#1221) The creature on `body` whose capsule (widened by `radius`) the segment a..b (body-local) passes through first, or
// -1; at: the point on the segment nearest it. A projectile's sub-step.
int Animals_SegmentHit(const std::string& body, Vector3 a, Vector3 b, float radius, Vector3* at = nullptr);
// (#1108, lag compensation, the combat design #1002) A server's hit check: the closest the animal came to `from` (body-local)
// in the last `window` seconds of sim time, its current place included. A joined player swings at where they saw it
// (a round trip and their interpolation behind); the rewind is capped (kHitRewind in the server: favour the attacker, a little).
float Animals_HitDistance(int index, Vector3 from, double window);
bool Animals_FrontHit(int index, Vector3 from); // (#3433) attacker at body-local 'from' is within the creature's front arc; false: no such animal
float Animals_RewindDistance(const std::vector<std::pair<double, Vector3>>& trail, Vector3 current, Vector3 from, double now, double window); // (the rule; tests)
bool Animals_Hit(int index, float damage);                     // true if it fell
// (#3340 diagnostics) on: log each hit on a hornhide (stderr and a kept list); the count is of Animals_Hit and Animals_HitNetEvent calls. No behaviour change.
void Animals_HitTrace(bool on);
int Animals_HitTraceCount();
const std::string& Animals_HitTraceLog();
// (#1215) A typed hit (damage.h): through the species' resistances, with its status effect; true if it fell. dealtOut: the damage.
Vector3 Animals_CentreOf(int index);                           // (#3391) body-local centre; (0,0,0): no such animal
bool Animals_Resists(int index, const struct DamageEvent& e);  // (#3391) the creature resists a component of the hit
bool Animals_HitEvent(int index, const struct DamageEvent& e, float* dealtOut = nullptr);
// (#5529) The same hit by `session` (0: the local player): a joined player's kill credits them, not the host's player.
bool Animals_HitBySession(int index, const struct DamageEvent& e, uint32_t session);
const struct StatusState* Animals_Status(int index);         // (#1215 tests) its status effects (nullptr: no such animal)
const struct PoiseState* Animals_Poise(int index);           // (#1217 tests) its poise and stagger (nullptr: no such animal)
bool Animals_StaggerNet(uint64_t netId, float seconds); // (#3433) the host staggers a creature by netId (a joined player's parry); false: no such animal
void Animals_BumpCaution(Scene& world, uint64_t netId, float seconds); // (#3799) a forbidden cast nearby: the creature's flee timer rises to at least `seconds`; no-op for an unknown netId (no new fields, no save change)
// (#2787, spell phase 6a) Mass and pushes (creaturephys.h). A push or pull spell passes Knock_Dv(impulse, Animals_MassOf(id)).
float Animals_MassOf(uint64_t netId); // kg at its age; -1: no such animal
bool Animals_PhysicsOf(uint64_t netId, struct CreaturePhysics& out); // its mass and counter-magic data; false: no such animal
// Adds dv (body-local m/s) to its velocity: it slides, flies and falls, doing nothing else until at rest. Host or solo only
// (false on a client, and for no such animal).
bool Animals_Impulse(uint64_t netId, Vector3 dv);
int Animals_FactionOf(uint64_t netId);          // (#3799) its faction's index in Factions(); -1: no such animal or none
float Animals_FleeTimerOf(uint64_t netId); // (#3799 tests) its flee timer in s; -1: no such animal
bool Animals_Feed(int index);                                  // with the player's food for it
int Animals_YoungCount();
double Animals_LastUpdateMs();
const std::string& Animals_Body(int index);                   // the body's name
bool Animals_Wild(int index);
bool Animals_Hostile(int index);
bool Animals_IsFeed(const std::string& item);                   // some animal eats it
void Animals_SetThreats(bool on);
void Animals_SetNaturalSpawns(bool on); // herds placed around the player as it moves (tests turn it off to measure their own animals)
void Animals_RefreshNow();                                     // tests: rescan campfires, allow a night spawn, recheck pens
int Animals_NightCount();                              // hostile behaviour and night spawns (bench runs: off)
int Animals_PennedCount();                                   // near the player, last checked (every 2 s)

// #334 multiplayer. The server runs the animals (around every player: interest centres, #318) and sends each client the
// ones near it; a client (gAnimalsReplicated) decides nothing - no AI, no spawns - and eases each copy toward the state it
// last heard, dropping any not heard of for 3 s. A client's swing at an animal is a request (gAnimalHitRequest); the server
// checks it, applies the damage, and credits the drops to that player.
inline bool gAnimalsReplicated = false;
inline std::function<void(uint64_t netId, int flags, const std::string& item, const std::string& data)> gAnimalHitRequest; // flags (#1509): 1 heavy, 2 from behind; item + data (#3472): the held copy as its record
// A client's feed (action 1) and take-the-product (2: shear, milk, eggs) go to the server too (slice 2).
inline std::function<void(uint64_t netId, int action)> gAnimalUseRequest;
// The server's other players, for the animals to mind (slice 2): flee, follow their food, hunt, bite. The host lists them each
// frame; a bite on one goes to gAnimalDamageRemote (its client applies it: shield and health are its own until #337).
struct AnimalTarget { uint64_t body = 0; Vector3 local{}; uint32_t session = 0; bool vulnerable = true; std::string held; };
inline std::vector<AnimalTarget> gAnimalTargets;
struct DamageEvent;
class Inventory;
struct InvSlot; // (#3474) the kill credit's gear list, by const reference only
struct RemoteHit { bool known = false, parried = false, dodged = false, blocked = false; float dealt = 0.0f; }; // (#3290) what the server's copy of the player made of a bite (known=false: the host could not tell)
inline std::function<RemoteHit(uint32_t session, const DamageEvent& e)> gAnimalDamageRemote; // (#3685) known=false also for a hit held for a parry
// (#3907) A host: a creature's strike at a joined player missed (from `source`, world space): its client captions it.
inline std::function<void(uint32_t session, uint64_t creature, const DVec3& source)> gAnimalMissRemote;
// (#3907) The caption of a creature's shot that reached a player (shot: 1 stone, 2 spear, 3 dart), the host's and a joined client's.
const char* Animals_ShotCaption(uint8_t shot, bool parried, bool dodged, bool blocked);
void Animals_NoteRemoteStrike(uint64_t netId, const RemoteHit& rh, float raw); // (#3685) a held creatureStrike's outcome: bite memory, Vampiric leech
// (#3474) A host: a creature fell to an effect (burn, bleed, poison, a blast) of a joined player's hit: its drops go to that session.
inline std::function<bool(uint32_t session, uint64_t netId, const std::vector<std::pair<std::string, int>>& drops, const std::vector<InvSlot>& gear)> gAnimalKillCredit;
// (#3421) A host: a joined player's own gear roll as a contributor to a kill (no drops, no quest count); false: they left.
inline std::function<bool(uint32_t session, const InvSlot& gear)> gAnimalGearCredit;
inline std::function<int(uint32_t session)> gAnimalSessionLevel; // that player's combat level (the gear roll's odds)
inline std::function<void(uint32_t session, int tier)> gAnimalKillInsight; // (#3666) a joined player's kill: research insight for their team
inline std::function<void(uint32_t session, const std::string& species, bool hostile)> gAnimalKillMilestone; // (#3770) a joined player's credited kill
inline std::function<std::string(uint32_t session)> gAnimalSessionName; // (#3515) a joined player's name, "" if unknown (a pile's owner)
// Feed (its food from `inv`) or take its product (into `inv`; the tool must be in `inv`) for a remote player; false with why.
bool Animals_UseNet(uint64_t netId, int action, Inventory& inv, std::string& why, std::map<std::string, double>& before, // before: the items it may change, as they were
                   const std::function<float(const char*)>& stat = nullptr, const char** xpEvent = nullptr); // (#3361) that player's perks; the XP event earned
struct AnimalNet {
    uint64_t netId = 0; uint8_t species = 0; uint64_t body = 0; // the body's NetId
    Vector3 pos{}; float heading = 0.0f;                         // body-local, radians
    uint8_t state = 0; float health = 0.0f, age = 1.0f;
    uint8_t flags = 0;                                           // 1 hostile, 2 angry, 4 winding up a bite
};
void Animals_CollectNet(Scene& world, std::vector<AnimalNet>& out);                       // the server: every animal now
void Animals_ApplyNet(const std::vector<AnimalNet>& in, const std::vector<uint64_t>& removed); // a client: states heard, and removals
int Animals_FindNet(uint64_t netId);                                                      // index, -1 none
bool Animals_HitNet(uint64_t netId, float damage, std::vector<std::pair<std::string, int>>& drops); // the server; true if it fell (drops filled)
// (#1509) The same with a typed hit (resistances, poise, its status effect, as a local hit); raw: e.amount as it is (the old path).
bool Animals_HitNetEvent(uint64_t netId, const struct DamageEvent& e, std::vector<std::pair<std::string, int>>& drops, bool raw = false, float* dealtOut = nullptr, uint32_t player = 0, int combatLevel = 0, std::vector<struct InvSlot>* gear = nullptr);

#endif
