#pragma once

// The projectile core (#1221 Combat 7, #1222 Combat 8, #2578 spells; design: #1221 issuecomment-7267592844). One module flies
// every shot: creature throws and darts now; player weapons, server-resolved shots and spell carriers next. Positions are
// body-local doubles (a float is ~4 mm coarse 60 km out), never render space. A step is cut into sub-steps of at most
// kProjSubstep m so a fast shot cannot pass through a thin wall between two samples. Gravity is the body's own (9.81 m/s^2
// tuned on Terra, scaled by Fluid::GravityScale).
//
// Authority: hits are tested only on the side that owns the shot (Offline or Host: `authoritative`); a client's copies fly for
// looks and end when the server says (Projectiles_End). What a hit does is the listener's business: the core reports the
// event and the listener answers whether the shot goes on.

#include "damage.h"
#include "dvec3.h"
#include <raylib.h>
#include <cstdint>
#include <functional>
#include <string>

class Scene;

// A kind is a row of resources/data/projectiles.txt (#1221 PR 2). The first three rows are the creature shots, in this order
// (their net messages send 0, 1, 2); other rows are found by name (Proj_KindNamed).
enum class ProjKind : uint16_t { Stone, Spear, Dart };
enum class ProjEvent : uint8_t { Terrain, Part, Creature, Player, Expire };
enum class ProjNext : uint8_t { Stop, Continue, Bounce }; // Bounce: a Terrain or Part hit reflects the shot off the surface while ProjSpawn::bounces > 0 (else it stops)

constexpr float kProjSubstep = 0.25f;   // m: one terrain lattice cell (decisions.md)
constexpr int kProjMaxSubsteps = 8;     // a tick (so 120 m/s at 60 Hz before steps grow past a cell)
constexpr float kProjPlayerRadius = 0.45f, kProjPlayerHeight = 1.7f; // m: the capsule a shot hits a player in
constexpr uint8_t kProjHitsPlayers = 1, kProjHitsCreatures = 2; // ProjSpawn::targets

// Arrow (#2620): models.txt "proj:arrow", else a thin shaft. Bolt (#2711, spell bolts): an unlit core in the row's colour
// with an additive halo, and a light (Projectiles_AddLights).
enum class ProjLook : uint8_t { Stone, Spear, Dart, Arrow, Bolt };
struct ProjKindSpec {
    std::string id;
    float gravity = 1.0f;     // x the body's pull
    float drag = 0.0f;        // 1/s: the speed lost per second, as a share (an arrow ~0.02)
    float radius = 0.0f;      // m: added to a target's capsule (and the shot's own size against parts)
    float life = 6.0f;        // s in flight before it expires
    float speed = 16.0f;      // m/s off the hand (or the string) at full draw
    DamageType type = DamageType::Blunt;
    float damage = 0.0f;      // a hit's damage (0: the thrower says, e.g. a thrown weapon's own)
    float knockback = 2.0f;   // m/s
    std::string recover;      // what lands where it stops: an item id, "self" (the thrown item itself), "" none
    float breakChance = 0.0f; // 0..1: the chance it breaks instead of landing
    ProjLook look = ProjLook::Stone;
    Color color{ 120, 115, 105, 255 };
};
const ProjKindSpec& Proj_Kind(ProjKind k);    // an unknown kind: the first row
bool Proj_KindNamed(const std::string& id, ProjKind& out);
int Proj_KindCount();
// Whether shot `id` of `kind` breaks where it stops instead of landing (a roll from its id: the same on every run).
bool Proj_Breaks(uint32_t id, ProjKind kind, float recoverBonus = 0.0f); // (#3433) breaks when Roll(id) < max(0, breakChance - recoverBonus)
// One projectiles.txt line (tests); false with a reason.
bool Proj_ParseKind(const std::string& line, ProjKindSpec& out, std::string* error = nullptr);

struct ProjSpawn {
    uint64_t body = 0;        // the body's NetId
    DVec3 pos;                // body-local
    Vector3 vel{};            // body-local m/s
    ProjKind kind = ProjKind::Stone;
    uint64_t owner = 0;       // who shot it (an animal's net id, or the player's percept id): credit
    float damage = 0.0f;
    uint32_t id = 0;          // 0: a new id is given; a client passes the server's
    uint8_t listener = 0;     // whose rules apply to its events (0: creature shots, 2: the player's weapons)
    uint8_t targets = kProjHitsPlayers; // what it can hit besides terrain and parts (creatures don't hit creatures; no friendly fire)
    bool authoritative = true; // false: a client's copy (no hit tests; it ends by Projectiles_End or its lifetime)
    // (#2711) A player it never hits: its caster (ProjHit::session numbering: 0 the local player, else a remote session;
    // 0xFFFFFFFF: none). A spell bolt leaves from the eye, inside its caster's capsule.
    uint32_t skipSession = 0xFFFFFFFFu;
    // (#2899) A spell's `pierce` and `flat`: creatures it may fly through (a listener answers Continue to a creature hit, and
    // each one used up counts one off), and the share of the row's gravity it feels (0: it flies straight).
    uint8_t pierce = 0;
    float gravityScale = 1.0f;
    // (#2786) surface hits it may bounce off (a listener answers Bounce; each one counts one off)
    uint8_t bounces = 0;
    // (#2786) the caller's own tag (a spell's plan node), returned in ProjHit::tag
    uint32_t tag = 0;
    // (#3386) A launcher copy's added elemental damage (add_heat, add_cold, add_energy): flat points on top of `damage`,
    // resisted on their own type. 0: none.
    float addedAmount = 0.0f;
    DamageType addedType = DamageType::Heat;
    float critChance = 0.0f, critBonus = 0.0f; // (#3356) the launcher copy's crit stats, rolled when the shot hits
    float recoverBonus = 0.0f; // (#3433) added to the chance this shot is recovered (the shooter's recover perk); 0: the kind row's own
    std::string launcher; // (#3359) the held launcher item that fired it ("": none); the ranged skill's key
    std::string item, itemData; // what was thrown (a recoverable kind lands as this; data: a composed weapon's record)
};

struct ProjHit {
    uint32_t id = 0;
    ProjEvent what = ProjEvent::Expire;
    uint64_t body = 0;
    DVec3 pos, from;          // where it was when it hit, and a little back along its flight (where a hit "came from")
    DVec3 rest;               // where a recoverable shot lies (the last free point before the hit)
    Vector3 vel{};
    ProjKind kind = ProjKind::Stone;
    uint64_t owner = 0;
    float damage = 0.0f;
    uint32_t session = 0;     // a player hit: 0 the local player, else a remote session
    int creature = -1;        // a creature hit: its index (Animals_HitEvent)
    uint8_t pierceLeft = 0;   // (#2899) creatures it may still pass through, this one not counted
    // (#2786) bounces it still has, this one not counted
    uint8_t bouncesLeft = 0;
    // (#2786) body-local unit surface normal of a Terrain or Part hit (zero otherwise)
    Vector3 normal{};
    // (#2786) ProjSpawn::tag
    uint32_t tag = 0;
    // (#3386) ProjSpawn::addedAmount / addedType
    float addedAmount = 0.0f;
    DamageType addedType = DamageType::Heat;
    float critChance = 0.0f, critBonus = 0.0f; // (#3356) the launcher copy's crit stats, rolled when the shot hits
    float recoverBonus = 0.0f; // (#3433) added to the chance this shot is recovered (the shooter's recover perk); 0: the kind row's own
    std::string launcher; // (#3359) the held launcher item that fired it ("": none); the ranged skill's key
    bool authoritative = true;
    std::string item, itemData;
};

// Starts a shot; returns its id.
uint32_t Projectiles_Spawn(const ProjSpawn& s);
// Ends a shot at once (a client told by the server). No event.
void Projectiles_End(uint32_t id);
// A listener's rules: called for each event of its shots (main thread). Expire ends the shot; Terrain and Part end it unless it bounces.
void Projectiles_SetListener(uint8_t listener, std::function<ProjNext(const ProjHit&)> fn);
void Projectiles_Step(Scene& world, float dt); // the sim step (main thread)
void Projectiles_Draw(Scene& world);
// (#2711) A point light at each bolt-look shot near the camera, in its row's colour, into world.localLights (each frame,
// after the list is refilled).
void Projectiles_AddLights(Scene& world);
int Projectiles_TrailsDrawn(); // (#2770, tests) bolt trails drawn in the last Projectiles_Draw (spellfx.txt `trail` rows)
// (#2620) From Scene::onSubmitModels (artsubmit.cpp), before Projectiles_Draw: arrow-look shots by the "proj:arrow" model,
// turned along their flight. Projectiles_Draw draws them as code only while the model is missing.
void Projectiles_SubmitArt(Scene& world);
int Projectiles_ArtDrawn(); // (tests) arrows the model drew in the last submit
void Projectiles_Reset();
int Projectiles_Count();
// (#2767, spell carriers) Where shot `id` is now (body-local); false: no such shot (it ended, or its body unloaded).
bool Projectiles_Where(uint32_t id, DVec3& pos);
// (#2900, `seek`) The body shot `id` flies on (its net id, 0: no such shot) and its velocity; and a new velocity for it (its
// clients' copies fly on from here, as after a bounce).
uint64_t Projectiles_BodyOf(uint32_t id, Vector3* vel = nullptr);
bool Projectiles_Steer(uint32_t id, Vector3 vel);
int Projectiles_Events(ProjEvent what); // authoritative events of that kind so far (tests)

// The integration (pure, tests): advances pos and vel by dt under `g` along -up in sub-steps; `solid(a, b)` says whether
// the sub-step from a to b ends in something solid. Returns true at the first solid sub-step (pos is where it stopped);
// prev: the start of that sub-step.
// drag: 1/s (each sub-step keeps 1 - drag x h of its speed).
bool Proj_Integrate(DVec3& pos, Vector3& vel, Vector3 up, float g, float dt, const std::function<bool(const DVec3& a, const DVec3& b)>& solid, DVec3* prev = nullptr, float drag = 0.0f);
// (#2918) The points of a flight, one every stepS seconds, from pos/vel, for the aim preview. g: gravity in m/s^2 along -up (up = the body-local position normalised, as Projectiles_Step), drag as ProjKindSpec::drag. Stops after lifeS seconds, at maxPoints, or on the first solid hit (the last free point is then the final entry and *hit is set). Returns the points written to out (out[0] is the start).
int Proj_PreviewPath(DVec3 pos, Vector3 vel, float g, float drag, float lifeS, float stepS, const std::function<bool(const DVec3&, const DVec3&)>& solid, DVec3* out, int maxPoints, bool* hit = nullptr);
// (#2918) The flight a shot would fly, for the aim preview: its row's gravity, drag and life, the ground and the parts (not creatures). out/maxPoints/hit as Proj_PreviewPath; 0 when the shot's body is unknown.
int Proj_PreviewShot(const ProjSpawn& s, DVec3* out, int maxPoints, bool* hit = nullptr);
// (#2786) The velocity reflected off a surface with unit normal n (unchanged when it already moves away from it).
Vector3 Proj_Reflect(Vector3 vel, Vector3 n);
// (#2786) A density field's outward unit normal at `at` (central differences, step h m; density >= the iso level is solid,
// so the normal is minus the gradient); `fallback` when the gradient is under 1e-6.
Vector3 Proj_DensityNormal(const std::function<float(Vector3)>& density, Vector3 at, float h, Vector3 fallback);
