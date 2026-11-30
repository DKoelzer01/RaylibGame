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

#include "dvec3.h"
#include <raylib.h>
#include <cstdint>
#include <functional>

class Scene;

enum class ProjKind : uint8_t { Stone, Spear, Dart };            // (the look and the damage type; data-driven kinds come with #1221 PR 2)
enum class ProjEvent : uint8_t { Terrain, Player, Expire };      // (Part and Creature hits come with the player's weapons)
enum class ProjNext : uint8_t { Stop, Continue };

constexpr float kProjSubstep = 0.25f;   // m: one terrain lattice cell (decisions.md)
constexpr int kProjMaxSubsteps = 8;     // a tick (so 120 m/s at 60 Hz before steps grow past a cell)
constexpr float kProjPlayerRadius = 0.45f, kProjPlayerHeight = 1.7f; // m: the capsule a shot hits a player in
constexpr double kProjLife = 6.0;       // s

struct ProjSpawn {
    uint64_t body = 0;        // the body's NetId
    DVec3 pos;                // body-local
    Vector3 vel{};            // body-local m/s
    ProjKind kind = ProjKind::Stone;
    uint64_t owner = 0;       // who shot it (an animal's net id): credit, and it never hits its own kind (creatures don't hit creatures)
    float damage = 0.0f;
    uint32_t id = 0;          // 0: a new id is given; a client passes the server's
    uint8_t listener = 0;     // whose rules apply to its events (0: creature shots)
    bool authoritative = true; // false: a client's copy (no hit tests; it ends by Projectiles_End or its lifetime)
};

struct ProjHit {
    uint32_t id = 0;
    ProjEvent what = ProjEvent::Expire;
    uint64_t body = 0;
    DVec3 pos, from;          // where it was when it hit, and a little back along its flight (where a hit "came from")
    Vector3 vel{};
    ProjKind kind = ProjKind::Stone;
    uint64_t owner = 0;
    float damage = 0.0f;
    uint32_t session = 0;     // a player hit: 0 the local player, else a remote session
    bool authoritative = true;
};

// Starts a shot; returns its id.
uint32_t Projectiles_Spawn(const ProjSpawn& s);
// Ends a shot at once (a client told by the server). No event.
void Projectiles_End(uint32_t id);
// A listener's rules: called for each event of its shots (main thread). Expire and Terrain always end the shot.
void Projectiles_SetListener(uint8_t listener, std::function<ProjNext(const ProjHit&)> fn);
void Projectiles_Step(Scene& world, float dt); // the sim step (main thread)
void Projectiles_Draw(Scene& world);
void Projectiles_Reset();
int Projectiles_Count();

// The integration (pure, tests): advances pos and vel by dt under `g` along -up in sub-steps; `solid(a, b)` says whether
// the sub-step from a to b ends in something solid. Returns true at the first solid sub-step (pos is where it stopped);
// prev: the start of that sub-step.
bool Proj_Integrate(DVec3& pos, Vector3& vel, Vector3 up, float g, float dt, const std::function<bool(const DVec3& a, const DVec3& b)>& solid, DVec3* prev = nullptr);
