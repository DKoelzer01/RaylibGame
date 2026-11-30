#include "projectiles.h"

#include "animals.h"     // gAnimalTargets (remote players), gAnimalsReplicated
#include "fluid.h"       // Fluid::GravityScale: the body's pull over Terra's
#include "instancebatch.h"
#include "melee.h"       // Melee_SegmentDistance
#include "player.h"
#include "survival.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"

#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <vector>

namespace {
struct Proj {
    ProjSpawn s;
    double born = 0.0;
};
std::vector<Proj> shots;
std::map<uint8_t, std::function<ProjNext(const ProjHit&)>> listeners;
double gClock = 0.0;     // s of steps (the lifetime runs on it)
uint32_t nextId = 1;

ProjNext Tell(const Proj& p, ProjEvent what, const DVec3& pos, const DVec3& from, uint32_t session = 0) {
    auto it = listeners.find(p.s.listener);
    if (it == listeners.end() || !it->second) return ProjNext::Stop;
    ProjHit h;
    h.id = p.s.id; h.what = what; h.body = p.s.body; h.pos = pos; h.from = from; h.vel = p.s.vel; h.kind = p.s.kind;
    h.owner = p.s.owner; h.damage = p.s.damage; h.session = session; h.authoritative = p.s.authoritative;
    return it->second(h);
}
}

bool Proj_Integrate(DVec3& pos, Vector3& vel, Vector3 up, float g, float dt, const std::function<bool(const DVec3&, const DVec3&)>& solid, DVec3* prev) {
    if (dt <= 0.0f) return false;
    const float travel = Vector3Length(vel) * dt;
    const int n = std::clamp((int)std::ceil(travel / kProjSubstep), 1, kProjMaxSubsteps);
    const float h = dt / (float)n;
    for (int i = 0; i < n; ++i) {
        const DVec3 a = pos;
        vel = Vector3Add(vel, Vector3Scale(up, -g * h));
        pos = pos + Vector3Scale(vel, h);
        if (solid(a, pos)) { if (prev) *prev = a; return true; }
    }
    if (prev) *prev = pos;
    return false;
}

uint32_t Projectiles_Spawn(const ProjSpawn& s) {
    Proj p;
    p.s = s;
    if (!p.s.id) p.s.id = nextId++;
    p.born = gClock;
    shots.push_back(p);
    return p.s.id;
}

void Projectiles_End(uint32_t id) {
    for (size_t k = 0; k < shots.size(); ++k)
        if (shots[k].s.id == id) { shots[k] = shots.back(); shots.pop_back(); return; }
}

void Projectiles_SetListener(uint8_t listener, std::function<ProjNext(const ProjHit&)> fn) { listeners[listener] = std::move(fn); }
void Projectiles_Reset() { shots.clear(); }
int Projectiles_Count() { return (int)shots.size(); }

void Projectiles_Step(Scene& world, float dt) {
    (void)world;
    if (dt <= 0.0f) return;
    gClock += dt;
    if (shots.empty()) return;
    Planetoid* here = player.nearest;
    const DVec3 feet = here ? here->toLocalD(player.position) : DVec3{};
    const bool localVulnerable = here && !survival.dead && !player.flyMode && !gAnimalsReplicated;
    for (size_t k = 0; k < shots.size();) {
        Proj& p = shots[k];
        Planetoid* body = Planetoid::findNet(p.s.body);
        bool gone = !body;
        if (!gone && gClock - p.born > kProjLife) { Tell(p, ProjEvent::Expire, p.s.pos, p.s.pos); gone = true; }
        if (!gone) {
            const Vector3 up = Vector3Normalize(p.s.pos.toFloat());
            const float g = 9.81f * Fluid::GravityScale(*body);
            DVec3 hitPos;
            ProjEvent what = ProjEvent::Terrain;
            uint32_t session = 0;
            // Each sub-step: the ground, then (on the owning side) the players: the local one from the feet up, the remote
            // ones as the animals see them.
            auto solid = [&](const DVec3& a, const DVec3& b) {
                if (body->densityAt(b.toFloat()) >= ISO_LEVEL) { what = ProjEvent::Terrain; hitPos = b; return true; }
                if (!p.s.authoritative) return false;
                const Vector3 af = a.toFloat(), bf = b.toFloat();
                if (localVulnerable && here == body) {
                    const Vector3 f = feet.toFloat(), pu = Vector3Normalize(f);
                    if (Melee_SegmentDistance(af, bf, f, Vector3Add(f, Vector3Scale(pu, kProjPlayerHeight))) < kProjPlayerRadius) {
                        what = ProjEvent::Player; session = 0; hitPos = b; return true;
                    }
                }
                for (const AnimalTarget& t : gAnimalTargets) {
                    if (t.body != p.s.body || !t.vulnerable) continue;
                    const Vector3 tu = Vector3Normalize(t.local);
                    if (Melee_SegmentDistance(af, bf, t.local, Vector3Add(t.local, Vector3Scale(tu, kProjPlayerHeight))) >= kProjPlayerRadius) continue;
                    what = ProjEvent::Player; session = t.session; hitPos = b; return true;
                }
                return false;
            };
            DVec3 prev;
            if (Proj_Integrate(p.s.pos, p.s.vel, up, g, dt, solid, &prev)) {
                // Where it came from: 2 m back along its flight (the shield and parry checks face it).
                const DVec3 from = hitPos - DVec3(Vector3Scale(Vector3Normalize(p.s.vel), 2.0f));
                if (what == ProjEvent::Terrain || Tell(p, what, hitPos, from, session) == ProjNext::Stop) {
                    if (what == ProjEvent::Terrain) Tell(p, what, hitPos, from);
                    gone = true;
                }
            }
        }
        if (gone) { shots[k] = shots.back(); shots.pop_back(); }
        else ++k;
    }
}

void Projectiles_Draw(Scene& world) {
    for (const Proj& p : shots) {
        Planetoid* body = Planetoid::findNet(p.s.body);
        if (!body) continue;
        const Vector3 w = body->toWorld(p.s.pos.toFloat());
        if (Vector3Distance(w, world.camera.position) > 120.0f) continue;
        const Vector3 d = Vector3Normalize(body->dirToWorld(p.s.vel));
        switch (p.s.kind) {
            case ProjKind::Dart: // (#1228) a glowing bolt along its flight
                for (int s = 0; s < 3; ++s) IB_Cube(Vector3Add(w, Vector3Scale(d, -0.12f * s)), { 0.05f, 0.05f, 0.05f }, s == 0 ? Color{ 255, 120, 80, 255 } : Color{ 160, 160, 170, 255 });
                break;
            case ProjKind::Spear:
                for (int s = -2; s <= 2; ++s) IB_Cube(Vector3Add(w, Vector3Scale(d, 0.3f * s)), { 0.05f, 0.05f, 0.05f }, s == 2 ? Color{ 90, 90, 95, 255 } : Color{ 120, 90, 60, 255 });
                break;
            case ProjKind::Stone: IB_Cube(w, { 0.16f, 0.14f, 0.16f }, Color{ 120, 115, 105, 255 }); break;
        }
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1221): the step does not tunnel, and it is the same every time ----
#include <gtest/gtest.h>

namespace {
    // A 0.3 m wall across +x at x = 10.1 .. 10.4 (a shot along +x from 0).
    bool Wall(const DVec3&, const DVec3& b) { return b.x >= 10.1 && b.x <= 10.4; }
}

TEST(Projectiles, AFastShotDoesNotTunnelThroughAThinWall) {
    // 30 m/s at 60 Hz moves 0.5 m a step: whole steps sample x = 10.0 and 10.5 and miss the wall. Sub-steps of 0.25 m see it.
    DVec3 pos{ 0, 0, 0 };
    Vector3 vel{ 30.0f, 0, 0 };
    bool hit = false;
    for (int i = 0; i < 60 && !hit; ++i) hit = Proj_Integrate(pos, vel, { 0, 1, 0 }, 0.0f, 1.0f / 60.0f, Wall);
    EXPECT_TRUE(hit);
    EXPECT_GE(pos.x, 10.1);
    EXPECT_LE(pos.x, 10.4);
}

TEST(Projectiles, TheArcFollowsGravityAndIsTheSameEveryRun) {
    auto fly = [] {
        DVec3 pos{ 0, 0, 0 };
        Vector3 vel{ 10.0f, 10.0f, 0 };
        for (int i = 0; i < 120; ++i) Proj_Integrate(pos, vel, { 0, 1, 0 }, 9.81f, 1.0f / 60.0f, [](const DVec3&, const DVec3&) { return false; });
        return pos;
    };
    const DVec3 a = fly(), b = fly();
    EXPECT_EQ(a.x, b.x); EXPECT_EQ(a.y, b.y); EXPECT_EQ(a.z, b.z);
    // 2 s: x = 20 m; y = 10*2 - 9.81*4/2 = 0.38 m (semi-implicit Euler lands a little lower).
    EXPECT_NEAR(a.x, 20.0, 1e-3);
    EXPECT_NEAR(a.y, 0.38, 0.25);
}

TEST(Projectiles, AClientCopyKeepsTheServersIdAndEndsWhenTold) {
    Projectiles_Reset();
    ProjSpawn s; s.id = 4242; s.authoritative = false;
    EXPECT_EQ(Projectiles_Spawn(s), 4242u) << "a client flies the server's shot under the server's id";
    ProjSpawn mine;
    EXPECT_NE(Projectiles_Spawn(mine), 0u);
    EXPECT_EQ(Projectiles_Count(), 2);
    Projectiles_End(4242);
    EXPECT_EQ(Projectiles_Count(), 1);
    Projectiles_End(4242); // (already gone: nothing)
    EXPECT_EQ(Projectiles_Count(), 1);
    Projectiles_Reset();
    EXPECT_EQ(Projectiles_Count(), 0);
}

TEST(Projectiles, SubStepsAreCapped) {
    DVec3 pos{ 0, 0, 0 };
    Vector3 vel{ 1000.0f, 0, 0 };
    int calls = 0;
    Proj_Integrate(pos, vel, { 0, 1, 0 }, 0.0f, 1.0f / 60.0f, [&](const DVec3&, const DVec3&) { ++calls; return false; });
    EXPECT_EQ(calls, kProjMaxSubsteps);
}
#endif
