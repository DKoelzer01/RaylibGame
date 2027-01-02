// Settler-lite schedule (#3776 slice 2 part 2): the definitions of settlersched.h.
#include "settlersched.h"
#include "worldtypes.h"
#include "settlerbody.h"
#include "animals.h"
#include "net.h"    // Net_IsAuthority: a joined client runs no schedule
#include "scene.h"  // Scene::objects: the bodies to tick
#include "world.h"  // WorldTime: the saved clock the hours are read from
#include "simclock.h" // SimTime: when a client heard of a settler (#5576)
#include <algorithm> // std::clamp: the needs stay in 0..1
#include <cmath>     // fmod: the hour wraps at 24
#include <raymath.h> // Vector3Distance: the nearest goal point
#include <vector>
#include <cstdio>

// File-statics: at most one search at a time (animals are >= 0, settler owners are negative)
static int gSchedPlanningOwner = -1;
static uint32_t sWanderRng = 0x5EED;
static float rand01() { sWanderRng = sWanderRng * 1664525u + 1013904223u; return (float)((sWanderRng >> 8) / 16777216.0f); }

std::vector<SettlerSched>& SettlerSched_All() { static std::vector<SettlerSched> v; return v; }

// Frees the planner slot and drops its search, if that is still the owner's.
static void ReleasePlanner() {
    if (gSchedPlanningOwner < 0) return;
    Animals_PathCancel(-1 - gSchedPlanningOwner);
    if (gSchedPlanningOwner < (int)Settlers().size()) SettlerSched_For(Settlers()[gSchedPlanningOwner].netId).planning = false;
    gSchedPlanningOwner = -1;
}

void SettlerSched_Reset() {
    ReleasePlanner();
    Settlers().clear();
    SettlerSched_All().clear();
    Settler_GoalsReset();
    Settlers_Arrival() = {};
}

void SettlerSched_Forget(uint64_t netId) {
    ReleasePlanner(); // whoever owns it: owners are indices into Settlers(), which the erase shifts
    std::vector<SettlerSched>& all = SettlerSched_All();
    all.erase(std::remove_if(all.begin(), all.end(), [&](const SettlerSched& s) { return s.netId == netId; }), all.end());
}

SettlerSched& SettlerSched_For(uint64_t netId) {
    static std::vector<SettlerSched>& all = SettlerSched_All();
    for (size_t i = 0; i < all.size(); ++i) if (all[i].netId == netId) return all[i];
    all.push_back(SettlerSched{}); // a fresh entry: a settler's schedule starts when it is first asked for
    all.back().netId = netId;
    return all.back();
}

double Schedule_Hour(double simTime, float spinDegPerSec) {
    const double dayLength = spinDegPerSec > 1e-6f ? 360.0 / spinDegPerSec : 1200.0; // (s for one turn; 1200 s as elsewhere with no spin)
    return fmod(simTime / dayLength * 24.0, 24.0);
}

Duty Schedule_Duty(double hour, float hunger, float fatigue) {
    // GUESS (#3776): the bands are the animals.cpp:2434-2435 day shape, checked in the order below; the needs
    // override the clock, hunger before fatigue.
    if (hunger >= 0.85f) return Duty::Eat;
    if (fatigue >= 0.85f) return Duty::Sleep;
    if (hour >= 22.0 || hour < 6.0) return Duty::Sleep;
    if ((hour >= 7.0 && hour < 8.0) || (hour >= 18.0 && hour < 19.0)) return Duty::Eat;
    if (hour >= 8.0 && hour < 18.0) return Duty::Work;
    return Duty::Idle;
}

Vector3 Schedule_Goal(Duty duty, const SettlerGoals& goals, const Vector3& from, int bedSlot) {
    if (duty == Duty::Idle) return from;
    if (duty == Duty::Sleep && bedSlot >= 0 && !goals.bed.empty()) return goals.bed[(size_t)bedSlot % goals.bed.size()]; // its own bed, by netId rank among the body's settlers
    const std::vector<Vector3>& list = duty == Duty::Sleep ? goals.bed : duty == Duty::Eat ? goals.table : goals.work;
    if (list.empty()) return from; // no point of that kind: the settler stays where it is
    Vector3 goal = list[0];
    float best = Vector3Distance(goal, from);
    for (size_t i = 1; i < list.size(); ++i) { // the nearest, ties to the earlier point
        const float d = Vector3Distance(list[i], from);
        if (d < best) { best = d; goal = list[i]; }
    }
    return goal;
}

void SettlerSched_StepNeeds(SettlerSched& s, double hour, double dt) {
    // GUESS: the rates below are ours, no design note yet (#3776): working or walking burns about three times as
    // fast as idling, and a duty puts its own need back over a minute or so.
    const bool active = s.duty == Duty::Work || s.walking;
    s.hunger += (float)(dt / (active ? 600.0 : 1800.0));
    s.fatigue += (float)(dt / (active ? 450.0 : 1800.0));
    if (s.duty == Duty::Eat) s.hunger -= (float)(dt / 20.0);    // eating over ~20 s
    if (s.duty == Duty::Sleep) s.fatigue -= (float)(dt / 60.0); // resting over ~60 s
    s.hunger = std::clamp(s.hunger, 0.0f, 1.0f);
    s.fatigue = std::clamp(s.fatigue, 0.0f, 1.0f);
    s.duty = Schedule_Duty(hour, s.hunger, s.fatigue);
}

int BedSlotFor(const Settler& s) { // rank among same-body settlers by netId: 0 for the lowest, counting only lower netIds on the same body
    int slot = 0;
    for (const Settler& o : Settlers()) if (o.body == s.body && o.netId < s.netId) ++slot;
    return slot;
}

// TEMP DIAG (#3776)
static void DiagLog(const Planetoid& body, const SettlerGoals& goals, double simTime, double hour, float spin) {
    static double last = -1e30;
    static std::vector<std::pair<uint64_t, int>> prev;
    std::vector<std::pair<uint64_t, int>> cur;
    for (const Settler& s : Settlers()) {
        const SettlerSched& sc = SettlerSched_For(s.netId);
        cur.push_back({ s.netId, (int)sc.duty * 4 + (sc.walking ? 2 : 0) + (s.waiting ? 1 : 0) });
    }
    if (cur == prev && simTime - last < 5.0 && simTime >= last) return;
    prev = cur; last = simTime;
    printf("DIAG t=%.2f hour=%.3f spin=%.5f body=%s n=%d beds=%d work=%d owner=%d\n", simTime, hour, spin, body.name.c_str(), (int)Settlers().size(), (int)goals.bed.size(), (int)goals.work.size(), gSchedPlanningOwner);
    for (size_t b = 0; b < goals.bed.size(); ++b) printf("DIAG   bed%d (%.2f %.2f %.2f) d01=%.2f\n", (int)b, goals.bed[b].x, goals.bed[b].y, goals.bed[b].z, Vector3Distance(goals.bed[b], goals.bed[0]));
    for (size_t i = 0; i < Settlers().size(); ++i) {
        const Settler& s = Settlers()[i];
        const SettlerSched& sc = SettlerSched_For(s.netId);
        const Vector3 from = s.pos.toFloat();
        const Vector3 up = Vector3Normalize(from);
        const int slot = BedSlotFor(s);
        const Vector3 goal = Schedule_Goal(sc.duty, goals, from, sc.duty == Duty::Sleep ? slot : -1);
        int gi = -1; const std::vector<Vector3>& list = sc.duty == Duty::Sleep ? goals.bed : sc.duty == Duty::Eat ? goals.table : goals.work;
        for (size_t k = 0; k < list.size(); ++k) if (Vector3Distance(list[k], goal) < 0.01f) gi = (int)k;
        auto along = [&](Vector3 p) { const Vector3 d = Vector3Subtract(p, from); return Vector3Length(Vector3Subtract(d, Vector3Scale(up, Vector3DotProduct(d, up)))); };
        float bd[3] = { -1, -1, -1 };
        for (size_t k = 0; k < goals.bed.size() && k < 3; ++k) bd[k] = along(goals.bed[k]);
        printf("DIAG  i=%d id=%llu body=%s wait=%d slot=%d duty=%d gi=%d pos=(%.2f %.2f %.2f) along=%.2f d3=%.2f beds=%.2f/%.2f/%.2f work=%.2f walk=%d plan=%d path=%d pathEnd=%.2f planWait=%.1f hun=%.2f fat=%.2f\n",
            (int)i, (unsigned long long)s.netId, s.body.c_str(), s.waiting ? 1 : 0, slot, (int)sc.duty, gi, from.x, from.y, from.z, along(goal), Vector3Distance(from, goal),
            bd[0], bd[1], bd[2], goals.work.empty() ? -1.0f : along(goals.work[0]), sc.walking ? 1 : 0, sc.planning ? 1 : 0, (int)sc.path.size(),
            sc.path.empty() ? -1.0f : Vector3Distance(sc.path.back(), goal), sc.planWait, sc.hunger, sc.fatigue);
    }
    fflush(stdout);
}

// advance every settler on `body` - Settlers() with .body == body.name: drift, duty refresh, throttled A* walking to the duty's goal, idle wandering. Host-run only
void SettlerSched_Update(Planetoid& body, const SettlerGoals& goals, double simTime, double dt, long long frameNo) {
    const PlanetField* pf = dynamic_cast<const PlanetField*>(body.field.get());
    if (!pf) return;
    const float spin = std::max({ fabsf(body.spin.x), fabsf(body.spin.y), fabsf(body.spin.z) });
    const double hour = Schedule_Hour(simTime, spin);
    bool planStarted = false; // at most one PathBegin per update
    DiagLog(body, goals, simTime, hour, spin);

    for (size_t i = 0; i < Settlers().size(); ++i) {
        Settler& s = Settlers()[i];
        if (s.body != body.name || s.waiting) continue; // (#5270) a waiting survivor stands still
        SettlerSched& sc = SettlerSched_For(s.netId);
        const Vector3 from = s.pos.toFloat();
        if (sc.walkRadius == 0.0f) sc.walkRadius = Vector3Length(from);

        // Tangent frame at normalize(from) as settlerbody.cpp:65-69
        const Vector3 up = Vector3Normalize(from);
        const Vector3 c = Vector3CrossProduct({ 0, 1, 0 }, up);
        Vector3 east, north;
        if (Vector3Length(c) < 1e-3f) { east = { 1, 0, 0 }; north = Vector3Normalize(Vector3CrossProduct(up, east)); }
        else { east = Vector3Normalize(c); north = Vector3CrossProduct(up, east); }

        SettlerSched_StepNeeds(sc, hour, dt);
        s.moveSpeed = 0.0f; // reset each step, set when it moves

        sc.pathAge += (float)dt;
        sc.planWait -= (float)dt;

        const int bedSlot = sc.duty == Duty::Sleep ? BedSlotFor(s) : -1; // Sleep only: rank among this body's settlers, so beds are distinct and stable
        const Vector3 goal = Schedule_Goal(sc.duty, goals, from, bedSlot);
        // Arrival is along the ground (tangent plane), as route following: A* routes end within 1.5 m horizontal of
        // the goal, so a 3D 1.0 m test would strand a settler ~1.2 m away with no path. Covers beds and the bench alike.
        const Vector3 dGoal = Vector3Subtract(goal, from);
        const Vector3 alongGoal = Vector3Subtract(dGoal, Vector3Scale(up, Vector3DotProduct(dGoal, up)));
        const bool arrived = sc.duty != Duty::Idle && Vector3Length(alongGoal) < 1.5f;

        // A search its owner no longer needs, or lost (Animals_Reset), is given up, or no other settler could ever plan.
        if (sc.planning && (arrived || sc.duty == Duty::Idle || !Animals_PathHeldBy(body, -1 - (int)i))) ReleasePlanner();

        // Arrive: duty != Idle and within 1.5 m along the ground of goal
        if (arrived) {
            sc.walking = false;
            sc.path.clear();
        }

        // Throttled A* walking: the global search in animals.cpp, one settler planning at a time
        if (!arrived && sc.duty != Duty::Idle) {
            if (sc.planning) {
                std::vector<Vector3> route;
                if (!Animals_PathStep(route, frameNo)) continue; // still searching: hold in place
                sc.planning = false;
                gSchedPlanningOwner = -1;
                if (!route.empty() && Vector3Distance(route.front(), from) > 3.0f) {
                    sc.path.clear(); sc.walking = false; sc.planWait = 1.0f; // clobbered: replan later
                } else {
                    sc.path = std::move(route);
                    sc.pathGoal = goal; sc.pathAge = 0.0f;
                    sc.planWait = sc.path.empty() ? 3.0f : 1.0f;
                    sc.walking = !sc.path.empty();
                }
            } else if (!planStarted && gSchedPlanningOwner < 0 && !Animals_PathBusy(frameNo) && sc.planWait <= 0.0f
                && (sc.path.empty() || Vector3Distance(sc.pathGoal, goal) > 0.5f || sc.pathAge > 10.0f)) {
                Animals_PathBegin(body, *pf, from, goal, 1.8f, 0.5f, 0.5f, -1 - (int)i, frameNo);
                sc.planning = true;
                gSchedPlanningOwner = (int)i;
                planStarted = true;
                continue; // hold in place until the search finishes
            }
        }

        // Move along path
        if (sc.walking && !sc.path.empty()) {
            // Route points lie on the terrain and the settler is held at walkRadius (kept: following the route's height would
            // sink one into a built floor, which is not terrain). So only the distance along the ground counts.
            const auto along = [&](Vector3 p) {
                const Vector3 d = Vector3Subtract(p, from);
                return Vector3Subtract(d, Vector3Scale(up, Vector3DotProduct(d, up)));
            };
            // Pop route points within 0.25f of from
            while (!sc.path.empty() && Vector3Length(along(sc.path.front())) < 0.25f)
                sc.path.erase(sc.path.begin());
            if (!sc.path.empty()) {
                Vector3 next = sc.path.front();
                Vector3 dir = along(next);
                float dist = Vector3Length(dir);
                if (dist > 1e-4f) {
                    float speed = kSettlerWalkSpeed;
                    float stepLen = speed * (float)dt;
                    if (stepLen >= dist) {
                        stepLen = dist;
                        sc.path.erase(sc.path.begin());
                    }
                    Vector3 w = Vector3Scale(dir, 1.0f / dist);
                    next = Vector3Add(from, Vector3Scale(w, stepLen));
                    next = Vector3Scale(Vector3Normalize(next), sc.walkRadius);
                    s.pos = DVec3(next);
                    s.heading = atan2f(Vector3DotProduct(w, north), Vector3DotProduct(w, east));
                    s.gait = fmod(s.gait + stepLen * 7.8539816f, 6.2831853f);
                    s.moveSpeed = speed;
                }
            } else {
                sc.walking = false;
            }
        }

        // A step can cross into the arrival radius: stop on that same tick, not the next.
        if (!arrived && sc.duty != Duty::Idle && sc.walking) {
            const Vector3 now = s.pos.toFloat();
            const Vector3 upNow = Vector3Normalize(now);
            const Vector3 dNow = Vector3Subtract(goal, now);
            const Vector3 alongNow = Vector3Subtract(dNow, Vector3Scale(upNow, Vector3DotProduct(dNow, upNow)));
            if (Vector3Length(alongNow) < 1.5f) { sc.walking = false; sc.path.clear(); }
        }

        // Idle: no A*, wander
        if (sc.duty == Duty::Idle) {
            sc.wanderWait -= (float)dt;
            const bool hasTarget = sc.wanderTarget.x != 0.0 || sc.wanderTarget.y != 0.0 || sc.wanderTarget.z != 0.0;
            float distToTarget = hasTarget ? Vector3Distance(from, sc.wanderTarget.toFloat()) : 1e30f;
            if (sc.wanderWait <= 0.0f || distToTarget < 0.5f) {
                const float angle = rand01() * 6.2831853f;
                const float dist = 1.0f + rand01() * 3.0f;
                Vector3 dir = Vector3Add(Vector3Scale(east, cosf(angle)), Vector3Scale(north, sinf(angle)));
                sc.wanderTarget = DVec3(Vector3Scale(Vector3Normalize(Vector3Add(from, Vector3Scale(dir, dist))), sc.walkRadius));
                sc.wanderWait = 2.0f + rand01() * 3.0f;
            }
            // Move toward wanderTarget at 0.5 * kSettlerWalkSpeed
            Vector3 wt = sc.wanderTarget.toFloat();
            Vector3 w = Vector3Subtract(wt, from);
            float d = Vector3Length(w);
            if (d > 0.5f) {
                float speed = 0.5f * kSettlerWalkSpeed;
                float stepLen = speed * (float)dt;
                if (stepLen > d) stepLen = d;
                Vector3 u = Vector3Scale(w, 1.0f / d);
                Vector3 pos = Vector3Add(from, Vector3Scale(u, stepLen));
                pos = Vector3Scale(Vector3Normalize(pos), sc.walkRadius);
                s.pos = DVec3(pos);
                s.heading = atan2f(Vector3DotProduct(u, north), Vector3DotProduct(u, east));
                s.gait = fmod(s.gait + stepLen * 7.8539816f, 6.2831853f);
                s.moveSpeed = speed;
            }
        }
    }
}

void Settlers_HostTick(Scene& world, float dt) {
    if (gNetRole == NetRole::Client) { Settlers_ClientStep(dt, SimTime()); return; } // (#5576) the host runs them; ours ease toward its states
    if (!Net_IsAuthority()) return;
    // The planner's owner is only updated while its body is in the scene: give the slot back once it is gone.
    if (gSchedPlanningOwner >= 0) {
        const bool held = gSchedPlanningOwner < (int)Settlers().size() && std::any_of(world.objects.begin(), world.objects.end(), [](const auto& o) {
            const Planetoid* body = dynamic_cast<const Planetoid*>(o.get());
            return body && body->name == Settlers()[gSchedPlanningOwner].body && Animals_PathHeldBy(*body, -1 - gSchedPlanningOwner);
        });
        if (!held) ReleasePlanner();
    }
    if (Settlers().empty()) return;
    for (auto& o : world.objects) {
        Planetoid* body = dynamic_cast<Planetoid*>(o.get());
        if (!body || std::none_of(Settlers().begin(), Settlers().end(), [&](const Settler& s) { return s.body == body->name; })) continue;
        // Animals_Frame: the searches are shared with the creatures, which drop one by its age on their own counter.
        SettlerSched_Update(*body, Settler_GoalsFor(*body), WorldTime(), dt, Animals_Frame());
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "unit_helpers.h"
#include "settlerbody.h"
#include "worldtypes.h"
#include "animals.h"

TEST(SettlerSched, HourUsesDayLengthAndFallback) {
    EXPECT_DOUBLE_EQ(Schedule_Hour(0.0, 90.0f), 0.0);
    EXPECT_DOUBLE_EQ(Schedule_Hour(1.0, 90.0f), 6.0); // 360 / 90 = 4 s a day, so 1 s is a quarter of it
    EXPECT_DOUBLE_EQ(Schedule_Hour(4.0, 90.0f), 0.0); // the day closes and wraps
    EXPECT_DOUBLE_EQ(Schedule_Hour(300.0, 0.0f), 6.0); // no spin: the 1200 s fallback day
}

TEST(SettlerSched, DutyFollowsLocalDayHours) {
    EXPECT_EQ(Schedule_Duty(21.9, 0.3f, 0.2f), Duty::Idle);
    EXPECT_EQ(Schedule_Duty(21.5, 0.3f, 0.2f), Duty::Idle);
    EXPECT_EQ(Schedule_Duty(22.1, 0.3f, 0.2f), Duty::Sleep);
    EXPECT_EQ(Schedule_Duty(23.9, 0.3f, 0.2f), Duty::Sleep);
    EXPECT_EQ(Schedule_Duty(22.0, 0.3f, 0.2f), Duty::Sleep);
    EXPECT_EQ(Schedule_Duty(0.0, 0.3f, 0.2f), Duty::Sleep);
    EXPECT_EQ(Schedule_Duty(5.9, 0.3f, 0.2f), Duty::Sleep);
    EXPECT_EQ(Schedule_Duty(6.0, 0.3f, 0.2f), Duty::Idle);
    EXPECT_EQ(Schedule_Duty(19.0, 0.3f, 0.2f), Duty::Idle);
    EXPECT_EQ(Schedule_Duty(20.0, 0.3f, 0.2f), Duty::Idle);
    EXPECT_EQ(Schedule_Duty(7.0, 0.3f, 0.2f), Duty::Eat);
    EXPECT_EQ(Schedule_Duty(7.9, 0.3f, 0.2f), Duty::Eat);
    EXPECT_EQ(Schedule_Duty(18.0, 0.3f, 0.2f), Duty::Eat);
    EXPECT_EQ(Schedule_Duty(18.9, 0.3f, 0.2f), Duty::Eat);
    EXPECT_EQ(Schedule_Duty(8.0, 0.3f, 0.2f), Duty::Work);
    EXPECT_EQ(Schedule_Duty(17.9, 0.3f, 0.2f), Duty::Work);
}

TEST(SettlerSched, NeedsOverrideTheHours) {
    EXPECT_EQ(Schedule_Duty(12.0, 0.85f, 0.2f), Duty::Eat);
    EXPECT_EQ(Schedule_Duty(12.0, 0.3f, 0.85f), Duty::Sleep);
    EXPECT_EQ(Schedule_Duty(12.0, 0.9f, 0.9f), Duty::Eat); // hunger comes first
}

TEST(SettlerSched, StepNeedsDriftsAndRecovers) {
    SettlerSched s;
    s.duty = Duty::Work;
    SettlerSched_StepNeeds(s, 12.0, 100.0);
    EXPECT_GT(s.hunger, 0.3f);
    EXPECT_GT(s.fatigue, 0.2f);
    EXPECT_EQ(s.duty, Duty::Work); // still well inside 0..1 after 100 s
    SettlerSched e;
    e.hunger = 0.9f;
    e.duty = Duty::Eat;
    SettlerSched_StepNeeds(e, 7.5, 20.0);
    EXPECT_GE(e.hunger, 0.0f);
    EXPECT_LT(e.hunger, 0.9f);
}

TEST(SettlerSched, SideTableKeyedByNetId) {
    SettlerSched_All().clear();
    SettlerSched_For(1).hunger = 0.9f;
    EXPECT_FLOAT_EQ(SettlerSched_For(2).hunger, 0.3f); // its own fresh entry
    EXPECT_FLOAT_EQ(SettlerSched_For(1).hunger, 0.9f); // the earlier one is untouched
    EXPECT_EQ(SettlerSched_All().size(), 2u);
}

TEST(SettlerSched, GoalIsNearestPointOfTheDuty) {
    SettlerGoals g;
    g.bed = { {0,0,0}, {10,0,0} };
    g.table = { {5,0,0} };
    g.work = { {20,0,0} };
    Vector3 sleepGoal = Schedule_Goal(Duty::Sleep, g, {9,0,0});
    EXPECT_LT(Vector3Distance(sleepGoal, {10,0,0}), 1e-3f);
    EXPECT_LT(Vector3Distance(Schedule_Goal(Duty::Eat, g, {0,0,0}), {5,0,0}), 1e-3f);
    EXPECT_LT(Vector3Distance(Schedule_Goal(Duty::Work, g, {0,0,0}), {20,0,0}), 1e-3f);
    EXPECT_EQ(Schedule_Goal(Duty::Idle, g, {3,0,0}).x, 3.0f);
    SettlerGoals empty;
    EXPECT_EQ(Schedule_Goal(Duty::Sleep, empty, {7,0,0}).x, 7.0f);
}

TEST(SettlerSched, SettlersTakeDistinctBeds) {
    SettlerGoals g;
    g.bed = { {0,0,0}, {10,0,0}, {20,0,0} };
    // Slots by netId order (10 -> 0, 20 -> 1, 30 -> 2), not by arrival order, and not the nearest bed.
    EXPECT_LT(Vector3Distance(Schedule_Goal(Duty::Sleep, g, {19,0,0}, 0), {0,0,0}), 1e-3f);
    EXPECT_LT(Vector3Distance(Schedule_Goal(Duty::Sleep, g, {19,0,0}, 1), {10,0,0}), 1e-3f);
    EXPECT_LT(Vector3Distance(Schedule_Goal(Duty::Sleep, g, {19,0,0}, 2), {20,0,0}), 1e-3f);
    // Fewer beds than settlers: slot 2 wraps to bed 0, so the third settler shares.
    SettlerGoals two; two.bed = { {0,0,0}, {10,0,0} };
    EXPECT_LT(Vector3Distance(Schedule_Goal(Duty::Sleep, two, {9,0,0}, 2), {0,0,0}), 1e-3f);
    // bedSlot -1 (the default) keeps the old nearest behaviour for Sleep.
    EXPECT_LT(Vector3Distance(Schedule_Goal(Duty::Sleep, g, {9,0,0}), {10,0,0}), 1e-3f);
    // No beds: stays where it is, whatever the slot.
    SettlerGoals none;
    EXPECT_EQ(Schedule_Goal(Duty::Sleep, none, {7,0,0}, 1).x, 7.0f);
}

TEST(SettlerSched, BedSlotIsRankAmongSameBodySettlers) {
    Settlers().clear();
    Settler a; a.netId = 30; a.body = "rankbody"; Settlers().push_back(a);
    Settler b; b.netId = 10; b.body = "rankbody"; Settlers().push_back(b);
    Settler c; c.netId = 20; c.body = "rankbody"; Settlers().push_back(c);
    Settler d; d.netId = 5; d.body = "otherbody"; Settlers().push_back(d); // lower netId, different body: must not shift the ranks
    EXPECT_EQ(BedSlotFor(Settlers()[1]), 0); // lowest netId on the body gets slot 0, not -1
    EXPECT_EQ(BedSlotFor(Settlers()[2]), 1);
    EXPECT_EQ(BedSlotFor(Settlers()[0]), 2);
    EXPECT_EQ(BedSlotFor(Settlers()[3]), 0);
    SettlerGoals g; g.bed = { {0,0,0}, {10,0,0}, {20,0,0} };
    EXPECT_LT(Vector3Distance(Schedule_Goal(Duty::Sleep, g, {19,0,0}, BedSlotFor(Settlers()[1])), {0,0,0}), 1e-3f);
    EXPECT_LT(Vector3Distance(Schedule_Goal(Duty::Sleep, g, {19,0,0}, BedSlotFor(Settlers()[2])), {10,0,0}), 1e-3f);
    EXPECT_LT(Vector3Distance(Schedule_Goal(Duty::Sleep, g, {19,0,0}, BedSlotFor(Settlers()[0])), {20,0,0}), 1e-3f);
    Settlers().clear();
}

TEST(SettlerSched, SettlerWalksToBedGoalOnSandboxPlanet) {
    auto field = std::make_shared<PlanetField>(7u, 60.0f, false);
    field->setSandbox(); // flat ground at 60 + kSandboxHeight 50 = 110 m
    Planetoid body("schedwalk", DVec3{0,0,0}, Vector3{0,0,0}, 1.0f, 7u, 60.0f);
    body.field = field;
    Animals_Reset(); SettlerSched_Reset(); Settler s; s.netId = 42; s.body = "schedwalk"; s.pos = DVec3{0.0, 110.0, 0.0}; Settlers().push_back(s);
    SettlerGoals goals; goals.bed = { Vector3Scale(Vector3Normalize(Vector3{0.18f, 1.0f, 0.0f}), 110.0f) }; // ~19.6 m of surface
    double t = 0.0; long long frameNo = 0;
    bool reached = false;
    const int plansBefore = Animals_PathPlanCount();
    for (int k = 0; k < 3600; ++k) {
        t += 1.0/60.0; ++frameNo;
        SettlerSched_Update(body, goals, t, 1.0/60.0, frameNo);
        reached = Vector3Distance(Settlers()[0].pos.toFloat(), goals.bed[0]) < 1.0f;
        if (reached) break;
    }
    EXPECT_TRUE(reached);
    EXPECT_LT(t, 60.0);
    EXPECT_GT(Animals_PathPlanCount(), plansBefore); // the route came from the A* search
}

TEST(SettlerSched, SettlerArrivesAtRealBedPartOnPlot) {
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.clear();
    auto field = std::make_shared<PlanetField>(11u, 60.0f, false);
    field->setSandbox();
    Planetoid* body = new Planetoid("schedarrive", DVec3{0,0,0}, Vector3{0,0,0}, 1.0f, 11u, 60.0f);
    body->field = field;
    body->plots = std::make_unique<PlotSet>();
    Plot* plot = body->plots->found({ 0.0f, 110.0f, 0.0f });
    ASSERT_GE(plot->place(Part{ PartType::Bed, { 8, 0, 0 }, 0, 0 }), 0);
    world.objects.push_back(std::unique_ptr<Object>(body));
    Settlers().clear(); SettlerSched_All().clear(); Settler s; s.netId = 7; s.body = "schedarrive"; s.pos = DVec3{0.0, 110.0, 0.0}; Settlers().push_back(s);
    const Vector3 bed = Settler_GoalsFor(*body).bed.at(0);
    const double before = WorldTime();
    SetWorldTime(1200.0); // midnight: Sleep
    bool reached = false;
    for (int k = 0; k < 3600; ++k) {
        Settlers_HostTick(world, 1.0f / 60.0f);
        const Vector3 from = Settlers()[0].pos.toFloat();
        const Vector3 up = Vector3Normalize(from);
        const Vector3 d = Vector3Subtract(bed, from);
        const float along = Vector3Length(Vector3Subtract(d, Vector3Scale(up, Vector3DotProduct(d, up))));
        if (SettlerSched_For(7).duty == Duty::Sleep && along < 1.5f) { reached = true; break; }
    }
    EXPECT_TRUE(reached);
    EXPECT_EQ(SettlerSched_For(7).duty, Duty::Sleep);
    EXPECT_FALSE(SettlerSched_For(7).walking);
    SetWorldTime(before);
    Settlers().clear(); SettlerSched_All().clear(); world.objects.clear();
}

TEST(SettlerSched, IdleSettlerWandersWithoutAPath) {
    auto field = std::make_shared<PlanetField>(8u, 60.0f, false);
    field->setSandbox();
    Planetoid body("schedidle", DVec3{0,0,0}, Vector3{0,0,0}, 1.0f, 8u, 60.0f);
    body.field = field;
    Settlers().clear(); SettlerSched_All().clear(); Settler s; s.netId = 99; s.body = "schedidle"; s.pos = DVec3{0.0, 110.0, 0.0}; Settlers().push_back(s);
    SettlerGoals goals; // empty goals -> simTime 1000.0 with spin 0 -> hour 20, Idle
    int plansBefore = 0, foundBefore = 0;
    double avgBefore = 0.0, worstBefore = 0.0;
    Animals_PathStats(plansBefore, foundBefore, avgBefore, worstBefore);
    const int plansWrapBefore = Animals_PathPlanCount();
    float maxDist = 0.0f;
    double t = 1000.0; long long frameNo = 0;
    for (int k = 0; k < 600; ++k) {
        t += 1.0/60.0; ++frameNo;
        SettlerSched_Update(body, goals, t, 1.0/60.0, frameNo);
        maxDist = std::max(maxDist, Vector3Distance(Vector3{0,110,0}, Settlers()[0].pos.toFloat()));
    }
    float len = Vector3Length(Settlers()[0].pos.toFloat());
    int plansAfter = 0;
    Animals_PathStats(plansAfter, foundBefore, avgBefore, worstBefore);
    EXPECT_GT(maxDist, 0.5f);
    EXPECT_LT(fabs(len - 110.0f), 0.01f);
    EXPECT_EQ(plansAfter, plansBefore);
    EXPECT_EQ(Animals_PathPlanCount(), plansWrapBefore); // idle: no search started
    EXPECT_GT(Settlers()[0].gait, 0.0f);
}

TEST(SettlerSched, HostTickChangesDutyWithTheClockAndWalksToThePlotsBed) {
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.clear();
    auto field = std::make_shared<PlanetField>(9u, 60.0f, false);
    field->setSandbox();
    Planetoid* body = new Planetoid("schedhost", DVec3{0,0,0}, Vector3{0,0,0}, 1.0f, 9u, 60.0f);
    body->field = field;
    body->plots = std::make_unique<PlotSet>();
    Plot* plot = body->plots->found({ 0.0f, 110.0f, 0.0f });
    ASSERT_GE(plot->place(Part{ PartType::Bed, { 8, 0, 0 }, 0, 0 }), 0);
    world.objects.push_back(std::unique_ptr<Object>(body));
    Settlers().clear(); SettlerSched_All().clear(); Settler s; s.netId = 7; s.body = "schedhost"; s.pos = DVec3{0.0, 110.0, 0.0}; Settlers().push_back(s);
    const Vector3 bed = Settler_GoalsFor(*body).bed.at(0);
    const double before = WorldTime();

    SetWorldTime(600.0); // no spin: the 1200 s day, so noon
    Settlers_HostTick(world, 1.0f / 60.0f);
    EXPECT_EQ(SettlerSched_For(7).duty, Duty::Work);

    SetWorldTime(1200.0); // midnight
    gNetRole = NetRole::Client;
    Settlers_HostTick(world, 1.0f / 60.0f);
    gNetRole = NetRole::Offline;
    EXPECT_EQ(SettlerSched_For(7).duty, Duty::Work); // a joined client runs nothing

    const float start = Vector3Distance(Settlers()[0].pos.toFloat(), bed);
    for (int k = 0; k < 600; ++k) Settlers_HostTick(world, 1.0f / 60.0f);
    EXPECT_EQ(SettlerSched_For(7).duty, Duty::Sleep);
    EXPECT_LT(Vector3Distance(Settlers()[0].pos.toFloat(), bed), start - 1.0f);

    SetWorldTime(1000.0);       // hour 20, Idle: a search still in flight is given up for the tests after this one
    Settlers_HostTick(world, 1.0f / 60.0f);
    SetWorldTime(before);
    Settlers().clear(); SettlerSched_All().clear(); world.objects.clear();
}

TEST(SettlerSched, AJoinedClientsHostTickEasesAndExpiresItsSettlers) { // (#5576)
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.clear();
    const NetRole role = gNetRole;
    const long long tick = gSimTick;
    Settlers().clear(); SettlerSched_All().clear();
    Settler s; s.netId = 7; s.body = "mirrortick"; s.pos = DVec3{ 0.0, 100.0, 0.0 };
    s.netPos = { 1.0f, 100.0f, 0.0f }; s.netSeen = SimTime();
    Settlers().push_back(s);
    gNetRole = NetRole::Client;

    Settlers_HostTick(world, 0.05f);
    EXPECT_EQ(Settlers().size(), 1u);
    if (!Settlers().empty()) {
        EXPECT_GT(Settlers()[0].pos.x, 0.0);
        EXPECT_LT(Settlers()[0].pos.x, 1.0);
    }
    gSimTick += (long long)((kSettlerNetTimeout + 1.0) * kSimHz); // unheard of for longer than the timeout
    Settlers_HostTick(world, 0.05f);
    EXPECT_TRUE(Settlers().empty());

    gNetRole = role;
    gSimTick = tick;
    Settlers().clear();
}

TEST(SettlerSched, ASettlerThatTurnsIdleGivesUpItsSearch) {
    auto field = std::make_shared<PlanetField>(10u, 60.0f, false);
    field->setSandbox();
    Planetoid body("schedfree", DVec3{0,0,0}, Vector3{0,0,0}, 1.0f, 10u, 60.0f);
    body.field = field;
    Animals_Reset(); SettlerSched_Reset(); Settler s; s.netId = 5; s.body = "schedfree"; s.pos = DVec3{0.0, 110.0, 0.0}; Settlers().push_back(s);
    SettlerGoals goals; goals.work = { Vector3Scale(Vector3Normalize(Vector3{0.3f, 1.0f, 0.0f}), 110.0f) };
    SettlerSched_Update(body, goals, 600.0, 1.0/60.0, 1); // noon: Work, a search starts
    ASSERT_TRUE(SettlerSched_For(5).planning);
    SettlerSched_Update(body, goals, 1000.0, 1.0/60.0, 2); // hour 20: Idle
    EXPECT_FALSE(SettlerSched_For(5).planning);
    const int plans = Animals_PathPlanCount();
    SettlerSched_For(5).planWait = 0.0f;
    SettlerSched_Update(body, goals, 600.0, 1.0/60.0, 3);
    EXPECT_EQ(Animals_PathPlanCount(), plans + 1); // the planner is free again
    SettlerSched_Update(body, goals, 1000.0, 1.0/60.0, 4); // released for the tests after this one
    Settlers().clear(); SettlerSched_All().clear();
}

// A sandbox body with one settler at noon whose work is 33 m away: its first update wants a search.
static std::unique_ptr<Planetoid> PlannerBody(const char* name, uint32_t seed, SettlerGoals& goals) {
    Animals_Reset(); SettlerSched_Reset(); // no search left over from an earlier test
    auto field = std::make_shared<PlanetField>(seed, 60.0f, false);
    field->setSandbox();
    auto body = std::make_unique<Planetoid>(name, DVec3{0,0,0}, Vector3{0,0,0}, 1.0f, seed, 60.0f);
    body->field = field;
    Settler s; s.netId = 5; s.body = name; s.pos = DVec3{0.0, 110.0, 0.0}; Settlers().push_back(s);
    goals.work = { Vector3Scale(Vector3Normalize(Vector3{0.3f, 1.0f, 0.0f}), 110.0f) };
    return body;
}

TEST(SettlerSched, ASettlerHeldOverTheGroundStillFollowsItsRoute) { // (#3778) route points lie on the ground
    SettlerGoals goals;
    auto body = PlannerBody("schedoffset", 18u, goals);
    Settlers()[0].pos = DVec3{0.0, 110.4, 0.0}; // 0.4 m over the flat ground: inside a ledge's reach, over the pop range
    const Vector3 start = Settlers()[0].pos.toFloat();
    double t = 600.0;
    for (long long frameNo = 1; frameNo <= 1800 && Vector3Distance(Settlers()[0].pos.toFloat(), goals.work[0]) >= 1.0f; ++frameNo) {
        t += 1.0/60.0;
        SettlerSched_Update(*body, goals, t, 1.0/60.0, frameNo);
    }
    EXPECT_GT(Vector3Distance(Settlers()[0].pos.toFloat(), start), 5.0f);
    EXPECT_LT(Vector3Distance(Settlers()[0].pos.toFloat(), goals.work[0]), 1.0f);
    EXPECT_NEAR(Vector3Length(Settlers()[0].pos.toFloat()), 110.4f, 0.01f); // its own height is kept
    SettlerSched_Reset();
}

TEST(SettlerSched, ResetDropsSettlersAndTheirSearch) {
    SettlerGoals goals;
    auto body = PlannerBody("schedreset", 11u, goals);
    SettlerSched_Update(*body, goals, 600.0, 1.0/60.0, 1);
    ASSERT_TRUE(Animals_PathBusy(1));
    SettlerSched_Reset();
    EXPECT_TRUE(Settlers().empty());
    EXPECT_TRUE(SettlerSched_All().empty());
    EXPECT_FALSE(Animals_PathBusy(1));
}

TEST(SettlerSched, ResetDropsTheCachedGoals) {
    Planetoid body("schedcache", DVec3{0,0,0}, Vector3{0,0,0}, 1.0f, 15u, 60.0f);
    body.plots = std::make_unique<PlotSet>();
    Plot* plot = body.plots->found({ 0.0f, 110.0f, 0.0f });
    ASSERT_GE(plot->place(Part{ PartType::Bed, { 8, 0, 0 }, 0, 0 }), 0);
    SettlerSched_Reset();
    ASSERT_EQ(Settler_GoalsFor(body).bed.size(), 1u);
    plot->parts[0].type = PartType::Table; // same address and cell count, as another world's body could have
    EXPECT_EQ(Settler_GoalsFor(body).bed.size(), 1u); // cached
    SettlerSched_Reset();
    EXPECT_TRUE(Settler_GoalsFor(body).bed.empty());
    EXPECT_EQ(Settler_GoalsFor(body).table.size(), 1u);
    SettlerSched_Reset();
}

TEST(SettlerSched, ASearchLostToAnimalsResetIsNotStepped) {
    SettlerGoals goals;
    auto body = PlannerBody("schedlost", 12u, goals);
    SettlerSched_Update(*body, goals, 600.0, 1.0/60.0, 1);
    ASSERT_TRUE(SettlerSched_For(5).planning);
    Animals_Reset(); // nulls the search's body
    const int plans = Animals_PathPlanCount();
    SettlerSched_Update(*body, goals, 600.0, 1.0/60.0, 2);
    EXPECT_EQ(Animals_PathPlanCount(), plans + 1); // a new search, not a step of the dropped one
    SettlerSched_Reset();
}

TEST(SettlerSched, WaitsWhileACreatureSearchIsInFlight) {
    SettlerGoals goals;
    auto body = PlannerBody("schedwait", 13u, goals);
    const PlanetField& pf = *static_cast<const PlanetField*>(body->field.get());
    Animals_PathBegin(*body, pf, Vector3{0,110,0}, goals.work[0], 1.8f, 0.5f, 0.5f, 0, 1); // creature 0's
    const int plans = Animals_PathPlanCount();
    SettlerSched_Update(*body, goals, 600.0, 1.0/60.0, 2);
    EXPECT_EQ(Animals_PathPlanCount(), plans);
    EXPECT_TRUE(Animals_PathHeldBy(*body, 0));
    Animals_PathCancel(0);
    SettlerSched_Update(*body, goals, 600.0, 1.0/60.0, 3);
    EXPECT_EQ(Animals_PathPlanCount(), plans + 1);
    SettlerSched_Reset();
}

TEST(SettlerSched, RemovingThePlannersOwnerLeavesTheOthersAbleToPlan) { // (#5270)
    SettlerGoals goals;
    auto body = PlannerBody("schedremove", 16u, goals);
    Settler other = Settlers()[0]; other.netId = 6; Settlers().push_back(other);
    SettlerSched_Update(*body, goals, 600.0, 1.0/60.0, 1);
    ASSERT_TRUE(SettlerSched_For(5).planning);
    ASSERT_TRUE(Settler_Remove(5));
    EXPECT_FALSE(Animals_PathBusy(1));
    EXPECT_EQ(SettlerSched_All().size(), 1u);
    const int plans = Animals_PathPlanCount();
    SettlerSched_Update(*body, goals, 600.0, 1.0/60.0, 2);
    EXPECT_EQ(Animals_PathPlanCount(), plans + 1);
    EXPECT_TRUE(SettlerSched_For(6).planning);
    SettlerSched_Reset();
}

TEST(SettlerSched, AWaitingSettlerRunsNoSchedule) { // (#5270)
    SettlerGoals goals;
    auto body = PlannerBody("schedwaiting", 17u, goals);
    Settlers()[0].waiting = true;
    const int plans = Animals_PathPlanCount();
    SettlerSched_Update(*body, goals, 600.0, 1.0/60.0, 1);
    EXPECT_EQ(Animals_PathPlanCount(), plans);
    EXPECT_TRUE(SettlerSched_All().empty());
    EXPECT_DOUBLE_EQ(Settlers()[0].pos.y, 110.0);
    SettlerSched_Reset();
}

TEST(SettlerSched, HostTickFreesThePlannerWhenItsBodyLeavesTheScene) {
    Scene& world = UnitTest::FieldOnlyScene();
    world.objects.clear();
    SettlerGoals goals;
    auto body = PlannerBody("schedgone", 14u, goals);
    SettlerSched_Update(*body, goals, 600.0, 1.0/60.0, Animals_Frame());
    ASSERT_TRUE(SettlerSched_For(5).planning);
    Settlers_HostTick(world, 1.0f / 60.0f); // the body is not in the scene
    EXPECT_FALSE(SettlerSched_For(5).planning);
    EXPECT_FALSE(Animals_PathBusy(Animals_Frame()));
    SettlerSched_Reset();
}
#endif // RAYLIBGAME_UNIT_TESTS
