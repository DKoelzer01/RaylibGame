// civ/settlers-routine: settlers recruited and arriving at a founded plot with open beds and a bench then, through
// the game's own tick and schedule, sleep in distinct beds and work at the bench. Nothing is called by hand except
// the recruit entry point (as hostserver.cpp does) and making the arrival timer due, as civ/hamlet does.
#include "scenario.h"
#include "plots.h"
#include "settlerarrival.h"
#include "settlerbody.h"
#include "settlers.h"
#include "settlersched.h"
#include "world.h"
#include <raymath.h>
#include <map>
#include <set>
#include <cstdio>

namespace {

int Joined() {
    int n = 0;
    for (const Settler& s : Settlers()) n += s.waiting ? 0 : 1;
    return n;
}
// Along-the-ground distance: the goal-minus-position vector projected perpendicular to the radial direction, so a
// settler on the surface is not judged by the radial gap to a goal above it.
float AlongGround(Vector3 from, Vector3 goal) {
    const Vector3 up = Vector3Normalize(from);
    const Vector3 d = Vector3Subtract(goal, from);
    return Vector3Length(Vector3Subtract(d, Vector3Scale(up, Vector3DotProduct(d, up))));
}
// NetIds already recorded for a phase, so a settler seen once is not recorded again.
struct Seen {
    std::set<uint64_t> ids;
    bool has(uint64_t netId) const { return ids.count(netId) != 0; }
    void add(uint64_t netId) { ids.insert(netId); }
    size_t size() const { return ids.size(); }
};
bool AllRecorded(const Seen& seen) {
    if (Joined() < 3) return false;
    for (const Settler& s : Settlers())
        if (!s.waiting && !seen.has(s.netId)) return false;
    return true;
}
}

SCENARIO("civ/settlers-routine") {
    s.tags = { "world", "civ" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 600.0;
    s.step("a founded plot with three beds and one bench", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        const Vector3 d = c.spawnDirLocal();
        const Vector3 ground = Vector3Scale(d, c.field->radius + c.field->elevation(d) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(ground, 0.0f, true);
        PlotSet::MarkFounded(*plot); // the player's base
        plot->place(Part{ PartType::Bed, { 0, 0, 0 }, 0, 0 });
        plot->place(Part{ PartType::Bed, { 16, 0, 0 }, 0, 0 });
        plot->place(Part{ PartType::Bed, { 32, 0, 0 }, 0, 0 });
        plot->place(Part{ PartType::Bench, { 8, 0, 8 }, 0, 0 });
        const SettlerGoals& goals = Settler_GoalsFor(*c.body);
        c.check("three bed goals", goals.bed.size() == 3);
        c.check("one work goal", goals.work.size() == 1);
        return true;
    });
    s.step("a waiting survivor is recruited if present", 30.0, [](ScenarioCtx& c) {
        const Settler* waiting = nullptr;
        for (const Settler& s : Settlers())
            if (s.waiting && (!waiting || s.netId < waiting->netId)) waiting = &s;
        if (!waiting) return true; // no survivor to recruit; the arrivals below cover joining
        const uint64_t netId = waiting->netId;
        const Planetoid* home = nullptr;
        DVec3 askedAt{};
        const uint8_t code = Arrival_Ask(c.world, netId, home, askedAt);
        c.check("recruiting the waiting survivor joins it", code == kNetRecruitJoined);
        bool stillWaiting = false;
        for (const Settler& s : Settlers()) if (s.netId == netId) stillWaiting = s.waiting;
        c.check("the recruited settler is no longer waiting", !stillWaiting);
        return true;
    });
    s.step("three arrivals come through the tick", 30.0, [](ScenarioCtx& c) {
        static int want = 1;
        if (Joined() < want) {
            Settlers_Arrival().nextTime = WorldTime(); // make an arrival due; the tick does the rest
            return false;
        }
        if (want < 3) {
            ++want;
            return false;
        }
        c.check("three settlers have joined", Joined() == 3);
        return true;
    });
    s.step("each settler is seen asleep in its own bed", 450.0, [](ScenarioCtx& c) {
        static Seen seen;
        static std::map<uint64_t, int> bedById;
        static bool said = false; if (!said) { said = true; printf("DIAG STEP sleep start T=%.2f wt=%.2f\n", c.T, WorldTime()); }
        c.waitingFor("settlers walking to their beds");
        const SettlerGoals& goals = Settler_GoalsFor(*c.body);
        if (goals.bed.empty()) return false; // missing bed goal: keep waiting, do not pass
        static std::map<uint64_t, std::pair<Vector3, float>> still; // netId -> (position, c.T since it has not moved)
        for (const Settler& s : Settlers()) {
            if (s.waiting || seen.has(s.netId)) continue;
            const SettlerSched& sc = SettlerSched_For(s.netId);
            const Vector3 p = s.pos.toFloat();
            auto it = still.find(s.netId);
            if (sc.duty != Duty::Sleep || sc.walking || sc.planning || it == still.end() || Vector3Distance(it->second.first, p) > 0.01f) {
                still[s.netId] = { p, c.T };
                continue;
            }
            if (c.T - it->second.second < 3.0f) continue; // at rest for 3 s: arrived, not waiting for the planner
            int best = -1;
            float bestDist = 1.5f; // metres, along the ground
            for (int i = 0; i < (int)goals.bed.size(); ++i) {
                const float dist = AlongGround(p, goals.bed[(size_t)i]);
                if (dist < bestDist) { bestDist = dist; best = i; }
            }
            if (best >= 0) { printf("DIAG SLEEPSEEN t=%.2f id=%llu bed=%d dist=%.2f\n", c.T, (unsigned long long)s.netId, best, bestDist); seen.add(s.netId); bedById[s.netId] = best; }
        }
        if (!AllRecorded(seen)) return false;
        // Distinctness is only judged once every settler is recorded, and the check is the verdict either way: a shared bed
        // is a genuine failure, not a reason to keep waiting.
        bool distinct = true;
        for (auto it = bedById.begin(); it != bedById.end() && distinct; ++it)
            for (auto jt = std::next(it); jt != bedById.end(); ++jt)
                if (it->second == jt->second) distinct = false;
        c.check("the three settlers sleep in distinct beds", distinct && bedById.size() == 3);
        return true;
    });
    s.step("each settler is later seen working at the bench", 180.0, [](ScenarioCtx& c) {
        static Seen seen;
        static bool said = false; if (!said) { said = true; SetWorldTime(1350.0); printf("DIAG STEP work start T=%.2f wt=%.2f\n", c.T, WorldTime()); }
        const SettlerGoals& goals = Settler_GoalsFor(*c.body);
        if (goals.work.empty()) return false; // missing work goal: keep waiting, do not pass
        for (const Settler& s : Settlers()) {
            if (s.waiting || seen.has(s.netId)) continue;
            if (SettlerSched_For(s.netId).duty != Duty::Work) continue;
            if (SettlerSched_For(s.netId).walking) continue; // still walking: only record once it has arrived at the bench
            if (AlongGround(s.pos.toFloat(), goals.work[0]) < 1.5f) { printf("DIAG WORKSEEN t=%.2f id=%llu\n", c.T, (unsigned long long)s.netId); seen.add(s.netId); } // metres, along the ground
        }
        if (!AllRecorded(seen)) return false;
        // AllRecorded already requires Joined() >= 3 and every non-waiting settler recorded.
        c.check("three settlers work at the bench", seen.size() == 3);
        return true;
    });
}
