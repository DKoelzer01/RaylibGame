// civ/settlers-routine: three settlers arrive at a founded plot with three distinct beds and one bench, then the
// game's own schedule walks each to its own bed at night and to the bench by day. Nothing is called by hand: only
// the arrival timer is made due, as civ/hamlet does; duties, routes and arrivals run from the game tick.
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

namespace {

int Joined() {
    int n = 0;
    for (const Settler& s : Settlers()) n += s.waiting ? 0 : 1;
    return n;
}

// Records which settlers have been seen in a duty, keyed by netId so a settler is counted once however often it polls.
struct Seen {
    std::set<uint64_t> ids;
    void record(uint64_t id) { ids.insert(id); }
    bool all(int n) const { return (int)ids.size() >= n; }
};

// Like Seen, but also remembers which bed (goal index) each settler was seen asleep in.
struct BedSeen {
    std::map<uint64_t, int> byId; // netId -> nearest bed goal index
    void record(uint64_t id, int bed) { byId[id] = bed; }
    bool all(int n) const { return (int)byId.size() >= n; }
    bool distinct(int n) const {
        std::set<int> beds;
        for (const auto& [id, bed] : byId) beds.insert(bed);
        return (int)beds.size() >= n;
    }
};

} // namespace

SCENARIO("civ/settlers-routine") {
    s.tags = { "world", "civ" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 600.0;
    s.step("a founded plot with three beds and one bench", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle() || Settlers().empty()) return false;
        const Vector3 d = c.spawnDirLocal();
        const Vector3 ground = Vector3Scale(d, c.field->radius + c.field->elevation(d) + 0.05f);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(ground, 0.0f, true);
        PlotSet::MarkFounded(*plot); // the player's base
        // Open parts, no rooms: the A* route stays on open ground to each goal.
        plot->place(Part{ PartType::Bed, { 0, 0, 0 }, 0, 0 });
        plot->place(Part{ PartType::Bed, { 16, 0, 0 }, 0, 0 });
        plot->place(Part{ PartType::Bed, { 32, 0, 0 }, 0, 0 });
        plot->place(Part{ PartType::Bench, { 8, 0, 8 }, 0, 0 });
        const SettlerGoals& goals = Settler_GoalsFor(*c.body);
        c.check("three distinct bed goals", goals.bed.size() == 3);
        c.check("one work goal", goals.work.size() == 1);
        c.check("no non-waiting settler yet", Joined() == 0);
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
        static BedSeen seen;
        const SettlerGoals& goals = Settler_GoalsFor(*c.body);
        if (goals.bed.empty()) return false; // keep waiting: a missing bed goal is not a pass
        static double nextLog = 0.0;
        if (c.T >= nextLog) {
            nextLog = c.T + 10.0;
            for (const Vector3& b : goals.bed) printf("DIAG bed %.2f %.2f %.2f\n", b.x, b.y, b.z);
            for (const Settler& s : Settlers()) {
                const SettlerSched& sc = SettlerSched_For(s.netId);
                const Vector3 p = s.pos.toFloat();
                printf("DIAG t=%.0f id=%llu wait=%d duty=%d pos %.2f %.2f %.2f walk=%d path=%d goal %.2f %.2f %.2f d=%.2f %.2f %.2f\n", c.T,
                    (unsigned long long)(s.netId & 0xffff), (int)s.waiting, (int)sc.duty, p.x, p.y, p.z, (int)sc.walking, (int)sc.path.size(),
                    sc.pathGoal.x, sc.pathGoal.y, sc.pathGoal.z, Vector3Distance(p, goals.bed[0]),
                    goals.bed.size() > 1 ? Vector3Distance(p, goals.bed[1]) : -1.0f, goals.bed.size() > 2 ? Vector3Distance(p, goals.bed[2]) : -1.0f);
            }
        }
        for (const Settler& s : Settlers()) {
            if (s.waiting) continue; // re-record: all three start beside the first bed, and only settle into distinct beds once walked
            if (SettlerSched_For(s.netId).duty != Duty::Sleep) continue;
            int nearest = -1; float best = 1.0f; // 1.0 m: within reach of the bed goal
            for (int i = 0; i < (int)goals.bed.size(); ++i) {
                const float dist = Vector3Distance(s.pos.toFloat(), goals.bed[i]);
                if (dist < best) { best = dist; nearest = i; }
            }
            if (nearest >= 0) seen.record(s.netId, nearest);
        }
        // All three may first poll beside the first bed before walking apart, so do not finish
        // until each settler has been re-recorded at a pairwise-distinct bed.
        if (!seen.all(3) || !seen.distinct(3)) return false;
        std::set<int> beds;
        for (const auto& [id, bed] : seen.byId) beds.insert(bed);
        c.check("three settlers seen asleep", seen.all(3));
        c.check("the three beds are pairwise distinct", beds.size() == 3);
        return true;
    });
    s.step("each settler is later seen working at the bench", 180.0, [](ScenarioCtx& c) {
        static Seen seen;
        const SettlerGoals& goals = Settler_GoalsFor(*c.body);
        if (goals.work.empty()) return false; // keep waiting: a missing work goal is not a pass
        for (const Settler& s : Settlers()) {
            if (s.waiting || seen.ids.count(s.netId)) continue;
            if (SettlerSched_For(s.netId).duty != Duty::Work) continue;
            if (Vector3Distance(s.pos.toFloat(), goals.work[0]) <= 1.0f) // 1.0 m: within reach of the bench
                seen.record(s.netId);
        }
        if (!seen.all(3)) return false;
        c.check("three settlers seen working at the bench", seen.all(3));
        return true;
    });
}
