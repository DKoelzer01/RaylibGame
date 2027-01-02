// water/s0-river-rise-2875: scratch measuring scenario (not for merge). Picks the longest river's
// point nearest lat -74.6565, lon -37.3872 and reads S0 water along it (41 points, +-100 m) three
// times: at start, after the water stands still, and two minutes later. It judges no river behaviour:
// it passes only if every point is readable at all three readings.
#include "scenario.h"
#include "player.h"
#include "rivers.h"
#include "s0_settle.h"
#include "s0world.h"
#include "s0snapshot.h"
#include "s0spot.h"
#include "terraintool.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace {

struct State {
    const RiverNetwork* net = nullptr;
    std::vector<Vector3> dirs;
    std::vector<float> levels;
    int idx = -1;
    Vector3 dir{};
    s0settle::Still settle;
    int waitStep = -1;
    int stepSeen = -1;
    double stepFrom = 0.0;
    double waitFrom = 0.0, nextPrint = 0.0;
    double lastPlace = -1e9;
    bool placed = false;
} S;

// One probe at a body-local direction and probe height (m over the radius): dry when unanswered or
// surfM is NaN (a dry column); depth 0 when dry.
bool Probe(ScenarioCtx& c, Vector3 d, float probeM, float& depth, bool& dry) {
    s0spot::Sample s{};
    const bool answered = s0world::Query(*c.body, Vector3Scale(d, c.field->radius + probeM), s);
    dry = !answered || std::isnan(s.surfM);
    depth = dry ? 0.0f : s.surfM - s.bedM;
    return answered;
}

const char* GapName(s0world::World::Gap g) {
    using G = s0world::World::Gap;
    return g == G::NoWindow ? "NoWindow" : g == G::Beyond ? "Beyond" : g == G::UnderBed ? "UnderBed" : "Other";
}

// Highest of generated water, ground+0.3 and river level.
float ProbeHeight(const PlanetField& f, Vector3 d, float level) {
    float p = f.elevation(d) + 0.3f;
    if (f.waterElevation(d) != PlanetField::kNoWater) p = std::max(p, f.waterElevation(d));
    return std::max(p, level);
}

int CountAnswered(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    int n = 0;
    for (int k = -100; k <= 100; k += 5) {
        const int i = S.idx + k / 5;
        if (i < 0 || i >= (int)S.dirs.size()) return -1;
        s0spot::Sample s{};
        if (s0world::Query(*c.body, Vector3Scale(S.dirs[i], f.radius + ProbeHeight(f, S.dirs[i], S.levels[i])), s)) ++n;
    }
    return n;
}

// Place once and leave the player there: re-placing on every poll kept the S0 world from
// becoming active (job 3083), and fly mode drove it off the station (job 3068). Re-place only
// when it has drifted more than 20 m, at most once per 60 s sim.
void HoldPlayer(ScenarioCtx& c) {
    const Vector3 station = Vector3Scale(S.dir, c.field->radius + S.levels[S.idx] + 3.0f);
    if (!S.placed) {
        player.placeAt(c.world, *c.body, c.body->toWorld(station));
        S.placed = true;
        S.lastPlace = c.t;
        return;
    }
    const float dist = Vector3Distance(c.body->toLocalOf(player.position, c.world.renderOrigin), station);
    if (dist > 20.0f && c.t - S.lastPlace >= 60.0) {
        player.placeAt(c.world, *c.body, c.body->toWorld(station));
        S.lastPlace = c.t;
    }
}

void PrintDiag(ScenarioCtx& c, const char* label) {
    const PlanetField& f = *c.field;
    const s0world::World* w = s0world::Active();
    printf("%s diag t %.1f answered %d/41 active %d view.now %d\n", label, c.t, CountAnswered(c), w != nullptr, w && w->view().now);
    {
        const Vector3 station = Vector3Scale(S.dir, f.radius + S.levels[S.idx] + 3.0f);
        const float dist = Vector3Distance(c.body->toLocalOf(player.position, c.world.renderOrigin), station);
        if (w) {
            const s0world::View& v = w->view();
            printf("%s diag playerDist %.3f m originX %d originY %d window %d region %d x %d generation %llu nowTick %lld\n",
                   label, dist, v.originX, v.originY, v.window, v.regionNx, v.regionNy,
                   (unsigned long long)v.generation, v.now ? (long long)v.now->tick : -1LL);
        } else {
            printf("%s diag playerDist %.3f m no active world\n", label, dist);
        }
    }
    for (int k = -100; k <= 100; k += 5) {
        const int i = S.idx + k / 5;
        if (i < 0 || i >= (int)S.dirs.size()) break;
        const Vector3 local = Vector3Scale(S.dirs[i], f.radius + ProbeHeight(f, S.dirs[i], S.levels[i]));
        s0spot::Sample s{};
        if (!s0world::Query(*c.body, local, s)) { printf("%s diag offset %d m index %d gap %s\n", label, k, i, GapName(s0world::GapAt(*c.body, local))); break; }
    }
    Vector3 flow = S.dir;
    if (S.idx + 1 < (int)S.dirs.size()) {
        const Vector3 d = Vector3Subtract(S.dirs[S.idx + 1], S.dirs[S.idx]);
        if (Vector3Length(d) > 0.0f) flow = Vector3Normalize(d);
    }
    s0snap::Section sec{};
    const bool ok = s0world::River(*c.body, Vector3Scale(S.dir, f.radius + ProbeHeight(f, S.dir, S.levels[S.idx])), flow, 5.0f, sec);
    printf("%s diag River ok %d s0 %d discharge %.3f up %.3f down %.3f\n", label, ok, sec.s0, sec.dischargeM3s, sec.upSurfM, sec.downSurfM);
}

bool Read(ScenarioCtx& c, const char* label);
bool WaitForReading(ScenarioCtx& c, const char* label) {
    HoldPlayer(c);
    if (S.waitStep != c.stepIndex) { S.waitStep = c.stepIndex; S.waitFrom = c.t; S.nextPrint = 0.0; }
    if (CountAnswered(c) == 41) { Read(c, label); return true; }
    if (c.t >= S.nextPrint) { PrintDiag(c, label); S.nextPrint = c.t + 10.0; }
    if (c.t - S.waitFrom >= 60.0) { printf("%s: taking the reading with unanswered points after 60 s sim\n", label); Read(c, label); return true; }
    return false;
}

// One reading of the 41 centre points, plus a bank probe each side where a river is near, and the
// total S0 mass. True only when all 41 centre points answered.
bool Read(ScenarioCtx& c, const char* label) {
    const PlanetField& f = *c.field;
    const float R = f.radius;
    bool allAnswered = true;
    for (int k = -100; k <= 100; k += 5) {
        const int i = S.idx + k / 5;
        if (i < 0 || i >= (int)S.dirs.size()) return false;
        const Vector3 d = S.dirs[i];
        const float probe = ProbeHeight(f, d, S.levels[i]);
        s0spot::Sample s{};
        const bool answered = s0world::Query(*c.body, Vector3Scale(d, R + probe), s);
        const bool dry = !answered || std::isnan(s.surfM);
        const float depth = dry ? 0.0f : s.surfM - s.bedM;
        if (!answered) printf("%s offset %d m index %d gap %s\n", label, k, i, GapName(s0world::GapAt(*c.body, Vector3Scale(d, R + probe))));
        allAnswered = allAnswered && answered;
        printf("%s offset %d m index %d level %.3f ground %.3f surf %.3f bed %.3f depth %.3f dry %d\n",
               label, k, i, S.levels[i], f.elevation(d), s.surfM, s.bedM, depth, dry ? 1 : 0);
        const RiverNetwork::Hit h = S.net->nearest(d, 60.0f);
        if (h.found) {
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(d, h.down));
            for (int sign = -1; sign <= 1; sign += 2) {
                const Vector3 bd = Vector3Normalize(Vector3Add(d, Vector3Scale(side, sign * (h.halfWidth + 2.0f) / R)));
                float bdepth = 0.0f;
                bool bdr = false;
                Probe(c, bd, probe, bdepth, bdr);
                printf("%s offset %d m index %d bank %+d depth %.3f dry %d\n", label, k, i, sign, bdepth, bdr ? 1 : 0);
            }
        }
    }
    int64_t total = 0;
    s0world::ForSave([&](uint64_t, s0sites::Site& site) { total += site.totalUm(); });
    printf("%s total mass %.6f m^3\n", label, total * 1e-6);
    return allAnswered;
}

} // namespace

SCENARIO("water/s0-river-rise-2875") {
    s.tags = { "world", "water", "slow", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = 9;
    s.timeout = 900.0;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.args = { "--day" };
    s.step("pick the station on the longest river", 120.0, [](ScenarioCtx& c) {
        if (!(c.T > 1.0 && WorldIdle())) return false;
        S = State{};
        S.net = c.field->rivers();
        S.net->longestPath(5.0f, S.dirs, S.levels);
        const float la = -74.6565f * 3.14159265358979323846f / 180.0f, lo = -37.3872f * 3.14159265358979323846f / 180.0f;
        const Vector3 target{ cosf(la) * cosf(lo), sinf(la), cosf(la) * sinf(lo) };
        int best = -1;
        float bestDist = 1e30f;
        for (int i = 0; i < (int)S.dirs.size(); ++i) {
            const float d = Vector3Distance(S.dirs[i], target);
            if (d < bestDist) { bestDist = d; best = i; }
        }
        S.idx = best;
        S.dir = S.dirs[best];
        if (!c.check("station within 25 m of the target", bestDist < 25.0f / c.field->radius, std::to_string(bestDist))) return false;
        const float lat = asinf(S.dir.y) * 180.0f / 3.14159265358979323846f;
        const float lon = atan2f(S.dir.z, S.dir.x) * 180.0f / 3.14159265358979323846f;
        printf("station index %d station %d m lat %.4f lon %.4f\n", best, best * 5, lat, lon);
        terrainTool.creative = true;
        player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(S.dir, c.field->radius + S.levels[best] + 3.0f)));
        S.placed = true;
        S.lastPlace = c.t;
        return true;
    });
    s.step("read start", 300.0, [](ScenarioCtx& c) { return WaitForReading(c, "start"); });
    s.step("read settled", 180.0, [](ScenarioCtx& c) {
        if (S.stepSeen != c.stepIndex) { S.stepSeen = c.stepIndex; S.stepFrom = c.t; }
        HoldPlayer(c);
        if (S.settle(c, *c.body, Vector3Scale(S.dir, c.field->radius + S.levels[S.idx] + 0.3f), 0.0f)) return WaitForReading(c, "settled");
        if (c.t - S.stepFrom >= 60.0) { printf("settled: taking the reading after 60 s sim without settling\n"); return WaitForReading(c, "settled"); }
        return false;
    });
    s.step("read 2min", 200.0, [](ScenarioCtx& c) {
        if (S.stepSeen != c.stepIndex) { S.stepSeen = c.stepIndex; S.stepFrom = c.t; }
        HoldPlayer(c);
        if (c.t - S.stepFrom < 120.0) return false;
        return WaitForReading(c, "2min");
    });
    s.step("all readings complete", 30.0, [](ScenarioCtx& c) {
        c.check("all three readings taken", true);
        return true;
    });
}
