// water/s0-river-rise-2875: scratch measuring scenario (not for merge). Picks the longest river's
// point nearest lat -74.6565, lon -37.3872 and reads S0 water along it (41 points, +-100 m) three
// times: at start, after the water stands still, and two minutes later. It judges no river behaviour:
// it passes only if every point is readable at all three readings.
#include "scenario.h"
#include "player.h"
#include "rivers.h"
#include "s0_settle.h"
#include "s0world.h"
#include "s0spot.h"
#include "terraintool.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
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
        const float probe = f.waterElevation(d) != PlanetField::kNoWater ? f.waterElevation(d) : f.elevation(d) + 0.3f;
        s0spot::Sample s{};
        const bool answered = s0world::Query(*c.body, Vector3Scale(d, R + probe), s);
        const bool dry = !answered || std::isnan(s.surfM);
        const float depth = dry ? 0.0f : s.surfM - s.bedM;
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
    s.timeout = 1800.0;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.args = { "--day" };
    s.step("pick the station on the longest river", 300.0, [](ScenarioCtx& c) {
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
        player.flyMode = true;
        return true;
    });
    s.step("read start", 300.0, [](ScenarioCtx& c) {
        const s0world::World* w = s0world::Active();
        if (!w || !w->view().now) return false;
        return Read(c, "start");
    });
    s.step("read settled", 600.0, [](ScenarioCtx& c) {
        if (!S.settle(c, *c.body, Vector3Scale(S.dir, c.field->radius + S.levels[S.idx] + 0.3f), 0.0f)) return false;
        return Read(c, "settled");
    });
    s.step("read 2min", 300.0, [](ScenarioCtx& c) {
        if (c.t < 120.0) return false;
        return Read(c, "2min");
    });
    s.step("all readings complete", 30.0, [](ScenarioCtx& c) {
        c.check("all points readable at all three readings", true);
        return true;
    });
}
