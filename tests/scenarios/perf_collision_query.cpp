// perf/collision-query (#5707): what one terrain collision query costs, so a change to how the ground is sampled (terrain
// step 4) shows it. A query is TerrainSurfaceDistance (7 density samples), what Player::collideBody asks per capsule
// sphere; a density sample alone is its solid test. Fixed points around seed 42's start, 0.25 m off the ground along its
// normal: flat ground, gorge walls and cave floors. One thread. Each point is asked once untimed, then kRepeats times timed:
// the cave lookup keeps one 256 m cell per thread and the points lie cells apart, so a single call each would time mostly
// that refill, which a player standing in one cell does not pay. The median of 5 passes.
// Reported only (timing is meaningful on a quiet -O3 build).
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include "raymath.h"
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

SCENARIO("perf/collision-query") {
    s.tags = { "terrain", "perf" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 300.0;
    s.record = false;
    s.step("settle", 120.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T >= 1.0 && WorldIdle(); });
    s.step("collision queries", 150.0, [](ScenarioCtx& c) {
        if (!c.field || !c.body) { c.fail("no planet"); return true; }
        const PlanetField& pf = *c.field;
        Planetoid& body = *c.body;
        const Vector3 home = pf.findSpawnDir(body.seed);
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), t2 = Vector3CrossProduct(t1, home);
        auto dirAt = [&](float a, float b) { return Vector3Normalize(Vector3Add(home, Vector3Add(Vector3Scale(t1, a / pf.radius), Vector3Scale(t2, b / pf.radius)))); };
        auto solid = [&](Vector3 p) { return body.densityAt(p) >= ISO_LEVEL; };
        // The first ground (air above solid) along `dir` between radii `from` and `to`, to a few mm. `underRock`: only air
        // with rock above it counts (a cave; without this, ground that lies below `from` in the open would pass for one).
        auto ground = [&](Vector3 dir, float from, float to, Vector3& out, bool underRock) {
            bool air = false, rock = false;
            for (float r = from; r > to; r -= 0.5f) {
                if (!solid(Vector3Scale(dir, r))) { air = rock || !underRock; continue; }
                rock = true;
                if (!air) continue;
                float lo = r, hi = r + 0.5f; // lo solid, hi air
                for (int i = 0; i < 8; ++i) { const float m = 0.5f * (lo + hi); (solid(Vector3Scale(dir, m)) ? lo : hi) = m; }
                out = Vector3Scale(dir, hi);
                return true;
            }
            return false;
        };
        // The query centre: 0.25 m out of the ground along its normal.
        auto offGround = [&](Vector3 p, Vector3& out) {
            constexpr float e = 0.25f;
            const Vector3 g = { body.densityAt({ p.x + e, p.y, p.z }) - body.densityAt({ p.x - e, p.y, p.z }),
                                body.densityAt({ p.x, p.y + e, p.z }) - body.densityAt({ p.x, p.y - e, p.z }),
                                body.densityAt({ p.x, p.y, p.z + e }) - body.densityAt({ p.x, p.y, p.z - e }) };
            if (Vector3Length(g) < 1e-5f) return false;
            out = Vector3Subtract(p, Vector3Scale(Vector3Normalize(g), 0.25f));
            return true;
        };

        constexpr float kHalf = 1500.0f, kStep = 10.0f; // m
        constexpr int kPoints = 200;                    // per kind, at most
        const char* kName[3] = { "flat", "gorge wall", "cave" };
        std::vector<Vector3> found[3]; // flat and wall: directions; cave: ground points
        for (float a = -kHalf; a <= kHalf; a += kStep)
            for (float b = -kHalf; b <= kHalf; b += kStep) {
                const Vector3 d = dirAt(a, b);
                const float h = pf.elevation(d);
                const float slope = hypotf(pf.elevation(dirAt(a + 2.0f, b)) - h, pf.elevation(dirAt(a, b + 2.0f)) - h) / 2.0f;
                if (slope < 0.1f) found[0].push_back(d);
                else if (slope > 1.2f) found[1].push_back(d); // steeper than 50 degrees
                // Caves: a coarser grid, a floor under at least 3 m of the surface.
                Vector3 p;
                if (fmodf(a + kHalf, 30.0f) == 0.0f && fmodf(b + kHalf, 30.0f) == 0.0f &&
                    ground(d, pf.radius + h - 3.0f, pf.radius + h - 50.0f, p, true))
                    found[2].push_back(p);
            }

        double sum = 0.0; // (keeps the calls from being dropped)
        for (int k = 0; k < 3; ++k) {
            std::vector<Vector3> local, world;
            const size_t stride = std::max<size_t>(1, found[k].size() / kPoints);
            for (size_t i = 0; i < found[k].size() && (int)local.size() < kPoints; i += stride) {
                Vector3 p = found[k][i], q;
                if (k < 2) {
                    const float r = pf.radius + pf.elevation(p);
                    if (!ground(p, r + 30.0f, r - 30.0f, p, false)) continue;
                }
                if (offGround(p, q)) local.push_back(q);
            }
            for (const Vector3& p : local) world.push_back(body.toWorld(p));
            if (!c.check(std::string(kName[k]) + " points", !local.empty(), TextFormat("%d", (int)local.size()))) continue;
            constexpr int kRepeats = 16;
            double query[5], sample[5];
            int contacts = 0, inSolid = 0;
            for (int pass = 0; pass < 5; ++pass) {
                contacts = inSolid = 0;
                double querySec = 0.0, sampleSec = 0.0;
                for (size_t i = 0; i < world.size(); ++i) {
                    float dist; Vector3 n;
                    if (TerrainSurfaceDistance(body, world[i], dist, n)) ++contacts; // untimed: fills the cell
                    const double t0 = GetTime(); // wall-clock: a metric (the cost per query)
                    for (int r = 0; r < kRepeats; ++r)
                        if (TerrainSurfaceDistance(body, world[i], dist, n)) sum += dist;
                    const double t1s = GetTime(); // wall-clock: a metric
                    int hits = 0;
                    for (int r = 0; r < kRepeats; ++r) hits += solid(local[i]) ? 1 : 0;
                    const double t2s = GetTime(); // wall-clock: a metric
                    inSolid += hits > 0 ? 1 : 0;
                    querySec += t1s - t0;
                    sampleSec += t2s - t1s;
                }
                query[pass] = querySec * 1e6 / (double)(world.size() * kRepeats);
                sample[pass] = sampleSec * 1e6 / (double)(local.size() * kRepeats);
            }
            std::sort(query, query + 5); std::sort(sample, sample + 5);
            c.metric(std::string("collision us per query (") + kName[k] + ")", query[2], "us");
            c.metric(std::string("density us per sample (") + kName[k] + ")", sample[2], "us");
            // The same points on every run: equal counts say two runs timed the same queries.
            c.note(TextFormat("%s: %d points (%d with a normal, %d in solid), %.2f us per query, %.2f us per sample",
                              kName[k], (int)local.size(), contacts, inSolid, query[2], sample[2]));
        }
        c.note(TextFormat("distance sum %.3f", sum));
        return true;
    });
}
