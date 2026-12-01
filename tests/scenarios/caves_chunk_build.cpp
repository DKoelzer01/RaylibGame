// caves/chunk-build (#2070 step 7): what a whole chunk build costs in each cave depth band (shallow, middle, deep), now
// that caves reach the mantle and deep chunks are no longer empty. BuildChunkMesh (density, edits, marching cubes,
// materials; CPU, one thread) on chunks at cave passages and on chunks in plain rock, at the finest level and two levels
// up: the build's own times, the vertices and how many chunks have a mesh at all.
// The budget #2070 sets: deep chunks no slower than today's shallow chunks with caves.
// Reported only (timing is meaningful on a quiet -O3 build: tools/slot.sh quiet, -DRAYLIBGAME_FAST_BUILD=OFF).
#include "depthtable.h"
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include "raymath.h"
#include <algorithm>
#include <cmath>
#include <random>
#include <string>
#include <vector>

namespace {
constexpr int kChunksPer = 16;        // chunks per band, level and set
constexpr int kLevels[] = { 0, 2 };   // the finest level and two up (4x the stride)
constexpr const char* kBands[] = { "shallow", "middle", "deep" };
}

SCENARIO("caves/chunk-build") {
    s.tags = { "caves", "perf" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 300.0;
    s.step("settle", 60.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); return c.T >= 1.0 && WorldIdle(); });
    s.step("chunks by band", 200.0, [](ScenarioCtx& c) {
        if (!c.field || !c.body || !c.body->edits) { c.fail("no planet"); return true; }
        const PlanetField& pf = *c.field;
        const Vector3 home = pf.findSpawnDir(c.body->seed);
        auto depth = [&](Vector3 p) { return pf.radius + pf.elevation(Vector3Normalize(p)) - Vector3Length(p); };
        const float bandLo[3] = { kDepth.shallow, kDepth.middle, kDepth.deep }, bandHi[3] = { kDepth.middle, kDepth.deep, 1e9f };
        // The cave graph in a cube round the column from the ground to the mantle under the start (as caves/walk-to-mantle).
        const float toMantle = pf.radius - pf.mantleRadiusValue();
        const float half = std::max(1200.0f, 0.5f * toMantle + 100.0f);
        const Vector3 mid = Vector3Scale(home, pf.radius - 0.5f * toMantle);
        std::vector<PlanetField::CaveSpan> spans;
        pf.caveSpansNear(Vector3SubtractValue(mid, half), Vector3AddValue(mid, half), spans);
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), t2 = Vector3CrossProduct(t1, home);
        int built = 0, ungridded = 0;
        for (int b = 0; b < 3; ++b) {
            // At caves: the middles of the band's passages, evenly picked. In rock: the same places at every band, halfway down it.
            std::vector<Vector3> all, set[2];
            for (const auto& sp : spans) {
                const Vector3 m = Vector3Scale(Vector3Add(sp.a, sp.b), 0.5f);
                const float d = depth(m);
                if (sp.kind == 0 && d >= bandLo[b] && d < bandHi[b]) all.push_back(m);
            }
            const int n = std::min((int)all.size(), kChunksPer);
            for (int i = 0; i < n; ++i) set[0].push_back(all[(size_t)i * all.size() / (size_t)n]);
            std::mt19937 rng(2070);
            std::uniform_real_distribution<float> u(-1.0f, 1.0f);
            for (int i = 0; i < kChunksPer; ++i) {
                const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Add(Vector3Scale(t1, 1000.0f * u(rng) / pf.radius), Vector3Scale(t2, 1000.0f * u(rng) / pf.radius))));
                const float ground = pf.radius + pf.elevation(d);
                const float hi = b == 2 ? ground - pf.mantleRadiusValue() : bandHi[b];
                set[1].push_back(Vector3Scale(d, ground - 0.5f * (bandLo[b] + hi)));
            }
            for (int level : kLevels)
                for (int k = 0; k < 2; ++k) {
                    double buildMs = 0.0, sampleMs = 0.0, verts = 0.0, sky = 0.0; // sky: the vertices' sky term summed (an A/B of a lighting term compares it)
                    int meshed = 0, overflow = 0;
                    // (#2744) What the game's GPU path still does on a worker: the height grid (prepareBlock, timed cold here, so
                    // the build's own density time below finds its nodes cached) and the cave segment list; and the chunks that
                    // take the whole CPU path (no height grid: under the lowest ground, or over the GPU's segment cap).
                    double prepMs = 0.0, segMs = 0.0, segs = 0.0;
                    int cpuPath = 0;
                    for (const Vector3& p : set[k]) {
                        ChunkMeshData m;
                        m.key = { level, 0, 0, 0 };
                        const float size = m.key.size();
                        m.key.x = (int)floorf(p.x / size); m.key.y = (int)floorf(p.y / size); m.key.z = (int)floorf(p.z / size);
                        {
                            const ChunkBlock blk = ChunkBlockOf(m.key);
                            PlanetField::BlockGrid g;
                            std::vector<float> cav;
                            const double p0 = GetTime(); // wall-clock: a metric (the height grid's cost)
                            const bool gridded = pf.prepareBlock(blk.origin, blk.stride, blk.E, blk.footprint, g);
                            const double p1 = GetTime(); // wall-clock: a metric (the segment list's cost)
                            const bool underCap = pf.blockCaveSegs(blk.origin, blk.stride, blk.E, blk.footprint, cav, PlanetField::kGpuCaveSegsMax);
                            segMs += (GetTime() - p1) * 1000.0; // wall-clock: a metric
                            prepMs += (p1 - p0) * 1000.0;
                            segs += (double)(cav.size() / 24);
                            cpuPath += !gridded || !underCap;
                            ungridded += !gridded;
                        }
                        BuildChunkMesh(pf, *c.body->edits, m);
                        buildMs += m.buildMs; sampleMs += m.sampleMs; verts += (double)(m.positions.size() / 3);
                        meshed += !m.positions.empty(); overflow += m.overflow;
                        for (size_t v = 3; v < m.tangents.size(); v += 4) sky += m.tangents[v];
                    }
                    const int cnt = (int)set[k].size();
                    built += cnt;
                    const double div = cnt > 0 ? (double)cnt : 1.0;
                    const std::string at = TextFormat("%s L%d %s", kBands[b], level, k == 0 ? "at caves" : "in rock");
                    c.metric(at + " build ms", buildMs / div, "ms");
                    c.metric(at + " sample ms", sampleMs / div, "ms");
                    c.metric(at + " vertices", verts / div, "");
                    c.metric(at + " chunks with a mesh", meshed, "");
                    c.metric(at + " sky term summed over the vertices", sky, "");
                    c.note(TextFormat("%s: %d chunks, %d with a mesh (%d over 65535 vertices); build %.2f ms of which density %.2f ms; %.0f vertices a chunk",
                                      at.c_str(), cnt, meshed, overflow, buildMs / div, sampleMs / div, verts / div));
                    c.metric(at + " mesh ms (after the density)", (buildMs - sampleMs) / div, "ms");
                    c.metric(at + " height grid ms (cold)", prepMs / div, "ms");
                    c.metric(at + " cave segment list ms", segMs / div, "ms");
                    c.metric(at + " cave segments", segs / div, "");
                    c.metric(at + " chunks on the CPU path", cpuPath, "");
                    c.note(TextFormat("%s: mesh %.2f ms after the density; height grid %.2f ms (cold), segment list %.2f ms, %.1f segments a chunk; %d of %d on the CPU path",
                                      at.c_str(), (buildMs - sampleMs) / div, prepMs / div, segMs / div, segs / div, cpuPath, cnt));
                }
        }
        // (#2744) Every chunk here lies between the ground and the mantle: none may miss the height grid (the whole CPU path).
        c.check("chunks without a height grid (0)", ungridded == 0, std::to_string(ungridded));
        c.check("chunks built (>= half)", built * 2 >= 3 * 2 * 2 * kChunksPer, std::to_string(built));
        return true;
    });
}
