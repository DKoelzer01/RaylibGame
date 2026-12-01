// perf/teleport-refine (#2723): after a jump (teleport, respawn, fast flight), how long the terrain at the eye stays coarse.
// Six jumps 4 km from the start (one every 60 degrees of bearing), each from an idle world, the eye 2 m over the ground
// looking level. Per jump: the wall time until the finest node (level 0) holding the eye is drawn, and that node's trip
// through the build pipeline (World_TraceNode: request, prep, GPU queue, GPU done, meshed, uploaded) with the GPU density
// queue and upload backlog peaks and the frames the upload back-pressure held new GPU batches. Playtest 2026-11-30: ~2.8 s
// at level 4 (4 m between samples) before level 0 under the eye; a 4 m cave or a small shape is missing meanwhile.
#include "scenario.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>
#include <vector>

namespace {
constexpr int kJumps = 6;
constexpr float kJumpDist = 4000.0f, kEyeHeight = 2.0f, kGiveUp = 20.0f; // m, m, wall s
struct Jump {
    Vector3 eye{}, target{}, up{}; bool started = false; double drawn0 = -1.0, settled0 = -1.0, near0 = -1.0; int coarsest = 0;
    double reached[10] = { -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 }, settled[10] = { -1, -1, -1, -1, -1, -1, -1, -1, -1, -1 };
};
struct State { Jump jumps[kJumps]; std::vector<double> drawn, settled, nearGround, uploaded; } S;

// The level of the coarsest drawn node holding the eye (-1: none drawn there). withFading false: nodes fading out (the LOD
// cross-fade, #243, 0.35 s of dissolve into their replacement) don't count, i.e. the level the eye is switching to (#2802).
int DrawnLevelAt(const Planetoid& p, Vector3 eye, bool withFading = true) {
    int level = -1;
    for (const Chunk* ch : p.drawList) {
        if (!withFading && ch->fadeOut) continue;
        const Vector3 lo = ch->key.origin();
        const float s = ch->key.size();
        if (eye.x < lo.x || eye.y < lo.y || eye.z < lo.z || eye.x >= lo.x + s || eye.y >= lo.y + s || eye.z >= lo.z + s) continue;
        level = std::max(level, ch->key.level);
    }
    return level;
}

// (#2802) The ground round the eye: the coarsest level drawn (fading nodes left out) at 9 points 2 m under the eye, 8 m
// apart. Level 0 everywhere = the grass and small shapes the player stands among are in (grass grows on the finest nodes
// only); the eye's own node can be in long before its neighbours.
int NearGroundLevel(const Planetoid& p, const Jump& J) {
    const Vector3 ground = Vector3Subtract(J.eye, Vector3Scale(J.up, kEyeHeight));
    const Vector3 a = Vector3Normalize(Vector3CrossProduct(J.up, fabsf(J.up.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 b = Vector3CrossProduct(J.up, a);
    int level = -1;
    for (int i = -1; i <= 1; ++i)
        for (int k = -1; k <= 1; ++k) {
            const int lv = DrawnLevelAt(p, Vector3Add(ground, Vector3Add(Vector3Scale(a, 8.0f * i), Vector3Scale(b, 8.0f * k))), false);
            if (lv < 0) return 99; // nothing drawn there (a gap) yet
            level = std::max(level, lv);
        }
    return level;
}

double Median(std::vector<double> v) {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    return v[v.size() / 2];
}
}

SCENARIO("perf/teleport-refine") {
    s.tags = { "perf", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--preload", "300" }; // the preload ring as in play: its builds share the queues
    s.record = false;                 // a recording fixes the frame time: the wall clock is what a player waits
    s.timeout = 400.0;

    s.step("settle", 90.0, [](ScenarioCtx& c) {
        c.waitingFor("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        const float R = c.field->radius;
        const Vector3 home = c.spawnDirLocal();
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(home, fabsf(home.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
        const Vector3 t2 = Vector3CrossProduct(home, t1);
        for (int j = 0; j < kJumps; ++j) {
            const float a = (float)j * 2.0f * PI / (float)kJumps;
            const Vector3 head = Vector3Add(Vector3Scale(t1, cosf(a)), Vector3Scale(t2, sinf(a)));
            const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Scale(head, kJumpDist / R)));
            const float ground = std::max(c.field->elevation(d), 0.0f); // (over the sea: on the water)
            Jump& J = S.jumps[j];
            J.up = d;
            J.eye = Vector3Scale(d, R + ground + kEyeHeight);
            const Vector3 ahead = Vector3Normalize(Vector3Add(d, Vector3Scale(head, 60.0f / R)));
            J.target = Vector3Scale(ahead, R + std::max(c.field->elevation(ahead), 0.0f) + kEyeHeight);
        }
        return true;
    });
    for (int j = 0; j < kJumps; ++j) {
        s.step("idle before jump " + std::to_string(j), 60.0, [](ScenarioCtx& c) {
            c.waitingFor("an idle world");
            return c.t > 0.5 && WorldIdle();
        });
        s.step("jump " + std::to_string(j), 60.0, [j](ScenarioCtx& c) {
            Jump& J = S.jumps[j];
            if (!J.started) {
                J.started = true;
                // RAYLIBGAME_TRACE_LEVEL=L traces the level-L node holding the eye instead of the leaf (#2802: which level waits).
                const char* tl = getenv("RAYLIBGAME_TRACE_LEVEL");
                const int L = tl ? std::clamp(atoi(tl), 0, 9) : 0;
                const float sz = NodeKey{ L, 0, 0, 0 }.size();
                World_TraceNode(c.body->id, NodeKey{ L, (int)floorf(J.eye.x / sz), (int)floorf(J.eye.y / sz), (int)floorf(J.eye.z / sz) });
            }
            c.camera(J.eye, J.target, J.up);
            c.waitingFor("the finest node at the eye drawn");
            const int lv = DrawnLevelAt(*c.body, J.eye);
            if (J.drawn0 < 0.0) J.coarsest = std::max(J.coarsest, lv);
            for (int L = std::max(lv, 0); L < 10; ++L) if (lv >= 0 && J.reached[L] < 0.0) J.reached[L] = c.wall; // wall-clock: the metric is what a player waits
            if (lv == 0 && J.drawn0 < 0.0) J.drawn0 = c.wall; // wall-clock: the metric
            const int sv = DrawnLevelAt(*c.body, J.eye, false);
            for (int L = std::max(sv, 0); L < 10; ++L) if (sv >= 0 && J.settled[L] < 0.0) J.settled[L] = c.wall; // wall-clock: the metric
            if (sv == 0 && J.settled0 < 0.0) J.settled0 = c.wall; // wall-clock: the metric
            if (J.near0 < 0.0 && NearGroundLevel(*c.body, J) == 0) J.near0 = c.wall; // wall-clock: the metric
            const NodeTrace tr = World_NodeTrace();
            const bool gaveUp = c.wall > kGiveUp; // wall-clock: a give-up bound on that metric
            if (!(gaveUp || (J.drawn0 >= 0.0 && J.near0 >= 0.0 && tr.uploaded >= 0.0))) return false;
            const double drawn = J.drawn0 >= 0.0 ? J.drawn0 : kGiveUp;
            S.drawn.push_back(drawn);
            S.settled.push_back(J.settled0 >= 0.0 ? J.settled0 : kGiveUp);
            S.nearGround.push_back(J.near0 >= 0.0 ? J.near0 : kGiveUp);
            S.uploaded.push_back(tr.uploaded >= 0.0 ? tr.uploaded : kGiveUp);
            c.note(TextFormat("jump %d: drawn level at the eye <= 6 after %.2f s, <= 4 %.2f, <= 2 %.2f, <= 1 %.2f", j, J.reached[6], J.reached[4], J.reached[2], J.reached[1]));
            c.note(TextFormat("jump %d: not counting fading nodes: <= 6 after %.2f s, <= 4 %.2f, <= 2 %.2f, <= 1 %.2f, 0 %.2f; the ground 8 m round the eye all level 0 after %.2f s", j, J.settled[6], J.settled[4], J.settled[2], J.settled[1], J.settled0, J.near0));
            c.note(TextFormat("jump %d: level 0 drawn at the eye after %.2f s (coarsest drawn there meanwhile: level %d)%s; its node: requested %.3f (priority %.1f, %d requests), prep %.3f, GPU queued %.3f, GPU done %.3f, meshed %.3f, uploaded %.3f s%s; GPU queue peak %d, upload backlog peak %d, %d held frames",
                              j, drawn, J.coarsest, gaveUp ? " GAVE UP" : "", tr.request, tr.priority, tr.requests, tr.prep, tr.gpuQueued, tr.gpuDone, tr.meshed, tr.uploaded,
                              tr.cpuPath ? " (CPU path)" : "", tr.gpuQueuePeak, tr.uploadBacklogPeak, tr.holdFrames));
            return true;
        });
    }
    s.step("report", 1.0, [](ScenarioCtx& c) {
        c.metric("eye's level 0 drawn after a jump (median)", Median(S.drawn), "s");
        c.metric("eye's level 0 drawn after a jump (worst)", S.drawn.empty() ? 0.0 : *std::max_element(S.drawn.begin(), S.drawn.end()), "s");
        c.metric("eye's level 0 drawn after a jump, fading nodes not counted (median)", Median(S.settled), "s");
        c.metric("ground 8 m round the eye all level 0 after a jump (median)", Median(S.nearGround), "s");
        c.metric("eye's level-0 node uploaded after a jump (median)", Median(S.uploaded), "s");
        // GUESS (#2723): 2.5-6.3 s worst before the bridges, 1.2 s with them (this PC, -O1); a regression past 2 s fails.
        // (#2802: medians 0.4-0.9 s with no cross-fade after a jump, but the worst jump reached 1.7-4 s while another build ran.)
        c.timingLt("eye's level 0 drawn after a jump, worst (s)", S.drawn.empty() ? kGiveUp : *std::max_element(S.drawn.begin(), S.drawn.end()), 2.0);
        return true;
    });
}
