// world/s0-window-soak (#5655 step 5): the moving S0 window over a still channel, for S0_SOAK_MIN sim minutes
// (default 2): mass exact, no move loses mass, no velocity spike, as the player walks the window back and forth.
#include "scenario.h"
#include "player.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <string>

namespace {

constexpr int kRegion = 1024, kMid = kRegion / 2;
constexpr int32_t kWetUm = 10000; // columns thinner than this have no speed of their own

struct Channel : s0sites::ColumnSource {
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int y = cy * s0sites::kChunk + j - kMid;
                const bool wet = y >= -12 && y < 12;
                s0sites::Column c;
                c.bedUm = wet ? 4000000 : 8000000;
                c.depthUm = wet ? 2000000 : 0;
                out[j * s0sites::kChunk + i] = c;
            }
    }
};

s0world::Anchor gAnchor;
bool gHaveAnchor = false;

struct State {
    bool started = false;
    int64_t startTick = 0, lastMoveTick = 0, lastActualMoveTick = 0, maxGapTicks = 0;
    bool pending = false;
    bool walking = false, walkArrived = false;
    float walkFromX = 0.0f, walkDestX = 0.0f, walkNextX = 0.0f;
    double walkStartWall = 0.0, walkEndWall = 0.0;
    int pendingMoves = 0, pendingOrigin = 0, movesSeen = 0;
    int lastMoves = -1, lastOriginX = -1, lastOriginY = -1; // last seen, for moves the test did not request
    double fast = 0.0;
    bool gapReported = false;
    uint64_t firstHash = 0;
    bool haveFirstHash = false;
} S;

void SetMaker() {
    s0world::SetMaker([](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
        const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
        const float floor = a.radius + pf->elevation(a.up) - 5.0f;
        if (!gHaveAnchor) gAnchor = a; // first time only: At() is relative to this anchor
        gHaveAnchor = true;
        return [floor](s0world::Region& r, std::string&) {
            r.source = std::make_shared<Channel>();
            r.cfg.regionNx = r.cfg.regionNy = kRegion;
            r.cfg.layers = 16;
            r.floorRadius = floor;
            return true;
        };
    });
}

// body-local, x m east and y m north of the first anchor, z m over the real ground there
Vector3 At(ScenarioCtx& c, float x, float y, float z) {
    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(gAnchor.up, gAnchor.radius),
                                                  Vector3Add(Vector3Scale(gAnchor.east, x), Vector3Scale(gAnchor.north, y))));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + z);
}

// The fastest water now: 2D columns and the 3D boxes' cells, as in world/s0-spot.
void Speeds(const swe::Hybrid& h) {
    for (int j = 0; j < h.g.ny(); ++j)
        for (int i = 0; i < h.g.nx(); ++i)
            if (h.g.depthUm(i, j) >= kWetUm) S.fast = std::max(S.fast, (double)h.g.speedMmS(i, j) * 1e-3);
    for (int b = 0; b < h.boxCount(); ++b) {
        const swe::Cells& cells = *h.cells(b);
        for (int k = 0; k < cells.nz(); ++k)
            for (int j = 0; j < cells.ny(); ++j)
                for (int i = 0; i < cells.nx(); ++i) {
                    if (cells.fillUm(i, j, k) < kWetUm) continue;
                    double v2 = 0.0;
                    for (int a = 0; a < 3; ++a) { const double v = (double)cells.velE9(i, j, k, a) * 1e-9; v2 += v * v; }
                    S.fast = std::max(S.fast, std::sqrt(v2));
                }
    }
}

} // namespace

SCENARIO("world/s0-window-soak") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.record = false;
    const char* soakEnv = getenv("S0_SOAK_MIN");
    const double soakMin = soakEnv ? atof(soakEnv) : 2.0;
    s.timeout = 600.0 + soakMin * 600.0;
    s.step("a source", 10.0, [](ScenarioCtx& c) {
        (void)c;
        gHaveAnchor = false;
        S = State{};
        SetMaker();
        return true;
    });
    s.step("the window settles", 200.0, [](ScenarioCtx& c) {
        (void)c;
        const s0world::World* w = s0world::Active();
        return w && w->view().now && w->view().now->tick >= 200;
    });
    s.step("the moving-window soak", 1e9, [soakMin](ScenarioCtx& c) {
        s0world::Wait();
        const s0world::World* w = s0world::Active();
        const s0sites::Site* site = w ? w->site() : nullptr;
        if (!w || !w->view().now || !site || !site->window()) return false;
        const int64_t tick = w->view().now->tick;
        if (!S.started) { S.started = true; S.startTick = tick; S.lastMoveTick = tick; S.lastActualMoveTick = tick; S.lastMoves = site->moves(); S.lastOriginX = site->originX(); S.lastOriginY = site->originY(); }
        Speeds(*site->window());
        const int64_t want = std::max<int64_t>(1600, (int64_t)(soakMin * 2400.0));
        if (site->moves() != S.lastMoves || site->originX() != S.lastOriginX || site->originY() != S.lastOriginY) {
            const bool wasPending = S.pending;
            S.movesSeen += std::max(1, site->moves() - S.lastMoves);
            S.lastMoves = site->moves(); S.lastOriginX = site->originX(); S.lastOriginY = site->originY();
            S.pending = false; S.lastMoveTick = tick;
            S.maxGapTicks = std::max(S.maxGapTicks, tick - S.lastActualMoveTick);
            S.lastActualMoveTick = tick;
            c.note(TextFormat("move %d%s: origin=(%d,%d) moves=%d, sim %.2f min, total %lld um (%.3f m^3), mass error %lld um, worst move error %lld um, hash %016llx, saved hash %016llx, fastest %.2f m/s",
                              S.movesSeen, wasPending ? "" : " (unrequested)", site->originX(), site->originY(), site->moves(),
                              (double)(tick - S.startTick) / 2400.0, (long long)site->totalUm(), (double)site->totalUm() * 1e-6,
                              (long long)site->massErrorUm(), (long long)site->worstMoveErrorUm(),
                              (unsigned long long)site->window()->stateHash(), (unsigned long long)site->savedHash(), S.fast));
            if (S.walkStartWall > 0.0) c.note(TextFormat("move wall time %.2f s since walk request", GetTime() - S.walkStartWall));
            c.check("mass exact after a move", site->massErrorUm() == 0, std::to_string(site->massErrorUm()));
            c.check("no move lost mass", site->worstMoveErrorUm() == 0, std::to_string(site->worstMoveErrorUm()));
            c.check("no velocity spike", S.fast < 20.0, std::to_string(S.fast));
            if (!S.haveFirstHash) { S.firstHash = site->savedHash(); S.haveFirstHash = true; }
            else c.check("savedHash equals the first move's", site->savedHash() == S.firstHash,
                         TextFormat("first %016llx, now %016llx", (unsigned long long)S.firstHash, (unsigned long long)site->savedHash()));
        }
        if (S.walking) {
            // Walk, do not teleport: 3 m per step-call along x, re-anchored on the ground each step via At(),
            // so the player stays over loaded ground and player.spawns never rises (no loading screen).
            const float remaining = S.walkDestX - S.walkNextX;
            S.walkNextX += remaining > 0.0f ? std::min(3.0f, remaining) : std::max(-3.0f, remaining);
            const Vector3 render = c.body->toWorld(At(c, S.walkNextX, 0.5f, 7.0f));
            player.position = c.world.renderOrigin + DVec3(render);
            player.velocity = c.body->surfaceVelocity(render);
            player.nearest = c.body;
            player.flyMode = false;
            S.lastMoveTick = tick; // the move timeout counts from arrival, not from the request
            if (S.walkNextX == S.walkDestX) {
                S.walking = false; S.walkArrived = true; S.walkEndWall = GetTime();
                c.note(TextFormat("walked to x=%.1f in %.2f s wall", (double)S.walkDestX, S.walkEndWall - S.walkStartWall));
            }
        }
        if (!S.pending && !S.walking && tick - S.lastMoveTick >= 400 && tick - S.startTick >= 400 && tick - S.startTick + 800 <= want) {
            // Target is derived from the current origin, never from the last request: 464 is the midpoint
            // of the two observed origins (384 and 544), so the target always differs from the current one,
            // and a request that produced no move (or an unrequested move) cannot deadlock the next request.
            const float destX = site->originX() < 464 ? 160.5f : 0.5f;
            const Vector3 feet = c.body->toLocalD(player.position).toFloat();
            S.walking = true; S.walkArrived = false;
            S.walkFromX = Vector3DotProduct(Vector3Normalize(feet), gAnchor.east) * (float)c.field->radius;
            S.walkDestX = destX; S.walkNextX = S.walkFromX; S.walkStartWall = GetTime();
            S.pending = true;
            S.pendingMoves = site->moves();
            S.pendingOrigin = site->originX();
            S.lastMoveTick = tick;
            c.note(TextFormat("request walk to x=%.1f from x=%.1f: origin=(%d,%d) moves=%d", (double)destX, (double)S.walkFromX, site->originX(), site->originY(), site->moves()));
        }
        if (!S.gapReported && tick - S.startTick > 4800 && tick - S.lastActualMoveTick > 4800) {
            S.gapReported = true;
            c.check("no gap over 2 sim minutes without a move", false,
                    TextFormat("%lld ticks since the last move, %lld ticks since the start", (long long)(tick - S.lastActualMoveTick), (long long)(tick - S.startTick)));
        }
        if (S.pending && tick - S.lastMoveTick > 800) {
            const char* diag = TextFormat("move timeout after %lld ticks: building=%d lastSettleTicks=%d unsteadyBuilds=%d staleBuilds=%d moves=%d origin=(%d,%d) pendingOrigin=%d (steady/late/badX/badY/pending target: no accessor)",
                                          (long long)(tick - S.lastMoveTick), (int)site->building(), site->lastSettleTicks(),
                                          site->unsteadyBuilds(), site->staleBuilds(), site->moves(), site->originX(), site->originY(), S.pendingOrigin);
            c.note(diag);
            c.check("a move completes", false, diag);
            S.pending = false;
        }
        if (tick - S.startTick >= want) {
            c.check("at least two moves", S.movesSeen >= 2, std::to_string(S.movesSeen));
            c.check("at least 0.5 moves per sim minute", (int64_t)S.movesSeen * 4800 >= tick - S.startTick,
                    TextFormat("%d moves in %lld ticks", S.movesSeen, (long long)(tick - S.startTick)));
            c.check("no gap over 2 sim minutes without a move", S.maxGapTicks <= 4800 && tick - S.lastActualMoveTick <= 4800,
                    TextFormat("worst gap %lld ticks, %lld ticks since the last move", (long long)S.maxGapTicks, (long long)(tick - S.lastActualMoveTick)));
            c.check("mass exact at the end", site->massErrorUm() == 0, std::to_string(site->massErrorUm()));
            c.check("no move lost mass at the end", site->worstMoveErrorUm() == 0, std::to_string(site->worstMoveErrorUm()));
            c.check("no velocity spike at the end", S.fast < 20.0, std::to_string(S.fast));
            c.check("no move pending at the end", !S.pending);
            c.metric("sim minutes run", (float)((double)(tick - S.startTick) / 2400.0), "min");
            c.metric("window moves", (float)S.movesSeen);
            c.metric("fastest water (m/s)", (float)S.fast, "m/s");
            s0world::SetMaker(nullptr);
            return true;
        }
        return false;
    });
}
