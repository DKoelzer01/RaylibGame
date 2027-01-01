// lod/cover-requests (#5668): while a desired node is not ready its parent is requested (and only the parent),
// each cover is asked for once (no evict and re-request while it is still needed), and a settled view asks for none.
// The load is an in-game one (F9): no loading screen, so the steps see the terrain stream in.
// --cache-verts 0: every node no keep set holds is freed at the next sweep.
#include "scenario.h"
#include "world.h"
#include "worldtypes.h"
#include "voxel.h"
#include <raymath.h>
#include <set>
#include <tuple>

namespace {
using Id = std::tuple<int, int, int, int>;
struct State {
    std::set<Id> covers, within500;
    bool early = false, settling = false;
    int strays = 0, maxFrame = 0;
    long long settledTotal = 0;
    long loadFrame = 0, readyFrame = -1;
} S;

bool Ready(Planetoid& p, const NodeKey& k) {
    auto it = p.nodes.find(k);
    return it != p.nodes.end() && it->second->ready;
}
}

SCENARIO("lod/cover-requests") {
    s.tags = { "terrain", "local" }; // local: a long streaming run, no runner step lists "terrain"
    s.world = ScenarioWorld::Planet;
    s.args = { "--fps", "30", "--lod", "2.5", "--cache-verts", "0" };
    s.record = false;
    s.timeout = 180.0;

    s.step("save and load in game", 60.0, [](ScenarioCtx& c) {
        if (!WorldIdle()) return false;
        if (!c.check("saved and loaded", SaveWorld(c.world) && LoadWorldSave(c.world), LastLoadError())) c.fail("no load");
        S.loadFrame = c.frame;
        return true;
    });
    s.step("the terrain streams in", 60.0, [](ScenarioCtx& c) {
        Planetoid& p = *c.body; // the load made a new body
        const Vector3 cam = p.lodCamLocal;
        S.maxFrame = std::max(S.maxFrame, p.lodCoverLastFrame);
        for (const NodeKey& k : p.lodPendCover) {
            const Id id{ k.level, k.x, k.y, k.z };
            S.covers.insert(id);
            const Vector3 lo = k.origin(), hi = Vector3AddValue(lo, k.size());
            if (Vector3Distance(cam, Vector3Clamp(cam, lo, hi)) * p.scale <= 500.0f) S.within500.insert(id);
            int wanted = 0, ready = 0;
            for (int i = 0; i < 8; ++i) {
                const NodeKey child{ k.level - 1, k.x * 2 + (i & 1), k.y * 2 + ((i >> 1) & 1), k.z * 2 + ((i >> 2) & 1) };
                if (!p.lodDesiredSet.count(child)) continue;
                ++wanted;
                if (Ready(p, child)) ++ready;
            }
            if (!wanted) ++S.strays; // a cover is the parent of a desired node, never further up
            if (wanted && !ready && !Ready(p, k) && p.requestedVersion.count(k)) S.early = true;
        }
        bool all = !p.lodPendDesired.empty();
        for (const NodeKey& k : p.lodPendDesired) all = all && Ready(p, k);
        if (S.readyFrame < 0 && all && !p.lodDirty && WorldIdle()) S.readyFrame = c.frame;
        if (S.readyFrame < 0) return false;
        c.check("cover requested before any of its desired children is ready", S.early);
        c.eq("covers that are not the parent of a desired node", S.strays, 0);
        c.check("cover cap per selection", S.maxFrame > 0 && S.maxFrame <= 32, std::to_string(S.maxFrame));
        c.check("no cover asked for again and again", p.lodCoverRequestsTotal <= (long long)S.covers.size() * 11 / 10,
                std::to_string(p.lodCoverRequestsTotal) + " requests for " + std::to_string(S.covers.size()) + " covers");
        c.metric("cover requests", (double)p.lodCoverRequestsTotal);
        c.metric("distinct covers", (double)S.covers.size());
        c.metric("distinct covers within 500 m", (double)S.within500.size());
        c.metric("frames from the load to the idle world", (double)(S.readyFrame - S.loadFrame), "frames");
        return true;
    });
    s.step("settled view", 60.0, [](ScenarioCtx& c) {
        if (!S.settling) {
            if (!WorldIdle()) return false;
            S.settling = true;
            S.settledTotal = c.body->lodCoverRequestsTotal;
            c.body->lodDirty = true; // force one more selection
            return false;
        }
        if (c.body->lodDirty) return false;
        c.eq("settled view: covers", (double)c.body->lodPendCover.size(), 0);
        c.eq("settled view: cover requests", (double)(c.body->lodCoverRequestsTotal - S.settledTotal), 0);
        return true;
    });
}
