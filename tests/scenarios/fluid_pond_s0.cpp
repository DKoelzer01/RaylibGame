// fluid/pond-s0 (#5854): fluid/pond on S0 ("S0 only"). A pit is dug beside a small generated pond, with a channel into
// it. The pond must drain into the pit, its old shore must read dry, the player swims in the pit, and the water account
// must close. The pond is checked closed on the generator's data first: a generated pool can have an open side and drain
// by itself (#6398). An unanswered S0 query fails: it never reads as dry or 0.
#include "scenario.h"
#include "player.h"
#include "playerinput.h"
#include "survival.h"
#include "s0_settle.h"
#include "s0_water_helper.h"
#include "s0sites.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <set>
#include <utility>
#include <vector>

namespace {

constexpr float kPitDeepM = 5.0f;    // the pit's floor under the pond's bed: the pond ends up below its own bed
constexpr float kSwimM = 1.7f;       // the pit is topped up to this depth before the swim
constexpr float kShoreMinM = 0.08f;  // the old shore point's depth before the dig, at least
constexpr float kDryM = 0.02f;       // under this a point reads dry
constexpr float kRiseM = 0.8f;       // the swimmer rises this far with swim-up held

struct Books { int64_t generated = 0, sourced = 0, sunk = 0, left = 0, evaporated = 0, edits = 0, total = 0, error = 0; };
Books Ledger() {
    Books b;
    s0world::ForSave([&](uint64_t, s0sites::Site& site) {
        const auto& l = site.ledger();
        b.generated += l.generated; b.sourced += l.sourced; b.sunk += l.sunk; b.left += l.leftEdges;
        b.evaporated += l.evaporated; b.edits += l.edits; b.total += site.totalUm(); b.error += std::abs(site.massErrorUm());
    });
    return b;
}

struct State {
    Vector3 dir{}, out{}, side{};  // the pond's middle; tangents toward the pit and across
    float R = 0, r = 0, level = 0, bed = 0, volume = 0;
    float pitS = 0, pitHalf = 0;   // the pit's middle, m from the pond's along out; half its side
    float shoreU = 0;              // the old shore point, m from the middle away from the pit
    float poured = 0, need = -1, held0 = 0;
    double nextPour = 0, h0 = 0, t0 = 0, swimT = 0, lastT = 0; // the swim: height and time at a phase's start
    int inWater = 0, frames = 0;
    bool ok = false;
    Books books0;
    s0settle::Still still;

    Vector3 along(float s, float t = 0.0f) const {
        return Vector3Normalize(Vector3Add(dir, Vector3Add(Vector3Scale(out, s / R), Vector3Scale(side, t / R))));
    }
    Vector3 at(float s, float t, float h) const { return Vector3Scale(along(s, t), R + h); } // h: m over the sea
    void camera(ScenarioCtx& c) const { c.camera(at(-r - 6.0f, -12.0f, level + 16.0f), at(pitS * 0.6f, 0.0f, level - 1.0f), dir); }
} S;

// The pond at S.dir on the generator's data, a 1 m flood from its middle over the ground under its level. Closed: every
// point of the flood has generated still water at that level. Open: it reaches ground under the level with no such water
// (#6398), and S0 would drain the pond by itself. Sets the bed, the volume and r, the flood's farthest point.
enum class Shape { Closed, Open, TooLarge };
Shape Flood(const PlanetField& f) {
    std::set<std::pair<int, int>> seen{ { 0, 0 } };
    std::vector<std::pair<int, int>> open{ { 0, 0 } };
    int cells = 0;
    S.bed = 1e9f;
    S.volume = S.r = 0.0f;
    while (!open.empty()) {
        const auto [i, j] = open.back();
        open.pop_back();
        const Vector3 d = S.along((float)i, (float)j);
        const float g = f.elevation(d);
        if (g >= S.level - 0.02f) continue;
        S.r = std::max(S.r, std::hypot((float)i, (float)j));
        if (++cells > 3000 || S.r > 45.0f) return Shape::TooLarge;
        const PlanetField::WaterSource here = f.waterSourceAt(d);
        if (here.kind < 2 || std::fabs(here.level - S.level) > 0.05f) return Shape::Open;
        S.bed = std::min(S.bed, g);
        S.volume += S.level - g;
        for (const auto& n : { std::pair<int, int>{ i + 1, j }, { i - 1, j }, { i, j + 1 }, { i, j - 1 } })
            if (seen.insert(n).second) open.push_back(n);
    }
    return Shape::Closed;
}

// The nearest closed pond of a size a pit can take, with ground round the pit's place standing over the pond's bed.
bool Find(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    int tried = 0, open = 0, size = 0, low = 0;
    State best;
    for (const Vector3& bd : f.bakePondsByDistance(c.spawnDirLocal())) {
        const PlanetField::WaterSource ws = f.waterSourceAt(bd);
        if (ws.kind < 2) continue; // a pond stands as a pond or as a small lake of the river network
        if (++tried > 300) break;
        S.R = f.radius; S.dir = bd; S.level = ws.level;
        const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(S.dir, { 0, 1, 0 })), t2 = Vector3CrossProduct(t1, S.dir);
        S.out = t1; S.side = t2;
        const Shape shape = Flood(f);
        if (shape == Shape::Open) { ++open; continue; }
        if (shape == Shape::TooLarge || S.volume < 15.0f || S.level - S.bed < 0.6f || (best.ok && S.volume >= best.volume)) { ++size; continue; }
        bool rim = false;
        for (int k = 0; k < 8 && !rim; ++k) {
            const float a = 2.0f * PI * k / 8.0f;
            S.out = Vector3Add(Vector3Scale(t1, cosf(a)), Vector3Scale(t2, sinf(a)));
            S.side = Vector3CrossProduct(S.dir, S.out);
            S.pitHalf = std::max(4.0f, std::ceil(0.5f * std::sqrt(1.3f * S.volume / (kPitDeepM - 0.3f))));
            S.pitS = S.r + 3.0f + S.pitHalf;
            rim = true;
            for (float s = S.r + 2.0f; s <= S.pitS + S.pitHalf + 2.0f; s += 1.0f)
                for (float t = -S.pitHalf - 2.0f; t <= S.pitHalf + 2.0f; t += 1.0f) rim = rim && f.elevation(S.along(s, t)) > S.bed + 0.3f;
        }
        if (!rim) { ++low; continue; }
        best = S;
        best.ok = true;
    }
    S = best;
    c.note(TextFormat("ponds tried %d: open-sided %d, wrong size %d, ground too low beside it %d", tried, open, size, low));
    return S.ok;
}

// S0 over the point s, t: false when it does not answer. depth 0 where the column is dry.
bool Depth(const Planetoid& p, float s, float t, float h, float& depth) {
    s0spot::Sample at;
    if (!s0world::Query(p, S.at(s, t, h), at)) return false;
    depth = std::isnan(at.surfM) ? 0.0f : at.surfM - at.bedM;
    return true;
}

// S0's water, m^3, in the window's columns within `radius` of the point midway between pond and pit. -1: no snapshot, or
// the window does not hold that whole disc.
float Held() {
    const s0world::World* w = s0world::Active();
    if (!w || !w->view().now) return -1.0f;
    const s0world::View v = w->view();
    const s0snap::Snapshot& s = *v.now;
    const Vector3 mid = S.along(0.5f * S.pitS);
    const float radius = 0.5f * S.pitS + std::max(S.r, S.pitHalf * 1.5f) + 8.0f;
    float m3 = 0.0f;
    int columns = 0;
    for (int j = 0; j < s.ny; ++j)
        for (int i = 0; i < s.nx; ++i) {
            const float x = (float)(v.originX + i) + 0.5f - 0.5f * (float)v.regionNx;
            const float y = (float)(v.originY + j) + 0.5f - 0.5f * (float)v.regionNy;
            const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(v.anchor.up, v.anchor.radius),
                                                          Vector3Add(Vector3Scale(v.anchor.east, x), Vector3Scale(v.anchor.north, y))));
            if (Vector3Distance(d, mid) * S.R > radius) continue;
            ++columns;
            const s0snap::Column& col = s.at(i, j);
            float m = v.counted ? (float)(*v.counted)[(size_t)j * v.window + i] * 1e-6f : 0.0f;
            if (col.box < 0 || s.box[(size_t)col.box].cells.empty()) m += col.depthM;
            else {
                const s0snap::Box3& b = s.box[(size_t)col.box];
                for (int k = 0; k < b.nz; ++k)
                    if (!(b.at(i, j, k).flags & s0snap::kCellSolid)) m += b.at(i, j, k).fillM;
            }
            m3 += m * s.cellM * s.cellM;
        }
    return (float)columns * s.cellM * s.cellM < 0.95f * PI * radius * radius ? -1.0f : m3;
}

} // namespace

SCENARIO("fluid/pond-s0") {
    s.tags = { "world", "water", "slow", "local" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.args = { "--day" };
    s.timeout = 9000.0;

    s.step("find a closed pond and stand by it", 240.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = State{};
        S.ok = Find(c);
        if (!c.check("a closed generated pond with room for a pit", S.ok)) { c.fail("no pond"); return true; }
        c.note(TextFormat("pond dir %.6f %.6f %.6f: radius %.1f m, level %.3f, bed %.3f m, %.0f m^3 by the ground; pit half %.0f m at %.0f m",
                          S.dir.x, S.dir.y, S.dir.z, S.r, S.level, S.bed, S.volume, S.pitHalf, S.pitS));
        const Vector3 d = S.along(-S.r - 3.0f);
        player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(d, S.R + std::max(S.level, c.field->elevation(d)) + 3.0f)));
        player.flyMode = true;
        return true;
    });
    s.step("the pond stands still in S0", 420.0, [](ScenarioCtx& c) {
        if (!S.ok) return true;
        S.camera(c);
        if (c.t < 5.0 || !WorldIdle() || !S.still(c, *c.body, S.at(0.0f, 0.0f, S.level + 0.3f), 0.3f)) return false;
        float depth = 0.0f;
        S.shoreU = -1.0f;
        for (float u = 0.0f; u <= S.r * 1.3f; u += 0.5f) {
            if (!Depth(*c.body, -u, 0.0f, S.level + 0.3f, depth)) continue;
            if (depth > kShoreMinM) S.shoreU = u;
        }
        S.held0 = Held();
        S.books0 = Ledger();
        c.check("S0 owns this planet", s0world::Owns(*c.body));
        if (!c.check("a wet point at the pond's shore", S.shoreU > 0.0f)) S.ok = false;
        if (!c.check("the window holds the pond and the pit's place", S.held0 >= 0.0f)) S.ok = false;
        Depth(*c.body, -S.shoreU, 0.0f, S.level + 0.3f, depth);
        c.note(TextFormat("before the dig: %.1f m^3 round the pond and pit; shore point %.1f m from the middle, depth %.3f m", S.held0, S.shoreU, depth));
        return true;
    });
    s.step("dig a pit beside the pond", 5.0, [](ScenarioCtx& c) {
        if (!S.ok) return true;
        S.camera(c);
        const PlanetField& f = *c.field;
        std::vector<TerrainEdit> cut;
        auto box = [&](float s0, float s1, float half, float floor) {
            float top = S.level + 1.0f;
            for (float s = s0; s <= s1; s += 1.0f)
                for (float t = -half; t <= half; t += 1.0f) top = std::max(top, f.elevation(S.along(s, t)) + 1.0f);
            TerrainEdit e{};
            e.center = S.at(0.5f * (s0 + s1), 0.0f, 0.5f * (floor + top));
            e.carve = true; e.box = true;
            e.half = { 0.5f * (s1 - s0), half, 0.5f * (top - floor) };
            e.az = Vector3Normalize(e.center);
            e.ax = Vector3Normalize(Vector3Subtract(S.out, Vector3Scale(e.az, Vector3DotProduct(S.out, e.az))));
            e.ay = Vector3CrossProduct(e.az, e.ax);
            e.radius = Vector3Length(e.half);
            cut.push_back(e);
        };
        box(0.0f, S.pitS, 1.5f, S.bed - 0.3f);                                        // the channel
        box(S.pitS - S.pitHalf, S.pitS + S.pitHalf, S.pitHalf, S.bed - kPitDeepM);    // the pit
        ApplyTerrainEdits(*c.body, cut.data(), cut.size(), EditCause::Test);
        c.cue();
        return true;
    });
    s.step("the pond drains into the pit", 600.0, [](ScenarioCtx& c) {
        if (!S.ok) return true;
        S.camera(c);
        if (c.t < 5.0 || s0world::Active()->waitingBlocks() != 0) return false;
        if (!S.still(c, *c.body, S.at(S.pitS, 0.0f, S.bed - kPitDeepM + 0.3f), 0.3f)) return false;
        float pit = 0.0f, shore = 0.0f, mid = 0.0f;
        const bool answered = Depth(*c.body, S.pitS, 0.0f, S.bed - kPitDeepM + 0.3f, pit) &&
                              Depth(*c.body, -S.shoreU, 0.0f, S.level + 0.3f, shore) && Depth(*c.body, 0.0f, 0.0f, S.level + 0.3f, mid);
        if (!c.check("S0 answers the pit, the old shore and the pond's middle", answered)) { S.ok = false; return true; }
        c.metric("pit water depth after the drain", pit, "m", false);
        c.metric("old shore depth after the drain", shore, "m", false);
        c.metric("pond middle depth after the drain", mid, "m", false);
        c.gt("the pit filled (m)", pit, 0.3);
        c.lt("the old shore reads dry (m)", shore, kDryM);
        c.grab("drained");
        return true;
    });
    s.step("diag: idle, watching the player", 4000.0, [](ScenarioCtx& c) {
        if (!S.ok) return true;
        S.camera(c);
        static double next = 0.0;
        static unsigned spawns = 0;
        static int deaths = 0;
        static float health = 100.0f;
        static bool starved = false;
        if (!starved) { starved = true; survival.food = 0.0f; survival.health = 20.0f; c.note("DIAG: food set to 0 and health to 20, to reach the end the CI run reached by time"); }
        const Vector3 dp = c.body->toLocal((player.position - c.world.renderOrigin).toFloat());
        float depth = 0.0f;
        const bool ok = Depth(*c.body, S.pitS, 0.0f, S.bed - kPitDeepM + 0.3f, depth);
        const bool changed = (unsigned)player.spawns != spawns || survival.deaths != deaths || (health >= 100.0f && survival.health < 100.0f);
        if (c.T >= next || changed || !ok) {
            next = c.T + 100.0;
            spawns = (unsigned)player.spawns; deaths = survival.deaths; health = survival.health;
            c.note(TextFormat("DIAG vitals: sim %.0f s, answered %d, health %.1f food %.1f power %.1f oxygen %.1f temp %.1f, deaths %d (%s), spawns %u, height %.1f, fly %d",
                              c.T, (int)ok, survival.health, survival.food, survival.power, survival.oxygen, survival.temperature,
                              survival.deaths, survival.lastHarm, spawns, Vector3Length(dp) - S.R, (int)player.flyMode));
        }
        return !ok || c.T >= 3200.0;
    });
    s.step("fill the pit to swimming depth", 600.0,[](ScenarioCtx& c) {
        if (!S.ok) return true;
        S.camera(c);
        const float floor = S.bed - kPitDeepM;
        float depth = 0.0f;
        static int diagMissed = 0, diagBursts = 0;
        static double diagFrom = 0.0;
        const s0world::World* dw = s0world::Active();
        const long long dtick = dw && dw->view().now ? (long long)dw->view().now->tick : -1;
        const Vector3 dp = c.body->toLocal((player.position - c.world.renderOrigin).toFloat());
        const Vector3 dq = S.at(S.pitS, 0.0f, floor + 0.3f);
        if (!Depth(*c.body, S.pitS, 0.0f, floor + 0.3f, depth)) {
            if (diagMissed++ == 0) {
                diagFrom = c.t;
                float a = 0.0f;
                const bool up10 = Depth(*c.body, S.pitS, 0.0f, floor + 10.0f, a), up60 = Depth(*c.body, S.pitS, 0.0f, floor + 60.0f, a),
                           shoreOk = Depth(*c.body, -S.shoreU, 0.0f, S.level + 0.3f, a);
                if (diagBursts++ < 20)
                    c.note(TextFormat("DIAG unanswered: t %.2f, water tick %lld, gap %d, poured %.1f/%.1f, player %.1f m from the pit, height %.2f, fly %d, answers +10 %d +60 %d shore %d",
                                      c.t, dtick, (int)s0world::GapAt(*c.body, dq), S.poured, S.need, Vector3Distance(dp, dq),
                                      Vector3Length(dp) - S.R, (int)player.flyMode, (int)up10, (int)up60, (int)shoreOk));
            }
            return false;
        }
        if (diagMissed) {
            if (diagBursts <= 20) c.note(TextFormat("DIAG answered again: after %d frames, %.2f s, water tick %lld, depth %.2f", diagMissed, c.t - diagFrom, dtick, depth));
            diagMissed = 0;
        }
        static long long diagAt = 0;
        if (dtick >= diagAt || dtick < diagAt - 400) {
            diagAt = dtick + 200;
            c.note(TextFormat("DIAG pit: water tick %lld, depth %.2f m, poured %.1f, player %.1f m from the pit, height %.2f", dtick, depth,
                              S.poured, Vector3Distance(dp, dq), Vector3Length(dp) - S.R));
        }
        // Poured by the pit's size, then judged once still: under the pour the water stands in a heap.
        // Filled nearly to the rim: the swimmer needs room to sink without reaching the floor.
        const float fillM = std::max(kSwimM, kPitDeepM - 0.2f);
        if (S.need < 0.0f) S.need = std::max(0.0f, fillM - depth) * 4.0f * S.pitHalf * S.pitHalf;
        if (S.poured < S.need - 0.01f) {
            c.waitingFor("the water for a swim, poured into the pit");
            if (c.t >= S.nextPour) {
                S.nextPour = c.t + 0.1;
                const float got = s0water::Pour(*c.body, S.at(S.pitS, 0.0f, floor + fillM + 0.5f), std::min(1.0f, S.need - S.poured));
                if (got < 0.0f) { c.fail("the pour was refused"); S.ok = false; return true; }
                S.poured += got;
            }
            return false;
        }
        if (!S.still(c, *c.body, S.at(S.pitS, 0.0f, floor + 0.3f), 0.5f)) return false;
        Depth(*c.body, S.pitS, 0.0f, floor + 0.3f, depth); // answered above, this frame
        // Feet 1.2 m under the surface keeps the water probe (feet + 0.9 m) under; 2 m of clear water below is more than a swimmer
        // sinks in 3 s, so only one that does not swim reaches the floor.
        const float start = depth - 1.2f;
        c.note(TextFormat("swim: pit %.2f m, water %.2f m, feet start %.2f m above the floor", kPitDeepM, depth, start));
        if (!c.check("the pit is deep enough to swim", start > 2.0f, TextFormat("%.2f m of water", depth))) { S.ok = false; return true; }
        c.metric("poured to reach swimming depth", S.poured, "m^3", false);
        c.metric("pit water depth for the swim", depth, "m", false);
        player.flyMode = false;
        player.placeAt(c.world, *c.body, c.body->toWorld(S.at(S.pitS, 0.0f, floor + start)));
        return true;
    });
    // Sinks for 3 s with no key held, then swims up with Space: a player that is not being moved fails the rise.
    s.step("swim in the pit", 30.0, [](ScenarioCtx& c) {
        if (!S.ok) return true;
        auto release = [] { gFakeHeld = 0; gScenarioInput = false; };
        if (player.grounded) { release(); c.check("the swimmer stays off the floor", false, TextFormat("grounded after %.2f s", c.t)); return true; }
        const float h = Vector3Length(c.body->toLocal((player.position - c.world.renderOrigin).toFloat()));
        if (S.lastT == 0.0 && !WorldIdle()) return false; // nothing is measured while the world still loads
        // Time seen by this step's frames: a loading screen runs no steps and no player, so its jump counts as one frame.
        if (S.lastT != 0.0) S.swimT += std::min(c.T - S.lastT, 0.1);
        S.lastT = c.T;
        c.waitingFor("3 s of sinking, then the swim up");
        if (S.swimT < 0.5) { S.h0 = h; S.t0 = S.swimT; S.inWater = S.frames = 0; return false; }
        if (gFakeHeld == 0) {
            ++S.frames; S.inWater += player.inWater ? 1 : 0;
            if (S.swimT < 3.0) return false;
            const double sink = (S.h0 - h) / (S.swimT - S.t0);
            c.metric("sink rate in the pit", sink, "m/s");
            c.gt("frames in water (%)", S.frames ? 100.0 * S.inWater / S.frames : 0.0, 89.99);
            c.lt("sink rate (m/s)", sink, 1.0);
            S.h0 = h; S.t0 = S.swimT;
            gScenarioInput = true;
            gFakeHeld = 1ull << (int)Act::Jump;
            return false;
        }
        const double rise = h - S.h0;
        if (rise <= kRiseM && S.swimT - S.t0 < 2.0) return false;
        release();
        c.metric("swim-up time", S.swimT - S.t0, "s");
        c.gt("the swimmer rises with swim-up held (m)", rise, kRiseM);
        c.check("still in the water after the rise", player.inWater);
        return true;
    });
    s.step("the water account closes", 30.0, [](ScenarioCtx& c) {
        if (!S.ok) return true;
        S.camera(c);
        const float held = Held();
        const Books b = Ledger(), &a = S.books0;
        auto m3 = [](int64_t um) { return (double)um * 1e-6; };
        const double poured = m3(b.edits - a.edits), left = m3(b.left - a.left), evaporated = m3(b.evaporated - a.evaporated),
                     seeped = m3(b.sunk - a.sunk), made = m3(b.generated - a.generated + b.sourced - a.sourced), up = m3(b.total - a.total);
        c.note(TextFormat("account: round the pond and pit %.2f -> %.2f m^3; poured %.3f (booked %.3f), left %.4f, evaporated %.4f, seeped %.4f, "
                          "generated or sourced %.3f, the sites' total %+.3f", S.held0, held, S.poured, poured, left, evaporated, seeped, made, up));
        c.check("S0 mass error 0", b.error == 0, std::to_string(b.error) + " um");
        c.near("the ledger booked what was poured (m^3)", poured, S.poured, 0.01);
        c.near("the sites' total: poured + made - left - evaporated - seeped (m^3)", up, poured + made - left - evaporated - seeped, 0.01);
        if (c.check("the window still holds the pond and the pit", held >= 0.0f))
            c.near("the water round pond and pit: before + poured (m^3)", held, S.held0 + S.poured, std::max(1.0, 0.03 * S.held0));
        c.keepCapture("the pond drained into the pit on S0 (#5854)");
        return true;
    });
}
