// (#6429) S0 only: a water wheel on a channel the player dug off a river keeps turning when the player walks 300 m away,
// past S0's window, and stops when water is poured into the channel or the ground beside it is dug. The real reader of S0 water
// and the real edit hooks.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "factorywater.h"
#include "plots.h"
#include "rivers.h"
#include "rotationplot.h"
#include "rotationsources.h"
#include "s0world.h"
#include "terraintool.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

namespace {
struct FarChannel {
    Vector3 hit{}, side{}, down{}; // hit: a river point; side: across it to dry ground; down: along it
    float edge = 0, level = 0;     // edge: m from hit along side to the river's edge
    uint64_t plot = 0;
    int wheel = -1;
    Vector3 dip{};
    double turning = -1, last = 0, away = -1;
    float held = 0;
    std::vector<std::string> lines;
} G;

Vector3 Along(float R, Vector3 from, Vector3 out, float m) { return Vector3Normalize(Vector3Add(Vector3Scale(from, R), Vector3Scale(out, m))); }

void Stand(ScenarioCtx& c, Vector3 dir, float up) {
    const float R = c.field->radius;
    c.camera(Vector3Scale(dir, R + std::max(c.field->elevation(dir), G.level) + up), Vector3Scale(dir, R + G.level), dir);
}

RotationView Wheel(ScenarioCtx& c) {
    Factory::Sync(c.world);
    return Factory::RotationAt(c.body->id, (uint32_t)G.plot, G.wheel);
}

// A round dig at `m` m from the river's edge, `lat` m beside the channel, `up` m over the river's level.
void Dig(ScenarioCtx& c, float m, float lat, float up, float radius) {
    const float R = c.field->radius;
    const Vector3 at = Vector3Scale(Along(R, Along(R, G.hit, G.down, lat), G.side, G.edge + m), R + G.level + up);
    const TerrainEdit e{ at, radius, -1.0f, true };
    ApplyTerrainEdits(*c.body, &e, 1, EditCause::Test);
}
} // namespace

SCENARIO("water/farchan-held-s0") {
    s.tags = { "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "RAYLIBGAME_WEATHER_FORCE", "0" } };
    s.timeout = 1500.0;
    s.record = false;
    s.step("an idle world", 180.0, [](ScenarioCtx& c) { return c.T > 1.0 && WorldIdle(); });
    s.step("find a river with low banks", 30.0, [](ScenarioCtx& c) {
        G = FarChannel{};
        c.check("S0 only owns this planet", s0world::Only() && s0world::Owns(*c.body));
        const RiverNetwork* net = c.field->rivers();
        if (!net) { c.fail("no rivers"); return true; }
        const float R = c.field->radius;
        const Vector3 home = c.spawnDirLocal();
        const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
        for (float r = 0.0f; r < 5000.0f; r += 10.0f)
            for (int k = 0; k < 64; ++k) {
                const float a = 2.0f * PI * k / 64.0f;
                const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Add(Vector3Scale(ax, r * cosf(a) / R), Vector3Scale(ay, r * sinf(a) / R))));
                if (c.field->waterSourceAt(d).kind != 1) continue;
                const RiverNetwork::Hit h = net->nearest(d, 60.0f);
                if (!h.found || h.depth < 1.5f || h.halfWidth > 12.0f) continue;
                const float level = c.field->waterSourceAt(d).level;
                Vector3 side = Vector3Normalize(Vector3CrossProduct(h.down, d));
                for (int sgn = 0; sgn < 2; ++sgn, side = Vector3Negate(side)) {
                    // d may be anywhere across the river: cut from the edge, where the generated water ends on this side, or the
                    // channel stops short of the river and nothing feeds it
                    float edge = 0.0f;
                    while (edge < 2.0f * h.halfWidth && c.field->waterSourceAt(Along(R, d, side, edge)).kind == 1) edge += 0.5f;
                    bool ok = edge < 2.0f * h.halfWidth;
                    for (float o = edge + 1.0f; o <= edge + 28.0f && ok; o += 2.0f) {
                        const Vector3 q = Along(R, d, side, o);
                        const float e = c.field->elevation(q) - level;
                        ok = !c.field->waterSourceAt(q).kind && e > -0.3f && e < 2.5f;
                    }
                    if (!ok) continue;
                    G.hit = d; G.side = side; G.edge = edge; G.level = level;
                    G.down = Vector3Normalize(Vector3Subtract(h.down, Vector3Scale(d, Vector3DotProduct(h.down, d))));
                    c.note(TextFormat("river %.0f m from spawn, depth %.1f, edge %.1f m from the point, half %.1f", r, h.depth, edge, h.halfWidth));
                    return true;
                }
            }
        c.fail("no river spot");
        return true;
    });
    s.step("go there", 180.0, [](ScenarioCtx& c) {
        Stand(c, Along(c.field->radius, G.hit, G.side, G.edge + 7.0f), 6.0f);
        c.waitingFor("the world round the river");
        return c.t > 8.0;
    });
    s.step("dig a channel off the river to a pit, place a wheel", 30.0, [](ScenarioCtx& c) {
        const float R = c.field->radius;
        terrainTool.creative = true;
        std::vector<TerrainEdit> cut;
        const float floorR = R + G.level - 2.5f;
        for (float o = G.edge - 3.0f; o <= G.edge + 18.0f; o += 0.8f) {
            const Vector3 d = Along(R, G.hit, G.side, o);
            for (float y = 1.4f; y <= 5.4f; y += 1.0f) cut.push_back({ Vector3Scale(d, floorR + y), 1.4f, -1.0f, true });
        }
        const Vector3 pit = Along(R, G.hit, G.side, G.edge + 23.0f);
        for (float y = 1.0f; y <= 7.0f; y += 2.0f) cut.push_back({ Vector3Scale(pit, R + G.level - 5.0f + y), 6.0f, -1.0f, true });
        ApplyTerrainEdits(*c.body, cut.data(), cut.size(), EditCause::Test);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        const Vector3 dir = Along(R, G.hit, G.side, G.edge + 9.0f);
        Plot* p = c.body->plots->plotFor(Vector3Scale(dir, R + G.level + 0.5f), 0.0f, true, Vector3CrossProduct(dir, G.side));
        c.check("wheel placed", BuildTool_Place(*c.body, *p, RotationPlot_PartAt(PartType::WaterWheel, { -1, -4, 0 }, 0), false));
        G.plot = p->id;
        G.wheel = p->partAt({ 0, -3, 0 });
        G.dip = p->toBody({ 0.25f, -1.85f, 0.25f });
        return true;
    });
    // S0's last minute at the wheel is what gets held, so it must have turned that long (a drain at the pit keeps it flowing)
    s.step("the wheel turns for over a minute", 400.0, [](ScenarioCtx& c) {
        Stand(c, Along(c.field->radius, G.hit, G.side, G.edge + 7.0f), 6.0f);
        const double dt = c.t > 0.02 && c.T > G.last ? std::min(0.1, c.T - G.last) : 0.0;
        G.last = c.T;
        const float R = c.field->radius;
        const Vector3 drain = Vector3Scale(Along(R, G.hit, G.side, G.edge + 22.0f), R + G.level - 3.0f);
        if (dt > 0) factorywater::Take(*c.body, drain, 5.0f, factorywater::kUmPerM3 / 4, 98);
        const RotationView v = Wheel(c);
        if (!v.valid || v.rpm == 0.0f) G.turning = -1;
        else if (G.turning < 0) G.turning = c.T;
        c.waitingFor(TextFormat("70 s of turning (%.0f rpm)", v.rpm));
        if (G.turning < 0 || c.T - G.turning < 70.0) return false;
        c.note(TextFormat("turning at %.0f rpm, %.0f s after the dig", v.rpm, c.t));
        return true;
    });
    s.step("walk 300 m away: it keeps turning", 200.0, [](ScenarioCtx& c) {
        const float R = c.field->radius;
        const float away = std::min(300.0f, (float)c.t * 6.0f);
        Stand(c, Along(R, G.hit, G.down, -away), 3.0f);
        const RotationView v = Wheel(c);
        if (away < 300.0f) return false;
        if (G.away < 0) G.away = c.T;
        if (c.T - G.away < 30.0) return false;
        G.held = v.rpm;
        c.note(TextFormat("300 m away: %.0f rpm", v.rpm));
        c.check("S0's window has left the wheel", s0world::NoWindow(*c.body, G.dip));
        c.check("the wheel keeps turning", v.valid && v.rpm != 0.0f);
        Dig(c, 9.0f, 25.0f, 2.0f, 1.0f); // well away from the channel
        return true;
    });
    // back to the wheel for a few seconds and away again: the window returns with the wheel at its edge and reads junk
    s.step("back and away again: the same speed", 250.0, [](ScenarioCtx& c) {
        const float R = c.field->radius, u = (float)c.t;
        const float away = u < 50 ? 300.0f - 6.0f * u : u < 60 ? 0.0f : std::min(300.0f, 6.0f * (u - 60.0f));
        Stand(c, away > 0 ? Along(R, G.hit, G.down, -away) : Along(R, G.hit, G.side, G.edge + 7.0f), away > 0 ? 3.0f : 6.0f);
        if (u < 140.0f) return false;
        c.check("S0's window has left the wheel again", s0world::NoWindow(*c.body, G.dip));
        c.check("still the held speed", Wheel(c).rpm == G.held);
        return true;
    });
    s.step("a dig well away drops nothing", 30.0, [](ScenarioCtx& c) {
        if (c.t < 3.0) return false;
        c.check("same speed", Wheel(c).rpm == G.held);
        const float R = c.field->radius;
        G.lines = RotationSources_SaveLines(c.body->id);
        const Vector3 channel = Vector3Scale(Along(R, G.hit, G.side, G.edge + 12.0f), R + G.level - 1.0f);
        c.check("the pour was taken", factorywater::Pour(*c.body, channel, factorywater::kUmPerM3 / 10, 98) > 0);
        return true;
    });
    s.step("a pour into the channel stops it", 30.0, [](ScenarioCtx& c) {
        if (c.t < 3.0) return false;
        c.check("the pour dropped the held reading", Wheel(c).rpm == 0.0f);
        // put it back through the save lines (a load), for the dig
        for (const std::string& line : G.lines) {
            std::istringstream in(line);
            std::string tag;
            uint32_t plot = 0;
            int part = 0;
            in >> tag >> plot >> part;
            std::vector<std::string> words;
            for (std::string w; in >> w;) words.push_back(w);
            RotationSources_LoadLine(c.body->id, plot, part, words);
        }
        return true;
    });
    s.step("its save line brings it back", 30.0, [](ScenarioCtx& c) {
        if (c.t < 3.0) return false;
        c.check("the held speed is back", Wheel(c).rpm == G.held);
        const float R = c.field->radius;
        Dig(c, 5.0f, 2.5f, 0.5f, 1.0f); // into the channel's bank
        return true;
    });
    s.step("a dig in the bank stops it", 30.0, [](ScenarioCtx& c) {
        if (c.t < 3.0) return false;
        const RotationView v = Wheel(c);
        c.note(TextFormat("after the dig in the bank: %.0f rpm", v.rpm));
        c.check("the held reading is gone", v.rpm == 0.0f);
        return true;
    });
}
