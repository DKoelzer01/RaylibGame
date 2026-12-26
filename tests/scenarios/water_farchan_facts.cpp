// diag (never merged): a wheel and a pump intake on a player-dug channel, and a control wheel in the river, as the
// player walks away. RAYLIBGAME_WATER_S0_ONLY=1 (S0) or RAYLIBGAME_WATER_S0=0 (old water). Reports only.
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "factorywater.h"
#include "fluid.h"
#include "player.h"
#include "plots.h"
#include "rivers.h"
#include "rotationplot.h"
#include "rotationsources.h"
#include "s0world.h"
#include "terraintool.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include "s0_water_helper.h"
#include <string>
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <vector>

namespace {
struct F {
    Vector3 hit{}, side{}, down{};
    float half = 0, level = 0;
    uint64_t body = 0;
    uint32_t chanPlot = 0, riverPlot = 0;
    int chanWheel = -1, riverWheel = -1;
    Vector3 chanDip{}, riverDip{}, intake{};
    double t0 = 0, next = 0, took = 0;
    int phase = -1;
} G;

Vector3 Along(float R, Vector3 from, Vector3 out, float m) { return Vector3Normalize(Vector3Add(Vector3Scale(from, R), Vector3Scale(out, m))); }

void Stand(ScenarioCtx& c, Vector3 dir, float up) {
    const float R = c.field->radius;
    const Vector3 local = Vector3Scale(dir, R + std::max(c.field->elevation(dir), G.level) + up);
    c.camera(local, Vector3Scale(dir, R + G.level), dir); // body-local; moves the player too
}

void Report(ScenarioCtx& c, const char* what) {
    const float R = c.field->radius;
    const Vector3 cam = c.body->toLocal(c.world.camera.position);
    const float dist = Vector3Distance(Vector3Scale(Vector3Normalize(cam), R), Vector3Scale(G.hit, R));
    const RotationView a = Factory::RotationAt(G.body, G.chanPlot, G.chanWheel), b = Factory::RotationAt(G.body, G.riverPlot, G.riverWheel);
    // the pump's intake as waterworks.cpp asks it: S0 first, the old water where S0 says it is not S0's
    const double got = 0.0; // no pump take: a water edit on the channel drops the held reading
    s0spot::Sample s;
    const bool q = s0world::Query(*c.body, G.chanDip, s);
    std::string depths = "FACT depth over channel floor (river-1m, +3, +9, +14, +18, pit) m:";
    for (float o : { -1.0f, 3.0f, 9.0f, 14.0f, 18.0f, 23.0f }) {
        const Vector3 d = Along(R, G.hit, G.side, G.half + o);
        depths += TextFormat(" %.2f", s0water::SurfaceAbove(*c.body, Vector3Scale(d, R + G.level - 2.5f + 0.15f), 6.0f));
    }
    depths += TextFormat(" | river mid %.2f | ground over level at +9 %.2f", s0water::SurfaceAbove(*c.body, Vector3Scale(G.hit, R + G.level - 1.0f), 6.0f),
                         c.field->elevation(Along(R, G.hit, G.side, G.half + 9.0f)) - G.level);
    c.note(depths);
    auto hint = [&](uint32_t id, int part) -> const char* {
        for (auto& pl : c.body->plots->plots)
            if (pl->id == id) { const char* h = RotationSources_WheelHint(*c.body, *pl, part); return h ? h : "turning"; }
        return "?";
    };
    for (int k = 0; k < 2; ++k) {
        const Vector3 at = k ? G.riverDip : G.chanDip;
        s0spot::Sample w;
        const bool in = s0world::Query(*c.body, at, w);
        c.note(TextFormat("FACT %s wheel: hint '%s', s0 speed %.2f under=%d surf-level %.2f, oldsim flow %.3f", k ? "river" : "channel",
                          hint(k ? G.riverPlot : G.chanPlot, k ? G.riverWheel : G.chanWheel), in ? Vector3Length(w.velocity) : -1.0f, in && w.underwater,
                          in ? w.surfM - (w.heightM + (R + G.level - Vector3Length(at))) : -99.0f,
                          Fluid::Simulated(*c.body, at) ? Vector3Length(Fluid::FlowAt(*c.body, at, 1.0f)) : -1.0f));
    }
    c.note(TextFormat("FACT %s t=%.0f away=%.0f m | channel wheel valid=%d rpm=%.0f | river wheel valid=%d rpm=%.0f | pump take %.3f (total %.2f) m3 | at channel dip: s0 answers=%d under=%d, oldsim=%d, current chan %.2f river %.2f",
                      what, c.T - G.t0, dist, a.valid, a.rpm, b.valid, b.rpm, got, G.took, q, q && s.underwater, Fluid::Simulated(*c.body, G.chanDip),
                      Vector3Length(RiverCurrent(c.body, c.body->toWorld(G.chanDip))), Vector3Length(RiverCurrent(c.body, c.body->toWorld(G.riverDip)))));
}

// axis: m from the river's centre line along the channel; each cell: S0 window depth (x = no answer) / FarLevel depth (g = generated answers)
void Map(ScenarioCtx& c, const char* what) {
    const float R = c.field->radius;
    const Vector3 cam = c.body->toLocal(c.world.camera.position);
    c.note(TextFormat("PROBE %s away=%.0f wheel dip h-level %.2f", what, Vector3Distance(Vector3Scale(Vector3Normalize(cam), R), Vector3Scale(G.hit, R)), Vector3Length(G.chanDip) - R - G.level));
    for (float o = 5.0f; o <= 29.0f; o += 1.0f) {
        std::string line = TextFormat("PROBE %s o=%02.0f", what, o);
        for (int l = -2; l <= 2; ++l) {
            const Vector3 base = Along(R, G.hit, G.down, (float)l);
            const Vector3 p = Vector3Scale(Along(R, base, G.side, o), Vector3Length(G.chanDip));
            s0spot::Sample w;
            float surf = NAN, bed = 0;
            const bool q = s0world::Query(*c.body, p, w), f = s0world::FarLevel(*c.body, p, surf, bed);
            line += TextFormat(" | l%+d %s", l, q ? TextFormat("%.2f b%.1f", std::isnan(w.surfM) ? 0.0f : w.surfM - w.bedM, Vector3Length(p) - w.heightM + w.bedM - R - G.level) : "x");
            line += f ? TextFormat("/%.2f", std::isnan(surf) ? 0.0f : surf - bed) : "/g";
            if (l == 0) line += TextFormat(" k%d r%.1f", c.field->waterSourceAt(Vector3Normalize(p)).kind, c.field->rivers()->nearest(Vector3Normalize(p), 60.0f).dist);
        }
        c.note(line);
    }
}

bool Phase(ScenarioCtx& c, const char* what, float awayM, double seconds, double every) {
    Factory::Sync(c.world);
    if (awayM > 0) Stand(c, Along(c.field->radius, G.hit, G.down, -std::min(awayM, (float)c.t * 6.0f)), 3.0f); // walking pace
    else Stand(c, Along(c.field->radius, G.hit, G.side, G.half + 7.0f), 6.0f);
    if (c.t >= G.next) {
        Report(c, what);
        const std::string w = what;
        if ((w == "near" && G.next >= 189) || (w == "away300" && (G.next < 25 || G.next > 85))) Map(c, what);
        G.next += every;
    }
    c.waitingFor(what);
    if (c.t < seconds) return false;
    G.next = 0;
    return true;
}
} // namespace

SCENARIO("water/farchan-facts") {
    s.tags = { "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 900.0;
    s.record = false;
    s.step("an idle world", 180.0, [](ScenarioCtx& c) { return c.T > 1.0 && WorldIdle(); });
    s.step("find a river with low banks", 30.0, [](ScenarioCtx& c) {
        G = F{};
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
                if (!h.found || h.depth < 1.5f) continue;
                const float level = c.field->waterSourceAt(d).level;
                Vector3 side = Vector3Normalize(Vector3CrossProduct(h.down, d));
                for (int sgn = 0; sgn < 2; ++sgn, side = Vector3Negate(side)) {
                    bool ok = true;
                    for (float o = h.halfWidth + 2.0f; o <= h.halfWidth + 28.0f && ok; o += 2.0f) {
                        const Vector3 q = Along(R, d, side, o);
                        const float e = c.field->elevation(q) - level;
                        ok = !c.field->waterSourceAt(q).kind && e > -0.3f && e < 2.5f;
                    }
                    if (!ok) continue;
                    G.hit = d; G.side = side; G.half = h.halfWidth; G.level = level;
                    G.down = Vector3Normalize(Vector3Subtract(h.down, Vector3Scale(d, Vector3DotProduct(h.down, d))));
                    c.note(TextFormat("FACT river %.0f m from spawn, depth %.1f, half width %.1f, level %.2f", r, h.depth, h.halfWidth, level));
                    return true;
                }
            }
        c.fail("no river spot");
        return true;
    });
    s.step("go there", 180.0, [](ScenarioCtx& c) {
        Stand(c, Along(c.field->radius, G.hit, G.side, G.half + 7.0f), 6.0f);
        c.waitingFor("the world round the river");
        return c.t > 8.0;
    });
    s.step("dig a channel to a pit, place two wheels", 30.0, [](ScenarioCtx& c) {
        const float R = c.field->radius;
        G.body = c.body->id;
        terrainTool.creative = true;
        std::vector<TerrainEdit> cut;
        const float floorR = R + G.level - 2.5f;
        for (float o = G.half - 1.0f; o <= G.half + 18.0f; o += 0.8f) {
            const Vector3 d = Along(R, G.hit, G.side, o);
            for (float y = 1.4f; y <= 5.4f; y += 1.0f) cut.push_back({ Vector3Scale(d, floorR + y), 1.4f, -1.0f, true });
        }
        const Vector3 pit = Along(R, G.hit, G.side, G.half + 23.0f);
        for (float y = 1.0f; y <= 7.0f; y += 2.0f) cut.push_back({ Vector3Scale(pit, R + G.level - 5.0f + y), 6.0f, -1.0f, true });
        ApplyTerrainEdits(*c.body, cut.data(), cut.size(), EditCause::Test);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        auto place = [&](Vector3 dir, Vector3 flow, uint32_t& plotId, int& wheel, Vector3& dip) {
            const Vector3 origin = Vector3Scale(dir, R + G.level + 0.5f);
            const Vector3 fwd = Vector3CrossProduct(dir, flow); // east = the flow
            Plot* p = c.body->plots->plotFor(origin, 0.0f, true, fwd);
            const bool ok = BuildTool_Place(*c.body, *p, RotationPlot_PartAt(PartType::WaterWheel, { -1, -4, 0 }, 0), false);
            plotId = p->id;
            wheel = p->partAt({ 0, -3, 0 });
            dip = p->toBody({ 0.25f, -1.85f, 0.25f });
            c.check("wheel placed", ok);
        };
        place(Along(R, G.hit, G.side, G.half + 9.0f), G.side, G.chanPlot, G.chanWheel, G.chanDip);
        place(Along(R, G.hit, G.down, 12.0f), G.down, G.riverPlot, G.riverWheel, G.riverDip);
        G.intake = Vector3Scale(Along(R, G.hit, G.side, G.half + 14.0f), R + G.level - 1.8f);
        G.t0 = c.T;
        return true;
    });
    s.step("near", 400.0, [](ScenarioCtx& c) {
        // a drain at the pit keeps the channel flowing; it stops on leaving (a take after that would be a water edit)
        static double last = 0;
        const double dt = c.t > 0.02 && c.T > last ? std::min(0.1, c.T - last) : 0.0;
        last = c.T;
        const Vector3 drain = Vector3Scale(Along(c.field->radius, G.hit, G.side, G.half + 22.0f), c.field->radius + G.level - 3.0f);
        if (dt > 0) factorywater::Take(*c.body, drain, 5.0f, factorywater::kUmPerM3 / 4, 98);
        return Phase(c, "near", 0, 200.0, 10.0);
    });
    s.step("300 m away", 300.0, [](ScenarioCtx& c) { return Phase(c, "away300", 300.0f, 100.0, 10.0); });
        s.step("back", 150.0, [](ScenarioCtx& c) { return Phase(c, "back", 0, 20.0, 10.0); });
}
