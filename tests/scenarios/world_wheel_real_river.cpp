// world/wheel-real-river (#6008): water wheels on three real rivers of seed 42 (small, normal, large by width), one with
// its bottom in the water and one on the bank at each, first on the old water, then the same wheels with the world's S0
// setting on. A measurement: it prints a "TABLE" line per wheel (RPM, the aim panel's hint, the water at the dip point)
// and checks only that it could measure. It judges no speed. A frame near a river is slow on the headless build, so
// RL_WHEEL_RIVER=0|1|2 measures one river a run (unset: all three, which does not fit the sandbox's 15 minutes).
#include "scenario.h"
#include "buildtool.h"
#include "factory.h"
#include "fluid.h"
#include "plots.h"
#include "rivers.h"
#include "rotationplot.h"
#include "rotationsources.h"
#include "s0source.h"
#include "s0world.h"
#include "terraintool.h"
#include "voxel.h"
#include "wheelreach.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <string>
#include <vector>

namespace {
struct Wheel { Plot* plot = nullptr; int part = -1; };
struct River {
    const char* size = "";
    Vector3 dir{}, down{}, cross{};
    float width = 0, depth = 0, slope = 0, level = 0;
    Wheel water, bank;
};
River rivers[3];
// (#6008) Seed 7's "normal" pick is the mouth of a 2 m head stream in the backwater of a confluence, and S0 gives that head no
// source (the water lane's fix): its wheel sample moves 80 m down the main stem. The old spot is kept, only to report whether
// water moves there.
const Vector3 kSeed7Old{ -0.666357f, -0.476451f, 0.573552f };
Vector3 oldSpot{};
uint64_t startTick = 0, lastMark = 0;
bool covered = false;

Vector3 Dip(const Wheel& w) { return w.plot->toBody({ 0.25f, (w.plot->parts[w.part].origin.y + 1.5f) * kCellSize - RotationSources::kWheelRadius * 0.8f, 0.25f }); }

bool Pick(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    const RiverNetwork* net = f.rivers();
    if (!net) return false;
    std::vector<RiverNetwork::Link> links;
    net->forEachLink([&](const RiverNetwork::Link& l) { if (!l.inLake && l.la > 5.0f) links.push_back(l); });
    std::sort(links.begin(), links.end(), [](const RiverNetwork::Link& a, const RiverNetwork::Link& b) { return a.wa + a.wb < b.wa + b.wb; });
    if (links.size() < 100) return false;
    const Vector3 spawn = c.spawnDirLocal();
    const float q[3] = { 0.10f, 0.50f, 0.95f };
    const char* names[3] = { "small", "normal", "large" };
    for (int k = 0; k < 3; ++k) {
        const size_t lo = (size_t)((q[k] - 0.04f) * links.size()), hi = (size_t)((q[k] + 0.04f) * links.size());
        std::vector<RiverNetwork::Link> band(links.begin() + lo, links.begin() + hi);
        auto mid = [](const RiverNetwork::Link& l) { return Vector3Normalize(Vector3Add(l.a, l.b)); };
        std::sort(band.begin(), band.end(), [&](const RiverNetwork::Link& a, const RiverNetwork::Link& b) { return Vector3DotProduct(mid(a), spawn) > Vector3DotProduct(mid(b), spawn); });
        bool got = false;
        for (const RiverNetwork::Link& l : band) {
            const Vector3 d0 = mid(l);
            const RiverNetwork::Hit h0 = net->nearest(d0, 250.0f);
            if (!h0.found) continue;
            const Vector3 across = Vector3Normalize(Vector3CrossProduct(d0, h0.down));
            Vector3 best = d0;
            float bd = h0.dist;
            for (float t = -90.0f; t <= 90.0f; t += 0.5f) {
                const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(d0, f.radius), Vector3Scale(across, t)));
                const RiverNetwork::Hit h = net->nearest(d, 250.0f);
                if (h.found && h.dist < bd) { bd = h.dist; best = d; }
            }
            const RiverNetwork::Hit h = net->nearest(best, 250.0f);
            const float w = f.waterElevation(best), e = f.elevation(best);
            float lake = 0.0f;
            bool fall = false, near = false;
            net->forEachFallNear(best, 60.0f, [&](const RiverNetwork::Fall&) { fall = true; });
            for (int j = 0; j < k; ++j) near |= Vector3Distance(rivers[j].dir, best) * f.radius < 2500.0f;
            if (bd > 2.0f || w == PlanetField::kNoWater || w < 5.0f || w - e < 0.25f || net->lakeAt(best, lake) || fall || near) continue;
            River& r = rivers[k];
            r = River{};
            r.size = names[k];
            r.dir = best;
            r.down = Vector3Normalize(h.down);
            r.cross = Vector3Normalize(Vector3CrossProduct(best, r.down));
            r.width = 2.0f * h.halfWidth;
            r.depth = w - e;
            r.slope = h.slope;
            r.level = w;
            if (k == 1 && Vector3Distance(best, kSeed7Old) * f.radius < 10.0f) {
                oldSpot = best;
                Vector3 p = best, down = r.down;
                for (int step = 0; step < 20; ++step) { // 4 m on, then back to the centreline
                    p = Vector3Normalize(Vector3Add(Vector3Scale(p, f.radius), Vector3Scale(down, 4.0f)));
                    const Vector3 cr = Vector3Normalize(Vector3CrossProduct(p, down));
                    Vector3 near = p;
                    float nd = 1e9f;
                    for (float t = -6.0f; t <= 6.0f; t += 0.25f) {
                        const Vector3 cand = Vector3Normalize(Vector3Add(Vector3Scale(p, f.radius), Vector3Scale(cr, t)));
                        const RiverNetwork::Hit hc = net->nearest(cand, 250.0f);
                        if (hc.found && hc.dist < nd) { nd = hc.dist; near = cand; }
                    }
                    p = near;
                    down = Vector3Normalize(net->nearest(p, 250.0f).down);
                }
                const RiverNetwork::Hit hp = net->nearest(p, 250.0f);
                r.dir = p;
                r.down = down;
                r.cross = Vector3Normalize(Vector3CrossProduct(p, down));
                r.width = 2.0f * hp.halfWidth;
                r.level = f.waterElevation(p);
                r.depth = r.level - f.elevation(p);
                r.slope = hp.slope;
                printf("TABLE seed 7 normal: wheel moved 80 m down the main stem (the old spot has no S0 source at its head)\n");
            }
            got = true;
            break;
        }
        if (!got) return false;
    }
    return true;
}

// A wheel on a plot of its own at `ground`, its axis across the river, its lowest cell at plot height 0 + oy.
bool Put(ScenarioCtx& c, const River& r, Vector3 ground, int oy, Wheel& out) {
    if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
    out.plot = c.body->plots->plotFor(ground, 0.0f, true, r.cross);
    if (!out.plot || !BuildTool_Place(*c.body, *out.plot, RotationPlot_PartAt(PartType::WaterWheel, { -1, oy, 0 }, 0), false)) return false;
    out.part = out.plot->partAt({ 0, oy + 1, 0 });
    return out.part >= 0;
}

bool Build(ScenarioCtx& c, River& r) {
    const PlanetField& f = *c.field;
    // In the water: the dip point (plot height -0.35) 0.35 m under the surface, or half the depth in a shallower river.
    const float lift = std::max(0.0f, 0.35f - 0.5f * r.depth);
    if (!Put(c, r, Vector3Scale(r.dir, f.radius + r.level + lift), -1, r.water)) return false;
    // On the bank: the first ground across the river 0.3 m or more over the water.
    for (float t = 0.5f * r.width; t < 200.0f; t += 0.5f)
        for (float side : { 1.0f, -1.0f }) {
            const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(r.dir, f.radius), Vector3Scale(r.cross, side * t)));
            const float e = f.elevation(d);
            if (e < r.level + 0.3f) continue;
            c.note(TextFormat("%s: bank wheel %.1f m from the centreline, ground %.2f m over the water", r.size, t, e - r.level));
            return Put(c, r, Vector3Scale(d, f.radius + e), 0, r.bank);
        }
    return false;
}

void Look(ScenarioCtx& c, const River& r) {
    const Vector3 at = Vector3Scale(r.dir, c.field->radius + r.level);
    c.camera(Vector3Add(at, Vector3Add(Vector3Scale(r.dir, 6.0f), Vector3Scale(r.cross, 8.0f))), at, r.dir);
}

// What S0 gives at a wet point: the discharge through the section, the drop across the wheel, and the RPM by the surface
// speed alone (the rule before #6008's flow and drop) and by the new rule.
void Flow(ScenarioCtx& c, const Wheel& w, const char* size, const char* where, const char* what, Vector3 at, const s0spot::Sample& wet) {
    const Vector3 up = Vector3Normalize(at), axis = w.plot->north, t = Vector3CrossProduct(axis, up);
    const WheelReach::Section sec = WheelReach::Ask([&c](Vector3 p, s0spot::Sample& out) { return s0world::Query(*c.body, p, out); }, at, axis, up, RotationSources::kWheelRadius);
    const float along = Vector3DotProduct(wet.velocity, t), v = WheelReach::Speed(sec, along, RotationSources::kWheelDipArea, RotationSources::kStillMps);
    printf("TABLE   %s %s %s: discharge %.3f m3/s, drop %.3f m (up %.3f, down %.3f), along %.3f, rpm surface-speed %d, rpm flow-drop %d\n",
           size, where, what, sec.dischargeM3s, sec.dropM(), sec.upSurfM, sec.downSurfM, along,
           RotationSources::WaterWheelRpm(wet.velocity, axis, up), RotationSources::WaterWheelRpm(Vector3Scale(t, v), axis, up));
    printf("TABLE   %s %s %s: power %d SU\n", size, where, what, RotationSources::WheelPowerSu(sec, along));
    // the rule's two terms (speed with the head, speed the discharge allows), the RPM without the 16 cap, and the water at the wheel
    const float head = sqrtf(along * along + 2.0f * 9.81f * sec.dropM()), bySupply = fabsf(sec.dischargeM3s) / RotationSources::kWheelDipArea;
    const float depth = wet.surfM - wet.bedM;
    printf("TABLE   %s %s %s: head speed %.3f, supply speed %.3f, wheel speed %.3f m/s, rpm uncapped %.1f, column depth %.3f, unit flow %.3f m2/s\n",
           size, where, what, head, bySupply, fabsf(v), fabsf(v) * 0.8f / RotationSources::kWheelRadius * 60.0f / (2.0f * PI), depth, depth * along);
}

void Row(ScenarioCtx& c, const River& r, const Wheel& w, const char* where, bool s0, double s0Sec) {
    const Vector3 dip = Dip(w);
    const RotationView v = Factory::RotationAt(c.body->id, w.plot->id, w.part);
    const char* hint = RotationSources_WheelHint(*c.body, *w.plot, w.part);
    s0spot::Sample s;
    const bool in = s0world::Query(*c.body, dip, s);
    const float len = Vector3Length(dip), elev = len - c.field->radius;
    const float genW = c.field->waterElevation(Vector3Scale(dip, 1.0f / len));
    const bool sim = Fluid::Simulated(*c.body, dip);
    Vector3 vel = in ? s.velocity : sim ? Vector3Scale(Fluid::FlowAt(*c.body, dip, 1.0f), 1.0f / RotationSources::kWheelDipArea)
                                        : RiverCurrent(c.body, c.body->toWorld(dip));
    const Vector3 gen = c.body->dirToLocal(RiverCurrent(c.body, c.body->toWorld(dip)));
    printf("TABLE   %s %s generated river current %.3f m/s, rpm %d\n", r.size, where, Vector3Length(RiverCurrent(c.body, c.body->toWorld(dip))),
           RotationSources::WaterWheelRpm(Vector3Scale(gen, Vector3Length(RiverCurrent(c.body, c.body->toWorld(dip)))), w.plot->north, Vector3Normalize(dip)));
    const int floorSu = 16 * (int)lroundf(fabsf(v.rpm)); // the capacity before #6008's power rule; RPM is unchanged
    printf("TABLE   %s %s factory: rpm %.0f, capacity %d SU (by RPM alone %d SU), %s\n", r.size, where, v.rpm, v.capacity, floorSu, v.status);
    if (s0) c.check(std::string(r.size) + " " + where + ": no less capacity than by RPM alone", v.capacity >= floorSu);
    printf("TABLE %s %s s0=%d t=%.0f rpm=%.0f valid=%d hint=\"%s\" source=%s speed=%.3f along=%.3f", r.size, where, s0 ? 1 : 0, s0Sec, v.rpm,
           v.valid ? 1 : 0, hint ? hint : "-", in ? "s0" : sim ? "sim" : "river", Vector3Length(vel),
           fabsf(Vector3DotProduct(in || sim ? vel : c.body->dirToLocal(vel), r.down)));
    if (in) printf(" underwater=%d dipUnderSurface=%.2f columnDepth=%.2f dipOverBed=%.2f\n", s.underwater ? 1 : 0, s.surfM - s.heightM, s.surfM - s.bedM, s.heightM - s.bedM);
    else printf(" genDipUnderSurface=%.2f\n", genW == PlanetField::kNoWater ? -99.0f : genW - elev);
    fflush(stdout);
    // S0's column at the dip point, whether or not the point is in it: heights are metres over the dip point. The speed and
    // the RPM are those of a point in the water, if there is one: what a wheel lowered into it would read.
    if (in && s.underwater) Flow(c, w, r.size, where, "at the dip point", dip, s);
    if (s0) {
        const Vector3 up = Vector3Scale(dip, 1.0f / len);
        const Vector3 axis = w.plot->north;
        bool any = false;
        s0spot::Sample col, wet;
        float colZ = 0;
        for (float z = 4.0f; z >= -6.0f; z -= 0.02f) {
            s0spot::Sample p;
            if (!s0world::Query(*c.body, Vector3Add(dip, Vector3Scale(up, z)), p)) continue; // under the bed: the old water's
            if (!any) { any = true; col = p; colZ = z; }
            if (p.underwater) { wet = p; break; }
        }
        if (!any) printf("TABLE   %s %s column: S0 does not answer from 4 m over to 6 m under the dip point\n", r.size, where);
        else printf("TABLE   %s %s column: bed %.2f, surface %.2f, depth %.2f, speed %.3f, rpm if dipped %d\n", r.size, where,
                    colZ - (col.heightM - col.bedM), colZ + (col.surfM - col.heightM), col.surfM - col.bedM,
                    wet.underwater ? Vector3Length(wet.velocity) : 0.0f, wet.underwater ? RotationSources::WaterWheelRpm(wet.velocity, axis, up) : 0);
        // the wheel's section with its dip point lowered into the water (a hypothetical where the point is over it)
        if (wet.underwater && !(in && s.underwater)) {
            const float z = col.surfM - col.heightM + colZ - std::min(0.1f, 0.5f * (col.surfM - col.bedM));
            const Vector3 at = Vector3Add(dip, Vector3Scale(up, z));
            s0spot::Sample w2;
            if (s0world::Query(*c.body, at, w2) && w2.underwater) Flow(c, w, r.size, where, "if dipped", at, w2);
        }
        fflush(stdout);
    }
}

// (#6008) Probe, RL_WHEEL_PROFILE=1: the river's long profile through the wheel. s: m along the centreline, + downstream.
// "gen": the generated ground and water at any distance; "s0": the window's bed, surface and flow across a section (1 m
// apart, +-12 m), only where the window answers. Heights are m above sea level.
void Profile(ScenarioCtx& c, const River& r, const s0world::World& w) {
    const PlanetField& f = *c.field;
    const RiverNetwork& net = *f.rivers();
    s0world::Wait();
    const s0world::View view = w.view();
    const s0sites::Site* site = w.site();
    printf("PROF window %d, origin %d,%d, region %dx%d, floorRadius-R %.2f, source %.3f m3/s\n", view.window, view.originX,
           view.originY, view.regionNx, view.regionNy, view.floorRadius - f.radius, site ? site->sourceRateMm3s() * 1e-9 : -1.0);
    if (site) {
        const s0sites::Ledger l = site->ledger();
        printf("PROF ledger m3: generated %.1f, sourced %.1f, sunk %.1f, leftEdges %.1f\n", (double)l.generated * 1e-6,
               (double)l.sourced * 1e-6, (double)l.sunk * 1e-6, (double)l.leftEdges * 1e-6);
    }
    // (#6008) every river link (piece) within 300 m: its ends east, north of the wheel and its levels; then S0's section
    // across it every 6 m (+-8 m), Q along the link's own direction
    {
        const Vector3 o = Vector3Scale(r.dir, f.radius);
        const Vector3 e = view.anchor.east, n = view.anchor.north;
        int id = 0;
        net.forEachLink([&](const RiverNetwork::Link& l) {
            const int i = id++;
            const Vector3 a = Vector3Subtract(Vector3Scale(Vector3Normalize(l.a), f.radius), o);
            const Vector3 b = Vector3Subtract(Vector3Scale(Vector3Normalize(l.b), f.radius), o);
            if (std::min(Vector3Length(a), Vector3Length(b)) > 300.0f) return;
            printf("LINK %d a %.0f,%.0f b %.0f,%.0f level %.3f>%.3f width %.1f>%.1f depth %.2f>%.2f |", i, Vector3DotProduct(a, e),
                   Vector3DotProduct(a, n), Vector3DotProduct(b, e), Vector3DotProduct(b, n), l.la, l.lb, l.wa, l.wb, l.da, l.db);
            const Vector3 ab = Vector3Subtract(b, a);
            const float len = Vector3Length(ab);
            for (float x = 0.0f; x < len; x += 6.0f) {
                const Vector3 d = Vector3Normalize(Vector3Add(o, Vector3Add(a, Vector3Scale(ab, x / len))));
                const Vector3 dn = Vector3Normalize(ab), across = Vector3Normalize(Vector3CrossProduct(d, dn));
                const float level = l.la + (l.lb - l.la) * x / len;
                float q = 0.0f, depth = 0.0f, surf = -99.0f;
                int answered = 0;
                for (float t = -8.0f; t <= 8.0f; t += 1.0f) {
                    const Vector3 dd = Vector3Normalize(Vector3Add(Vector3Scale(d, f.radius), Vector3Scale(across, t)));
                    s0spot::Sample p, m;
                    const float z = level + 2.0f;
                    if (!s0world::Query(*c.body, Vector3Scale(dd, f.radius + z), p)) continue;
                    ++answered;
                    const float cb = z - (p.heightM - p.bedM), dp = p.surfM - p.bedM;
                    if (!(dp > 0.01f)) continue;
                    if (dp > depth) { depth = dp; surf = cb + dp; }
                    if (s0world::Query(*c.body, Vector3Scale(dd, f.radius + cb + 0.6f * dp), m) && m.underwater) q += Vector3DotProduct(m.velocity, dn) * dp;
                }
                if (answered) printf(" %.0f:Q%.2f/d%.2f/s%.2f", x, q, depth, surf);
                else printf(" %.0f:-", x);
            }
            printf("\n");
        });
    }
    for (int sign : { -1, 1 }) {
        Vector3 d = r.dir, down = r.down;
        for (int k = 0; k <= 200; ++k) {
            if (k) { // 4 m on, then back to the centreline
                d = Vector3Normalize(Vector3Add(Vector3Scale(d, f.radius), Vector3Scale(down, 4.0f * sign)));
                const Vector3 across = Vector3Normalize(Vector3CrossProduct(d, down));
                Vector3 best = d;
                float bd = 1e9f;
                for (float t = -6.0f; t <= 6.0f; t += 0.25f) {
                    const Vector3 q = Vector3Normalize(Vector3Add(Vector3Scale(d, f.radius), Vector3Scale(across, t)));
                    const RiverNetwork::Hit h = net.nearest(q, 250.0f);
                    if (h.found && h.dist < bd) { bd = h.dist; best = q; }
                }
                d = best;
            }
            const RiverNetwork::Hit h = net.nearest(d, 250.0f);
            if (!h.found) break;
            down = Vector3Normalize(h.down);
            if (sign > 0 && k == 0) continue;
            const Vector3 across = Vector3Normalize(Vector3CrossProduct(d, down));
            const float gw = f.waterElevation(d), ge = f.elevation(d);
            float gmin = 1e9f;
            for (float t = -12.0f; t <= 12.0f; t += 1.0f)
                gmin = std::min(gmin, f.elevation(Vector3Normalize(Vector3Add(Vector3Scale(d, f.radius), Vector3Scale(across, t)))));
            float bed = 1e9f, surfMax = -1e9f, surfMin = 1e9f, q = 0.0f, depth = 0.0f, speed = 0.0f;
            int wetN = 0, answered = 0;
            for (float t = -12.0f; t <= 12.0f; t += 1.0f) {
                const Vector3 dd = Vector3Normalize(Vector3Add(Vector3Scale(d, f.radius), Vector3Scale(across, t)));
                s0spot::Sample p;
                float z = h.level + 2.0f;
                if (!s0world::Query(*c.body, Vector3Scale(dd, f.radius + z), p)) continue;
                ++answered;
                const float cb = z - (p.heightM - p.bedM);
                bed = std::min(bed, cb);
                if (!(p.surfM - p.bedM > 0.01f)) continue;
                const float cs = z + (p.surfM - p.heightM), dp = cs - cb;
                ++wetN;
                surfMax = std::max(surfMax, cs);
                surfMin = std::min(surfMin, cs);
                s0spot::Sample m;
                if (s0world::Query(*c.body, Vector3Scale(dd, f.radius + cb + 0.6f * dp), m) && m.underwater) {
                    const float along = Vector3DotProduct(m.velocity, down);
                    q += along * dp;
                    speed = std::max(speed, fabsf(along));
                }
                depth = std::max(depth, dp);
            }
            int fall = 0;
            net.forEachFallNear(d, 6.0f, [&](const RiverNetwork::Fall&) { fall = 1; });
            const Vector3 body = Vector3Scale(d, f.radius + h.level);
            const int wx = view.regionNx / 2 + (int)floorf(Vector3DotProduct(body, view.anchor.east)) - view.originX;
            const int wy = view.regionNy / 2 + (int)floorf(Vector3DotProduct(body, view.anchor.north)) - view.originY;
            printf("PROF s %4d | gen level %.3f water %.3f centre %.3f min %.3f slope %.4f hw %.1f depth %.2f fall %d piece %d q %.3f | win %d,%d",
                   sign * 4 * k, h.level, gw == PlanetField::kNoWater ? -99.0f : gw, ge, gmin, h.slope, h.halfWidth, h.depth, fall,
                   h.piece, s0source::NaturalDischargeM3s(f, d), wx, wy);
            if (answered) printf(" | s0 bed %.3f surf %.3f..%.3f depth %.2f wet %d/%d Q %.3f vmax %.3f\n", bed, wetN ? surfMin : -99.0f,
                                 wetN ? surfMax : -99.0f, depth, wetN, answered, q, speed);
            else printf(" | s0 -\n");
        }
    }
    fflush(stdout);
}
} // namespace

SCENARIO("world/wheel-real-river") {
    s.tags = { "slow" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 890.0;
    s.args = { "--day" };
    s.record = false;
    s.step("three rivers and their wheels", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        terrainTool.creative = true;
        if (!c.check("three rivers found", Pick(c))) return true;
        const char* only = getenv("RL_WHEEL_RIVER");
        for (River& r : rivers) {
            if (only && atoi(only) != (int)(&r - rivers)) continue;
            printf("TABLE river %s: width %.1f m, depth at the wheel %.2f m, slope %.4f, level %.1f m, dir %.6f,%.6f,%.6f\n",
                   r.size, r.width, r.depth, r.slope, r.level, r.dir.x, r.dir.y, r.dir.z);
            c.check(std::string(r.size) + ": both wheels placed", Build(c, r));
        }
        return true;
    });
    for (int pass = 0; pass < 2; ++pass)
        for (int k = 0; k < 3; ++k) {
            static const char* names[2][3] = { { "old water, small", "old water, normal", "old water, large" }, { "S0, small", "S0, normal", "S0, large" } };
            s.step(names[pass][k], 600.0, [pass, k](ScenarioCtx& c) {
                River& r = rivers[k];
                if (!r.water.plot || !r.bank.plot) return true;
                const bool s0 = pass == 1;
                const char* onlyPass = getenv("RL_WHEEL_PASS"); // 0: old water, 1: S0; unset: both
                if (onlyPass && atoi(onlyPass) != pass) return true;
                s0world::SetWorldSetting(s0);
                Look(c, r);
                Factory::Sync(c.world);
                if (!s0) {
                    c.waitingForWall(TextFormat("old water settling, %.0f s", c.t));
                    static const double at[] = { 1.0, 3.0, 8.0, 15.0, 30.0, 60.0 };
                    static int next = 0;
                    if (next < 6 && c.t >= at[next]) {
                        ++next;
                        Row(c, r, r.water, "in-water", false, c.t);
                        fflush(stdout);
                    }
                    if (next < 6 && c.wall < 450.0) return false;
                    return true;
                }
                const s0world::World* w = s0world::Active();
                s0world::Cover cov;
                if (!covered) {
                    c.waitingForWall("S0's window here");
                    if (c.t > 3.0 && w && w->Covering(*c.body, cov)) { covered = true; startTick = w->view().now->tick; lastMark = 0; }
                    else if (c.t > 120.0 && c.wall > 450.0) { // a loaded machine builds the window slowly
                        printf("TABLE %s: no S0 window with water here after %.0f s\n", r.size, c.wall);
                        c.check(std::string(r.size) + ": S0 answered", false);
                        return true;
                    }
                    return false;
                }
                if (!w || !w->view().now) return false;
                const uint64_t ticks = w->view().now->tick - startTick;
                const uint64_t marks[] = { 200, 800, 1600, 2400, 3200 }; // 5 .. 80 s of S0 (40 ticks/s)
                c.waitingForWall(TextFormat("S0 %llu ticks", (unsigned long long)ticks));
                if (lastMark < 5 && ticks >= marks[lastMark]) {
                    Row(c, r, r.water, "in-water", true, ticks / 40.0);
                    Row(c, r, r.bank, "bank", true, ticks / 40.0);
                    ++lastMark;
                }
                if (lastMark < 5 && !(lastMark > 0 && c.wall > 540.0)) return false;
                if (k == 1 && Vector3Length(oldSpot) > 0.5f) { // a report, not a wheel target and not a check: needs the water lane's fix
                    const Vector3 at = Vector3Scale(oldSpot, c.field->radius + c.field->waterElevation(oldSpot) - 0.35f);
                    s0spot::Sample p;
                    const bool in = s0world::Query(*c.body, at, p);
                    printf("TABLE seed 7 old spot (SKIPPED until S0 sources heads inside a window): s0=%d underwater=%d speed %.3f m/s\n",
                           in ? 1 : 0, in && p.underwater ? 1 : 0, in && p.underwater ? Vector3Length(p.velocity) : 0.0f);
                }
                if (getenv("RL_WHEEL_PROFILE")) Profile(c, r, *w);
                covered = false;
                return true;
            });
        }
}

// world/wheel-sample-cost (#6008): what the twice-a-second wheel sample costs for 20 wheels in one river under S0 (the
// flow-and-drop rule walks the river's section for each). Times RotationSources_Update itself (every call forced to sample),
// one call a frame. RL_WHEEL_RIVER picks the river (default 2, the large one: the longest walk). Run it at -O3.
namespace {
std::vector<double> costMs;
Wheel many[20];
}

SCENARIO("world/wheel-sample-cost") {
    s.tags = { "slow" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 890.0;
    s.args = { "--day" };
    s.record = false;
    s.step("twenty wheels across a river", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        terrainTool.creative = true;
        if (!c.check("three rivers found", Pick(c))) return true;
        const char* e = getenv("RL_WHEEL_RIVER");
        River& r = rivers[e ? atoi(e) : 2];
        const PlanetField& f = *c.field;
        const float lift = std::max(0.0f, 0.35f - 0.5f * r.depth);
        if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
        Plot* plot = c.body->plots->plotFor(Vector3Scale(r.dir, f.radius + r.level + lift), 0.0f, true, r.cross);
        int placed = 0;
        for (int k = 0; plot && k < 20; ++k) {
            const int z = 2 * k - 20; // 1 m apart along the axle, across the river
            if (!BuildTool_Place(*c.body, *plot, RotationPlot_PartAt(PartType::WaterWheel, { -1, -1, z }, 0), false)) continue;
            many[k] = { plot, plot->partAt({ 0, 0, z }) };
            placed += many[k].part >= 0;
        }
        c.check("20 wheels placed", placed == 20);
        printf("COST river %s: width %.1f m, slope %.4f, %d wheels\n", r.size, r.width, r.slope, placed);
        s0world::SetWorldSetting(true);
        Look(c, r);
        covered = false;
        costMs.clear();
        return true;
    });
    s.step("sample them", 700.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        const s0world::World* w = s0world::Active();
        s0world::Cover cov;
        if (!covered) {
            c.waitingForWall("S0's window here");
            if (c.t > 3.0 && w && w->Covering(*c.body, cov)) { covered = true; startTick = w->view().now->tick; }
            return false;
        }
        if (!w || !w->view().now) return false;
        const uint64_t ticks = w->view().now->tick - startTick;
        c.waitingForWall(TextFormat("S0 %llu ticks, %d samples", (unsigned long long)ticks, (int)costMs.size()));
        if (ticks < 400 && c.wall < 400.0) return false;
        RotationSources_Reset();
        const auto a = std::chrono::steady_clock::now();
        RotationSources_Update(c.world);
        const auto b = std::chrono::steady_clock::now();
        costMs.push_back(std::chrono::duration<double, std::milli>(b - a).count());
        if (costMs.size() < 300) return false;
        int wet = 0, s0n = 0;
        for (const Wheel& wh : many) {
            if (!wh.plot || wh.part < 0) continue;
            s0spot::Sample smp;
            const bool in = s0world::Query(*c.body, Dip(wh), smp);
            s0n += in;
            wet += in && smp.underwater;
            printf("COST wheel rpm %.0f, s0 %d, underwater %d\n", Factory::RotationAt(c.body->id, wh.plot->id, wh.part).rpm, in ? 1 : 0, in && smp.underwater ? 1 : 0);
        }
        std::vector<double> v = costMs;
        std::sort(v.begin(), v.end());
        double sum = 0;
        for (double x : v) sum += x;
        printf("COST 20 wheels: %d answered by S0, %d under water, S0 ticks %llu; per sample ms: mean %.3f, p50 %.3f, p95 %.3f, max %.3f (n=%d)\n",
               s0n, wet, (unsigned long long)ticks, sum / v.size(), v[v.size() / 2], v[v.size() * 95 / 100], v.back(), (int)v.size());
        fflush(stdout);
        return true;
    });
}

// world/wheel-real-fall (#6008): what a wheel gets along a real waterfall under S0. It takes the fall nearest the spawn of
// 1 m or more on a river 3 to 12 m wide, evaluates the wheel's own rule every 0.5 m from 8 m upstream to 8 m downstream of
// the lip (0.25 m under S0's surface), then places a wheel at the best point and reads the factory's capacity.
namespace {
RiverNetwork::Fall theFall;
Wheel fallWheel, fastWheel; // fast: upstream of the lip, its power term under the head cap
uint64_t placedAt = 0, loadFrom = 0;
struct Seen { uint64_t tick; int su, rpm; };
std::vector<Seen> seen[2];

// The wheel's line at 90% of its median capacity, over the capacities the factory had: an overload stop is each time the
// capacity falls under the demand (at 16 RPM any stress over 100% stops millstone, saw and press).
void Loaded(const char* name, const std::vector<Seen>& v) {
    if (v.empty()) return;
    std::vector<int> su;
    for (const Seen& e : v) su.push_back(e.su);
    std::sort(su.begin(), su.end());
    const int med = su[su.size() / 2], load = med * 9 / 10;
    int stops = 0, changes = 0;
    bool under = false;
    for (size_t i = 0; i < v.size(); ++i) {
        const bool u = v[i].su < load * std::abs(v[i].rpm) / 16;
        stops += u && !under;
        under = u;
        changes += i && (v[i].su != v[i - 1].su || v[i].rpm != v[i - 1].rpm);
    }
    printf("TABLE LOAD %s: %d frames over %.1f s of S0, capacity min %d / median %d / max %d SU (min/median %.3f), %d changes, load %d SU: %d overload stops\n",
           name, (int)v.size(), (v.back().tick - v.front().tick) / 40.0, su.front(), med, su.back(), med ? (double)su.front() / med : 0.0,
           changes, load, stops);
}
}

SCENARIO("world/wheel-real-fall") {
    s.tags = { "slow" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 890.0;
    s.args = { "--day" };
    s.record = false;
    s.step("a real fall", 200.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        terrainTool.creative = true;
        const PlanetField& f = *c.field;
        const RiverNetwork* net = f.rivers();
        const Vector3 spawn = c.spawnDirLocal();
        const bool small = getenv("RL_WHEEL_FALL") != nullptr; // a fall of about 1.5 m
        float best = -2.0f;
        int count = 0;
        for (const RiverNetwork::Fall& w : net->waterfalls()) {
            const float near = Vector3DotProduct(Vector3Normalize(w.lip), spawn);
            const bool fits = small ? w.drop >= 1.0f && w.drop <= 2.0f : w.drop >= 1.0f;
            count += fits;
            if (fits && w.halfWidth >= 1.5f && w.halfWidth <= 6.0f && near > best) { best = near; theFall = w; }
        }
        printf("TABLE falls of this size: %d of %d\n", count, (int)net->waterfalls().size());
        if (!c.check("a fall found", best > -2.0f)) return true;
        printf("TABLE fall: drop %.2f m, width %.1f m, depth at the lip %.2f m, dir %.6f,%.6f,%.6f\n", theFall.drop, 2.0f * theFall.halfWidth,
               theFall.depth, Vector3Normalize(theFall.lip).x, Vector3Normalize(theFall.lip).y, Vector3Normalize(theFall.lip).z);
        const Vector3 d = Vector3Normalize(theFall.lip);
        s0world::SetWorldSetting(true);
        const Vector3 at = Vector3Scale(d, f.radius + f.elevation(d) + 1.0f);
        const Vector3 cross = Vector3Normalize(Vector3CrossProduct(d, theFall.down));
        c.camera(Vector3Add(at, Vector3Add(Vector3Scale(d, 6.0f), Vector3Scale(cross, 8.0f))), at, d);
        covered = false;
        return true;
    });
    s.step("probe and place", 800.0, [](ScenarioCtx& c) {
        Factory::Sync(c.world);
        const PlanetField& f = *c.field;
        const s0world::World* w = s0world::Active();
        s0world::Cover cov;
        if (!covered) {
            c.waitingForWall("S0's window here");
            if (c.t > 3.0 && w && w->Covering(*c.body, cov)) { covered = true; startTick = w->view().now->tick; }
            return false;
        }
        if (!w || !w->view().now) return false;
        const uint64_t ticks = w->view().now->tick - startTick;
        c.waitingForWall(TextFormat("S0 %llu ticks", (unsigned long long)ticks));
        const Vector3 lip = Vector3Normalize(theFall.lip), down = Vector3Normalize(theFall.down);
        const Vector3 cross = Vector3Normalize(Vector3CrossProduct(lip, down));
        if (!placedAt) {
            if (ticks < 1600 && c.wall < 500.0) return false;
            int bestSu = -1, fastSu = -1;
            Vector3 bestDir{}, fastDir{};
            float bestZ = 0, fastZ = 0;
            for (float x = -8.0f; x <= 8.0f; x += 0.5f) {
                const Vector3 dir = Vector3Normalize(Vector3Add(Vector3Scale(lip, f.radius), Vector3Scale(down, x)));
                s0spot::Sample p;
                float z = f.elevation(dir) + 8.0f;
                bool got = false;
                for (; z > f.elevation(dir) - 2.0f && !(got = s0world::Query(*c.body, Vector3Scale(dir, f.radius + z), p)); z -= 0.5f) {}
                if (!got || !(p.surfM - p.bedM > 0.05f)) { printf("TABLE fall s=%.1f: dry or unanswered\n", x); continue; }
                const float surf = z + (p.surfM - p.heightM), dip = surf - std::min(0.25f, 0.5f * (p.surfM - p.bedM));
                const Vector3 at = Vector3Scale(dir, f.radius + dip);
                s0spot::Sample wet;
                if (!s0world::Query(*c.body, at, wet) || !wet.underwater) { printf("TABLE fall s=%.1f: no water at the dip\n", x); continue; }
                const Vector3 axis = cross, t = Vector3CrossProduct(axis, dir);
                const WheelReach::Section sec = WheelReach::Ask([&c](Vector3 q, s0spot::Sample& out) { return s0world::Query(*c.body, q, out); }, at, axis, dir, RotationSources::kWheelRadius);
                const float along = Vector3DotProduct(wet.velocity, t);
                const int rpm = abs(RotationSources::WaterWheelRpm(Vector3Scale(t, WheelReach::Speed(sec, along, RotationSources::kWheelDipArea, RotationSources::kStillMps)), axis, dir));
                const int su = std::max(16 * rpm, RotationSources::WheelPowerSu(sec, along));
                printf("TABLE fall s=%.1f: surface %.2f, discharge %.2f, drop %.3f, along %.3f, rpm %d, capacity %d SU (by RPM alone %d)\n", x, surf,
                       sec.dischargeM3s, sec.dropM(), along, rpm, su, 16 * rpm);
                if (su > bestSu) { bestSu = su; bestDir = dir; bestZ = dip + 0.35f; }
                if (x <= -3.0f && su > fastSu) { fastSu = su; fastDir = dir; fastZ = dip + 0.35f; }
            }
            if (!c.check("water along the fall", bestSu >= 0)) return true;
            if (!c.body->plots) c.body->plots = std::make_unique<PlotSet>();
            fallWheel.plot = c.body->plots->plotFor(Vector3Scale(bestDir, f.radius + bestZ), 0.0f, true, cross);
            const bool placed = fallWheel.plot && BuildTool_Place(*c.body, *fallWheel.plot, RotationPlot_PartAt(PartType::WaterWheel, { -1, -1, 0 }, 0), false);
            if (!c.check("a wheel placed at the best point", placed)) return true;
            fallWheel.part = fallWheel.plot->partAt({ 0, 0, 0 });
            fastWheel = {};
            if (fastSu > 0) {
                fastWheel.plot = c.body->plots->plotFor(Vector3Scale(fastDir, f.radius + fastZ), 0.0f, true, cross);
                if (fastWheel.plot && fastWheel.plot != fallWheel.plot && BuildTool_Place(*c.body, *fastWheel.plot, RotationPlot_PartAt(PartType::WaterWheel, { -1, -1, 0 }, 0), false))
                    fastWheel.part = fastWheel.plot->partAt({ 0, 0, 0 });
                printf("TABLE fast wheel %s\n", fastWheel.part >= 0 ? "placed" : "not placed");
            }
            placedAt = ticks;
            return false;
        }
        if (ticks < placedAt + 400 && c.wall < 700.0) return false;
        const Wheel* both[2] = { &fallWheel, &fastWheel };
        if (!loadFrom) { loadFrom = ticks; seen[0].clear(); seen[1].clear(); }
        for (int k = 0; k < 2; ++k)
            if (both[k]->part >= 0) {
                const RotationView r = Factory::RotationAt(c.body->id, both[k]->plot->id, both[k]->part);
                if (r.valid) seen[k].push_back({ ticks, r.capacity, (int)lroundf(r.rpm) });
            }
        if (ticks < loadFrom + 4800 && c.wall < 820.0) return false; // 120 s of S0
        Loaded("fall wheel", seen[0]);
        Loaded("fast wheel", seen[1]);
        const RotationView v = Factory::RotationAt(c.body->id, fallWheel.plot->id, fallWheel.part);
        printf("TABLE fall wheel: rpm %.0f, capacity %d SU (by RPM alone %d SU)\n", v.rpm, v.capacity, 16 * (int)lroundf(fabsf(v.rpm)));
        c.check("the wheel at the fall: no less than by RPM alone", v.capacity >= 16 * (int)lroundf(fabsf(v.rpm)));
        return true;
    });
}
