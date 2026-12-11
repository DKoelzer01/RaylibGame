// water/river-on-ground (#631): rivers standing in the air. The river levels and the falls' lips come from the bake's ground,
// and elevation() changes the ground after it (each river's valley cut, #1988; the gullies' relief taken out along rivers):
// a stream ran flat over a slope a bigger river's valley had cut away and fell in front of the hill, and steep streams stood
// over their own valley (the next link down cut it to its lower level). This walks every river's centre line within kReach of
// the start every 10 m and every waterfall there: the bed (level - depth) over the ground, and each lip's ground just upstream
// (a lip over falling ground is a sheet hanging in the air). Field queries only: no chunks needed.
// Budgets (seed 42): staging had 11.7% of the bed over 3 m and 18 of 18 falls hanging; the #631 fix 2.0% and 1 of 18 (plus
// 3 ledges), its gorge heads under a staircase's lips 1.9% and none. The limits 3% and 0.1 of the falls hanging or on a
// ledge are GUESSES with some margin. Box notches (each fall's ground 3 m past the lip, 30 m out from either bank, cut over
// half the drop): 44% of the sides before the gorge head past the lip, 8% after; budget 20% (GUESS).
#include "scenario.h"
#include "rivers.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <string>

namespace {
constexpr float kReach = 6000.0f; // m from the start
}

SCENARIO("water/river-on-ground") {
    s.tags = { "world", "water", "terrain" };
    s.world = ScenarioWorld::Planet;
    s.timeout = 300.0;
    s.record = false;
    s.step("an idle world", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        return c.T > 1.0 && WorldIdle();
    });
    s.step("rivers and falls near the start", 150.0, [](ScenarioCtx& c) {
        const RiverNetwork* net = c.field->rivers();
        if (!c.check("a river network", net != nullptr)) return true;
        const Vector3 home = c.spawnDirLocal();
        const float R = c.field->radius, cosReach = cosf(kReach / R);
        long n = 0, over3 = 0;
        float worst = 0.0f;
        // (#641) A fall's plunge pool is a bowl up to 6 m under its water: the channel's own depth doesn't hold there, and the
        // water fills it (world/surface-consistency checks that it does), so its points are skipped.
        std::vector<std::pair<Vector3, float>> pools; // centre (unit direction), radius (m)
        for (const RiverNetwork::Fall& f : net->waterfalls())
            if (f.poolRadius > 0.0f && Vector3DotProduct(f.lip, home) >= cosReach)
                pools.push_back({ Vector3Normalize(Vector3Add(f.lip, Vector3Scale(f.down, 0.6f * f.poolRadius / R))), f.poolRadius });
        net->forEachCentrePoint(10.0f, [&](Vector3 d, float level, float depth) {
            if (Vector3DotProduct(d, home) < cosReach) return;
            for (const auto& [pc, pr] : pools)
                if (Vector3Distance(d, pc) * R < pr) return;
            float lv, lo;
            if (net->lakeAt(d, lv, lo) && lo < RiverNetwork::kLakeMargin) return; // a lake's water
            const float over = level - depth - c.field->elevation(d, 0.0f);
            ++n;
            if (over > 3.0f) ++over3;
            worst = std::max(worst, over);
        });
        // (#2847) A lip's upstream samples that lie in water are not air under a sheet: a lake's (a fall at a lake's outlet:
        // the lake floor lay 12 m under one's top) or another fall's plunge pool (a staircase of falls, each lip at the rim
        // of the pool above: 54 of seed 2554's 71).
        struct Pool { Vector3 c, lip; float r; };
        std::vector<Pool> allPools;
        const std::vector<RiverNetwork::Fall> all = net->waterfalls();
        for (const RiverNetwork::Fall& f : all)
            if (f.poolRadius > 0.0f) allPools.push_back({ Vector3Normalize(Vector3Add(f.lip, Vector3Scale(f.down, 0.6f * f.poolRadius / R))), f.lip, f.poolRadius });
        auto waterAt = [&](const RiverNetwork::Fall& f, float m) {
            const Vector3 d = Vector3Normalize(Vector3Add(f.lip, Vector3Scale(f.down, m / R)));
            float lv, lo;
            if (net->lakeAt(d, lv, lo) && lo < RiverNetwork::kLakeMargin) return true;
            for (const Pool& p : allPools)
                if (Vector3Distance(d, p.c) * R < p.r && Vector3Distance(p.lip, f.lip) * R > 0.5f) return true;
            return false;
        };
        int falls = 0, hanging = 0, ledges = 0, sides = 0, boxSides = 0;
        float worstLip = 0.0f;
        for (const RiverNetwork::Fall& f : net->waterfalls()) {
            if (Vector3DotProduct(f.lip, home) < cosReach) continue;
            ++falls;
            // The ground 4 and 12 m upstream of the lip: the water runs on it there. More than 3 m under the top at both is a
            // sheet standing out over ground that fell well before the lip (hanging); at 4 m only, the lip sits a few metres
            // past the cliff's edge (a ledge).
            auto at = [&](float m) { return c.field->elevation(Vector3Normalize(Vector3Add(f.lip, Vector3Scale(f.down, m / R))), 0.0f); };
            // (#2847) Measured from the bed (the top less the water's depth at the lip), as the river points above: from the
            // surface, every fall on a river over 3 m deep counted as hanging (7 of 23 on seed 2554, their beds on the ground).
            const float hang = f.top - f.depth - at(-4.0f);
            if (hang > 3.0f && !waterAt(f, -4.0f)) {
                const bool ledge = f.top - f.depth - at(-12.0f) <= 3.0f || waterAt(f, -12.0f);
                ++(ledge ? ledges : hanging);
                // What cut the ground 4 m upstream: the ground before the rivers' valleys and the links lower than the fall
                // whose valleys reach there (how far off, their water and half width).
                const Vector3 up4 = Vector3Normalize(Vector3Add(f.lip, Vector3Scale(f.down, -4.0f / R)));
                std::string near;
                const float base = c.field->elevationBase(up4, 0.0f);
                net->forEachPieceNear(up4, 175.0f, [&](const RiverNetwork::Near& nr) {
                    if (nr.level < f.top - 3.0f) near += TextFormat(" [%.0f m off, water %.1f, half %.1f]", nr.dist, nr.level, nr.halfWidth);
                });
                c.note(TextFormat("  4 m upstream: before water %.1f, river ground %.1f; links within 175 m with water under the top - 3:%s", base,
                                  c.field->riverBankHeight(up4), near.c_str()));
                c.note(TextFormat("%s fall: top %.1f m, water %.1f m deep, drop %.1f m, at %.2f of a %.0f m link; ground at -20/-12/-4/0/+4 m along it %.1f %.1f %.1f %.1f %.1f; lat %.4f lon %.4f",
                                  ledge ? "ledge" : "hanging", f.top, f.depth, f.drop, f.t, f.linkLen, at(-20.0f), at(-12.0f), at(-4.0f), at(0.0f), at(4.0f),
                                  asinf(f.lip.y) * RAD2DEG, atan2f(f.lip.z, f.lip.x) * RAD2DEG));
            }
            worstLip = std::max(worstLip, hang);
            // A box notch: 3 m past the lip and 30 m out from either bank, the valley below was cut down under half the drop,
            // so the cliff ran straight across the whole valley (gorge631 captures); a gorge head keeps that ground up.
            const Vector3 side = Vector3Normalize(Vector3CrossProduct(f.lip, f.down));
            for (float sgn : { -1.0f, 1.0f }) {
                const float off = sgn * (f.halfWidth + 30.0f) / R;
                const Vector3 q = Vector3Normalize(Vector3Add(Vector3Add(f.lip, Vector3Scale(f.down, 3.0f / R)), Vector3Scale(side, off)));
                ++sides;
                if (f.top - c.field->elevation(q, 0.0f) > 0.5f * f.drop) ++boxSides;
            }
        }
        // (#2525) Every fall on the planet, the same two samples (a levels change is judged planet-wide; no budget yet).
        long allFalls = 0, allHanging = 0, allLedges = 0, badSteep = 0, inWater = 0, steepFalls = 0;
        for (const RiverNetwork::Fall& f : all) {
            auto dirAt = [&](float m) { return Vector3Normalize(Vector3Add(f.lip, Vector3Scale(f.down, m / R))); };
            auto at = [&](float m) { return c.field->elevation(dirAt(m), 0.0f); };
            ++allFalls;
            const bool steep = f.drop > std::max(2.0f, 0.4f * f.linkLen); // the slope rule's falls; the rest are rock steps (#2525)
            steepFalls += steep;
            if (f.top - f.depth - at(-4.0f) <= 3.0f) continue;
            if (waterAt(f, -4.0f)) { ++inWater; continue; }
            const bool ledge = f.top - f.depth - at(-12.0f) <= 3.0f || waterAt(f, -12.0f);
            ++(ledge ? allLedges : allHanging);
            badSteep += steep;
            if (allHanging + allLedges <= 12) {
                std::string near;
                const Vector3 up4 = dirAt(-4.0f);
                net->forEachPieceNear(up4, 175.0f, [&](const RiverNetwork::Near& nr) {
                    if (nr.level < f.top - 3.0f) near += TextFormat(" [%.0f m, water %.1f, half %.1f]", nr.dist, nr.level, nr.halfWidth);
                });
                c.note(TextFormat("  planet %s%s: top %.1f, depth %.1f, drop %.1f, at %.2f of %.0f m; ground -20/-12/-4/0/+4: %.1f %.1f %.1f %.1f %.1f; before water %.1f, river ground %.1f; lower links:%s",
                                  ledge ? "ledge" : "hanging", steep ? " steep" : " rockstep", f.top, f.depth, f.drop, f.t, f.linkLen, at(-20.0f), at(-12.0f), at(-4.0f), at(0.0f), at(4.0f),
                                  c.field->elevationBase(up4, 0.0f), c.field->riverBankHeight(up4), near.c_str()));
            }
        }
        c.note(TextFormat("planet-wide: %ld falls (%ld on steep ground), %ld hanging, %ld ledges (%ld of them on steep ground); %ld more with the ground low 4 m upstream in a lake's or a pool's water",
                          allFalls, steepFalls, allHanging, allLedges, badSteep, inWater));
        c.metric("falls on the planet", (double)allFalls, "falls", false);
        c.metric("falls hanging over 3 m, planet-wide", (double)allHanging, "falls");
        c.metric("falls with a ledge over 3 m, planet-wide", (double)allLedges, "falls");
        const double share = n ? (double)over3 / n : 0.0;
        c.note(TextFormat("%ld river points within %.0f m (every 10 m): %ld with the bed over 3 m above the ground (%.1f%%), worst %.1f m",
                          n, kReach, over3, 100.0 * share, worst));
        c.note(TextFormat("%d falls: %d hanging (over 3 m above the ground 4 and 12 m upstream), %d ledges (4 m only), worst %.1f m at 4 m",
                          falls, hanging, ledges, worstLip));
        c.metric("river bed over 3 m above the ground", 100.0 * share, "%");
        c.metric("falls hanging over 3 m", hanging, "falls");
        c.metric("falls with a ledge over 3 m at 4 m only", ledges, "falls");
        c.note(TextFormat("%d of %d fall sides cut over half the drop 30 m out from the bank, 3 m past the lip (box notches)", boxSides, sides));
        c.metric("fall sides cut like a box notch", sides ? 100.0 * boxSides / sides : 0.0, "%");
        c.check("sampled river points near the start", n > 0);
        c.lt("share of fall sides cut like a box notch (%, GUESS budget; 44% before the gorge heads past the lip, 8% after)",
             sides ? 100.0 * boxSides / sides : 0.0, 20.0);
        // #2524: 1.6% on seed 42 while a link's valley went on round its start under the steeper links feeding it; 0 after.
        c.lt("river bed over 3 m above the ground (%, GUESS budget)", 100.0 * share, 0.5);
        c.lt("share of falls hanging or on a ledge over 3 m (GUESS budget)", falls ? (double)(hanging + ledges) / falls : 0.0, 0.1);
        return true;
    });
}
