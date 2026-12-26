// diag only (board 12249 item 1): what a player gets underground with S0 only vs the old water. Never merged.
#include "s0_pit_rig.h"
#include "factorywater.h"
#include "fluid.h"
#include <vector>
#include <cstdio>

namespace {
constexpr int64_t kUm = 1000000;
struct D {
    Vector3 dir{}, floor{}, at{}, shore{};
    std::vector<Vector3> probe;
    int step = 0; long frames = 0; bool haveShore = false, haveMouth = false; Vector3 mouth{}, mouthOut{};
} S;

void Say(const char* s) { printf("CAVEFACT %s\n", s); fflush(stdout); }
bool Solid(ScenarioCtx& c, Vector3 p) { return c.field->density(p, c.body->edits.get()) >= ISO_LEVEL; }
float WaterR(const PlanetField& f, Vector3 d) {
    float l = f.seaLevelRadius();
    const PlanetField::WaterSource ws = f.waterSourceAt(d);
    if (ws.kind) l = std::max(l, f.seaLevelRadius() + ws.level);
    return l;
}
void Carve(ScenarioCtx& c, const std::vector<Vector3>& at, float r) {
    std::vector<TerrainEdit> e;
    for (Vector3 p : at) { TerrainEdit t{}; t.center = p; t.radius = r; t.carve = true; e.push_back(t); }
    ApplyTerrainEdits(*c.body, e.data(), e.size(), EditCause::Test);
}
bool Ready(ScenarioCtx& c, Vector3 p) {
    if (s0world::Owns(*c.body)) return s0rig::WindowOver(*c.body, p) && c.t > 8.0 && WorldIdle();
    return c.t > 12.0 && WorldIdle();
}
void Look(ScenarioCtx& c, const char* what, Vector3 p) {
    s0spot::Sample sm;
    const bool q = s0world::Query(*c.body, p, sm);
    if (q) Say(TextFormat("%s: s0 surf-over-point=%.2f m, bed-under-point=%.2f m, underwater=%d", what, sm.surfM - sm.heightM, sm.heightM - sm.bedM, (int)sm.underwater));
    Say(TextFormat("%s: seen-as-water(IsUnderwater)=%d oldCellWet=%d s0Answers=%d WaterAt=%.3f", what, (int)IsUnderwaterAt(*c.body, p),
                   (int)Fluid::Wet(*c.body, p), (int)q, Fluid::WaterAt(*c.body, p, 1.0f)));
}
// the player's bucket pour (terraintool.cpp): 0 refused, 1 pouring, -1 waiting
int BucketPour(ScenarioCtx& c, Vector3 p, const char* what) {
    const int64_t um = factorywater::Tip(*c.body, p);
    if (um == factorywater::kPending) return -1;
    if (um == factorywater::kNotS0) {
        const float got = Fluid::Pour(*c.body, p, 1.0f);
        Say(TextFormat("%s bucket pour: old path returned %.3f m3 (%s)", what, got, got > 0 ? "accepted" : "toast 'Cannot pour here: no S0 water'"));
        return got > 0;
    }
    Say(TextFormat("%s bucket pour: S0 window returned %lld ml (%s)", what, (long long)um, um > 0 ? "accepted" : "toast 'No room to pour here'"));
    return um > 0;
}
bool gScoopWait = false;
int BucketScoop(ScenarioCtx& c, Vector3 p, const char* what) {
    const bool seen = gScoopWait || IsUnderwaterAt(*c.body, p);
    if (!seen) { Say(TextFormat("%s scoop: no water seen at the point ('No water within reach')", what)); return 0; }
    const int64_t um = factorywater::Scoop(*c.body, p);
    gScoopWait = um == factorywater::kPending;
    if (gScoopWait) return -1;
    const bool ok = um == factorywater::kNotS0 ? Fluid::Take(*c.body, p, 1.0f, factorywater::kBucketReachM) >= 0.5f : um > 0;
    Say(TextFormat("%s scoop: %s (s0 %lld)", what, ok ? "filled" : "refused", (long long)um));
    return ok;
}
// pump outlet and intake (waterworks.cpp Outflow / Intake)
void Outlet(ScenarioCtx& c, Vector3 p, const char* what) {
    int64_t added = factorywater::Pour(*c.body, p, kUm, 77);
    if (added == factorywater::kNotS0) {
        if (!s0world::Owns(*c.body)) { Say(TextFormat("%s pump outlet: old pour %.3f m3", what, Fluid::Pour(*c.body, p, 1.0f))); return; }
        added = 0;
        Say(TextFormat("%s pump outlet: not S0's point, water stays in the pipes (0 ml)", what));
        return;
    }
    Say(TextFormat("%s pump outlet: S0 accepted %lld ml", what, (long long)added));
}
void Intake(ScenarioCtx& c, Vector3 p, const char* what) {
    const int64_t um = factorywater::Take(*c.body, p, 2.5f, kUm, 78);
    if (um == factorywater::kNotS0) Say(TextFormat("%s pump intake: old take %.3f m3", what, Fluid::Take(*c.body, p, 1.0f, 2.5f)));
    else Say(TextFormat("%s pump intake: S0 gave %lld ml (first call)", what, (long long)um));
}

// A coast near the start: sea bed 3 m under sea level within 30 m of ground 1 m over it.
bool Coast(ScenarioCtx& c, std::vector<Vector3>& line, Vector3& shore) {
    const PlanetField& f = *c.field;
    const Vector3 home = c.spawnDirLocal();
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
    const float R = f.radius, sea = f.seaLevelRadius();
    for (float r = 100.0f; r < 30000.0f; r += 40.0f)
        for (int k = 0; k < 48; ++k) {
            const float a = 2.0f * PI * k / 48.0f;
            const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Scale(Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a))), r / R)));
            if (R + f.elevation(d) > sea - 3.0f || f.waterSourceAt(d).kind) continue;
            const s0terrain::Frame fr = s0terrain::FrameAt(d);
            for (Vector3 way : { fr.east, fr.north, Vector3Negate(fr.east), Vector3Negate(fr.north) })
                for (float x = 2.0f; x <= 30.0f; x += 1.0f) {
                    const Vector3 q = Vector3Normalize(Vector3Add(d, Vector3Scale(way, x / R)));
                    if (R + f.elevation(q) < sea + 1.0f) continue;
                    for (float s = 0.0f; s <= x + 4.0f; s += 0.7f)
                        line.push_back(Vector3Scale(Vector3Normalize(Vector3Add(d, Vector3Scale(way, s / R))), sea - 2.2f));
                    shore = q;
                    return true;
                }
        }
    return false;
}

void Run(ScenarioDef& s, const char* mode) {
    s.tags = { "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0", mode } };
    s.record = false;
    s.timeout = 1500.0;
    s.step("stand on dry land", 120.0, [](ScenarioCtx& c) {
        S = D{};
        Say(TextFormat("mode S0 owns the planet: %d", (int)s0world::Owns(*c.body)));
        if (!s0rig::FlatDry(c, S.dir)) { c.fail("no flat dry"); return true; }
        s0rig::Stand(c, S.dir);
        return true;
    });
    s.step("window", 300.0, [](ScenarioCtx& c) {
        const float g = c.field->radius + c.field->elevation(S.dir);
        return Ready(c, Vector3Scale(S.dir, g + 1.0f));
    });
    s.step("dig a roofed chamber 8 m down", 30.0, [](ScenarioCtx& c) {
        const float g = c.field->radius + c.field->elevation(S.dir);
        S.at = Vector3Scale(S.dir, g - 8.0f);
        Carve(c, { S.at }, 2.5f);
        S.floor = Vector3Scale(S.dir, g - 8.0f - 2.5f);
        Say(TextFormat("chamber: centre 8 m under ground, r 2.5; open=%d roofSolid=%d floorSolid=%d", (int)!Solid(c, S.at),
                       (int)Solid(c, Vector3Scale(S.dir, g - 3.0f)), (int)Solid(c, Vector3Scale(S.dir, g - 11.5f))));
        return true;
    });
    s.step("see", 60.0, [](ScenarioCtx& c) {
        if (c.t < 5.0 || !WorldIdle()) return false;
        Look(c, "dry chamber", Vector3Scale(Vector3Normalize(S.floor), Vector3Length(S.floor) + 0.4f));
        return true;
    });
    s.step("pour a bucket", 60.0, [](ScenarioCtx& c) { return BucketPour(c, Vector3Scale(S.dir, Vector3Length(S.floor) + 0.6f), "chamber") >= 0; });
    s.step("look after bucket", 60.0, [](ScenarioCtx& c) {
        if (c.t < 5.0) return false;
        for (float h : { 0.3f, 2.0f, 4.0f }) Look(c, TextFormat("chamber +%.1f", h), Vector3Scale(S.dir, Vector3Length(S.floor) + h));
        Look(c, "ground over chamber", Vector3Scale(S.dir, c.field->radius + c.field->elevation(S.dir) + 0.1f));
        Look(c, "chamber floor after bucket", Vector3Scale(S.dir, Vector3Length(S.floor) + 0.1f));
        return true;
    });
    s.step("scoop it back", 60.0, [](ScenarioCtx& c) { return BucketScoop(c, Vector3Scale(S.dir, Vector3Length(S.floor) + 0.1f), "chamber") >= 0; });
    s.step("outlet", 30.0, [](ScenarioCtx& c) { for (int i = 0; i < 1; ++i) Outlet(c, Vector3Scale(S.dir, Vector3Length(S.floor) + 0.6f), "chamber"); return true; });
    s.step("look after outlet", 60.0, [](ScenarioCtx& c) {
        if (c.t < 5.0) return false;
        Look(c, "chamber floor after outlet", Vector3Scale(S.dir, Vector3Length(S.floor) + 0.1f));
        Intake(c, Vector3Scale(S.dir, Vector3Length(S.floor) + 0.3f), "chamber");
        return true;
    });
    s.step("coast", 200.0, [](ScenarioCtx& c) {
        S.haveShore = Coast(c, S.probe, S.shore);
        if (!S.haveShore) { Say("no coast found"); return true; }
        s0rig::Stand(c, S.shore);
        return true;
    });
    s.step("coast window", 400.0, [](ScenarioCtx& c) {
        if (!S.haveShore) return true;
        return Ready(c, Vector3Scale(S.shore, c.field->seaLevelRadius() + 1.0f)) && c.t > 20.0;
    });
    s.step("dig a tunnel from the sea bed into the shore", 30.0, [](ScenarioCtx& c) {
        if (S.haveShore) Carve(c, S.probe, 1.2f);
        return true;
    });
    s.step("tunnel after 60 s", 200.0, [](ScenarioCtx& c) {
        if (!S.haveShore) return true;
        if (c.t < 60.0 || !WorldIdle()) return false;
        const PlanetField& f = *c.field;
        int open = 0, seen = 0, roofed = 0; Vector3 deep{}; bool have = false;
        for (Vector3 p : S.probe) {
            const Vector3 d = Vector3Normalize(p);
            if (f.radius + f.elevation(d) < f.seaLevelRadius() + 0.3f) continue; // only under dry land
            if (Solid(c, p)) continue;
            ++open;
            if (Solid(c, Vector3Scale(d, Vector3Length(p) + 1.7f))) ++roofed;
            if (IsUnderwaterAt(*c.body, p)) ++seen;
            deep = p; have = true;
        }
        Say(TextFormat("sea tunnel: points under dry land open=%d roofed=%d seen-as-water=%d (axis 2.2 m under sea level)", open, roofed, seen));
        if (have) { S.at = deep; Look(c, "sea tunnel inner end", deep); }
        return true;
    });
    s.step("scoop in the tunnel", 60.0, [](ScenarioCtx& c) { return !S.haveShore || BucketScoop(c, S.at, "sea tunnel") >= 0; });
    s.step("pump in the tunnel", 60.0, [](ScenarioCtx& c) { if (S.haveShore) Intake(c, S.at, "sea tunnel"); return true; });
    // A natural cave mouth that lies under generated water.
    s.step("find an underwater cave mouth", 400.0, [](ScenarioCtx& c) {
        const PlanetField& f = *c.field;
        uint32_t h = 12345; auto rnd = [&] { h = h * 1664525u + 1013904223u; return (float)(h >> 8) / 16777216.0f * 2.0f - 1.0f; };
        int wet = 0, mouths = 0, under = 0;
        for (int n = 0; n < 200000 && wet < 150; ++n) {
            Vector3 d{ rnd(), rnd(), rnd() };
            if (Vector3Length(d) > 1.0f || Vector3Length(d) < 0.1f) continue;
            d = Vector3Normalize(d);
            const float wl = WaterR(f, d);
            if (f.radius + f.elevation(d) > wl - 3.0f) continue;
            ++wet;
            const Vector3 p = Vector3Scale(d, f.radius + f.elevation(d));
            std::vector<PlanetField::CaveEntrance> e;
            f.caveEntrancesNear(Vector3SubtractValue(p, 40.0f), Vector3AddValue(p, 40.0f), e);
            for (auto& m : e) {
                ++mouths;
                const Vector3 md = Vector3Normalize(m.at);
                if (Vector3Length(m.at) < WaterR(f, md) - 1.0f && f.radius + f.elevation(md) < WaterR(f, md) - 1.0f) {
                    ++under;
                    if (!S.haveMouth) { S.haveMouth = true; S.mouth = m.at; S.mouthOut = m.out; }
                }
            }
        }
        Say(TextFormat("natural mouths: %d wet-column samples, %d mouths seen near them, %d under water", wet, mouths, under));
        if (S.haveMouth) s0rig::Stand(c, Vector3Normalize(S.mouth));
        return true;
    });
    s.step("mouth window", 400.0, [](ScenarioCtx& c) {
        if (!S.haveMouth) return true;
        return Ready(c, Vector3Scale(Vector3Normalize(S.mouth), WaterR(*c.field, Vector3Normalize(S.mouth)) + 1.0f)) && c.t > 30.0;
    });
    s.step("inside the natural cave", 100.0, [](ScenarioCtx& c) {
        if (!S.haveMouth) return true;
        const PlanetField& f = *c.field;
        std::vector<PlanetField::CaveSpan> sp;
        f.caveSpansNear(Vector3SubtractValue(S.mouth, 40.0f), Vector3AddValue(S.mouth, 40.0f), sp);
        int open = 0, seen = 0, above = 0; Vector3 first{}; bool have = false;
        for (auto& k : sp)
            for (float t = 0.0f; t <= 1.0f; t += 0.1f) {
                const Vector3 p = Vector3Lerp(k.a, k.b, t), d = Vector3Normalize(p);
                const float r = Vector3Length(p);
                if (Solid(c, p) || Vector3Distance(p, S.mouth) > 40.0f) continue;
                if (r >= f.radius + f.elevation(d) - 1.0f) { ++above; continue; } // at or over the column's ground
                if (r >= WaterR(f, d) - 0.5f) continue;
                ++open;
                if (IsUnderwaterAt(*c.body, p)) { ++seen; }
                if (!have) { first = p; have = true; }
            }
        Say(TextFormat("natural cave under water: open points below ground and below water level=%d, seen-as-water=%d (mouth %.1f m under water)",
                       open, seen, WaterR(f, Vector3Normalize(S.mouth)) - Vector3Length(S.mouth)));
        if (have) { S.at = first; Look(c, "natural cave point", first); }
        return true;
    });
    s.step("scoop in the natural cave", 60.0, [](ScenarioCtx& c) { return !S.haveMouth || BucketScoop(c, S.at, "natural cave") >= 0; });
}


struct E { Vector3 p[6]; int k = 0, phase = 0; long n = 0; const char* name[6]; bool have[6]{}; int64_t got = 0; } X;
void Run2(ScenarioDef& s, const char* mode) {
    s.tags = { "water" }; s.world = ScenarioWorld::Planet; s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0", mode } }; s.record = false; s.timeout = 900.0;
    s.step("stand", 120.0, [](ScenarioCtx& c) { S = D{}; X = E{}; if (!s0rig::FlatDry(c, S.dir)) return true; s0rig::Stand(c, S.dir); return true; });
    s.step("window", 500.0, [](ScenarioCtx& c) { return Ready(c, Vector3Scale(S.dir, c.field->radius + c.field->elevation(S.dir) + 1.0f)); });
    s.step("dig", 30.0, [](ScenarioCtx& c) {
        const float g = c.field->radius + c.field->elevation(S.dir);
        const s0terrain::Frame fr = s0terrain::FrameAt(S.dir);
        const auto at = [&](float east, float depth) { return Vector3Scale(Vector3Normalize(Vector3Add(Vector3Scale(S.dir, g), Vector3Scale(fr.east, east))), g - depth); };
        // an open pit (control), and a natural passage under this dry land
        Carve(c, { at(0, 8), at(10, 0.6f) }, 2.5f);
        X.name[0] = "open pit (control)"; X.p[0] = at(10, 2.8f); X.have[0] = true;
        X.name[1] = "ground over dug chamber"; X.p[1] = at(0, -0.2f); X.have[1] = true;
        std::vector<PlanetField::CaveSpan> sp;
        const Vector3 top = Vector3Scale(S.dir, g);
        c.field->caveSpansNear(Vector3SubtractValue(top, 60.0f), Vector3AddValue(top, 60.0f), sp);
        float best = 1e9f;
        for (auto& k : sp) {
            if (k.kind != 0 && k.kind != 3) continue;
            const Vector3 m = Vector3Lerp(k.a, k.b, 0.5f), d = Vector3Normalize(m);
            const float ground = c.field->radius + c.field->elevation(d), depth = ground - Vector3Length(m), dist = Vector3Distance(m, top);
            if (depth < 5.0f || depth > 50.0f || Solid(c, m) || dist >= best) continue;
            float r = Vector3Length(m);
            while (r > ground - 60.0f && !Solid(c, Vector3Scale(d, r))) r -= 0.1f;
            best = dist;
            X.p[2] = Vector3Scale(d, r + 0.3f); X.p[3] = Vector3Scale(d, ground + 0.2f); X.have[2] = X.have[3] = true;
            Say(TextFormat("natural passage: %.1f m from the stand, floor %.1f m under ground, passage radius %.1f", dist, ground - r, k.ra));
        }
        X.name[2] = "natural cave floor"; X.name[3] = "ground over natural cave";
        if (!X.have[2]) Say("no natural passage found within 60 m");
        return true;
    });
    s.step("settle", 60.0, [](ScenarioCtx& c) { return c.t > 8.0 && WorldIdle(); });
    // per point: bucket, scoop, second bucket + third, scoop, pump intake polled for 10 s
    s.step("points", 500.0, [](ScenarioCtx& c) {
        if (X.k >= 4) return true;
        if (!X.have[X.k]) { ++X.k; return false; }
        const Vector3 p = X.p[X.k]; const char* w = X.name[X.k];
        ++X.n;
        switch (X.phase) {
        case 0: { const int r = BucketPour(c, p, w); if (r >= 0) { X.phase = 1; X.n = 0; } break; }
        case 1: if (X.n > 300) { Look(c, w, p); X.phase = 2; } break;
        case 2: if (BucketScoop(c, p, TextFormat("%s after 1 bucket:", w)) >= 0) { X.phase = 3; X.n = 0; } break;
        case 3: if (BucketPour(c, p, w) >= 0) { X.phase = 4; X.n = 0; } break;
        case 4: if (X.n > 30 && BucketPour(c, p, w) >= 0) { X.phase = 5; X.n = 0; } break;
        case 5: if (X.n > 300) { Look(c, w, p); X.phase = 6; } break;
        case 6: if (BucketScoop(c, p, TextFormat("%s after more buckets:", w)) >= 0) { X.phase = 7; X.n = 0; X.got = 0; } break;
        case 7: {
            const int64_t um = factorywater::Take(*c.body, p, 2.5f, kUm, 78);
            if (um == factorywater::kNotS0) { Say(TextFormat("%s pump intake: old take %.3f m3", w, Fluid::Take(*c.body, p, 1.0f, 2.5f))); X.phase = 8; }
            else { X.got += um; if (X.n > 600 || X.got >= kUm) { Say(TextFormat("%s pump intake: S0 gave %lld ml in %ld frames", w, (long long)X.got, X.n)); X.phase = 8; } }
            break; }
        default: ++X.k; X.phase = 0; X.n = 0; break;
        }
        return false;
    });
}
}

SCENARIO("diag/caves-facts2-s0") { Run2(s, "1"); }
SCENARIO("diag/caves-facts2-old") { Run2(s, "0"); }
SCENARIO("diag/caves-facts-s0") { Run(s, "1"); }
SCENARIO("diag/caves-facts-old") { Run(s, "0"); }
