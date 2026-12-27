// visual/s0-fall-look (#6033, scratch, not for the PR): pictures, a moving-camera recording and the falls pass's cost of the
// S0 window's sheet at a natural fall, by day, on an idle world. S0FALL_SITE=real (the 6.9 m river fall) | wide | weak | thin
// | list; S0FALL_PICK=n: the n-th of the list; S0FALL_VIEWS=0: no pictures; S0FALL_CLIP=1: the recording; S0FALL_COST=1.
#include "scenario.h"
#include "fallstrands.h"
#include "profiler.h"
#include "rivers.h"
#include "s0surface.h"
#include "s0world.h"
#include "voxel.h"
#include "waterfalls.h"
#include "weather.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <string>
#include <vector>

namespace {
RiverNetwork::Fall gF;
struct V3 { Vector3 eye, target; };

std::string Env(const char* k, const char* d) { const char* v = getenv(k); return v && *v ? v : d; }

// Body-local point: d m downstream of the lip, s m across, h m over the lip's level.
Vector3 At(ScenarioCtx& c, float d, float s, float h) {
    const Vector3 u = Vector3Normalize(gF.lip);
    const Vector3 down = Vector3Normalize(Vector3Subtract(gF.down, Vector3Scale(u, Vector3DotProduct(gF.down, u))));
    const Vector3 side = Vector3CrossProduct(u, down);
    const Vector3 p = Vector3Add(Vector3Scale(u, c.field->radius + gF.top + h), Vector3Add(Vector3Scale(down, d), Vector3Scale(side, s)));
    return p;
}

// An eye never under the ground: raised until it is 1.2 m over it.
Vector3 Clear(ScenarioCtx& c, Vector3 eye) {
    const Vector3 up = Vector3Normalize(eye);
    for (int k = 0; k < 60 && c.body->densityAt(Vector3Subtract(eye, Vector3Scale(up, 1.2f))) >= ISO_LEVEL; ++k)
        eye = Vector3Add(eye, Vector3Scale(up, 0.5f));
    return eye;
}

void Cam(ScenarioCtx& c, V3 v) {
    v.eye = Clear(c, v.eye);
    c.camera(v.eye, v.target, Vector3Normalize(v.target));
    const Vector3 sun = Vector3Subtract(At(c, 0.6f, 0.45f, 0.0f), At(c, 0.0f, 0.0f, 0.0f));
    c.world.sunDirection = c.body->dirToWorld(Vector3Normalize(Vector3Add(Vector3Scale(Vector3Normalize(gF.lip), 0.8f), sun)));
    Weather_Force((int)WeatherKind::Clear);
    if (Env("S0FALL_FREEZE", "0") == "1") gGameClock = 500.0; // (off-vs-staging pictures: the shaders' time stands)
}

float W() { return std::max(2.0f * gF.halfWidth, 3.0f); }

// The drawn sheet with the n-th smallest flow per metre of lip, seen from in front.
V3 Trickle(ScenarioCtx& c, int nth) {
    const s0surface::Falls f = s0surface::WindowFalls();
    std::vector<std::pair<float, const fallstrands::Sheet*>> v;
    if (f.sheets)
        for (const fallstrands::Sheet& sh : *f.sheets) {
            float q = 0;
            for (int k = 0; k <= sh.faces; ++k)
                q += sh.depth[k] * std::fabs(sh.face == s0snap::kWest || sh.face == s0snap::kEast ? sh.velX[k] : sh.velY[k]) / (sh.faces + 1);
            if (sh.dropM > 2.0f) v.push_back({ q, &sh });
        }
    static V3 kept[2]{};
    static bool have[2]{};
    if (have[nth]) return kept[nth];
    if (v.empty()) return { At(c, 8.0f, 0.0f, 2.0f), At(c, 0.0f, 0.0f, 0.0f) };
    std::sort(v.begin(), v.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    const fallstrands::Sheet& sh = *v[std::min((size_t)nth, v.size() - 1)].second;
    const size_t w = (size_t)sh.faces + 1, mid = w + (size_t)sh.faces / 2, far = 4 * w + (size_t)sh.faces / 2;
    const Vector3 lip = s0surface::Local(f.src, sh.v[mid].x, sh.v[mid].y, sh.v[mid].z).toFloat();
    const Vector3 below = s0surface::Local(f.src, sh.v[far].x, sh.v[far].y, sh.v[far].z).toFloat();
    const Vector3 up = Vector3Normalize(lip);
    Vector3 out = Vector3Subtract(below, lip);
    out = Vector3Normalize(Vector3Subtract(out, Vector3Scale(up, Vector3DotProduct(out, up))));
    const Vector3 mark = Vector3Add(lip, Vector3Scale(up, -2.5f));
    have[nth] = true;
    kept[nth] = { Vector3Add(mark, Vector3Add(Vector3Scale(out, 5.0f), Vector3Scale(up, 1.5f))), mark };
    c.note(TextFormat("trickle %d: flow %.3f m2/s, %d m wide, drop %.1f m", nth, v[std::min((size_t)nth, v.size() - 1)].first, sh.faces, sh.dropM));
    return kept[nth];
}

V3 View(ScenarioCtx& c, const std::string& n) {
    if (n == "trickle0") return Trickle(c, 0);
    if (n == "trickle1") return Trickle(c, 1);
    const float h = gF.drop, w = W();
    if (n == "front") return { At(c, 0.7f * w + h + 4.0f, 0.15f * w, 1.0f), At(c, 0.0f, 0.0f, -0.5f * h) };
    if (n == "close") return { At(c, std::max(3.0f, 0.55f * h), 0.0f, -0.35f * h), At(c, 0.0f, 0.0f, -0.5f * h) };
    if (n == "side") return { At(c, 2.5f, 0.5f * w + 6.0f, 1.0f), At(c, 0.5f, 0.0f, -0.4f * h) };
    if (n == "lip_side") return { At(c, 0.5f, 0.5f * w + 2.0f, 0.6f), At(c, -0.3f, 0.0f, -0.4f) };
    if (n == "lip_top") return { At(c, -2.5f, 0.0f, 4.0f), At(c, 0.8f, 0.0f, -0.8f) };
    if (n == "lipfront") return { At(c, 6.0f, 1.0f, 0.3f), At(c, 0.0f, 0.0f, -0.9f) };
    return { At(c, 40.0f, 6.0f, 9.0f), At(c, 0.0f, 0.0f, -0.5f * h) }; // far
}

const char* const kViews[] = { "front", "close", "side", "lip_side", "lip_top", "far", "lipfront", "trickle0", "trickle1" };

std::vector<RiverNetwork::Fall> Sorted(ScenarioCtx& c, const std::string& site) {
    std::vector<RiverNetwork::Fall> v;
    for (const RiverNetwork::Fall& f : c.field->rivers()->waterfalls()) {
        if (site == "real") { v.push_back(f); continue; }
        if (f.drop < 3.0f || f.drop > 20.0f || f.top < 3.0f) continue;
        if (site == "thin" && f.halfWidth < 3.0f) continue;
        v.push_back(f);
    }
    const Vector3 real = Vector3Normalize({ -0.0217068f, 0.3338621f, 0.9423720f });
    std::sort(v.begin(), v.end(), [&](const RiverNetwork::Fall& a, const RiverNetwork::Fall& b) {
        if (site == "real") return Vector3DotProduct(Vector3Normalize(a.lip), real) > Vector3DotProduct(Vector3Normalize(b.lip), real);
        if (site == "weak") return a.depth * a.halfWidth < b.depth * b.halfWidth;
        if (site == "thin") return a.depth < b.depth;
        return a.halfWidth > b.halfWidth;
    });
    return v;
}

void Grab(const std::string& name) {
    const std::string dir = Scenario_RunDir() + "/shots";
    std::filesystem::create_directories(dir);
    Image im = LoadImageFromScreen();
    ExportImage(im, (dir + "/" + name + ".png").c_str());
    UnloadImage(im);
}

void Force(int on) {
    fallstrands::gTrialForce = on;
    Waterfalls_Reset(); // the sheets' vertices are the other kind
}

bool Ready(ScenarioCtx& c, double after) {
    c.waitingFor(TextFormat("an idle world and a drawn fall (%d sheets)", Waterfalls_WindowSheets()));
    return c.t > after && WorldIdle() && s0surface::Window().frames > 20;
}
} // namespace

SCENARIO("visual/s0-fall-look") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.args = { "--no-hud", "--record-on-cue" };
    s.timeout = 3000.0;
    s.needsRender = true;
    s.step("pick the fall", 30.0, [](ScenarioCtx& c) {
        const std::string site = Env("S0FALL_SITE", "real");
        const std::vector<RiverNetwork::Fall> v = Sorted(c, site == "list" ? "wide" : site);
        for (size_t i = 0; i < v.size() && i < 8; ++i)
            c.note(TextFormat("%s %zu: halfWidth %.1f m, drop %.1f m, depth at lip %.2f m, top %.0f m, pool r %.1f d %.1f", site.c_str(), i,
                              v[i].halfWidth, v[i].drop, v[i].depth, v[i].top, v[i].poolRadius, v[i].poolDepth));
        const size_t n = (size_t)atoi(Env("S0FALL_PICK", "0").c_str());
        if (n >= v.size()) c.fail("no such fall");
        else gF = v[n];
        if (n < v.size())
            c.note(TextFormat("site %s pick %zu seed %u: lip dir %.7f %.7f %.7f, radius %.1f, top %.1f m", site.c_str(), n,
                              c.field->terrainSeed(), gF.lip.x, gF.lip.y, gF.lip.z, c.field->radius, gF.top));
        return true;
    });
    s.step("there", 120.0, [](ScenarioCtx& c) {
        Cam(c, View(c, "front"));
        if (c.t < 3.0 || !WorldIdle()) return false;
        s0world::SetMaker(s0world::PlanetMaker());
        return true;
    });
    s.step("the fall is drawn", 300.0, [](ScenarioCtx& c) {
        Cam(c, View(c, "front"));
        if (!Ready(c, atof(Env("S0FALL_SETTLE", "25").c_str())) || Waterfalls_WindowSheets() == 0) return false;
        const s0surface::Falls f = s0surface::WindowFalls();
        if (f.sheets)
            for (const fallstrands::Sheet& sh : *f.sheets) {
                float q = 0, qMax = 0, dep = 0;
                for (int k = 0; k <= sh.faces; ++k) {
                    const bool alongY = sh.face == s0snap::kWest || sh.face == s0snap::kEast;
                    const float v = sh.depth[k] * std::fabs(alongY ? sh.velX[k] : sh.velY[k]);
                    q += v; qMax = std::max(qMax, v); dep += sh.depth[k];
                }
                c.note(TextFormat("sheet: %d m wide, drop %.1f m, flow per m mean %.3f max %.3f m2/s, depth mean %.2f m", sh.faces, sh.dropM,
                                  q / (sh.faces + 1), qMax, dep / (sh.faces + 1)));
            }
        return true;
    });
    for (const char* name : kViews) {
        s.step(std::string("view ") + name, 120.0, [name](ScenarioCtx& c) {
            if (const std::string only = Env("S0FALL_ONLY", ""); !only.empty() && ("," + only + ",").find("," + std::string(name) + ",") == std::string::npos) return true;
            Cam(c, View(c, name));
            const bool pair = Env("S0FALL_PAIR", "0") == "1";
            static double swapped = -1.0; // the pair: off first, then on 4 s later
            if (swapped < 0.0) {
                if (pair && fallstrands::gTrialForce != 0) Force(0);
                if (!Ready(c, 5.0)) return false;
                if (pair) {
                    Grab(Env("S0FALL_SITE", "real") + "_" + name + "_off");
                    Force(1);
                    swapped = c.t;
                    return false;
                }
            } else if (c.t < swapped + 4.0 || !WorldIdle()) return false;
            swapped = -1.0;
            double qSum = 0; int widest = 0;
            if (const s0surface::Falls f = s0surface::WindowFalls(); f.sheets)
                for (const fallstrands::Sheet& sh : *f.sheets)
                    if (sh.faces > widest) {
                        widest = sh.faces; qSum = 0;
                        for (int k = 0; k <= sh.faces; ++k)
                            qSum += sh.depth[k] * std::fabs(sh.face == s0snap::kWest || sh.face == s0snap::kEast ? sh.velX[k] : sh.velY[k]) / (sh.faces + 1);
                    }
            c.note(TextFormat("%s: %d sheets drawn, widest %d m, mean %.2f m2/s, t %.0f s", name, Waterfalls_WindowSheets(), widest, qSum, c.T));
            Grab(Env("S0FALL_SITE", "real") + "_" + name + (pair ? "_on" : ""));
            return true;
        });
    }
    for (const char* name : { "front", "lip_top", "side" }) {
        s.step(std::string("dbg ") + name, 120.0, [name](ScenarioCtx& c) {
            const std::string only = Env("S0FALL_DBG", "");
            if (("," + only + ",").find("," + std::string(name) + ",") == std::string::npos) return true;
            Cam(c, View(c, name));
            static int k = 0;
            static double from = -1.0;
            const int kVariant[] = { 0, 1, 5, 7 };
            if (from < 0.0) { fallstrands::gDbg = kVariant[k]; from = c.t; return false; }
            c.waitingFor("4 s of a variant, and an idle world");
            if (c.t < from + 4.0 || !WorldIdle()) return false;
            from = -1.0;
            Grab(Env("S0FALL_SITE", "real") + "_dbg_" + name + "_" + std::to_string(kVariant[k]));
            if (++k < 4) return false;
            k = 0;
            fallstrands::gDbg = 0;
            return true;
        });
    }
    s.step("aprons", 200.0, [](ScenarioCtx& c) {
        if (Env("S0FALL_APRONS", "0") != "1") return true;
        Cam(c, View(c, "lipfront"));
        static int k = 0;
        static double from = -1.0;
        const float kA[] = { 0.0f, 0.25f, 0.5f, 1.2f, 3.0f };
        if (from < 0.0) { fallstrands::gApron = kA[k]; from = c.t; return false; }
        c.waitingFor("5 s of a variant, and an idle world");
        if (c.t < from + 5.0 || !WorldIdle()) return false;
        from = -1.0;
        Grab(Env("S0FALL_SITE", "real") + "_apron" + std::to_string(k));
        if (++k < 5) return false;
        fallstrands::gApron = -1.0f;
        return true;
    });
    // S0FALL_SURVEY=n: the first n falls of the site; a weak drawn sheet with no other within 8 m gets an off/on pair
    s.step("survey", 2400.0, [](ScenarioCtx& c) {
        const int n = atoi(Env("S0FALL_SURVEY", "0").c_str());
        static int i = atoi(Env("S0FALL_START", "0").c_str()), phase = 0, taken = 0;
        static double from = -1.0;
        static V3 cam{};
        const std::string site = Env("S0FALL_SITE", "weak");
        const std::vector<RiverNetwork::Fall> v = Sorted(c, site);
        if (i >= n || i >= (int)v.size() || taken >= 3 || c.T > atof(Env("S0FALL_UNTIL", "1500").c_str())) return true;
        gF = v[i];
        if (from < 0.0) { from = c.t; phase = 0; }
        Cam(c, phase ? cam : View(c, "front"));
        c.waitingFor(TextFormat("survey fall %d, phase %d", i, phase));
        const auto next = [&] { ++i; from = -1.0; fallstrands::gTrialForce = -1; return false; };
        if (phase == 0) {
            if (c.t < from + 40.0 || !WorldIdle()) return c.t > from + 100.0 ? next() : false;
            const s0surface::Falls f = s0surface::WindowFalls();
            if (!f.sheets) return next();
            const auto lipOf = [&](const fallstrands::Sheet& sh, int row) {
                const fallstrands::Vertex& a = sh.v[(size_t)row * (sh.faces + 1) + sh.faces / 2];
                return s0surface::Local(f.src, a.x, a.y, a.z).toFloat();
            };
            const fallstrands::Sheet* best = nullptr;
            float bestQ = 0.2f;
            const auto qOf = [](const fallstrands::Sheet& sh) {
                float q = 0;
                for (int k = 0; k <= sh.faces; ++k)
                    q += sh.depth[k] * std::fabs(sh.face == s0snap::kWest || sh.face == s0snap::kEast ? sh.velX[k] : sh.velY[k]) / (sh.faces + 1);
                return q;
            };
            for (const fallstrands::Sheet& sh : *f.sheets) {
                const float q = qOf(sh);
                float near = 1e9f; // to the nearest sheet with over twice the flow
                for (const fallstrands::Sheet& o : *f.sheets)
                    if (&o != &sh && qOf(o) > 2.0f * q) near = std::min(near, Vector3Distance(lipOf(o, 1), lipOf(sh, 1)) - 0.5f * (o.widthM + sh.widthM));
                if (q < 0.45f) c.note(TextFormat("survey %d: q %.3f, %d m wide, drop %.1f, nearest bigger %.1f m", i, q, sh.faces, sh.dropM, near));
                if (q > 0.04f && q < bestQ && near > 5.0f && sh.dropM > 2.0f && sh.dropM < 60.0f) { best = &sh; bestQ = q; }
            }
            if (!best) return next();
            const Vector3 lip = lipOf(*best, 1), below = lipOf(*best, 4), up = Vector3Normalize(lip);
            Vector3 out = Vector3Subtract(below, lip);
            out = Vector3Normalize(Vector3Subtract(out, Vector3Scale(up, Vector3DotProduct(out, up))));
            const Vector3 mark = Vector3Add(lip, Vector3Scale(up, -0.5f * std::min(best->dropM, 5.0f)));
            const float back = std::min(3.0f + 0.7f * best->dropM, 7.0f);
            // a line of sight to the sheet at two places: turn around it, then nearer or farther, higher
            const Vector3 high = Vector3Add(lip, Vector3Scale(out, 0.5f)), low = Vector3Add(lipOf(*best, 3), Vector3Scale(out, 0.4f));
            const auto seen = [&](Vector3 eye, Vector3 at) {
                for (int k = 0; k < 40; ++k)
                    if (c.body->densityAt(Vector3Lerp(at, eye, (float)k / 40.0f)) >= ISO_LEVEL) return k;
                return 40;
            };
            int bestSeen = -1;
            for (float yaw : { 0.0f, 0.4f, -0.4f, 0.8f, -0.8f, 1.2f, -1.2f })
                for (float dist : { back, 0.6f * back, 1.5f * back })
                    for (float rise : { 1.0f, 2.5f, 0.0f }) {
                        const Vector3 o = Vector3RotateByAxisAngle(out, up, yaw);
                        const Vector3 eye = Clear(c, Vector3Add(mark, Vector3Add(Vector3Scale(o, dist), Vector3Scale(up, rise))));
                        const int n2 = seen(eye, high) + seen(eye, low);
                        if (n2 > bestSeen) { bestSeen = n2; cam = { eye, mark }; }
                    }
            c.note(TextFormat("survey %d: sight %d of 80", i, bestSeen));
            c.note(TextFormat("survey %d: taking q %.3f, %d m wide, drop %.1f m, lip %.1f %.1f %.1f", i, bestQ, best->faces, best->dropM, lip.x, lip.y, lip.z));
            fallstrands::gTrialForce = 0;
            Waterfalls_Reset();
            phase = 1;
            from = c.t;
            return false;
        }
        if (c.t < from + 6.0 || !WorldIdle()) return false;
        const std::string name = site + "_survey" + std::to_string(i);
        if (phase == 1) {
            Grab(name + "_off");
            c.note(TextFormat("survey %d: off, %d sheets drawn", i, Waterfalls_WindowSheets()));
            Force(1);
            phase = 2;
            from = c.t;
            return false;
        }
        if (phase == 2) {
            Grab(name + "_on");
            c.note(TextFormat("survey %d: on, %d sheets drawn", i, Waterfalls_WindowSheets()));
            Force(0);
            phase = 3;
            from = c.t;
            return false;
        }
        if (c.t < from + 20.0 || !WorldIdle()) return false;
        Grab(name + "_off2");
        c.note(TextFormat("survey %d: off again, %d sheets drawn", i, Waterfalls_WindowSheets()));
        ++taken;
        return next();
    });
    s.step("cost", 300.0, [](ScenarioCtx& c) {
        if (Env("S0FALL_COST", "0") != "1") return true;
        Cam(c, View(c, "close"));
        static int phase = 0; // 0: off, 1: on
        static double from = -1.0;
        static bool timing = false;
        if (from < 0.0) {
            if (phase == 0 && !Ready(c, 5.0)) return false;
            Force(phase);
            from = c.t;
            timing = false;
            return false;
        }
        c.waitingFor("the timed window");
        if (c.t < from + 5.0) return false;
        static int frames = 0;
        static double wall0 = 0.0;
        if (!timing) {
            Grab(Env("S0FALL_SITE", "real") + (phase == 2 ? "_cost_flat" : phase ? "_cost_on" : "_cost_off"));
            Profiler_Reset();
            frames = 0;
            wall0 = GetTime();
            timing = true;
            return false;
        }
        ++frames;
        if (c.t < from + 13.0) return false;
        const std::string n = phase == 2 ? "flat " : phase ? "on " : "off ";
        c.metric(n + "frame wall mean", 1000.0 * (GetTime() - wall0) / frames, "ms");
        for (const char* z : { "gpu:terrain", "gpu:sky", "gpu:post:composite", "gpu:3d:particles", "gpu:translucent", "gpu:shadow:wide", "gpu:grass" })
            c.metric(n + z + " mean", Profiler_ZoneMeanMs(z), "ms");
        for (const char* z : { "gpu:3d:waterfalls", "cpu:3d:waterfalls", "gpu:water" }) {
            c.metric(n + z + " mean", Profiler_ZoneMeanMs(z), "ms");
            c.metric(n + z + " max", Profiler_ZoneMaxMs(z), "ms");
        }
        c.note(TextFormat("cost %s: %d x %d, %d sheets, gpu falls mean %.3f max %.3f ms, cpu falls mean %.3f ms", n.c_str(), GetScreenWidth(),
                          GetScreenHeight(), Waterfalls_WindowSheets(), Profiler_ZoneMeanMs("gpu:3d:waterfalls"),
                          Profiler_ZoneMaxMs("gpu:3d:waterfalls"), Profiler_ZoneMeanMs("cpu:3d:waterfalls")));
        from = -1.0;
        if (++phase < 3) return false;
        Force(-1);
        return true;
    });
    s.step("moving camera", 200.0, [](ScenarioCtx& c) {
        if (Env("S0FALL_CLIP", "0") != "1") return true;
        // 8 s: from 30 m downstream and to one side, in towards the fall and across it
        static double from = -1.0;
        const float k = from < 0.0 ? 0.0f : std::clamp((float)((c.t - from) / 8.0), 0.0f, 1.0f);
        const float h = gF.drop, w = W();
        const float cw = std::min(w, 30.0f), nearD = 0.45f * cw + h + 2.0f, farD = nearD + 18.0f;
        Cam(c, { At(c, farD + (nearD - farD) * k, 0.55f * cw * (1.0f - 2.0f * k), 2.5f - 1.0f * k), At(c, 0.0f, 0.0f, -0.5f * h) });
        if (from < 0.0) {
            if (!Ready(c, 4.0)) return false;
            from = c.t;
            c.cue();
            c.keepCapture("the clip");
            return false;
        }
        return c.t > from + 8.0;
    });
    s.step("done", 10.0, [](ScenarioCtx&) { if (Env("S0FALL_CLIP", "0") != "1") s0world::SetMaker(nullptr); return true; });
}
