// DIAG (#6169, task 2060): the step at the S0 window's edge on the 2 m slanting river. Scratch, not for staging.
#include "scenario.h"
#include "bodies.h"
#include "jobsystem.h"
#include "rivers.h"
#include "s0source.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <thread>
#include <vector>

namespace {

struct River { Vector3 dir{}, down{}; float width = 0; };
River rivers[3];
bool Pick(ScenarioCtx& c) { // diag/s0-river-dump's (#6008): small, normal, large
    const PlanetField& f = *c.field;
    const RiverNetwork* net = f.rivers();
    if (!net) return false;
    std::vector<RiverNetwork::Link> links;
    net->forEachLink([&](const RiverNetwork::Link& l) { if (!l.inLake && l.la > 5.0f) links.push_back(l); });
    std::sort(links.begin(), links.end(), [](const RiverNetwork::Link& a, const RiverNetwork::Link& b) { return a.wa + a.wb < b.wa + b.wb; });
    if (links.size() < 100) return false;
    const Vector3 spawn = c.spawnDirLocal();
    const float q[3] = { 0.10f, 0.50f, 0.95f };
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
            rivers[k] = { best, Vector3Normalize(h.down), 2.0f * h.halfWidth };
            got = true;
            break;
        }
        if (!got) return false;
    }
    return true;
}

// ---- the columns: windows built headless, the diag prints of s0sites (S0B/S0O/S0D/S0S) and the level after 2 minutes (S0T)
void Window(ScenarioCtx& c, const std::string& tag, const std::shared_ptr<const PlanetField>& field, const s0source::Region& reg,
            const std::shared_ptr<const s0sites::ColumnSource>& src, int px, int py, bool plain) {
    std::printf("S0W,%s,%d,%d\n", tag.c_str(), px, py);
    if (plain) setenv("S0N030", "1", 1); else unsetenv("S0N030");
    JobSystem js;
    s0sites::Site site(reg.config(), src, &js);
    const double start = GetTime(); // wall-clock: a hang guard
    do {
        site.update(px, py);
        if (!site.building()) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(20));
    } while (GetTime() - start < 600.0); // wall-clock: a hang guard
    unsetenv("S0N030");
    if (!c.check((tag + ": window").c_str(), site.window() != nullptr, std::to_string(site.unsteadyBuilds()) + " refused")) return;
    for (int k = 0; k < 4800; ++k) site.tick();
    const int W = reg.config().window;
    const swe::Hybrid& h = *site.window();
    for (int j = 0; j < W; ++j)
        for (int i = 0; i < W; ++i)
            if (const int64_t um = h.columnWaterUm(i, j); um > 10000) std::printf("S0T,%s,%d,%d,%lld,%lld\n", tag.c_str(), i, j, (long long)h.bedUm(i, j), (long long)um);
    std::fflush(stdout);
}

void Cols(ScenarioCtx& c, int which) {
    if (!c.check("rivers", Pick(c))) return;
    const River r = rivers[which];
    const std::shared_ptr<const PlanetField> field(std::shared_ptr<const PlanetField>(), c.field);
    const s0source::Region reg = s0source::FitRegion(*field, r.dir, 1024, 1024);
    std::string why;
    const std::shared_ptr<const s0sites::ColumnSource> src = s0source::Make(field, nullptr, reg, &why);
    int px = 0, py = 0, qx = 0, qy = 0;
    if (!c.check("source", src && s0source::ColumnOf(reg, r.dir, field->radius, px, py), why)) return;
    s0source::ColumnOf(reg, Vector3Normalize(Vector3Add(Vector3Scale(r.dir, field->radius), Vector3Scale(r.down, 64.0f))), field->radius, qx, qy);
    const int dx = qx - px, dy = qy - py;
    std::printf("S0R,%.1f,%d,%d,%d,%d,%.6f,%.6f,%.6f\n", r.width, px, py, dx, dy, r.dir.x, r.dir.y, r.dir.z);
    Window(c, "centred", field, reg, src, px, py, false);
    Window(c, "down64", field, reg, src, px + dx, py + dy, false);
    Window(c, "up64", field, reg, src, px - dx, py - dy, false);
    Window(c, "n030", field, reg, src, px, py, true);
}

// ---- the view: the step from a player's place
struct View {
    Vector3 d{}, up{}, eye{}, wet{}, stand{}, target{};
    bool found = false, ok = false;
    std::vector<Vector3> more;
} V;

float Gen(const PlanetField& f, Vector3 d) {
    float surface = f.seaLevelRadius();
    if (f.inlandWaterNear(d, 0.0f)) {
        const float w = f.waterElevation(d);
        if (w != PlanetField::kNoWater) surface = std::max(surface, f.seaLevelRadius() + w);
    }
    return surface > f.radius + f.elevation(d) ? surface : 0.0f;
}

Vector3 Dir(const s0world::View& v, float i, float j) { // i, j: region columns
    return Vector3Normalize(Vector3Add(Vector3Scale(v.anchor.up, v.anchor.radius),
        Vector3Add(Vector3Scale(v.anchor.east, i - 0.5f * v.regionNx), Vector3Scale(v.anchor.north, j - 0.5f * v.regionNy))));
}

// The window's level (radius) at d; 0: dry.
float Shown(ScenarioCtx& c, Vector3 d, float gen) {
    s0world::Cover cov;
    const s0world::World* w = s0world::Active();
    if (!w || !w->Covering(*c.body, cov)) return 0.0f;
    s0spot::Sample s;
    if (!w->Query(*c.body, Vector3Scale(d, gen - 0.05f), s) || !std::isfinite(s.surfM)) return 0.0f;
    return cov.floorRadius + s.surfM;
}

bool Choose(ScenarioCtx& c) {
    const s0world::View v = s0world::Active()->view();
    const PlanetField& f = *c.field;
    const int W = v.window;
    const char* names[4] = { "west", "east", "south", "north" };
    struct Col { float step; int i, j, side; };
    std::vector<Col> all;
    for (int s = 0; s < 4; ++s)
        for (const int in : { 0, 1, 4, 16 }) {
            std::vector<std::pair<float, int>> steps;
            for (int p = 1; p < W - 1; ++p) {
                const int i = s == 0 ? in : s == 1 ? W - 1 - in : p, j = s == 2 ? in : s == 3 ? W - 1 - in : p;
                const Vector3 d = Dir(v, v.originX + i + 0.5f, v.originY + j + 0.5f);
                const float gen = Gen(f, d);
                if (gen <= 0 || f.waterSourceAt(d).kind != 1) continue;
                const float shown = Shown(c, d, gen);
                if (shown <= 0) continue;
                steps.push_back({ 100.0f * (shown - gen), p });
                if (in == 1) all.push_back({ 100.0f * (shown - gen), i, j, s });
            }
            if (steps.empty()) continue;
            std::sort(steps.begin(), steps.end());
            std::printf("S0V %s, %d in: %zu columns, step min %.1f median %.1f max %.1f cm\n", names[s], in, steps.size(), steps.front().first,
                        steps[steps.size() / 2].first, steps.back().first);
        }
    std::sort(all.begin(), all.end(), [](const Col& a, const Col& b) { return std::fabs(a.step) > std::fabs(b.step); });
    // the worst column: the slanting 2 m river's. A standing player near the window's centre (else it moves): on dry ground or
    // wading, the place with the least ground in the way of it, of equals the nearest
    if (all.empty()) return false;
    const Col t = all.front();
    const Vector3 td = Dir(v, v.originX + t.i + 0.5f, v.originY + t.j + 0.5f);
    V.target = Vector3Scale(td, Gen(f, td) + 0.01f * t.step);
    float best = 1e9f, bestHid = 0, bestDist = 0;
    int places = 0, clear = 0;
    float high = 0, wade[2] = { 1e9f, 1e9f };
    V.more.assign(3, Vector3{});
    for (int j = W / 2 - 31; j <= W / 2 + 31; ++j)
        for (int i = W / 2 - 31; i <= W / 2 + 31; ++i) {
            const Vector3 d = Dir(v, v.originX + i + 0.5f, v.originY + j + 0.5f);
            const float ground = f.radius + f.elevation(d), gen = Gen(f, d);
            if (gen > 0 && gen - ground > 1.0f) continue;
            const Vector3 eye = Vector3Scale(d, ground + 1.7f);
            const float dist = Vector3Distance(eye, V.target);
            float hid = 0;
            for (int k = 1; k < 200; ++k) {
                const Vector3 p = Vector3Lerp(eye, V.target, k / 201.0f);
                hid = std::max(hid, f.radius + f.elevation(Vector3Normalize(p)) - Vector3Length(p));
            }
            ++places;
            if (ground > high) high = ground, V.more[0] = eye; // the highest ground in reach
            if (gen > 0 && f.waterSourceAt(d).kind == 1) // wading in a river, where least ground is in the way; and the nearest
                for (int k = 0; k < 2; ++k)
                    if (const float sc = k == 0 ? 1000.0f * hid + dist : dist; sc < wade[k]) wade[k] = sc, V.more[1 + k] = eye;
            clear += hid <= 0.02f;
            const float score = 1000.0f * std::max(0.0f, hid - 0.02f) + dist;
            if (score < best) best = score, bestHid = hid, bestDist = dist, V.stand = eye;
        }
    std::printf("S0V chosen: %s edge, column (%d, %d), step %.1f cm, seen from %.0f m, eye %.1f m over the water there, ground over the sight line %.2f m; %d of %d places see it\n",
                names[t.side], t.i, t.j, t.step, bestDist, Vector3Length(V.stand) - Vector3Length(V.target), bestHid, clear, places);
    return places > 0;
}

void ViewSteps(ScenarioDef& s, int which) {
    s.step("an idle world", 200.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); V = View{}; return c.T > 1.0 && WorldIdle(); });
    s.step("the window", 700.0, [which](ScenarioCtx& c) {
        if (!V.found) {
            if (!c.check("rivers", Pick(c))) return true;
            const PlanetField& f = *c.field;
            const Vector3 d = rivers[which].dir;
            V.d = V.up = d;
            V.wet = Vector3Scale(d, Gen(f, d) - 0.2f);
            V.eye = Vector3Scale(d, Gen(f, d) + 2.0f);
            V.found = true;
        }
        c.camera(V.eye, V.wet, V.up);
        c.waitingForWall("the S0 window");
        if (s0world::NoWindow(*c.body, V.wet) || !s0world::Active()->view().now || c.t < 10.0) return false;
        V.ok = c.check("an edge in sight", Choose(c));
        return true;
    });
    for (int n = 0; n < 3; ++n)
        for (const bool mark : { false, true }) {
            static const char* at[3] = { "highest", "wading", "wading_near" };
            const std::string tag = std::string(at[n]) + (mark ? "_marked" : "_plain");
            s.step(tag, 90.0, [tag, mark, n](ScenarioCtx& c) {
                if (!V.ok || Vector3Length(V.more[n]) <= 0) return true;
                if (mark) setenv("S0MARK", "1", 1); else unsetenv("S0MARK");
                c.camera(V.more[n], V.target, V.up);
                if (c.t < 12.0) return false;
                if (!mark) std::printf("S0V %s: %.0f m, eye %.1f m over the edge water\n", tag.c_str(), Vector3Distance(V.more[n], V.target), Vector3Length(V.more[n]) - Vector3Length(V.target));
                c.shot("edge_" + tag, 100.0);
                unsetenv("S0MARK");
                return true;
            });
        }
    for (const bool mark : { false, true }) {
        const std::string tag = mark ? "marked" : "plain";
        s.step(tag, 90.0, [tag, mark](ScenarioCtx& c) {
            if (!V.ok) return true;
            if (mark) setenv("S0MARK", "1", 1); else unsetenv("S0MARK");
            c.camera(V.stand, V.target, V.up);
            if (c.t < 15.0) return false;
            if (!mark) Choose(c); // the steps again, as the picture is taken
            c.camera(V.stand, V.target, V.up);
            c.shot("edge_" + tag, 100.0);
            unsetenv("S0MARK");
            return true;
        });
    }
}

void Common(ScenarioDef& s, uint32_t seed) {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.seed = seed;
    s.timeout = 1500.0;
}

} // namespace

#define COLS(NAME, SEED, WHICH)                                                                            \
    SCENARIO(NAME) {                                                                                       \
        Common(s, SEED);                                                                                   \
        s.env = { { "S0DIAG", "1" } };                                                                     \
        s.record = false;                                                                                  \
        s.step("columns", 1400.0, [](ScenarioCtx& c) { Cols(c, WHICH); return true; });                    \
    }
COLS("diag/s0-6169-cols42", 42, 0)
COLS("diag/s0-6169-cols7", 7, 1)
SCENARIO("diag/s0-6169-view42") {
    Common(s, 42);
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" }, { "RAYLIBGAME_WEATHER_FORCE", "0" } };
    s.args = { "--day", "--no-hud" };
    ViewSteps(s, 0);
}
