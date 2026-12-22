// SCRATCH (board #7068 B, not for staging): world/falls-shots photographs 12 randomly drawn falls of seed 42 from the bank,
// world/reach-shots four ~1 km river stretches from the air. Pictures, captions.csv and contact sheets go to
// RAYLIBGAME_SLIDE_SHOTS.
#include "scenario.h"
#include "rivers.h"
#include "strata.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

namespace {
constexpr unsigned kDrawSeed = 20261222u;

struct View {
    std::string name, group, line1, line2;
    Vector3 eye{}, target{}, up{}, sun{};
    double cap = 45.0; // wall seconds: the picture is taken then even if the world isn't idle
};
std::vector<View> gViews;
size_t gAt = 0;
double gStart = -1.0, gIdleSince = -1.0;

std::vector<RiverNetwork::Link> gLinks; // index = piece = node on a bake-native network

const char* RockName(RockType r) {
    static const char* n[] = { "soft rock", "granite", "basalt", "sandstone", "limestone", "marble" };
    return n[(int)r];
}
float Lat(Vector3 d) { return asinf(d.y) * RAD2DEG; }
float Lon(Vector3 d) { return atan2f(d.z, d.x) * RAD2DEG; }

// The piece whose line passes closest to d (-1: none).
int PieceAt(const RiverNetwork& net, Vector3 d) {
    int best = -1;
    float bd = 1e30f;
    net.forEachPieceNearId(d, 30.0f, [&](int i, float dist, float, float t) { if (t >= 0.0f && t <= 1.0f && dist < bd) { bd = dist; best = i; } });
    return best;
}

// The river downstream of `from` (on `piece`), as body-local points in metres with the water level at each.
struct Path {
    std::vector<Vector3> p;
    std::vector<float> s, level, width;
    bool lake = false;
    float length() const { return s.back(); }
    void at(float x, Vector3& pos, Vector3& tangent, float& lv, float& w) const {
        size_t i = 1;
        while (i + 1 < s.size() && s[i] < x) ++i;
        const float u = std::clamp((x - s[i - 1]) / std::max(0.01f, s[i] - s[i - 1]), 0.0f, 1.0f);
        pos = Vector3Lerp(p[i - 1], p[i], u);
        tangent = Vector3Normalize(p[i] - p[i - 1]);
        lv = Lerp(level[i - 1], level[i], u);
        w = Lerp(width[i - 1], width[i], u);
    }
};
Path Trace(const RiverNetwork& net, int piece, Vector3 from, float fromLevel, float length) {
    Path out;
    out.p = { from };
    out.s = { 0.0f };
    out.level = { fromLevel };
    out.width = { gLinks[piece].wa };
    for (int i = piece, n = 0; i >= 0 && i < (int)gLinks.size() && out.length() < length && n < 400; i = net.downstreamPiece(i), ++n) {
        const auto& l = gLinks[i];
        if (l.inLake) { out.lake = true; break; }
        const float step = Vector3Distance(out.p.back(), l.b);
        if (step < 0.5f) continue;
        out.p.push_back(l.b);
        out.s.push_back(out.length() + step);
        out.level.push_back(l.lb);
        out.width.push_back(l.wb);
    }
    return out;
}

Vector3 SunFor(Vector3 up, Vector3 toward, float elevDeg) {
    const Vector3 level = Vector3Normalize(toward - up * Vector3DotProduct(toward, up));
    return Vector3Normalize(up * sinf(elevDeg * DEG2RAD) + level * cosf(elevDeg * DEG2RAD));
}

// Is the line from eye to target clear of the ground (its last 6 m, at the fall itself, not counted)?
bool Sees(const PlanetField& f, Vector3 eye, Vector3 target) {
    const float len = Vector3Distance(eye, target);
    for (float x = 1.0f; x < len - 6.0f; x += 1.0f) {
        const Vector3 q = Vector3Lerp(eye, target, x / len);
        if (f.elevation(Vector3Normalize(q), 0.0f) > Vector3Length(q) - f.radius) return false;
    }
    return true;
}

bool PickFalls(ScenarioCtx& c) {
    const RiverNetwork* net = c.field->rivers();
    if (!c.check("a river network", net != nullptr)) return true;
    const PlanetField& field = *c.field;
    const float R = field.radius;
    gLinks.clear();
    net->forEachLink([](const RiverNetwork::Link& l) { gLinks.push_back(l); });
    const std::vector<RiverNetwork::Fall> falls = net->waterfalls();
    std::vector<float> widths;
    for (const auto& f : falls) widths.push_back(2.0f * f.halfWidth);
    std::sort(widths.begin(), widths.end());
    if (!c.check("enough falls", widths.size() >= 100)) return true;
    const float w1 = widths[widths.size() / 3], w2 = widths[widths.size() * 2 / 3];
    printf("falls: %zu falls; river width classes: small < %.2f m, medium < %.2f m, large above; draw seed %u\n", falls.size(), w1, w2, kDrawSeed);
    std::mt19937 rng(kDrawSeed);
    std::vector<char> used(falls.size(), 0);
    static const char* cls[] = { "small", "medium", "large" };
    for (int k = 0; k < 3; ++k) {
        for (int got = 0, tries = 0; got < 4 && tries < 2000000; ++tries) {
            const size_t i = rng() % falls.size();
            const auto& f = falls[i];
            const float w = 2.0f * f.halfWidth;
            if (used[i] || (w < w1 ? 0 : w < w2 ? 1 : 2) != k || f.top <= 0.5f) continue;
            used[i] = 1;
            float lv, lo;
            if (net->lakeAt(f.lip, lv, lo) && lo <= 0.0f && lv >= f.top) continue; // drowned: nothing to see
            const int piece = PieceAt(*net, f.lip);
            if (piece < 0) continue;
            const float foot = f.top - f.drop;
            const Path path = Trace(*net, piece, f.lip * (R + foot), foot, 70.0f);
            if (path.length() < 30.0f) continue;
            const Vector3 target = f.lip * (R + f.top - 0.5f * f.drop);
            const float s0 = 30.0f + (float)(rng() % 31);
            const int side0 = (int)(rng() & 1);
            Vector3 eye{};
            float used_s = 0.0f;
            bool clear = false, have = false;
            // The drawn distance and bank first; then others, until the fall is in sight.
            for (int t = 0; t < 14 && !clear; ++t) {
                const float s = std::min(path.length(), t < 2 ? s0 : 30.0f + 5.0f * ((t - 2) / 2));
                const float sg = ((t + side0) & 1) ? 1.0f : -1.0f;
                Vector3 pos, tan;
                float wl, ww;
                path.at(s, pos, tan, wl, ww);
                const Vector3 across = Vector3Normalize(Vector3CrossProduct(Vector3Normalize(pos), tan)) * sg;
                for (float x = 0.5f * ww + 0.5f; x <= 0.5f * ww + 40.0f; x += 0.5f) {
                    const Vector3 d = Vector3Normalize(pos + across * x);
                    const float g = field.elevation(d, 0.0f);
                    if (g < wl + 0.3f) continue;
                    const Vector3 e = d * (R + g + 1.7f);
                    clear = Sees(field, e, target);
                    if (clear || !have) { eye = e; used_s = s; have = true; }
                    break;
                }
            }
            if (!have) continue;
            View v;
            v.group = "falls";
            v.name = TextFormat("fall%02d", (int)gViews.size() + 1);
            const RockType lipRock = field.rockTypeAt(f.lip * (R + f.top - f.depth - 1.0f));
            const RockType footRock = field.rockTypeAt(f.lip * (R + foot - 1.0f));
            v.line1 = TextFormat("%d %s river  drop %.1f m  width %.1f m  rock: lip %s, foot %s", (int)gViews.size() + 1, cls[k], f.drop, w,
                                 RockName(lipRock), RockName(footRock));
            v.line2 = TextFormat("lat %.5f lon %.5f  eye %.0f m downstream%s", Lat(f.lip), Lon(f.lip), used_s, clear ? "" : " (ground hides part)");
            v.eye = eye;
            v.target = target;
            v.up = Vector3Normalize(eye);
            v.sun = SunFor(f.lip, f.down + Vector3Normalize(Vector3CrossProduct(f.lip, f.down)) * 0.7f, 50.0f);
            v.cap = 45.0;
            gViews.push_back(v);
            ++got;
        }
    }
    for (const View& v : gViews) printf("falls: %s | %s | %s\n", v.name.c_str(), v.line1.c_str(), v.line2.c_str());
    c.eq("falls picked", (double)gViews.size(), 12.0);
    fflush(stdout);
    return true;
}

bool PickReaches(ScenarioCtx& c) {
    const RiverNetwork* net = c.field->rivers();
    if (!c.check("a river network", net != nullptr)) return true;
    const PlanetField& field = *c.field;
    const float R = field.radius;
    gLinks.clear();
    net->forEachLink([](const RiverNetwork::Link& l) { gLinks.push_back(l); });
    // Slope over the stretch (m/m), full width at its middle (m), water level at its end (m).
    struct Kind { const char* name; float s0, s1, w0, w1, top; };
    static const Kind kinds[] = { { "steep headwater", 0.08f, 0.40f, 0.0f, 6.0f, 1e9f },
                                  { "hill", 0.03f, 0.065f, 3.0f, 15.0f, 1e9f },
                                  { "valley", 0.004f, 0.015f, 8.0f, 1e9f, 1e9f },
                                  { "lowland", 0.0f, 0.002f, 10.0f, 1e9f, 60.0f } };
    std::mt19937 rng(kDrawSeed);
    int n = 0;
    for (const Kind& k : kinds) {
        ++n;
        bool found = false;
        for (int tries = 0; tries < 400000 && !found; ++tries) {
            const int i = (int)(rng() % gLinks.size());
            const auto& l = gLinks[i];
            if (l.inLake || l.lb <= 0.5f) continue;
            if (fabsf(Lat(Vector3Normalize(l.a))) > 60.0f) continue; // no polar snowfields
            const Path path = Trace(*net, i, l.a, l.la, 1000.0f);
            if (path.lake || path.length() < 1000.0f) continue;
            Vector3 pos, tan;
            float endLevel, midLevel, w;
            path.at(1000.0f, pos, tan, endLevel, w);
            path.at(500.0f, pos, tan, midLevel, w);
            const float slope = (l.la - endLevel) / 1000.0f;
            if (slope < k.s0 || slope > k.s1 || w < k.w0 || w > k.w1 || endLevel > k.top || endLevel <= 0.5f) continue;
            Vector3 ahead;
            float lv, ww;
            path.at(600.0f, ahead, tan, lv, ww);
            const Vector3 up = Vector3Normalize(l.a);
            const Vector3 fwd = Vector3Normalize((ahead - l.a) - up * Vector3DotProduct(ahead - l.a, up));
            const float h = std::clamp(field.elevation(up, 0.0f) + 160.0f, l.la + 200.0f, l.la + 250.0f);
            View v;
            v.group = "reaches";
            v.name = TextFormat("reach%d", n);
            v.eye = up * (R + h);
            v.target = v.eye + (fwd * cosf(35.0f * DEG2RAD) - up * sinf(35.0f * DEG2RAD)) * 400.0f;
            v.up = up;
            v.sun = SunFor(up, Vector3CrossProduct(up, fwd) - fwd * 0.5f, 45.0f);
            v.cap = 90.0;
            int inStretch = 0;
            float inDrop = 0.0f;
            for (const auto& f : net->waterfalls()) {
                const Vector3 lp = f.lip * (R + f.top);
                for (size_t j = 0; j + 1 < path.p.size(); ++j) {
                    const Vector3 ab = path.p[j + 1] - path.p[j];
                    const float u = std::clamp(Vector3DotProduct(lp - path.p[j], ab) / std::max(0.01f, Vector3LengthSqr(ab)), 0.0f, 1.0f);
                    const Vector3 q = path.p[j] + ab * u;
                    if (Vector3Distance(Vector3Normalize(q), f.lip) * R < 3.0f && path.s[j] < 1000.0f) { ++inStretch; inDrop += f.drop; break; }
                }
            }
            v.line1 = TextFormat("%d %s  drop %.0f m per km  width %.1f m  falls in it %d (%.0f m)  rock at mid bed: %s", n, k.name, slope * 1000.0f, w,
                                 inStretch, inDrop, RockName(field.rockTypeAt(Vector3Normalize(pos) * (R + midLevel - 3.0f))));
            v.line2 = TextFormat("lat %.5f lon %.5f  camera %.0f m over the water, 35 deg down, downstream", Lat(up), Lon(up), h - l.la);
            gViews.push_back(v);
            found = true;
        }
        c.check(std::string("a stretch: ") + k.name, found);
    }
    for (const View& v : gViews) printf("falls: %s | %s | %s\n", v.name.c_str(), v.line1.c_str(), v.line2.c_str());
    fflush(stdout);
    return true;
}

std::string OutDir() {
    const char* d = getenv("RAYLIBGAME_SLIDE_SHOTS");
    return d && *d ? d : ".";
}

// The contact sheet: two columns of 640x360 with the two caption lines under each, and captions.csv.
void Sheet(const std::string& scenario, const std::string& name) {
    if (gViews.empty()) return;
    constexpr int W = 640, H = 360, CAP = 36;
    Image sheet = GenImageColor(2 * W, (int)((gViews.size() + 1) / 2) * (H + CAP), BLACK);
    FILE* csv = fopen((OutDir() + "/" + name + "-captions.csv").c_str(), "w");
    if (csv) fprintf(csv, "picture,line1,line2\n");
    for (size_t i = 0; i < gViews.size(); ++i) {
        const View& v = gViews[i];
        const std::string file = scenario + "-" + v.name + ".png";
        if (csv) fprintf(csv, "%s,\"%s\",\"%s\"\n", file.c_str(), v.line1.c_str(), v.line2.c_str());
        const int x = (int)(i % 2) * W, y = (int)(i / 2) * (H + CAP);
        Image im = LoadImage((OutDir() + "/" + file).c_str());
        if (im.data) {
            ImageResize(&im, W, H);
            ImageFormat(&im, sheet.format);
            ImageDraw(&sheet, im, { 0, 0, W, H }, { (float)x, (float)y, W, H }, WHITE);
            UnloadImage(im);
        }
        ImageDrawText(&sheet, v.line1.c_str(), x + 6, y + H + 5, 10, WHITE);
        ImageDrawText(&sheet, v.line2.c_str(), x + 6, y + H + 21, 10, WHITE);
    }
    if (csv) fclose(csv);
    ExportImage(sheet, (OutDir() + "/" + name + "-sheet.png").c_str());
    UnloadImage(sheet);
}

bool Shoot(ScenarioCtx& c, const std::string& scenario, const char* sheetName) {
    if (gAt >= gViews.size()) return true;
    const View& v = gViews[gAt];
    c.waitingForWall(TextFormat("view %s", v.name.c_str()));
    c.camera(v.eye, v.target, v.up);
    c.world.sunDirection = c.body->dirToWorld(v.sun); // every frame: the planet turns under a fixed world direction
    if (gStart < 0.0) { gStart = c.wall; gIdleSince = -1.0; }
    const double t = c.wall - gStart;
    if (!WorldIdle()) gIdleSince = -1.0;
    else if (gIdleSince < 0.0) gIdleSince = c.wall;
    const bool settled = t > 8.0 && gIdleSince >= 0.0 && c.wall - gIdleSince > 2.0;
    if (!settled && t < v.cap) return false;
    if (!settled) c.note(TextFormat("%s: taken after %.0f s before the world was idle", v.name.c_str(), t));
    c.grab(v.name);
    printf("falls: shot %s after %.0f s (%zu of %zu)\n", v.name.c_str(), t, gAt + 1, gViews.size());
    fflush(stdout);
    ++gAt;
    gStart = -1.0;
    Sheet(scenario, sheetName); // after every picture, so a job cut short still has a sheet
    if (gAt < gViews.size()) return false;
    c.cue(); // the job's --record-on-cue: its few frames are the last view
    return true;
}

void Setup(ScenarioDef& s) {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    // The spawn's loading screen ends early: the views are elsewhere, and each waits for the world there.
    s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" }, { "RAYLIBGAME_LOAD_TIMEOUT_S", "20" } };
    s.args = { "--window", "1280", "720", "--native-window", "--no-hud" };
    s.timeout = 1500.0;
    s.record = false;
    s.needsRender = true;
}
}

SCENARIO("world/falls-shots") {
    Setup(s);
    s.step("pick", 600.0, PickFalls);
    s.step("shoot", 1500.0, [](ScenarioCtx& c) { return Shoot(c, "world_falls-shots", "falls"); });
}

SCENARIO("world/reach-shots") {
    Setup(s);
    s.step("pick", 600.0, PickReaches);
    s.step("shoot", 1500.0, [](ScenarioCtx& c) { return Shoot(c, "world_reach-shots", "reaches"); });
}
