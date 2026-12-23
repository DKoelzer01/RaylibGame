// world/devriver-views: the fixed cameras of a dev river patch ('view' records, devriver.h), one picture each into
// RAYLIBGAME_SLIDE_SHOTS. RAYLIBGAME_DEVPATCH_VIEWS names the file with the cameras, so today's ground is photographed
// from the same places with RAYLIBGAME_RIVER_DEVPATCH unset.
#include "scenario.h"
#include "devriver.h"
#include "strata.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <memory>
#include <string>

namespace {
std::unique_ptr<DevRiver> gViews;
size_t gAt = 0;
double gStart = -1.0, gIdleSince = -1.0;

Vector3 Dir(float latDeg, float lonDeg) {
    const float la = latDeg * DEG2RAD, lo = lonDeg * DEG2RAD;
    return { cosf(la) * cosf(lo), sinf(la), cosf(la) * sinf(lo) };
}

float Ground(const PlanetField& f, Vector3 p) { return f.elevation(Vector3Normalize(p), 0.0f); }
// Is the ray from eye to target over the ground, the last `skip` metres (at least 4% of the way) at the subject not counted?
bool Sees(const PlanetField& f, Vector3 eye, Vector3 at, float skip = 4.0f) {
    const float len = Vector3Distance(eye, at);
    for (float x = 1.0f; x < len - std::max(skip, 0.04f * len); x += std::max(1.0f, len / 300.0f)) {
        const Vector3 q = Vector3Lerp(eye, at, x / len);
        if (Ground(f, q) + 0.2f > Vector3Length(q) - f.radius) return false;
    }
    return true;
}
// RAYLIBGAME_DEVPATCH_PICK=1: the file's cameras are only the rule's starting points; an eye camera is moved round its
// subject (and stood on the ground or water there) until it sees it, a high one raised. The result goes to views.txt.
void Pick(ScenarioCtx& c, DevRiver& d) {
    const PlanetField& f = *c.field;
    const float R = f.radius;
    std::string dir = std::getenv("RAYLIBGAME_SLIDE_SHOTS") ? std::getenv("RAYLIBGAME_SLIDE_SHOTS") : ".";
    FILE* out = std::fopen((dir + "/views.txt").c_str(), "w");
    // Picked on today's ground (no patch): a copy in the media store, which the later jobs of the other variants read.
    const char* root = std::getenv("RAYLIBGAME_CAPTURE_ROOT");
    const char* from = std::getenv("RAYLIBGAME_DEVPATCH_VIEWS");
    FILE* shared = root && from && !std::getenv("RAYLIBGAME_RIVER_DEVPATCH")
        ? std::fopen((std::string(root) + "/step0-inputs/" + GetFileName(from) + ".picked").c_str(), "w") : nullptr;
    for (DevRiver::View& v : d.views) {
        // "eye-cliff": the subject is the steepest rock other than soft and granite within 1.5 km of the named point.
        // "eye-cliff": the bedded rock face (not soft, not granite) falling furthest over 40 m within 1.5 km of the named
        // point, seen from out over its foot: level with its middle and well above the ground there (no grass in front).
        if (v.name.rfind("eye-cliff", 0) == 0 && std::fabs(v.eyeLat - v.atLat) < 1e-4f) {
            const Vector3 c0 = Dir(v.atLat, v.atLon), e = Vector3Normalize(Vector3CrossProduct(c0, Vector3{ 0, 1, 0 })), no = Vector3CrossProduct(e, c0);
            float best = 0.0f;
            Vector3 top = c0, down = e;
            for (int i = -37; i <= 37; ++i)
                for (int j = -37; j <= 37; ++j) {
                    const Vector3 q = Vector3Normalize(c0 + e * (40.0f * i / R) + no * (40.0f * j / R));
                    const float h = f.elevation(q, 0.0f);
                    const int prov = f.strataColumn(q).province;
                    if (prov == 1) continue;
                    for (int k = 0; k < 8; ++k) {
                        const Vector3 d = e * std::cos(k * PI / 4) + no * std::sin(k * PI / 4);
                        const float drop = h - f.elevation(Vector3Normalize(q + d * (40.0f / R)), 0.0f);
                        if (drop <= best || f.rockTypeAt(q * (R + h - 1.0f)) == RockType::Soft) continue;
                        best = drop;
                        top = q;
                        down = d;
                    }
                }
            const Vector3 mid = Vector3Normalize(top + down * (20.0f / R));
            v.atLat = std::asin(mid.y) * RAD2DEG;
            v.atLon = std::atan2(mid.z, mid.x) * RAD2DEG;
            v.atAlt = f.elevation(mid, 0.0f);
            const Vector3 at = mid * (R + v.atAlt), side = Vector3CrossProduct(mid, down);
            bool seen = false;
            for (float dist : { 90.0f, 130.0f, 65.0f, 180.0f })
                for (float turn : { 0.0f, 20.0f, -20.0f, 40.0f, -40.0f }) {
                    if (seen) break;
                    const Vector3 q = Vector3Normalize(mid + (down * std::cos(turn * DEG2RAD) + side * std::sin(turn * DEG2RAD)) * (dist / R));
                    const Vector3 eye = q * (R + std::max(v.atAlt, f.elevation(q, 0.0f) + 12.0f));
                    seen = Sees(f, eye, at);
                    v.eyeLat = std::asin(q.y) * RAD2DEG;
                    v.eyeLon = std::atan2(q.z, q.x) * RAD2DEG;
                    v.eyeAlt = Vector3Length(eye) - R;
                }
            printf("devriver: cliff at %.5f %.5f falls %.0f m over 40 m, seen %d\n", v.atLat, v.atLon, best, (int)seen);
        }
        const Vector3 n = Dir(v.atLat, v.atLon), east = Vector3Normalize(Vector3CrossProduct(n, Vector3{ 0, 1, 0 })), north = Vector3CrossProduct(east, n);
        auto floorAt = [&](Vector3 q) {
            const float h = f.elevation(q, 0.0f), w = f.waterElevation(q, 0.0f);
            return w != PlanetField::kNoWater ? std::max(h, w) : h;
        };
        const bool eyeLevel = v.name.rfind("eye", 0) == 0 && v.name.rfind("eye-cliff", 0) != 0;
        // Eye and "fall" cameras stand on a bank, never over water, and aim no lower than the water or ground there (a
        // subject under it can't be seen from anywhere).
        const bool onBank = eyeLevel || v.name.rfind("fall", 0) == 0;
        const float water = f.waterElevation(n, 0.0f);
        printf("devriver: subject of %s: asked %.2f, ground %.2f, water %.2f\n", v.name.c_str(), v.atAlt, f.elevation(n, 0.0f),
               water == PlanetField::kNoWater ? -9999.0f : water);
        if (onBank) v.atAlt = std::max(v.atAlt, floorAt(n) + 0.2f);
        const Vector3 at = n * (R + v.atAlt), off = Vector3Subtract(Dir(v.eyeLat, v.eyeLon), n) * R;
        const float e0 = Vector3DotProduct(off, east), n0 = Vector3DotProduct(off, north);
        const float dist = std::sqrt(e0 * e0 + n0 * n0), bearing = std::atan2(n0, e0);
        bool clear = false;
        Vector3 eye = Dir(v.eyeLat, v.eyeLon) * (R + v.eyeAlt);
        auto dry = [&](Vector3 q) {
            const float w = f.waterElevation(q, 0.0f);
            return w == PlanetField::kNoWater || f.elevation(q, 0.0f) > w + 0.3f;
        };
        // A camera already clear of the ground and water here stays (same in every variant). Start points of bank cameras
        // are given far underground, so they are always searched.
        clear = v.eyeAlt >= floorAt(Dir(v.eyeLat, v.eyeLon)) + 1.2f && (!onBank || dry(Dir(v.eyeLat, v.eyeLon))) && Sees(f, eye, at);
        // "fall": looking upstream (the start point lies downstream of the subject) from 60-150 m away, the eye about
        // 10-20 m over the subject's water.
        if (!clear && v.name.rfind("fall", 0) == 0) {
            float cost = 1e9f;
            for (float away : { 60.0f, 75.0f, 90.0f, 105.0f, 120.0f, 135.0f, 150.0f })
                for (int turn = -90; turn <= 90; turn += 10) {
                    const float a = bearing + turn * DEG2RAD;
                    const Vector3 q = Vector3Normalize(n * R + east * (std::cos(a) * away) + north * (std::sin(a) * away));
                    const float alt = f.elevation(q, 0.0f) + 1.7f;
                    const float c1 = std::max(0.0f, std::fabs(alt - v.atAlt - 15.0f) - 5.0f) + std::abs(turn) / 15.0f;
                    if (c1 >= cost || !dry(q) || !Sees(f, q * (R + alt), at)) continue;
                    cost = c1;
                    eye = q * (R + alt);
                    clear = true;
                }
            if (clear) printf("devriver: fall camera %.0f m over the subject's water, %.0f m away\n", Vector3Length(eye) - R - v.atAlt, Vector3Distance(eye, at));
        }
        // Eye views: the nearest dry standing spot that sees the water to within a metre of the subject (a narrow channel is
        // hidden by its own bank from further off).
        for (float away : { 8.0f, 12.0f, 18.0f, 25.0f, 32.0f, 40.0f, 50.0f, 65.0f, 90.0f })
            for (float turn : { 0.0f, 25.0f, -25.0f, 50.0f, -50.0f, 80.0f, -80.0f, 120.0f, -120.0f, 180.0f }) {
                if (clear || !eyeLevel) break;
                const float a = bearing + turn * DEG2RAD;
                const Vector3 q = Vector3Normalize(n * R + east * (std::cos(a) * away) + north * (std::sin(a) * away));
                const Vector3 spot = q * (R + f.elevation(q, 0.0f) + 1.7f); // standing height
                if (!dry(q) || !Sees(f, spot, at, 1.0f)) continue;
                eye = spot;
                clear = true;
            }
        // No bank spot found: stand off towards the start point, above the ground (never left at the start point, which is
        // far underground), and rise until the subject shows. Reported as BLOCKED if it never does.
        if (!clear && onBank) {
            const Vector3 q = Vector3Normalize(n * R + east * (std::cos(bearing) * 60.0f) + north * (std::sin(bearing) * 60.0f));
            eye = q * (R + std::max(floorAt(q) + 8.0f, v.atAlt + 15.0f));
        }
        for (int up = 0; !clear && up < 12; ++up) {
            clear = Sees(f, eye, at);
            if (!clear) eye = Vector3Normalize(eye) * (Vector3Length(eye) + 25.0f);
        }
        const Vector3 u = Vector3Normalize(eye);
        v.eyeLat = std::asin(u.y) * RAD2DEG;
        v.eyeLon = std::atan2(u.z, u.x) * RAD2DEG;
        v.eyeAlt = Vector3Length(eye) - R;
        printf("devriver: camera %s %s\n", v.name.c_str(), clear ? "sees its subject" : "BLOCKED");
        for (FILE* to : { stdout, out, shared })
            if (to) std::fprintf(to, "view %s %.7f %.7f %.2f %.7f %.7f %.2f\n", v.name.c_str(), v.eyeLat, v.eyeLon, v.eyeAlt, v.atLat, v.atLon, v.atAlt);
    }
    if (out) std::fclose(out);
    if (shared) std::fclose(shared);
}
// The caption (which variant, which census column) written onto the saved picture.
void Caption(const std::string& name) {
    const char* dir = std::getenv("RAYLIBGAME_SLIDE_SHOTS");
    const char* text = std::getenv("RAYLIBGAME_DEVPATCH_CAPTION");
    if (!dir || !text) return;
    const std::string file = std::string(dir) + "/world_devriver-views-" + name + ".png";
    Image im = LoadImage(file.c_str());
    if (!im.data) return;
    const std::string label = std::string(text) + "  |  " + name;
    ImageDrawRectangle(&im, 0, 0, MeasureText(label.c_str(), 20) + 16, 30, BLACK);
    ImageDrawText(&im, label.c_str(), 8, 5, 20, WHITE);
    ExportImage(im, file.c_str());
    UnloadImage(im);
}
}

SCENARIO("world/devriver-views") {
    s.tags = { "scratch" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" }, { "RAYLIBGAME_LOAD_TIMEOUT_S", "20" } };
    s.args = { "--window", "1280", "720", "--native-window", "--no-hud", "--day" }; // --day pins the world sun; the planet is turned under it per view
    s.timeout = 1400.0;
    s.record = false;
    s.needsRender = true;
    s.step("cameras", 400.0, [](ScenarioCtx& c) {
        const char* path = std::getenv("RAYLIBGAME_DEVPATCH_VIEWS");
        if (!path || !path[0]) path = std::getenv("RAYLIBGAME_RIVER_DEVPATCH");
        if (!c.check("a views file is named", path && path[0])) return true;
        c.field->rivers();
        gViews = DevRiver::Load(path, c.field->radius);
        gAt = 0;
        gStart = -1.0;
        c.check("it has cameras", gViews && !gViews->views.empty());
        return true;
    });
    s.step("pick", 200.0, [](ScenarioCtx& c) {
        const char* pick = std::getenv("RAYLIBGAME_DEVPATCH_PICK");
        if (gViews && pick && (pick[0] == '1' || pick[0] == '2')) Pick(c, *gViews);
        if (pick && pick[0] == '2') gViews.reset(); // cameras only, no pictures
        return true;
    });
    s.step("shoot", 1200.0, [](ScenarioCtx& c) {
        if (!gViews || gAt >= gViews->views.size()) return true;
        const DevRiver::View& v = gViews->views[gAt];
        c.waitingForWall(TextFormat("view %s", v.name.c_str()));
        const float R = c.field->radius;
        const Vector3 eye = Dir(v.eyeLat, v.eyeLon) * (R + v.eyeAlt), at = Dir(v.atLat, v.atLon) * (R + v.atAlt);
        Vector3 up = Vector3Normalize(eye);
        const Vector3 look = Vector3Normalize(at - eye);
        if (std::fabs(Vector3DotProduct(look, up)) > 0.98f) up = Vector3Normalize(Vector3CrossProduct(Vector3CrossProduct(Vector3{ 0, 1, 0 }, up), up) * -1.0f); // plan view: north up
        // A fixed sun 50 degrees up, the same in every variant (the planet turns under a fixed world direction).
        const Vector3 n = Dir(v.atLat, v.atLon), east = Vector3Normalize(Vector3CrossProduct(Vector3{ 0, 1, 0 }, n));
        Vector3 sun = Vector3Normalize(n * 0.77f + east * 0.45f + Vector3CrossProduct(n, east) * 0.45f);
        if (v.name.rfind("eye-cliff", 0) == 0) { // the face lit: the sun behind the camera, 40 degrees up, a little to one side
            const Vector3 back = Vector3Normalize(Dir(v.eyeLat, v.eyeLon) - n * Vector3DotProduct(Dir(v.eyeLat, v.eyeLon), n));
            sun = Vector3Normalize(n * 0.64f + back * 0.72f + Vector3CrossProduct(n, back) * 0.27f);
        }
        if (gStart < 0.0) { // --day's sun is fixed in the world: stop the planet and turn it until that sun stands at `sun` here
            c.body->spin = { 0.0f, 0.0f, 0.0f };
            const Vector3 want = Vector3Normalize(c.world.sunDirection);
            Vector3 best = c.body->rotation;
            float most = -2.0f;
            for (int x = 0; x < 360; x += 6)
                for (int y = 0; y < 360; y += 6)
                    for (int z = 0; z < 360; z += 6) {
                        c.body->rotation = { (float)x, (float)y, (float)z };
                        const float dot = Vector3DotProduct(c.body->dirToWorld(sun), want);
                        if (dot > most) { most = dot; best = c.body->rotation; }
                    }
            c.body->rotation = best;
            c.world.syncRenderPositions();
            printf("devriver: sun for %s within %.0f degrees of the wanted one\n", v.name.c_str(), std::acos(std::min(most, 1.0f)) * RAD2DEG);
        }
        c.camera(eye, at, up);
        if (gStart < 0.0) { gStart = c.wall; gIdleSince = -1.0; }
        const double t = c.wall - gStart;
        if (!WorldIdle()) gIdleSince = -1.0;
        else if (gIdleSince < 0.0) gIdleSince = c.wall;
        const bool settled = t > 5.0 && gIdleSince >= 0.0 && c.wall - gIdleSince > 2.0;
        if (!settled && t < 270.0) return false;
        c.grab(v.name);
        Caption(v.name);
        printf("devriver: camera %s in this variant: %s\n", v.name.c_str(), Sees(*c.field, eye, at) ? "clear" : "BLOCKED");
        printf("devriver: shot %s after %.0f s%s\n", v.name.c_str(), t, settled ? "" : " (world not idle)");
        fflush(stdout);
        ++gAt;
        gStart = -1.0;
        return gAt >= gViews->views.size();
    });
}
