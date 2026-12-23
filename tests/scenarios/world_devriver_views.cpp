// world/devriver-views: the fixed cameras of a dev river patch ('view' records, devriver.h), one picture each into
// RAYLIBGAME_SLIDE_SHOTS. RAYLIBGAME_DEVPATCH_VIEWS names the file with the cameras, so today's ground is photographed
// from the same places with RAYLIBGAME_RIVER_SOLVE unset.
#include "scenario.h"
#include "devriver.h"
#include "rivers.h"
#include "strata.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <memory>
#include <fstream>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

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
    FILE* shared = root && from && !std::getenv("RAYLIBGAME_RIVER_SOLVE")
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
// ---- The camera check by numbers (board 7819): no rendering, against this variant's ground (the height and water
// functions; the mesh is not looked at). A view that fails, fails the scenario and nothing is shot.
struct Rule { const char* kind; float minUp, maxUp, minDist, maxDist; bool river; };
Rule RuleFor(const std::string& n) {
    if (n.rfind("eye-cliff", 0) == 0) return { "cliff", 2.0f, 1e9f, 0.0f, 1e9f, false };
    if (n.find("fall") != std::string::npos) return { "fall", 30.0f, 1e9f, 60.0f, 200.0f, true };
    if (n.rfind("eye", 0) == 0) return { "eye", 2.0f, 3.0f, 30.0f, 120.0f, true };
    if (n.rfind("valley", 0) == 0) return { "valley", 30.0f, 1e9f, 400.0f, 900.0f, true };
    return { "overview", 30.0f, 1e9f, 0.0f, 1e9f, true }; // high, plan
}
float FloorAt(const PlanetField& f, Vector3 q) {
    const float h = f.elevation(q, 0.0f), w = f.waterElevation(q, 0.0f);
    return w != PlanetField::kNoWater ? std::max(h, w) : h;
}
// The river's water surface round the subject, body-local.
std::vector<Vector3> Wet(const PlanetField& f, Vector3 n, float reach) {
    const Vector3 east = Vector3Normalize(Vector3CrossProduct(n, Vector3{ 0, 1, 0 })), north = Vector3CrossProduct(east, n);
    std::vector<Vector3> out;
    for (int i = -50; i <= 50; ++i)
        for (int j = -50; j <= 50; ++j) {
            const Vector3 q = Vector3Normalize(n * f.radius + east * (reach * i / 50.0f) + north * (reach * j / 50.0f));
            const float w = f.waterElevation(q, 0.0f);
            if (w != PlanetField::kNoWater && w > f.elevation(q, 0.0f) + 0.05f) out.push_back(q * (f.radius + w + 0.2f));
        }
    return out;
}
Vector3 UpFor(Vector3 eye, Vector3 look) {
    Vector3 up = Vector3Normalize(eye);
    if (std::fabs(Vector3DotProduct(look, up)) > 0.98f) up = Vector3Normalize(Vector3CrossProduct(Vector3CrossProduct(Vector3{ 0, 1, 0 }, up), up) * -1.0f); // plan view: north up
    return up;
}
// The share of the picture's width between the leftmost and rightmost water the camera sees.
float RiverSpan(const PlanetField& f, Vector3 eye, Vector3 at, const std::vector<Vector3>& wet, float fovy) {
    const Vector3 fwd = Vector3Normalize(at - eye), right = Vector3Normalize(Vector3CrossProduct(fwd, UpFor(eye, fwd))), up = Vector3CrossProduct(right, fwd);
    const float ty = std::tan(fovy * DEG2RAD * 0.5f), tx = ty * 16.0f / 9.0f;
    std::vector<std::pair<float, Vector3>> in;
    for (const Vector3& p : wet) {
        const Vector3 d = p - eye;
        const float z = Vector3DotProduct(d, fwd);
        if (z < 1.0f) continue;
        const float x = Vector3DotProduct(d, right) / (z * tx), y = Vector3DotProduct(d, up) / (z * ty);
        if (std::fabs(x) <= 1.0f && std::fabs(y) <= 1.0f) in.push_back({ x, p });
    }
    std::sort(in.begin(), in.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    size_t lo = 0;
    while (lo < in.size() && !Sees(f, eye, in[lo].second, 1.0f)) ++lo;
    if (lo == in.size()) return 0.0f;
    size_t hi = in.size() - 1;
    while (hi > lo && !Sees(f, eye, in[hi].second, 1.0f)) --hi;
    return (in[hi].first - in[lo].first) * 0.5f;
}
float ReachFor(const Rule& r, float dist) { return std::min(900.0f, std::max(120.0f, r.kind[0] == 'o' ? dist : 1.5f * dist)); }
// Empty: the view passes. `say` gets the numbers either way.
std::string Judge(const PlanetField& f, const DevRiver::View& v, float fovy, std::string& say) {
    const Rule r = RuleFor(v.name);
    const float R = f.radius;
    const Vector3 ed = Dir(v.eyeLat, v.eyeLon), eye = ed * (R + v.eyeAlt), n = Dir(v.atLat, v.atLon), at = n * (R + v.atAlt);
    const float above = v.eyeAlt - FloorAt(f, ed), dist = Vector3Distance(eye, at);
    const bool seen = Sees(f, eye, at, 1.0f);
    const float span = r.river ? RiverSpan(f, eye, at, Wet(f, n, ReachFor(r, dist)), fovy) : 1.0f;
    const float h = f.elevation(n, 0.0f);
    say = TextFormat("%s: %.1f m above ground/water, %.0f m to target, %s, river %.2f of the width, biome %d, %.1f C", r.kind, above, dist,
                     seen ? "clear" : "BLOCKED", span, (int)f.biomeAt(n, h), f.climateAt(n, h).temp);
    std::string why;
    if (above < 1.0f) why += " BURIED";
    else if (above < r.minUp - 0.1f) why += " too-low";
    else if (above > r.maxUp + 0.1f) why += " too-high";
    if (!seen) why += " BLOCKED";
    if (dist < r.minDist - 1.0f || dist > r.maxDist + 1.0f) why += " distance";
    if (r.river && span < 1.0f / 3.0f) why += " river-narrow";
    return why;
}
bool CheckViews(ScenarioCtx& c, const DevRiver& d) {
    bool all = true;
    for (const DevRiver::View& v : d.views) {
        std::string say;
        const std::string why = Judge(*c.field, v, c.world.camera.fovy, say);
        printf("devriver: check %s %s%s | %s\n", v.name.c_str(), why.empty() ? "OK" : "FAIL", why.c_str(), say.c_str());
        c.check(TextFormat("camera %s:%s passes (%s)", v.name.c_str(), why.c_str(), say.c_str()), why.empty());
        all = all && why.empty();
    }
    fflush(stdout);
    return all;
}
// RAYLIBGAME_DEVPATCH_SEARCH=<file>: every candidate camera for every view in this variant, for tools/devpatch/pick_views.py
// to intersect over the variants. Subjects: the file's, then the patch's links near it (a view moves along the reach).
void Search(ScenarioCtx& c, const DevRiver& d, const char* path) {
    const PlanetField& f = *c.field;
    const float R = f.radius, fovy = c.world.camera.fovy;
    FILE* out = std::fopen(path, "w");
    if (!out) { c.check("the search file opens", false); return; }
    // RAYLIBGAME_DEVPATCH_ONLY=<search file>: only its candidates (another variant's: nothing else can be in both).
    std::set<std::string> only;
    if (const char* from = std::getenv("RAYLIBGAME_DEVPATCH_ONLY")) {
        std::ifstream in(from);
        for (std::string line; std::getline(in, line);) {
            std::istringstream s(line);
            std::string tag, vi, name, id;
            if (s >> tag >> vi >> name >> id && tag == "C") only.insert(name + " " + id);
        }
        if (only.empty()) { c.check("the candidate list to search is not empty", false); std::fclose(out); return; }
    }
    for (size_t vi = 0; vi < d.views.size(); ++vi) {
        const DevRiver::View& v = d.views[vi];
        const Rule r = RuleFor(v.name);
        const Vector3 n0 = Dir(v.atLat, v.atLon);
        std::vector<Vector3> subjects = { n0 };
        std::vector<std::pair<float, Vector3>> near;
        for (const DevRiver::Link& l : d.links) {
            const Vector3 m = Vector3Normalize(l.a + l.b);
            const float away = Vector3Distance(m, n0) * R;
            if (away > 20.0f && away < (r.kind[0] == 'f' ? 40.0f : 600.0f)) near.push_back({ away, m });
        }
        std::sort(near.begin(), near.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        float last = 0.0f;
        for (const auto& s : near)
            if (subjects.size() < 9 && s.first > last + 40.0f) { subjects.push_back(s.second); last = s.first; }
        std::vector<float> dists, lifts;
        if (r.kind[0] == 'e') { dists = { 32, 40, 50, 60, 72, 85, 100, 115 }; lifts = { 2.5f }; }
        else if (r.kind[0] == 'f') { dists = { 70, 90, 110, 135, 160, 190 }; lifts = { 32, 45, 60, 85 }; }
        else if (r.kind[0] == 'v') { dists = { 420, 500, 600, 720, 850 }; lifts = { 40, 90, 160, 250 }; }
        else if (r.kind[0] == 'o') { dists = v.name == "plan" ? std::vector<float>{ 1.0f } : std::vector<float>{ 150, 250, 350 }; lifts = v.name == "plan" ? std::vector<float>{ 260 } : std::vector<float>{ 120, 200 }; }
        else continue;
        for (size_t si = 0; si < subjects.size(); ++si) {
            const Vector3 n = subjects[si], east = Vector3Normalize(Vector3CrossProduct(n, Vector3{ 0, 1, 0 })), north = Vector3CrossProduct(east, n);
            if (!only.empty()) {
                const std::string head = v.name + " " + std::to_string(si) + ".";
                const auto it = only.lower_bound(head);
                if (it == only.end() || it->rfind(head, 0) != 0) continue;
            }
            const float atAlt = FloorAt(f, n) + 0.2f;
            const Vector3 at = n * (R + atAlt);
            const auto wet = Wet(f, n, ReachFor(r, dists.back()));
            int found = 0;
            for (size_t di = 0; di < dists.size(); ++di)
                for (int turn = 0; turn < 36; ++turn) {
                    const float a = turn * 10.0f * DEG2RAD;
                    const Vector3 q = Vector3Normalize(n * R + east * (std::cos(a) * dists[di]) + north * (std::sin(a) * dists[di]));
                    const float h = f.elevation(q, 0.0f), w = f.waterElevation(q, 0.0f);
                    if (r.kind[0] == 'e' && w != PlanetField::kNoWater && h < w + 0.3f) continue; // stands on dry ground
                    const float floor = w != PlanetField::kNoWater ? std::max(h, w) : h;
                    for (size_t li = 0; li < lifts.size(); ++li) {
                        if (!only.empty() && !only.count(TextFormat("%s %d.%d.%d.%d", v.name.c_str(), (int)si, (int)di, turn, (int)li))) continue;
                        const Vector3 eye = q * (R + floor + lifts[li]);
                        const float dist = Vector3Distance(eye, at);
                        if (dist < r.minDist || dist > r.maxDist || !Sees(f, eye, at, 1.0f)) continue;
                        const float span = RiverSpan(f, eye, at, wet, fovy);
                        if (span < 0.36f) continue; // a little to spare over the check's third
                        const Vector3 u = Vector3Normalize(eye);
                        const float hs = f.elevation(n, 0.0f);
                        std::fprintf(out, "C %d %s %d.%d.%d.%d %.7f %.7f %.2f %.7f %.7f %.2f %.3f %.0f %.1f %d\n", (int)vi, v.name.c_str(), (int)si, (int)di, turn, (int)li,
                                     std::asin(u.y) * RAD2DEG, std::atan2(u.z, u.x) * RAD2DEG, floor, std::asin(n.y) * RAD2DEG, std::atan2(n.z, n.x) * RAD2DEG,
                                     atAlt, span, dist, lifts[li], (int)f.biomeAt(n, hs));
                        ++found;
                    }
                }
            printf("devriver: search %s subject %d: %d candidates\n", v.name.c_str(), (int)si, found);
            fflush(stdout);
        }
    }
    std::fclose(out);
}
// RAYLIBGAME_DEVPATCH_FALLS=1: what this variant's network shows round every view's subject (the falls and the centreline
// with its water levels), to aim cameras at (#2516). No pictures.
void Probe(ScenarioCtx& c, const DevRiver& d) {
    const PlanetField& f = *c.field;
    const RiverNetwork* net = f.rivers();
    if (!c.check("a river network", net != nullptr)) return;
    const float R = f.radius;
    auto latLon = [](Vector3 u, float& lat, float& lon) { lat = std::asin(u.y) * RAD2DEG; lon = std::atan2(u.z, u.x) * RAD2DEG; };
    for (const DevRiver::View& v : d.views) {
        const Vector3 n = Dir(v.atLat, v.atLon);
        float lat, lon;
        printf("devriver: probe %s: aim %.2f, ground %.2f, water %.2f\n", v.name.c_str(), v.atAlt, f.elevation(n, 0.0f), f.waterElevation(n, 0.0f));
        for (const RiverNetwork::Fall& x : net->waterfalls()) {
            const float away = Vector3Distance(x.lip, n) * R;
            if (away > 1500.0f) continue;
            latLon(x.lip, lat, lon);
            printf("devriver: probe-fall %s %.0f m away at %.7f %.7f, top %.2f, drop %.2f, half width %.1f\n", v.name.c_str(), away, lat, lon, x.top, x.drop, x.halfWidth);
        }
        std::vector<std::pair<float, std::pair<Vector3, float>>> near;
        net->forEachCentrePoint(20.0f, [&](Vector3 dir, float level, float) {
            const float away = Vector3Distance(dir, n) * R;
            if (away < 300.0f) near.push_back({ away, { dir, level } });
        });
        std::sort(near.begin(), near.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        std::vector<Vector3> taken;
        for (const auto& q : near) {
            bool close = false;
            for (const Vector3& t : taken) close = close || Vector3Distance(t, q.second.first) * R < 45.0f;
            if (close || taken.size() >= 10) continue;
            taken.push_back(q.second.first);
            latLon(q.second.first, lat, lon);
            printf("devriver: probe-river %s %.0f m away at %.7f %.7f, level %.2f, water %.2f, ground %.2f\n", v.name.c_str(), q.first, lat, lon, q.second.second,
                   f.waterElevation(q.second.first, 0.0f), f.elevation(q.second.first, 0.0f));
        }
    }
    fflush(stdout);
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
    s.tags = { "scratch", "local" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WEATHER_FORCE", "0" }, { "RAYLIBGAME_LOAD_TIMEOUT_S", "20" } };
    s.args = { "--window", "1280", "720", "--native-window", "--no-hud", "--day" }; // --day pins the world sun; the planet is turned under it per view
    s.timeout = 1750.0;
    s.record = false;
    s.needsRender = true;
    s.step("cameras", 400.0, [](ScenarioCtx& c) {
        const char* path = std::getenv("RAYLIBGAME_DEVPATCH_VIEWS");
        if (!path || !path[0]) path = std::getenv("RAYLIBGAME_RIVER_SOLVE");
        if (!c.check("a views file is named", path && path[0])) return true;
        c.field->rivers();
        gViews = DevRiver::Load(path, c.field->radius);
        gAt = 0;
        gStart = -1.0;
        c.check("it has cameras", gViews && !gViews->views.empty());
        return true;
    });
    s.step("pick", 1200.0, [](ScenarioCtx& c) {
        const char* pick = std::getenv("RAYLIBGAME_DEVPATCH_PICK");
        if (gViews && pick && (pick[0] == '1' || pick[0] == '2')) Pick(c, *gViews);
        if (pick && pick[0] == '2') gViews.reset(); // cameras only, no pictures
        if (!gViews) return true;
        const char* probe = std::getenv("RAYLIBGAME_DEVPATCH_FALLS");
        if (probe && probe[0] == '1') { Probe(c, *gViews); gViews.reset(); return true; }
        const char* search = std::getenv("RAYLIBGAME_DEVPATCH_SEARCH");
        if (search && search[0]) { Search(c, *gViews, search); gViews.reset(); return true; }
        const char* only = std::getenv("RAYLIBGAME_DEVPATCH_CHECK");
        if (!CheckViews(c, *gViews) || (only && only[0] == '1')) gViews.reset(); // a failed camera: nothing is shot
        return true;
    });
    s.step("shoot", 1600.0, [](ScenarioCtx& c) {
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
        if (gStart < 0.0) { gStart = c.wall; gIdleSince = -1.0; } // wall-clock: streaming and the GPU settle in real time
        const double t = c.wall - gStart; // wall-clock: streaming and the GPU settle in real time
        if (!WorldIdle()) gIdleSince = -1.0;
        else if (gIdleSince < 0.0) gIdleSince = c.wall; // wall-clock: streaming and the GPU settle in real time
        const bool settled = t > 5.0 && gIdleSince >= 0.0 && c.wall - gIdleSince > 2.0; // wall-clock: streaming and the GPU settle in real time
        if (!settled && t < 240.0) return false;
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
