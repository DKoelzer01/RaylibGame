// world/s0-roof-pour (#6247): "S0 only", natural steep ground with a tunnel dug into it. Three pours with the held bucket
// (RMB): on an open slope beside it (in), on the ground on top of the tunnel (refused, the bucket stays full), and on the
// tunnel's floor inside its mouth (in). Then the cost of the pour call, World::Tip, at the three points (0 um: no water).
#include "scenario.h"
#include "gameui.h"
#include "hotbar.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "playersession.h"
#include "s0world.h"
#include "survival.h"
#include "terraintool.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <string>
#include <vector>

namespace {

constexpr uint64_t kRmb = 1ull << (int)Act::Secondary;
constexpr float kTunnelM = 3.0f; // the tunnel's radius: wide enough that all nine columns round a point over it are roofed
constexpr int kCalls = 2000;

struct Aim {
    Vector3 target{}, feet{}; // body-local
    Vector3 at{};             // where the bucket poured: 0.6 m over the hit
};
struct State {
    Vector3 mouth{}, uphill{}, across{}; // unit: the tunnel's mouth, into the hill, along it
    float h0 = 0, in = 0;                // the mouth's height over the radius; metres to where the hill covers the tunnel
    Aim slope, top, inside;
    bool found = false;
    int cell = -1, frames = 0, pressed = 0;
    int64_t edits = 0;
} D;

Vector3 Along(const PlanetField& f, Vector3 from, Vector3 out, float m) {
    return Vector3Normalize(Vector3Add(Vector3Scale(from, f.radius), Vector3Scale(out, m)));
}

// the slope at d, and the way up it
float Slope(const PlanetField& f, Vector3 d, Vector3& up) {
    const Vector3 a = Vector3Normalize(Vector3CrossProduct(d, fabsf(d.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
    const Vector3 b = Vector3CrossProduct(d, a);
    const float ga = (f.elevation(Along(f, d, a, 2.0f)) - f.elevation(Along(f, d, a, -2.0f))) / 4.0f;
    const float gb = (f.elevation(Along(f, d, b, 2.0f)) - f.elevation(Along(f, d, b, -2.0f))) / 4.0f;
    up = Vector3Normalize(Vector3Add(Vector3Scale(a, ga), Vector3Scale(b, gb)));
    return std::sqrt(ga * ga + gb * gb);
}

// Aim at the ground at dir from 1.5 m down the slope, in the air. The ground is the drawn one, which on a steep face is not
// just the field's elevation.
Aim OnGround(const Planetoid& body, const PlanetField& f, Vector3 dir, Vector3 uphill) {
    float h = f.radius + f.elevation(dir) + 8.0f;
    for (int k = 0; k < 200 && body.densityAt(Vector3Scale(dir, h)) < ISO_LEVEL; ++k) h -= 0.1f;
    Aim a;
    a.target = Vector3Scale(dir, h);
    a.feet = Vector3Add(a.target, Vector3Add(Vector3Scale(uphill, -1.5f), Vector3Scale(dir, 0.3f)));
    return a;
}

// Steep dry ground that covers a tunnel dug into it within 9 m, with steep open ground 16 m along the slope.
bool Find(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    const Vector3 home = c.spawnDirLocal();
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
    for (float r = 100.0f; r < 12000.0f; r += 40.0f)
        for (int k = 0; k < 64; ++k) {
            const float a = 2.0f * PI * (float)k / 64.0f;
            const Vector3 d = Along(f, home, Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a))), r);
            const float h0 = f.elevation(d);
            if (f.radius + h0 < f.seaLevelRadius() + 10.0f) continue;
            Vector3 up, up2;
            if (Slope(f, d, up) < 1.2f || f.inlandWaterNear(d, 100.0f)) continue;
            const Vector3 across = Vector3Normalize(Vector3CrossProduct(d, up));
            auto covered = [&](float s) {
                const Vector3 m = Along(f, d, up, s);
                return f.elevation(m) > h0 + 7.5f && f.elevation(Along(f, m, across, 3.0f)) > h0 + 6.5f &&
                       f.elevation(Along(f, m, across, -3.0f)) > h0 + 6.5f;
            };
            float in = 0.0f;
            for (float s = 3.0f; s <= 9.0f && in == 0.0f; s += 1.0f) {
                bool all = true;
                for (float t = s; t <= s + 5.0f; t += 1.0f) all = all && covered(t);
                if (all) in = s;
            }
            if (in == 0.0f) continue;
            const Vector3 side = Along(f, Along(f, d, up, in), across, 16.0f);
            if (Slope(f, side, up2) < 1.2f) continue;
            D.mouth = d;
            D.uphill = up;
            D.across = across;
            D.h0 = h0;
            D.in = in;
            D.slope = OnGround(*c.body, f, side, up2);
            const Vector3 over = Along(f, d, up, in + 1.0f);
            D.top = OnGround(*c.body, f, over, up);
            D.inside.target = Vector3Scale(over, f.radius + h0 + 2.8f - kTunnelM);
            D.inside.feet = Vector3Scale(Along(f, d, up, in - 2.0f), f.radius + h0 + 0.6f);
            c.note(TextFormat("slope %.0f deg at the mouth, %.0f deg beside it, %.0f m from the spawn; the hill covers the tunnel %.0f m in, "
                              "%.1f m over the floor there",
                              atanf(Slope(f, d, up2)) * RAD2DEG, atanf(Slope(f, side, up2)) * RAD2DEG, r, in, f.elevation(over) - h0 + 0.2f));
            return true;
        }
    return false;
}

void Stand(ScenarioCtx& c, const Aim& a) {
    player.flyMode = true;
    player.placeAt(c.world, *c.body, c.body->toWorld(a.feet));
}

// Every frame: the loading screen after the teleport puts the player down elsewhere.
void Look(ScenarioCtx& c, const Aim& a) {
    player.flyMode = true;
    player.position = c.world.renderOrigin + c.body->toWorld(a.feet);
    const Vector3 eye = Vector3Add(c.body->toLocalD(player.position).toFloat(), Vector3Scale(Vector3Normalize(a.feet), 1.6f));
    player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(a.target, eye)));
}

void Hold(const char* item) {
    PlayerSession& ses = LocalSession();
    ses.inventory.clear();
    ses.inventory.grid()[Inventory::kGrid + D.cell] = InvSlot{ item, 100, 0.0f };
    Hotbar_Press(D.cell, false);
}

// what buckets have put in so far; the mass account is checked on the way
int64_t Edits(ScenarioCtx& c, const std::string& when) {
    int64_t edits = 0, error = 0;
    s0world::ForSave([&](uint64_t, s0sites::Site& site) {
        edits += site.ledger().edits;
        error += std::abs(site.massErrorUm());
    });
    const int64_t held = s0world::Active()->heldUm();
    c.check(when + ": mass exact, nothing held", error == 0 && held == 0, "error " + std::to_string(error) + ", held " + std::to_string(held));
    return edits;
}

// Stand at the aim, wait for the window and the ground, one click of RMB with a full bucket.
void Pour(ScenarioDef& s, const std::string& what, Aim State::* which, bool goesIn) {
    s.step("go: " + what, 300.0, [which](ScenarioCtx& c) {
        if (!D.found) return true;
        if (c.t == 0.0 || D.frames == 0) { Stand(c, D.*which); D.frames = 1; }
        const Vector3 left = c.body->toLocalOf(player.position, c.world.renderOrigin), cam = c.body->toLocal(c.world.camera.position);
        if (D.frames % 1000 == 500)
            c.note(TextFormat("before the hold: the player %.2f m from its place, the camera %.2f m, dead %d, fly %d, nearest %d, spawns %d",
                              Vector3Distance(left, (D.*which).feet), Vector3Distance(cam, (D.*which).feet), (int)survival.dead,
                              (int)player.flyMode, (int)(player.nearest == c.body), (int)player.spawns));
        Look(c, D.*which);
        c.waitingForWall("the ground and the S0 window there");
        const bool window = s0world::Active() && !s0world::NoWindow(*c.body, (D.*which).target);
        if (D.frames % 4000 == 0 && s0world::Active()) {
            const s0world::View v = s0world::Active()->view();
            auto col = [&](Vector3 l, const char* name) {
                const float along = Vector3DotProduct(l, v.anchor.up);
                c.note(TextFormat("%s: no window %d, %.1f east %.1f north of the anchor, %.1f m from the centre", name,
                                  (int)s0world::NoWindow(*c.body, l), Vector3DotProduct(l, v.anchor.east) / along * v.anchor.radius,
                                  Vector3DotProduct(l, v.anchor.north) / along * v.anchor.radius, Vector3Length(l)));
            };
            c.note(TextFormat("view: has %d, origin %d %d, window %d of %d, %d layers over %.1f m", (int)(v.now != nullptr), v.originX, v.originY, v.window, v.regionNx, v.layers, v.floorRadius));
            col((D.*which).target, "target");
            col((D.*which).feet, "feet");
            col(c.body->toLocalOf(player.position, c.world.renderOrigin), "player");
        }
        if (D.frames++ % 4000 == 0)
            c.note(TextFormat("waiting at %.0f s: idle %d, window %d, the player %.2f m from its place", c.t, (int)WorldIdle(), (int)window,
                              Vector3Distance(c.body->toLocalD(player.position).toFloat(), (D.*which).feet)));
        if (c.t < 10.0 || !window || !WorldIdle()) return false;
        D.frames = 0;
        return true;
    });
    s.step(what, 60.0, [what, which, goesIn](ScenarioCtx& c) {
        if (!D.found) return true;
        Aim& a = D.*which;
        Look(c, a);
        c.waitingFor("the bucket (" + what + ")");
        ++D.frames;
        if (D.frames == 1) { D.pressed = 0; Hold("water_bucket"); D.edits = Edits(c, what + ", before"); return false; }
        Planetoid* body = nullptr;
        Vector3 local{}, normal{};
        const bool hit = TerrainTool_LastHit(body, local, normal);
        if (D.frames == 100 && !D.pressed) {
            const Vector3 eye = Vector3Add(c.body->toLocalD(player.position).toFloat(), Vector3Scale(Vector3Normalize(a.feet), 1.6f));
            const Vector3 cam = c.body->toLocal(c.world.camera.position);
            c.note(TextFormat("%s: no click yet: hit %d, eye %.2f m from the aim (the camera %.2f m), density there %.2f", what.c_str(), (int)hit,
                              Vector3Distance(eye, a.target), Vector3Distance(cam, a.target), c.body->densityAt(eye)));
        }
        if (!D.pressed) {
            if (D.frames < 40 || !hit) return false;
            c.check(what + ": the crosshair is on the aimed ground", Vector3Distance(local, a.target) < 2.0f,
                    TextFormat("%.2f m from it", Vector3Distance(local, a.target)));
            a.at = Vector3Add(local, Vector3Scale(Vector3Normalize(local), 0.6f));
            gFakeHeld |= kRmb;
            D.pressed = D.frames;
            return false;
        }
        if (D.frames == D.pressed + 3) gFakeHeld &= ~kRmb;
        if (D.frames < D.pressed + 60 || s0world::Active()->heldUm() != 0) return false;
        const Inventory& inv = LocalSession().inventory;
        const int64_t put = Edits(c, what + ", after") - D.edits;
        const std::string seen = "poured " + std::to_string(put) + " um, toast '" + TerrainTool_ToastText() + "'";
        if (goesIn) c.check(what + ": goes in", put == 1000000 && inv.count("bucket") == 1, seen);
        else c.check(what + ": refused, the bucket stays full",
                     put == 0 && inv.count("water_bucket") == 1 && TerrainTool_ToastText() == "No room to pour here", seen);
        D.frames = 0;
        return true;
    });
}

} // namespace

SCENARIO("world/s0-roof-pour") {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.args = { "--day" };
    s.timeout = 900.0;
    s.record = false;
    s.step("find the slope and dig", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        D = State{};
        D.found = Find(c);
        if (!c.check("a steep slope found", D.found)) return true;
        terrainTool.creative = false;
        gScenarioInput = true;
        for (int k = 0; k < 10 && D.cell < 0; ++k)
            if (LocalSession().inventory.grid()[Inventory::kGrid + k].empty()) D.cell = k;
        const PlanetField& f = *c.field;
        std::vector<TerrainEdit> cuts;
        for (float m = -1.0f; m <= D.in + 6.0f; m += 1.0f)
            cuts.push_back({ Vector3Scale(Along(f, D.mouth, D.uphill, m), f.radius + D.h0 + 2.8f), kTunnelM, -1.0f, true });
        ApplyTerrainEdits(*c.body, cuts.data(), (int)cuts.size(), EditCause::Test);
        return true;
    });
    Pour(s, "on the open slope", &State::slope, true);
    Pour(s, "on top of the tunnel", &State::top, false);
    Pour(s, "inside the tunnel's mouth", &State::inside, true);
    s.step("the pour call's cost", 120.0, [](ScenarioCtx& c) {
        if (!D.found) return true;
        const std::pair<const char*, const Aim*> aims[] = { { "slope", &D.slope }, { "top", &D.top }, { "inside", &D.inside } };
        std::vector<double> all;
        uint64_t who = 1000000;
        for (const auto& [name, a] : aims) {
            std::vector<double> us;
            int refused = 0;
            for (int k = 0; k < kCalls; ++k) {
                const auto t0 = std::chrono::steady_clock::now();
                const int64_t got = s0world::Tip(*c.body, a->at, 0, ++who);
                us.push_back(std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count());
                refused += got == 0;
            }
            all.insert(all.end(), us.begin(), us.end());
            std::sort(us.begin(), us.end());
            c.note(TextFormat("pour call, %s: %d calls (%d refused), p50 %.1f us, p99 %.1f us, max %.1f us", name, kCalls, refused,
                              us[us.size() / 2], us[us.size() * 99 / 100], us.back()));
        }
        std::sort(all.begin(), all.end());
        c.metric("pour call p99", all[all.size() * 99 / 100], "us", false);
        gScenarioInput = false;
        gFakeHeld &= ~kRmb;
        return true;
    });
}
