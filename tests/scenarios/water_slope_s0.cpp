// water/slope-s0 (#5854): under "S0 only", 0.5 m^3 poured on a natural slope of 10 to 20 degrees. It runs off; while it
// flows, every column over 1 cm deep is in the window's mesh; what stays follows the puddle rule (#6307) and the account
// closes. The window's mesh is rebuilt here from the published snapshot (as the pass does); that the pass put new meshes on
// screen meanwhile is checked from its counts.
#include "s0_pad_rig.h"
#include "s0_settle.h"
#include "s0surface.h"

namespace {

constexpr int64_t kPourUm = 500000; // 0.5 m^3 (1 um over a 1 m^2 column = 1 ml)
constexpr uint64_t kWho = 0x5854d002;
constexpr float kDownM = 20.0f; // the middle of the read area, downhill of the pour
constexpr int kHalfRead = 40;   // the columns read, m from that middle
constexpr double kRanOffS = 60.0;

struct State {
    Vector3 pour{}, down{}; // direction of the pour's point; the downhill tangent there
    s0pad::Water before{}, early{};
    s0settle::Still still;
    int64_t tick0 = -1, accepted = -1;
    long uploads = 0, tiles = 0;
    int looks = 0;
    Vector3 deepest{}; // body-local, over the deepest column when the flow was over
    bool pool = false; // that column held 20 mm or more: the settle waits there
    bool haveEarly = false;
} S;
s0pad::Pad P; // only dir: the read area's middle

Vector3 Along(const PlanetField& f, Vector3 from, Vector3 tangent, float m) {
    return Vector3Normalize(Vector3Add(Vector3Scale(from, f.radius), Vector3Scale(tangent, m)));
}

// Dry land with no inland water within 200 m where the ground falls 10 to 20 degrees over 16 m downhill of the point, each
// 2 m of it by 8 to 22 degrees, as near the start as there is.
bool FindSlope(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    const Vector3 home = c.spawnDirLocal();
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
    for (float r = 100.0f; r < 6000.0f; r += 25.0f)
        for (int k = 0; k < 64; ++k) {
            const float a = 2.0f * PI * k / 64.0f;
            const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Scale(Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a))), r / f.radius)));
            if (f.elevation(d) < 15.0f || f.inlandWaterNear(d, 200.0f)) continue;
            const s0terrain::Frame fr = s0terrain::FrameAt(d);
            const float ge = f.elevation(Along(f, d, fr.east, 4.0f)) - f.elevation(Along(f, d, fr.east, -4.0f));
            const float gn = f.elevation(Along(f, d, fr.north, 4.0f)) - f.elevation(Along(f, d, fr.north, -4.0f));
            if (ge == 0.0f && gn == 0.0f) continue;
            const Vector3 down = Vector3Normalize(Vector3Add(Vector3Scale(fr.east, -ge), Vector3Scale(fr.north, -gn)));
            const float fall = f.elevation(d) - f.elevation(Along(f, d, down, 16.0f));
            bool good = fall >= 16.0f * tanf(10.0f * DEG2RAD) && fall <= 16.0f * tanf(20.0f * DEG2RAD);
            for (float m = 0.0f; m < 16.0f && good; m += 2.0f) {
                const float step = f.elevation(Along(f, d, down, m)) - f.elevation(Along(f, d, down, m + 2.0f));
                good = step >= 2.0f * tanf(8.0f * DEG2RAD) && step <= 2.0f * tanf(22.0f * DEG2RAD);
            }
            if (!good) continue;
            S.pour = d;
            S.down = down;
            P.dir = Along(f, d, down, kDownM);
            P.found = true;
            c.note(TextFormat("slope: dir %.6f %.6f %.6f, %.1f m over the sea, %.1f degrees over 16 m", d.x, d.y, d.z, f.elevation(d),
                              atanf(fall / 16.0f) * RAD2DEG));
            return true;
        }
    return false;
}

Vector3 OnGround(ScenarioCtx& c, Vector3 dir, float over) { return Vector3Scale(dir, c.field->radius + c.field->elevation(dir) + over); }

void View(ScenarioCtx& c) {
    const Vector3 eye = Along(*c.field, S.pour, S.down, -8.0f), at = Along(*c.field, S.pour, S.down, 8.0f);
    c.camera(OnGround(c, eye, 10.0f), OnGround(c, at, 0.0f), S.pour);
}

// Every column of the read area over 1 cm deep in the published snapshot is drawn in the mesh built from that snapshot.
void CheckDrawn(ScenarioCtx& c, const char* when) {
    const s0world::View v = s0world::Active()->view();
    s0snap::Snapshot snap;
    s0surface::FillWindow(v, snap);
    const std::vector<uint8_t> covered = s0surface::Covered(v.loaded, snap.nx, snap.ny);
    static const std::vector<int64_t> none;
    const s0surface::Mesh mesh = s0surface::Build(snap, v.groundUm ? *v.groundUm : none, &covered);
    const float up = Vector3DotProduct(P.dir, v.anchor.up);
    const int ci = (int)(Vector3DotProduct(P.dir, v.anchor.east) / up * v.anchor.radius + 0.5f * (float)v.regionNx) - v.originX;
    const int cj = (int)(Vector3DotProduct(P.dir, v.anchor.north) / up * v.anchor.radius + 0.5f * (float)v.regionNy) - v.originY;
    int deep = 0, missing = 0;
    float fastest = 0.0f;
    for (int j = std::max(0, cj - kHalfRead); j <= std::min(snap.ny - 1, cj + kHalfRead); ++j)
        for (int i = std::max(0, ci - kHalfRead); i <= std::min(snap.nx - 1, ci + kHalfRead); ++i) {
            const s0snap::Column& col = snap.at(i, j);
            if (col.depthM <= s0surface::kShownFullM) continue;
            ++deep;
            missing += !mesh.drawn[(size_t)j * snap.nx + i];
        }
    const s0surface::WindowStats& st = s0surface::Window();
    c.note(TextFormat("%s: %d columns over 1 cm, %d of them not in the mesh; %ld meshes and %ld tiles put on screen since the pour",
                      when, deep, missing, st.uploads - S.uploads, st.tiles - S.tiles));
    c.check(std::string(when) + ": water over 1 cm deep on the slope", deep > 0, std::to_string(deep) + " columns");
    c.check(std::string(when) + ": every column over 1 cm deep is drawn", missing == 0, TextFormat("%d of %d not drawn", missing, deep));
    s0world::Cover cover;
    c.check(std::string(when) + ": S0's window is on screen with new meshes since the pour",
            s0world::CoverNow(*c.body, cover) && st.uploads > S.uploads && st.tiles > S.tiles,
            TextFormat("%ld meshes, %ld tiles", st.uploads - S.uploads, st.tiles - S.tiles));
}

// Water held by columns within 4 m of the pour, um; -1: a column there was not read.
int64_t NearPour(const s0pad::Water& w) {
    constexpr int n = 2 * kHalfRead + 1;
    if (!w.read) return -1;
    int64_t um = 0;
    const s0terrain::Frame fr = s0terrain::FrameAt(P.dir);
    // the pour's offset from the read area's middle, m east and north
    const float e = -kDownM * Vector3DotProduct(S.down, fr.east), no = -kDownM * Vector3DotProduct(S.down, fr.north);
    for (int k = 0; k < n * n; ++k) {
        const float dx = (float)(k % n - kHalfRead) - e, dy = (float)(k / n - kHalfRead) - no;
        if (dx * dx + dy * dy <= 16.0f) um += w.h[k];
    }
    return um;
}

} // namespace

SCENARIO("water/slope-s0") {
    s.tags = { "fluid", "water", "slow" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.needsRender = true;
    s.record = false;
    s.timeout = 1500.0;

    s.step("find a slope and stand over it", 180.0, [](ScenarioCtx& c) {
        c.waitingForWall("2 s of play and an idle world");
        if (c.T < 2.0 || !WorldIdle()) return false;
        S = State{};
        P = s0pad::Pad{};
        if (!c.check("a dry 10 to 20 degree slope within 6 km of the start", FindSlope(c))) { c.fail("no slope"); return true; }
        s0rig::Stand(c, S.pour);
        return true;
    });
    s.step("the window holds the slope, dry", 300.0, [](ScenarioCtx& c) {
        View(c);
        c.waitingForWall("an idle world and every column of the slope read");
        if (c.t < 8.0 || !WorldIdle() || !s0rig::WindowOver(*c.body, OnGround(c, S.pour, 0.5f))) return false;
        const s0pad::Water w = s0pad::Measure(P, 1, kHalfRead);
        if (!w.read) return false;
        c.check("the slope is dry before the pour", w.um == 0, TextFormat("%lld ml", (long long)w.um));
        return true;
    });
    s.step("pour 0.5 m^3 at the top", 1.0, [](ScenarioCtx& c) {
        View(c);
        S.before = s0pad::Measure(P, 1, kHalfRead);
        S.uploads = s0surface::Window().uploads;
        S.tiles = s0surface::Window().tiles;
        S.accepted = s0world::Pour(*c.body, OnGround(c, S.pour, 0.5f), kPourUm, kWho);
        c.check("the pour was taken whole", S.accepted == kPourUm, TextFormat("%lld ml", (long long)S.accepted));
        return true;
    });
    s.step("drawn while it flows, and it runs off", 600.0, [](ScenarioCtx& c) {
        View(c);
        const s0world::View v = s0world::Active()->view();
        if (!v.now) return false;
        if (S.tick0 < 0) { // the clock starts once the pour is in the account
            c.waitingFor("the pour in the simulation");
            const s0pad::Water w = s0pad::Measure(P, 1, kHalfRead);
            if (w.poured - S.before.poured >= kPourUm * 9 / 10) S.tick0 = w.tick;
            return false;
        }
        const double t = (double)(v.now->tick - S.tick0) * 0.025;
        c.waitingFor(TextFormat("water time %.0f of %.0f s", t, kRanOffS));
        if ((S.looks == 0 && t >= 4.0) || (S.looks == 1 && t >= 12.0)) {
            CheckDrawn(c, S.looks == 0 ? "first look" : "second look");
            c.shot(S.looks == 0 ? "1_flowing" : "2_flowing", 100.0);
            if (++S.looks == 2) s0world::SetSpeed(4); // a tick is 25 ms all the same
        }
        if (S.looks < 2 || t < kRanOffS) return false;
        const s0pad::Water w = s0pad::Measure(P, 1, kHalfRead);
        if (!c.check("every column of the slope answers", w.read, std::to_string(w.unread) + " unread")) return true;
        const int64_t near = NearPour(w);
        c.metric("held within 4 m of the pour after 60 s", (double)near * 1e-6, "m^3", false);
        c.check("the water ran off (under a fifth of the pour within 4 m of it)", near >= 0 && near < kPourUm / 5,
                TextFormat("%lld ml", (long long)near));
        constexpr int n = 2 * kHalfRead + 1;
        const int k = (int)(std::max_element(w.h.begin(), w.h.end()) - w.h.begin());
        S.pool = w.h[k] >= 20000;
        const float up = Vector3DotProduct(P.dir, v.anchor.up);
        const int i = (int)(Vector3DotProduct(P.dir, v.anchor.east) / up * v.anchor.radius + 0.5f * (float)v.regionNx) - kHalfRead + k % n;
        const int j = (int)(Vector3DotProduct(P.dir, v.anchor.north) / up * v.anchor.radius + 0.5f * (float)v.regionNy) - kHalfRead + k / n;
        const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(v.anchor.up, v.anchor.radius),
            Vector3Add(Vector3Scale(v.anchor.east, (float)i + 0.5f - 0.5f * (float)v.regionNx),
                       Vector3Scale(v.anchor.north, (float)j + 0.5f - 0.5f * (float)v.regionNy))));
        S.deepest = OnGround(c, d, 0.2f);
        c.note(TextFormat("at %.0f s: %.3f m^3 held, deepest %.1f mm, %d columns wet", t, (double)w.um * 1e-6,
                          (double)w.h[k] * 1e-3, w.wet));
        return true;
    });
    s.step("still, then 60 s of water time", 900.0, [](ScenarioCtx& c) {
        View(c);
        if (!S.haveEarly) {
            if (S.pool && !S.still(c, *c.body, S.deepest)) return false;
            const s0world::View v = s0world::Active()->view();
            if (!v.now || (double)(v.now->tick - S.tick0) * 0.025 < 240.0) return false; // the films have had time to stop
            S.early = s0pad::Measure(P, 1, kHalfRead);
            S.haveEarly = true;
            return false;
        }
        const s0world::View v = s0world::Active()->view();
        c.waitingFor("60 s of water time after the earlier sample");
        if (!v.now || (double)(v.now->tick - S.early.tick) * 0.025 < s0pad::kThinS) return false;
        const s0pad::Water w = s0pad::Measure(P, 1, kHalfRead);
        constexpr int n = 2 * kHalfRead + 1;
        int edge = 0;
        for (int k = 0; w.read && k < n * n; ++k)
            edge += w.h[k] > 0 && (k % n == 0 || k % n == n - 1 || k / n == 0 || k / n == n - 1);
        c.check("the water stayed inside the columns read", w.read && edge == 0, TextFormat("%d wet on their rim", edge));
        c.note(TextFormat("at the end: %.3f m^3 held, deepest %.1f mm, %d columns wet, %.3f m^3 dried", (double)w.um * 1e-6,
                          (double)w.maxUm * 1e-3, w.wet, (double)(w.dried - S.before.dried) * 1e-6));
        s0pad::CheckLeft(c, S.before, S.early, w);
        c.shot("3_left", 100.0);
        return true;
    });
}
