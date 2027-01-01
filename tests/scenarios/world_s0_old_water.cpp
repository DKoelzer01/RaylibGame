// world/s0-old-water (#4176): while S0's window covers the player's surroundings, the old water is not there too. With
// nothing drawing the window the old water is left as it is; once something does (s0world::SetDrawn) the old sim's water on
// generated-dry ground moves into the window to the unit, the old water over generated-wet columns stays in the old sim but
// is not drawn, and it is back when the window is dropped. A made-up source (the planet's is not wired up here).
// (#5964) The old sim's films evaporate, as in the game, so the drop is judged against a control: the same steps run twice,
// first keeping the window ("control"), then dropping it ("drop"), each from a fresh old sim (Fluid::Reset at the pour,
// which also restarts the evaporation clocks, so both dry at the same ticks).
#include "scenario.h"
#include "fluid.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <memory>
#include <string>

namespace {

constexpr int kRegion = 1024, kMid = kRegion / 2;
// How far the drop run's old-sim water may end from the control's, m^3. The two known runs (the drop on a GPU, -O3, job
// 1701; no drop in the sandbox, -O1, #5906) agree to the four decimals printed: 0.1562 over the lake, 0.5578 all held. 0.005
// is 3 % of the smaller one, about five times the 0.0009 the ledger dried over the drop, and far under the 0.9 m^3 that
// evaporation itself takes there, so a drop that moved water would show.
constexpr double kSameM3 = 0.005;

// The real ground (below it is the old sim's, so a made-up flat bed would leave old water on lower ground where it is),
// 5 m over the floor at the anchor, and a generated flat lake 20 x 20 columns round the anchor
struct OneLake : s0sites::ColumnSource {
    std::shared_ptr<const PlanetField> field;
    s0world::Anchor a;
    float floor = 0;
    OneLake(std::shared_ptr<const PlanetField> f, const s0world::Anchor& anchor, float floorRadius) : field(std::move(f)), a(anchor), floor(floorRadius) {}
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int x = cx * s0sites::kChunk + i - kMid, y = cy * s0sites::kChunk + j - kMid;
                const bool lake = y >= -10 && y < 10 && x >= -10 && x < 10;
                s0sites::Column c;
                const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(a.up, a.radius),
                                                              Vector3Add(Vector3Scale(a.east, x + 0.5f), Vector3Scale(a.north, y + 0.5f))));
                // kept inside the region's 16 layers
                const float ground = std::fmin(std::fmax(a.radius + field->elevation(d) - floor, 0.0f), 15.0f);
                c.bedUm = lake ? 2000000 : (int64_t)std::llround((double)ground * 1e6);
                c.depthUm = lake ? 2000000 : 0;
                out[j * s0sites::kChunk + i] = c;
            }
    }
};

struct State {
    s0world::Anchor anchor;
    float floor = 0;
    Vector3 lake{}, dry{}; // where old water is poured, on the real ground
    double dryM3 = 0, lakeM3 = 0, takenM3 = 0;
    int64_t windowUm = 0, copyUm = 0;
    bool atDrop = false;
    double beforeDropM3 = 0; // the old sim over the lake, just before the window goes
    Fluid::Ledger beforeDrop{};
    Image shown{}, again{};
} S;

// the control run's end, read by the drop run
struct End {
    bool ran = false;
    double lakeM3 = 0, allM3 = 0;
} gControl;

// body-local, x m east and y m north of the anchor, z m over the real ground there
Vector3 OnGround(ScenarioCtx& c, float x, float y, float z) {
    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(S.anchor.up, S.anchor.radius),
                                                  Vector3Add(Vector3Scale(S.anchor.east, x), Vector3Scale(S.anchor.north, y))));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + z);
}

void Look(ScenarioCtx& c) {
    c.camera(Vector3Add(S.lake, Vector3Add(Vector3Scale(S.anchor.up, 9.0f), Vector3Scale(S.anchor.north, -7.0f))), S.lake, S.anchor.up);
}

// mean difference of the middle third of two pictures, 0-255
double Changed(const Image& a, const Image& b) {
    double sum = 0;
    long n = 0;
    for (int y = a.height / 3; y < 2 * a.height / 3; y += 2)
        for (int x = a.width / 3; x < 2 * a.width / 3; x += 2, ++n) {
            const Color p = GetImageColor(a, x, y), q = GetImageColor(b, x, y);
            sum += (std::abs(p.r - q.r) + std::abs(p.g - q.g) + std::abs(p.b - q.b)) / 3.0;
        }
    return n ? sum / (double)n : 0.0;
}

// the player over the start, before a window is made
void AtStart(ScenarioCtx& c) {
    const Vector3 d = c.spawnDirLocal();
    const Vector3 up = Vector3Normalize(Vector3CrossProduct(d, { 0.0f, 0.0f, 1.0f }));
    const float ground = c.field->radius + c.field->elevation(d);
    c.camera(Vector3Scale(d, ground + 40.0f), Vector3Scale(d, ground), up);
}

// one run of the scenario's steps: the control keeps the window to the end, the other drops it
void Run(ScenarioDef& s, bool drop) {
    const std::string run = drop ? "drop: " : "control: ";
    s.step(run + "a source, nothing drawing it", 60.0, [](ScenarioCtx& c) {
        S = State{};
        s0world::SetDrawn(false);
        AtStart(c); // the window is made round the player: the same spot in both runs
        s0world::SetMaker([](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
            const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
            const float floor = a.radius + pf->elevation(a.up) - 5.0f;
            S.anchor = a;
            S.floor = floor;
            return [pf, a, floor](s0world::Region& r, std::string&) {
                r.source = std::make_shared<OneLake>(pf, a, floor);
                r.cfg.regionNx = r.cfg.regionNy = kRegion;
                r.cfg.layers = 16;
                r.floorRadius = floor;
                return true;
            };
        });
        return true;
    });
    s.step(run + "the window", 200.0, [](ScenarioCtx& c) {
        AtStart(c);
        const s0world::World* w = s0world::Active();
        return w && w->view().now && w->view().now->tick >= 40 && WorldIdle();
    });
    s.step(run + "old water poured", 10.0, [](ScenarioCtx& c) {
        Fluid::Reset(); // nothing left of the run before, and the same evaporation ticks from here
        S.lake = OnGround(c, 0.5f, 0.5f, 0.3f);
        S.dry = OnGround(c, 30.5f, 0.5f, 0.3f);
        Fluid::Pour(*c.body, S.lake, 3.0f);
        Fluid::Pour(*c.body, S.dry, 3.0f);
        Look(c);
        return true;
    });
    s.step(run + "nothing draws the window: the old water stays", 200.0, [drop](ScenarioCtx& c) {
        Look(c);
        if (c.t < 10.0) return false;
        S.dryM3 = Fluid::WaterAt(*c.body, S.dry, 8.0f);
        S.lakeM3 = Fluid::WaterAt(*c.body, S.lake, 8.0f);
        c.check("old water on the dry ground", S.dryM3 > 1.0, std::to_string(S.dryM3));
        c.check("old water over the lake", S.lakeM3 > 1.0, std::to_string(S.lakeM3));
        s0world::Cover cover;
        c.check("nothing is covered", !s0world::CoverNow(*c.body, cover));
        S.takenM3 = Fluid::GetLedger().taken;
        s0world::Wait();
        S.windowUm = s0world::Active()->site()->totalUm();
        S.copyUm = s0world::Active()->oldCopyUm();
        S.shown = LoadImageFromScreen();
        if (drop) c.shot("1_old_water", 100.0);
        return true;
    });
    s.step(run + "drawn: the window takes over", 200.0, [drop](ScenarioCtx& c) {
        Look(c);
        s0world::SetDrawn(true);
        if (c.t < 5.0) return false;
        s0world::Wait();
        const s0world::World& w = *s0world::Active();
        s0world::Cover cover;
        c.check("covered", s0world::CoverNow(*c.body, cover));
        const double dry = Fluid::WaterAt(*c.body, S.dry, 8.0f), lake = Fluid::WaterAt(*c.body, S.lake, 8.0f);
        const double moved = Fluid::GetLedger().taken - S.takenM3;
        const double got = (double)(w.site()->totalUm() - S.windowUm) * 1e-6;
        // (#6079, #6339) the lake runs over the lower ground east of it: old water on columns S0 already holds is removed, not added
        const double copy = (double)(w.oldCopyUm() - S.copyUm) * 1e-6;
        c.note(TextFormat("old sim: dry %.4f -> %.4f m^3, lake %.4f -> %.4f; taken from it %.6f m^3, the window gained %.6f, removed as S0's own %.6f",
                          S.dryM3, dry, S.lakeM3, lake, moved, got, copy));
        c.check("the old water on dry ground is gone", dry < 0.01, std::to_string(dry));
        c.check("it was moved", moved > 1.0, std::to_string(moved));
        c.check("the window gained the water on its dry columns", got > 1.0, std::to_string(got));
        c.near("gained and removed as S0's own add up to it (m^3)", got + copy, moved, 1e-4);
        c.check("the old sim keeps the water over the generated lake", lake > 1.0, std::to_string(lake));
        c.check("exact window mass", w.site()->massErrorUm() == 0, std::to_string(w.site()->massErrorUm()));
        S.again = LoadImageFromScreen();
        if (drop) c.shot("2_window_covers", 100.0);
        return true;
    });
    s.step(run + "not drawn twice, and back without the drawer", 60.0, [drop](ScenarioCtx& c) {
        Look(c);
        if (c.t < 1.0) return false;
        const double hidden = Changed(S.shown, S.again);
        s0world::SetDrawn(false);
        if (c.t < 2.0) return false; // a few frames without it
        const Image back = LoadImageFromScreen();
        const double left = Changed(S.shown, back);
        c.note(TextFormat("picture difference from the old water shown: hidden %.2f, shown again %.2f", hidden, left));
        c.check("the old surface is not drawn under the window", hidden > 3.0 && hidden > 2.0 * left, std::to_string(hidden));
        if (drop) c.shot("3_old_water_again", 100.0);
        UnloadImage(back);
        s0world::SetDrawn(true);
        return true;
    });
    s.step(run + (drop ? "the window dropped: the old water is back" : "the window kept"), 60.0, [drop](ScenarioCtx& c) {
        Look(c);
        if (c.t < 1.0) return false;
        s0world::Cover cover;
        if (!S.atDrop) {
            S.atDrop = true;
            c.check("covered again with a drawer", s0world::CoverNow(*c.body, cover));
            s0world::Wait();
            c.note(TextFormat("%s: window total %.6f m^3 (%+.6f since before the takeover)", drop ? "drop, just before the drop" : "control, at the same time",
                              (double)s0world::Active()->site()->totalUm() * 1e-6, (double)(s0world::Active()->site()->totalUm() - S.windowUm) * 1e-6));
            S.beforeDropM3 = Fluid::WaterAt(*c.body, S.lake, 8.0f);
            S.beforeDrop = Fluid::GetLedger();
            if (drop) s0world::SetMaker(nullptr); // the window goes; the drawer stays
        }
        if (c.t < 3.0) return false; // a few frames without it
        const double after = Fluid::WaterAt(*c.body, S.lake, 8.0f), all = Fluid::GetStats().volume;
        const Fluid::Ledger lg = Fluid::GetLedger();
        const double taken = lg.taken - S.beforeDrop.taken, poured = lg.poured - S.beforeDrop.poured, displaced = lg.displaced - S.beforeDrop.displaced;
        c.note(TextFormat("%s: old sim over the lake %.4f -> %.4f m^3, all held %.4f; ledger taken %+.4f, dried %+.4f, displaced %+.4f, poured %+.4f",
                          drop ? "drop" : "control", S.beforeDropM3, after, all, taken, lg.dried - S.beforeDrop.dried, displaced, poured));
        if (!drop) {
            gControl = { true, after, all };
            c.check("the control has water left to compare", after > 0.05 && all > 0.05, std::to_string(after));
        } else {
            c.check("nothing is covered", !s0world::CoverNow(*c.body, cover));
            c.note(s0world::Active() ? "after the drop: a window is still there" : "after the drop: no window, so no window total to read");
            const Image back = LoadImageFromScreen();
            const double left = Changed(S.shown, back), hidden = Changed(S.shown, S.again);
            c.note(TextFormat("after the drop, difference from the old water shown: %.2f", left));
            c.check("the old surface is drawn again", hidden > 2.0 * left, std::to_string(left));
            UnloadImage(back);
            c.check("no water taken, poured or displaced over the drop", taken == 0.0 && poured == 0.0 && displaced == 0.0,
                    TextFormat("%+.6f %+.6f %+.6f", taken, poured, displaced));
            c.check("over the lake as much old-sim water as the control", gControl.ran && std::fabs(after - gControl.lakeM3) <= kSameM3,
                    TextFormat("%.4f, control %.4f", after, gControl.lakeM3));
            c.check("in all as much old-sim water as the control", gControl.ran && std::fabs(all - gControl.allM3) <= kSameM3,
                    TextFormat("%.4f, control %.4f", all, gControl.allM3));
            c.shot("4_window_dropped", 100.0);
        }
        s0world::SetDrawn(false);
        UnloadImage(S.shown);
        UnloadImage(S.again);
        return true;
    });
}

} // namespace

SCENARIO("world/s0-old-water") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    // Not the shipped configuration: the flip makes S0 mean "S0 only", where the old sim takes no pour on this planet. _ONLY=0
    // keeps the old water beside S0, for the handover this scenario is about.
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WATER_S0_ONLY", "0" } };
    s.timeout = 900.0;
    s.record = false;
    s.needsRender = true; // it takes and compares pictures (#2130)
    gControl = {};
    Run(s, false);
    Run(s, true);
}
