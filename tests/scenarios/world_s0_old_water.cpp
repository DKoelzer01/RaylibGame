// world/s0-old-water (#4176): while S0's window covers the player's surroundings, the old water is not there too. With
// nothing drawing the window the old water is left as it is; once something does (s0world::SetDrawn) the old sim's water on
// generated-dry ground moves into the window to the unit, the old water over generated-wet columns stays in the old sim but
// is not drawn, and it is back when the window is dropped. A made-up source (the planet's is not wired up here).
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

// ground 5 m over the floor and a generated lake 20 x 20 columns round the anchor
struct OneLake : s0sites::ColumnSource {
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int x = cx * s0sites::kChunk + i - kMid, y = cy * s0sites::kChunk + j - kMid;
                const bool lake = y >= -10 && y < 10 && x >= -10 && x < 10;
                s0sites::Column c;
                c.bedUm = lake ? 2000000 : 5000000;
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
    int64_t windowUm = 0;
    double beforeDropM3 = 0; // the old sim over the lake, just before the window goes
    Fluid::Ledger beforeDrop{};
    Image shown{}, again{};
} S;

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

} // namespace

SCENARIO("world/s0-old-water") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.timeout = 900.0;
    s.record = false;
    s.step("a source, nothing drawing it", 60.0, [](ScenarioCtx& c) {
        S = State{};
        s0world::SetDrawn(false);
        s0world::SetMaker([](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
            const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
            const float floor = a.radius + pf->elevation(a.up) - 5.0f;
            S.anchor = a;
            S.floor = floor;
            return [floor](s0world::Region& r, std::string&) {
                r.source = std::make_shared<OneLake>();
                r.cfg.regionNx = r.cfg.regionNy = kRegion;
                r.cfg.layers = 16;
                r.floorRadius = floor;
                return true;
            };
        });
        return true;
    });
    s.step("the window", 200.0, [](ScenarioCtx& c) {
        const s0world::World* w = s0world::Active();
        return w && w->view().now && w->view().now->tick >= 40 && WorldIdle();
    });
    s.step("old water poured", 10.0, [](ScenarioCtx& c) {
        S.lake = OnGround(c, 0.5f, 0.5f, 0.3f);
        S.dry = OnGround(c, 30.5f, 0.5f, 0.3f);
        Fluid::Pour(*c.body, S.lake, 3.0f);
        Fluid::Pour(*c.body, S.dry, 3.0f);
        Look(c);
        return true;
    });
    s.step("nothing draws the window: the old water stays", 200.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 10.0) return false;
        S.dryM3 = Fluid::WaterAt(*c.body, S.dry, 8.0f);
        S.lakeM3 = Fluid::WaterAt(*c.body, S.lake, 8.0f);
        c.check("old water on the dry ground", S.dryM3 > 1.0, std::to_string(S.dryM3));
        c.check("old water over the lake", S.lakeM3 > 1.0, std::to_string(S.lakeM3));
        s0world::Cover cover;
        c.check("nothing is covered", !s0world::CoverNow(*c.body, cover));
        S.takenM3 = Fluid::GetLedger().taken;
        S.windowUm = s0world::Active()->site()->totalUm();
        S.shown = LoadImageFromScreen();
        c.shot("1_old_water", 100.0);
        return true;
    });
    s.step("drawn: the window takes over", 200.0, [](ScenarioCtx& c) {
        Look(c);
        s0world::SetDrawn(true);
        if (c.t < 5.0) return false;
        const s0world::World& w = *s0world::Active();
        s0world::Cover cover;
        c.check("covered", s0world::CoverNow(*c.body, cover));
        const double dry = Fluid::WaterAt(*c.body, S.dry, 8.0f), lake = Fluid::WaterAt(*c.body, S.lake, 8.0f);
        const double moved = Fluid::GetLedger().taken - S.takenM3;
        const double got = (double)(w.site()->totalUm() - S.windowUm) * 1e-6;
        c.note(TextFormat("old sim: dry %.4f -> %.4f m^3, lake %.4f -> %.4f; taken from it %.6f m^3, the window gained %.6f", S.dryM3, dry, S.lakeM3, lake, moved, got));
        c.check("the old water on dry ground is gone", dry < 0.01, std::to_string(dry));
        c.check("it was moved", moved > 1.0, std::to_string(moved));
        c.near("the window has exactly that (m^3)", got, moved, 1e-4);
        c.check("the old sim keeps the water over the generated lake", lake > 1.0, std::to_string(lake));
        c.check("exact window mass", w.site()->massErrorUm() == 0, std::to_string(w.site()->massErrorUm()));
        S.again = LoadImageFromScreen();
        c.shot("2_window_covers", 100.0);
        return true;
    });
    s.step("not drawn twice, and back without the drawer", 60.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 1.0) return false;
        const double hidden = Changed(S.shown, S.again);
        s0world::SetDrawn(false);
        if (c.t < 2.0) return false; // a few frames without it
        const Image back = LoadImageFromScreen();
        const double left = Changed(S.shown, back);
        c.note(TextFormat("picture difference from the old water shown: hidden %.2f, shown again %.2f", hidden, left));
        c.check("the old surface is not drawn under the window", hidden > 3.0 && hidden > 2.0 * left, std::to_string(hidden));
        c.shot("3_old_water_again", 100.0);
        UnloadImage(back);
        s0world::SetDrawn(true);
        return true;
    });
    s.step("the window dropped: the old water is back", 60.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 1.0) return false;
        s0world::Cover cover;
        if (s0world::Active()) {
            c.check("covered again with a drawer", s0world::CoverNow(*c.body, cover));
            S.beforeDropM3 = Fluid::WaterAt(*c.body, S.lake, 8.0f);
            S.beforeDrop = Fluid::GetLedger();
            if (!getenv("S0OW_NODROP")) s0world::SetMaker(nullptr); // the window goes; the drawer stays
        }
        static double next = 0;
        if (next > c.t + 1.0) next = 0;
        if (c.t >= next) {
            next = c.t + 0.5;
            c.note(TextFormat("series t %.2f: lake r8 %.4f, r24 %.4f, fluid held %.4f, dried %.4f, window %d", c.t, Fluid::WaterAt(*c.body, S.lake, 8.0f),
                              Fluid::WaterAt(*c.body, S.lake, 24.0f), Fluid::GetStats().volume, Fluid::GetLedger().dried, s0world::Active() ? 1 : 0));
        }
        if (c.t < 3.0) return false; // a few frames without it
        c.check("nothing is covered", !s0world::CoverNow(*c.body, cover));
        const Image back = LoadImageFromScreen();
        const double left = Changed(S.shown, back), hidden = Changed(S.shown, S.again);
        c.note(TextFormat("after the drop, difference from the old water shown: %.2f", left));
        c.check("the old surface is drawn again", hidden > 2.0 * left, std::to_string(left));
        const double after = Fluid::WaterAt(*c.body, S.lake, 8.0f);
        const Fluid::Ledger lg = Fluid::GetLedger();
        c.note(TextFormat("ledger over the drop: taken %+.4f, dried %+.4f, displaced %+.4f, poured %+.4f; fluid held %.4f m^3", lg.taken - S.beforeDrop.taken,
                          lg.dried - S.beforeDrop.dried, lg.displaced - S.beforeDrop.displaced, lg.poured - S.beforeDrop.poured, Fluid::GetStats().volume));
        c.note(TextFormat("old sim over the lake: %.4f m^3 before the drop, %.4f after", S.beforeDropM3, after));
        c.check("the drop leaves the old sim's water over the lake", S.beforeDropM3 > 0.5 && std::fabs(after - S.beforeDropM3) < 0.05 * S.beforeDropM3,
                std::to_string(after));
        c.shot("4_window_dropped", 100.0);
        s0world::SetDrawn(false);
        UnloadImage(back);
        UnloadImage(S.shown);
        UnloadImage(S.again);
        return true;
    });
}
