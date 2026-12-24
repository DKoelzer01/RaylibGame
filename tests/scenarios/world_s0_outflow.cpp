// world/s0-window-outflow (#6047): flood water at the edge of S0's window goes into the old water sim, and what runs back
// under the window comes into S0 again, with the sum over both sims kept. A made-up lake on the planet's real ground; the
// water is put into the window's east ring. Old-sim evaporation is its own ledger line, so the sum is judged by what was
// poured into and taken from the old sim.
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
constexpr double kSameM3 = 1e-4;

// the real ground, 5 m over the floor at the anchor, and a flat lake 20 x 20 columns round the anchor (a window with water)
struct EdgeLake : s0sites::ColumnSource {
    std::shared_ptr<const PlanetField> field;
    s0world::Anchor a;
    float floor = 0;
    EdgeLake(std::shared_ptr<const PlanetField> f, const s0world::Anchor& anchor, float floorRadius) : field(std::move(f)), a(anchor), floor(floorRadius) {}
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int x = cx * s0sites::kChunk + i - kMid, y = cy * s0sites::kChunk + j - kMid;
                const bool lake = y >= -10 && y < 10 && x >= -10 && x < 10;
                s0sites::Column c;
                const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(a.up, a.radius),
                                                              Vector3Add(Vector3Scale(a.east, x + 0.5f), Vector3Scale(a.north, y + 0.5f))));
                const float ground = std::fmin(std::fmax(a.radius + field->elevation(d) - floor, 0.0f), 15.0f);
                c.bedUm = lake ? 2000000 : (int64_t)std::llround((double)ground * 1e6);
                c.depthUm = lake ? 2000000 : 0;
                out[j * s0sites::kChunk + i] = c;
            }
    }
};

struct State {
    int64_t allUm = 0; // the window's water and what it evaporated, with the flood in
    Fluid::Ledger start{};
    float dropped = 0;
    s0world::Anchor anchor;
    Vector3 inward{}; // on the ground, three columns inside the ring the flood went out of
    bool ranBack = false;
    double takenBefore = 0;
} S;

void AtStart(ScenarioCtx& c, float over = 40.0f) {
    const Vector3 d = c.spawnDirLocal();
    const Vector3 up = Vector3Normalize(Vector3CrossProduct(d, { 0.0f, 0.0f, 1.0f }));
    const float ground = c.field->radius + c.field->elevation(d);
    c.camera(Vector3Scale(d, ground + over), Vector3Scale(d, ground), up);
}

struct Sum {
    double s0M3 = 0, heldM3 = 0, oldM3 = 0, handedM3 = 0;
    int64_t massErrorUm = 0;
    double Off() const { return s0M3 + heldM3 + oldM3 - (double)S.allUm * 1e-6; }
};
Sum Read() {
    s0world::Wait();
    Fluid::WaitIdle();
    const s0world::World& w = *s0world::Active();
    const Fluid::Ledger l = Fluid::GetLedger();
    Sum s;
    s.s0M3 = (double)(w.site()->totalUm() + w.site()->ledger().evaporated) * 1e-6;
    s.heldM3 = (double)w.heldUm() * 1e-6;
    s.oldM3 = (l.poured - S.start.poured) - (l.taken - S.start.taken);
    s.handedM3 = (double)w.site()->ledger().handed * 1e-6;
    s.massErrorUm = w.site()->massErrorUm();
    return s;
}
std::string Text(const Sum& s) {
    return TextFormat("S0 %.6f + on the way %.6f + old %.6f m^3 (handed %.6f), off %+.6f, S0 mass error %lld um", s.s0M3, s.heldM3, s.oldM3,
                      s.handedM3, s.Off(), (long long)s.massErrorUm);
}

} // namespace

SCENARIO("world/s0-window-outflow") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.timeout = 600.0;
    s.record = false;
    s.step("a source with the hand-off on", 60.0, [](ScenarioCtx& c) {
        S = State{};
        s0world::SetDrawn(false);
        AtStart(c);
        s0world::SetMaker([](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
            const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
            const float floor = a.radius + pf->elevation(a.up) - 5.0f;
            S.anchor = a;
            return [pf, a, floor](s0world::Region& r, std::string&) {
                r.source = std::make_shared<EdgeLake>(pf, a, floor);
                r.cfg.regionNx = r.cfg.regionNy = kRegion;
                r.cfg.layers = 16;
                r.cfg.handOff = true;
                r.floorRadius = floor;
                return true;
            };
        });
        return true;
    });
    s.step("the window", 200.0, [](ScenarioCtx& c) {
        AtStart(c);
        const s0world::World* w = s0world::Active();
        return w && w->view().now && w->view().now->tick >= 40 && WorldIdle();
    });
    s.step("a flood in the window's east ring", 10.0, [](ScenarioCtx& c) {
        AtStart(c);
        Fluid::Reset();
        S.start = Fluid::GetLedger();
        S.dropped = Fluid::PourDropped();
        const s0world::View v = s0world::Active()->view();
        const int i = v.originX + v.window - 1, j = v.originY + v.window / 2;
        const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(S.anchor.up, S.anchor.radius),
                                                      Vector3Add(Vector3Scale(S.anchor.east, i - 3 + 0.5f - kMid),
                                                                 Vector3Scale(S.anchor.north, j + 0.5f - kMid))));
        S.inward = Vector3Scale(d, c.field->radius + c.field->elevation(d) + 0.3f);
        s0world::ForSave([&](uint64_t, s0sites::Site& site) {
            int64_t put = 0;
            for (int y = j - 5; y < j + 5; ++y) put += site.pourUm(i, y, 1000000);
            c.check("poured into the ring", put == 10000000, std::to_string(put));
            S.allUm = site.totalUm() + site.ledger().evaporated;
        });
        return true;
    });
    s.step("it goes into the old water", 120.0, [](ScenarioCtx& c) {
        AtStart(c);
        if (c.t < 10.0) return false;
        const Sum s = Read();
        const bool ok = s.handedM3 > 1.0 && std::fabs(s.Off()) <= kSameM3 && s.heldM3 == 0.0;
        if (!ok && c.t < 90.0) return false;
        c.note(Text(s));
        c.check("water was handed to the old sim", s.handedM3 > 1.0, Text(s));
        c.check("the old sim has it", s.oldM3 > 1.0, Text(s));
        c.check("the sum over both sims is kept", std::fabs(s.Off()) <= kSameM3, Text(s));
        c.check("S0's ledger is exact", s.massErrorUm == 0, Text(s));
        c.check("the old sim dropped none", Fluid::PourDropped() == S.dropped);
        return true;
    });
    s.step("the window drawn: old water running back under it comes into S0 again", 120.0, [](ScenarioCtx& c) {
        AtStart(c, 6.0f); // within S0's height, so that the window covers the ground
        s0world::SetDrawn(true);
        if (c.t < 5.0) return false; // the newly covered columns are handed over first
        if (!S.ranBack) { // the ground here falls away from the window, so the run-back is made: 1 m^3 just inside the ring
            S.ranBack = true;
            Fluid::WaitIdle();
            S.takenBefore = Fluid::GetLedger().taken;
            Fluid::Pour(*c.body, S.inward, 1.0f);
            S.allUm += 1000000;
        }
        if (c.t < 15.0) return false;
        s0world::Cover cover;
        const Sum s = Read();
        const double back = Fluid::GetLedger().taken - S.takenBefore;
        const bool ok = back > 0.5 && std::fabs(s.Off()) <= kSameM3;
        if (!ok && c.t < 90.0) return false;
        c.note(Text(s) + TextFormat("; came back %.6f m^3", back));
        c.check("the window covers the ground", s0world::CoverNow(*c.body, cover));
        c.check("it came back", back > 0.5, std::to_string(back));
        c.check("the sum over both sims is kept", std::fabs(s.Off()) <= kSameM3, Text(s));
        c.check("S0's ledger is exact", s.massErrorUm == 0, Text(s));
        s0world::SetDrawn(false);
        return true;
    });
}
