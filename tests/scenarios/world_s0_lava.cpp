// world/s0-lava (#4176): lava meeting water that only S0 holds cools to rock, as lava meeting the old water does
// (fluid/lava-water). A made-up source (the planet's is not wired up here): a lake in S0's columns round the anchor, inside
// S0-only walls, none of it in the old sim. 0.3 m^3 of lava poured into the lake crusts; the same poured 30 m east, where
// S0 is dry, keeps its volume (the control). The crust takes no water from S0.
#include "scenario.h"
#include "fluid.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <memory>

namespace {

constexpr int kRegion = 1024, kMid = kRegion / 2;

// the floor is 5 m under the anchor's ground: a lake surface 2 m over it, in a bed 2 m under it
struct WalledLake : s0sites::ColumnSource {
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int x = cx * s0sites::kChunk + i - kMid, y = cy * s0sites::kChunk + j - kMid;
                const bool lake = y >= -10 && y < 10 && x >= -10 && x < 10;
                s0sites::Column c;
                c.bedUm = lake ? 3000000 : 10000000;
                c.depthUm = lake ? 4000000 : 0;
                out[j * s0sites::kChunk + i] = c;
            }
    }
};

struct State {
    s0world::Anchor anchor;
    Vector3 wet{}, dry{};
    int lava = -1;
    int64_t um = 0;
} S;

// body-local, x m east of the anchor, z m over the real ground there
Vector3 OnGround(ScenarioCtx& c, float x, float z) {
    const Vector3 d = Vector3Normalize(Vector3Add(Vector3Scale(S.anchor.up, S.anchor.radius), Vector3Scale(S.anchor.east, x)));
    return Vector3Scale(d, c.field->radius + c.field->elevation(d) + z);
}

void Look(ScenarioCtx& c) {
    c.camera(Vector3Add(S.wet, Vector3Add(Vector3Scale(S.anchor.up, 9.0f), Vector3Scale(S.anchor.north, -7.0f))), S.wet, S.anchor.up);
}

// the player over the start, before a window is made
void AtStart(ScenarioCtx& c) {
    const Vector3 d = c.spawnDirLocal();
    const Vector3 up = Vector3Normalize(Vector3CrossProduct(d, { 0.0f, 0.0f, 1.0f }));
    const float ground = c.field->radius + c.field->elevation(d);
    c.camera(Vector3Scale(d, ground + 40.0f), Vector3Scale(d, ground), up);
}

} // namespace

SCENARIO("world/s0-lava") {
    s.tags = { "world", "water", "fluid" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.env = { { "RAYLIBGAME_WATER_S0", "1" } };
    s.timeout = 400.0;
    s.record = false;
    s.step("a source", 60.0, [](ScenarioCtx& c) {
        S = State{};
        s0world::SetDrawn(false);
        AtStart(c);
        s0world::SetMaker([](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
            const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
            const float floor = a.radius + pf->elevation(a.up) - 5.0f;
            S.anchor = a;
            return [floor](s0world::Region& r, std::string&) {
                r.source = std::make_shared<WalledLake>();
                r.cfg.regionNx = r.cfg.regionNy = kRegion;
                r.cfg.layers = 16;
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
    s.step("pour lava in S0's lake, and on its dry ground", 10.0, [](ScenarioCtx& c) {
        Fluid::Reset();
        S.lava = Fluid::KindByName("lava");
        if (S.lava < 0) { c.fail("no lava fluid"); return true; }
        S.wet = OnGround(c, 0.5f, 0.3f);
        S.dry = OnGround(c, 30.5f, 0.3f);
        Look(c);
        s0spot::Sample sample;
        c.check("S0 has water at the first spot", s0world::Query(*c.body, S.wet, sample) && sample.underwater);
        c.check("and none at the second", !(s0world::Query(*c.body, S.dry, sample) && sample.underwater));
        c.check("the old sim has none", Fluid::FluidAt(*c.body, S.wet, 8.0f, 0) < 0.01f);
        s0world::Wait();
        S.um = s0world::Active()->site()->totalUm();
        Fluid::Pour(*c.body, S.wet, 0.3f, S.lava);
        Fluid::Pour(*c.body, S.dry, 0.3f, S.lava);
        return true;
    });
    s.step("let them cool", 100.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 12.0) return false;
        const float wet = Fluid::FluidAt(*c.body, S.wet, 12.0f, S.lava), dry = Fluid::FluidAt(*c.body, S.dry, 12.0f, S.lava);
        c.note(TextFormat("after 12 s, of 0.3 m^3 each: lava in S0's lake %.3f, on dry ground %.3f", wet, dry));
        c.lt("lava in S0's water cooled to rock (lava left, m^3)", wet, 0.24);
        c.near("lava on dry ground keeps its volume (m^3)", dry, 0.3, 0.02);
        s0world::Wait();
        const s0sites::Site* site = s0world::Active()->site();
        c.check("the crust took no water from S0", site->totalUm() == S.um, TextFormat("%lld, before %lld", (long long)site->totalUm(), (long long)S.um));
        c.check("exact window mass", site->massErrorUm() == 0, std::to_string(site->massErrorUm()));
        c.shot("1_crust", 100.0);
        s0world::SetMaker(nullptr);
        return true;
    });
}
