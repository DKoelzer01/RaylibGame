// world/s0-world (#4176 slice 10): with RAYLIBGAME_WATER_S0=1 and a water source (a made-up one: the planet's is not
// written yet), the game loop builds the window round the player, steps it, the game's own queries and the factory's
// take and pour answer from it, and it follows the player. Field queries and the sim only.
#include "scenario.h"
#include "factorywater.h"
#include "player.h"
#include "s0world.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <memory>
#include <string>

namespace {

constexpr int kRegion = 1024, kMid = kRegion / 2;

// ground 5 m over the floor, a lake with 2 m of water 20 x 20 columns round the anchor and another 160 m east of it
struct Lakes : s0sites::ColumnSource {
    void chunk(int cx, int cy, s0sites::Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) {
                const int x = cx * s0sites::kChunk + i - kMid, y = cy * s0sites::kChunk + j - kMid;
                const bool lake = y >= -10 && y < 10 && ((x >= -10 && x < 10) || (x >= 150 && x < 170));
                s0sites::Column c;
                c.bedUm = lake ? 2000000 : 5000000;
                c.depthUm = lake ? 2000000 : 0;
                out[j * s0sites::kChunk + i] = c;
            }
    }
};

s0world::Anchor gAnchor;
float gFloor = 0;
int64_t gHad = 0; // the window's water before the pump
int64_t gSavedUm = 0, gSavedColumnUm = 0; // at the save: the window's, and one stored column of the first lake

// body-local, x m east and y m north of the anchor, z m over the region's floor
Vector3 At(float x, float y, float z) {
    const Vector3 d = Vector3Add(Vector3Scale(gAnchor.up, gAnchor.radius),
                                 Vector3Add(Vector3Scale(gAnchor.east, x), Vector3Scale(gAnchor.north, y)));
    return Vector3Scale(Vector3Normalize(d), gFloor + z);
}

} // namespace

SCENARIO("world/s0-world") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    // Not the shipped configuration: the flip makes S0 mean "S0 only", where a take past the window is booked against the
    // generated water. _ONLY=0 keeps "far away the old water decides"; the other checks run in it too.
    s.env = { { "RAYLIBGAME_WATER_S0", "1" }, { "RAYLIBGAME_WATER_S0_ONLY", "0" } };
    s.timeout = 600.0;
    s.record = false;
    s.step("a source", 10.0, [](ScenarioCtx& c) {
        gFloor = 0;
        s0world::SetMaker([](const Planetoid& body, const s0world::Anchor& a) -> s0world::Job {
            const auto pf = std::dynamic_pointer_cast<const PlanetField>(body.field);
            const float floor = a.radius + pf->elevation(a.up) - 5.0f;
            gAnchor = a;
            gFloor = floor;
            return [floor](s0world::Region& r, std::string&) {
                r.source = std::make_shared<Lakes>();
                r.cfg.regionNx = r.cfg.regionNy = kRegion;
                r.cfg.layers = 16;
                r.floorRadius = floor;
                return true;
            };
        });
        return true;
    });
    s.step("5 s of S0 round the player", 200.0, [](ScenarioCtx& c) {
        const s0world::World* w = s0world::Active();
        return w && w->view().now && w->view().now->tick >= 200;
    });
    s.step("the game's water", 60.0, [](ScenarioCtx& c) {
        s0world::Wait();
        const s0world::World& w = *s0world::Active();
        auto render = [&](Vector3 local) { return c.body->toWorld(local); };
        c.check("underwater in the lake", IsUnderwater(c.world, render(At(0.5f, 0.5f, 3.0f))));
        c.check("not over it", !IsUnderwater(c.world, render(At(0.5f, 0.5f, 4.5f))));
        c.check("a still lake has no current", Vector3Length(RiverCurrent(c.body, render(At(0.5f, 0.5f, 3.0f)))) < 0.01f);
        const int64_t want = 3 * factorywater::kUmPerM3;
        gHad = w.site()->totalUm();
        c.check("a pump's first call asks", factorywater::Take(*c.body, At(0.5f, 0.5f, 4.5f), 2.5f, want, 7) == 0);
        return true;
    });
    // one step late: the game's own frames step the window between these calls
    s.step("the pump collects", 60.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        s0world::Wait();
        const s0world::World& w = *s0world::Active();
        const int64_t want = 3 * factorywater::kUmPerM3;
        const Vector3 intake = At(0.5f, 0.5f, 4.5f);
        const int64_t got = factorywater::Take(*c.body, intake, 2.5f, want, 7);
        c.check("it has 3 m^3", got == want, std::to_string(got));
        c.check("they are gone from the window", w.site()->totalUm() + w.heldUm() == gHad - got);
        const int64_t put = factorywater::Pour(*c.body, intake, got, 8);
        c.check("they are accepted back", put == got, std::to_string(put));
        return true;
    });
    s.step("the pour is in", 60.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        s0world::Wait();
        const s0world::World& w = *s0world::Active();
        c.check("the window and the buffers have it all", w.site()->totalUm() + w.heldUm() == gHad);
        c.check("far away the old water decides", factorywater::Take(*c.body, At(400.0f, 0.5f, 4.5f), 2.5f, 1, 7) == factorywater::kNotS0);
        c.check("exact mass", w.site()->massErrorUm() == 0, std::to_string(w.site()->massErrorUm()));
        player.placeAt(c.world, *c.body, c.body->toWorld(At(160.5f, 0.5f, 7.0f)));
        return true;
    });
    s.step("the window follows", 200.0, [](ScenarioCtx& c) {
        s0world::Wait();
        const s0world::World& w = *s0world::Active();
        s0spot::Sample smp;
        return w.site()->moves() > 0 && w.Query(*c.body, At(160.5f, 0.5f, 3.0f), smp);
    });
    s.step("the second lake", 60.0, [](ScenarioCtx& c) {
        s0world::Wait();
        const s0world::World& w = *s0world::Active();
        c.check("underwater there", IsUnderwater(c.world, c.body->toWorld(At(160.5f, 0.5f, 3.0f))));
        c.check("one region", w.regions() == 1, std::to_string(w.regions()));
        c.check("exact mass", w.site()->massErrorUm() == 0, std::to_string(w.site()->massErrorUm()));
        c.metric("window build (ms)", w.site()->lastBuildMs(), "ms");
        c.metric("window swap (ms)", w.site()->lastSwapMs(), "ms");
        // held: the pump's next request (its collect call asked again) goes back into the window at a save
        const int64_t before = w.site()->totalUm() + w.heldUm();
        factorywater::Pour(*c.body, At(160.5f, 0.5f, 4.5f), 2 * factorywater::kUmPerM3, 8); // still queued at the save
        c.check("the save", SaveWorld(c.world));
        gSavedUm = before + 2 * factorywater::kUmPerM3;
        gSavedColumnUm = w.site()->waterUm(kMid, kMid); // the pump's: outside the window, so no tick moves it
        c.check("the pour is in the save", w.site()->totalUm() == gSavedUm);
        c.check("the load", LoadWorldSave(c.world), LastLoadError());
        return true;
    });
    // (#5739) through the sidecar: the game's own save and load
    s.step("the water after the load", 200.0, [](ScenarioCtx& c) {
        const s0world::World* a = s0world::Active();
        if (!a || !a->view().now) return false;
        s0world::Wait();
        const s0world::World& w = *a;
        c.check("the same water", w.site()->totalUm() == gSavedUm, std::to_string(w.site()->totalUm() - gSavedUm));
        const int64_t column = w.site()->waterUm(kMid, kMid);
        c.check("in the same column", column == gSavedColumnUm, std::to_string(column - gSavedColumnUm));
        c.check("exact mass after the load", w.site()->massErrorUm() == 0, std::to_string(w.site()->massErrorUm()));
        s0world::SetMaker(nullptr);
        return true;
    });
}
