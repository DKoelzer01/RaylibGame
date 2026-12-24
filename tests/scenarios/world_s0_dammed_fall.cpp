// world/s0-dammed-fall (#6029): the S0 test spot with its water taken away every frame (a dammed river). The fall S0 holds
// plays nothing of the old one: no sheet (nor its foam disc), no spray or mist, no roar. The control drops the spot: all
// three are back. Counted on the fall nearest the box's middle (Waterfalls_Old).
#include "scenario.h"
#include "rivers.h"
#include "s0sound.h"
#include "s0spot.h"
#include "voxel.h"
#include "watercaves.h"
#include "waterfalls.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <string>

namespace {
RiverNetwork::Fall gFall;
bool gDropped = false;

// From downstream of the fall and over it: well within the spray's and the roar's range.
void Look(ScenarioCtx& c) {
    const Vector3 up = gFall.lip;
    const Vector3 lip = Vector3Scale(up, c.field->radius + gFall.top);
    const Vector3 down = Vector3Normalize(Vector3Subtract(gFall.down, Vector3Scale(up, Vector3DotProduct(gFall.down, up))));
    const Vector3 eye = Vector3Add(lip, Vector3Add(Vector3Scale(down, 30.0f), Vector3Scale(up, 8.0f)));
    c.camera(eye, Vector3Subtract(lip, Vector3Scale(up, 0.5f * gFall.drop)), up);
}

// (#6031) The river and flow sounds for a listener where Look puts the camera.
WaterCavesSounding Heard(ScenarioCtx& c) {
    const Vector3 up = gFall.lip;
    const Vector3 down = Vector3Normalize(Vector3Subtract(gFall.down, Vector3Scale(up, Vector3DotProduct(gFall.down, up))));
    const Vector3 eye = Vector3Add(Vector3Scale(up, c.field->radius + gFall.top + 8.0f), Vector3Scale(down, 30.0f));
    return WaterCaves_Scan(*c.body, *c.field, DVec3(eye));
}
}

SCENARIO("world/s0-dammed-fall") {
    s.tags = { "world", "water" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0_SPOT", "1" }, { "RAYLIBGAME_FALLS_DRAW", "1" } };
    s.timeout = 600.0;
    s.record = false;
    s.needsRender = true; // the sheets are counted as they are drawn
    s.step("the spot and its fall", 200.0, [](ScenarioCtx& c) {
        const s0spot::Spot* spot = s0spot::Active();
        if (!spot) return false;
        const Vector3 mid = spot->inputs().up;
        float best = -2.0f;
        for (const RiverNetwork::Fall& f : c.field->rivers()->waterfalls())
            if (const float d = Vector3DotProduct(f.lip, mid); d > best) { best = d; gFall = f; }
        const float away = Vector3Distance(gFall.lip, mid) * c.field->radius;
        gDropped = false;
        c.check("the fall's lip is in the box", away < 60.0f, std::to_string(away));
        return true;
    });
    s.step("flowing: S0's roar, no old sound", 90.0, [](ScenarioCtx& c) {
        Look(c);
        if (c.t < 80.0 && !(c.t > 3.0 && s0sound::Roaring())) return false;
        c.gt("S0 roars", s0sound::Roaring(), 0);
        c.eq("old fall sounds", Waterfalls_Old(gFall.lip, 5.0f).roars, 0);
        const WaterCavesSounding heard = Heard(c);
        c.eq("river sounds", heard.river, 0);
        c.eq("old flow sounds", heard.flow, 0);
        return true;
    });
    s.step("dammed: nothing of the old fall", 60.0, [](ScenarioCtx& c) {
        Look(c);
        const Vector3 lip = Vector3Scale(gFall.lip, c.field->radius + gFall.top);
        s0spot::Take(*c.body, lip, 1000.0f, 1'000'000'000'000LL); // the whole box's water, as far as it can be taken
        if (c.t < 3.0) return false;
        s0spot::Sample at;
        c.check("S0 is dry at the lip", s0spot::Query(*c.body, lip, at) && std::isnan(at.surfM), std::to_string(at.surfM));
        const WaterfallOld old = Waterfalls_Old(gFall.lip, 5.0f);
        c.eq("old sheets drawn", old.sheets, 0);
        c.eq("old spray and mist", old.sprays, 0);
        c.eq("old fall sounds", old.roars, 0);
        c.eq("S0 roars", s0sound::Roaring(), 0);
        const WaterCavesSounding heard = Heard(c);
        c.eq("river sounds", heard.river, 0);
        c.eq("old flow sounds", heard.flow, 0);
        return true;
    });
    s.step("control: without the spot the old fall plays", 30.0, [](ScenarioCtx& c) {
        Look(c);
        if (!gDropped) { s0spot::Reset(); gDropped = true; } // a new build takes some seconds
        const WaterfallOld old = Waterfalls_Old(gFall.lip, 5.0f);
        if (c.t < 3.0 && !(old.sheets && old.sprays && old.roars)) return false;
        c.gt("old sheets drawn", old.sheets, 0);
        c.gt("old spray and mist", old.sprays, 0);
        c.gt("old fall sounds", old.roars, 0);
        c.gt("river sounds", Heard(c).river, 0);
        return true;
    });
}
