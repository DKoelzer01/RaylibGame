// Capture only (#3822), not for merging: a naturally built precursor ruin site and its sentinels (seed 42, the site
// count forced on). The player is set down 60 m off so the world placement builds it, then six fixed views, one recorded
// frame each: run with --record NAME --record-on-cue --record-every 30 --frames 6.
#include "scenario.h"
#include "animals.h"
#include "player.h"
#include "plots.h"
#include "structures.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
constexpr long kHold = 30; // sim frames per view (= --record-every)
constexpr int kViews = 6;
Vector3 site{};
std::string siteSet;
double setAt = -1.0, readyAt = -1.0;
long cueFrame = -1;

void View(ScenarioCtx& c, int i) {
    const Vector3 up = Vector3Normalize(site);
    const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(up, Vector3{ 0, 1, 0 }));
    const Vector3 t2 = Vector3CrossProduct(t1, up);
    const Vector3 side = i < 3 ? t1 : t2;
    const float out[3] = { 12.0f, 20.0f, 36.0f }, high[3] = { 9.0f, 14.0f, 22.0f };
    const int k = i % 3;
    const Vector3 d = Vector3Normalize(Vector3Add(site, Vector3Scale(side, out[k])));
    const float ground = fmaxf(Vector3Length(site), c.field->radius + c.field->elevation(d)); // (never under a rise)
    c.camera(Vector3Scale(d, ground + high[k]), Vector3Add(site, Vector3Scale(up, 1.0f)), up);
}

int Sentinels() {
    int n = 0;
    for (int i = 0; i < Animals_Count(); ++i) n += Animals_SpeciesOf(i).first == "ruin_sentinel";
    return n;
}
}

SCENARIO("capture/precursorguards") {
    s.tags = { "capture" };
    s.world = ScenarioWorld::Planet;
    s.args = { "--day" };
    s.timeout = 600.0;
    s.record = false; // (the capture job's own --record)
    s.needsRender = true;
    s.step("pick the nearest precursor site", 60.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play");
        if (c.T < 1.0 || !player.nearest) return false;
        const Vector3 me = c.body->toLocalD(player.position).toFloat();
        if (!Structures_CapturePrecursor(*c.body, me, site, siteSet)) { c.fail("no precursor site"); return true; }
        c.note(TextFormat("%s %.0f m off", siteSet.c_str(), Vector3Distance(site, me)));
        return true;
    });
    s.step("walk up to it and let it build", 400.0, [](ScenarioCtx& c) {
        if (setAt < 0.0) {
            const Vector3 p = Vector3Normalize(site);
            const Vector3 t1 = Vector3Normalize(Vector3CrossProduct(p, Vector3{ 0, 1, 0 }));
            const Vector3 d = Vector3Normalize(Vector3Add(p, Vector3Scale(t1, 60.0f / c.field->radius)));
            player.flyMode = false;
            player.placeAt(c.world, *c.body, c.body->toWorld(Vector3Scale(d, c.field->radius + c.field->elevation(d) + 1.0f)));
            setAt = c.T;
            return false;
        }
        c.waitingFor(TextFormat("the site built (%d jobs pending; last skip: %s)", Structures_JobsPending(), Structures_LastSkip()));
        if (!(c.body->plots && c.body->plots->plotFor(site, 25.0f, false)) || Structures_JobsPending() > 0) return false;
        c.note(TextFormat("built; %d ruin sentinels", Sentinels()));
        c.check("the site has its sentinels", Sentinels() >= 2, TextFormat("%d", Sentinels()));
        return true;
    });
    s.step("six views, one recorded frame each", 200.0, [](ScenarioCtx& c) {
        if (cueFrame < 0) {
            View(c, 0);
            if (readyAt < 0.0 || !WorldIdle()) { readyAt = c.T; c.waitingFor("the view to settle"); return false; }
            if (c.T - readyAt < 3.0) return false;
            cueFrame = c.frame;
            c.cue();
            return false;
        }
        const long n = c.frame - cueFrame;
        const int i = (int)((n + kHold / 2) / kHold); // view i around recorded frame i (rendered i * kHold)
        if (i >= kViews) {
            if (n < kViews * kHold) return false;
            c.note(TextFormat("sentinels at the end: %d", Sentinels()));
            c.check("six views taken", true);
            return true;
        }
        View(c, i);
        return false;
    });
}
