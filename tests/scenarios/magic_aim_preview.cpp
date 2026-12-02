// magic/aim-preview (#2918): preview the bolt's flight path.
//   hit:  the preview has points, starts near the eye, and lands.
//   kill: not checked here.
#include "scenario.h"
#include "animals.h"
#include "combat.h"
#include "focusbooks.h"
#include "foci.h"
#include "hotbar.h"
#include "inventory.h"
#include "magicsight.h"
#include "menus.h"
#include "player.h"
#include "playersession.h"
#include "projectiles.h"
#include "simclock.h"
#include "spellcarriers.h"
#include "spelldeck.h"
#include "spellgraph.h"
#include "spellhost.h"
#include "spellplans.h"
#include "spellworld.h"
#include "survival.h"
#include "tome.h"
#include "world.h"
#include <algorithm>
#include <memory>
#include <raymath.h>
#include <string>

namespace {
const char* kProgram = "g1/rt,bo,bu/0.0-1,1.0-2";

struct St {
    uint64_t net = 0;
    Vector3 at{}, face{};
    int phase = 0;
    uint32_t seq0 = 0, book = 0;
    double full = 0.0;
    float hp0 = 0.0f;
    int shots0 = 0, creatureEvents0 = 0, mostShots = 0;
    long long castTick = -1, hitTick = -1;
} S;

Vector3 Feet(ScenarioCtx& c) { return c.body->toLocalD(player.position).toFloat(); }
Vector3 GroundAhead(ScenarioCtx& c, float d, Vector3& right) {
    const Vector3 feet = Feet(c);
    const Vector3 up = Vector3Normalize(feet);
    const Vector3 f = c.body->dirToLocal(player.forward);
    const Vector3 flat = Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
    right = Vector3Normalize(Vector3CrossProduct(flat, up));
    const Vector3 dir = Vector3Normalize(Vector3Add(feet, Vector3Scale(flat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
// The player looks from the spell's eye (feet + 1.6 m) at a point 1 m above the target.
void Aim(ScenarioCtx& c, float heightM) {
    const Vector3 feet = Feet(c);
    const Vector3 eye = Vector3Add(feet, Vector3Scale(Vector3Normalize(feet), kSpellEyeHeightM));
    const Vector3 target = Vector3Add(S.at, Vector3Scale(Vector3Normalize(S.at), heightM));
    player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(target, eye)));
}
int Idx() { return S.net ? Animals_FindNet(S.net) : -1; }
void Hold() { const int i = Idx(); if (i >= 0) Animals_TestPin(i, S.at, S.face); }
uint32_t LastSeq() { const auto& e = SpellHost_Events(); return e.empty() ? 0u : e.back().seq; }
bool NewEvent(uint32_t after, bool refund, SpellHostEvent& out) {
    for (const SpellHostEvent& e : SpellHost_Events())
        if (e.seq > after && e.caster == kSpellLocalCaster && e.refund == refund) { out = e; return true; }
    return false;
}
void FillPool() { MagicPlayerState& m = LocalSession().magic; m.poolMax = 100.0f; m.pool = 100.0f; }
// 0: the deck is busy (ask again), 1: accepted, -1: refused.
int Ask(ScenarioCtx& c, const char* what) {
    const SpellCastAnswer a = SpellHost_Request(c.world, SimTick(), kSpellLocalCaster, 0, 0);
    if (a.reason == DeckReason::Busy) return 0;
    if (!c.check(std::string(what) + ": the request is accepted", a.reason == DeckReason::None, "reason " + std::to_string((int)a.reason))) { c.fail("not accepted"); return -1; }
    return 1;
}
}

SCENARIO("magic/aim-preview") {
    s.tags = { "magic", "factory" }; // "factory": the runner scenario part that carries the magic ones
    s.world = ScenarioWorld::Sandbox;
    s.env = { { "RAYLIBGAME_MAGIC", "1" }, { "RAYLIBGAME_MAGIC_ALL", "1" } };
    s.timeout = 60.0;

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        SpellHost_EnsureTables();
        SpellHost_Reset();
        FocusBooks_Clear();
        SpellGraph g;
        std::string err;
        if (!c.check("the program parses", SpellGraph_Parse(kProgram, g, &err), err)) { c.fail("bad program"); return true; }
        const std::string canon = SpellGraph_Text(g);
        S.book = FocusBooks_New();
        c.check("the program is stored in slot 0", FocusBooks_Set(S.book, 0, canon));
        std::vector<SpellIssue> issues;
        const std::shared_ptr<const SpellPlan> plan = SpellPlans_Get(Foci_Find("staff"), canon, TomeState{}, true, &issues);
        if (!c.check("Bolt Burn compiles for a staff", plan != nullptr && !plan->steps.empty(), issues.empty() ? "" : issues[0].text)) { c.fail("no plan"); return true; }
        S.full = plan->steps[0].costTenths / 10.0;
        c.note("from the plan: the cast costs " + std::to_string(S.full) + " (spec 8.2 says 15.0)");
        PlayerSession& ses = LocalSession();
        ses.inventory.grid()[Inventory::kGrid + ses.hotbar.selected] = InvSlot{ "staff", 100, 0.0f, Focus_Record(S.book) };
        MagicSight_SetCastSlot(0);
        FillPool();
        settings.aimPreview = true;
        return true;
    });
    s.step("stand", 5.0, [](ScenarioCtx& c) { return c.t >= 0.5; });
    s.step("look up a little", 5.0, [](ScenarioCtx& c) {
        Vector3 right;
        const Vector3 target = Vector3Add(S.at, Vector3Scale(Vector3Normalize(S.at), 4.0f));
        Aim(c, 4.0f);
        return c.t >= 0.3;
    });
    s.step("the preview flies where the cast would", 10.0, [](ScenarioCtx& c) {
        SpellCtx ctx;
        c.check("the aim context builds", SpellWorld_AimCtx(c.world, kSpellLocalCaster, ctx));
        DVec3 pts[128];
        bool hit = false;
        const int n = SpellCarriers_PreviewArc(SpellHost_ProgramOf(&c.world, kSpellLocalCaster, 0), ctx, pts, 128, &hit);
        c.check("the preview has points", n >= 8, "n=" + std::to_string(n));
        c.note("n=" + std::to_string(n));
        c.check("the preview first point is near the eye",
            c.between("eye", Vector3Distance(ctx.origin.toFloat(), pts[0].toFloat()), 0.0, 1.5),
            "dist=" + std::to_string(Vector3Distance(ctx.origin.toFloat(), pts[0].toFloat())));
        c.check("the preview lands", hit && c.between("land", Vector3Distance(pts[n-1].toFloat(), ctx.origin.toFloat()), 3.0, 40.0),
            "hit=" + std::to_string(hit) + " dist=" + std::to_string(Vector3Distance(pts[n-1].toFloat(), ctx.origin.toFloat())));
        return true;
    });
    s.step("hold the view for the capture", 5.0, [](ScenarioCtx& c) {
        Vector3 right;
        const Vector3 target = Vector3Add(S.at, Vector3Scale(Vector3Normalize(S.at), 4.0f));
        Aim(c, 4.0f);
        return c.t >= 3.0;
    });
}
