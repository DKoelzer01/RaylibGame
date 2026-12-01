// visual/spell-windup (#2770): the wind-up ring and the cast flash. Seed 42 starts at night; the player stands at the start
// with a wand (the starter spell Cast -> Touch -> Burn, a 350 ms wind-up) and a hornhide pinned 2 m ahead, and casts at it
// four times. While a cast winds up, a ring of the spell's glyphs hangs before the hand, its glyphs lighting in turn (all 8
// by the end) and the ring's screen box brighter than with no cast; the Cast event starts the flash; half a second after
// the last flash no glyph is drawn.
#include "scenario.h"
#include "animals.h"
#include "hotbar.h"
#include "inventory.h"
#include "magicsight.h"
#include "player.h"
#include "playersession.h"
#include "simclock.h"
#include "spellfx.h"
#include "spellhost.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <string>

namespace {
struct St {
    uint64_t net = 0;
    Vector3 at{}, face{};
    int casts = 0, mostGlyphs = 0, flashes0 = 0;
    bool asked = false;
    uint32_t seq0 = 0;
    double lumIdle = 0.0, lumWind = 0.0;
} S;
constexpr int kCasts = 4;

void Hold() { const int i = S.net ? Animals_FindNet(S.net) : -1; if (i >= 0) Animals_TestPin(i, S.at, S.face); }
void FillPool() { MagicPlayerState& m = LocalSession().magic; m.poolMax = 100.0f; m.pool = 100.0f; }
uint32_t LastSeq() { const auto& e = SpellHost_Events(); return e.empty() ? 0u : e.back().seq; }
bool CastSince(uint32_t after) {
    for (const SpellHostEvent& e : SpellHost_Events())
        if (e.seq > after && e.caster == kSpellLocalCaster && !e.refund && e.outcome == SpellCastOutcome::Cast) return true;
    return false;
}
// Mean luminance over the screen box of the wind-up ring (spellfx.cpp DrawWindUp: 0.7 m ahead, 0.24 right, 0.2 down,
// rim 0.215 m).
double LumRingBox(ScenarioCtx& c) {
    const Camera3D& cam = c.world.camera;
    const Vector3 f = Vector3Normalize(Vector3Subtract(cam.target, cam.position));
    const Vector3 r = Vector3Normalize(Vector3CrossProduct(f, cam.up)), u = Vector3CrossProduct(r, f);
    const Vector3 ctr = Vector3Add(cam.position, Vector3Add(Vector3Scale(f, 0.7f), Vector3Add(Vector3Scale(r, 0.24f), Vector3Scale(u, -0.2f))));
    float x0 = 1e9f, y0 = 1e9f, x1 = -1e9f, y1 = -1e9f;
    for (int k = 0; k < 8; ++k) {
        const float t = 2.0f * PI * k / 8.0f;
        const Vector3 p = Vector3Add(ctr, Vector3Add(Vector3Scale(u, cosf(t) * 0.215f), Vector3Scale(r, sinf(t) * 0.215f)));
        const Vector2 s = GetWorldToScreen(p, cam);
        x0 = std::min(x0, s.x); y0 = std::min(y0, s.y); x1 = std::max(x1, s.x); y1 = std::max(y1, s.y);
    }
    Image im = LoadImageFromScreen();
    ImageFormat(&im, PIXELFORMAT_UNCOMPRESSED_R8G8B8A8);
    const Color* p = (const Color*)im.data;
    double sum = 0.0; int n = 0;
    for (int y = std::max(0, (int)y0); y < std::min(im.height, (int)y1); ++y)
        for (int x = std::max(0, (int)x0); x < std::min(im.width, (int)x1); ++x) { const Color k = p[y * im.width + x]; sum += 0.2126 * k.r + 0.7152 * k.g + 0.0722 * k.b; ++n; }
    UnloadImage(im);
    return n ? sum / n : 0.0;
}
}

SCENARIO("visual/spell-windup") {
    s.tags = { "visual", "magic", "planet" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_MAGIC", "1" } };
    s.timeout = 90.0;
    s.step("stand with a wand", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        SpellHost_EnsureTables();
        SpellHost_Reset();
        SpellFx_Clear();
        PlayerSession& ses = LocalSession();
        ses.inventory.grid()[Inventory::kGrid + ses.hotbar.selected] = InvSlot{ "wand", 100, 0.0f };
        MagicSight_SetCastSlot(0);
        FillPool();
        return true;
    });
    s.step("a hornhide 2 m ahead", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false; // (settled on the ground)
        const Vector3 feet = c.body->toLocalD(player.position).toFloat(), up = Vector3Normalize(feet);
        const Vector3 fl = c.body->dirToLocal(player.forward);
        const Vector3 flat = Vector3Normalize(Vector3Subtract(fl, Vector3Scale(up, Vector3DotProduct(fl, up))));
        const Vector3 dir = Vector3Normalize(Vector3Add(feet, Vector3Scale(flat, 2.0f)));
        S.at = Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
        S.face = Vector3Normalize(Vector3CrossProduct(flat, up));
        const int before = Animals_Count();
        Animals_Spawn(c.world, *c.body, "hornhide", S.at, 1, false, 0.01f);
        if (!c.check("a hornhide spawned", Animals_Count() > before)) { c.fail("no hornhide"); return true; }
        S.net = Animals_NetId(Animals_Count() - 1);
        Hold();
        return true;
    });
    s.step("no cast: no ring", 5.0, [](ScenarioCtx& c) {
        Hold();
        if (c.t < 0.5) return false;
        c.eq("no glyphs with no cast", SpellFx_GlyphsDrawn(), 0);
        S.lumIdle = LumRingBox(c);
        c.metric("ring box luminance, no cast", S.lumIdle, "/255", false);
        S.flashes0 = SpellFx_FlashesMade();
        return true;
    });
    s.step("cast four times", 30.0, [](ScenarioCtx& c) {
        Hold();
        float f = 0.0f;
        if (SpellHost_Winding(kSpellLocalCaster, SimTick(), f)) {
            S.mostGlyphs = std::max(S.mostGlyphs, SpellFx_GlyphsDrawn()); // (last frame's draw)
            if (f > 0.5f) S.lumWind = std::max(S.lumWind, LumRingBox(c));
        }
        if (S.asked && CastSince(S.seq0)) { S.asked = false; ++S.casts; }
        if (!S.asked && S.casts < kCasts) {
            const FocusDeck* d = SpellHost_Deck(kSpellLocalCaster);
            c.waitingFor("the deck to be ready");
            if (d && (d->winding || SimTick() <= d->readyTick)) return false;
            FillPool();
            S.seq0 = LastSeq();
            const SpellCastAnswer a = SpellHost_Request(c.world, SimTick(), kSpellLocalCaster, 0, S.net);
            S.asked = a.reason == DeckReason::None;
            return false;
        }
        c.waitingFor("four Cast events");
        if (S.casts < kCasts) return false;
        c.gt("glyphs drawn during the wind-ups (most in a frame)", S.mostGlyphs, 6.5);
        c.eq("a flash per cast", SpellFx_FlashesMade() - S.flashes0, kCasts);
        c.metric("ring box luminance, winding", S.lumWind, "/255", false);
        c.gt("the ring brightens its screen box", S.lumWind - S.lumIdle, 3.0);
        return true;
    });
    s.step("the ring is gone after the flash", 5.0, [](ScenarioCtx& c) {
        Hold();
        if (c.t < 0.5) return false;
        c.check("the flash is over", !SpellFx_Flashing());
        c.eq("no glyphs after the cast", SpellFx_GlyphsDrawn(), 0);
        return true;
    });
}
