// world/s0-dry-pour (#6205): "S0 only", on dry land with no water near: three buckets poured into a dug pit and one scooped
// back, all through the held bucket (RMB); the sites' ledgers hold exactly what the bucket did. Then a refused pour (the
// window's answer stood in for): the bucket stays full and says so.
#include "scenario.h"
#include "factorywater.h"
#include "gameui.h"
#include "hotbar.h"
#include "inventory.h"
#include "player.h"
#include "playerinput.h"
#include "playersession.h"
#include "s0world.h"
#include "terraintool.h"
#include "voxel.h"
#include "world.h"
#include "worldtypes.h"
#include <raymath.h>
#include <cmath>
#include <string>

namespace {

constexpr uint64_t kRmb = 1ull << (int)Act::Secondary;
struct State {
    Vector3 pit{}, up{}, side{}; // body-local: the dry ground in the pit's middle
    bool found = false;
    int cell = -1, frames = 0;
} D;

Vector3 At(float along, float high) { return Vector3Add(D.pit, Vector3Add(Vector3Scale(D.side, along), Vector3Scale(D.up, high))); }

// Ground well over the sea with no inland water within 200 m, as near the start as there is.
bool Find(ScenarioCtx& c) {
    const PlanetField& f = *c.field;
    const Vector3 home = c.spawnDirLocal();
    const Vector3 ax = Vector3Normalize(Vector3CrossProduct(home, { 0, 1, 0 })), ay = Vector3CrossProduct(ax, home);
    for (float r = 100.0f; r < 6000.0f; r += 50.0f)
        for (int k = 0; k < 32; ++k) {
            const float a = 2.0f * PI * k / 32.0f;
            const Vector3 d = Vector3Normalize(Vector3Add(home, Vector3Scale(Vector3Add(Vector3Scale(ax, cosf(a)), Vector3Scale(ay, sinf(a))), r / f.radius)));
            const float ground = f.radius + f.elevation(d);
            if (ground < f.seaLevelRadius() + 10.0f || f.inlandWaterNear(d, 200.0f)) continue;
            D.pit = Vector3Scale(d, ground);
            D.up = d;
            D.side = Vector3Normalize(Vector3CrossProduct(d, fabsf(d.y) < 0.9f ? Vector3{ 0, 1, 0 } : Vector3{ 1, 0, 0 }));
            return true;
        }
    return false;
}

// Stand 2.6 m from the pit's middle, looking down at its bottom.
void Look(ScenarioCtx& c) {
    const Vector3 eye = Vector3Add(c.body->toLocalD(player.position).toFloat(), Vector3Scale(D.up, 1.6f));
    player.forward = c.body->dirToWorld(Vector3Normalize(Vector3Subtract(At(0.0f, -1.8f), eye)));
}

void Hold(const char* item) {
    PlayerSession& ses = LocalSession();
    ses.inventory.clear();
    ses.inventory.grid()[Inventory::kGrid + D.cell] = InvSlot{ item, 100, 0.0f }; // centi: one item
    Hotbar_Press(D.cell, false);
}

// One click of RMB with `item` in hand; passes when the bucket has become `then` (or, unchanged, after a second).
void Click(ScenarioDef& s, const std::string& what, const char* item, const char* then) {
    s.step(what, 60.0, [what, item, then](ScenarioCtx& c) {
        if (!D.found) return true;
        Look(c);
        c.waitingFor("the bucket (" + what + ")");
        ++D.frames;
        if (D.frames == 1) { Hold(item); return false; }
        Planetoid* body = nullptr;
        Vector3 local{}, normal{};
        if (D.frames < 40 || !TerrainTool_LastHit(body, local, normal)) return false;
        if (D.frames == 40) { gFakeHeld |= kRmb; return false; }
        if (D.frames == 43) gFakeHeld &= ~kRmb;
        if (D.frames < 100 || s0world::Active()->heldUm() != 0) return false;
        c.check(what, LocalSession().inventory.count(then) == 1, TerrainTool_ToastText());
        D.frames = 0;
        return true;
    });
}

void CheckTotal(ScenarioCtx& c, int64_t net) {
    int64_t edits = 0, water = 0, evaporated = 0, error = 0;
    s0world::ForSave([&](uint64_t, s0sites::Site& site) {
        edits += site.ledger().edits;
        water += site.totalUm();
        evaporated += site.ledger().evaporated;
        error += std::abs(site.massErrorUm());
    });
    const int64_t held = s0world::Active()->heldUm();
    c.check("exact total", edits == net && water + evaporated == net && held == 0 && error == 0,
            "water " + std::to_string(water) + " + evaporated " + std::to_string(evaporated) + ", poured " + std::to_string(edits) +
                " of " + std::to_string(net) + ", held " + std::to_string(held) + ", error " + std::to_string(error));
}

// The window's answer for a pour it refuses (World::Tip and World::Pour: above its layers, under its floor)
int64_t RefusedTip(const Planetoid&, Vector3) { return factorywater::kNotS0; }
int64_t RefusedPour(const Planetoid&, Vector3, int64_t, uint64_t) { return factorywater::kNotS0; }
const factorywater::S0Side kRefused = { nullptr, RefusedPour, nullptr, RefusedTip, RefusedTip };

} // namespace

SCENARIO("world/s0-dry-pour") {
    s.tags = { "world", "water", "local" };
    s.world = ScenarioWorld::Planet;
    s.env = { { "RAYLIBGAME_WATER_S0_ONLY", "1" } };
    s.args = { "--day" };
    s.timeout = 600.0;
    s.record = false;
    s.step("stand on dry land", 120.0, [](ScenarioCtx& c) {
        c.waitingFor("an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        D = State{};
        D.found = Find(c);
        if (!c.check("dry land found", D.found)) return true;
        player.flyMode = false;
        terrainTool.creative = false;
        gScenarioInput = true;
        for (int k = 0; k < 10 && D.cell < 0; ++k)
            if (LocalSession().inventory.grid()[Inventory::kGrid + k].empty()) D.cell = k;
        player.placeAt(c.world, *c.body, c.body->toWorld(At(2.6f, 1.5f)));
        return true;
    });
    s.step("the window is in, and dry", 300.0, [](ScenarioCtx& c) {
        if (!D.found) return true;
        c.waitingForWall("the S0 window round the player");
        const s0world::World* w = s0world::Active();
        if (!w || s0world::NoWindow(*c.body, At(0.0f, 0.5f)) || !player.grounded) return false;
        s0world::Cover cover;
        c.check("nothing answers there before a pour", !w->Covering(*c.body, cover));
        TerrainEdit cut{ D.pit, 2.0f, -1.0f, true }; // a 2 m bowl
        ApplyTerrainEdits(*c.body, &cut, 1, EditCause::Test);
        return true;
    });
    s.step("the pit is dug", 60.0, [](ScenarioCtx& c) {
        if (!D.found) return true;
        Look(c);
        c.waitingFor("the pit built");
        return c.t > 3.0 && WorldIdle();
    });
    for (int k = 1; k <= 3; ++k) Click(s, "bucket " + std::to_string(k) + " pours", "water_bucket", "bucket");
    s.step("the water lies in the pit", 30.0, [](ScenarioCtx& c) {
        if (!D.found) return true;
        Look(c);
        c.waitingFor("5 s of water");
        if (c.t < 5.0) return false;
        CheckTotal(c, 3 * factorywater::kUmPerM3);
        c.check("underwater at the pit's bottom", IsUnderwaterAt(*c.body, At(0.0f, -1.8f)));
        return true;
    });
    Click(s, "an empty bucket scoops it back", "bucket", "water_bucket");
    s.step("a refused pour", 30.0, [](ScenarioCtx& c) {
        if (!D.found) return true;
        CheckTotal(c, 2 * factorywater::kUmPerM3);
        factorywater::SetS0Side(&kRefused);
        return true;
    });
    Click(s, "a refused pour keeps the bucket full", "water_bucket", "water_bucket");
    s.step("and says why", 10.0, [](ScenarioCtx& c) {
        if (D.found) c.check("the message", TerrainTool_ToastText() == "Cannot pour here: no S0 water", TerrainTool_ToastText());
        factorywater::SetS0Side(nullptr);
        gScenarioInput = false;
        gFakeHeld &= ~kRmb;
        return true;
    });
}
