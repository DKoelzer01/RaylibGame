// audio/captions-engine-switch (#1003): the change of the audio default loses no event caption. With captions on, a
// thornback's ram is parried, then blocked, and a cave scavenger takes a dropped pile: each is checked against one exact
// caption. The variable RAYLIBGAME_AUDIO_V2 is read once per process and the scenario does not set it, so run it twice
// (unset and =0): both runs must pass with the same three captions.
// The "Machine stalled" caption is not covered: it belongs to a machine's sound, which only audio v2 plays.
#include "scenario.h"
#include "animals.h"
#include "audio.h"
#include "combat.h"
#include "inventory.h"
#include "player.h"
#include "playersession.h"
#include "subtitles.h"
#include "survival.h"
#include "world.h"
#include <raymath.h>
#include <cmath>

namespace {
constexpr const char* kParry = "Parried! The Thornback staggers";
constexpr const char* kBlock = "You block the Thornback";
constexpr const char* kTheft = "A Cave scavenger grabs your stone and runs!";
constexpr uint64_t kRmb = 1ull << (int)Act::Secondary;
struct St { uint64_t ram = 0, thief = 0; } S;

Vector3 FeetLocal(ScenarioCtx& c) { return c.body->toLocal((player.position - c.world.renderOrigin).toFloat()); }
Vector3 Flat(ScenarioCtx& c) {
    const Vector3 feet = FeetLocal(c), up = Vector3Normalize(feet), f = c.body->dirToLocal(player.forward);
    return Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
}
Vector3 Ground(ScenarioCtx& c, Vector3 near, Vector3 dirFlat, float d) {
    const Vector3 dir = Vector3Normalize(Vector3Add(near, Vector3Scale(dirFlat, d)));
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
bool Shown(const char* text) { return Subtitles_DebugLine(text, nullptr, nullptr); }

// The thornback held 1.2 m in front of the player, who faces it (a parry and a block need a hit from in front).
bool HoldRam(ScenarioCtx& c) {
    const int i = (int)Animals_FindNet(S.ram);
    if (i < 0) { c.fail("the thornback is gone"); return false; }
    survival.health = 100.0f; survival.stamina = 100.0f;
    const Vector3 feet = FeetLocal(c), fwd = Flat(c);
    const Vector3 at = Ground(c, feet, fwd, 1.2f);
    Animals_TestPin(i, at, Vector3Normalize(Vector3Subtract(feet, at)));
    player.forward = c.body->dirToWorld(fwd);
    return true;
}
}

SCENARIO("audio/captions-engine-switch") {
    s.tags = { "audio", "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 150.0;
    s.args = { "--day" };

    s.step("settle: captions on, a shield in the off hand, a thornback", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false); Animals_SetThreats(true); worldDifficulty = 1;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        InvSlot& off = LocalSession().inventory.grid()[Inventory::kOffHand];
        off.id = "wooden_shield"; off.centi = 100;
        // An empty hand: a tool in the selected cell would keep RMB for itself.
        for (int k = 0; k < 10; ++k) if (LocalSession().inventory.grid()[Inventory::kGrid + k].id.empty()) { LocalSession().hotbar.selected = k; break; }
        gScenarioInput = true;
        Subtitles_SetLevel(SubtitleLevel::Important);
        c.note(std::string("audio v2: ") + (Audio_V2() ? "on" : "off"));
        if (!c.check("a thornback spawned", Animals_Spawn(c.world, *c.body, "thornback", Ground(c, FeetLocal(c), Flat(c), 1.2f), 1, false, 0.01f) > 0)) { c.fail("no thornback"); return true; }
        S.ram = Animals_NetId(Animals_Count() - 1);
        return true;
    });
    s.step("a parried ram is captioned", 40.0, [](ScenarioCtx& c) {
        Animals_SetThreats(true);
        if (!HoldRam(c)) return true;
        // Taps of 0.4 s every 1.2 s: more than the anti-spam time apart, so the parry window keeps its full length.
        if (fmod(c.t, 1.2) < 0.4) gFakeHeld |= kRmb; else gFakeHeld &= ~kRmb;
        c.waitingFor(kParry);
        if (!Shown(kParry)) return false;
        c.check(std::string("caption: ") + kParry, true);
        gFakeHeld &= ~kRmb;
        return true;
    });
    s.step("a blocked ram is captioned", 40.0, [](ScenarioCtx& c) {
        Animals_SetThreats(true);
        if (!HoldRam(c)) return true;
        if (c.t < 0.5) return false;
        gFakeHeld |= kRmb; // held: past the window it is a block
        c.waitingFor(kBlock);
        if (!Shown(kBlock)) return false;
        c.check(std::string("caption: ") + kBlock, true);
        gFakeHeld = 0; gScenarioInput = false;
        Animals_Despawn(S.ram);
        return true;
    });
    s.step("a scavenger and a dropped pile", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        const Vector3 feet = FeetLocal(c), flat = Flat(c), side = Vector3Normalize(Vector3CrossProduct(flat, Vector3Normalize(feet)));
        const Vector3 at = Ground(c, feet, flat, 12.0f);
        if (!c.check("a scavenger spawned", Animals_Spawn(c.world, *c.body, "cave_scavenger", at, 1, false, 0.01f) > 0)) { c.fail("no scavenger"); return true; }
        S.thief = Animals_NetId(Animals_Count() - 1);
        InvSlot st; st.id = "stone"; st.centi = 500;
        Combat_DropFor(c.body->name, DVec3(Ground(c, at, side, 4.0f)), st, "");
        return true;
    });
    s.step("the theft is captioned", 30.0, [](ScenarioCtx& c) {
        Animals_SetThreats(true);
        survival.health = 100.0f;
        c.waitingFor(kTheft);
        if (!Shown(kTheft)) return false;
        c.check(std::string("caption: ") + kTheft, true);
        return true;
    });
}
