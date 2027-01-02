// The cave menace director (#3690, slice 1).
//   creatures/menace (sandbox): a tunnel lurker 12 m off hears a dig. It closes in and warns (standing, no hit) before it
//     strikes; then more noise than the director's cap sends it home, and it stops attacking.
#include "scenario.h"
#include "animals.h"
#include "creatures.h"
#include "player.h"
#include "survival.h"
#include "projectiles.h"
#include "ranged.h"
#include "voxel.h"
#include "world.h"
#include <raymath.h>
#include <string>

namespace {
struct St { uint64_t net = 0; double warnAt = -1.0, hitAt = -1.0, homeAt = -1.0, noiseAt = 0.0; float health0 = 100.0f; double lastHit = -1e9; float hit0 = 0.0f, fall0 = 0.0f, prev = 100.0f; bool farFired = false, shotFired = false; double farAt = -1.0; float menaceBase = 0.0f; } S;

Vector3 FeetLocal(ScenarioCtx& c) { return c.body->toLocal((player.position - c.world.renderOrigin).toFloat()); }

void FireShot(ScenarioCtx& c, Vector3 pos) {
    ProjSpawn s;
    s.body = c.body->netId;
    s.pos = DVec3(pos);
    s.vel = Vector3Scale(Vector3Normalize(pos), 20.0f);
    s.kind = ProjKind::Stone;
    s.owner = 0;
    s.listener = 2;
    s.launcher = "menace_test_gun";
    Ranged_Spawn(s);
}
std::string MoodNow() { const int i = Animals_FindNet(S.net); return i < 0 ? "gone" : Animals_MoodName(i); }

// (#3690 diagnostics) Who is round the player: each animal's species, distance, mood, and whether it is the test's lurker.
std::string Around(ScenarioCtx& c) {
    std::string out;
    for (int i = 0; i < Animals_Count(); ++i) {
        const float d = Vector3Distance(Animals_Position(i), FeetLocal(c));
        if (d > 60.0f) continue;
        out += "; " + Animals_SpeciesOf(i).first + (Animals_NetId(i) == S.net ? " (the lurker)" : "") + " " + std::to_string(d) + " m " + Animals_MoodName(i);
    }
    return out;
}
}

SCENARIO("creatures/menace") {
    s.tags = { "creatures" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 90.0;
    s.args = { "--day" }; // after dark a dusk stalker comes for a player on the surface and its hits count as the lurker's
    s.env = { { "RAYLIBGAME_SPAWN_SCORE", "0" } }; // as creatures/arena-lurker (#1938)

    s.step("settle", 30.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        S = St{};
        Animals_SetNaturalSpawns(false); Animals_SetThreats(true); worldDifficulty = 1;
        player.flyMode = false;
        player.spawnOn(c.world, *c.body, c.spawnDirWorld());
        return true;
    });
    s.step("a lurker 12 m off", 5.0, [](ScenarioCtx& c) {
        if (c.t < 0.5) return false;
        const Vector3 feet = FeetLocal(c), up = Vector3Normalize(feet);
        const Vector3 f = c.body->dirToLocal(player.forward);
        const Vector3 flat = Vector3Normalize(Vector3Subtract(f, Vector3Scale(up, Vector3DotProduct(f, up))));
        const Vector3 dir = Vector3Normalize(Vector3Add(feet, Vector3Scale(flat, 12.0f)));
        const int before = Animals_Count();
        Animals_Spawn(c.world, *c.body, "tunnel_lurker", Vector3Scale(dir, c.field->radius + c.field->elevation(dir)), 1, false, 0.01f);
        if (!c.check("spawned", Animals_Count() > before)) { c.fail("no lurker"); return true; }
        S.net = Animals_NetId(Animals_Count() - 1);
        player.posture = Player::Posture::Crouch;
        survival.health = 100.0f;
        return true;
    });
    s.step("a gunshot 60 m off: menace stays down", 12.0, [](ScenarioCtx& c) {
        if (!S.farFired) {
            if (Animals_MenaceLevel(0, Animals_Clock()) >= 1.0f) return false;
            const int i = Animals_FindNet(S.net);
            if (i < 0) { c.fail("the lurker is gone"); return true; }
            const Vector3 far = Vector3Add(Animals_Position(i), Vector3Scale(Vector3Normalize(Vector3Subtract(Animals_Position(i), FeetLocal(c))), 60.0f));
            FireShot(c, far);
            S.farFired = true; S.farAt = c.t;
            return false;
        }
        if (c.t - S.farAt < 1.0) return false;
        c.check("menace stays down", Animals_MenaceLevel(0, Animals_Clock()) < 1.0f);
        return true;
    });
    s.step("one gunshot near: menace rises by 15", 5.0, [](ScenarioCtx& c) {
        if (!S.shotFired) {
            const int i = Animals_FindNet(S.net);
            if (i < 0) { c.fail("the lurker is gone"); return true; }
            if (Vector3Distance(Animals_Position(i), FeetLocal(c)) > 48.0f) { c.fail("the lurker is beyond 48 m"); return true; }
            S.menaceBase = Animals_MenaceLevel(0, Animals_Clock());
            FireShot(c, FeetLocal(c));
            S.shotFired = true;
            return false;
        }
        if (Animals_MenaceLevel(0, Animals_Clock()) >= S.menaceBase + 14.0f) {
            c.near("one gunshot raises menace by 15", Animals_MenaceLevel(0, Animals_Clock()) - S.menaceBase, 15.0f, 1.5f);
            return true;
        }
        c.waitingFor("menace to rise");
        return false;
    });
    s.step("a dig: it warns before it strikes", 15.0, [](ScenarioCtx& c) {
        player.posture = Player::Posture::Crouch;
        if (c.t < 0.5) Noise_Emit(c.body->id, FeetLocal(c), NoiseTune::kDig, Animals_Clock(), kPlayerSource);
        if (S.warnAt < 0.0 && MoodNow() == "warn") { S.warnAt = c.t; c.near("no hit when the warning starts", 100.0f - survival.health, 0.0, 0.5); }
        if (survival.health < 99.5f) S.hitAt = c.t;
        if (S.hitAt < 0.0) { c.waitingFor("the strike (mood " + MoodNow() + ")"); return false; }
        c.check("it warned first", S.warnAt >= 0.0);
        c.gt("s from the warning to the strike", S.hitAt - S.warnAt, 1.8);
        return true;
    });
    s.step("noise to the cap: it goes home and leaves the player be", 30.0, [](ScenarioCtx& c) {
        player.posture = Player::Posture::Crouch;
        if (S.homeAt < 0.0) {
            const int i = Animals_FindNet(S.net);
            if (i < 0) { c.fail("the lurker is gone"); return true; }
            survival.health = 100.0f;
            if (c.t < 0.1) { // its home: 10 m on past it
                const Vector3 at = Animals_Position(i), away = Vector3Normalize(Vector3Subtract(at, FeetLocal(c)));
                Animals_TestSetHome(i, Vector3Add(at, Vector3Scale(away, 10.0f)));
            }
            if (c.t - S.noiseAt >= 0.5) { S.noiseAt = c.t; Noise_Emit(c.body->id, FeetLocal(c), NoiseTune::kHit, Animals_Clock(), kPlayerSource); }
            // (a bleed from the hits before the cap keeps ticking: cleared, so only a new hit counts)
            if (MoodNow() == "withdraw") {
                S.homeAt = c.t; S.health0 = S.prev = survival.health; survival.status = StatusState{};
                S.lastHit = survival.lastHitAt; S.hit0 = survival.hitDamageTaken; S.fall0 = survival.fallDamageTaken;
                c.note("withdraw starts" + Around(c));
            }
            else c.waitingFor("the cap (mood " + MoodNow() + ")");
            return false;
        }
        // (#3690 diagnostics) every new hit, and any other loss of more than a status tick
        if (survival.lastHitAt != S.lastHit || S.prev - survival.health > 0.5f)
            c.note(std::to_string(c.t - S.homeAt) + " s after withdraw: lost " + std::to_string(S.prev - survival.health) + " (" + survival.lastHarm + ")" + Around(c));
        S.lastHit = survival.lastHitAt; S.prev = survival.health;
        if (c.t - S.homeAt < 5.0) return false;
        c.check("still withdrawing after 5 s", MoodNow() == "withdraw");
        c.note("over the 5 s: hits " + std::to_string(survival.hitDamageTaken - S.hit0) + ", falls " + std::to_string(survival.fallDamageTaken - S.fall0));
        c.near("no hit while it leaves", S.health0 - survival.health, 0.0, 0.5);
        survival.health = 100.0f;
        return true;
    });
}
