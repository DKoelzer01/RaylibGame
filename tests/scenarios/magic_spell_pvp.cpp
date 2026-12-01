// magic/spell-pvp (#2820; the spell grammar #2578, phase 2 PR P6): on a pvp server a spell hurts a player of another team, and
// nobody else. The game hosts with --pvp (needs a GameNetworkingSockets build, else one SKIP check passes), RAYLIBGAME_MAGIC=1
// and RAYLIBGAME_MAGIC_ALL=1; bob joins in this process and is held 10 m ahead of the host's own player, who holds a staff
// inscribed with   Cast -> Bolt -> Burn   g1/rt,bo,bu/0.0-1,1.0-2   and casts it four times:
//   team:  bob is in the host's team: the bolt ends at him (a Player event of the projectile core), he loses nothing.
//   claim: bob is in a team of his own and stands in that team's claim: the bolt ends at him, he loses nothing.
//   down:  the claim is gone; the host looks straight down: the bolt leaves from inside the caster's own capsule and ends on
//          the ground (no Player event), the caster's health is unchanged.
//   hit:   at bob again: he loses Burn's 12 (the burn status may add a little) on the server, his client heard a Damage
//          message and the same health in its Vitals.
// The damaging cast is last: its burn goes on for a while. The client runs in this process: "both sides" is the server's copy
// of bob's health and what his client heard.
#include "magic_spell_players.h"

#include "claims.h"
#include "playerrecord.h"

using namespace spellplayers;

namespace {
constexpr int kPort = 27965;
struct St { uint32_t book = 0, claim = 0; double price = 0.0; int hostTeam = 0, bobTeam = 0; } P;
int HostTeam() { const int t = Teams_Of(PlayerId_Local()); return t ? t : Teams_CreateSolo(PlayerId_Local(), "Player"); }
// The bolt has ended and 1 s has passed since the Cast.
bool BoltOver(ScenarioCtx& c) {
    c.waitingFor(TextFormat("the bolt to end (carriers %d, bob %.1f, his client %.1f)", SpellCarriers_Live(), BobHealth(), R.bob.vitals.health));
    return c.clock - R.castAt >= 1.0 && (SpellCarriers_Live() == 0 || c.clock - R.castAt >= 6.0);
}
// A cast at bob that must not hurt him: the bolt ended at him all the same.
void Unhurt(ScenarioCtx& c, const std::string& what) {
    c.check(what + ": the caster may not hurt bob", !SpellWorld_Hostile(c.world, kSpellLocalCaster, Bob()));
    c.eq(what + ": the bolt ended at a player", Projectiles_Events(ProjEvent::Player) - R.playerEvents0, 1);
    c.gt(what + ": bob lost no health on the server", BobHealth() - R.hp0, -1.0);
    c.eq(what + ": bob's client heard no Damage", R.bob.damageTaken - R.damage0, 0);
    c.eq(what + ": the bolt is gone", SpellCarriers_Live(), 0);
    int reason = 0;
    c.check(what + ": no refund (nothing hung on the bolt)", !Refunded(reason), "reason " + std::to_string(reason));
}
}

SCENARIO("magic/spell-pvp") {
    s.tags = { "magic", "factory" }; // "factory": the runner scenario part that carries the magic ones
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-magic-spell-pvp.sav", "--port", std::to_string(kPort), "--day", "--pvp" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" }, { "RAYLIBGAME_MAGIC_ALL", "1" } };
    s.timeout = 200.0;
    s.realTime = true; // joins over real sockets
    s.step("bob joins", 40.0, [](ScenarioCtx& c) { return Join(c, kPort); });
    s.step("the host stands at the spawn with Bolt Burn; bob 10 m ahead", 15.0, [](ScenarioCtx& c) {
        if (R.skip) return true;
        Update();
        uint64_t body = 0; DVec3 feet;
        if (!Host_PlayerLocal(c.world, Bob(), body, feet) || body != c.body->netId) { c.waitingFor("bob's player on the scenario body"); return false; }
        Stand(c);
        c.check("the server plays pvp (--pvp)", Host_Pvp());
        c.check("the Welcome said so", R.bob.welcome.settings.pvp);
        P.book = Book(c, "Bolt Burn", "g1/rt,bo,bu/0.0-1,1.0-2", P.price);
        if (!P.book) c.fail("the program did not compile");
        Claims_Reset(); // (the host's save outlives a run where saves/ persists)
        P.hostTeam = HostTeam();
        c.gt("the host's player has a team", P.hostTeam, 0.5);
        if (SurvivalState* sv = BobSurvival()) { sv->health = 80.0f; sv->dead = false; }
        return true;
    });
    s.step("settle", 5.0, [](ScenarioCtx& c) {
        if (R.skip) return true;
        Update();
        R.bobAt = Ahead(c, 10.0f);
        Place(c);
        return c.t >= 0.5;
    });
    s.step("team: a teammate is not hurt", 25.0, [](ScenarioCtx& c) {
        if (R.skip) return true;
        Update();
        if (!Place(c)) { c.fail("the server lost bob"); return true; }
        AimAtBob(c);
        if (R.phase == 0) Teams_Move(Host_SessionUuid(Bob()), P.hostTeam);
        const int cast = Cast(c, "team", P.book, P.price);
        if (cast < 0) return true;
        if (cast == 0 || !BoltOver(c)) return false;
        HostSpellCaster h;
        c.check("team: bob is in the host's team", Host_SpellCaster(Bob(), h) && h.team == P.hostTeam);
        c.near("team: bob stands 10 m from the host", Vector3Distance(R.bobAt, Feet(c)), 10.0, 0.5);
        c.lt("team: the creatures' list has bob where the server holds him (m)", fabsf(ListedOff()), 0.5);
        Unhurt(c, "team");
        Done();
        return true;
    });
    s.step("claim: a player of another team is not hurt in its own claim", 25.0, [](ScenarioCtx& c) {
        if (R.skip) return true;
        Update();
        if (!Place(c)) { c.fail("the server lost bob"); return true; }
        AimAtBob(c);
        if (R.phase == 0 && !P.claim) {
            P.bobTeam = Teams_CreateSolo(Host_SessionUuid(Bob()), "bob");
            std::string why;
            P.claim = Claims_Make(P.bobTeam, 99, c.body->name, R.bobAt, kClaimRadius, 1, why);   // (made at second 1: no rule here reads a claim's age)
            if (!c.check("claim: bob's team claims the land he stands on", P.claim != 0, why)) { c.fail("no claim"); return true; }
        }
        const int cast = Cast(c, "claim", P.book, P.price);
        if (cast < 0) return true;
        if (cast == 0 || !BoltOver(c)) return false;
        c.check("claim: bob is in another team than the host", P.bobTeam != 0 && P.bobTeam != P.hostTeam);
        c.check("claim: the claim protects him from the host's team", SpellWorld_ClaimProtects(c.body->name, R.bobAt, P.hostTeam, P.bobTeam));
        Unhurt(c, "claim");
        Done();
        return true;
    });
    s.step("down: a bolt cast straight down does not hit its caster", 25.0, [](ScenarioCtx& c) {
        if (R.skip) return true;
        Update();
        if (!Place(c)) { c.fail("the server lost bob"); return true; }
        AimAt(c, Vector3{ 0.0f, 0.0f, 0.0f });   // the body's centre: straight down
        if (R.phase == 0 && P.claim) { Claims_Remove(P.claim); P.claim = 0; }
        const int cast = Cast(c, "down", P.book, P.price);
        if (cast < 0) return true;
        if (cast == 0 || !BoltOver(c)) return false;
        c.eq("down: no player stopped the bolt", Projectiles_Events(ProjEvent::Player) - R.playerEvents0, 0);
        c.eq("down: it ended on the ground", Projectiles_Events(ProjEvent::Terrain) - R.terrainEvents0, 1);
        c.near("down: the caster's health is unchanged", LocalSession().survival.health, R.hostHp0, 0.5);
        c.gt("down: bob lost no health", BobHealth() - R.hp0, -1.0);
        c.eq("down: the bolt is gone", SpellCarriers_Live(), 0);
        Done();
        return true;
    });
    s.step("hit: a player of another team on open land is burnt", 25.0, [](ScenarioCtx& c) {
        if (R.skip) return true;
        Update();
        if (!Place(c)) { c.fail("the server lost bob"); return true; }
        AimAtBob(c);
        const int cast = Cast(c, "hit", P.book, P.price);
        if (cast < 0) return true;
        if (cast == 0 || !BoltOver(c)) return false;
        const float now = BobHealth();
        if (fabsf(R.bob.vitals.health - now) > 1.5f && c.clock - R.castAt < 3.0) return false;   // the next Vitals
        c.check("hit: the caster may hurt bob", SpellWorld_Hostile(c.world, kSpellLocalCaster, Bob()));
        c.eq("hit: the bolt ended at a player", Projectiles_Events(ProjEvent::Player) - R.playerEvents0, 1);
        c.between("hit: health bob lost on the server (Burn 12; the burn status may add a little)", R.hp0 - now, 12.0 - 1e-3, 17.0);
        c.near("hit: bob's client has the server's health", R.bob.vitals.health, now, 1.5);
        c.gt("hit: bob's client heard a Damage message", R.bob.damageTaken - R.damage0, 0.5);
        c.near("hit: the host's own health is unchanged", LocalSession().survival.health, R.hostHp0, 0.5);
        int reason = 0;
        c.check("hit: no refund", !Refunded(reason), "reason " + std::to_string(reason));
        c.note("bob was put back in place " + std::to_string(R.teleports) + " times");
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        Done();
        NetClient_Disconnect(R.bob);
        return true;
    });
}
