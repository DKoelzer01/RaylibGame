// magic/spell-heal-other (#2820; the spell grammar #2578, phase 2 PR P6): a spell heals another player, and without pvp it hurts
// nobody. The game hosts (--host, pvp off; needs a GameNetworkingSockets build, else one SKIP check passes) with
// RAYLIBGAME_MAGIC=1 and RAYLIBGAME_MAGIC_ALL=1; bob joins in this process. The host's own player holds an inscribed staff.
//   A  Touch -> Heal   g1/rt,to,he/0.0-1,1.0-2   bob at 40 health, held 2 m ahead: 1 s after the Cast he has 25 more on the
//                                                server and his client heard the same in its Vitals; a SpellFx reached him.
//   B  Bolt -> Heal    g1/rt,bo,he/0.0-1,1.0-2   bob 10 m ahead: the bolt ends at him (one Player event of the projectile
//                                                core), 25 more again, on both sides.
//   C  Bolt -> Burn    g1/rt,bo,bu/0.0-1,1.0-2   bob 10 m ahead, pvp off: no damage, no Damage message, no refund (nothing
//                                                hung on the bolt), the bolt gone.
// C differs from spec 8.2's "the bolt ends at the player": by the spec's own mask rule (4.4) a bolt that carries nothing for a
// player and flies on a server without pvp has no players in its mask, so it passes bob and ends on the ground or at its life.
// The client runs in this process: "both sides" is the server's copy of bob's health and the Vitals his client heard.
#include "magic_spell_players.h"

using namespace spellplayers;

namespace {
constexpr int kPort = 27964;
struct Books { uint32_t touchHeal = 0, boltHeal = 0, boltBurn = 0; double priceTouchHeal = 0.0, priceBoltHeal = 0.0, priceBoltBurn = 0.0; } B;
// 1 s after the Cast: bob has `gain` more than at the request on the server, and his client heard it.
bool Healed(ScenarioCtx& c, const std::string& what, float gain) {
    c.waitingFor(TextFormat("1 s after the Cast (bob %.1f, his client %.1f)", BobHealth(), R.bob.vitals.health));
    if (c.clock - R.castAt < 1.0) return false;
    const float now = BobHealth();
    if (fabsf(R.bob.vitals.health - now) > 1.0f && c.clock - R.castAt < 3.0) return false;   // the next Vitals
    c.near(what + ": bob's health gained on the server", now - R.hp0, gain, 1.5);
    c.near(what + ": bob's client has the server's health", R.bob.vitals.health, now, 1.0);
    c.gt(what + ": bob heard a SpellFx", R.bob.spellFxMsgs - R.fx0, 0.5);
    c.check(what + ": of Heal", R.bob.lastSpellFx.code[0] == 'h' && R.bob.lastSpellFx.code[1] == 'e');
    c.check(what + ": on bob", R.bob.lastSpellFx.target == Bob());
    int reason = 0;
    c.check(what + ": no refund", !Refunded(reason), "reason " + std::to_string(reason));
    c.eq(what + ": no carrier is left", SpellCarriers_Live(), 0);
    return true;
}
}

SCENARIO("magic/spell-heal-other") {
    s.tags = { "magic", "factory" }; // "factory": the runner scenario part that carries the magic ones
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--host", "saves/scenario-magic-spell-heal-other.sav", "--port", std::to_string(kPort), "--day" };
    s.env = { { "RAYLIBGAME_MAGIC", "1" }, { "RAYLIBGAME_MAGIC_ALL", "1" } };
    s.timeout = 180.0;
    s.realTime = true; // joins over real sockets
    s.step("bob joins", 40.0, [](ScenarioCtx& c) { return Join(c, kPort); });
    s.step("the host stands at the spawn with three books", 15.0, [](ScenarioCtx& c) {
        if (R.skip) return true;
        Update();
        uint64_t body = 0; DVec3 feet;
        if (!Host_PlayerLocal(c.world, Bob(), body, feet) || body != c.body->netId) { c.waitingFor("bob's player on the scenario body"); return false; }
        Stand(c);
        c.check("the server does not play pvp", !Host_Pvp());
        c.check("the Welcome said so", !R.bob.welcome.settings.pvp);
        B.touchHeal = Book(c, "Touch Heal", "g1/rt,to,he/0.0-1,1.0-2", B.priceTouchHeal);
        B.boltHeal = Book(c, "Bolt Heal", "g1/rt,bo,he/0.0-1,1.0-2", B.priceBoltHeal);
        B.boltBurn = Book(c, "Bolt Burn", "g1/rt,bo,bu/0.0-1,1.0-2", B.priceBoltBurn);
        if (!B.touchHeal || !B.boltHeal || !B.boltBurn) c.fail("a program did not compile");
        return true;
    });
    s.step("settle", 5.0, [](ScenarioCtx& c) { if (R.skip) return true; Update(); return c.t >= 0.5; });
    s.step("A: Touch Heal heals bob, 2 m ahead", 25.0, [](ScenarioCtx& c) {
        if (R.skip) return true;
        Update();
        R.bobAt = Ahead(c, 2.0f);
        if (!Place(c)) { c.fail("the server lost bob"); return true; }
        AimAtBob(c);
        if (R.phase == 0) if (SurvivalState* sv = BobSurvival()) { sv->health = 40.0f; sv->dead = false; }
        const int cast = Cast(c, "A", B.touchHeal, B.priceTouchHeal);
        if (cast < 0) return true;
        if (cast == 0) return false;
        if (!Healed(c, "A", 25.0f)) return false;
        c.near("A: bob stands 2 m from the host", Vector3Distance(R.bobAt, Feet(c)), 2.0, 0.3);
        c.eq("A: a touch flies no shot at a player", Projectiles_Events(ProjEvent::Player) - R.playerEvents0, 0);
        Done();
        return true;
    });
    s.step("B: Bolt Heal heals bob, 10 m ahead", 25.0, [](ScenarioCtx& c) {
        if (R.skip) return true;
        Update();
        R.bobAt = Ahead(c, 10.0f);
        if (!Place(c)) { c.fail("the server lost bob"); return true; }
        AimAtBob(c);
        const int cast = Cast(c, "B", B.boltHeal, B.priceBoltHeal);
        if (cast < 0) return true;
        if (cast == 0) return false;
        if (!Healed(c, "B", 25.0f)) return false;
        c.near("B: bob stands 10 m from the host", Vector3Distance(R.bobAt, Feet(c)), 10.0, 0.5);
        c.lt("B: the creatures' list has bob where the server holds him (m)", fabsf(ListedOff()), 0.5);
        c.eq("B: the bolt ended at a player", Projectiles_Events(ProjEvent::Player) - R.playerEvents0, 1);
        c.near("B: the host's own health is unchanged", LocalSession().survival.health, R.hostHp0, 0.5);
        Done();
        return true;
    });
    s.step("C: without pvp Bolt Burn does nothing to bob", 25.0, [](ScenarioCtx& c) {
        if (R.skip) return true;
        Update();
        if (!Place(c)) { c.fail("the server lost bob"); return true; }
        AimAtBob(c);
        const int cast = Cast(c, "C", B.boltBurn, B.priceBoltBurn);
        if (cast < 0) return true;
        if (cast == 0) return false;
        c.waitingFor(TextFormat("the bolt to end (carriers %d, bob %.1f)", SpellCarriers_Live(), BobHealth()));
        if (c.clock - R.castAt < 1.0 || (SpellCarriers_Live() > 0 && c.clock - R.castAt < 6.0)) return false;
        c.check("C: the caster may not hurt bob", !SpellWorld_Hostile(c.world, kSpellLocalCaster, Bob()));
        c.gt("C: bob lost no health on the server", BobHealth() - R.hp0, -1.0);
        c.eq("C: bob's client heard no Damage", R.bob.damageTaken - R.damage0, 0);
        c.eq("C: no player stopped the bolt (they are not in its mask)", Projectiles_Events(ProjEvent::Player) - R.playerEvents0, 0);
        c.eq("C: the bolt is gone", SpellCarriers_Live(), 0);
        int reason = 0;
        c.check("C: no refund (nothing hung on the bolt)", !Refunded(reason), "reason " + std::to_string(reason));
        c.note("bob was put back in place " + std::to_string(R.teleports) + " times");
        c.eq("sends the transport refused", Net_SendFailures(), 0);
        Done();
        NetClient_Disconnect(R.bob);
        return true;
    });
}
