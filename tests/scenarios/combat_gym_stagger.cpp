// #3245 poise and stagger fidelity (mirrors the GymFidelity unit tests at src/space/spar.cpp:1824 and :1859).
#include "scenario.h"
#include "creatures.h"
#include "spar.h"
#include "world.h"

SCENARIO("combat/gym-stagger") {
    s.tags = { "combat" };
    s.world = ScenarioWorld::Sandbox;
    s.timeout = 300.0;
    s.step("settle", 30.0, [](ScenarioCtx& c) { c.waitingFor("an idle world"); if (c.T < 1.0 || !WorldIdle()) return false; return true; });
    s.step("a heavy hit in its wind-up is cancelled", 60.0, [](ScenarioCtx& c) {
        const CreatureSpec* cs = Creature_Spec("cave_scavenger");
        if (!c.check("the cave_scavenger spec exists", cs != nullptr)) { c.fail("no cave_scavenger"); return true; }
        const WeaponSpec two = Weapon_Spec(WeaponClass::TwoHanded), sword = Weapon_Spec(WeaponClass::Sword);
        GymBeast g;
        g.hp = g.maxHp = 40.0f; // poise max 5 + 0.4 x 40 = 21
        g.bs.heavy = true;
        c.check("the wind-up is requested", Motor_RequestAttack(g.bs.motor, 10.0, cs->cooldown));
        MeleeState hit; hit.heavy = true;
        bool st = false;
        const float first = Gym_HitBeast(g, *cs, 9.0f, hit, two, true, &st);
        c.check("the heavy hit staggers", st);
        c.check("its wind-up is cancelled", !Motor_Winding(g.bs.motor));
        c.check("the poise is broken", Poise_Staggered(g.poise));
        GymBeast plain; plain.hp = plain.maxHp = 40.0f;
        MeleeState light;
        const float base = Gym_HitBeast(plain, *cs, 9.0f, light, sword, false);
        const float bonus = Gym_HitBeast(g, *cs, 9.0f, light, sword, true);
        c.gt("the heavy hit takes health", (double)first, 0.0);
        c.near("the first hit on a staggered creature is x1.5", (double)bonus, (double)base * 1.5, 0.01);
        GymBeast old;
        old.hp = old.maxHp = 40.0f;
        Motor_RequestAttack(old.bs.motor, 10.0, cs->cooldown);
        Gym_HitBeast(old, *cs, 9.0f, hit, two, false, &st);
        c.check("poise off: no stagger", !st);
        c.check("poise off: the wind-up survives", Motor_Winding(old.bs.motor));
        GymBeast w3;
        w3.hp = w3.maxHp = 40.0f;
        int broke = 0;
        for (int i = 0; i < 3; ++i) { Gym_HitBeast(w3, *cs, 9.0f, light, sword, true, &st); if (st) broke = i + 1; }
        c.eq("three light hits break 21 poise", (double)broke, 3.0);
        return true;
    });
    s.step("the bot staggers like the player", 60.0, [](ScenarioCtx& c) {
        SparBot b; // unarmoured: 15 poise; a 7.0 Slash hit (7 x 2.5) breaks it
        SparInput swing; swing.swing = true;
        Spar_Apply(b, 1.0, 1.0f / 60.0f, swing);
        c.eq("the bot is winding up", (double)b.melee.phase, (double)MeleePhase::WindUp);
        c.eq("the light hit lands", (double)Spar_Receive(b, 1.05, 7.0f, DamageType::Slash, true), (double)StrikeResult::Hit);
        c.eq("the bot staggers", (double)b.staggers, 1.0);
        Spar_Apply(b, 1.06, 1.0f / 60.0f, SparInput{});
        c.eq("the wind-up broke", (double)b.melee.phase, (double)MeleePhase::Idle);
        SparBot t; t.weapon = Weapon_Spec(WeaponClass::TwoHanded);
        Spar_Apply(t, 1.0, 1.0f / 60.0f, swing);
        c.eq("the two-hander's hit lands", (double)Spar_Receive(t, 1.05, 7.0f, DamageType::Slash, true), (double)StrikeResult::Hit);
        c.eq("hyper-armour: no stagger", (double)t.staggers, 0.0);
        Spar_Apply(t, 1.06, 1.0f / 60.0f, SparInput{});
        c.eq("the wind-up holds", (double)t.melee.phase, (double)MeleePhase::WindUp);
        return true;
    });
}
