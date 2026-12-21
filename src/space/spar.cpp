// The sparring bot (#3093): see spar.h.
#include "spar.h"
#include "animals.h"
#include "sparroster.h"
#include "survival.h"
#include "rangedweapons.h"
#include "projectiles.h"

#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <cstdlib>

using namespace SparTune;

bool Spar_Winded(const SparBot& b, double now) { return now < b.windedUntil; }

// (#3245) The poise rules are the player's (damage.h, combat.cpp): on unless RAYLIBGAME_COMBAT3=0 or the old bot is asked for.
static bool PoiseOn(const SparBot& b) { return b.pol.faces && Combat3_On(); }
static float WrapPi(float a) { while (a > PI) a -= 2.0f * PI; while (a < -PI) a += 2.0f * PI; return a; }

bool Spar_Faces(const SparBot& b, Vector3 from) {
    if (!b.pol.faces) return true;
    Vector3 d = Vector3Subtract(from, b.pos);
    d.y = 0.0f;
    const float len = Vector3Length(d);
    if (len < 1e-5f) return true;
    const float arc = b.shield ? b.shield->arcDeg : 60.0f; // the half-angle of the guard, as combat.cpp's facing()
    return (d.x * sinf(b.heading) + d.z * cosf(b.heading)) / len >= cosf(arc * DEG2RAD);
}

void Spar_Turn(SparBot& b, float bearing, float dt) {
    if (!b.pol.faces) { b.heading = bearing; return; }
    float rate = b.pol.turnRate;
    if (b.melee.phase == MeleePhase::Hit) rate = 0.0f;  // the blade is on its way: no steering
    else if (b.blocking) rate *= 0.5f;                  // the shield up: slow to turn
    const float m = rate * dt;
    b.heading = WrapPi(b.heading + std::clamp(WrapPi(bearing - b.heading), -m, m));
}

MeleeStep Spar_Apply(SparBot& b, double now, float dt, const SparInput& in) {
    if (PoiseOn(b)) Poise_Step(b.poise, dt);
    // Stamina comes back once it has been left alone for DefenseTune::kStaminaRegenDelay s.
    if (now - b.staminaUsedAt >= DefenseTune::kStaminaRegenDelay) b.stamina = std::min(DefenseTune::kStaminaMax, b.stamina + DefenseTune::kStaminaRegenPerSec * dt);
    if (b.blocking && now >= b.blockUntil) b.blocking = false; // the shield goes down by itself after the hold
    bool raiseStarted = false, dodgeStarted = false;
    if (in.raise && !b.blocking && b.shield) {
        b.blocking = true;
        b.blockStartedAt = now;
        b.blockUntil = now + kBlockHold;
        b.parryLanded = false; // a parry is once per raise
        raiseStarted = true;
    }
    if (in.dodge && !Spar_Winded(b, now) && b.stamina >= DefenseTune::kDodgeStamina && now - b.dodgeStart >= DefenseTune::kDodgeTime) {
        b.stamina -= DefenseTune::kDodgeStamina;
        b.staminaUsedAt = now;
        b.dodgeStart = now;
        b.invulnUntil = now + DefenseTune::kDodgeInvuln;
        b.dodgeDir = in.dodgeDir;
        ++b.dodges;
        dodgeStarted = true;
    }
    MeleeInput mi;
    mi.pressed = in.swing && !b.blocking && !dodgeStarted; // a swing needs a free hand and a free step
    mi.block = raiseStarted;
    mi.dodge = dodgeStarted;
    mi.stamina = b.stamina;
    mi.held = in.heavy;
    mi.interrupted = b.interrupt; // a stagger since the last step breaks a wind-up that has no hyper-armour
    b.interrupt = false;
    const MeleeStep o = Melee_Step(b.melee, b.weapon, mi, dt);
    b.hyper = PoiseOn(b) && Melee_HyperArmour(b.melee, b.weapon); // as player.cpp: hits don't stagger this wind-up
    if (o.cost > 0.0f) {
        b.stamina = std::max(0.0f, b.stamina - o.cost);
        b.staminaUsedAt = now;
        if (b.stamina <= 0.0f) b.windedUntil = now + DefenseTune::kWindedTime; // run dry: winded
    }
    if (o.started) ++b.swings;
    // Movement: a dodge covers its distance in its time, else the ordered move at the walk speed (slower winded, slower
    // still with a tower shield raised).
    float speed = kWalk;
    if (Spar_Winded(b, now)) speed *= DefenseTune::kWindedWalk;
    if (b.blocking && b.shield) speed *= b.shield->raisedWalk;
    if (PoiseOn(b) && Poise_Staggered(b.poise)) speed *= PoiseTune::kPlayerStaggerSlow;
    Vector3 move = in.move * speed;
    if (now - b.dodgeStart < DefenseTune::kDodgeTime) move = b.dodgeDir * (DefenseTune::kDodgeDistance / DefenseTune::kDodgeTime);
    b.pos = Vector3Add(b.pos, Vector3Scale(move, dt));
    return o;
}

StrikeResult Spar_Receive(SparBot& b, double now, float amount, DamageType type, bool parryable, bool facing, float poise, bool heavy) {
    if (now < b.invulnUntil) { b.lastDefAt = now; return StrikeResult::Dodged; } // the dodge's invulnerability
    const float rawAmount = amount;
    if (b.blocking && facing && parryable && !b.parryLanded && b.shield && now >= b.blockStartedAt &&
        now - b.blockStartedAt <= b.shield->parryWindow + 1e-6f) {
        b.parryLanded = true; // one parry per raise
        ++b.parries;
        b.lastDefAt = now;
        return StrikeResult::Parried; // stopped whole: no damage, no stamina
    }
    StrikeResult result = StrikeResult::Hit;
    if (b.blocking && b.shield && facing) { // the shield stops what comes at its face only (+-arcDeg)
        const float stopped = amount * b.shield->stops;
        const float cost = stopped * kBlockCostPerDamage;
        if (b.stamina >= cost) {
            amount -= stopped;
            result = StrikeResult::Blocked;
            ++b.blocks;
            b.lastDefAt = now;
        } else {
            b.blocking = false; // the guard breaks: the rest lands whole
        }
        b.stamina = std::max(0.0f, b.stamina - cost);
        b.staminaUsedAt = now;
        if (b.stamina <= 0.0f) b.windedUntil = now + DefenseTune::kWindedTime;
    }
    if (PoiseOn(b)) { // (#3245) combat.cpp: the hit wears the poise (a block takes its share off); broken, the bot staggers
        const float pmax = Poise_PlayerMax(b.resist.armour);
        if (b.poise.max != pmax) { const float f = b.poise.max > 0.0f ? b.poise.value / b.poise.max : 1.0f; b.poise.max = pmax; b.poise.value = pmax * f; }
        float pd = poise > 0.0f ? poise : rawAmount * PoiseTune::kAttackPoisePerDamage;
        if (result == StrikeResult::Blocked) pd *= 1.0f - (b.shield ? b.shield->stops : 0.0f);
        if (Poise_Hit(b.poise, pd, heavy, false, b.hyper, PoiseTune::kPlayerStaggerTime).staggered) { ++b.staggers; b.interrupt = true; }
    }
    b.health -= Damage_Apply(amount, type, b.resist);
    return result;
}

// The difficulty knob (gym only): level 1 leaves the policy alone, below 1 the bot answers later (the same slack added to
// both ends of the reaction window, so its spread stays) and dodges, blocks and swings proportionally less.
SparPolicy Spar_PolicyAtLevel(const SparPolicy& p, float level) {
    const float L = std::min(1.0f, std::max(0.0f, level));
    if (L >= 1.0f) return p;
    SparPolicy q = p;
    const float extra = (1.0f - L) * 0.6f; // s of slack on the reaction window
    q.reactMin += extra;
    q.reactMax += extra;
    q.pDodge *= L;
    q.pBlock *= L;
    q.swingPerSec *= L;
    q.turnRate *= 0.4f + 0.6f * L; // GUESS (#3245): a novice also turns slower
    return q;
}

SparInput Spar_Think(SparBot& b, double now, float dt, const SparSense& s) {
    SparInput out;

    // (1) React to a wind-up: decide when to notice and what to do.
    if (s.windUpStarted) {
        const float react = b.pol.reactMin + (b.pol.reactMax - b.pol.reactMin) * Move_Rand01(b.rng);
        b.noticeAt = now + react;
        b.strikeAt = now + s.windUp;

        const float r2 = Move_Rand01(b.rng);
        if (r2 < b.pol.pDodge) {
            b.plan = 2;
        } else if (r2 < b.pol.pDodge + b.pol.pBlock) {
            b.plan = 1;
        } else {
            b.plan = 0;
        }

        const float lead = b.pol.leadMin + (b.pol.leadMax - b.pol.leadMin) * Move_Rand01(b.rng);
        b.planAt = std::max(b.noticeAt, b.strikeAt - lead);
        if (b.pol.timingErr > 0.0f) b.planAt = std::max(b.noticeAt, b.planAt + (Move_Rand01(b.rng) - 0.5f) * 2.0f * b.pol.timingErr);
    }

    // (1b) (#3245) What it sees decides: a wind-up that is gone before the plan is carried out (a feint broken off) drops the
    // plan. It never reads the creature's intent, only whether a wind-up is still to be seen.
    if (b.pol.faces && b.plan != 0 && !s.windVisible && !s.windUpStarted) b.plan = 0;

    // (2) Execute the plan when the time is right.
    if (b.plan != 0 && now >= b.planAt && now <= b.strikeAt + 0.05) {
        if (b.plan == 2) {
            out.dodge = true;
            // Perpendicular to (target - pos) in the XZ plane, negated randomly.
            Vector3 toTarget = Vector3Subtract(s.target, b.pos);
            toTarget.y = 0.0f;
            const Vector3 up = { 0.0f, 1.0f, 0.0f };
            Vector3 perp = Vector3CrossProduct(toTarget, up);
            float len = Vector3Length(perp);
            if (len > 1e-6f) perp = Vector3Scale(perp, 1.0f / len);
            if (Move_Rand01(b.rng) < 0.5f) perp = Vector3Scale(perp, -1.0f);
            out.dodgeDir = perp;
        } else if (b.plan == 1) {
            out.raise = true;
        }
        b.plan = 0;
    }

    // (3) Expire the plan if we missed the window.
    if (now > b.strikeAt + 0.05) b.plan = 0;

    // (4) Movement toward target when out of close range. A kiter (pol.spacing > 0) keeps that fraction of the weapon's reach
    // and backs off rather than crowds in.
    if (b.pol.spacing > 0.0f) {
        const float ideal = b.pol.spacing * b.weapon.reach;
        Vector3 dir = Vector3Subtract(s.target, b.pos);
        dir.y = 0.0f;
        const float len = Vector3Length(dir);
        if (len > 1e-6f) {
            const Vector3 unit = Vector3Scale(dir, 1.0f / len);
            if (s.dist > ideal + 0.3f) out.move = unit;
            else if (s.dist < ideal - 0.3f) out.move = Vector3Scale(unit, -1.0f);
        }
    } else if (s.dist > b.weapon.reach * 0.8f) {
        Vector3 dir = Vector3Subtract(s.target, b.pos);
        dir.y = 0.0f;
        float len = Vector3Length(dir);
        if (len > 1e-6f) out.move = Vector3Scale(dir, 1.0f / len);
    }

    // (5) Swing when in reach, idle, no pending plan and enough stamina left for the floor it sets; (#3245) with the target
    // inside the sweep's arc (it cannot cut what is beside or behind it). A swing it means to answer a hit with goes faster.
    const bool aimed = !b.pol.faces || fabsf(s.bearingErr) <= 0.5f * b.weapon.arcDeg * DEG2RAD;
    if (s.dist <= b.weapon.reach && aimed && b.melee.phase == MeleePhase::Idle && b.plan == 0 && b.stamina >= b.pol.staminaFloor) {
        float rate = b.pol.swingPerSec;
        if (b.pol.counterBoost != 1.0f && now - b.lastDefAt <= 1.0) rate *= b.pol.counterBoost;
        if (Move_Rand01(b.rng) < rate * dt) {
            out.swing = true;
            b.holdHeavy = b.pol.heavyOdds > 0.0f && Move_Rand01(b.rng) < b.pol.heavyOdds;
            out.heavy = b.holdHeavy;
        }
    }

    // A swing held into a heavy stays held while its wind-up runs; a light one that is over drops the plan for it.
    if (b.holdHeavy && b.melee.phase == MeleePhase::WindUp) out.heavy = true;
    if (b.melee.phase == MeleePhase::Idle && !out.swing) b.holdHeavy = false;

    return out;
}

// ---- The gym ----

namespace GymTune { // (#3245) the arena's own numbers (GUESS where the game has none: it has no arena)
constexpr float kEyeY = 1.2f, kCapLow = 0.2f, kCapHigh = 1.2f, kCapR = 0.4f; // the bot's eye; a creature's capsule (m)
constexpr float kSeparation = 1.0f;                                           // creatures keep this far apart
constexpr float kStoneSpeed = 16.0f, kStoneHit = 0.9f;                        // a thrown stone (animals.cpp ThrowAt: 16 m/s); how near it must land
}

// (#3290 interim) The game builds a creature's Senses only for the local player within kSenseRange (animals.cpp); the gym matches it unless legacy.
static Senses GymSensesFor(SenseHistory& h, const Senses& cur, double now, float delay, float dist, bool legacy) { return (legacy || dist < kSenseRange) ? Senses_Delayed(h, cur, now, delay) : Senses{}; }

float Gym_HitBeast(GymBeast& g, const CreatureSpec& c, float baseDamage, const MeleeState& m, const WeaponSpec& w, bool poiseOn, bool* staggered) {
    float amount = Melee_Damage(baseDamage, m);
    if (staggered) *staggered = false;
    if (poiseOn) { // animals.cpp TypedAmount: the hit wears the poise; broken, the wind-up is cancelled and the next hit is x1.5
        if (g.poise.max <= 0.0f) Poise_Init(g.poise, Poise_CreatureMax(g.maxHp));
        const PoiseHit ph = Poise_Hit(g.poise, Melee_Poise(m, w), m.heavy, false);
        amount *= ph.damageScale;
        if (ph.staggered) { Motor_Cancel(g.bs.motor); if (staggered) *staggered = true; }
    }
    const float dmg = Damage_Apply(amount, w.type, c.resist);
    g.hp -= dmg;
    g.hurt = true;
    return dmg;
}

// (#3283) The class of the bot's weapon, for what the creature sees: the WeaponSpec carries the table's name (unique per class).
static WeaponClass SparBot_Class(const SparBot& b) {
    for (int k = 0; k < (int)WeaponClass::Count; ++k) if (!strcmp(Weapon_Spec((WeaponClass)k).name, b.weapon.name)) return (WeaponClass)k;
    return WeaponClass::Sword;
}

GymFight Gym_RunFight(const CreatureSpec& c, const GymConfig& cfg, uint32_t fightSeed) {
    const float dt = 1.0f / 60.0f;
    const bool legacy = cfg.legacy;

    // (#3267) Reasons are built for the trace only (observation: no weight or roll reads them), and put back as they were.
    struct ReasonScope { bool prev; explicit ReasonScope(bool on) : prev(Creatures_Reasons()) { if (on) Creatures_SetReasons(true); } ~ReasonScope() { Creatures_SetReasons(prev); } } reasonScope(cfg.trace != nullptr);
    std::string pendingReason; // (#3267) the first creature's last reason, waiting for the next row

    // Bot setup.
    SparBot bot;
    bot.pos = { 0.0f, 0.0f, 0.0f };
    bot.rng = fightSeed | 1u;
    bot.baseDamage = cfg.botBaseDamage;
    // (#3282) The kit is drawn first: with a roster on top of it (#3251) its shield rule has to reach the policy too.
    const bool kitOn = cfg.kitMode != 0;
    GymKit kit;
    if (kitOn) {
        kit = cfg.kitFixed ? *cfg.kitFixed : Gym_KitDraw(fightSeed ^ 0x5bd1e995u, cfg.kitMode);
        if (cfg.kitMelee) kit.ranged = 0; // (#3251) melee only: the gym's bow always hits
    }
    // (#3246) A roster draw decides the cell this fight runs against; no roster asks for the level's policy as it is.
    SparRosterEntry rosterEntry;
    const bool rostered = cfg.rosterTiers != 0 && (cfg.kitMode == 0 || cfg.kitOnRoster); // (#3282) a kit replaces the roster unless #3251 puts it on top: then its shield rule is applied once, by the policy
    if (rostered) {
        const SparRosterEntry e = cfg.rosterFixed ? *cfg.rosterFixed : SparRoster_Draw(fightSeed, cfg.rosterTiers, cfg.rosterSet);
        rosterEntry = e; // (#3251) the cell's style and tier are recorded whatever the kit does to its gear
        SparRosterEntry pe = e;
        if (kitOn) pe.kit = kit.shield ? SparKit::SwordShield : SparKit::Spear; // (#3251) the policy's shield rule matches the kit
        bot.pol = SparRoster_Policy(pe, fightSeed ^ 0x5BD1E995u); // (#3251) its own stream: the jitter must not repeat the fight's other draws
        if (!kitOn) SparRoster_Equip(bot, e, cfg.botBaseDamage); // (#3251) with a kit on top Gym_KitEquip carries the gear
    } else {
        bot.pol = Spar_PolicyAtLevel(cfg.policy, cfg.botLevel);
    }
    if (kitOn) Gym_KitEquip(bot, kit, cfg.botBaseDamage);
    bot.pol.faces = !legacy;
    if (cfg.styleSwitch > 0.0f) { bot.pol.pBlock = 0.9f; bot.pol.pDodge = 0.05f; } // (#3281) start as a blocker
    bot.heading = 0.0f; // the creatures start along +z
    const bool poiseOn = !legacy && Combat3_On();

    // Creature setup: one, or a group (the thrower first, as the game spawns it).
    const int n = std::max(1, cfg.group);
    const int melee = n - ((n > 1 && c.thrower) ? 1 : 0);
    std::vector<GymBeast> beasts((size_t)n);
    for (int k = 0; k < n; ++k) {
        GymBeast& g = beasts[(size_t)k];
        g.hp = g.maxHp = cfg.creatureHealth;
        Brain_SeedFromId(g.bs, ((uint64_t)fightSeed + (uint64_t)k * 7919u) | 1ull);
        // (#3249) Forced knobs win, then a forced personality, else the preset the game would draw from the creature's id.
        if (cfg.knobsSet) { g.bs.knobs = cfg.knobs; g.bs.personaSet = true; }
        else if (!cfg.personality.empty()) {
            if (const Personality* p = Personality_Find(c, cfg.personality)) { g.bs.knobs = p->k; g.bs.personaSet = true; }
        } else Brain_SeedPersonality(g.bs, c, ((uint64_t)fightSeed + (uint64_t)k * 7919u) | 1ull);
        g.thrower = n > 1 && c.thrower && k == 0;
        g.bs.forceMove = (int8_t)cfg.forceMove; // (#3267) every creature is made to pick this move (-1: free)
        if (n == 1) g.pos = { 0.0f, 0.0f, 6.0f };
        else if (g.thrower) g.pos = { 0.0f, 0.0f, 10.0f };
        else { const int j = k - (n - melee); g.pos = { ((float)j - 0.5f * (float)(melee - 1)) * 3.0f, 0.0f, 6.0f }; }
    }
    std::vector<uint64_t> ids((size_t)n);
    for (int k = 0; k < n; ++k) ids[(size_t)k] = ((uint64_t)fightSeed + (uint64_t)k * 7919u) | 1ull;
    std::vector<SquadRole> roles((size_t)n, SquadRole::None);
    std::vector<SquadMate> mates((size_t)n);
    struct Stone { double landAt; Vector3 at, from; float dmg; };
    std::vector<Stone> stones;
    bool baitFlag = false;
    double baitAt = -1e9;
    std::vector<float> d0((size_t)n), windLen((size_t)n, c.windUp), wlen((size_t)n);
    std::vector<char> winding((size_t)n), started((size_t)n);
    std::vector<Vector3> hist((size_t)n * 64); // each creature's last 64 positions (the bot's lagged view)

    GymFight result;
    if (rostered) { result.style = (int)rosterEntry.style; result.tier = (int)rosterEntry.tier; result.kit = (int)rosterEntry.kit; }
    if (kitOn) { result.gymKitOn = true; result.gymKit = kit; }
    result.botHealth = 100.0f;
    result.creatureHealth = cfg.creatureHealth * (float)n;
    result.botStaminaMin = 100.0f;

    const int maxSteps = (int)(cfg.maxSeconds * 60.0f);

    // (#3282) The kit's ranged option: headless, no projectile world, a simple model.
    const Launcher* lau = (kitOn && kit.ranged) ? Launcher_Find(kit.ranged == 2 ? "bow" : "sling") : nullptr;
    ProjKind pk{}; bool pkOk = false;
    if (lau) pkOk = Proj_KindNamed(!lau->kind.empty() ? lau->kind : (lau->ammo.empty() ? std::string() : lau->ammo[0]), pk);
    struct Shot { double landAt; Vector3 at; float dmg; DamageType type; float radius; };
    std::vector<Shot> shots; double nextShot = 0.0;

    for (int i = 0; i < maxSteps; ++i) {
        const double now = i * (1.0 / 60.0);
        if (cfg.styleSwitch > 0.0f && !result.switched && now >= (double)cfg.styleSwitch) { bot.pol.pBlock = 0.05f; bot.pol.pDodge = 0.9f; result.switched = true; } // (#3281) swap to a dodger
        auto busyOf = [&](int j) { const GymBeast& m = beasts[(size_t)j]; return m.thrower ? m.throwWindAt >= 0.0 : Squad_Busy(m.bs.motor, now, c.cooldown); };
        int focus = -1;
        for (int k = 0; k < n; ++k) {
            GymBeast& g = beasts[(size_t)k];
            if (g.hp <= 0.0f) continue;
            d0[(size_t)k] = Vector3Distance(bot.pos, g.pos);
            if (focus < 0 || d0[(size_t)k] < d0[(size_t)focus]) focus = k;
        }
        if (focus < 0) break; // all down (handled below the step)

        if (Squad_On(c) && n > 1) {
            for (int k = 0; k < n; ++k) {
                mates[(size_t)k] = { ids[(size_t)k], beasts[(size_t)k].thrower, beasts[(size_t)k].hp > 0.0f };
            }
            Squad_Assign(mates.data(), n, roles.data());
        }

        BrainOut o0;
        bool stunned0 = false;
        int strikeCode0 = -1; // the trace: the strike this step (-1 none, 0..3 StrikeResult, 4 missed)
        bool botHit = false;

        // --- The creatures ---
        for (int k = 0; k < n; ++k) {
            GymBeast& g = beasts[(size_t)k];
            if (g.hp <= 0.0f) continue;
            bool denied = false;
            if (Squad_On(c) && n > 1) {
                int busy = 0;
                for (int j = 0; j < n; ++j) if (j != k && beasts[(size_t)j].hp > 0.0f && busyOf(j)) ++busy;
                denied = !Squad_TokenFree(Squad_Tokens(c, n), busy);
            }
            const float dist = d0[(size_t)k];
            if (poiseOn) Poise_Step(g.poise, dt);
            const bool stunned = now < g.stunUntil || (poiseOn && Poise_Staggered(g.poise)); // the trace reads it as it stands before the brain runs
            if (k == 0) stunned0 = stunned;
            winding[(size_t)k] = started[(size_t)k] = 0;

            Vector3 away = Vector3Subtract(g.pos, bot.pos);
            away.y = 0.0f;
            const float alen = Vector3Length(away);
            if (alen > 1e-6f) away = Vector3Scale(away, 1.0f / alen);

            BrainOut o;
            if (stunned) {
                Motor_Cancel(g.bs.motor); // (a thrower keeps its throw's clock, as animals.cpp does)
            } else if (g.thrower) {
                // animals.cpp: too close it backs off, in range it stands and throws, further it closes in. It never melees.
                const ThrowerAct act = Squad_ThrowerAct(c, dist);
                if (act == ThrowerAct::Retreat) { g.pos = Vector3Add(g.pos, Vector3Scale(away, cfg.walk * 1.5f * dt)); g.throwWindAt = -1.0; }
                else if (act == ThrowerAct::Throw) {
                    if (g.throwWindAt < 0.0 && now - g.lastThrow > c.throwCooldown && !denied) { g.throwWindAt = now; started[(size_t)k] = 1; wlen[(size_t)k] = c.throwWindUp + dist / GymTune::kStoneSpeed * 1.1f; }
                    if (g.throwWindAt >= 0.0 && now - g.throwWindAt >= c.throwWindUp) {
                        stones.push_back({ now + dist / GymTune::kStoneSpeed * 1.1f, bot.pos, g.pos, c.throwDamage }); // aimed where the bot stands now
                        g.throwWindAt = -1.0;
                        g.lastThrow = now;
                        ++result.stones;
                    }
                } else { g.pos = Vector3Add(g.pos, Vector3Scale(away, -cfg.walk * dt)); g.throwWindAt = -1.0; }
                winding[(size_t)k] = g.throwWindAt >= 0.0;
            } else {
                BrainInput bi;
                bi.now = now;
                bi.health01 = g.hp / cfg.creatureHealth;
                bi.daylight = true;
                bi.self = g.pos;
                if (Squad_On(c) && n > 1) {
                    bi.role = roles[(size_t)k];
                    bi.attackDenied = denied;
                }

                Percept p;
                p.id = 1;
                p.pos = bot.pos;
                p.dist = dist;
                p.faction = Faction_Player();
                p.seen = true;
                p.heard = true;
                bi.others = { p };

                if (g.hurt) {
                    bi.hurt = true;
                    bi.hurtBy = 1;
                    bi.hurtFrom = bot.pos;
                    g.hurt = false;
                }

                bi.targetSwinging = (bot.melee.phase != MeleePhase::Idle && dist < 6.0f);

                // (#3248) What the creature sees of the bot (visible state, late by cfg.senseDelay) and its allies near.
                Senses cur; cur.known = true;
                cur.phase = (uint8_t)bot.melee.phase; cur.heavy = bot.melee.heavy;
                cur.guardUp = bot.blocking; cur.winded = Spar_Winded(bot, now);
                cur.weaponClass = (uint8_t)SparBot_Class(bot); cur.weaponReach = bot.weapon.reach; cur.weaponArcDeg = bot.weapon.arcDeg; cur.shield = bot.shield != nullptr; // (#3283) the bot's real kit
                bi.sense = GymSensesFor(g.sh, cur, now, cfg.senseDelay, dist, legacy);
                for (int j = 0; j < n; ++j) if (j != k && beasts[(size_t)j].hp > 0.0f && Vector3Distance(beasts[(size_t)j].pos, g.pos) < 10.0f) ++bi.sense.alliesNear;

                o = Brain_Step(g.bs, c, bi, dt);
                if (k == 0 && o.picked && cfg.trace) pendingReason = g.bs.reason; // (#3267) the first creature's pick reason
            }
            if (k == 0) o0 = o;
            // (#3264) The picker-less brain leaves o.windUp at 0: fall back to the species wind-up so the bot sees a real telegraph.
            if (o.windUpStarted) { const float wl = o.windUp > 0.0f ? o.windUp : c.windUp; windLen[(size_t)k] = wl; g.windStart = now; started[(size_t)k] = 1; wlen[(size_t)k] = wl; }
            if (!g.thrower) winding[(size_t)k] = Motor_Winding(g.bs.motor);

            // --- Creature movement ---
            if (o.picked) ++result.moves[(int)o.moveKind];

            if (o.move) {
                Vector3 dir = Vector3Subtract(bot.pos, g.pos);
                dir.y = 0.0f;
                float len = Vector3Length(dir);
                if (len > 1e-6f) dir = Vector3Scale(dir, 1.0f / len);
                if (o.away) dir = Vector3Scale(dir, -1.0f);

                if (o.moveKind == MoveKind::Circle && o.strafe != 0) {
                    Vector3 up = { 0.0f, 1.0f, 0.0f };
                    Vector3 perp = Vector3CrossProduct(dir, up);
                    float plen = Vector3Length(perp);
                    if (plen > 1e-6f) perp = Vector3Scale(perp, 1.0f / plen);
                    dir = Vector3Add(dir, Vector3Scale(perp, (float)o.strafe));
                    len = Vector3Length(dir);
                    if (len > 1e-6f) dir = Vector3Scale(dir, 1.0f / len);
                }

                float step = o.speed * cfg.run * dt;
                if (!o.away && dist <= c.reach * 0.9f) step = 0.0f;
                g.pos = Vector3Add(g.pos, Vector3Scale(dir, step));
            }

            // --- Creature strike ---
            if (o.feint) { // a feint broke off: was the bot already answering it?
                ++result.feints;
                if (bot.blockStartedAt >= g.windStart - 1e-9 || bot.dodgeStart >= g.windStart - 1e-9) { ++result.feintsBaited; baitFlag = true; baitAt = now; }
            }
            if (o.strike) {
                int code = 4;
                if (dist <= c.reach + 0.4f) {
                    const float dmg = c.damage * (o.heavy ? c.heavyDamage : 1.0f) * cfg.threatScale;
                    const float hp0 = bot.health;
                    const StrikeResult r = Spar_Receive(bot, now, dmg, c.type, true, Spar_Faces(bot, g.pos), c.poise > 0.0f ? c.poise : -1.0f, o.heavy);
                    ++result.strikes[(int)r];
                    code = (int)r;
                    Move_NoteStrike(g.bs.mem, r);
                    if (!legacy && (r == StrikeResult::Hit || r == StrikeResult::Blocked)) { Move_NoteHit(g.bs.mem, hp0 - bot.health, dmg); ++result.hitsNoted; if (k == 0) result.efficacyMin = std::min(result.efficacyMin, g.bs.mem.efficacy); } // (#3282) own-hit efficacy, as animals.cpp does for a hit that landed or was blocked
                    if (r == StrikeResult::Hit && baitFlag && now - baitAt < 3.0) { ++result.baitPaid; baitFlag = false; }
                    if (r == StrikeResult::Parried) { // (#1218) the attacker staggers 2 s
                        if (poiseOn) Poise_Parry(g.poise, g.poise.max * PoiseTune::kParryPoiseShare, c.parryResist, PoiseTune::kParryStaggerTime); // (#3686)
                        else g.stunUntil = now + 2.0;
                        Motor_Cancel(g.bs.motor);
                    }
                } else {
                    ++result.strikes[4]; // missed out of reach
                }
                if (k == 0) strikeCode0 = code;
            }
        }

        if (n > 1) {
            int busyNow = 0;
            for (int j = 0; j < n; ++j) if (beasts[(size_t)j].hp > 0.0f && busyOf(j)) ++busyNow;
            result.peakBusy = std::max(result.peakBusy, busyNow);
        }

        // Creatures keep apart.
        for (int a = 0; a < n; ++a) for (int b = a + 1; b < n; ++b) {
            GymBeast &ga = beasts[(size_t)a], &gb = beasts[(size_t)b];
            if (ga.hp <= 0.0f || gb.hp <= 0.0f) continue;
            Vector3 d = Vector3Subtract(gb.pos, ga.pos);
            d.y = 0.0f;
            const float len = Vector3Length(d);
            if (len < GymTune::kSeparation) {
                const Vector3 push = len > 1e-5f ? Vector3Scale(d, 0.5f * (GymTune::kSeparation - len) / len) : Vector3{ 0.25f, 0.0f, 0.0f };
                ga.pos = Vector3Subtract(ga.pos, push);
                gb.pos = Vector3Add(gb.pos, push);
            }
        }

        // Stones in the air.
        for (size_t s = 0; s < stones.size();) {
            if (stones[s].landAt > now) { ++s; continue; }
            if (Vector3Distance(bot.pos, stones[s].at) <= GymTune::kStoneHit) {
                const StrikeResult r = Spar_Receive(bot, now, stones[s].dmg * cfg.threatScale, DamageType::Blunt, true, Spar_Faces(bot, stones[s].from));
                if (r == StrikeResult::Hit) ++result.stoneHits;
            }
            stones.erase(stones.begin() + (long)s);
        }

        // --- Bot ---
        const GymBeast& fg = beasts[(size_t)focus];
        const float bearing = atan2f(fg.pos.x - bot.pos.x, fg.pos.z - bot.pos.z);
        // It steers at where the creature was one reaction ago (its eyes are late), at a finite rate: a creature that circles
        // fast enough gets round the guard and the sweep.
        for (int k = 0; k < n; ++k) hist[(size_t)k * 64 + (size_t)(i & 63)] = beasts[(size_t)k].pos;
        const int lag = legacy ? 0 : std::clamp((int)(bot.pol.reactMin / dt), 0, 63);
        const Vector3 seenAt = hist[(size_t)focus * 64 + (size_t)((i - std::min(lag, i)) & 63)];
        Spar_Turn(bot, atan2f(seenAt.x - bot.pos.x, seenAt.z - bot.pos.z), dt);

        SparSense sense;
        sense.target = fg.pos;
        sense.dist = d0[(size_t)focus];
        sense.now = now;
        sense.bearingErr = WrapPi(bearing - bot.heading);
        if (legacy) {
            sense.windUpStarted = started[(size_t)focus] != 0;
            sense.windUp = wlen[(size_t)focus];
        } else {
            // What it can see: the wind-ups in front of it (inside its vision cone), never what the creature means to do.
            bool any = false;
            int best = -1;
            for (int k = 0; k < n; ++k) {
                const GymBeast& g = beasts[(size_t)k];
                if (g.hp <= 0.0f) continue;
                const float off = fabsf(WrapPi(atan2f(g.pos.x - bot.pos.x, g.pos.z - bot.pos.z) - bot.heading));
                if (off > bot.pol.visionDeg * DEG2RAD) continue;
                if (winding[(size_t)k]) any = true;
                if (started[(size_t)k] && (best < 0 || d0[(size_t)k] < d0[(size_t)best])) best = k;
            }
            sense.windVisible = any;
            if (best >= 0) { sense.windUpStarted = true; sense.windUp = wlen[(size_t)best]; }
        }

        SparInput in = Spar_Think(bot, now, dt, sense);
        MeleeStep m = Spar_Apply(bot, now, dt, in);

        result.botStaminaMin = std::min(result.botStaminaMin, bot.stamina);

        // Bot hit on the creatures: inside the sweep's arc and reach (the game's capsule sweep), once per swing each.
        if (m.sweeping) {
            for (int k = 0; k < n; ++k) {
                GymBeast& g = beasts[(size_t)k];
                const uint64_t id = (uint64_t)k + 2;
                if (g.hp <= 0.0f || Melee_Struck(bot.melee, id)) continue;
                bool hit;
                if (legacy) hit = d0[(size_t)k] <= bot.weapon.reach;
                else {
                    const float a0 = Melee_SweepAngle(bot.melee, bot.weapon, m.sweepFrom), a1 = Melee_SweepAngle(bot.melee, bot.weapon, m.sweepTo);
                    const Vector3 eye = { bot.pos.x, GymTune::kEyeY, bot.pos.z }, fwd = { sinf(bot.heading), 0.0f, cosf(bot.heading) }, up = { 0.0f, 1.0f, 0.0f };
                    const Vector3 q0 = { g.pos.x, GymTune::kCapLow, g.pos.z }, q1 = { g.pos.x, GymTune::kCapHigh, g.pos.z };
                    hit = Melee_SweepCapsule(eye, fwd, up, bot.weapon.reach, a0, a1, q0, q1, GymTune::kCapR);
                }
                if (!hit) continue;
                bot.melee.struck.push_back(id);
                const bool wasWinding = Motor_Winding(g.bs.motor) || g.throwWindAt >= 0.0;
                bool st = false;
                Gym_HitBeast(g, c, bot.baseDamage, bot.melee, bot.weapon, poiseOn, &st);
                if (st) { ++result.creatureStaggers; if (wasWinding) ++result.windsBroken; }
                ++result.botHits;
                botHit = true;
            }
        }

        // (#3282) Shots in the air: straight flight, the first beast on the line takes it.
        for (size_t s = 0; s < shots.size();) {
            if (shots[s].landAt > now) { ++s; continue; }
            const Shot sh = shots[s];
            shots.erase(shots.begin() + (long)s);
            const Vector3 ray = Vector3Subtract(sh.at, bot.pos);
            const float rayLen = Vector3Length(ray);
            if (rayLen < 1e-6f) continue;
            const Vector3 dir = Vector3Scale(ray, 1.0f / rayLen);
            int best = -1; float bestAlong = 1e9f;
            for (int k = 0; k < n; ++k) {
                const GymBeast& g = beasts[(size_t)k];
                if (g.hp <= 0.0f) continue;
                const Vector3 toG = Vector3Subtract(g.pos, bot.pos);
                const float along = toG.x * dir.x + toG.z * dir.z;
                if (along <= 0.0f) continue; // behind the bot
                const float lateral = sqrtf(std::max(0.0f, Vector3LengthSqr(toG) - along * along));
                if (lateral > GymTune::kCapR + sh.radius + 0.25f) continue;
                if (along < bestAlong) { bestAlong = along; best = k; }
            }
            if (best < 0) continue;
            GymBeast& g = beasts[(size_t)best];
            g.hp -= Damage_Apply(sh.dmg, sh.type, c.resist);
            g.hurt = true;
            ++result.botShotHits;
        }

        // (#3282) Fire: idle, unblocked, rested and out of melee reach.
        if (lau && pkOk && bot.melee.phase == MeleePhase::Idle && !bot.blocking && now >= nextShot &&
            d0[(size_t)focus] > bot.weapon.reach + 1.0f && d0[(size_t)focus] <= 30.0f &&
            bot.stamina >= lau->stamina && !Spar_Winded(bot, now)) {
            bot.stamina -= lau->stamina;
            bot.staminaUsedAt = now;
            ++result.botShots;
            const ProjKindSpec& ks = Proj_Kind(pk);
            const float spd = std::max(1.0f, Launcher_Speed(*lau, ks.speed, 1.0f));
            shots.push_back({ now + lau->draw + d0[(size_t)focus] / spd, fg.pos, ks.damage * Launcher_DamageShare(*lau, 1.0f) * lau->damage, lau->hasType ? lau->type : ks.type, ks.radius });
            nextShot = now + lau->draw + lau->rate;
        }

        // Trace row (read-only; the first creature): every traceEvery steps, plus the last step and either side's last step.
        const GymBeast& t0 = beasts[0];
        int alive = 0;
        for (const GymBeast& g : beasts) if (g.hp > 0.0f) ++alive;
        if (cfg.trace && (i % std::max(1, cfg.traceEvery) == 0 || i == maxSteps - 1 || alive == 0 || bot.health <= 0.0f)) {
            GymTraceRow row;
            row.fight = cfg.fightNo;
            row.step = i;
            row.bx = bot.pos.x;
            row.bz = bot.pos.z;
            row.bhead = bot.heading; // where it faces (the old bot: toward the creature)
            row.bhp = bot.health;
            row.bstam = bot.stamina;
            switch (bot.melee.phase) {
                case MeleePhase::Idle: row.bswing = 0.0f; break;
                case MeleePhase::WindUp: row.bswing = 0.5f * std::min(1.0f, bot.melee.t / Melee_WindUpTime(bot.melee, bot.weapon)); break;
                case MeleePhase::Hit: row.bswing = 0.5f + 0.5f * bot.melee.sweep; break;
                case MeleePhase::Recovery: row.bswing = 1.0f; break;
            }
            row.bphase = (int)bot.melee.phase;
            row.bblock = bot.blocking;
            row.bdodge = now - bot.dodgeStart < DefenseTune::kDodgeTime;
            row.bhit = botHit;
            row.cx = t0.pos.x;
            row.cz = t0.pos.z;
            row.chead = atan2f(bot.pos.x - t0.pos.x, bot.pos.z - t0.pos.z); // toward the bot
            row.chp = t0.hp;
            row.cwind = o0.strike ? 1.0f : Motor_Winding(t0.bs.motor) ? std::clamp((float)((now - t0.bs.motor.windUpAt) / std::max(0.1f, windLen[0])), 0.0f, 1.0f) : 0.0f;
            row.cmove = (int)t0.bs.move;
            row.cmotor = (int)Motor_Phase(t0.bs.motor, now, c.cooldown);
            row.cheavy = t0.bs.heavy;
            row.cfeint = o0.feint;
            row.cstun = stunned0;
            row.strike = strikeCode0;
            row.reason = std::move(pendingReason); pendingReason.clear(); // (#3267) the pick's reason since the previous row
            cfg.trace->push_back(row);
        }

        ++result.steps;

        // Win/loss checks.
        if (alive == 0) { result.winner = 1; break; }
        if (bot.health <= 0.0f) { result.winner = 2; break; }
    }

    result.seconds = result.steps / 60.0;
    result.botSwings = bot.swings;
    result.efficacy = beasts[0].bs.mem.efficacy;
    result.botHealth = bot.health;
    result.botStaggers = bot.staggers;
    result.creatureHealth = 0.0f;
    for (const GymBeast& g : beasts) { result.creatureHealth += g.hp; if (g.hp > 0.0f) ++result.left; }

    return result;
}

static std::vector<GymFight> GymRunAllAt(const GymConfig& cfg) {
    const CreatureSpec* c = Creature_Spec(cfg.creature);
    if (!c) return {};

    // Resolve creature stats from the species data when the config says 0 (take from animals.txt).
    float h, w, ru;
    if (!Animals_SpeciesStats(cfg.creature, h, w, ru)) return {};

    GymConfig r = cfg;
    if (r.creatureHealth <= 0.0f) r.creatureHealth = h;
    if (r.walk <= 0.0f) r.walk = w;
    if (r.run <= 0.0f) r.run = ru;

    // (#3248) --gym-cunning overrides the species row's cunning; the cap keeps the picker's weights sane.
    CreatureSpec spec = *c;
    if (cfg.cunning >= 0.0f) { spec.cunning = std::min(cfg.cunning, 1.0f); if (spec.cunning > 0.0f && spec.mind < Mind::Cunning2) spec.mind = Mind::Cunning2; } // (#3280) the override means a cunning mind
    if (cfg.squad >= 0) spec.squad = cfg.squad != 0; // (#3252)
    if (cfg.squadTokens > 0) spec.squadTokens = cfg.squadTokens;
    // (#3253) --gym-set key=value,... overrides single fields of the species row for this run only: the data files never change.
    for (size_t at = 0; at < cfg.setSpec.size(); ) {
        const size_t to = cfg.setSpec.find(',', at);
        const size_t end = to == std::string::npos ? cfg.setSpec.size() : to;
        const std::string item = cfg.setSpec.substr(at, end - at);
        const size_t eq = item.find('=');
        const std::string key = item.substr(0, eq);
        const float v = eq == std::string::npos ? 0.0f : (float)atof(item.substr(eq + 1).c_str());
        if (key == "mv_light") spec.mvLight = v;
        else if (key == "mv_circle") spec.mvCircle = v;
        else if (key == "mv_back") spec.mvBack = v;
        else if (key == "mv_heavy") spec.mvHeavy = v;
        else if (key == "mv_feint") spec.mvFeint = v;
        else if (key == "heavywind") spec.heavyWind = v;
        else if (key == "heavydamage") spec.heavyDamage = v;
        else if (key == "cooldown") spec.cooldown = v;
        else if (key == "windup") spec.windUp = v;
        else if (key == "damage") spec.damage = v;
        else if (key == "feintgap") spec.feintGap = v;
        else if (key == "mt_swingback") spec.mt.swingBack = v;
        else if (key == "mt_swingheavy") spec.mt.swingHeavy = v;
        else if (key == "mt_swingcircle") spec.mt.swingCircle = v;
        else if (key == "mt_circlerange") spec.mt.circleRange = v;
        else if (key == "mt_backrange") spec.mt.backRange = v;
        else if (key == "mt_calmafter") spec.mt.calmAfter = v;
        else if (key == "mt_swingdecay") spec.mt.swingDecay = v;
        else if (key == "cn_recoverattack") spec.cn.recoverAttack = v;
        else if (key == "cn_windback") spec.cn.windBack = v;
        else if (key == "cn_guardfeint") spec.cn.guardFeint = v;
        else { printf("gym: unknown --gym-set key '%s'\n", key.c_str()); return {}; }
        if (to == std::string::npos) break;
        at = to + 1;
    }
    if (!cfg.knobsSet && !cfg.personality.empty() && !Personality_Find(spec, cfg.personality)) return {};

    std::vector<GymFight> out;
    out.reserve(r.fights);
    for (int i = 0; i < r.fights; ++i) {
        r.fightNo = i; // the trace rows carry the fight number
        uint32_t fightSeed = r.seed * 2654435761u + (uint32_t)i * 40503u + 1u;
        out.push_back(Gym_RunFight(spec, r, fightSeed));
    }
    return out;
}

std::vector<GymFight> Gym_RunAll(const GymConfig& cfg) {
    if (cfg.difficulty < 0) return GymRunAllAt(cfg);
    const int saved = worldDifficulty;
    worldDifficulty = std::clamp(cfg.difficulty, 0, kDifficulties - 1); // Creature_Spec resolves its rows for this
    GymConfig r = cfg;
    r.difficulty = -1;
    r.senseDelay = Difficulty_ReactDelay(worldDifficulty);
    r.threatScale = worldDifficulty == 0 ? 1.0f : Difficulty_ThreatScale(); // Peaceful's 0 means no hostiles: the gym's peaceful fights at normal damage
    std::vector<GymFight> out = GymRunAllAt(r);
    worldDifficulty = saved;
    return out;
}

// ---- Trace CSV IO ----

static const char* kTraceHeader = "fight,step,bx,bz,bhead,bhp,bstam,bswing,bphase,bblock,bdodge,bhit,cx,cz,chead,chp,cwind,cmove,cmotor,cheavy,cfeint,cstun,strike,reason";
static const char* kTraceHeaderOld = "fight,step,bx,bz,bhead,bhp,bstam,bswing,bphase,bblock,bdodge,bhit,cx,cz,chead,chp,cwind,cmove,cmotor,cheavy,cfeint,cstun,strike"; // (#3267) before the reason column

bool Gym_TraceWrite(const char* path, const std::vector<GymTraceRow>& rows) {
    FILE* f = fopen(path, "w");
    if (!f) return false;

    fprintf(f, "%s\n", kTraceHeader);
    for (const GymTraceRow& r : rows) {
        // (#3267) The reason is free text: ',' would open a field and '\n' would end the row, so both go as ';'.
        std::string reason = r.reason;
        for (char& ch : reason) if (ch == ',' || ch == '\n') ch = ';';
        fprintf(f, "%d,%d,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%d,%d,%d,%d,%.6g,%.6g,%.6g,%.6g,%.6g,%d,%d,%d,%d,%d,%d,%s\n",
            r.fight, r.step,
            r.bx, r.bz, r.bhead, r.bhp, r.bstam, r.bswing,
            r.bphase, r.bblock, r.bdodge, r.bhit,
            r.cx, r.cz, r.chead, r.chp, r.cwind,
            r.cmove, r.cmotor, r.cheavy, r.cfeint, r.cstun,
            r.strike, reason.c_str());
    }

    fclose(f);
    return true;
}

bool Gym_TraceRead(const char* path, std::vector<GymTraceRow>& rows) {
    rows.clear();
    FILE* f = fopen(path, "r");
    if (!f) return false;

    char buf[1024];
    if (!fgets(buf, sizeof(buf), f)) {
        fclose(f);
        rows.clear();
        return false;
    }

    // Strip CR/LF
    char* p = buf;
    size_t len = strlen(p);
    while (len > 0 && (p[len - 1] == '\n' || p[len - 1] == '\r')) p[--len] = '\0';

    if (strcmp(p, kTraceHeader) != 0 && strcmp(p, kTraceHeaderOld) != 0) { // (#3267) a file without the reason column still reads
        fclose(f);
        rows.clear();
        return false;
    }
    const bool withReason = strcmp(p, kTraceHeader) == 0;

    // Helper to parse one field: strtod/strtol, then require ',' except for last field which must be end of string.
    auto parseField = [&](char** ptr, bool isLast, bool isInt, void* out) -> bool {
        char* end;
        if (isInt) {
            long v = strtol(*ptr, &end, 10);
            if (end == *ptr) return false;
            *(int*)out = (int)v;
        } else {
            double v = strtod(*ptr, &end);
            if (end == *ptr) return false;
            *(float*)out = (float)v;
        }
        *ptr = end;
        if (isLast) {
            return **ptr == '\0';
        } else {
            if (**ptr != ',') return false;
            (*ptr)++;
            return true;
        }
    };

    while (fgets(buf, sizeof(buf), f)) {
        // Strip CR/LF
        p = buf;
        len = strlen(p);
        while (len > 0 && (p[len - 1] == '\n' || p[len - 1] == '\r')) p[--len] = '\0';

        if (len == 0) continue; // skip empty lines

        GymTraceRow r;
        char* cur = buf;

        // 23 fields in header order, plus the reason with the new header (#3267)
        bool ok = true;
        ok = ok && parseField(&cur, false, true, &r.fight);
        ok = ok && parseField(&cur, false, true, &r.step);
        ok = ok && parseField(&cur, false, false, &r.bx);
        ok = ok && parseField(&cur, false, false, &r.bz);
        ok = ok && parseField(&cur, false, false, &r.bhead);
        ok = ok && parseField(&cur, false, false, &r.bhp);
        ok = ok && parseField(&cur, false, false, &r.bstam);
        ok = ok && parseField(&cur, false, false, &r.bswing);
        ok = ok && parseField(&cur, false, true, &r.bphase);
        ok = ok && parseField(&cur, false, true, &r.bblock);
        ok = ok && parseField(&cur, false, true, &r.bdodge);
        ok = ok && parseField(&cur, false, true, &r.bhit);
        ok = ok && parseField(&cur, false, false, &r.cx);
        ok = ok && parseField(&cur, false, false, &r.cz);
        ok = ok && parseField(&cur, false, false, &r.chead);
        ok = ok && parseField(&cur, false, false, &r.chp);
        ok = ok && parseField(&cur, false, false, &r.cwind);
        ok = ok && parseField(&cur, false, true, &r.cmove);
        ok = ok && parseField(&cur, false, true, &r.cmotor);
        ok = ok && parseField(&cur, false, true, &r.cheavy);
        ok = ok && parseField(&cur, false, true, &r.cfeint);
        ok = ok && parseField(&cur, false, true, &r.cstun);
        ok = ok && parseField(&cur, !withReason, true, &r.strike);

        if (!ok) {
            fclose(f);
            rows.clear();
            return false;
        }

        if (withReason) r.reason = cur; // (#3267) the rest of the line, the pick's reason (may be empty)

        rows.push_back(r);
    }

    fclose(f);
    return true;
}

GymTraceSummary Gym_TraceSummarise(const std::vector<GymTraceRow>& rows, int fight) {
    GymTraceSummary s;
    
    // Find rows for this fight
    const GymTraceRow* last = nullptr;
    int strikeCount = 0;
    
    for (const GymTraceRow& r : rows) {
        if (r.fight == fight) {
            if (!last) last = &r;
            else last = &r; // keep updating to get the last one
            if (r.strike >= 0) ++strikeCount;
        }
    }
    
    if (last) {
        s.steps = last->step + 1;
        if (last->chp <= 0.0f) s.winner = 1;
        else if (last->bhp <= 0.0f) s.winner = 2;
        else s.winner = 0;
    }
    
    s.strikes = strikeCount;
    return s;
}

// ---- The gym command line ----

int Gym_Main(int argc, char** argv) {
    GymConfig cfg;
    std::string tracePath;
    bool report = false;
    bool mindDiff = false; // (#3294) --gym-mind-difficulty: measure the mind features per difficulty and stop
    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--gym")) {
            if (i + 1 < argc && argv[i + 1][0] != '-') cfg.fights = atoi(argv[++i]); // --gym N
        } else if (!strcmp(argv[i], "--seed") && i + 1 < argc) {
            cfg.seed = (uint32_t)strtoul(argv[++i], nullptr, 10);
        } else if (!strcmp(argv[i], "--gym-creature") && i + 1 < argc) {
            cfg.creature = argv[++i];
        } else if (!strcmp(argv[i], "--gym-max") && i + 1 < argc) {
            cfg.maxSeconds = (float)atof(argv[++i]);
        } else if (!strcmp(argv[i], "--gym-bot-level") && i + 1 < argc) {
            cfg.botLevel = (float)atof(argv[++i]);
        } else if (!strcmp(argv[i], "--gym-group") && i + 1 < argc) {
            cfg.group = std::max(1, atoi(argv[++i]));       // (#3245) 3: a Scavenger group with its thrower
        } else if (!strcmp(argv[i], "--gym-cunning") && i + 1 < argc) {
            cfg.cunning = (float)atof(argv[++i]);           // (#3248) overrides the species row's cunning, for the A/B
        } else if (!strcmp(argv[i], "--gym-squad") && i + 1 < argc) {
            cfg.squad = atoi(argv[++i]) != 0 ? 1 : 0;      // (#3252) 0/1 overrides the species row's squad
        } else if (!strcmp(argv[i], "--gym-squad-tokens") && i + 1 < argc) {
            cfg.squadTokens = std::max(0, atoi(argv[++i])); // (#3252)
        } else if (!strcmp(argv[i], "--gym-set") && i + 1 < argc) {
            cfg.setSpec = argv[++i];                        // (#3253) key=value,... overrides of the species row, gym only
        } else if (!strcmp(argv[i], "--gym-force-move") && i + 1 < argc) {
            MoveKind fk;                                    // (#3267) every creature is made to pick this move
            if (!Move_FromName(argv[++i], fk)) { printf("gym: unknown move '%s'\n", argv[i]); return 1; }
            cfg.forceMove = (int)fk;
        } else if (!strcmp(argv[i], "--gym-personality") && i + 1 < argc) {
            cfg.personality = argv[++i];                    // (#3249) forces this preset of the species
        } else if (!strcmp(argv[i], "--gym-knobs") && i + 1 < argc) {
            const char* s = argv[++i];                      // (#3249) aggression,caution,patience,cunning, each 0..1
            float a = 0.5f, ca = 0.5f, pa = 0.5f, cu = 0.5f;
            if (sscanf(s, "%f,%f,%f,%f", &a, &ca, &pa, &cu) == 4) {
                cfg.knobs = Knobs{ std::clamp(a, 0.0f, 1.0f), std::clamp(ca, 0.0f, 1.0f), std::clamp(pa, 0.0f, 1.0f), std::clamp(cu, 0.0f, 1.0f) };
                cfg.knobsSet = true;
            }
        } else if (!strcmp(argv[i], "--gym-difficulty") && i + 1 < argc) {
            cfg.difficulty = Difficulty_Index(argv[++i]);   // (#3265, #3278) peaceful / easy / normal / hard
            if (cfg.difficulty < 0) { printf("gym: unknown difficulty (peaceful, easy, normal, hard)\n"); return 1; }
        } else if (!strcmp(argv[i], "--gym-legacy")) {
            cfg.legacy = true;                                // (#3245) the old gym rules, for A/B
        } else if (!strcmp(argv[i], "--gym-roster") && i + 1 < argc) {
            cfg.rosterTiers = SparRoster_ParseTiers(argv[++i]); // (#3246) the tiers to draw from
            if (cfg.rosterTiers == 0) { printf("gym: unknown tier list\n"); return 1; }
        } else if (!strcmp(argv[i], "--gym-roster-set") && i + 1 < argc) {
            const char* set = argv[++i];                      // (#3246) which styles the draw picks from
            if (!strcmp(set, "train")) cfg.rosterSet = 0;
            else if (!strcmp(set, "held")) cfg.rosterSet = 1;
            else if (!strcmp(set, "all")) cfg.rosterSet = 2;
            else { printf("gym: unknown roster set\n"); return 1; }
        } else if (!strcmp(argv[i], "--gym-kits") && i + 1 < argc) {
            const char* set = argv[++i];                      // (#3282) which kit sets the gym draws from
            if (!strcmp(set, "train")) cfg.kitMode = 1;
            else if (!strcmp(set, "held")) cfg.kitMode = 2;
            else if (!strcmp(set, "any")) cfg.kitMode = 3;
            else { printf("gym: unknown kit set\n"); return 1; }
        } else if (!strcmp(argv[i], "--gym-trace") && i + 1 < argc) {
            tracePath = argv[++i];
        } else if (!strcmp(argv[i], "--gym-trace-every") && i + 1 < argc) {
            cfg.traceEvery = std::max(1, atoi(argv[++i]));
        } else if (!strcmp(argv[i], "--gym-kit-on-roster")) {
            cfg.kitOnRoster = true; cfg.kitMelee = true; // (#3251) a kit on top of the roster (style and tier from the roster, gear from the kit), melee only, as the search runs it
        } else if (!strcmp(argv[i], "--gym-style-switch") && i + 1 < argc) {
            cfg.styleSwitch = (float)atof(argv[++i]);       // (#3281) the bot switches style at this sim time (s)
        } else if (!strcmp(argv[i], "--gym-no-habits")) {
            Creatures_SetHabits(false);                     // (#3281) A/B switch: disable the habit model
        } else if (!strcmp(argv[i], "--gym-no-weaponrules")) {
            Creatures_SetWeaponRules(false);                // (#3283) A/B switch: no counter-play per weapon class
        } else if (!strcmp(argv[i], "--gym-mind-difficulty")) {
            mindDiff = true;                                // (#3294) measure the mind features per difficulty and stop
        } else if (!strcmp(argv[i], "--gym-roster-report")) {
            report = true;                              // (#3246) print the roster report and stop
        }
    }

    if (!report && !cfg.kitOnRoster && cfg.rosterTiers != 0 && cfg.kitMode != 0) { printf("gym: --gym-roster and --gym-kits are exclusive (a kit replaces the roster)\n"); return 1; }

    if (report) return SparRoster_Report(cfg.creature, cfg.group, cfg.fights, cfg.seed, cfg.rosterTiers ? cfg.rosterTiers : 15, cfg.rosterSet, stdout);

    if (mindDiff) { // (#3294) the mind features must order easy < normal < hard: aim sigma falls, tokens, habit rise
        const int ds[3] = { 3, 1, 2 };
        const char* names[3] = { "easy", "normal", "hard" };
        MindDiffMeasure m[3];
        for (int i = 0; i < 3; ++i) {
            if (!MindDiff_Measure(cfg.creature, ds[i], cfg.group > 1 ? cfg.group : 4, m[i])) { printf("gym: unknown creature '%s'\n", cfg.creature.c_str()); return 1; }
            printf("%-6s aim %.2f deg  cunning cap %.2f  habit +%.2f  evidence %.1f  tau %.0f s  tokens %d\n",
                names[i], m[i].aimSigmaDeg, m[i].cunningCap, m[i].habitUp, m[i].habitEvidence, m[i].habitTau, m[i].tokens);
        }
        const bool ordered = m[0].aimSigmaDeg > m[1].aimSigmaDeg && m[1].aimSigmaDeg > m[2].aimSigmaDeg
            && m[0].tokens <= m[1].tokens && m[1].tokens <= m[2].tokens && m[0].tokens < m[2].tokens // a row already at 1 token cannot go lower on Easy
            && m[0].habitUp < m[1].habitUp && m[1].habitUp < m[2].habitUp
            && m[0].habitTau < m[1].habitTau && m[1].habitTau < m[2].habitTau;
        if (!ordered) { printf("gym: mind features not ordered Easy < Normal < Hard\n"); return 1; }
        return 0;
    }

    std::vector<GymTraceRow> rows;
    if (!tracePath.empty()) cfg.trace = &rows;

    auto t0 = std::chrono::steady_clock::now();
    std::vector<GymFight> fights = Gym_RunAll(cfg);
    auto t1 = std::chrono::steady_clock::now();

    if (fights.empty()) {
        printf("gym: unknown creature '%s' or personality '%s'\n", cfg.creature.c_str(), cfg.personality.c_str());
        return 1;
    }

    double totalSim = 0.0;
    int botWins = 0, creatureWins = 0, timeouts = 0;

    for (size_t i = 0; i < fights.size(); ++i) {
        const GymFight& f = fights[i];
        totalSim += f.seconds;

        const char* winnerStr = "timeout";
        if (f.winner == 1) winnerStr = "bot";
        else if (f.winner == 2) winnerStr = "creature";

        if (f.winner == 1) ++botWins;
        else if (f.winner == 2) ++creatureWins;
        else ++timeouts;

        printf("gym: fight %zu winner=%s t=%.2fs strikes hit=%d dodged=%d parried=%d blocked=%d missed=%d moves approach=%d light=%d circle=%d back=%d heavy=%d feint=%d botswings=%d bothits=%d bot_hp=%.1f creature_hp=%.1f staggers_bot=%d staggers_creature=%d broken=%d feints=%d baited=%d paid=%d stones=%d stonehits=%d left=%d",
            i,
            winnerStr,
            f.seconds,
            f.strikes[0], f.strikes[1], f.strikes[2], f.strikes[3], f.strikes[4],
            f.moves[(int)MoveKind::Approach],
            f.moves[(int)MoveKind::Light],
            f.moves[(int)MoveKind::Circle],
            f.moves[(int)MoveKind::BackOff],
            f.moves[(int)MoveKind::Heavy],
            f.moves[(int)MoveKind::Feint],
            f.botSwings,
            f.botHits,
            f.botHealth,
            f.creatureHealth,
            f.botStaggers, f.creatureStaggers, f.windsBroken, f.feints, f.feintsBaited, f.baitPaid, f.stones, f.stoneHits, f.left);
        // (#3246) The cell the roster drew for this fight, when the gym ran one.
        if (f.style >= 0) printf(" style=%s tier=%s kit=%s", SparStyle_Name((SparStyle)f.style), SparTier_Name((SparTier)f.tier), SparKit_Name((SparKit)f.kit));
        if (f.gymKitOn) printf(" gymkit=%s eff=%.2f effmin=%.2f noted=%d shots=%d shothits=%d", Gym_KitName(f.gymKit).c_str(), f.efficacy, f.efficacyMin, f.hitsNoted, f.botShots, f.botShotHits);
        if (f.switched) printf(" switched=1"); // (#3281)
        printf("\n");
    }

    double wall = std::chrono::duration<double>(t1 - t0).count();
    double speed = (wall > 0.0) ? (totalSim / wall) : 0.0;

    printf("gym: %zu fights bot=%d creature=%d timeout=%d sim=%.1fs wall=%.3fs speed=%.0fx\n",
        fights.size(), botWins, creatureWins, timeouts, totalSim, wall, speed);

    // (#3283) Per weapon class of the bot's kit (kits only): fights, creature wins, mean fight length, damage the bot took and the creature's dps on it.
    {
        struct Row { int n = 0, cWin = 0, bWin = 0; double secs = 0.0, taken = 0.0; };
        Row rows[(int)WeaponClass::Count];
        bool any = false;
        for (const GymFight& f : fights) {
            if (!f.gymKitOn) continue;
            any = true;
            Row& r = rows[std::clamp((int)f.gymKit.weapon, 0, (int)WeaponClass::Count - 1)];
            ++r.n; r.secs += f.seconds; r.taken += std::max(0.0f, 100.0f - f.botHealth);
            if (f.winner == 2) ++r.cWin; else if (f.winner == 1) ++r.bWin;
        }
        if (any) for (int k = 0; k < (int)WeaponClass::Count; ++k) {
            const Row& r = rows[k];
            if (r.n == 0) continue;
            printf("gym: weapon %s n=%d creature_win=%.2f bot_win=%.2f len=%.2fs taken=%.1f dps=%.2f\n", Weapon_Spec((WeaponClass)k).name, r.n, (double)r.cWin / r.n, (double)r.bWin / r.n, r.secs / r.n, r.taken / r.n, r.secs > 0.0 ? r.taken / r.secs : 0.0);
        }
    }

    // (#3281) Style-switch summary
    if (cfg.styleSwitch > 0.0f) {
        int reached = 0, creatureWon = 0, botWon = 0;
        for (const GymFight& f : fights) {
            if (f.switched) {
                ++reached;
                if (f.winner == 2) ++creatureWon;
                else if (f.winner == 1) ++botWon;
            }
        }
        printf("gym: style-switch at=%.1fs reached=%d creature_won=%d bot_won=%d\n",
            cfg.styleSwitch, reached, creatureWon, botWon);
    }

    if (!tracePath.empty()) {
        if (Gym_TraceWrite(tracePath.c_str(), rows)) {
            printf("gym: trace %zu rows -> %s\n", rows.size(), tracePath.c_str());
        } else {
            printf("gym: cannot write trace %s\n", tracePath.c_str());
            return 1;
        }
    }

    return 0;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <set>

namespace {
// One step with the given orders (the sim runs at 60 Hz).
MeleeStep Step(SparBot& b, double now, const SparInput& in, float dt = 1.0f / 60.0f) { return Spar_Apply(b, now, dt, in); }
}

TEST(Spar, StaminaDrains) {
    SparBot b;
    SparInput in; in.swing = true;
    EXPECT_FLOAT_EQ(Step(b, 1.0, in).cost, 10.0f);      // a sword swing
    EXPECT_FLOAT_EQ(b.stamina, 90.0f);
    EXPECT_EQ(b.swings, 1);
    in.swing = false;
    in.dodge = true; in.dodgeDir = { 1.0f, 0.0f, 0.0f };
    Step(b, 1.1, in);
    EXPECT_FLOAT_EQ(b.stamina, 70.0f);                  // 20 for the dodge
    EXPECT_EQ(b.dodges, 1);
    // Regen waits DefenseTune::kStaminaRegenDelay s (1 s) after the last spend: still down at 2.05 s, back by 2.3 s.
    SparInput none;
    for (double t = 1.1; t <= 2.05; t += 1.0f / 60.0f) Step(b, t, none);
    EXPECT_LE(b.stamina, 70.01f);
    for (double t = 2.05 + 1.0f / 60.0f; t <= 2.3; t += 1.0f / 60.0f) Step(b, t, none);
    EXPECT_GT(b.stamina, 70.5f);
    // Then it comes back at 25/s: full again by 6.0 s.
    for (double t = 2.3 + 1.0f / 60.0f; t <= 6.0; t += 1.0f / 60.0f) Step(b, t, none);
    EXPECT_FLOAT_EQ(b.stamina, 100.0f);
    // Run dry: a swing is refused and says so.
    SparBot dry; dry.stamina = 5.0f;
    in.swing = true;
    const MeleeStep s = Step(dry, 1.0, in);
    EXPECT_FALSE(s.started);
    EXPECT_TRUE(s.tired);
    EXPECT_EQ(dry.swings, 0);
}

TEST(Spar, RegenWaitsOneSecond) {
    // A fresh bot at 100: the swing at 5.0 s takes 10 and leaves 90, and with no input for the next second (to 6.0 s) none
    // of it comes back.
    SparBot b;
    SparInput in; in.swing = true;
    EXPECT_FLOAT_EQ(Step(b, 5.0, in).cost, 10.0f);       // a sword swing
    EXPECT_FLOAT_EQ(b.stamina, 90.0f);
    in.swing = false;
    SparInput none;
    for (double t = 5.0 + 1.0f / 60.0f; t < 6.0; t += 1.0f / 60.0f) {
        Step(b, t, none);
        EXPECT_FLOAT_EQ(b.stamina, 90.0f);               // the swing's 90 holds: the delay has not passed
    }
    // Past the swing's wind-up (5.5 s) the first spend of 10 counts; the regen waits a second after it, so at 6.4 s the
    // pool is on its way back up.
    Step(b, 6.4, none);
    EXPECT_GT(b.stamina, 90.0f);
}

TEST(Spar, DodgeAvoidsAHit) {
    SparBot b;
    SparInput in; in.dodge = true; in.dodgeDir = { 1.0f, 0.0f, 0.0f };
    Step(b, 20.0, in);
    EXPECT_EQ(Spar_Receive(b, 20.1, 7.0f, DamageType::Slash, true), StrikeResult::Dodged); // within the 0.2 s of invulnerability
    EXPECT_FLOAT_EQ(b.health, 100.0f);
    EXPECT_EQ(Spar_Receive(b, 20.5, 7.0f, DamageType::Slash, true), StrikeResult::Hit);    // it is over
    EXPECT_LT(b.health, 100.0f);
    // Winded: no dodge at all.
    SparBot w; w.windedUntil = 99.0;
    Step(w, 50.0, in);
    EXPECT_EQ(w.dodges, 0);
    EXPECT_FLOAT_EQ(w.stamina, 100.0f);
}

TEST(Spar, ParryAndBlock) {
    SparBot b;
    SparInput in; in.raise = true;
    Step(b, 10.0, in);
    EXPECT_TRUE(b.blocking);
    EXPECT_EQ(Spar_Receive(b, 10.2, 7.0f, DamageType::Slash, true), StrikeResult::Parried); // inside the 0.33 s window
    EXPECT_FLOAT_EQ(b.health, 100.0f);
    EXPECT_FLOAT_EQ(b.stamina, 100.0f);
    EXPECT_EQ(b.parries, 1);
    // Outside the window (and once parried): the shield stops 75% and the rest costs stamina.
    EXPECT_EQ(Spar_Receive(b, 10.25, 7.0f, DamageType::Slash, true), StrikeResult::Blocked);
    EXPECT_NEAR(b.health, 100.0f - 7.0f * 0.25f, 0.01f);
    EXPECT_NEAR(b.stamina, 100.0f - 7.0f * 0.75f * 1.5f, 0.01f);
    EXPECT_EQ(b.blocks, 1);
    // A raise too early for the window is an ordinary block.
    SparBot late;
    in.raise = true;
    Step(late, 10.0, in);
    EXPECT_EQ(Spar_Receive(late, 10.4, 7.0f, DamageType::Slash, true), StrikeResult::Blocked);
}

TEST(Spar, ThinkReactsToAWindUp) {
    // Bot that always blocks (pDodge=0, pBlock=1): should raise, never dodge.
    SparBot b;
    b.pol.pDodge = 0.0f;
    b.pol.pBlock = 1.0f;
    b.rng = 5;
    b.pos = { 0.0f, 0.0f, 0.0f };

    SparSense s;
    s.target = { 0.0f, 0.0f, 2.0f };
    s.dist = 2.0f;
    s.windUpStarted = true;
    s.windUp = 0.5f;
    s.now = 1.0;

    // First call at now=1.0 with windUpStarted: sets up plan, no raise yet (planAt hasn't arrived).
    SparInput out = Spar_Think(b, 1.0, 1.0f / 60.0f, s);
    EXPECT_FALSE(out.raise);
    EXPECT_FALSE(out.dodge);

    // Step forward until 1.6 s; should see exactly one raise and never a dodge.
    int raises = 0, dodges = 0;
    for (double t = 1.0 + 1.0 / 60.0; t <= 1.6; t += 1.0 / 60.0) {
        s.now = t;
        s.windUpStarted = false; // only the first call has the wind-up
        out = Spar_Think(b, t, 1.0f / 60.0f, s);
        if (out.raise) ++raises;
        if (out.dodge) ++dodges;
    }
    EXPECT_EQ(raises, 1);
    EXPECT_EQ(dodges, 0);

    // Second bot with pDodge=1: should dodge once, never raise.
    SparBot d;
    d.pol.pDodge = 1.0f;
    d.pol.pBlock = 0.0f;
    d.rng = 5;
    d.pos = { 0.0f, 0.0f, 0.0f };

    s.windUpStarted = true;
    SparInput out2 = Spar_Think(d, 1.0, 1.0f / 60.0f, s);
    EXPECT_FALSE(out2.dodge); // plan set but not yet executed

    int dodgeCount = 0, raiseCount = 0;
    for (double t = 1.0 + 1.0 / 60.0; t <= 1.6; t += 1.0 / 60.0) {
        s.now = t;
        s.windUpStarted = false;
        out2 = Spar_Think(d, t, 1.0f / 60.0f, s);
        if (out2.dodge) {
            ++dodgeCount;
            // dodgeDir must have zero y and unit length
            EXPECT_FLOAT_EQ(out2.dodgeDir.y, 0.0f);
            float len = std::sqrt(out2.dodgeDir.x * out2.dodgeDir.x + out2.dodgeDir.z * out2.dodgeDir.z);
            EXPECT_NEAR(len, 1.0f, 0.01f);
        }
        if (out2.raise) ++raiseCount;
    }
    EXPECT_EQ(dodgeCount, 1);
    EXPECT_EQ(raiseCount, 0);
}

TEST(Spar, SensesBeyondSixMetresAreEmpty) {
    Senses cur; cur.known = true; cur.phase = 2; cur.guardUp = true;
    SenseHistory h4, h10, hl;
    const Senses near4 = GymSensesFor(h4, cur, 1.0, 0.0f, 4.0f, false);
    EXPECT_TRUE(near4.known); EXPECT_EQ(near4.phase, 2); EXPECT_TRUE(near4.guardUp);
    const Senses far10 = GymSensesFor(h10, cur, 1.0, 0.0f, 10.0f, false);
    EXPECT_FALSE(far10.known); EXPECT_FALSE(far10.guardUp);
    EXPECT_TRUE(GymSensesFor(hl, cur, 1.0, 0.0f, 10.0f, true).known) << "legacy keeps the old every-distance senses";
}

TEST(Spar, HeavyOddsOneHoldsAHeavy) {
    // Every swing is held (heavyOdds 1), so the 2 s of swings must produce heavies.
    SparBot b;
    b.pol.heavyOdds = 1.0f;
    b.pol.swingPerSec = 60.0f;
    b.pol.faces = false;
    b.rng = 5;
    b.pos = { 0.0f, 0.0f, 0.0f };
    SparSense s;
    s.target = { 0.0f, 0.0f, 1.5f };
    s.dist = 1.5f;
    for (int i = 0; i < 240; ++i) {
        const double t = i * (1.0 / 60.0);
        s.now = t;
        Spar_Apply(b, t, 1.0f / 60.0f, Spar_Think(b, t, 1.0f / 60.0f, s));
    }
    EXPECT_GT(b.melee.heavies, 0);
}

TEST(Spar, StaminaFloorHoldsTheSwing) {
    // Same bot and same seed; only the floor differs. The pool is held at 10 stamina - a swing keeps draining it - so a floor
    // of 20 holds all 300 steps, and a floor of 0 lets the 60/s rate take them.
    auto swingsWith = [](float floor, int steps) {
        SparBot b;
        b.pol.staminaFloor = floor;
        b.pol.swingPerSec = 60.0f;
        b.rng = 5;
        SparSense s;
        s.target = { 0.0f, 0.0f, 1.5f };
        s.dist = 1.5f;
        for (int i = 0; i < steps; ++i) {
            const double t = i * (1.0 / 60.0);
            s.now = t;
            b.stamina = 10.0f;
            Spar_Apply(b, t, 1.0f / 60.0f, Spar_Think(b, t, 1.0f / 60.0f, s));
        }
        return b.swings;
    };
    EXPECT_EQ(swingsWith(20.0f, 300), 0);
    EXPECT_GT(swingsWith(0.0f, 300), 0);
}

TEST(Spar, KiterBacksOff) {
    // 0.9 of the sword's 2.0 m reach is 1.8 m; at 0.5 m it is too close, so it walks away from the target (+z).
    SparBot b;
    b.pol.spacing = 0.9f;
    b.pol.faces = false;
    b.pos = { 0.0f, 0.0f, 0.0f };
    SparSense s;
    s.target = { 0.0f, 0.0f, 0.5f };
    s.dist = 0.5f;
    EXPECT_LT(Spar_Think(b, 1.0, 1.0f / 60.0f, s).move.z, 0.0f);
}

TEST(Spar, TimingErrSpreadsThePlan) {
    // 200 wind-ups at the same instant: the answer is carried out at different times, never before it has noticed.
    float lo = 1e9f, hi = -1e9f;
    for (uint32_t seed = 1; seed <= 200; ++seed) {
        SparBot b;
        b.pol.timingErr = 0.2f;
        b.rng = seed;
        SparSense s;
        s.target = { 0.0f, 0.0f, 1.5f };
        s.dist = 1.5f;
        s.windUpStarted = true;
        s.windUp = 1.0f;
        s.now = 1.0;
        Spar_Think(b, 1.0, 1.0f / 60.0f, s);
        lo = std::min(lo, (float)b.planAt);
        hi = std::max(hi, (float)b.planAt);
        EXPECT_GE(b.planAt, b.noticeAt);
    }
    EXPECT_GT(hi - lo, 0.1f);
}

TEST(Gym, Deterministic) {
    ASSERT_NE(Creature_Spec("cave_scavenger"), nullptr);

    GymConfig cfg;
    cfg.fights = 20;
    cfg.seed = 7;

    auto run1 = Gym_RunAll(cfg);
    auto run2 = Gym_RunAll(cfg);

    ASSERT_EQ((int)run1.size(), 20);
    ASSERT_EQ((int)run2.size(), 20);

    // Every field must be equal between the two runs.
    for (int i = 0; i < 20; ++i) {
        EXPECT_EQ(run1[i].winner, run2[i].winner);
        EXPECT_EQ(run1[i].steps, run2[i].steps);
        for (int s = 0; s < 5; ++s) EXPECT_EQ(run1[i].strikes[s], run2[i].strikes[s]);
        for (int m = 0; m < (int)MoveKind::Count; ++m) EXPECT_EQ(run1[i].moves[m], run2[i].moves[m]);
        EXPECT_EQ(run1[i].botSwings, run2[i].botSwings);
        EXPECT_EQ(run1[i].botHits, run2[i].botHits);
    }

    // Summed strikes over the 20 fights > 0.
    int totalStrikes = 0;
    for (int i = 0; i < 20; ++i)
        for (int s = 0; s < 5; ++s) totalStrikes += run1[i].strikes[s];
    EXPECT_GT(totalStrikes, 0);

    // Summed moves[Light] > 0 and moves[Circle] > 0 (the Scavenger picker runs).
    int totalLight = 0, totalCircle = 0;
    for (int i = 0; i < 20; ++i) {
        totalLight += run1[i].moves[(int)MoveKind::Light];
        totalCircle += run1[i].moves[(int)MoveKind::Circle];
    }
    EXPECT_GT(totalLight, 0);
    EXPECT_GT(totalCircle, 0);

    // A different seed differs in at least one fight.
    cfg.seed = 8;
    auto run3 = Gym_RunAll(cfg);
    ASSERT_EQ((int)run3.size(), 20);
    bool differs = false;
    for (int i = 0; i < 20 && !differs; ++i) {
        if (run1[i].steps != run3[i].steps) { differs = true; break; }
        for (int s = 0; s < 5; ++s) if (run1[i].strikes[s] != run3[i].strikes[s]) { differs = true; break; }
        if (differs) break;
        for (int m = 0; m < (int)MoveKind::Count; ++m) if (run1[i].moves[m] != run3[i].moves[m]) { differs = true; break; }
    }
    EXPECT_TRUE(differs);
}

TEST(Gym, CunningSensesAreFilled) {
    ASSERT_NE(Creature_Spec("cave_scavenger"), nullptr);

    GymConfig cfg;
    cfg.fights = 12;
    cfg.seed = 11;
    cfg.group = 1;

    cfg.cunning = 0.0f;
    const auto a = Gym_RunAll(cfg);
    const auto a2 = Gym_RunAll(cfg);
    cfg.cunning = -1.0f; // the data row: cave_scavenger has cunning=0 on peaceful (0.4 normal, 0.7 hard: #3265)
    cfg.difficulty = 0;
    const auto d = Gym_RunAll(cfg);
    cfg.difficulty = -1;

    ASSERT_EQ((int)a.size(), 12);
    ASSERT_EQ((int)a2.size(), 12);
    ASSERT_EQ((int)d.size(), 12);

    // The override and the data row agree: the same fights, step for step and move for move.
    for (int i = 0; i < 12; ++i) {
        EXPECT_EQ(a[i].winner, a2[i].winner);
        EXPECT_EQ(a[i].steps, a2[i].steps);
        for (int m = 0; m < (int)MoveKind::Count; ++m) EXPECT_EQ(a[i].moves[m], a2[i].moves[m]);

        EXPECT_EQ(a[i].winner, d[i].winner);
        EXPECT_EQ(a[i].steps, d[i].steps);
        for (int m = 0; m < (int)MoveKind::Count; ++m) EXPECT_EQ(a[i].moves[m], d[i].moves[m]);
    }

    // A cunning creature reads the bot: at least one fight differs.
    cfg.cunning = 1.0f;
    const auto b = Gym_RunAll(cfg);
    ASSERT_EQ((int)b.size(), 12);
    bool differs = false;
    for (int i = 0; i < 12 && !differs; ++i) {
        if (a[i].winner != b[i].winner || a[i].steps != b[i].steps) { differs = true; break; }
        for (int m = 0; m < (int)MoveKind::Count; ++m) if (a[i].moves[m] != b[i].moves[m]) { differs = true; break; }
    }
    EXPECT_TRUE(differs);
}

TEST(Gym, StyleSwitchSwapsTheBotMidFight) {
    ASSERT_NE(Creature_Spec("cave_scavenger"), nullptr);

    GymConfig cfg;
    cfg.creature = "cave_scavenger";
    cfg.cunning = 1.0f;
    cfg.fights = 6;
    cfg.seed = 7;
    cfg.maxSeconds = 40.0f;
    cfg.styleSwitch = 4.0f; // s: the bot is a blocker until then, a dodger after

    const auto run1 = Gym_RunAll(cfg);
    const auto run2 = Gym_RunAll(cfg);

    ASSERT_EQ((int)run1.size(), 6);
    ASSERT_EQ((int)run2.size(), 6);

    // The switch changes the sim, so it must still be deterministic: the two runs agree fight by fight.
    for (int i = 0; i < 6; ++i) {
        EXPECT_EQ(run1[i].winner, run2[i].winner);
        EXPECT_EQ(run1[i].seconds, run2[i].seconds);
        for (int s = 0; s < 5; ++s) EXPECT_EQ(run1[i].strikes[s], run2[i].strikes[s]);
    }

    // Past the switch time the fight reached it; a fight ending before it never did; the switch does run.
    bool anySwitched = false;
    for (int i = 0; i < 6; ++i) {
        if (run1[i].seconds > 4.5) EXPECT_TRUE(run1[i].switched) << "fight " << i;
        if (run1[i].seconds < 3.5) EXPECT_FALSE(run1[i].switched) << "fight " << i;
        if (run1[i].switched) anySwitched = true;
    }
    EXPECT_TRUE(anySwitched);

    // styleSwitch = 0: today's policy, no fight switches.
    cfg.styleSwitch = 0.0f;
    const auto off = Gym_RunAll(cfg);
    ASSERT_EQ((int)off.size(), 6);
    for (int i = 0; i < 6; ++i) EXPECT_FALSE(off[i].switched) << "fight " << i;
}

TEST(Gym, HabitsSwitchOnlyChangesCunningFights) {
    ASSERT_NE(Creature_Spec("cave_scavenger"), nullptr);

    const bool prev = Creatures_Habits();

    GymConfig cfg;
    cfg.creature = "cave_scavenger";
    cfg.cunning = 0.0f;
    cfg.fights = 4;
    cfg.seed = 7;
    cfg.maxSeconds = 40.0f;

    Creatures_SetHabits(false);
    const auto off = Gym_RunAll(cfg);
    Creatures_SetHabits(true);
    const auto on = Gym_RunAll(cfg);
    Creatures_SetHabits(prev); // the asserts must see the world as it was

    ASSERT_EQ((int)off.size(), 4);
    ASSERT_EQ((int)on.size(), 4);

    // With cunning = 0 the picker reads no habits: the A/B flag changes nothing.
    for (int i = 0; i < 4; ++i) {
        EXPECT_EQ(off[i].winner, on[i].winner) << "fight " << i;
        EXPECT_EQ(off[i].seconds, on[i].seconds) << "fight " << i;
    }
}

TEST(Gym, TraceDoesNotChangeResults) {
    GymConfig cfg;
    cfg.fights = 3;
    cfg.seed = 7;

    const auto plain = Gym_RunAll(cfg);
    ASSERT_EQ((int)plain.size(), 3);

    std::vector<GymTraceRow> rows;
    cfg.trace = &rows;
    const auto traced = Gym_RunAll(cfg);
    ASSERT_EQ((int)traced.size(), 3);

    // Tracing only reads: every result field must match the plain run.
    for (int k = 0; k < 3; ++k) {
        EXPECT_EQ(traced[k].winner, plain[k].winner);
        EXPECT_EQ(traced[k].steps, plain[k].steps);
        for (int s = 0; s < 5; ++s) EXPECT_EQ(traced[k].strikes[s], plain[k].strikes[s]);
        EXPECT_EQ(traced[k].botSwings, plain[k].botSwings);
        EXPECT_EQ(traced[k].botHits, plain[k].botHits);
    }

    // Per fight: one row per step (traceEvery = 1), covering the whole fight.
    int totalSteps = 0;
    for (int k = 0; k < 3; ++k) {
        std::vector<GymTraceRow> v;
        for (const GymTraceRow& row : rows) if (row.fight == k) v.push_back(row);
        EXPECT_EQ((int)v.size(), plain[k].steps);
        EXPECT_EQ(v.front().step, 0);
        EXPECT_EQ(v.back().step, plain[k].steps - 1);
        int strikeRows = 0;
        for (const GymTraceRow& row : v) if (row.strike >= 0) ++strikeRows;
        int sum = 0;
        for (int s = 0; s < 5; ++s) sum += plain[k].strikes[s];
        EXPECT_EQ(strikeRows, sum);
        totalSteps += plain[k].steps;
    }
    EXPECT_EQ((int)rows.size(), totalSteps);
}

TEST(Gym, TraceEveryN) {
    GymConfig cfg;
    cfg.fights = 3;
    cfg.seed = 7;
    cfg.traceEvery = 4;

    const auto plain = Gym_RunAll(cfg);
    ASSERT_EQ((int)plain.size(), 3);

    std::vector<GymTraceRow> rows;
    cfg.trace = &rows;
    const auto traced = Gym_RunAll(cfg);
    ASSERT_EQ((int)traced.size(), 3);

    // Every fourth step (plus the forced last/KO steps): at least steps/4, at most steps/4 + 2 rows per fight.
    for (int k = 0; k < 3; ++k) {
        int n = 0;
        for (const GymTraceRow& row : rows) if (row.fight == k) ++n;
        EXPECT_GE(n, plain[k].steps / 4);
        EXPECT_LE(n, plain[k].steps / 4 + 2);
        EXPECT_EQ(traced[k].winner, plain[k].winner);
        EXPECT_EQ(traced[k].steps, plain[k].steps);
    }
}

TEST(Gym, SpeciesStatsFromData) {
    float h = 0, w = 0, r = 0;
    ASSERT_TRUE(Animals_SpeciesStats("cave_scavenger", h, w, r));
    EXPECT_GT(h, 0.0f);
    EXPECT_GT(r, w);
    // An unknown creature gives an empty Gym_RunAll result.
    GymConfig cfg;
    cfg.fights = 1;
    cfg.creature = "no_such_creature";
    EXPECT_TRUE(Gym_RunAll(cfg).empty());
}

TEST(Spar, BotLevelOneIsToday) {
    SparPolicy p;
    p.reactMin = 0.15f; p.reactMax = 0.35f; p.pDodge = 0.3f; p.pBlock = 0.5f;
    p.leadMin = 0.04f; p.leadMax = 0.40f; p.swingPerSec = 2.0f;

    // Level 1 (and anything above it) is the policy as written: today's bot, bit for bit.
    for (float level : { 1.0f, 1.7f }) {
        const SparPolicy q = Spar_PolicyAtLevel(p, level);
        EXPECT_EQ(q.reactMin, p.reactMin);
        EXPECT_EQ(q.reactMax, p.reactMax);
        EXPECT_EQ(q.pDodge, p.pDodge);
        EXPECT_EQ(q.pBlock, p.pBlock);
        EXPECT_EQ(q.swingPerSec, p.swingPerSec);
    }
}

TEST(Spar, BotLevelWeakens) {
    SparPolicy p;
    p.reactMin = 0.15f; p.reactMax = 0.35f; p.pDodge = 0.3f; p.pBlock = 0.5f;
    p.leadMin = 0.04f; p.leadMax = 0.40f; p.swingPerSec = 2.0f;

    // Half level: 0.3 s of slack on both ends of the reaction window, half the odds and half the swing rate.
    const SparPolicy half = Spar_PolicyAtLevel(p, 0.5f);
    EXPECT_NEAR(half.reactMin, p.reactMin + 0.3f, 1e-6f);
    EXPECT_NEAR(half.reactMax, p.reactMax + 0.3f, 1e-6f);
    EXPECT_NEAR(half.pDodge, 0.5f * p.pDodge, 1e-6f);
    EXPECT_NEAR(half.pBlock, 0.5f * p.pBlock, 1e-6f);
    EXPECT_NEAR(half.swingPerSec, 0.5f * p.swingPerSec, 1e-6f);

    // Below 0 behaves as 0: it never swings.
    const SparPolicy zero = Spar_PolicyAtLevel(p, -3.0f);
    EXPECT_EQ(zero.swingPerSec, 0.0f);
}

TEST(Gym, GymLevelOneSameFight) {
    ASSERT_NE(Creature_Spec("cave_scavenger"), nullptr);
    float h = 0, w = 0, r = 0;
    ASSERT_TRUE(Animals_SpeciesStats("cave_scavenger", h, w, r));

    GymConfig cfg;
    cfg.creatureHealth = h; // resolved from the species row, as Gym_RunAll does
    cfg.walk = w;
    cfg.run = r;

    const GymFight a = Gym_RunFight(*Creature_Spec("cave_scavenger"), cfg, 77);
    cfg.botLevel = 1.0f; // explicit: the same as the default
    const GymFight b = Gym_RunFight(*Creature_Spec("cave_scavenger"), cfg, 77);

    EXPECT_EQ(a.seconds, b.seconds);
    EXPECT_EQ(a.steps, b.steps);
    for (int s = 0; s < 5; ++s) EXPECT_EQ(a.strikes[s], b.strikes[s]);
}

// ---- (#3252) Squad attack tokens ----
TEST(Gym, SquadTokenCapHolds) {
    const CreatureSpec* real = Creature_Spec("cave_scavenger");
    ASSERT_NE(real, nullptr);
    float h = 0, w = 0, r = 0;
    ASSERT_TRUE(Animals_SpeciesStats("cave_scavenger", h, w, r));
    GymConfig cfg;
    cfg.creatureHealth = h; cfg.walk = w; cfg.run = r;
    cfg.group = 3;

    for (int tokens : { 1, 2 }) {
        CreatureSpec spec = *real;
        spec.squad = true; spec.squadTokens = tokens;
        int busy = 0; // the most of the 3 members ever in an attack at one step
        for (uint32_t seed = 1; seed <= 30; ++seed) {
            const GymFight f = Gym_RunFight(spec, cfg, seed);
            EXPECT_LE(f.peakBusy, tokens) << "tokens " << tokens << " seed " << seed;
            busy = std::max(busy, f.peakBusy);
        }
        EXPECT_GE(busy, 1); // the group did attack
    }
}

TEST(Gym, SquadOffIdentical) {
    const CreatureSpec* real = Creature_Spec("cave_scavenger");
    ASSERT_NE(real, nullptr);
    CreatureSpec off = *real; off.squad = false;
    CreatureSpec flanker = off;
    flanker.squadTokens = 1; flanker.squadFlankCircle = 9.0f; // inert while squad is false
    float h = 0, w = 0, r = 0;
    ASSERT_TRUE(Animals_SpeciesStats("cave_scavenger", h, w, r));
    GymConfig cfg;
    cfg.creatureHealth = h; cfg.walk = w; cfg.run = r;
    cfg.group = 3;
    // Squad off (forced here): the flanker's knobs change no fight.
    for (uint32_t seed : { 11u, 22u, 33u }) {
        const GymFight a = Gym_RunFight(off, cfg, seed);
        const GymFight b = Gym_RunFight(flanker, cfg, seed);
        ASSERT_EQ(a.steps, b.steps) << "seed " << seed;
        EXPECT_EQ(a.seconds, b.seconds) << "seed " << seed;
        for (int m = 0; m < (int)MoveKind::Count; ++m) EXPECT_EQ(a.moves[m], b.moves[m]) << "seed " << seed << " move " << m;
        for (int s = 0; s < 5; ++s) EXPECT_EQ(a.strikes[s], b.strikes[s]) << "seed " << seed << " strike " << s;
        EXPECT_EQ(a.stones, b.stones) << "seed " << seed;
    }
}

// ---- (#3249) Personality knobs in the gym ----
TEST(Gym, PersonalityDefaultIdentical) {
    const CreatureSpec* real = Creature_Spec("cave_scavenger");
    ASSERT_NE(real, nullptr);
    CreatureSpec bare = *real;
    bare.personalities.clear(); // no preset at all: the implicit neutral one
    float h = 0, w = 0, r = 0;
    ASSERT_TRUE(Animals_SpeciesStats("cave_scavenger", h, w, r));
    GymConfig cfg;
    cfg.creatureHealth = h; cfg.walk = w; cfg.run = r;
    // The neutral "default" preset (Knob_Mul is exactly 1 at 0.5) changes no fight.
    for (uint32_t seed : { 11u, 22u, 33u }) {
        const GymFight a = Gym_RunFight(*real, cfg, seed);
        const GymFight b = Gym_RunFight(bare, cfg, seed);
        ASSERT_EQ(a.steps, b.steps) << "seed " << seed;
        for (int m = 0; m < (int)MoveKind::Count; ++m) EXPECT_EQ(a.moves[m], b.moves[m]) << "seed " << seed << " move " << m;
        for (int s = 0; s < 5; ++s) EXPECT_EQ(a.strikes[s], b.strikes[s]) << "seed " << seed << " strike " << s;
    }
}

TEST(Gym, PersonalityForcedKnobsDiffer) {
    const CreatureSpec* c = Creature_Spec("cave_scavenger");
    ASSERT_NE(c, nullptr);
    float h = 0, w = 0, r = 0;
    ASSERT_TRUE(Animals_SpeciesStats("cave_scavenger", h, w, r));
    GymConfig cfg;
    cfg.creatureHealth = h; cfg.walk = w; cfg.run = r; cfg.knobsSet = true;
    auto strikes = [&](float aggression) {
        cfg.knobs = Knobs{ aggression, 0.5f, 0.5f, 0.5f };
        int light = 0, heavy = 0, feint = 0;
        for (uint32_t seed = 1; seed <= 6; ++seed) {
            const GymFight f = Gym_RunFight(*c, cfg, seed);
            light += f.moves[(int)MoveKind::Light]; heavy += f.moves[(int)MoveKind::Heavy]; feint += f.moves[(int)MoveKind::Feint];
        }
        return light + heavy + feint;
    };
    EXPECT_GT(strikes(1.0f), strikes(0.0f));
}
TEST(Gym, TraceRoundTrip) {
    // Run 2 fights with tracing enabled.
    GymConfig cfg;
    cfg.fights = 2;
    cfg.seed = 7;
    std::vector<GymTraceRow> rows;
    cfg.trace = &rows;
    const auto fights = Gym_RunAll(cfg);
    ASSERT_EQ((int)fights.size(), 2);

    // Write to CSV.
    const char* path = "gym_trace_test.csv";
    ASSERT_TRUE(Gym_TraceWrite(path, rows));

    // Read back.
    std::vector<GymTraceRow> back;
    ASSERT_TRUE(Gym_TraceRead(path, back));
    remove(path);

    // Same size.
    ASSERT_EQ(back.size(), rows.size());

    // Per row: fight, step, strike, cmove, cmotor, bphase equal; bx, cz, bhp, chp, cwind within 1e-3.
    for (size_t i = 0; i < rows.size(); ++i) {
        EXPECT_EQ(back[i].fight, rows[i].fight);
        EXPECT_EQ(back[i].step, rows[i].step);
        EXPECT_EQ(back[i].strike, rows[i].strike);
        EXPECT_EQ(back[i].reason, rows[i].reason); // (#3267)
        EXPECT_EQ(back[i].cmove, rows[i].cmove);
        EXPECT_EQ(back[i].cmotor, rows[i].cmotor);
        EXPECT_EQ(back[i].bphase, rows[i].bphase);
        EXPECT_NEAR(back[i].bx, rows[i].bx, 1e-3f);
        EXPECT_NEAR(back[i].cz, rows[i].cz, 1e-3f);
        EXPECT_NEAR(back[i].bhp, rows[i].bhp, 1e-3f);
        EXPECT_NEAR(back[i].chp, rows[i].chp, 1e-3f);
        EXPECT_NEAR(back[i].cwind, rows[i].cwind, 1e-3f);
    }

    // Reading a nonexistent file returns false.
    std::vector<GymTraceRow> x;
    EXPECT_FALSE(Gym_TraceRead("no_such_dir/none.csv", x));
}

TEST(Gym, TraceSummaryMatchesFight) {
    // Run 3 fights with tracing.
    GymConfig cfg;
    cfg.fights = 3;
    cfg.seed = 7;
    std::vector<GymTraceRow> rows;
    cfg.trace = &rows;
    const auto fights = Gym_RunAll(cfg);
    ASSERT_EQ((int)fights.size(), 3);

    // For each fight k, the summary's winner and steps match GymFight's; strikes equals the sum of strikes[0..4].
    for (int k = 0; k < 3; ++k) {
        GymTraceSummary s = Gym_TraceSummarise(rows, k);
        EXPECT_EQ(s.winner, fights[k].winner);
        EXPECT_EQ(s.steps, fights[k].steps);
        int sum = 0;
        for (int j = 0; j < 5; ++j) sum += fights[k].strikes[j];
        EXPECT_EQ(s.strikes, sum);
    }
}

// ---- (#3245) Gym fidelity ----
namespace {
GymConfig GymCfgFor(const char* id, int fights, uint32_t seed, float level, int group = 1) {
    GymConfig cfg;
    float h = 0, w = 0, r = 0;
    Animals_SpeciesStats(id, h, w, r);
    cfg.creature = id; cfg.fights = fights; cfg.seed = seed; cfg.botLevel = level; cfg.group = group;
    cfg.creatureHealth = h; cfg.walk = w; cfg.run = r;
    return cfg;
}
}

TEST(GymFidelity, HeavyHitInItsWindUpIsCancelled) {
    const CreatureSpec* c = Creature_Spec("cave_scavenger");
    ASSERT_NE(c, nullptr);
    const WeaponSpec two = Weapon_Spec(WeaponClass::TwoHanded), sword = Weapon_Spec(WeaponClass::Sword);
    GymBeast g;
    g.hp = g.maxHp = 40.0f; // poise max 5 + 0.4 x 40 = 21
    g.bs.heavy = true;
    ASSERT_TRUE(Motor_RequestAttack(g.bs.motor, 10.0, c->cooldown));
    MeleeState hit; hit.heavy = true;
    bool st = false;
    const float first = Gym_HitBeast(g, *c, 9.0f, hit, two, true, &st); // a heavy two-hander: 60 poise damage
    EXPECT_TRUE(st);
    EXPECT_FALSE(Motor_Winding(g.bs.motor));                            // its wind-up is gone: the strike never lands
    EXPECT_TRUE(Poise_Staggered(g.poise));
    GymBeast plain; plain.hp = plain.maxHp = 40.0f;
    MeleeState light;
    const float base = Gym_HitBeast(plain, *c, 9.0f, light, sword, false);
    const float bonus = Gym_HitBeast(g, *c, 9.0f, light, sword, true);  // the first hit on a staggered creature is x1.5
    EXPECT_GT(first, 0.0f);
    EXPECT_NEAR(bonus, base * 1.5f, 0.01f);
    // Poise off (the old gym): the same hit does not cancel it.
    GymBeast old;
    old.hp = old.maxHp = 40.0f;
    Motor_RequestAttack(old.bs.motor, 10.0, c->cooldown);
    Gym_HitBeast(old, *c, 9.0f, hit, two, false, &st);
    EXPECT_FALSE(st);
    EXPECT_TRUE(Motor_Winding(old.bs.motor));
    // Lights wear it: three sword hits (10 each) break 21.
    GymBeast w3;
    w3.hp = w3.maxHp = 40.0f;
    int broke = 0;
    for (int i = 0; i < 3; ++i) { Gym_HitBeast(w3, *c, 9.0f, light, sword, true, &st); if (st) broke = i + 1; }
    EXPECT_EQ(broke, 3);
}

TEST(GymFidelity, BotStaggersLikeThePlayer) {
    SparBot b; // unarmoured: 15 poise; a Scavenger's light hit (7 x 2.5) breaks it
    SparInput swing; swing.swing = true;
    Spar_Apply(b, 1.0, 1.0f / 60.0f, swing);
    ASSERT_EQ(b.melee.phase, MeleePhase::WindUp);
    EXPECT_EQ(Spar_Receive(b, 1.05, 7.0f, DamageType::Slash, true), StrikeResult::Hit);
    EXPECT_EQ(b.staggers, 1);
    Spar_Apply(b, 1.06, 1.0f / 60.0f, SparInput{});
    EXPECT_EQ(b.melee.phase, MeleePhase::Idle);                        // the wind-up broke
    // A two-handed wind-up has hyper-armour: the hit wears the poise but does not stagger.
    SparBot t; t.weapon = Weapon_Spec(WeaponClass::TwoHanded);
    Spar_Apply(t, 1.0, 1.0f / 60.0f, swing);
    EXPECT_EQ(Spar_Receive(t, 1.05, 7.0f, DamageType::Slash, true), StrikeResult::Hit);
    EXPECT_EQ(t.staggers, 0);
    Spar_Apply(t, 1.06, 1.0f / 60.0f, SparInput{});
    EXPECT_EQ(t.melee.phase, MeleePhase::WindUp);
}

TEST(GymFidelity, ShieldAndTurnFollowTheHeading) {
    SparBot b;
    EXPECT_TRUE(Spar_Faces(b, { 0.0f, 0.0f, 2.0f }));                  // heading 0 is +z
    EXPECT_FALSE(Spar_Faces(b, { 0.0f, 0.0f, -2.0f }));                // behind
    EXPECT_FALSE(Spar_Faces(b, { 2.0f, 0.0f, 0.2f }));                 // 85 degrees off: outside the wooden shield's 60
    EXPECT_TRUE(Spar_Faces(b, { 1.0f, 0.0f, 1.0f }));                  // 45 degrees: inside
    SparInput raise; raise.raise = true;
    Spar_Apply(b, 1.0, 1.0f / 60.0f, raise);
    EXPECT_EQ(Spar_Receive(b, 1.3, 7.0f, DamageType::Slash, true, Spar_Faces(b, { 0.0f, 0.0f, -2.0f })), StrikeResult::Hit); // from behind: not stopped
    SparBot f; Spar_Apply(f, 1.0, 1.0f / 60.0f, raise);
    EXPECT_EQ(Spar_Receive(f, 1.55, 7.0f, DamageType::Slash, true, Spar_Faces(f, { 0.0f, 0.0f, 2.0f })), StrikeResult::Blocked);
    // It turns at a finite rate; the old bot snaps.
    SparBot t;
    Spar_Turn(t, PI * 0.5f, 1.0f / 60.0f);
    EXPECT_NEAR(t.heading, t.pol.turnRate / 60.0f, 1e-4f);
    for (int i = 0; i < 59; ++i) Spar_Turn(t, PI * 0.5f, 1.0f / 60.0f);
    EXPECT_NEAR(t.heading, PI * 0.5f, 1e-4f);
    SparBot o; o.pol.faces = false;
    Spar_Turn(o, 1.0f, 1.0f / 60.0f);
    EXPECT_FLOAT_EQ(o.heading, 1.0f);
}

TEST(GymFidelity, AWindUpThatVanishesDropsThePlan) {
    SparBot b; b.pol.pBlock = 1.0f; b.pol.pDodge = 0.0f; b.pol.reactMin = b.pol.reactMax = 0.1f;
    SparSense s; s.dist = 1.5f; s.target = { 0.0f, 0.0f, 1.5f };
    s.windUpStarted = true; s.windUp = 0.5f; s.now = 1.0;
    Spar_Think(b, 1.0, 1.0f / 60.0f, s);
    ASSERT_NE(b.plan, 0);
    s.windUpStarted = false; s.windVisible = false; // the creature broke it off (a feint): nothing to see any more
    Spar_Think(b, 1.2, 1.0f / 60.0f, s);
    EXPECT_EQ(b.plan, 0);
    // The same plan with the wind-up still in view is carried out.
    SparBot c; c.pol = b.pol;
    s.windUpStarted = true; s.windVisible = true;
    Spar_Think(c, 1.0, 1.0f / 60.0f, s);
    s.windUpStarted = false;
    bool raised = false;
    for (double t = 1.0; t < 1.5; t += 1.0 / 60.0) raised = raised || Spar_Think(c, t, 1.0f / 60.0f, s).raise;
    EXPECT_TRUE(raised);
}

TEST(GymFidelity, AFeintCanBaitABlockOrDodge) {
    ASSERT_NE(Creature_Spec("cave_scavenger"), nullptr);
    int feints = 0, baited = 0;
    for (const GymFight& f : Gym_RunAll(GymCfgFor("cave_scavenger", 60, 11, 1.0f))) { feints += f.feints; baited += f.feintsBaited; }
    EXPECT_GT(feints, 0);
    EXPECT_GE(baited, 1);
    EXPECT_LT(baited, feints); // and not every feint: a bot that sees the wind-up end in time does not commit
}

TEST(GymFidelity, CircleCostsTheFacingBotSwings) {
    const CreatureSpec* base = Creature_Spec("cave_scavenger");
    ASSERT_NE(base, nullptr);
    CreatureSpec circler = *base, plain = *base;
    circler.mvCircle = 3.0f; circler.mvBack = 0.0f; circler.mvHeavy = 0.0f; circler.mvFeint = 0.0f;
    plain.mvCircle = 0.0f; plain.mvBack = 0.0f; plain.mvHeavy = 0.0f; plain.mvFeint = 0.5f; // still on the move picker, never circling
    auto rate = [&](const CreatureSpec& c, bool legacy) {
        GymConfig cfg = GymCfgFor("cave_scavenger", 1, 3, 1.0f);
        cfg.legacy = legacy;
        int sh = 0, st = 0;
        for (int i = 0; i < 80; ++i) { const GymFight f = Gym_RunFight(c, cfg, 1000u + (uint32_t)i); sh += f.strikes[0]; for (int s = 0; s < 4; ++s) st += f.strikes[s]; }
        return st ? (float)sh / (float)st : 0.0f; // the share of its strikes that land whole
    };
    const float newCirc = rate(circler, false), newFlat = rate(plain, false), oldCirc = rate(circler, true), oldFlat = rate(plain, true);
    // Against a bot that turns late and at a finite rate, circling lands more of its strikes (more get round the guard);
    // against the old bot, which always faced it, it gained less.
    EXPECT_GT(newCirc - newFlat, oldCirc - oldFlat + 0.03f);
}

TEST(GymFidelity, GroupArenaRunsToTheEnd) {
    ASSERT_NE(Creature_Spec("cave_scavenger"), nullptr);
    const std::vector<GymFight> a = Gym_RunAll(GymCfgFor("cave_scavenger", 30, 5, 0.5f, 3));
    ASSERT_EQ((int)a.size(), 30);
    int timeouts = 0, stones = 0;
    for (const GymFight& f : a) { if (f.winner == 0) ++timeouts; stones += f.stones; }
    EXPECT_EQ(timeouts, 0);
    EXPECT_GT(stones, 0);                                               // the thrower throws
    const std::vector<GymFight> b = Gym_RunAll(GymCfgFor("cave_scavenger", 30, 5, 0.5f, 3));
    for (size_t i = 0; i < a.size(); ++i) { EXPECT_EQ(a[i].steps, b[i].steps); EXPECT_EQ(a[i].stoneHits, b[i].stoneHits); }
}

// (#3265) Normal is the difficulty the gym was tuned at: asking for it changes nothing.
TEST(GymFidelity, DifficultyNormalIsTheDefault) {
    ASSERT_NE(Creature_Spec("cave_scavenger"), nullptr);
    const std::vector<GymFight> a = Gym_RunAll(GymCfgFor("cave_scavenger", 12, 7, 1.0f, 3));
    GymConfig cfg2 = GymCfgFor("cave_scavenger", 12, 7, 1.0f, 3);
    cfg2.difficulty = 1;
    const std::vector<GymFight> b = Gym_RunAll(cfg2);
    ASSERT_EQ(a.size(), b.size());
    for (size_t i = 0; i < a.size(); ++i) {
        EXPECT_EQ(a[i].winner, b[i].winner);
        EXPECT_EQ(a[i].steps, b[i].steps);
        for (int s = 0; s < 5; ++s) EXPECT_EQ(a[i].strikes[s], b[i].strikes[s]);
        EXPECT_EQ(a[i].botHealth, b[i].botHealth);
    }
}

// (#3265) Hard hits harder (x1.5 and a shorter reaction delay); the world's difficulty is put back after each run.
TEST(GymFidelity, DifficultyHardHitsHarderAndRestoresTheWorld) {
    ASSERT_NE(Creature_Spec("cave_scavenger"), nullptr);
    const int before = worldDifficulty;
    GymConfig cfg = GymCfgFor("cave_scavenger", 40, 9, 1.0f);
    cfg.difficulty = 1;
    const std::vector<GymFight> normal = Gym_RunAll(cfg);
    EXPECT_EQ(worldDifficulty, before);
    cfg.difficulty = 2;
    const std::vector<GymFight> hard = Gym_RunAll(cfg);
    EXPECT_EQ(worldDifficulty, before);
    ASSERT_EQ(normal.size(), 40u);
    ASSERT_EQ(hard.size(), 40u);
    float normalHp = 0.0f, hardHp = 0.0f;
    for (size_t i = 0; i < normal.size(); ++i) { normalHp += normal[i].botHealth; hardHp += hard[i].botHealth; }
    EXPECT_LT(hardHp, normalHp);
    cfg.difficulty = 0;
    EXPECT_EQ(Gym_RunAll(cfg).size(), 40u);
    EXPECT_EQ(worldDifficulty, before);
}

// ---- (#3246) The gym's roster draws ----
TEST(GymRoster, DrawnPerFightFromTheSeed) {
    // The cave scavenger's stats as the species data gives them (as GymCfgFor reads them).
    float h = 0, w = 0, r = 0;
    ASSERT_TRUE(Animals_SpeciesStats("cave_scavenger", h, w, r));
    auto cfgFor = [&](int set) {
        GymConfig cfg;
        cfg.creature = "cave_scavenger"; cfg.fights = 40; cfg.seed = 5;
        cfg.creatureHealth = h; cfg.walk = w; cfg.run = r;
        cfg.rosterTiers = 15; cfg.rosterSet = set;
        return cfg;
    };

    const std::vector<GymFight> a = Gym_RunAll(cfgFor(0));
    ASSERT_EQ((int)a.size(), 40);
    const std::vector<GymFight> b = Gym_RunAll(cfgFor(0));

    std::set<std::tuple<int, int, int>> cells;
    for (int i = 0; i < 40; ++i) {
        EXPECT_GE(a[i].style, 0); EXPECT_GE(a[i].tier, 0); EXPECT_GE(a[i].kit, 0);
        EXPECT_EQ(a[i].style, b[i].style); EXPECT_EQ(a[i].tier, b[i].tier); EXPECT_EQ(a[i].kit, b[i].kit);
        EXPECT_EQ(a[i].winner, b[i].winner);
        cells.insert(std::make_tuple(a[i].style, a[i].tier, a[i].kit));
        // The training set never draws the styles held out of it.
        EXPECT_NE((SparStyle)a[i].style, SparStyle::Kiter);
        EXPECT_NE((SparStyle)a[i].style, SparStyle::Counter);
    }
    EXPECT_GE((int)cells.size(), 3);

    // The held-out set draws from the held-out styles only.
    for (const GymFight& f : Gym_RunAll(cfgFor(1))) {
        EXPECT_TRUE(f.style == (int)SparStyle::Kiter || f.style == (int)SparStyle::Counter);
    }
}

TEST(GymRoster, NoRosterIsToday) {
    float h = 0, w = 0, r = 0;
    ASSERT_TRUE(Animals_SpeciesStats("cave_scavenger", h, w, r));
    auto cfgFor = [&h, &w, &r](bool setTheField) {
        GymConfig cfg;
        cfg.creature = "cave_scavenger"; cfg.fights = 20; cfg.seed = 7;
        cfg.creatureHealth = h; cfg.walk = w; cfg.run = r;
        if (setTheField) cfg.rosterTiers = 0; // the field set, the roster off
        return cfg;
    };

    const std::vector<GymFight> a = Gym_RunAll(cfgFor(true));
    const std::vector<GymFight> b = Gym_RunAll(cfgFor(false));
    ASSERT_EQ((int)a.size(), (int)b.size());
    for (size_t i = 0; i < a.size(); ++i) {
        EXPECT_EQ(a[i].style, -1); EXPECT_EQ(a[i].tier, -1); EXPECT_EQ(a[i].kit, -1);
        EXPECT_EQ(a[i].winner, b[i].winner);
        EXPECT_EQ(a[i].steps, b[i].steps);
        for (int s = 0; s < 5; ++s) EXPECT_EQ(a[i].strikes[s], b[i].strikes[s]);
    }
}

TEST(GymRoster, FixedEntryRunsEveryFight) {
    float h = 0, w = 0, r = 0;
    ASSERT_TRUE(Animals_SpeciesStats("cave_scavenger", h, w, r));
    const SparRosterEntry fixed{ SparStyle::Turtle, SparTier::Mid, SparKit::Spear };
    GymConfig cfg;
    cfg.creature = "cave_scavenger"; cfg.fights = 6; cfg.seed = 11;
    cfg.creatureHealth = h; cfg.walk = w; cfg.run = r;
    cfg.rosterTiers = 15; cfg.rosterFixed = &fixed;

    for (const GymFight& f : Gym_RunAll(cfg)) {
        EXPECT_EQ(f.style, (int)SparStyle::Turtle);
        EXPECT_EQ(f.tier, (int)SparTier::Mid);
        EXPECT_EQ(f.kit, (int)SparKit::Spear);
    }
}

TEST(GymFidelity, PlainStrikeIsDefended) {
    // (#3264) A creature with no move picker (the four non-light weights 0) strikes the plain way; the bot defends it like a light attack.
    float h = 0, w = 0, r = 0;
    ASSERT_TRUE(Animals_SpeciesStats("cave_scavenger", h, w, r));
    const SparRosterEntry fixed{ SparStyle::Turtle, SparTier::Competent, SparKit::SwordShield }; // SwordShield: the only kit with a shield, so blocks and parries can happen
    GymConfig cfg;
    cfg.creature = "cave_scavenger"; cfg.fights = 40; cfg.seed = 11;
    cfg.creatureHealth = h; cfg.walk = w; cfg.run = r;
    cfg.rosterTiers = 15; cfg.rosterFixed = &fixed;
    cfg.setSpec = "mv_light=1,mv_circle=0,mv_back=0,mv_heavy=0,mv_feint=0";
    int blocked = 0, parried = 0, total = 0;
    for (const GymFight& f : Gym_RunAll(cfg)) {
        blocked += f.strikes[(int)StrikeResult::Blocked];
        parried += f.strikes[(int)StrikeResult::Parried];
        for (int s = 0; s < 5; ++s) total += f.strikes[s];
    }
    EXPECT_GT(total, 20);
    EXPECT_GT(blocked + parried, 0) << "the bot defends plain strikes";
}

TEST(GymKitFight, KitRecordedPerFightFromTheSeed) {
    // kitMode=1: training kits, 12 fights
    {
        GymConfig cfg = GymCfgFor("cave_scavenger", 12, 42, 1.0f);
        cfg.kitMode = 1;
        auto run1 = Gym_RunAll(cfg);
        auto run2 = Gym_RunAll(cfg);
        ASSERT_EQ(run1.size(), 12u);
        ASSERT_EQ(run2.size(), 12u);
        std::set<std::string> names;
        for (size_t i = 0; i < run1.size(); ++i) {
            EXPECT_TRUE(run1[i].gymKitOn);
            std::string n1 = Gym_KitName(run1[i].gymKit);
            std::string n2 = Gym_KitName(run2[i].gymKit);
            EXPECT_EQ(n1, n2);
            EXPECT_FALSE(Gym_KitHeldOut(run1[i].gymKit));
            names.insert(n1);
        }
        EXPECT_GE((int)names.size(), 3);
    }
    // kitMode=2: held-out kits only
    {
        GymConfig cfg = GymCfgFor("cave_scavenger", 12, 42, 1.0f);
        cfg.kitMode = 2;
        auto fights = Gym_RunAll(cfg);
        ASSERT_EQ(fights.size(), 12u);
        for (const GymFight& f : fights) {
            EXPECT_TRUE(Gym_KitHeldOut(f.gymKit));
        }
    }
    // kitMode=0: no kit
    {
        GymConfig cfg = GymCfgFor("cave_scavenger", 5, 42, 1.0f);
        cfg.kitMode = 0;
        auto fights = Gym_RunAll(cfg);
        ASSERT_EQ(fights.size(), 5u);
        for (const GymFight& f : fights) {
            EXPECT_FALSE(f.gymKitOn);
        }
    }
}

TEST(GymKitFight, SensesCarryTheKitClass) {
    for (WeaponClass wc : { WeaponClass::Spear, WeaponClass::TwoHanded, WeaponClass::Knife, WeaponClass::Mace, WeaponClass::Sword, WeaponClass::Axe }) {
        SparBot b;
        Gym_KitEquip(b, GymKit{ wc, false, 0.0f, 0 }, 9.0f);
        EXPECT_EQ(SparBot_Class(b), wc);
    }
    SparBot b;
    Gym_KitEquip(b, GymKit{ WeaponClass::Sword, true, 0.0f, 0 }, 9.0f);
    EXPECT_TRUE(b.shield != nullptr);
}

TEST(GymKitFight, EfficacyBacksOffUnderArmour) {
    // No armour: efficacyMin == 1.0f for every fight with hitsNoted > 0
    {
        const GymKit noArmour{ WeaponClass::Sword, false, 0.0f, 0 };
        GymConfig cfg = GymCfgFor("cave_scavenger", 30, 3, 1.0f);
        cfg.kitMode = 3;
        cfg.kitFixed = &noArmour;
        auto fights = Gym_RunAll(cfg);
        ASSERT_EQ(fights.size(), 30u);
        for (const GymFight& f : fights) {
            if (f.hitsNoted > 0) {
                EXPECT_FLOAT_EQ(f.efficacyMin, 1.0f);
            }
        }
    }
    // Armour 6: at least one fight has hitsNoted > 0 and efficacyMin < 0.8f
    {
        const GymKit armoured{ WeaponClass::Sword, false, 6.0f, 0 };
        GymConfig cfg = GymCfgFor("cave_scavenger", 30, 3, 1.0f);
        cfg.kitMode = 3;
        cfg.kitFixed = &armoured;
        auto fights = Gym_RunAll(cfg);
        ASSERT_EQ(fights.size(), 30u);
        bool found = false;
        for (const GymFight& f : fights) {
            if (f.hitsNoted > 0 && f.efficacyMin < 0.8f) { found = true; break; }
        }
        EXPECT_TRUE(found) << "with armour 6, some fight should have efficacyMin < 0.8f";
    }
}

TEST(GymKitFight, EfficacyFedWithoutKit) {
    // kitMode=0, not legacy: efficacy is fed without a kit
    {
        GymConfig cfg = GymCfgFor("cave_scavenger", 30, 3, 1.0f);
        cfg.kitMode = 0;
        cfg.legacy = false;
        auto fights = Gym_RunAll(cfg);
        ASSERT_EQ(fights.size(), 30u);
        bool found = false;
        for (const GymFight& f : fights) {
            if (f.hitsNoted > 0 && f.efficacyMin < 1.0f) { found = true; break; }
        }
        EXPECT_TRUE(found) << "some fight should have hitsNoted > 0 and efficacyMin < 1.0f";
    }
    // kitMode=0, legacy: efficacy is not fed
    {
        GymConfig cfg = GymCfgFor("cave_scavenger", 30, 3, 1.0f);
        cfg.kitMode = 0;
        cfg.legacy = true;
        auto fights = Gym_RunAll(cfg);
        ASSERT_EQ(fights.size(), 30u);
        for (const GymFight& f : fights) {
            EXPECT_EQ(f.hitsNoted, 0);
            EXPECT_FLOAT_EQ(f.efficacyMin, 1.0f);
        }
    }
}

// (#3282) The gym bot shoots its ranged kit: headless, a simple model.
TEST(GymKitFight, ShootersShoot) {
    auto runWith = [&](uint8_t ranged) {
        const GymKit kitFixed{ WeaponClass::Knife, false, 0.0f, ranged };
        GymConfig cfg = GymCfgFor("cave_scavenger", 20, 3, 1.0f);
        cfg.kitMode = 3;
        cfg.kitFixed = &kitFixed;
        const std::vector<GymFight> fights = Gym_RunAll(cfg);
        int shots = 0, hits = 0;
        for (const GymFight& f : fights) { shots += f.botShots; hits += f.botShotHits; }
        return std::make_pair(shots, hits);
    };
    {
        const auto r = runWith(2); // bow
        EXPECT_GT(r.first, 0);
        EXPECT_GT(r.second, 0);
    }
    {
        const auto r = runWith(0); // none
        EXPECT_EQ(r.first, 0);
    }
    {
        const auto r = runWith(1); // sling
        EXPECT_GT(r.first, 0);
    }
}

// (#3282) A kit replaces the roster: with both on, the roster is ignored.
TEST(GymKitFight, KitReplacesRoster) {
    const GymKit k{ WeaponClass::Knife, false, 0.0f, 0 };
    GymConfig cfg = GymCfgFor("cave_scavenger", 6, 3, 1.0f);
    cfg.rosterTiers = 15;
    cfg.kitMode = 3;
    cfg.kitFixed = &k;
    const std::vector<GymFight> fights = Gym_RunAll(cfg);
    ASSERT_EQ(fights.size(), 6u);
    for (const GymFight& f : fights) {
        EXPECT_TRUE(f.gymKitOn);
        EXPECT_LT(f.style, 0) << "the roster is ignored when a kit is on";
    }
}

// (#3251) A kit on top of the roster: the roster keeps the cell's style and tier, the kit takes the gear, melee only.
TEST(GymKitFight, KitOnRosterMeleeOnly) {
    // kitMelee: nothing is ever shot, and every fight still carries a roster cell.
    {
        GymConfig cfg = GymCfgFor("cave_scavenger", 12, 42, 1.0f);
        cfg.rosterTiers = 15;
        cfg.rosterSet = 0;
        cfg.kitMode = 1;
        cfg.kitOnRoster = true;
        cfg.kitMelee = true;
        const std::vector<GymFight> fights = Gym_RunAll(cfg);
        ASSERT_EQ(fights.size(), 12u);
        for (const GymFight& f : fights) {
            EXPECT_TRUE(f.gymKitOn);
            EXPECT_EQ(f.gymKit.ranged, 0);
            EXPECT_GE(f.style, 0);
            EXPECT_GE(f.tier, 0);
            EXPECT_EQ(f.botShots, 0);
        }
    }
    // kitMelee off: the same draw still hands out its ranged (kitMode 1 draws 0..2), so some fight carries one.
    {
        GymConfig cfg = GymCfgFor("cave_scavenger", 40, 42, 1.0f);
        cfg.rosterTiers = 15;
        cfg.rosterSet = 0;
        cfg.kitMode = 1;
        cfg.kitOnRoster = true;
        cfg.kitMelee = false;
        const std::vector<GymFight> fights = Gym_RunAll(cfg);
        ASSERT_EQ(fights.size(), 40u);
        bool ranged = false;
        for (const GymFight& f : fights) if (f.gymKit.ranged != 0) { ranged = true; break; }
        EXPECT_TRUE(ranged) << "no ranged kit among the 40 fights of seed 42";
    }
}
#endif
