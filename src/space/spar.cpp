// The sparring bot (#3093): see spar.h.
#include "spar.h"
#include "animals.h"

#include <raymath.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <cstdlib>

using namespace SparTune;

bool Spar_Winded(const SparBot& b, double now) { return now < b.windedUntil; }

MeleeStep Spar_Apply(SparBot& b, double now, float dt, const SparInput& in) {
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
    const MeleeStep o = Melee_Step(b.melee, b.weapon, mi, dt);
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
    Vector3 move = in.move * speed;
    if (now - b.dodgeStart < DefenseTune::kDodgeTime) move = b.dodgeDir * (DefenseTune::kDodgeDistance / DefenseTune::kDodgeTime);
    b.pos = Vector3Add(b.pos, Vector3Scale(move, dt));
    return o;
}

StrikeResult Spar_Receive(SparBot& b, double now, float amount, DamageType type, bool parryable) {
    if (now < b.invulnUntil) return StrikeResult::Dodged; // the dodge's invulnerability
    if (b.blocking && parryable && !b.parryLanded && b.shield && now >= b.blockStartedAt &&
        now - b.blockStartedAt <= b.shield->parryWindow + 1e-6f) {
        b.parryLanded = true; // one parry per raise
        ++b.parries;
        return StrikeResult::Parried; // stopped whole: no damage, no stamina
    }
    StrikeResult result = StrikeResult::Hit;
    if (b.blocking && b.shield) {
        const float stopped = amount * b.shield->stops;
        const float cost = stopped * kBlockCostPerDamage;
        if (b.stamina >= cost) {
            amount -= stopped;
            result = StrikeResult::Blocked;
            ++b.blocks;
        } else {
            b.blocking = false; // the guard breaks: the rest lands whole
        }
        b.stamina = std::max(0.0f, b.stamina - cost);
        b.staminaUsedAt = now;
        if (b.stamina <= 0.0f) b.windedUntil = now + DefenseTune::kWindedTime;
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
    }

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

    // (4) Movement toward target when out of close range.
    if (s.dist > b.weapon.reach * 0.8f) {
        Vector3 dir = Vector3Subtract(s.target, b.pos);
        dir.y = 0.0f;
        float len = Vector3Length(dir);
        if (len > 1e-6f) out.move = Vector3Scale(dir, 1.0f / len);
    }

    // (5) Swing when in reach, idle, and no pending plan.
    if (s.dist <= b.weapon.reach && b.melee.phase == MeleePhase::Idle && b.plan == 0 &&
        Move_Rand01(b.rng) < b.pol.swingPerSec * dt) {
        out.swing = true;
    }

    return out;
}

// ---- The gym ----

GymFight Gym_RunFight(const CreatureSpec& c, const GymConfig& cfg, uint32_t fightSeed) {
    const float dt = 1.0f / 60.0f;

    // Bot setup.
    SparBot bot;
    bot.pos = { 0.0f, 0.0f, 0.0f };
    bot.rng = fightSeed | 1u;
    bot.baseDamage = cfg.botBaseDamage;
    bot.pol = Spar_PolicyAtLevel(cfg.policy, cfg.botLevel);

    // Creature setup.
    Vector3 cpos = { 0.0f, 0.0f, 6.0f };
    float hp = cfg.creatureHealth;
    BrainState bs;
    Brain_SeedFromId(bs, (uint64_t)fightSeed | 1ull);
    double stunUntil = -1.0;
    bool hurtFlag = false;
    float windLen = c.windUp; // the current wind-up length (s), updated when a wind-up starts

    GymFight result;
    result.botHealth = 100.0f;
    result.creatureHealth = hp;
    result.botStaminaMin = 100.0f;

    const int maxSteps = (int)(cfg.maxSeconds * 60.0f);

    for (int i = 0; i < maxSteps; ++i) {
        const double now = i * (1.0 / 60.0);
        const float dist = Vector3Distance(bot.pos, cpos);
        const bool stunned = now < stunUntil; // the trace reads the stun as it stands before the brain runs

        // --- Creature brain ---
        BrainOut o;
        if (now < stunUntil) {
            Motor_Cancel(bs.motor);
            // o stays default
        } else {
            BrainInput bi;
            bi.now = now;
            bi.health01 = hp / cfg.creatureHealth;
            bi.daylight = true;
            bi.self = cpos;

            Percept p;
            p.id = 1;
            p.pos = bot.pos;
            p.dist = dist;
            p.faction = Faction_Player();
            p.seen = true;
            p.heard = true;
            bi.others = { p };

            if (hurtFlag) {
                bi.hurt = true;
                bi.hurtBy = 1;
                bi.hurtFrom = bot.pos;
                hurtFlag = false;
            }

            bi.targetSwinging = (bot.melee.phase != MeleePhase::Idle && dist < 6.0f);

            o = Brain_Step(bs, c, bi, dt);
        }

        // --- Creature movement ---
        if (o.picked) ++result.moves[(int)o.moveKind];

        if (o.move) {
            Vector3 dir = Vector3Subtract(bot.pos, cpos);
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
            cpos = Vector3Add(cpos, Vector3Scale(dir, step));
        }

        // --- Creature strike ---
        int strikeCode = -1; // the trace: the strike this step (-1 none, 0..3 StrikeResult, 4 missed)
        if (o.strike) {
            if (dist <= c.reach + 0.4f) {
                float dmg = c.damage * (o.heavy ? c.heavyDamage : 1.0f);
                StrikeResult r = Spar_Receive(bot, now, dmg, c.type, true);
                ++result.strikes[(int)r];
                strikeCode = (int)r;
                Move_NoteStrike(bs.mem, r);
                if (r == StrikeResult::Parried) {
                    stunUntil = now + 2.0;
                    Motor_Cancel(bs.motor);
                }
            } else {
                ++result.strikes[4]; // missed out of reach
                strikeCode = 4;
            }
        }

        // --- Bot ---
        SparSense sense;
        sense.target = cpos;
        sense.dist = dist;
        sense.windUpStarted = o.windUpStarted;
        sense.windUp = o.windUp;
        sense.now = now;

        SparInput in = Spar_Think(bot, now, dt, sense);
        MeleeStep m = Spar_Apply(bot, now, dt, in);

        result.botStaminaMin = std::min(result.botStaminaMin, bot.stamina);

        // Bot hit on creature.
        bool botHit = false;
        if (m.sweeping && dist <= bot.weapon.reach && !Melee_Struck(bot.melee, 2)) {
            bot.melee.struck.push_back(2);
            hp -= Damage_Apply(Melee_Damage(bot.baseDamage, bot.melee), bot.weapon.type, c.resist);
            ++result.botHits;
            hurtFlag = true;
            botHit = true;
        }

        if (o.windUpStarted) windLen = o.windUp; // trace: the wind-up this step started runs o.windUp from here on (every step, traced or not)

        // Trace row (read-only): every traceEvery steps, plus the last step and either side's last step.
        if (cfg.trace && (i % std::max(1, cfg.traceEvery) == 0 || i == maxSteps - 1 || hp <= 0.0f || bot.health <= 0.0f)) {
            GymTraceRow row;
            row.fight = cfg.fightNo;
            row.step = i;
            row.bx = bot.pos.x;
            row.bz = bot.pos.z;
            row.bhead = atan2f(cpos.x - bot.pos.x, cpos.z - bot.pos.z); // toward the creature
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
            row.cx = cpos.x;
            row.cz = cpos.z;
            row.chead = atan2f(bot.pos.x - cpos.x, bot.pos.z - cpos.z); // toward the bot
            row.chp = hp;
            row.cwind = o.strike ? 1.0f : Motor_Winding(bs.motor) ? std::clamp((float)((now - bs.motor.windUpAt) / std::max(0.1f, windLen)), 0.0f, 1.0f) : 0.0f;
            row.cmove = (int)bs.move;
            row.cmotor = (int)Motor_Phase(bs.motor, now, c.cooldown);
            row.cheavy = bs.heavy;
            row.cfeint = o.feint;
            row.cstun = stunned;
            row.strike = strikeCode;
            cfg.trace->push_back(row);
        }

        ++result.steps;

        // Win/loss checks.
        if (hp <= 0.0f) { result.winner = 1; break; }
        if (bot.health <= 0.0f) { result.winner = 2; break; }
    }

    result.seconds = result.steps / 60.0;
    result.botSwings = bot.swings;
    result.botHealth = bot.health;
    result.creatureHealth = hp;

    return result;
}

std::vector<GymFight> Gym_RunAll(const GymConfig& cfg) {
    const CreatureSpec* c = Creature_Spec(cfg.creature);
    if (!c) return {};

    // Resolve creature stats from the species data when the config says 0 (take from animals.txt).
    float h, w, ru;
    if (!Animals_SpeciesStats(cfg.creature, h, w, ru)) return {};

    GymConfig r = cfg;
    if (r.creatureHealth <= 0.0f) r.creatureHealth = h;
    if (r.walk <= 0.0f) r.walk = w;
    if (r.run <= 0.0f) r.run = ru;

    std::vector<GymFight> out;
    out.reserve(r.fights);
    for (int i = 0; i < r.fights; ++i) {
        r.fightNo = i; // the trace rows carry the fight number
        uint32_t fightSeed = r.seed * 2654435761u + (uint32_t)i * 40503u + 1u;
        out.push_back(Gym_RunFight(*c, r, fightSeed));
    }
    return out;
}

// ---- Trace CSV IO ----

static const char* kTraceHeader = "fight,step,bx,bz,bhead,bhp,bstam,bswing,bphase,bblock,bdodge,bhit,cx,cz,chead,chp,cwind,cmove,cmotor,cheavy,cfeint,cstun,strike";

bool Gym_TraceWrite(const char* path, const std::vector<GymTraceRow>& rows) {
    FILE* f = fopen(path, "w");
    if (!f) return false;

    fprintf(f, "%s\n", kTraceHeader);
    for (const GymTraceRow& r : rows) {
        fprintf(f, "%d,%d,%.6g,%.6g,%.6g,%.6g,%.6g,%.6g,%d,%d,%d,%d,%.6g,%.6g,%.6g,%.6g,%.6g,%d,%d,%d,%d,%d,%d\n",
            r.fight, r.step,
            r.bx, r.bz, r.bhead, r.bhp, r.bstam, r.bswing,
            r.bphase, r.bblock, r.bdodge, r.bhit,
            r.cx, r.cz, r.chead, r.chp, r.cwind,
            r.cmove, r.cmotor, r.cheavy, r.cfeint, r.cstun,
            r.strike);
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

    if (strcmp(p, kTraceHeader) != 0) {
        fclose(f);
        rows.clear();
        return false;
    }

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

        // 23 fields in header order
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
        ok = ok && parseField(&cur, true, true, &r.strike);

        if (!ok) {
            fclose(f);
            rows.clear();
            return false;
        }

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
        } else if (!strcmp(argv[i], "--gym-trace") && i + 1 < argc) {
            tracePath = argv[++i];
        } else if (!strcmp(argv[i], "--gym-trace-every") && i + 1 < argc) {
            cfg.traceEvery = std::max(1, atoi(argv[++i]));
        }
    }

    std::vector<GymTraceRow> rows;
    if (!tracePath.empty()) cfg.trace = &rows;

    auto t0 = std::chrono::steady_clock::now();
    std::vector<GymFight> fights = Gym_RunAll(cfg);
    auto t1 = std::chrono::steady_clock::now();

    if (fights.empty()) {
        printf("gym: unknown creature '%s'\n", cfg.creature.c_str());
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

        printf("gym: fight %zu winner=%s t=%.2fs strikes hit=%d dodged=%d parried=%d blocked=%d missed=%d moves approach=%d light=%d circle=%d back=%d heavy=%d feint=%d botswings=%d bothits=%d bot_hp=%.1f creature_hp=%.1f\n",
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
            f.creatureHealth);
    }

    double wall = std::chrono::duration<double>(t1 - t0).count();
    double speed = (wall > 0.0) ? (totalSim / wall) : 0.0;

    printf("gym: %zu fights bot=%d creature=%d timeout=%d sim=%.1fs wall=%.3fs speed=%.0fx\n",
        fights.size(), botWins, creatureWins, timeouts, totalSim, wall, speed);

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
#endif
