// creatures/gym-replay (#3237): a gym fight (#3093) played back in real time, so training progress can be watched as video.
// The gym runs fights headless at ~100,000x real time; this scenario plays their trace (spar.h GymTraceRow, written by
// `game --gym N --gym-trace file.csv`, or run in-process here: 3 seeded fights) on a flat sandbox arena. The creature is the
// real cave scavenger's avatar (its torch arm rises with the wind-up), the bot a humanoid avatar (its swing, a raised shield
// for a block, a crouch for a dodge). A text overlay names each fighter's move or defence, health and stamina; the camera
// keeps both in a side view and never sits in a model. The check: the replayed fight reports the trace's winner and strike count.
// Env: RAYLIBGAME_GYM_TRACE=<csv> plays that trace instead; RAYLIBGAME_GYM_FIGHTS (3), RAYLIBGAME_GYM_SEED (the gym seed, 3),
// RAYLIBGAME_GYM_SPEED (playback speed, 1). Capture: the `capture` skill with --scenario creatures/gym-replay.
#include "scenario.h"
#include "animals.h"
#include "avatar.h"
#include "creatures.h"
#include "player.h"
#include "scene.h"
#include "spar.h"
#include "world.h"
#include <raymath.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>

namespace {
constexpr double kLeadIn = 2.0, kHold = 3.0; // s of walk-in shown before the first wind-up; s the result stays up

struct Replay {
    std::vector<GymTraceRow> rows;
    std::vector<GymFight> fights;      // in-process runs only: the gym's own results
    std::vector<size_t> first;         // first row of each fight; first.back() = rows.size()
    int fight = 0;                     // playing
    size_t cur = 0;                    // the row at or before the playhead
    double play = 0.0;                 // sim step (fractional) of the playhead within the fight
    double hold = -1.0;                // >= 0: the fight is over, seconds of the result shown
    double speed = 1.0, lastT = 0.0;
    int strikes = 0;                   // strikes passed so far (rows with strike >= 0)
    float maxChp = 1.0f;
    Vector3 O{}, X{}, Z{};             // arena origin (body-local ground point) and the two ground axes (unit, tangent)
    float camAng = 0.0f, camDist = 7.0f;
    Vector3 camMid{};                  // arena xz of the camera's focus (x, 0, z)
    bool camInit = false;
    float flashT = 0.0f; std::string flash;
    Vector2 prevB{}, prevC{}; Vector2 velB{}, velC{}; bool havePrev = false;
    Scene* world = nullptr;
    // What the overlay shows (set each frame from the row).
    GymTraceRow shown;
    bool fromFile = false;
    int passed = 0;
    // (#3240) When the pose events last happened (sim steps): the scavenger's strike and the hits and parries each takes.
    double cStrikeAt = -1e9, cHitAt = -1e9, bHitAt = -1e9, bParryAt = -1e9, bRecAt = -1e9;
    int bPrevPhase = 0;
} R;

Vector3 Ground(ScenarioCtx& c, Vector3 dirNotUnit) {
    const Vector3 dir = Vector3Normalize(dirNotUnit);
    return Vector3Scale(dir, c.field->radius + c.field->elevation(dir));
}
Vector3 ArenaPoint(ScenarioCtx& c, float x, float z) { return Ground(c, Vector3Add(R.O, Vector3Add(Vector3Scale(R.X, x), Vector3Scale(R.Z, z)))); }
Vector3 Tangent(Vector3 p, float x, float z) { // a direction in the arena frame as a unit tangent at p (body-local)
    Vector3 d = Vector3Add(Vector3Scale(R.X, x), Vector3Scale(R.Z, z));
    const Vector3 u = Vector3Normalize(p);
    d = Vector3Subtract(d, Vector3Scale(u, Vector3DotProduct(d, u)));
    return Vector3Normalize(d);
}
float Wrap(float a) { while (a > PI) a -= 2.0f * PI; while (a < -PI) a += 2.0f * PI; return a; }

const char* StrikeName(int s) {
    static const char* const n[] = { "HIT", "DODGED", "PARRIED", "BLOCKED", "MISSED (out of reach)" };
    return s >= 0 && s <= 4 ? n[s] : "";
}

size_t FightEnd(int f) { return R.first[f + 1]; }
double FirstWindUpStep(int f) { // the walk-in before it is skipped
    for (size_t i = R.first[f]; i < FightEnd(f); ++i) if (R.rows[i].cmotor == (int)MotorPhase::WindUp) return R.rows[i].step;
    return 0.0;
}
void Consume(size_t i) { // a row passed by the playhead
    const GymTraceRow& r = R.rows[i];
    if (r.strike >= 0) R.cStrikeAt = r.step;
    if (r.strike == 0) R.bHitAt = r.step;   // HIT: the bot takes it
    if (r.strike == 2) R.bParryAt = r.step; // PARRIED
    if (r.bhit) R.cHitAt = r.step;
    if (r.strike >= 0) {
        ++R.strikes;
        R.flash = std::string("scavenger ") + (r.cheavy ? "heavy " : "") + "strike: " + StrikeName(r.strike);
        R.flashT = 1.6f;
    } else if (r.bhit) { R.flash = "bot hits the scavenger"; R.flashT = 1.2f; }
    else if (r.cfeint) { R.flash = "scavenger FEINT (no strike)"; R.flashT = 1.2f; }
}
void StartFight(int f) {
    R.fight = f; R.hold = -1.0; R.strikes = 0; R.havePrev = false;
    R.cStrikeAt = R.cHitAt = R.bHitAt = R.bParryAt = R.bRecAt = -1e9; R.bPrevPhase = 0;
    R.cur = R.first[f];
    R.maxChp = std::max(1.0f, R.rows[R.cur].chp);
    const double start = std::max(0.0, FirstWindUpStep(f) - kLeadIn * 60.0);
    while (R.cur + 1 < FightEnd(f) && R.rows[R.cur + 1].step <= start) { ++R.cur; Consume(R.cur); }
    R.play = start;
    R.flashT = 0.0f;
}

// Lerped arena positions between this row and the next (a trace sampled every N steps).
void Positions(Vector2& b, Vector2& cr, float& bh, float& ch) {
    const GymTraceRow& r = R.rows[R.cur];
    float k = 0.0f;
    if (R.cur + 1 < FightEnd(R.fight)) {
        const GymTraceRow& n = R.rows[R.cur + 1];
        if (n.step > r.step) k = std::clamp((float)((R.play - r.step) / (n.step - r.step)), 0.0f, 1.0f);
        b = { r.bx + (n.bx - r.bx) * k, r.bz + (n.bz - r.bz) * k };
        cr = { r.cx + (n.cx - r.cx) * k, r.cz + (n.cz - r.cz) * k };
    } else { b = { r.bx, r.bz }; cr = { r.cx, r.cz }; }
    bh = r.bhead; ch = r.chead;
}

AvatarState MakeAvatar(ScenarioCtx& c, uint32_t session, Vector2 at, float heading, Vector2 vel) {
    const Vector3 p = ArenaPoint(c, at.x, at.y);
    const Vector3 u = Vector3Normalize(p);
    AvatarState a;
    a.session = session;
    a.position = c.world.renderOrigin + DVec3(c.body->toWorld(p));
    a.up = c.body->dirToWorld(u);
    a.facing = c.body->dirToWorld(Tangent(p, sinf(heading), cosf(heading)));
    a.velocity = c.body->dirToWorld(Tangent(p, vel.x, vel.y));
    a.velocity = Vector3Scale(a.velocity, Vector2Length(vel));
    return a;
}

void Place(ScenarioCtx& c, float dt) {
    const GymTraceRow& r = R.rows[R.cur];
    Vector2 b, cr; float bh, ch;
    Positions(b, cr, bh, ch);
    if (R.havePrev && dt > 1e-4f) { // speed for the gait, a little smoothed
        const Vector2 vb = { (b.x - R.prevB.x) / dt, (b.y - R.prevB.y) / dt }, vc = { (cr.x - R.prevC.x) / dt, (cr.y - R.prevC.y) / dt };
        R.velB = { R.velB.x + (vb.x - R.velB.x) * 0.3f, R.velB.y + (vb.y - R.velB.y) * 0.3f };
        R.velC = { R.velC.x + (vc.x - R.velC.x) * 0.3f, R.velC.y + (vc.y - R.velC.y) * 0.3f };
    } else { R.velB = {}; R.velC = {}; }
    R.prevB = b; R.prevC = cr; R.havePrev = true;
    auto& list = Avatar_TestAvatars();
    list.clear();
    AvatarState bot = MakeAvatar(c, 3237001u, b, bh, R.velB);
    bot.held = r.bblock ? "wooden_shield" : "weapon_sword"; // a raised shield is the block
    bot.suitColor = Color{ 70, 110, 190, 255 };
    if (r.bdodge) bot.posture = Player::Posture::Crouch;     // a dodge: ducked, and it moves (the trace's positions)
    if (r.bphase != (int)MeleePhase::Idle) { bot.action = 1; bot.actionPhase = r.bswing; }
    // (#3240) The whole-body pose from the trace: the bot's swing phases (bswing: 0-0.5 the wind-up, 0.5-1 the sweep), its
    // guard, the scavenger's wind-up, strike and recovery, the hits each takes, a parry, a stun. Ages in seconds (60 steps).
    auto age = [](double at) { return (float)((R.play - at) / 60.0); };
    if (r.bphase == (int)MeleePhase::Recovery && R.bPrevPhase != (int)MeleePhase::Recovery) R.bRecAt = R.play;
    R.bPrevPhase = r.bphase;
    if (r.bphase == (int)MeleePhase::WindUp) { bot.combat = 1; bot.combatT = r.bswing * 2.0f; }
    else if (r.bphase == (int)MeleePhase::Hit) { bot.combat = 2; bot.combatT = (r.bswing - 0.5f) * 2.0f; }
    else if (r.bphase == (int)MeleePhase::Recovery) { bot.combat = 3; bot.combatT = std::min(1.0f, age(R.bRecAt) / 0.4f); }
    bot.guard = r.bblock != 0;
    if (age(R.bHitAt) < 1.0f) bot.hitAge = age(R.bHitAt);
    if (age(R.bParryAt) < 1.0f) bot.parryAge = age(R.bParryAt);
    list.push_back(bot);
    AvatarState sc = MakeAvatar(c, 0x40003237u, cr, ch, R.velC);
    sc.held = "torch";
    sc.suitColor = Color{ 120, 95, 70, 255 };
    sc.model = "creature:cave_scavenger";
    if (r.cwind > 0.0f) { sc.action = 1; sc.actionPhase = r.cwind; } // the arm rises with the wind-up
    const float since = age(R.cStrikeAt); // (#3240) as HumanoidOf: the strike 0.12 s, the recovery 0.45 s
    if (r.cmotor == (int)MotorPhase::WindUp && r.cwind > 0.0f && r.strike < 0) { sc.combat = 1; sc.combatT = r.cwind; sc.heavy = r.cheavy != 0; }
    else if (since < 0.12f) { sc.combat = 2; sc.combatT = since / 0.12f; }
    else if (since < 0.57f) { sc.combat = 3; sc.combatT = (since - 0.12f) / 0.45f; }
    if (age(R.cHitAt) < 1.0f) sc.hitAge = age(R.cHitAt);
    if (r.cstun) sc.stagger = 1.0f;
    list.push_back(sc);
    R.shown = r;
}

// A side view that keeps both fighters in frame: the camera stands on the perpendicular of the line between them (so neither
// can walk into it), 5.5-8 m out, 1.7 m up, and turns slowly as they circle.
void Look(ScenarioCtx& c, float dt) {
    Vector2 b, cr; float bh, ch;
    Positions(b, cr, bh, ch);
    const Vector2 mid = { (b.x + cr.x) * 0.5f, (b.y + cr.y) * 0.5f };
    const float sep = Vector2Distance(b, cr);
    float side = atan2f(cr.x - b.x, cr.y - b.y) + 0.5f * PI; // the camera's bearing from the middle
    if (!R.camInit) { R.camAng = side; R.camMid = { mid.x, 0.0f, mid.y }; R.camInit = true; }
    float d = Wrap(side - R.camAng);
    if (fabsf(d) > 0.5f * PI) { side += PI; d = Wrap(side - R.camAng); } // the other perpendicular, the nearer one
    const float rate = 1.2f * dt; // rad: 70 deg/s at most
    R.camAng = Wrap(R.camAng + std::clamp(d, -rate, rate));
    const float k = std::min(1.0f, 6.0f * dt);
    R.camMid.x += (mid.x - R.camMid.x) * k; R.camMid.z += (mid.y - R.camMid.z) * k;
    const float want = std::clamp(2.8f + 0.9f * sep, 4.4f, 8.0f);
    R.camDist += (want - R.camDist) * k;
    const Vector3 focus = ArenaPoint(c, R.camMid.x, R.camMid.z);
    const Vector3 ground = ArenaPoint(c, R.camMid.x + sinf(R.camAng) * R.camDist, R.camMid.z + cosf(R.camAng) * R.camDist);
    const Vector3 up = Vector3Normalize(focus);
    c.camera(Vector3Add(ground, Vector3Scale(Vector3Normalize(ground), 1.5f)), Vector3Add(focus, Vector3Scale(up, 1.35f)), up);
}

// ---- The overlay ----
void Text(const std::string& s, int cx, int y, int fs, Color col) {
    const int w = MeasureText(s.c_str(), fs);
    DrawRectangle(cx - w / 2 - 6, y - 3, w + 12, fs + 6, Fade(BLACK, 0.55f));
    DrawText(s.c_str(), cx - w / 2, y, fs, col);
}
void Bar(int x, int y, int w, float f, Color col, const char* label) {
    DrawRectangle(x - 2, y - 2, w + 4, 16, Fade(BLACK, 0.6f));
    DrawRectangle(x, y, (int)(w * std::clamp(f, 0.0f, 1.0f)), 12, col);
    DrawText(label, x + 4, y - 1, 12, WHITE);
}
const char* BotAction(const GymTraceRow& r) {
    if (r.bdodge) return "DODGE";
    if (r.bblock) return "BLOCK (shield up)";
    switch ((MeleePhase)r.bphase) {
        case MeleePhase::WindUp: return "swing: wind-up";
        case MeleePhase::Hit: return "swing: STRIKE";
        case MeleePhase::Recovery: return "swing: recovery";
        default: return "ready";
    }
}
std::string CreatureAction(const GymTraceRow& r) {
    if (r.cstun) return "STUNNED (parried)";
    const MoveKind mk = (MoveKind)r.cmove;
    const std::string heavy = r.cheavy ? "HEAVY " : "";
    if (r.cmotor == (int)MotorPhase::WindUp) return r.cmove == (int)MoveKind::Feint ? "FEINT wind-up" : heavy + "attack wind-up";
    if (mk == MoveKind::Circle) return "circling";
    if (mk == MoveKind::BackOff) return "backing off";
    if (mk == MoveKind::Approach) return "approaching";
    if (r.cmotor == (int)MotorPhase::Cooldown) return "recovering";
    return Move_Name(mk);
}
bool HeadOnScreen(const AvatarState& a, Vector2& sp) {
    if (!R.world) return false;
    const Vector3 head = Vector3Add((a.position - R.world->renderOrigin).toFloat(), Vector3Scale(Vector3Normalize(a.up), a.posture == Player::Posture::Crouch ? 1.9f : 2.35f));
    if (Vector3DotProduct(Vector3Subtract(head, R.world->camera.position), Vector3Subtract(R.world->camera.target, R.world->camera.position)) <= 0.0f) return false;
    sp = GetWorldToScreen(head, R.world->camera);
    return true;
}
// Two labels above the heads: the one that is further left on screen is right-aligned to its head, the other left-aligned, so they never overlap.
void LabelsAbove(const AvatarState& a, const std::string& a1, const std::string& a2, const AvatarState& b, const std::string& b1, const std::string& b2) {
    Vector2 pa, pb;
    if (!HeadOnScreen(a, pa) || !HeadOnScreen(b, pb)) return;
    auto draw = [](Vector2 p, bool leftOne, const std::string& l1, const std::string& l2) {
        const int fs2 = 22, fs1 = 16;
        const int w2 = MeasureText(l2.c_str(), fs2), w1 = MeasureText(l1.c_str(), fs1);
        const int x2 = leftOne ? (int)p.x + 8 - w2 : (int)p.x - 8, x1 = leftOne ? (int)p.x + 8 - w1 : (int)p.x - 8;
        DrawRectangle(x2 - 6, (int)p.y - 33, w2 + 12, fs2 + 6, Fade(BLACK, 0.6f));
        DrawText(l2.c_str(), x2, (int)p.y - 30, fs2, YELLOW);
        DrawRectangle(x1 - 6, (int)p.y - 58, w1 + 12, fs1 + 6, Fade(BLACK, 0.6f));
        DrawText(l1.c_str(), x1, (int)p.y - 55, fs1, RAYWHITE);
    };
    const bool aLeft = pa.x <= pb.x;
    draw(pa, aLeft, a1, a2);
    draw(pb, !aLeft, b1, b2);
}
void Draw2D() {
    if (R.rows.empty()) return;
    const int W = GetScreenWidth();
    const GymTraceRow& r = R.shown;
    char buf[160];
    snprintf(buf, sizeof buf, "GYM REPLAY   fight %d of %d   t = %.1f s%s", R.fight + 1, (int)R.first.size() - 1, r.step / 60.0, R.fromFile ? "   (trace file)" : "");
    Text(buf, W / 2, 10, 24, WHITE);
    const int H = GetScreenHeight();
    snprintf(buf, sizeof buf, "BOT  hp %.0f", std::max(0.0f, r.bhp));
    Bar(20, H - 56, 260, r.bhp / 100.0f, Color{ 90, 150, 235, 255 }, buf);
    snprintf(buf, sizeof buf, "stamina %.0f", r.bstam);
    Bar(20, H - 36, 260, r.bstam / 100.0f, Color{ 220, 200, 90, 255 }, buf);
    snprintf(buf, sizeof buf, "SCAVENGER  hp %.0f", std::max(0.0f, r.chp));
    Bar(W - 280, H - 56, 260, r.chp / R.maxChp, Color{ 210, 100, 70, 255 }, buf);
    snprintf(buf, sizeof buf, "scavenger strikes so far: %d", R.strikes);
    Text(buf, W / 2, 44, 18, RAYWHITE);
    if (R.flashT > 0.0f && !R.flash.empty()) Text(R.flash, W / 2, H - 100, 30, ORANGE);
    auto& list = Avatar_TestAvatars();
    if (list.size() == 2) LabelsAbove(list[0], "SPAR BOT", BotAction(r), list[1], "CAVE SCAVENGER", CreatureAction(r));
    if (R.hold >= 0.0) {
        const GymTraceSummary sm = Gym_TraceSummarise(R.rows, R.fight);
        snprintf(buf, sizeof buf, "FIGHT %d OVER: %s   (%d strikes, %.1f s)", R.fight + 1, sm.winner == 1 ? "BOT WINS" : sm.winner == 2 ? "SCAVENGER WINS" : "TIME UP, NO WINNER", sm.strikes, sm.steps / 60.0);
        Text(buf, W / 2, GetScreenHeight() / 2 - 120, 30, WHITE);
    }
}
}

SCENARIO("creatures/gym-replay") {
    s.tags = { "creatures" };
    s.world = ScenarioWorld::Sandbox;
    s.args = { "--day" };
    s.timeout = 600.0;
    s.needsRender = true;

    s.step("load or run the fights", 40.0, [](ScenarioCtx& c) {
        c.waitingFor("1 s of play and an idle world");
        if (c.T < 1.0 || !WorldIdle()) return false;
        Animals_SetNaturalSpawns(false);
        player.flyMode = false;
        R = Replay();
        R.world = &c.world;
        const char* sp = getenv("RAYLIBGAME_GYM_SPEED");
        R.speed = sp && atof(sp) > 0.0 ? atof(sp) : 1.0;
        const char* tf = getenv("RAYLIBGAME_GYM_TRACE");
        if (tf && *tf) {
            R.fromFile = true;
            if (!c.check("the trace file reads", Gym_TraceRead(tf, R.rows), tf)) { c.fail("cannot read the trace"); return true; }
        } else {
            GymConfig cfg;
            const char* fv = getenv("RAYLIBGAME_GYM_FIGHTS");
            const char* sv = getenv("RAYLIBGAME_GYM_SEED");
            cfg.fights = fv && atoi(fv) > 0 ? atoi(fv) : 3;
            cfg.seed = sv ? (uint32_t)strtoul(sv, nullptr, 10) : 2u; // seed 2: parries, a heavy and a hit in three short fights
            cfg.trace = &R.rows;
            R.fights = Gym_RunAll(cfg);
            if (!c.check("the gym ran the fights", (int)R.fights.size() == cfg.fights)) { c.fail("no fights"); return true; }
        }
        if (!c.check("the trace has rows", !R.rows.empty())) { c.fail("empty trace"); return true; }
        // The rows are in fight order: find where each fight starts.
        for (size_t i = 0; i < R.rows.size(); ++i) if (i == 0 || R.rows[i].fight != R.rows[i - 1].fight) R.first.push_back(i);
        R.first.push_back(R.rows.size());
        // The arena: a patch of ground 12 m from where the player stands, axes along the ground.
        const Vector3 feet = c.body->toLocalD(player.position).toFloat();
        const Vector3 up = Vector3Normalize(feet);
        R.Z = Vector3Normalize(Vector3CrossProduct(up, fabsf(up.z) < 0.9f ? Vector3{ 0, 0, 1 } : Vector3{ 1, 0, 0 }));
        R.X = Vector3CrossProduct(R.Z, up);
        R.O = Ground(c, Vector3Add(feet, Vector3Scale(R.Z, 12.0f)));
        StartFight(0);
        R.lastT = 0.0;
        gScenarioDraw2D = Draw2D;
        Place(c, 0.0f);
        Look(c, 0.0f);
        return true;
    });

    s.step("play the fights", 400.0, [](ScenarioCtx& c) {
        c.waitingFor("fight " + std::to_string(R.fight + 1) + " of " + std::to_string((int)R.first.size() - 1));
        const float dt = (float)std::clamp(c.t - R.lastT, 0.0, 0.1);
        R.lastT = c.t;
        if (R.flashT > 0.0f) R.flashT -= dt;
        if (R.hold < 0.0) {
            R.play += dt * 60.0 * R.speed;
            while (R.cur + 1 < FightEnd(R.fight) && R.rows[R.cur + 1].step <= R.play) { ++R.cur; Consume(R.cur); }
            if (R.cur + 1 >= FightEnd(R.fight) && R.play >= R.rows[R.cur].step) {
                R.hold = 0.0;
                // The replay check: the winner and the strike count the playhead saw are the trace's own (and the gym's).
                const GymTraceRow& last = R.rows[R.cur];
                const int winner = last.chp <= 0.0f ? 1 : last.bhp <= 0.0f ? 2 : 0;
                const std::string tag = "fight " + std::to_string(R.fight + 1) + ": ";
                if (R.fight < (int)R.fights.size()) {
                    const GymFight& g = R.fights[R.fight];
                    int sum = 0;
                    for (int k = 0; k < 5; ++k) sum += g.strikes[k];
                    c.eq(tag + "replayed winner = the gym's", winner, g.winner);
                    c.eq(tag + "replayed strikes = the gym's", R.strikes, sum);
                } else {
                    const GymTraceSummary sm = Gym_TraceSummarise(R.rows, R.fight);
                    c.eq(tag + "replayed winner = the trace's", winner, sm.winner);
                    c.eq(tag + "replayed strikes = the trace's", R.strikes, sm.strikes);
                }
                R.flash = ""; R.flashT = 0.0f;
            }
        } else {
            R.hold += dt;
            if (R.hold >= kHold) {
                if (R.fight + 1 >= (int)R.first.size() - 1) return true;
                StartFight(R.fight + 1);
            }
        }
        Place(c, dt);
        Look(c, dt);
        return false;
    });

    s.step("cleared", 5.0, [](ScenarioCtx&) {
        Avatar_TestAvatars().clear();
        gScenarioDraw2D = nullptr;
        R = Replay();
        return true;
    });
}
