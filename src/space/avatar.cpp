#include "avatar.h"
#include "animblend.h"
#include "animcurves.h"
#include "artdraw.h"
#include "creaturelegs.h"
#include "artregistry.h"
#include "foci.h"
#include "instancebatch.h"
#include "inventory.h"
#include "legik.h"
#include "magic.h"
#include "tools.h"
#include "viewmodel.h"
#include "world.h"

#include <raymath.h>
#include <rlgl.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <unordered_map>

// Remote player avatars (#328): see avatar.h.
namespace {
    // Proportions (m) for the 1.7 m player capsule: feet at 0, hips 0.88, shoulders 1.40, top of the helmet 1.72.
    constexpr float kHip = 0.88f, kThigh = 0.44f, kShin = 0.42f, kTorso = 0.52f, kUpperArm = 0.30f, kForearm = 0.28f;
    constexpr float kHipHalf = 0.11f, kShoulderHalf = 0.21f;
    const Color kSuit = { 188, 194, 204, 255 }, kSuitDark = { 120, 128, 142, 255 }, kVisor = { 40, 70, 110, 255 };
    const Color kBoot = { 70, 72, 78, 255 }, kPack = { 96, 104, 118, 255 };

    // (#3240) The whole-body combat pose: what the attack phases, a guard, a parry, a hit taken and a stagger do to the figure,
    // shared by the code body (DrawBody) and the .glb (Avatar_SubmitArt). Angles in degrees, in the avatar's frame (x right,
    // y up, z forward), as DrawBody turns its joints: twist + turns the weapon (right) shoulder back; lean + forward; side +
    // tips toward the right; head + looks down, headTwist turns it back toward the foe.
    struct CombatPose {
        float twist = 0.0f, lean = 0.0f, side = 0.0f, drop = 0.0f, head = 0.0f, headTwist = 0.0f;
        bool arm = false; float shoulder = 0.0f, elbow = 0.0f;   // the right arm, when the fight drives it
        float guardW = 0.0f, lShoulder = 0.0f, lElbow = 0.0f;   // the left arm raised (a guard), by its weight
        float stance = 0.0f;                                     // 0..1 the feet apart, the left one forward
    };

    struct Anim {
        float gait = 0.0f; double last = -1.0; float speed = 0.0f; float dt = 0.0f;
        float crouchW = 0.0f, airW = 0.0f; double airSince = -1.0; // (#2452) the .glb's eased crouch and jump weights
        float fightW = 0.0f; double fightAt = -1e9;                 // (#3240) the fighting stance, eased in and held 1.2 s after
        // (#3276) The combat pose's transitions: the inertializer's offsets, this frame's blended pose, and the last frame's
        // state, whose changes start a transition (anim_transitions.txt).
        animblend::Inertializer blend; CombatPose blended; double blendAt = -1.0;
        int lastCombat = 0; bool lastGuard = false, lastStagger = false, lastWary = false; float lastHit = -1.0f, lastParry = -1.0f;
    };
    std::unordered_map<uint32_t, Anim> anims;

    // The gait: phase advances with the speed along the ground (a stride ~1.4 m walking, longer running). Once a frame per
    // avatar, whichever of the art submit and the draw comes first.
    Anim& Animate(const AvatarState& a, double now) {
        Anim& an = anims[a.session];
        if (an.last == now) return an;
        const float dt = an.last < 0.0 ? 0.0f : (float)std::clamp(now - an.last, 0.0, 0.1);
        an.last = now; an.dt = dt;
        const Vector3 flat = Vector3Subtract(a.velocity, Vector3Scale(a.up, Vector3DotProduct(a.velocity, a.up)));
        const float speed = Vector3Length(a.flying ? a.velocity : flat);
        an.speed += (speed - an.speed) * std::min(1.0f, dt * 8.0f);  // eased: no snap starting or stopping
        an.gait += dt * an.speed / 1.4f * PI;
        const bool crouch = a.posture == Player::Posture::Crouch, airborne = !a.grounded && !a.flying && !a.swimming;
        const float ease = std::clamp(dt / 0.15f, 0.0f, 1.0f);
        an.crouchW += ((crouch ? 1.0f : 0.0f) - an.crouchW) * ease;
        an.airW += ((airborne ? 1.0f : 0.0f) - an.airW) * ease;
        if (airborne && an.airSince < 0.0) an.airSince = now;
        if (!airborne) an.airSince = -1.0;
        const bool fighting = a.combat != 0 || a.guard || a.stagger > 0.05f || a.wary > 0.05f || (a.hitAge >= 0.0f && a.hitAge < 1.0f) || (a.parryAge >= 0.0f && a.parryAge < 1.0f);
        if (fighting) an.fightAt = now;
        an.fightW += ((now - an.fightAt < 1.2 && !airborne && !a.swimming && !a.flying ? 1.0f : 0.0f) - an.fightW) * std::clamp(dt / 0.25f, 0.0f, 1.0f);
        return an;
    }

    // (#3240) The combat pose (CombatPose, above) from the state this frame. Within an attack every phase starts where the
    // last ended; a state cut short (a hit, a stagger, the guard) jumps, and BlendCombat (#3276) smooths that. All numbers
    // are GUESS (tuned on the gym-replay captures).
    CombatPose CombatOf(const AvatarState& a, double now) {
        CombatPose p;
        static const bool on = !(getenv("RAYLIBGAME_COMBAT_POSE") && getenv("RAYLIBGAME_COMBAT_POSE")[0] == '0'); // =0: the old arm-only swing (A/B)
        if (!on) return p;
        const float deep = a.heavy ? 1.4f : 1.0f;
        // The wind-up's peak (the weight back, the chest turned away, the weapon drawn high) and the strike's end (turned
        // through past square, the weight forward, the arm low): the strike runs from one to the other on an overshooting
        // curve (it passes its mark, then settles), the recovery eases back to the ready pose.
        const float wTwist = 30.0f * deep, wLean = -7.0f * deep, wDrop = 0.05f * deep, wSh = 155.0f, wEl = 75.0f;
        const float sTwist = -20.0f, sLean = 16.0f, sDrop = 0.10f, sSh = 10.0f, sEl = 8.0f;
        const float readySh = a.held.empty() ? 0.0f : 35.0f, readyEl = a.held.empty() ? 15.0f : 55.0f;
        const float t = std::clamp(a.combatT, 0.0f, 1.0f);
        auto lerp = [](float x, float y, float k) { return x + (y - x) * k; };
        if (a.combat == 1) {        // wind-up: slow at first, then gathering
            const float w = anim::Smooth(t), up = anim::EaseOutCubic(t);
            p.twist = wTwist * w; p.lean = wLean * w; p.drop = wDrop * w;
            p.arm = true; p.shoulder = lerp(readySh, wSh, up); p.elbow = lerp(readyEl, wEl, up);
            p.stance = 1.0f;
        } else if (a.combat == 2) { // the strike: fast, past its mark
            const float s = anim::EaseOutBack(t, 2.2f);
            p.twist = lerp(wTwist, sTwist, s); p.lean = lerp(wLean, sLean, s); p.drop = lerp(wDrop, sDrop, std::min(s, 1.0f));
            p.arm = true; p.shoulder = lerp(wSh, sSh, s); p.elbow = lerp(wEl, sEl, s);
            p.stance = 1.0f;
        } else if (a.combat == 3) { // recovery: back to ready
            const float r = anim::Smooth(t);
            p.twist = sTwist * (1.0f - r); p.lean = sLean * (1.0f - r); p.drop = sDrop * (1.0f - r);
            p.arm = true; p.shoulder = lerp(sSh, readySh, r); p.elbow = lerp(sEl, readyEl, r);
            p.stance = 1.0f;
        }
        if (a.guard) { p.guardW = 1.0f; p.twist -= 8.0f; p.drop += 0.05f; p.stance = 1.0f; }
        if (a.wary > 0.0f) { // the cautious tell: low and hunched, the guard half up
            p.drop += 0.14f * a.wary; p.lean += 10.0f * a.wary; p.head -= 6.0f * a.wary;
            p.guardW = std::max(p.guardW, 0.6f * a.wary); p.stance = std::max(p.stance, a.wary);
        }
        p.lShoulder = 75.0f; p.lElbow = 100.0f;
        if (a.parryAge >= 0.0f && a.parryAge < 1.0f) { // a parry: the guard snaps out to meet the blow
            const float k = anim::Pulse(a.parryAge, 0.05f, 0.10f);
            p.guardW = std::max(p.guardW, anim::Pulse(a.parryAge, 0.04f, 0.30f));
            p.lShoulder += 30.0f * k; p.lElbow -= 30.0f * k; p.twist -= 14.0f * k; p.lean -= 5.0f * k;
        }
        if (a.hitAge >= 0.0f && a.hitAge < 1.0f) { // a hit taken: knocked back and away from the blow, then a wobble back
            const float k = anim::Pulse(a.hitAge, 0.04f, 0.12f) + 0.35f * anim::Damped(a.hitAge, 2.5f, 5.0f);
            p.lean -= 16.0f * k; p.side -= 10.0f * a.hitSide * k; p.twist += 10.0f * a.hitSide * k; p.head -= 12.0f * k;
        }
        if (a.stagger > 0.0f) { // staggered: sunk and hunched, swaying, the weapon arm hanging
            const float s = std::clamp(a.stagger, 0.0f, 1.0f);
            p.drop += 0.10f * s; p.lean += 14.0f * s; p.head += 14.0f * s;
            p.side += 7.0f * sinf((float)now * 2.6f) * s;
            if (!p.arm) { p.arm = true; p.shoulder = lerp(readySh, -5.0f, s); p.elbow = lerp(readyEl, 10.0f, s); }
            p.guardW *= 1.0f - s;
        }
        p.headTwist = -0.7f * p.twist; // the eyes stay on the foe
        return p;
    }

    // (#3276) The combat pose with its transitions: when the state changes (a phase starts or is cut short, the guard goes
    // up or down, a stagger, a hit or a parry starts) the pose keeps where it was and the difference dies away over the
    // transition's time (anim_transitions.txt; inertialization, animblend.h). The right arm, when the fight lets go of it,
    // eases to the ready pose the plain draw holds it in. on = false: CombatOf as it is (RAYLIBGAME_ANIM_BLEND=0). Visual
    // only: the state it reads is untouched.
    const char* PhaseName(int c) { return c == 1 ? "windup" : c == 2 ? "strike" : c == 3 ? "recovery" : "idle"; }
    CombatPose BlendCombat(Anim& an, const AvatarState& a, double now, float dt, bool on) {
        const CombatPose p = CombatOf(a, now);
        if (!on) return p;
        const float readySh = a.held.empty() ? 0.0f : 35.0f, readyEl = a.held.empty() ? 15.0f : 55.0f; // as CombatOf, DrawBody
        const float target[animblend::kChannels] = { p.twist, p.lean, p.side, p.drop, p.head, p.headTwist,
                                                     p.arm ? p.shoulder : readySh, p.arm ? p.elbow : readyEl,
                                                     p.guardW, p.lShoulder, p.lElbow, p.stance };
        const animblend::Table& table = animblend::GameTable();
        animblend::Transition ev[8];
        int n = 0;
        const bool stag = a.stagger > 0.0f, wary = a.wary > 0.0f;
        if (a.combat != an.lastCombat) ev[n++] = animblend::Lookup(table, std::string(PhaseName(an.lastCombat)) + "->" + PhaseName(a.combat));
        if (a.guard != an.lastGuard) ev[n++] = animblend::Lookup(table, a.guard ? "guard_on" : "guard_off");
        if (wary != an.lastWary) ev[n++] = animblend::Lookup(table, wary ? "wary_on" : "wary_off");
        if (stag != an.lastStagger) ev[n++] = animblend::Lookup(table, stag ? "stagger_on" : "stagger_off");
        if (a.hitAge >= 0.0f && (an.lastHit < 0.0f || a.hitAge < an.lastHit)) ev[n++] = animblend::Lookup(table, "hit");
        if (a.parryAge >= 0.0f && (an.lastParry < 0.0f || a.parryAge < an.lastParry)) ev[n++] = animblend::Lookup(table, "parry");
        an.lastCombat = a.combat; an.lastGuard = a.guard; an.lastWary = wary; an.lastStagger = stag;
        an.lastHit = a.hitAge; an.lastParry = a.parryAge;
        // Several changes in one frame (a hit that cuts the wind-up short) are one transition: the longest of their times,
        // cutting a running blend short if any of them may.
        animblend::Transition one{ 0.0f, false };
        for (int i = 0; i < n; ++i) { one.blend = std::max(one.blend, ev[i].blend); one.interrupt = one.interrupt || ev[i].interrupt; }
        float o[animblend::kChannels];
        animblend::Update(an.blend, target, dt, &one, n > 0 ? 1 : 0, o);
        CombatPose b;
        b.twist = o[0]; b.lean = o[1]; b.side = o[2]; b.drop = o[3]; b.head = o[4]; b.headTwist = o[5];
        b.arm = p.arm || fabsf(an.blend.x[6]) > 0.5f || fabsf(an.blend.x[7]) > 0.5f; // still settling from the fight's arm
        b.shoulder = o[6]; b.elbow = o[7];
        b.guardW = std::clamp(o[8], 0.0f, 1.0f); b.lShoulder = o[9]; b.lElbow = o[10]; b.stance = std::clamp(o[11], 0.0f, 1.0f);
        return b;
    }
    // Once a frame per avatar (after Animate), whichever of the art submit and the draw comes first.
    CombatPose CombatNow(Anim& an, const AvatarState& a, double now) {
        static const bool on = !(getenv("RAYLIBGAME_ANIM_BLEND") && getenv("RAYLIBGAME_ANIM_BLEND")[0] == '0'); // =0: no transitions (A/B)
        if (an.blendAt != now) {
            const float gap = an.blendAt >= 0.0 ? (float)(now - an.blendAt) : an.dt; // the real gap (s) since the last blend, not the clamped frame
            an.blended = BlendCombat(an, a, now, std::max(an.dt, gap), on);
            an.blendAt = now;
        }
        return an.blended;
    }
    // How much of the planted fighting stance to use: none on the move (the walk owns the legs then), eased.
    float StanceW(const Anim& an) { return an.fightW * std::clamp(1.0f - an.speed / 1.2f, 0.0f, 1.0f); }

    // (#2452) Avatars drawn by the .glb this frame (Avatar_SubmitArt): where each one's right hand is (render space), by
    // session, for Avatar_Draw3D to draw the held item there (and not the code body). An entry is used once.
    struct ArtHand { Matrix m; bool has; };
    std::unordered_map<uint32_t, ArtHand> artHands;
    bool previewing = false; // Avatar_DrawPreview: its own pass, the code body
    // sRGB byte -> the linear factor ArtTint multiplies into the base colour (glTF base colours are linear).
    float Linear(unsigned char c) { return powf(c / 255.0f, 2.2f); }

    Color TierAccent(int tier) {
        switch (tier) {
            case 1: return { 200, 150, 60, 255 };   // bronze-ish
            case 2: return { 90, 150, 210, 255 };
            case 3: return { 120, 200, 120, 255 };
            case 4: return { 200, 110, 200, 255 };
            default: return { 210, 90, 60, 255 };   // the starting suit's orange stripes
        }
    }
    // The suit colour a player picked when joining (#341): the suit takes most of it (a little of the default grey keeps it lit
    // like the rest of the scene); trims are a darker shade of it. Alpha 0: the default suit.
    Color SuitOf(const AvatarState& a) {
        if (a.suitColor.a == 0) return kSuit;
        auto mix = [](unsigned char d, unsigned char c) { return (unsigned char)std::clamp((int)lroundf(d * 0.25f + c * 0.75f), 0, 255); };
        return { mix(kSuit.r, a.suitColor.r), mix(kSuit.g, a.suitColor.g), mix(kSuit.b, a.suitColor.b), 255 };
    }
    Color SuitDarkOf(const AvatarState& a) {
        if (a.suitColor.a == 0) return kSuitDark;
        const Color s = SuitOf(a);
        return { (unsigned char)(s.r * 0.62f), (unsigned char)(s.g * 0.62f), (unsigned char)(s.b * 0.62f), 255 };
    }
    Color ToolTier(int tier) {
        switch (tier) { case 1: return { 135, 128, 120, 255 }; case 2: return { 180, 180, 186, 255 }; case 3: return { 120, 126, 140, 255 }; case 4: return { 205, 180, 215, 255 }; default: return GRAY; }
    }
    // A box hanging from the current joint (its top at the origin), as the animal models do.
    void Limb(float w, float len, float d, Color c) { IB_Cube({ 0, -len * 0.5f, 0 }, { w, len, d }, c); }
    void Box(Vector3 at, Vector3 size, Color c, bool glow = false) { IB_Cube(at, size, c, glow); }

    // What the right hand holds, drawn from the grip (the hand's origin, pointing down the forearm).
    void HeldItem(const std::string& held) {
        if (held.empty()) return;
        if (held == "torch" || held == "fibre_torch") {
            rlPushMatrix(); rlRotatef(80.0f, 1, 0, 0); // upright out of the fist (the hand frame: y back up the forearm)
            Box({ 0, 0.18f, 0 }, { 0.03f, 0.40f, 0.03f }, { 120, 84, 50, 255 });
            Box({ 0, 0.40f, 0 }, { 0.06f, 0.07f, 0.06f }, { 60, 50, 42, 255 });
            Box({ 0, 0.47f, 0 }, { 0.07f, 0.09f, 0.07f }, { 255, 170, 70, 255 }, true);
            rlPopMatrix();
            return;
        }
        const ToolSpec tool = ToolOf(held);
        if (tool.type == ToolType::Hands) { // an item: a small cube of its colour
            const ItemDef* def = itemDB.find(held);
            Box({ 0, -0.06f, 0.04f }, { 0.12f, 0.12f, 0.12f }, def ? def->color : GRAY);
            return;
        }
        rlPushMatrix(); rlRotatef(80.0f, 1, 0, 0); // the handle upright out of the fist (tools are held upright)
        Box({ 0, 0.20f, 0 }, { 0.035f, 0.56f, 0.035f }, { 120, 84, 50, 255 });
        const Color head = ToolTier(tool.tier);
        switch (tool.type) {
            case ToolType::Pickaxe: Box({ 0, 0.46f, 0 }, { 0.05f, 0.05f, 0.40f }, head); break;
            case ToolType::Axe:     Box({ 0, 0.42f, -0.07f }, { 0.025f, 0.14f, 0.15f }, head); break;
            case ToolType::Shovel:  Box({ 0, 0.52f, 0 }, { 0.17f, 0.2f, 0.025f }, head); break;
            case ToolType::Hoe:     Box({ 0, 0.46f, -0.07f }, { 0.16f, 0.03f, 0.14f }, head); break;
            default: break;
        }
        rlPopMatrix();
    }

    // The humanoid in its own frame (x right, y up, z forward; feet at the origin). gait: radians; stride 0..1.
    // (#3240) cp: the combat pose; sw: how much of its planted stance to use (StanceW).
    void DrawBody(const AvatarState& a, float gait, float stride, bool lowDetail, const CombatPose& cp, float sw) {
        const Color kSuit = SuitOf(a), kSuitDark = SuitDarkOf(a); // (#341) the picked colour, else the defaults
        const Color accent = TierAccent(a.suitTier);
        const bool crouch = a.posture == Player::Posture::Crouch, prone = a.posture == Player::Posture::Prone || a.swimming;
        const bool airborne = !a.grounded && !a.flying && !a.swimming && !prone;
        rlPushMatrix();
        // Prone and swimming: the whole figure lies forward along the ground, its feet where they stood.
        if (prone) { rlTranslatef(0, 0.18f, -0.75f); rlRotatef(90.0f, 1, 0, 0); }
        // Flying: leaning into the motion.
        if (a.flying) rlRotatef(std::min(35.0f, stride * 35.0f), 1, 0, 0);
        const bool fightLegs = sw > 0.01f && !crouch && !prone && !airborne && !a.flying;
        const float hipDrop = crouch ? 0.32f : fightLegs ? cp.drop * sw : 0.0f;
        const float hipY = kHip - hipDrop;
        const float lean = (crouch ? 22.0f : stride * 10.0f) + (prone ? 0.0f : cp.lean); // forward lean (deg): running, crouching, a blow
        if (lowDetail) { // far away: a body, a head and two legs (a few boxes)
            Box({ 0, hipY * 0.5f, 0 }, { 0.3f, hipY, 0.2f }, kSuitDark);
            Box({ 0, hipY + kTorso * 0.5f, 0 }, { 0.44f, kTorso, 0.26f }, kSuit);
            Box({ 0, hipY + kTorso + 0.15f, 0 }, { 0.26f, 0.28f, 0.28f }, kSuit);
            rlPopMatrix();
            return;
        }
        // Legs: thigh and shin from each hip; walking swings them (opposite phase), crouching folds them.
        for (int s = 0; s < 2; ++s) {
            const float side = s == 0 ? 1.0f : -1.0f;
            const float phase = gait + (s == 0 ? 0.0f : PI);
            float hipAng = stride * 38.0f * sinf(phase);                 // + forward
            float knee = std::max(0.0f, -sinf(phase)) * stride * 55.0f;   // the back leg bends as it comes through
            if (crouch) { hipAng = 55.0f + hipAng * 0.4f; knee = 105.0f; }
            if (airborne) { hipAng = 35.0f + 10.0f * side; knee = 60.0f; }
            if (a.flying) { hipAng = -8.0f + 6.0f * side; knee = 12.0f; }
            if (a.swimming) { hipAng = 14.0f * sinf(gait * 2.0f + (s ? PI : 0.0f)); knee = 10.0f; } // a flutter kick
            if (fightLegs) { // (#3240) planted: the left foot forward, the right back, the knees taking the drop (two-bone IK)
                const float z = (s == 0 ? -0.16f : 0.18f) * cp.stance;
                const legik::TwoBone b = legik::SolveTwoBone({ 0, hipY, 0 }, { 0, 0.02f, z }, kThigh, kShin, { 0, 0, 1 });
                const float th = atan2f(b.knee.z, hipY - b.knee.y) * RAD2DEG;             // the thigh forward of straight down
                const float sh = atan2f(b.foot.z - b.knee.z, b.knee.y - b.foot.y) * RAD2DEG; // the shin's
                hipAng += (th - hipAng) * sw;
                knee += (std::max(0.0f, th - sh) - knee) * sw;
            }
            rlPushMatrix();
            rlTranslatef(side * kHipHalf, hipY, 0);
            rlRotatef(-hipAng, 1, 0, 0);
            Limb(0.15f, kThigh, 0.17f, kSuit);
            rlTranslatef(0, -kThigh, 0);
            rlRotatef(knee, 1, 0, 0);
            Limb(0.13f, kShin, 0.15f, kSuit);
            Box({ 0, -kShin - 0.03f, 0.04f }, { 0.14f, 0.08f, 0.26f }, kBoot);   // the boot
            rlPopMatrix();
        }
        // Torso from the hips, leaning; the arms and head ride on it.
        rlPushMatrix();
        rlTranslatef(0, hipY, 0);
        if (!prone) { rlRotatef(cp.twist, 0, 1, 0); rlRotatef(-cp.side, 0, 0, 1); } // (#3240) the chest turned and tipped by the fight
        rlRotatef(lean, 1, 0, 0);
        Box({ 0, 0.06f, 0 }, { 0.34f, 0.16f, 0.22f }, kSuitDark);                   // belt and hips
        Box({ 0, kTorso * 0.55f, 0 }, { 0.42f, kTorso * 0.8f, 0.26f }, kSuit);      // chest
        Box({ 0, kTorso * 0.55f, 0.135f }, { 0.30f, 0.05f, 0.01f }, accent);       // a stripe across the chest
        Box({ 0, kTorso * 0.5f, -0.19f }, { 0.34f, kTorso * 0.7f, 0.14f }, kPack);  // the life-support pack
        if (a.jetpack) { // jet nozzles under the pack, glowing
            Box({ 0.09f, 0.04f, -0.2f }, { 0.07f, 0.12f, 0.07f }, { 255, 160, 60, 255 }, true);
            Box({ -0.09f, 0.04f, -0.2f }, { 0.07f, 0.12f, 0.07f }, { 255, 160, 60, 255 }, true);
        }
        // Head: the helmet with its visor, turned up or down with the look.
        rlPushMatrix();
        rlTranslatef(0, kTorso + 0.02f, 0);
        if (!prone) rlRotatef(cp.headTwist, 0, 1, 0);
        rlRotatef(-std::clamp(a.lookPitch * RAD2DEG, -60.0f, 60.0f) - (prone ? 60.0f : 0.0f) + (prone ? 0.0f : cp.head - cp.lean * 0.6f), 1, 0, 0);
        Box({ 0, 0.15f, 0 }, { 0.27f, 0.29f, 0.29f }, kSuit);
        Box({ 0, 0.16f, 0.13f }, { 0.21f, 0.13f, 0.04f }, kVisor);
        Box({ 0, 0.30f, -0.02f }, { 0.12f, 0.03f, 0.18f }, accent);
        if (a.headlamp) Box({ 0, 0.27f, 0.14f }, { 0.07f, 0.05f, 0.03f }, { 255, 245, 210, 255 }, true);
        rlPopMatrix();
        // Arms: swinging against the legs when walking; the right one swings the held tool when acting.
        for (int s = 0; s < 2; ++s) {
            const float side = s == 0 ? 1.0f : -1.0f;
            const bool right = s == 0;
            float shoulder = -stride * 32.0f * sinf(gait + (s == 0 ? 0.0f : PI));  // opposite the leg on its side
            float elbow = 15.0f + stride * 20.0f;
            float spread = 6.0f;
            if (crouch) { shoulder = 25.0f; elbow = 40.0f; }
            if (airborne) { shoulder = 40.0f; spread = 30.0f; elbow = 20.0f; }
            if (a.flying) { shoulder = -10.0f; spread = 12.0f; elbow = 5.0f; }
            if (a.swimming) { shoulder = 90.0f + 60.0f * sinf(gait + (s ? PI : 0.0f)); elbow = 15.0f; } // strokes
            if (prone && !a.swimming) { shoulder = 150.0f; elbow = 20.0f; }              // arms ahead, on the ground
            if (right && !a.held.empty() && a.action == 0 && !a.swimming && !prone) { shoulder = 35.0f; elbow = 55.0f; } // holding it ready
            if (!right && cp.guardW > 0.0f && !a.swimming && !prone) { // (#3240) the guard arm
                shoulder += (cp.lShoulder - shoulder) * cp.guardW; elbow += (cp.lElbow - elbow) * cp.guardW; spread += 10.0f * cp.guardW;
            }
            if (right && cp.arm && !a.swimming && !prone) { shoulder = cp.shoulder; elbow = cp.elbow; } // (#3240) the attack drives it
            else if (right && a.action > 0) { // a swing: raised back, then down through the stroke
                const float p = std::clamp(a.actionPhase, 0.0f, 1.0f);
                const float up = p < 0.35f ? p / 0.35f : 1.0f - (p - 0.35f) / 0.65f;
                shoulder = (a.action == 3 ? 60.0f : 30.0f) + up * (a.action == 2 ? 110.0f : 130.0f);
                elbow = 20.0f + up * 30.0f;
            }
            rlPushMatrix();
            rlTranslatef(side * kShoulderHalf, kTorso * 0.92f, 0);
            rlRotatef(side * spread, 0, 0, 1);
            rlRotatef(-shoulder, 1, 0, 0);
            Limb(0.11f, kUpperArm, 0.12f, kSuit);
            rlTranslatef(0, -kUpperArm, 0);
            rlRotatef(-elbow, 1, 0, 0);
            Limb(0.10f, kForearm, 0.11f, kSuit);
            Box({ 0, -kForearm - 0.04f, 0 }, { 0.11f, 0.09f, 0.12f }, kSuitDark);    // the glove
            if (right) { rlTranslatef(0, -kForearm - 0.05f, 0); HeldItem(a.held); }
            rlPopMatrix();
        }
        rlPopMatrix(); // torso
        rlPopMatrix(); // whole figure
    }

    // RAYLIBGAME_AVATAR_GLTF: a glTF / glb body instead of the boxes (static for now: no animation), scaled to 1.7 m.
    Model gltfModel{}; bool gltfTried = false; float gltfScale = 1.0f;
    bool GltfReady() {
        if (gltfTried) return gltfModel.meshCount > 0;
        gltfTried = true;
        const char* path = getenv("RAYLIBGAME_AVATAR_GLTF");
        if (!path || !*path || !FileExists(path)) return false;
        gltfModel = LoadModel(path);
        if (gltfModel.meshCount <= 0) return false;
        const BoundingBox bb = GetModelBoundingBox(gltfModel);
        gltfScale = 1.7f / std::max(bb.max.y - bb.min.y, 0.01f);
        return true;
    }
}

std::vector<AvatarState>& Avatar_TestAvatars() {
    static std::vector<AvatarState> list;
    return list;
}

AvatarState Avatar_FromPlayer(const Player& p, uint32_t session) {
    AvatarState a;
    a.session = session;
    a.position = p.position;
    a.up = p.up;
    Vector3 f = Vector3Subtract(p.forward, Vector3Scale(p.up, Vector3DotProduct(p.forward, p.up)));
    a.facing = Vector3LengthSqr(f) > 1e-6f ? Vector3Normalize(f) : Vector3{ 0, 0, 1 };
    a.lookPitch = asinf(std::clamp(Vector3DotProduct(Vector3Normalize(p.forward), p.up), -1.0f, 1.0f));
    a.velocity = p.velocity;
    a.posture = p.posture;
    a.grounded = p.grounded;
    a.flying = p.flyMode || p.hovering;
    a.swimming = p.inWater && !p.grounded;
    a.jetpack = p.jetpackFiring;
    return a;
}

// (#2452) The pose of the avatar .glb from the avatar's state (the code rig's rules, DrawBody):
//   idle -> walk -> run by the eased ground speed, the walk and run clips on the gait phase (a cycle = 2.8 m, as the code);
//   crouch and jump eased in over 0.15 s (jump from the moment it left the ground); a swing (action) on the right arm's
//   chain only, so the legs keep walking; a held tool raises the right forearm (DrawBody's 35 and 55 degrees); the head
//   pitches with the look. GUESS: the walk/run blend speeds (full walk at 1.5 m/s, full run at 6 m/s).
// (#2646) Prone, swimming and flying: their own clip (limbs only, the figure upright), the still pose (time 0) with the
// cycle blended in by speed (full at 1.5 m/s); the whole figure laid forward or leaned into the motion here, as DrawBody.
// A model without that clip leaves those avatars to the code body.
// (#2863) A humanoid creature with its own model on the same rig (AvatarState::model, e.g. "creature:shade") is posed by
// the same rules; one without it wears the player's. Its materials need not be the suit's: an absent one is not tinted.
void Avatar_SubmitArt(Scene& world, const std::vector<AvatarState>& avatars) {
    if (avatars.empty()) return;
    struct Rig { uint64_t gen = 0; int idle, walk, run, crouch, jump, swing, prone, swim, fly, head, upperR, foreR, handR, suit, accent, trim, spine, upperL, foreL; };
    static std::unordered_map<std::string, Rig> rigs; // by models.txt id
    const double now = GameClock();
    static art::Pose pose, other, mix;
    static std::vector<Matrix> globals;
    for (const AvatarState& a : avatars) {
        const art::ModelEntry* entry = nullptr;
        std::string id = a.model;
        auto model = id.empty() ? nullptr : art::ArtModelFor(id, &entry);
        if (!model) model = art::ArtModelFor(id = "avatar:player", &entry);
        if (!model) continue;
        const art::ArtModel& m = *model;
        Rig& rig = rigs[id];
        if (rig.gen != m.generation) {
            auto clip = [&](const char* s) { return art::ClipFor(m, entry, s); };
            rig = { m.generation, clip("idle"), clip("walk"), clip("run"), clip("crouch"), clip("jump"), clip("swing"),
                    clip("prone"), clip("swim"), clip("fly"),
                    m.nodeIndex("head"), m.nodeIndex("upperarm_R"), m.nodeIndex("forearm_R"), m.nodeIndex("hand_R"), m.materialIndex("suit"),
                    m.materialIndex("accent"), m.materialIndex("trim"), m.nodeIndex("spine"), m.nodeIndex("upperarm_L"), m.nodeIndex("forearm_L") };
        }
        const bool lying = a.posture == Player::Posture::Prone || a.swimming; // DrawBody's "prone"
        const int special = a.swimming ? rig.swim : lying ? rig.prone : a.flying ? rig.fly : -2; // -2: on foot
        if (special == -1) continue; // no clip for this state: the code body
        const Vector3 base = (a.position - world.renderOrigin).toFloat();
        if (Vector3Distance(base, world.camera.position) > 160.0f) continue;
        Anim& an = Animate(a, now);
        const CombatPose cpNow = CombatNow(an, a, now); // (#3276) every frame, in view or not: the blend stays continuous
        const Vector3 u = Vector3Normalize(a.up), f = Vector3Normalize(a.facing);
        if (!world.inView(Vector3Add(base, u), 1.8f)) continue;
        const Vector3 r = Vector3CrossProduct(u, f);
        auto sample = [&](int c, float t, bool loop, art::Pose& out) { art::RestPose(m, out); if (c >= 0) art::SampleClip(m, c, t, loop, out); };
        auto blend = [&](int c, float t, bool loop, float w) {
            if (c < 0 || w <= 0.01f) return;
            sample(c, t, loop, other);
            art::BlendPoses(pose, other, std::min(w, 1.0f), mix); pose.local.swap(mix.local);
        };
        auto phase = [&](int c) { return c >= 0 ? an.gait / (2.0f * PI) * m.clips[c].duration : 0.0f; };
        if (special >= 0) {
            if (a.flying) sample(special, (float)now, true, pose); // a slow bob
            else { sample(special, 0.0f, true, pose); blend(special, phase(special), true, an.speed / 1.5f); }
        } else {
            sample(rig.idle, (float)now + (float)(a.session % 97) * 0.37f, true, pose);
            blend(rig.walk, phase(rig.walk), true, an.speed / 1.5f);
            blend(rig.run, phase(rig.run), true, (an.speed - 3.0f) / 3.0f);
            blend(rig.crouch, (float)now, true, an.crouchW);
            blend(rig.jump, an.airSince < 0.0 ? 0.0f : (float)(now - an.airSince), false, an.airW);
        }
        globals.resize(m.nodes.size());
        // A bone turned about the model's x (right), as DrawBody's rlRotatef(.., 1, 0, 0): - swings an arm forward, tips the
        // head back. In model axes, not the bone's (the export's bone frames differ from the code rig's):
        // local' = parent^-1 * turn * parent * local.
        auto turn = [&](int node, float deg) {
            if (node < 0) return;
            art::NodeGlobals(m, pose, globals.data());
            const int parent = m.nodes[node].parent;
            const Quaternion p = parent >= 0 ? QuaternionNormalize(QuaternionFromMatrix(globals[parent])) : QuaternionIdentity();
            const Quaternion q = QuaternionFromAxisAngle({ 1, 0, 0 }, deg * DEG2RAD);
            Quaternion& r = pose.local[node].r;
            r = QuaternionNormalize(QuaternionMultiply(QuaternionMultiply(QuaternionMultiply(QuaternionInvert(p), q), p), r));
        };
        // (#3240) The same turn about any axis of the avatar's frame (x right, y up, z forward), carried into the model's axes
        // through the placement (an export may stand on another up axis).
        const Matrix pinv = MatrixInvert(entry->placement());
        const Vector3 po = Vector3Transform({ 0, 0, 0 }, pinv);
        auto turnAbout = [&](int node, Vector3 axis, float deg) {
            if (node < 0 || fabsf(deg) < 0.01f) return;
            art::NodeGlobals(m, pose, globals.data());
            const int parent = m.nodes[node].parent;
            const Quaternion p = parent >= 0 ? QuaternionNormalize(QuaternionFromMatrix(globals[parent])) : QuaternionIdentity();
            const Quaternion q = QuaternionFromAxisAngle(Vector3Normalize(Vector3Subtract(Vector3Transform(axis, pinv), po)), deg * DEG2RAD);
            Quaternion& r = pose.local[node].r;
            r = QuaternionNormalize(QuaternionMultiply(QuaternionMultiply(QuaternionMultiply(QuaternionInvert(p), q), p), r));
        };
        const CombatPose cp = lying || a.flying ? CombatPose{} : cpNow;
        if (cp.arm) { // the attack drives the right arm (DrawBody's shoulder and elbow)
            turn(rig.upperR, -cp.shoulder);
            turn(rig.foreR, -cp.elbow);
        } else if (a.action > 0 && rig.swing >= 0) { // the right arm only
            sample(rig.swing, std::clamp(a.actionPhase, 0.0f, 1.0f) * m.clips[rig.swing].duration, false, other);
            for (int n : { rig.upperR, rig.foreR, rig.handR }) if (n >= 0) pose.local[n] = other.local[n];
        } else if (!a.held.empty() && !lying) {
            turn(rig.upperR, -35.0f);
            turn(rig.foreR, -55.0f);
        }
        if (cp.guardW > 0.0f) { turn(rig.upperL, -cp.lShoulder * cp.guardW); turn(rig.foreL, -cp.lElbow * cp.guardW); }
        // The chest after the arms (they ride on it): turned, tipped, leaned; then the head back toward the foe.
        turnAbout(rig.spine, { 0, 1, 0 }, cp.twist);
        turnAbout(rig.spine, { 0, 0, 1 }, cp.side);
        turnAbout(rig.spine, { 1, 0, 0 }, -cp.lean);
        turnAbout(rig.head, { 0, 1, 0 }, cp.headTwist);
        turn(rig.head, -std::clamp(a.lookPitch * RAD2DEG, -60.0f, 60.0f) - cp.head + cp.lean * 0.6f);
        // Planted feet (#3088's solver): the left foot forward, the right back, the knees taking the drop.
        const float sw = lying || a.flying || an.crouchW > 0.5f || an.airW > 0.1f ? 0.0f : StanceW(an);
        float dropNow = 0.0f;
        legs::Layout lay;
        if (sw > 0.01f && legs::RigLayout(m, entry->placement(), lay)) {
            dropNow = cp.drop * sw;
            legs::Result res;
            res.weight = sw;
            for (int i = 0; i < lay.n; ++i)
                res.foot[i] = { lay.hip[i].x, lay.sole[i] + dropNow, lay.hip[i].z + (lay.side[i] < 0 ? 0.18f : -0.16f) * cp.stance };
            legs::ApplyToRig(m, entry->placement(), res, pose);
        }
        ArtTint tint; // the suit in the picked colour, the chest stripe and crest in the tier's accent (as DrawBody)
        const Color suit = SuitOf(a), accent = TierAccent(a.suitTier);
        tint.add(rig.suit, Linear(suit.r), Linear(suit.g), Linear(suit.b));
        tint.add(rig.accent, Linear(accent.r), Linear(accent.g), Linear(accent.b));
        tint.add(rig.trim, Linear(suit.r), Linear(suit.g), Linear(suit.b)); // (#2452) its own tile, a darker grey: SuitDarkOf
        const Matrix obj = { r.x, u.x, f.x, base.x, r.y, u.y, f.y, base.y, r.z, u.z, f.z, base.z, 0, 0, 0, 1 };
        // DrawBody's whole-figure turn, in the avatar's frame (x right, y up, z forward): lying forward along the ground,
        // the feet where they stood (rlTranslatef(0, 0.18, -0.75) then rlRotatef(90, 1, 0, 0)), or leaning into a flight.
        Matrix figure = MatrixIdentity();
        if (lying) figure = MatrixMultiply(MatrixRotateX(90.0f * DEG2RAD), MatrixTranslate(0.0f, 0.18f, -0.75f));
        else if (a.flying) figure = MatrixRotateX(std::min(35.0f, std::clamp(an.speed / 6.0f, 0.0f, 1.0f) * 35.0f) * DEG2RAD);
        else if (dropNow > 0.0f) figure = MatrixTranslate(0.0f, -dropNow, 0.0f); // (#3240) the weight sunk into the stance
        const Matrix toRender = MatrixMultiply(MatrixMultiply(entry->placement(), figure), obj);
        ArtDraw_Submit(model, toRender, tint, &pose);
        if (rig.handR >= 0 && rig.foreR >= 0) {
            // The code's hand frame (HeldItem): y back up the forearm, x right, z = x cross y; its origin 5 cm past the
            // wrist. Built from the joints' places, not the bone's axes.
            art::NodeGlobals(m, pose, globals.data());
            const Matrix& gh = globals[rig.handR];
            const Matrix& ge = globals[rig.foreR];
            const Vector3 wrist = { gh.m12, gh.m13, gh.m14 }, elbow = { ge.m12, ge.m13, ge.m14 };
            const Vector3 y = Vector3Normalize(Vector3Subtract(elbow, wrist));
            const Vector3 z = Vector3Normalize(Vector3CrossProduct({ 1, 0, 0 }, y)), x = Vector3CrossProduct(y, z);
            const Vector3 o = Vector3Subtract(wrist, Vector3Scale(y, 0.05f));
            const Matrix hand = { x.x, y.x, z.x, o.x, x.y, y.y, z.y, o.y, x.z, y.z, z.z, o.z, 0, 0, 0, 1 };
            const Matrix handR = MatrixMultiply(hand, toRender);
            // (#2665) A ranged weapon with its art model (models.txt "item:<id>", as the first-person view) drawn by it at
            // the hand; the code item is then skipped. Grips (GUESS): the bow's stave and the sling's cords along the
            // tools' upright (HeldItem's 80 degrees about x: the stave up, the cords hanging down); the stone in the palm.
            const bool ranged = a.held == "weapon_bow" || a.held == "weapon_sling" || a.held == "throwing_stone";
            // (#2780) A spell focus too: upright as a tool, its grip wrap (0.14 m below the model's origin) in the fist. Its
            // runes are drawn carved: the avatar state names the item, not the copy, so an inscribed one is not known here.
            const bool focus = !ranged && !a.held.empty() && Magic_Enabled() && Foci_Find(a.held) >= 0;
            // (#2672 batch G) A tool (pickaxe, axe, shovel, hoe) by its type's model, as the first-person view, its "head"
            // tinted the tier's colour. The code tool's 0.56 m handle centred 0.2 m up the grip; the model's is 0.42 m.
            const ToolSpec tool = ranged || focus ? ToolSpec{} : ToolOf(a.held);
            const art::ModelEntry* he = nullptr;
            const auto heldArt = ranged || focus ? art::ArtModelFor("item:" + a.held, &he)
                               : tool.type != ToolType::Hands ? art::ArtModelFor(std::string("item:") + ToolTypeName(tool.type), &he) : nullptr;
            if (heldArt && tool.type != ToolType::Hands) {
                constexpr float k = 0.56f / 0.42f;
                const Matrix grip = MatrixMultiply(MatrixMultiply(MatrixScale(k, k, k), MatrixTranslate(0.0f, 0.2f, 0.0f)), MatrixRotateX(80.0f * DEG2RAD));
                ArtTint tint;
                const Color head = ToolTier(tool.tier);
                tint.add(heldArt->materialIndex("head"), powf(head.r / 255.0f, 2.2f), powf(head.g / 255.0f, 2.2f), powf(head.b / 255.0f, 2.2f));
                ArtDraw_Submit(heldArt, MatrixMultiply(MatrixMultiply(he->placement(), grip), handR), tint);
            } else if (heldArt && focus) {
                const Matrix grip = MatrixMultiply(MatrixTranslate(0.0f, 0.14f, 0.0f), MatrixRotateX(80.0f * DEG2RAD));
                ArtDraw_Submit(heldArt, MatrixMultiply(MatrixMultiply(he->placement(), grip), handR), FocusRunesTint(*heldArt, a.held, false, 1.0f));
            } else if (heldArt) {
                const Matrix grip = a.held == "throwing_stone" ? MatrixTranslate(0.0f, -0.06f, 0.04f) : MatrixRotateX(80.0f * DEG2RAD);
                ArtDraw_Submit(heldArt, MatrixMultiply(MatrixMultiply(he->placement(), grip), handR));
            }
            artHands[a.session] = { handR, !heldArt };
        } else {
            artHands[a.session] = { MatrixIdentity(), false }; // no hand joint: nothing held drawn
        }
    }
}

void Avatar_Draw3D(Scene& world, const std::vector<AvatarState>& avatars) {
    if (avatars.empty()) return;
    const double now = GameClock();
    const bool gltf = GltfReady();
    for (const AvatarState& a : avatars) {
        if (!previewing) { // (#2452) drawn by its .glb (Avatar_SubmitArt): only what it holds, at its hand
            auto it = artHands.find(a.session);
            if (it != artHands.end()) {
                const ArtHand hand = it->second;
                artHands.erase(it);
                if (hand.has) {
                    rlPushMatrix();
                    rlMultMatrixf(MatrixToFloat(hand.m));
                    HeldItem(a.held);
                    rlPopMatrix();
                }
                continue;
            }
        }
        const Vector3 base = (a.position - world.renderOrigin).toFloat();
        const float dist = Vector3Distance(base, world.camera.position);
        if (dist > 160.0f) continue; // like the animals
        Anim& an = Animate(a, now);
        const CombatPose cpNow = CombatNow(an, a, now); // (#3276) every frame, in view or not: the blend stays continuous
        const float stride = std::clamp(an.speed / 6.0f, 0.0f, 1.0f); // 0 standing .. 1 running
        const Vector3 u = Vector3Normalize(a.up), f = Vector3Normalize(a.facing);
        // (#2140) Out of view: a 2 m figure with a held tool (after the gait update, so the stride stays continuous).
        if (!world.inView(Vector3Add(base, u), 1.8f)) continue;
        const Vector3 r = Vector3CrossProduct(u, f);
        const Matrix m = { r.x, u.x, f.x, base.x, r.y, u.y, f.y, base.y, r.z, u.z, f.z, base.z, 0, 0, 0, 1 };
        rlPushMatrix();
        rlMultMatrixf(MatrixToFloat(m));
        if (gltf) {
            rlDrawRenderBatchActive();
            DrawModel(gltfModel, { 0, 0, 0 }, gltfScale, WHITE);
        } else {
            DrawBody(a, an.gait, stride, dist > 60.0f, cpNow, StanceW(an));
        }
        rlPopMatrix();
    }
}

void Avatar_DrawNameplates(Scene& world, const std::vector<AvatarState>& avatars) {
    for (const AvatarState& a : avatars) {
        if (a.name.empty()) continue;
        const Vector3 base = (a.position - world.renderOrigin).toFloat();
        const Vector3 head = Vector3Add(base, Vector3Scale(Vector3Normalize(a.up), a.posture == Player::Posture::Prone ? 0.8f : a.posture == Player::Posture::Crouch ? 1.55f : 2.0f));
        const float dist = Vector3Distance(head, world.camera.position);
        const float fade = 1.0f - std::clamp((dist - 20.0f) / 40.0f, 0.0f, 1.0f); // full to 20 m, gone at 60 m
        if (fade <= 0.0f) continue;
        const Vector3 toHead = Vector3Subtract(head, world.camera.position);
        if (Vector3DotProduct(toHead, Vector3Subtract(world.camera.target, world.camera.position)) <= 0.0f) continue; // behind
        const Vector2 sp = GetWorldToScreen(head, world.camera);
        const int fs = 20, w = MeasureText(a.name.c_str(), fs);
        DrawRectangle((int)sp.x - w / 2 - 6, (int)sp.y - fs / 2 - 3, w + 12, fs + 6, Fade(BLACK, 0.45f * fade));
        DrawText(a.name.c_str(), (int)sp.x - w / 2, (int)sp.y - fs / 2, fs, Fade(RAYWHITE, fade));
        if (a.suitColor.a > 0) // (#341) a thin bar of the player's colour under the name
            DrawRectangle((int)sp.x - w / 2 - 6, (int)sp.y + fs / 2 + 3, w + 12, 3, Fade(Color{ a.suitColor.r, a.suitColor.g, a.suitColor.b, 255 }, fade));
    }
}

// (#822) The inventory screen's player preview: one avatar alone in `target`, lit like the world where it stands (sun,
// shadows, ambient), seen from `eye` towards `at` (render space). Call outside the world's 3D pass and outside ImGui.
void Avatar_DrawPreview(Scene& world, const AvatarState& a, RenderTexture2D& target, Vector3 eye, Vector3 at, Vector3 up) {
    BeginTextureMode(target);
    ClearBackground(Color{ 18, 25, 36, 255 });
    Camera3D cam{};
    cam.position = eye; cam.target = at; cam.up = up; cam.fovy = 32.0f; cam.projection = CAMERA_PERSPECTIVE;
    const Camera3D saved = world.camera;
    world.camera = cam; // (the batch lights from the camera's place: the preview's)
    // (#913 review) A studio light, not the world's: at night the world-lit figure was near-black on the dark panel. A key
    // light from the camera's side and above, bright ambient, no fog; the world's lighting comes back after.
    const Vector3 sun0 = world.frameSun, amb0 = world.frameAmbient, ambUp0 = world.frameAmbientUp, fade0 = world.sunFade, light0 = world.lightDirection;
    const float fog0 = world.frameFogDensity, moon0 = world.moonLight;
    const Vector3 key = Vector3Normalize(Vector3Add(Vector3Normalize(Vector3Subtract(eye, at)), Vector3Scale(up, 0.8f)));
    world.frameSun = key; world.lightDirection = key; world.sunFade = { 0, 0, 0 }; world.moonLight = 0.0f;
    world.frameAmbient = { 0.32f, 0.33f, 0.36f }; world.frameAmbientUp = { 0.40f, 0.42f, 0.46f }; world.frameFogDensity = 0.0f;
    BeginMode3D(cam);
    const std::vector<AvatarState> one{ a };
    previewing = true; // (#2452) the code body here: the .glb draws only in the world pass
    Avatar_Draw3D(world, one);
    previewing = false;
    InstanceBatch_Flush(world);
    EndMode3D();
    world.frameSun = sun0; world.frameAmbient = amb0; world.frameAmbientUp = ambUp0; world.sunFade = fade0; world.lightDirection = light0;
    world.frameFogDensity = fog0; world.moonLight = moon0;
    world.camera = saved;
    EndTextureMode();
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
float Sh(const CombatPose& p) { return p.arm ? p.shoulder : 35.0f; }
} // namespace

TEST(AvatarFromPlayer, JetpackFiringCarries) {
    Player p;
    p.forward = { 0, 0, 1 };
    p.up = { 0, 1, 0 };
    p.jetpackFiring = true;
    EXPECT_TRUE(Avatar_FromPlayer(p, 1).jetpack);
    p.jetpackFiring = false;
    EXPECT_FALSE(Avatar_FromPlayer(p, 1).jetpack);
}

TEST(AvatarCombatBlend, OffIsCombatOf) {
    // Run the scenario calling both BlendCombat(on=false) and CombatOf each frame; every float field and arm must match.
    const float dt = 1.0f / 60.0f;
    double now = 10.0;
    AvatarState a;
    a.held = "torch";
    Anim an;

    for (int i = 0; i < 50; ++i) {
        if (i < 20) {
            a.combat = 1;
            a.combatT = 0.9f * i / 19;
        } else {
            a.combat = 0;
            a.combatT = 0.0f;
            a.hitAge = (i - 20) * dt;
            a.hitSide = 0.5f;
        }
        CombatPose blended = BlendCombat(an, a, now, dt, false);
        CombatPose raw = CombatOf(a, now);

        EXPECT_FLOAT_EQ(blended.twist, raw.twist);
        EXPECT_FLOAT_EQ(blended.lean, raw.lean);
        EXPECT_FLOAT_EQ(blended.side, raw.side);
        EXPECT_FLOAT_EQ(blended.drop, raw.drop);
        EXPECT_FLOAT_EQ(blended.head, raw.head);
        EXPECT_FLOAT_EQ(blended.headTwist, raw.headTwist);
        EXPECT_FLOAT_EQ(blended.shoulder, raw.shoulder);
        EXPECT_FLOAT_EQ(blended.elbow, raw.elbow);
        EXPECT_FLOAT_EQ(blended.guardW, raw.guardW);
        EXPECT_FLOAT_EQ(blended.lShoulder, raw.lShoulder);
        EXPECT_FLOAT_EQ(blended.lElbow, raw.lElbow);
        EXPECT_FLOAT_EQ(blended.stance, raw.stance);
        EXPECT_EQ(blended.arm, raw.arm);

        now += dt;
    }
}

TEST(AvatarCombatBlend, AHitCuttingTheWindUpIsContinuous) {
    // Run the scenario twice: once with on=false, once with on=true. Off: the shoulder jump at frame 19->20 is > 60 degrees.
    // On: every frame-to-frame shoulder change is < 0.5 * that off jump, the change at frame 19->20 is under a third of
    // the snap (one frame of travel, not a freeze), and by frame 49 |Sh - 35| < 2.
    const float dt = 1.0f / 60.0f;

    auto runScenario = [&](bool on) -> std::vector<float> {
        double now = 10.0;
        AvatarState a;
        a.held = "torch";
        Anim an;
        std::vector<float> shoulders(50);
        for (int i = 0; i < 50; ++i) {
            if (i < 20) {
                a.combat = 1;
                a.combatT = 0.9f * i / 19;
            } else {
                a.combat = 0;
                a.combatT = 0.0f;
                a.hitAge = (i - 20) * dt;
                a.hitSide = 0.5f;
            }
            CombatPose p = BlendCombat(an, a, now, dt, on);
            shoulders[i] = Sh(p);
            now += dt;
        }
        return shoulders;
    };

    std::vector<float> off = runScenario(false);
    std::vector<float> on = runScenario(true);

    // Off: the shoulder change from frame 19 to 20 is > 60 degrees (the snap this fixes)
    float offJump = fabsf(off[20] - off[19]);
    EXPECT_GT(offJump, 60.0f);

    // On: every frame-to-frame shoulder change is < 0.5 * that off jump
    for (int i = 1; i < 50; ++i) {
        float change = fabsf(on[i] - on[i - 1]);
        EXPECT_LT(change, 0.5f * offJump);
    }

    // On: the change at frame 19->20 is under a third of the snap: the event frame moves one frame of travel
    float onJump = fabsf(on[20] - on[19]);
    EXPECT_LT(onJump, 0.35f * offJump);

    // On: by frame 49 |Sh - 35| < 2
    EXPECT_LT(fabsf(on[49] - 35.0f), 2.0f);
}

TEST(AvatarCombatBlend, GuardFades) {
    // a.held = "torch", combat 0; 10 frames guard false, then 30 frames guard true, BlendCombat on=true:
    // guardW is never above the previous frame's + 0.5, it is < 0.5 on the first guard frame, and > 0.95 by the last frame.
    const float dt = 1.0f / 60.0f;
    double now = 10.0;
    AvatarState a;
    a.held = "torch";
    a.combat = 0;
    a.combatT = 0.0f;
    Anim an;

    float prevGuardW = 0.0f;

    for (int i = 0; i < 40; ++i) {
        a.guard = (i >= 10);
        CombatPose p = BlendCombat(an, a, now, dt, true);

        // guardW is never above the previous frame's + 0.5
        EXPECT_LE(p.guardW, prevGuardW + 0.5f);

        if (i == 10) {
            // first guard frame: guardW < 0.5
            EXPECT_LT(p.guardW, 0.5f);
        }

        prevGuardW = p.guardW;
        now += dt;
    }

    // by the last frame (i=39): guardW > 0.95
    // Re-run to get the last frame's value
    double now2 = 10.0;
    Anim an2;
    float lastGuardW = 0.0f;
    for (int i = 0; i < 40; ++i) {
        a.guard = (i >= 10);
        CombatPose p = BlendCombat(an2, a, now2, dt, true);
        lastGuardW = p.guardW;
        now2 += dt;
    }
    EXPECT_GT(lastGuardW, 0.95f);
}
#endif // RAYLIBGAME_UNIT_TESTS
