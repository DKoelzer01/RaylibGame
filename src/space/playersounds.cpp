#include "playersounds.h"

#include "audio.h"
#include "player.h"
#include "scene.h"
#include "simclock.h"
#include "survival.h"
#include "worldtypes.h"

#include <raylib.h>
#include <raymath.h>

namespace {
    constexpr float kTakeOffSpeed = 3.0f;           // m/s up: a jump (5 m/s), not a slope's crest
    constexpr float kSwimStroke = 1.4f, kRung = 0.6f; // m a sound
    constexpr double kHurtPeriod[6] = { 1.5, 2.0, 6.0, 2.5, 1.2, 2.0 }; // s, in the tracker's order
    constexpr float kLowOxygen = 25.0f, kCriticalOxygen = 10.0f; // %: the alarm at or below; Critical priority below
    constexpr float kAlarmRearm = 30.0f; // %: re-armed only above, so a level hovering at the threshold keeps the period
    constexpr double kAlarmPeriod = 10.0; // s
}

void PlayerSoundTracker::update(const PlayerSoundSample& s, double now, std::vector<PlayerCue>& out) {
    if (s.worldLoading) { *this = PlayerSoundTracker{}; return; } // the next sample is the new world's baseline
    if (!known) { known = true; last = s; return; }
    if (s.dead != last.dead) out.push_back(s.dead ? PlayerCue::Death : PlayerCue::Respawn);
    if (!s.dead) {
        if (last.grounded && !s.grounded && !s.onLadder && !s.swimming && !s.flying && s.upSpeed > kTakeOffSpeed && now >= nextJump) {
            out.push_back(PlayerCue::Jump);
            nextJump = now + 0.35;
        }
        const bool climbing = s.stepped && s.onLadder && !s.grounded; // (stale while the player isn't stepped)
        const bool swimming = s.stepped && s.swimming;
        if (swimming || climbing) {
            stroke += s.moved;
            if (stroke >= (climbing ? kRung : kSwimStroke)) { stroke = 0.0f; out.push_back(climbing ? PlayerCue::Climb : PlayerCue::Swim); }
        } else stroke = 0.0f;
        if (s.dodges > last.dodges) out.push_back(PlayerCue::Dodge);
        const bool hurt[6] = { s.suffocating, s.vacuum, s.starving, s.poisoned, s.burning, s.bleeding };
        for (int i = 0; i < 6; ++i)
            if (hurt[i] && now >= nextHurt[i]) {
                out.push_back((PlayerCue)((int)PlayerCue::HurtSuffocate + i));
                nextHurt[i] = now + kHurtPeriod[i];
            }
        if (s.oxygen > kAlarmRearm) nextAlarm = 0.0;
        else if (s.oxygen <= kLowOxygen && now >= nextAlarm) {
            out.push_back(s.oxygen < kCriticalOxygen ? PlayerCue::OxygenCritical : PlayerCue::OxygenLow);
            nextAlarm = now + kAlarmPeriod;
        }
    }
    last = s;
}

void PlayerSounds_Update(Scene& world, const Player& p, const SurvivalState& sv, bool stepped, bool worldLoading) {
    static PlayerSoundTracker tracker;
    static int jet = -1;
    static const Planetoid* body = nullptr;
    static DVec3 lastLocal;
    static double lastSim = -1.0, lastStep = 0.0;

    const double now = SimTime(), real = GetTime();
    if (now == lastSim && !worldLoading) { // no sim step this frame; for longer, the game is paused: the jet stops with it
        if (real - lastStep > 0.2 && jet >= 0) Audio_EmitterSetPlaying(jet, false);
        return;
    }
    if (worldLoading) body = nullptr;
    lastSim = now;
    lastStep = real;

    PlayerSoundSample s;
    s.stepped = stepped;
    s.worldLoading = worldLoading;
    s.dead = sv.dead;
    s.flying = p.flyMode || p.hovering;
    s.grounded = p.grounded;
    s.onLadder = p.onLadder;
    s.swimming = p.inWater && !p.grounded;
    s.upSpeed = Vector3DotProduct(p.groundVelocity(world), p.up);
    s.dodges = sv.dodges;
    if (!sv.invulnerable) {
        s.oxygen = sv.oxygen;
        s.suffocating = sv.oxygen <= 0.0f;
        s.vacuum = sv.inVacuum && sv.vacuumTime > 60.0f;
        s.starving = sv.food <= 0.0f;
        s.poisoned = sv.status.poison > 0.0f;
        s.burning = sv.status.burn > 0.0f;
        s.bleeding = sv.status.bleed > 0.0f;
    }
    if (p.nearest) { // moved in the body's frame: the planet's spin is not swimming
        const DVec3 local = p.nearest->toLocalD(p.position);
        if (body == p.nearest) {
            const double d = (local - lastLocal).length() * p.nearest->scale;
            s.moved = d < 3.0 ? (float)d : 0.0f; // (a teleport or respawn is not a stroke)
        }
        lastLocal = local;
    }
    body = p.nearest;

    static std::vector<PlayerCue> cues;
    cues.clear();
    tracker.update(s, now, cues);
    for (PlayerCue c : cues) PlayerCue_Play(c);

    // The jetpack: one looping emitter while fuel burns (v2; the old engine has no loops).
    const bool firing = stepped && p.jetpackFiring && !sv.dead && !p.flyMode;
    if (firing && jet < 0) {
        const int snd = Audio_Sound(PlayerCue_Name(PlayerCue::Jetpack));
        if (snd >= 0) jet = Audio_EmitterCreate(snd, AudioBus::Effects, AudioPriority::Normal, {}, false);
        if (jet >= 0) Audio_EmitterSetVolume(jet, 0.35f);
    }
    if (jet >= 0) Audio_EmitterSetPlaying(jet, firing);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

namespace {
    std::vector<PlayerCue> Cues(PlayerSoundTracker& t, const PlayerSoundSample& s, double now) {
        std::vector<PlayerCue> out;
        t.update(s, now, out);
        return out;
    }
}

TEST(PlayerSounds, JumpDodgeDeathAndRespawnSoundOnce) {
    PlayerSoundTracker t;
    PlayerSoundSample s;
    EXPECT_TRUE(Cues(t, s, 0.0).empty());
    s.grounded = false; s.upSpeed = 5.0f;
    EXPECT_EQ(Cues(t, s, 1.0), std::vector<PlayerCue>{ PlayerCue::Jump });
    EXPECT_TRUE(Cues(t, s, 1.1).empty());
    s.grounded = true; s.upSpeed = 0.0f;
    Cues(t, s, 2.0);
    s.grounded = false; s.upSpeed = -1.0f; // walked off a ledge
    EXPECT_TRUE(Cues(t, s, 2.1).empty());
    s.dodges = 1;
    EXPECT_EQ(Cues(t, s, 3.0), std::vector<PlayerCue>{ PlayerCue::Dodge });
    s.dead = true;
    EXPECT_EQ(Cues(t, s, 4.0), std::vector<PlayerCue>{ PlayerCue::Death });
    EXPECT_TRUE(Cues(t, s, 5.0).empty());
    s.dead = false;
    EXPECT_EQ(Cues(t, s, 6.0), std::vector<PlayerCue>{ PlayerCue::Respawn });
}

TEST(PlayerSounds, DamageOverTimeRepeatsAtItsPeriodByType) {
    PlayerSoundTracker t;
    PlayerSoundSample s;
    Cues(t, s, 0.0);
    s.burning = true;
    EXPECT_EQ(Cues(t, s, 10.0), std::vector<PlayerCue>{ PlayerCue::HurtBurn });
    EXPECT_TRUE(Cues(t, s, 11.0).empty());
    EXPECT_EQ(Cues(t, s, 11.3), std::vector<PlayerCue>{ PlayerCue::HurtBurn });
    s.burning = false; s.suffocating = true;
    EXPECT_EQ(Cues(t, s, 12.0), std::vector<PlayerCue>{ PlayerCue::HurtSuffocate });
}

TEST(PlayerSounds, SwimAndClimbStrokesFollowTheDistanceMoved) {
    PlayerSoundTracker t;
    PlayerSoundSample s;
    Cues(t, s, 0.0);
    s.grounded = false; s.swimming = true; s.moved = 0.8f;
    EXPECT_TRUE(Cues(t, s, 1.0).empty());
    EXPECT_EQ(Cues(t, s, 2.0), std::vector<PlayerCue>{ PlayerCue::Swim });
    s.swimming = false; s.onLadder = true; s.moved = 0.7f;
    EXPECT_EQ(Cues(t, s, 3.0), std::vector<PlayerCue>{ PlayerCue::Climb });
    s.moved = 0.0f; // hanging still
    EXPECT_TRUE(Cues(t, s, 4.0).empty());
}

TEST(PlayerSounds, NoStrokesWhileThePlayerIsNotStepped) {
    PlayerSoundTracker t;
    PlayerSoundSample s;
    Cues(t, s, 0.0);
    s.grounded = false; s.swimming = true; s.moved = 2.0f; s.stepped = false; // aboard: swimming is stale
    EXPECT_TRUE(Cues(t, s, 1.0).empty());
    s.swimming = false; s.onLadder = true;
    EXPECT_TRUE(Cues(t, s, 2.0).empty());
}

TEST(PlayerSounds, LoadingASaveWhileDeadPlaysNoRespawn) {
    PlayerSoundTracker t;
    PlayerSoundSample s;
    Cues(t, s, 0.0);
    s.dead = true;
    Cues(t, s, 1.0);
    s.dead = false; s.worldLoading = true;
    EXPECT_TRUE(Cues(t, s, 2.0).empty());
    s.worldLoading = false;
    EXPECT_TRUE(Cues(t, s, 3.0).empty());
}

TEST(PlayerSounds, LowOxygenAlarmsAtTheThresholdEveryTenSecondsAndCriticalBelowTen) {
    PlayerSoundTracker t;
    PlayerSoundSample s;
    Cues(t, s, 0.0);
    s.oxygen = 25.1f;
    EXPECT_TRUE(Cues(t, s, 1.0).empty());
    s.oxygen = 25.0f;
    EXPECT_EQ(Cues(t, s, 2.0), std::vector<PlayerCue>{ PlayerCue::OxygenLow });
    EXPECT_TRUE(Cues(t, s, 11.9).empty());
    s.oxygen = 10.0f;
    EXPECT_EQ(Cues(t, s, 12.0), std::vector<PlayerCue>{ PlayerCue::OxygenLow });
    s.oxygen = 9.9f;
    EXPECT_TRUE(Cues(t, s, 13.0).empty()); // the period holds across the step to critical
    EXPECT_EQ(Cues(t, s, 22.0), std::vector<PlayerCue>{ PlayerCue::OxygenCritical });
}

TEST(PlayerSounds, LowOxygenAlarmStartsAgainAfterARefillAndAWorldLoad) {
    PlayerSoundTracker t;
    PlayerSoundSample s;
    Cues(t, s, 0.0);
    s.oxygen = 20.0f;
    EXPECT_EQ(Cues(t, s, 1.0), std::vector<PlayerCue>{ PlayerCue::OxygenLow });
    s.oxygen = 70.0f; // a canister
    EXPECT_TRUE(Cues(t, s, 2.0).empty());
    s.oxygen = 20.0f;
    EXPECT_EQ(Cues(t, s, 3.0), std::vector<PlayerCue>{ PlayerCue::OxygenLow });
    s.worldLoading = true;
    EXPECT_TRUE(Cues(t, s, 4.0).empty());
    s.worldLoading = false;
    EXPECT_TRUE(Cues(t, s, 5.0).empty()); // the new world's baseline
    EXPECT_EQ(Cues(t, s, 5.1), std::vector<PlayerCue>{ PlayerCue::OxygenLow });
}

TEST(PlayerSounds, LowOxygenAlarmKeepsItsPeriodWhileTheLevelHoversAtTheThreshold) {
    PlayerSoundTracker t;
    PlayerSoundSample s;
    Cues(t, s, 0.0);
    s.oxygen = 25.0f;
    EXPECT_EQ(Cues(t, s, 1.0), std::vector<PlayerCue>{ PlayerCue::OxygenLow });
    s.oxygen = 25.5f;
    EXPECT_TRUE(Cues(t, s, 2.0).empty());
    s.oxygen = 25.0f;
    EXPECT_TRUE(Cues(t, s, 3.0).empty());
}
#endif
