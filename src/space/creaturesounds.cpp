#include "creaturesounds.h"

#include "audio.h"
#include "spacesounds.h"
#include "music.h"
#include "worldtypes.h"
#include "playersession.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <raylib.h>

const char* CreatureSound_Voice(const std::string& f) {
    for (const char* v : { "beast", "lurker", "scavenger", "ooze", "undead", "construct" })
        if (f == v) return v;
    return "beast";
}

std::string CreatureSound_Fallback(CreatureEvent e, const std::string& faction) {
    return std::string("creature_") + CreatureEvent_Name(e) + "_" + CreatureSound_Voice(faction);
}

const char* CreatureSound_PassiveVoice(const std::string& species) {
    if (species == "clucker") return "fowl";
    return species == "woolback" || species == "plains_runner" || species == "hornhide" ? "grazer" : nullptr;
}

std::string CreatureSound_Name(const std::string& species, const std::string& faction, CreatureEvent e) {
    const char* voice = CreatureSound_PassiveVoice(species);
    if (!voice && faction == "villager") {
        if (e == CreatureEvent::Idle || e == CreatureEvent::Alert) return "";
        voice = "neutral";
    }
    return voice ? std::string("creature_") + CreatureEvent_Name(e) + "_" + voice : CreatureSound_Fallback(e, faction);
}

CreatureCue CreatureSound_ShieldCue(float shieldLeft, float absorbed) {
    if (absorbed <= 0.0f) return CreatureCue::Count;
    return shieldLeft <= 0.0f ? CreatureCue::ShieldBreak : CreatureCue::ShieldAbsorb;
}

CreatureCue CreatureSound_ShotCue(bool parried, bool dodged, bool blocked) {
    return parried ? CreatureCue::ShotParried : dodged ? CreatureCue::ShotDodged : blocked ? CreatureCue::ShotBlocked : CreatureCue::ShotHit;
}

bool CreatureSound_FromCreature(uint64_t owner) { return NetId_Kind(owner) == NetKind::Animal; }

bool CreatureSound_IsLarge(float longestSide, float age, const std::string& faction) {
    return faction != "villager" && longestSide * (0.6f + 0.4f * age) >= kLargeCreature;
}

bool CreatureSound_Stepped(float before, float after) {
    constexpr float kCycle = 6.2831853f; // the gait's radians
    return std::floor(before / kCycle) != std::floor(after / kCycle);
}

bool CreatureSound_FootfallAllowed(double now, double& last) {
    if (now >= last && now - last < kFootfallGap) return false; // (an earlier `now`: the clock restarted)
    last = now;
    return true;
}

void CreatureSounds_Footfall(const DVec3& at, float longestSide) {
    static double last = -1e9;
    if (!Audio_V2()) return;
    if ((float)(at - Audio_GetListener().pos).length() >= CreatureCue_Range(CreatureCue::Footfall)) return; // out of earshot: no slot taken
    if (!CreatureSound_FootfallAllowed(GetTime(), last)) return;
    CreatureCue_PlayAt(CreatureCue::Footfall, at, 1.0f, std::clamp(1.6f / std::max(0.1f, longestSide), 0.75f, 1.25f)); // bigger: lower
}

AudioPriority CreatureSound_Priority(CreatureEvent e) {
    switch (e) {
        case CreatureEvent::Telegraph: return AudioPriority::Critical; // an attack coming: never dropped (decided)
        case CreatureEvent::Alert: return AudioPriority::High;
        case CreatureEvent::Idle: return AudioPriority::Low;
        default: return AudioPriority::Normal;
    }
}

float CreatureSound_Pitch(const std::string& species) {
    const size_t h = std::hash<std::string>{}(species);
    return 0.88f + 0.24f * (float)(h % 1000) / 999.0f;
}

float CreatureSound_Danger(CreatureEvent e, float dist) {
    float level = 0.0f, range = 0.0f;
    switch (e) {
        case CreatureEvent::Telegraph: level = SpaceSound_Level("creature_danger_telegraph", 1.0f); range = 30.0f; break; // an attack winding up near you
        case CreatureEvent::Hurt: level = SpaceSound_Level("creature_danger_hurt", 0.8f); range = 30.0f; break;      // a fight
        case CreatureEvent::Alert: level = SpaceSound_Level("creature_danger_alert", 0.6f); range = 40.0f; break;     // it has noticed something
        default: return 0.0f;
    }
    if (dist >= range) return 0.0f;
    return level * std::clamp((range - dist) / (0.5f * range), 0.0f, 1.0f); // full within half the range
}

namespace {
    float threat = 0.0f;

    double lastHitSeen = -1e9; // sim time of the last taken hit already fed (the camera trauma reads the same fields)

    // (#4294) The damage points a hit taken since `seen` adds to combat danger: its strength (0..1, 20 damage = 1)
    // scaled back to points by kHitFullDanger. 0 when already seen or strengthless. Pure for tests.
    float CreatureSound_HitDamage(double lastHitAt, double seen, float lastHitStrength) {
        return lastHitAt > seen && lastHitStrength > 0.0f ? lastHitStrength * MusicTune::kHitFullDanger : 0.0f;
    }

    void OnEvent(const std::string& species, CreatureEvent e, uint64_t bodyId, Vector3 local, const std::string& rowSound) {
        if (!Audio_V2()) return;
        Planetoid* body = Planetoid::find(bodyId);
        if (!body) return;
        const DVec3 at = body->toWorldD(DVec3(local));
        const float dist = (float)(at - Audio_GetListener().pos).length();
        const CreatureSpec* spec = Creature_Spec(species);
        const std::string name = CreatureSound_Name(species, spec ? spec->faction : std::string(), e);
        if (name.empty()) return; // (#5255) a settler's idle and alert: silent
        const bool passive = CreatureSound_PassiveVoice(species) != nullptr; // (#5255) wildlife is no danger
        if (!passive) threat = std::max(threat, CreatureSound_Danger(e, dist));
        int snd = rowSound.empty() ? -1 : Audio_Sound(rowSound.c_str()); // the row's own sound when the asset slot has it
        if (snd < 0) snd = Audio_Sound(name.c_str());
        if (snd < 0) return;
        AudioAttenuation att;
        att.refDistance = 3.0f;
        att.maxDistance = e == CreatureEvent::Idle ? 30.0f : e == CreatureEvent::Telegraph ? 50.0f : 45.0f;
        att.lowpassDistance = 35.0f;
        static const float kVolume[5] = { 0.5f, 0.8f, 1.0f, 0.8f, 0.9f }; // idle, alert, telegraph, hurt, death
        Audio_PlaySoundAt(snd, at, AudioBus::Creatures, CreatureSound_Priority(e), SpaceSound_Level((std::string("creature_") + CreatureEvent_Name(e)).c_str(), kVolume[(int)e]) * (passive && e == CreatureEvent::Idle ? 0.6f : 1.0f), CreatureSound_Pitch(species), att); // (#5255) wildlife calls quietly
    }
}

void CreatureSounds_Init() {
    static bool done = false;
    if (done) return;
    done = true;
    auto previous = gCreatureEvent; // (another system may listen too: both are called)
    gCreatureEvent = [previous](const std::string& species, CreatureEvent e, uint64_t body, Vector3 local, const std::string& sound) {
        if (previous) previous(species, e, body, local, sound);
        OnEvent(species, e, body, local, sound);
    };
}

void CreatureSounds_Update(float dt) {
    // (#4294) Hits the local player took since the last frame: the music danger layer on the same curve as
    // creature threat. Runs even with audio off (the accumulation is harmless; Music_Reset clears it).
    const SurvivalState& sv = LocalSession().survival;
    const float hitDamage = CreatureSound_HitDamage(sv.lastHitAt, lastHitSeen, sv.lastHitStrength);
    if (hitDamage > 0.0f) { lastHitSeen = sv.lastHitAt; Music_NoteDamage(hitDamage); }
    if (!Audio_V2()) return;
    if (threat > 0.0f) Music_SetDanger(threat);
    threat = std::max(0.0f, threat - dt / 10.0f); // a fight's tension lingers ~10 s after the last call
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#1246): voices, names, priorities, pitch, danger ----
#include "unit_helpers.h"
#include <fstream>

TEST(CreatureSounds, CreatureLevelsInShippedFile) {
    std::ifstream in("resources/data/sound_levels.txt", std::ios::binary);
    ASSERT_TRUE(in);
    const std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    std::vector<std::pair<std::string, float>> parsed;
    ASSERT_TRUE(SpaceSound_ParseLevels(text, parsed));
    const auto find = [&](const char* n) {
        for (const auto& p : parsed) if (p.first == n) return p.second;
        return -1.0f;
    };
    EXPECT_FLOAT_EQ(find("creature_danger_telegraph"), 1.0f);
    EXPECT_FLOAT_EQ(find("creature_danger_hurt"), 0.8f);
    EXPECT_FLOAT_EQ(find("creature_danger_alert"), 0.6f);
    EXPECT_FLOAT_EQ(find("creature_idle"), 0.5f);
    EXPECT_FLOAT_EQ(find("creature_alert"), 0.8f);
    EXPECT_FLOAT_EQ(find("creature_telegraph"), 1.0f);
    EXPECT_FLOAT_EQ(find("creature_hurt"), 0.8f);
    EXPECT_FLOAT_EQ(find("creature_death"), 0.9f);
}

TEST(CreatureSounds, NamesVoicesAndPriorities) {
    EXPECT_STREQ(CreatureSound_Voice("lurker"), "lurker");
    EXPECT_STREQ(CreatureSound_Voice("construct"), "construct");
    EXPECT_STREQ(CreatureSound_Voice("wild"), "beast");
    EXPECT_STREQ(CreatureSound_Voice(""), "beast");
    EXPECT_EQ(CreatureSound_Fallback(CreatureEvent::Telegraph, "lurker"), "creature_telegraph_lurker"); // Lighting's naming
    EXPECT_EQ(CreatureSound_Fallback(CreatureEvent::Death, "ooze"), "creature_death_ooze");
    EXPECT_EQ(CreatureSound_Priority(CreatureEvent::Telegraph), AudioPriority::Critical);
    EXPECT_EQ(CreatureSound_Priority(CreatureEvent::Idle), AudioPriority::Low);
    const float a = CreatureSound_Pitch("thornback"), b = CreatureSound_Pitch("dusk_stalker");
    EXPECT_GE(a, 0.88f); EXPECT_LE(a, 1.12f);
    EXPECT_EQ(a, CreatureSound_Pitch("thornback")); // stable
    EXPECT_NE(a, b);
}

TEST(CreatureSounds, WildlifeAndSettlerVoices) { // (#5255)
    EXPECT_STREQ(CreatureSound_PassiveVoice("woolback"), "grazer");
    EXPECT_STREQ(CreatureSound_PassiveVoice("hornhide"), "grazer");
    EXPECT_STREQ(CreatureSound_PassiveVoice("clucker"), "fowl");
    EXPECT_EQ(CreatureSound_PassiveVoice("thornback"), nullptr);
    EXPECT_EQ(CreatureSound_Name("plains_runner", "", CreatureEvent::Death), "creature_death_grazer");
    EXPECT_EQ(CreatureSound_Name("settler", "villager", CreatureEvent::Idle), "");
    EXPECT_EQ(CreatureSound_Name("settler", "villager", CreatureEvent::Alert), "");
    EXPECT_EQ(CreatureSound_Name("settler", "villager", CreatureEvent::Hurt), "creature_hurt_neutral");
    EXPECT_EQ(CreatureSound_Name("tunnel_lurker", "lurker", CreatureEvent::Idle), "creature_idle_lurker");
}

TEST(CreatureSounds, ShieldAndShotCues) { // (#5255)
    EXPECT_EQ(CreatureSound_ShieldCue(16.0f, 0.0f), CreatureCue::Count);
    EXPECT_EQ(CreatureSound_ShieldCue(4.0f, 5.0f), CreatureCue::ShieldAbsorb);
    EXPECT_EQ(CreatureSound_ShieldCue(0.0f, 5.0f), CreatureCue::ShieldBreak);
    EXPECT_EQ(CreatureSound_ShotCue(false, false, false), CreatureCue::ShotHit);
    EXPECT_EQ(CreatureSound_ShotCue(true, false, false), CreatureCue::ShotParried);
    EXPECT_EQ(CreatureSound_ShotCue(false, true, false), CreatureCue::ShotDodged);
    EXPECT_EQ(CreatureSound_ShotCue(false, false, true), CreatureCue::ShotBlocked);
    EXPECT_TRUE(CreatureSound_FromCreature(NetId_Make(NetKind::Animal, 7)));
    EXPECT_FALSE(CreatureSound_FromCreature(NetId_Make(NetKind::Player, 7)));
    EXPECT_FALSE(CreatureSound_FromCreature(0));
}

TEST(CreatureSounds, FootfallsForLargeCreaturesOnePerCycleAndCapped) { // (#5255)
    EXPECT_TRUE(CreatureSound_IsLarge(1.8f, 1.0f, ""));
    EXPECT_TRUE(CreatureSound_IsLarge(1.3f, 1.0f, "lurker"));
    EXPECT_FALSE(CreatureSound_IsLarge(1.2f, 1.0f, ""));
    EXPECT_FALSE(CreatureSound_IsLarge(1.8f, 0.0f, ""));         // newborn
    EXPECT_FALSE(CreatureSound_IsLarge(1.8f, 1.0f, "villager"));
    EXPECT_FALSE(CreatureSound_Stepped(0.5f, 6.0f));
    EXPECT_TRUE(CreatureSound_Stepped(6.0f, 6.5f));
    double last = -1e9;
    EXPECT_TRUE(CreatureSound_FootfallAllowed(10.0, last));
    EXPECT_FALSE(CreatureSound_FootfallAllowed(10.05, last));
    EXPECT_TRUE(CreatureSound_FootfallAllowed(10.2, last));
    EXPECT_TRUE(CreatureSound_FootfallAllowed(1.0, last));
}

TEST(CreatureSounds, DangerUsesFileLevels) {
    EXPECT_FLOAT_EQ(CreatureSound_Danger(CreatureEvent::Telegraph, 5.0f), 1.0f);
    EXPECT_FLOAT_EQ(CreatureSound_Danger(CreatureEvent::Hurt, 5.0f), 0.8f);
    EXPECT_FLOAT_EQ(CreatureSound_Danger(CreatureEvent::Alert, 10.0f), 0.6f);
    EXPECT_FLOAT_EQ(CreatureSound_Danger(CreatureEvent::Alert, 40.0f), 0.0f);
}

TEST(CreatureSounds, DangerNearOnly) {
    EXPECT_FLOAT_EQ(CreatureSound_Danger(CreatureEvent::Telegraph, 5.0f), 1.0f);
    EXPECT_FLOAT_EQ(CreatureSound_Danger(CreatureEvent::Telegraph, 40.0f), 0.0f);
    EXPECT_GT(CreatureSound_Danger(CreatureEvent::Telegraph, 20.0f), 0.0f);
    EXPECT_LT(CreatureSound_Danger(CreatureEvent::Telegraph, 20.0f), 1.0f);
    EXPECT_FLOAT_EQ(CreatureSound_Danger(CreatureEvent::Alert, 10.0f), 0.6f);
    EXPECT_FLOAT_EQ(CreatureSound_Danger(CreatureEvent::Idle, 1.0f), 0.0f);
    EXPECT_FLOAT_EQ(CreatureSound_Danger(CreatureEvent::Death, 1.0f), 0.0f);
}

TEST(CreatureSounds, HitDamagePureMapping) {
    EXPECT_FLOAT_EQ(CreatureSound_HitDamage(10.0, 5.0, 0.5f), 10.0f);
    EXPECT_FLOAT_EQ(CreatureSound_HitDamage(5.0, 5.0, 0.5f), 0.0f);
    EXPECT_FLOAT_EQ(CreatureSound_HitDamage(4.0, 5.0, 0.5f), 0.0f);
    EXPECT_FLOAT_EQ(CreatureSound_HitDamage(10.0, 5.0, 0.0f), 0.0f);
}

TEST(CreatureSounds, HitsRaiseCombatDanger) {
    Music_Reset();
    SurvivalState& sv = LocalSession().survival;
    const double savedAt = sv.lastHitAt; const float savedStrength = sv.lastHitStrength;
    sv.lastHitAt = 1e8; sv.lastHitStrength = 0.5f; // 10 damage; above any lastHitSeen so far
    CreatureSounds_Update(0.0f);
    EXPECT_FLOAT_EQ(Music_CombatDanger(), 0.5f);
    CreatureSounds_Update(0.0f);
    EXPECT_FLOAT_EQ(Music_CombatDanger(), 0.5f);
    sv.lastHitAt = savedAt; sv.lastHitStrength = savedStrength;
    Music_Reset();
}
#endif
