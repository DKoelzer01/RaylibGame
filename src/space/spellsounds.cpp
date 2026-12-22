#include "spellsounds.h"

#include "audiosynth_spells.h"
#include "mana.h"
#include "spelltokens.h"
#include "voxel.h"
#include "worldtypes.h"

#include <algorithm>
#include <map>

std::string SpellSound_Name(SpellSoundPhase phase, int manaKind) {
    static const char* const prefixes[] = { "spell_windup_", "spell_release_", "spell_impact_" };
    return prefixes[(int)phase] + (manaKind >= 0 && manaKind < Mana_Count() ? Mana_Kind(manaKind).id : std::string("none"));
}

int SpellSound_KindOfToken(int token) {
    return token >= 0 && token < (int)SpellTokens_All().size() ? SpellTokens_All()[token].kind : -1;
}

float SpellSound_WindupPitch(int windupMs) {
    return windupMs <= 0 ? 1.0f : std::clamp(kSpellWindupSeconds * 1000.0f / windupMs, 0.5f, 2.0f);
}

bool SpellSound_Take(double now, double& last, double gap, bool audible) {
    if (!audible || (now >= last && now - last < gap)) return false;
    last = now;
    return true;
}

namespace {
bool InEarshot(const DVec3& at) { return AudioDistanceGain((float)(at - Audio_GetListener().pos).length(), {}) > 0.0f; }
}

void SpellSounds_Windup(int manaKind, int windupMs) {
    const int s = Audio_Sound(SpellSound_Name(SpellSoundPhase::Windup, manaKind).c_str());
    if (s >= 0) Audio_PlaySound(s, AudioBus::Effects, AudioPriority::Normal, 0.8f, SpellSound_WindupPitch(windupMs));
}

void SpellSounds_Release(int manaKind) {
    const int s = Audio_Sound(SpellSound_Name(SpellSoundPhase::Release, manaKind).c_str());
    if (s >= 0) Audio_PlaySound(s, AudioBus::Effects, AudioPriority::Normal);
}

void SpellSounds_Impact(const std::string& code, const Planetoid& body, Vector3 local) {
    const int kind = SpellSound_KindOfToken(SpellTokens_FindCode(code));
    const std::string name = SpellSound_Name(SpellSoundPhase::Impact, kind);
    const int s = Audio_Sound(name.c_str());
    if (s < 0) return;
    static std::map<int, double> last; // by sound
    const DVec3 at = body.toWorldD(DVec3(local));
    if (!SpellSound_Take(GetTime(), last.try_emplace(s, -1e9).first->second, 0.08, InEarshot(at))) return; // GUESS: one a volley
    Audio_PlaySoundAt(s, at, AudioBus::Effects, AudioPriority::Normal);
}

void SpellSounds_Fizzle(const DVec3& spot) {
    // Every leaking outlet spills each 0.5 s tick with the same PCM: one hiss for all of them. GUESS: 1.45, so the third tick passes.
    static double last = -1e9;
    if (!SpellSound_Take(GetTime(), last, 1.45, InEarshot(spot))) return;
    if (const int s = Audio_Sound("essence_fizzle"); s >= 0) Audio_PlaySoundAt(s, spot, AudioBus::Machines, AudioPriority::Low, 0.6f);
    else Audio_PlayAt(Sfx::Dig, spot, 0.25f, 2.2f); // the old engine: a short high hiss
}

void SpellSounds_Cue(const char* name, Sfx fallback, float volume, float fallbackPitch) {
    const int s = Audio_Sound(name);
    if (s >= 0) Audio_PlaySound(s, AudioBus::Effects, AudioPriority::Normal, volume);
    else Audio_Play(fallback, volume, fallbackPitch);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(SpellSounds, NamesFollowTheManaKindAndAllResolve) {
    ASSERT_TRUE(Mana_Load());
    ASSERT_TRUE(SpellTokens_Load());
    const int burn = SpellSound_KindOfToken(SpellTokens_FindCode("bu"));
    EXPECT_EQ(SpellSound_Name(SpellSoundPhase::Impact, burn), "spell_impact_fire");
    EXPECT_EQ(SpellSound_Name(SpellSoundPhase::Windup, -1), "spell_windup_none");
    EXPECT_EQ(SpellSound_Name(SpellSoundPhase::Release, kManaMaxKinds), "spell_release_none");
    EXPECT_EQ(SpellSound_KindOfToken(-1), -1);
    for (int k = -1; k < Mana_Count(); ++k)
        for (SpellSoundPhase p : { SpellSoundPhase::Windup, SpellSoundPhase::Release, SpellSoundPhase::Impact })
            EXPECT_TRUE(Audio_HasProcedural(SpellSound_Name(p, k).c_str())) << SpellSound_Name(p, k);
    for (const char* n : { "potion_drink", "essence_fizzle", "ritual_start", "ritual_refuse" }) EXPECT_TRUE(Audio_HasProcedural(n)) << n;
}

TEST(SpellSounds, WindupPitchAndImpactSpacing) {
    EXPECT_FLOAT_EQ(SpellSound_WindupPitch(700), 1.0f);
    EXPECT_FLOAT_EQ(SpellSound_WindupPitch(350), 2.0f);
    EXPECT_FLOAT_EQ(SpellSound_WindupPitch(2000), 0.5f);
    EXPECT_FLOAT_EQ(SpellSound_WindupPitch(0), 1.0f);
}

TEST(SpellSounds, RepeatLimiter) {
    double last = -1e9;
    EXPECT_FALSE(SpellSound_Take(10.0, last, 1.45, false)); // out of earshot: not recorded
    EXPECT_TRUE(SpellSound_Take(10.0, last, 1.45, true));
    EXPECT_FALSE(SpellSound_Take(10.5, last, 1.45, true));
    EXPECT_FALSE(SpellSound_Take(11.0, last, 1.45, true));
    EXPECT_TRUE(SpellSound_Take(11.5, last, 1.45, true));
    EXPECT_TRUE(SpellSound_Take(0.0, last, 1.45, true));    // the clock went back
    EXPECT_DOUBLE_EQ(last, 0.0);
}
#endif
