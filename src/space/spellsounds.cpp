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

bool SpellSound_ImpactDue(double now, double last) { return now < last || now - last >= 0.08; } // GUESS: one a volley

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
    const double now = GetTime();
    if (const auto it = last.find(s); it != last.end() && !SpellSound_ImpactDue(now, it->second)) return;
    last[s] = now;
    Audio_PlaySoundAt(s, body.toWorldD(DVec3(local)), AudioBus::Effects, AudioPriority::Normal);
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
    EXPECT_FALSE(SpellSound_ImpactDue(10.01, 10.0));
    EXPECT_TRUE(SpellSound_ImpactDue(10.1, 10.0));
    EXPECT_TRUE(SpellSound_ImpactDue(0.0, 10.0));
}
#endif
