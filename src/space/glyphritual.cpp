#include "glyphritual.h"

#include <algorithm>
#include <string>

#include <raymath.h>

#include "animals.h"        // Animals_Count, Animals_Position
#include "factionmemory.h"  // kFactionMemWitnessRadius
#include "forbiddenmagic.h" // ForbiddenMagic_Report
#include "gameui.h"         // GameUI_Toast
#include "net.h"            // Net_IsAuthority, gNetRole
#include "scene.h"          // Scene
#include "ritual.h"         // Ritual_All, Ritual_StartLocal, Ritual_NearSite
#include "burden.h"         // Strain_Add, Burden_BacklashHealth
#include "playersession.h"  // LocalSession
#include "survival.h"       // survival.health
#include "world.h"          // player, Planetoid

namespace {
constexpr float kGlyphFootprintM = 1.5f; // GUESS (#3799): a creature this near the circle's centre has the glyph drawn on it

// (#3799) A glyph cast at a circle or shrine with a creature standing in it is drawn on a living thing: forbidden.
// Everyone on the body within the witness radius saw it. Settlers and the caster's own body are not judged yet.
void ReportIfDrawnOnLiving(Scene& world, MagicPlayerState& caster, int rings) {
    const Planetoid* body = player.nearest;
    if (!body || !body->plots) return;
    DVec3 spot;
    if (Ritual_NearSite(*body->plots, body->toLocalD(player.position), &spot).empty()) return;
    const Vector3 at = spot.toFloat();
    const Vector3 up = Vector3Normalize(at);
    ForbiddenCastEvent ev;
    bool onLiving = false;
    for (int i = 0; i < Animals_Count(); ++i) {
        if (Animals_Body(i) != body->name) continue;
        const Vector3 to = Vector3Subtract(Animals_Position(i), at);
        const float rise = Vector3DotProduct(to, up);
        const float across = Vector3Length(Vector3Subtract(to, Vector3Scale(up, rise)));
        // The height limit keeps out a creature in a cave below or flying above.
        if (across <= kGlyphFootprintM && fabsf(rise) <= kGlyphFootprintM) onLiving = true;
        if (Vector3Length(to) <= kFactionMemWitnessRadius) ev.witnessCreatures.push_back(Animals_NetId(i));
    }
    if (!onLiving) return;
    ev.casterId = LocalSession().netId;
    ev.day = (int)Ritual_GameDay();
    ev.rings = std::max(1, rings);
    ForbiddenMagic_Report(world, caster, ev);
    GameUI_Toast("The glyph bites into living flesh");
}
}

bool BindRitual(const GlyphReading& r, int tier, GlyphRitual& out, std::string& why) {
    why = "";
    if (!r.ok) { why = r.problem; return false; }
    if (r.sigil.empty()) { why = "the glyph has no sigil at its centre"; return false; } // GUESS message

    // Fail on empty verb at T2 (T1 practice path allows it)
    if (r.verb.empty() && tier >= 2) {
        why = "a verb ring is required for a T2 circle"; return false;
    }

    // Initialize output
    out = GlyphRitual{};
    out.effect = r.verb; // "" for practice glyphs
    out.sigil = r.sigil;

    // Shared finish: modifier mapping, over r.modifiers in order, unknown strings ignored
    for (const auto& m : r.modifiers) {
        if (m == "range") out.rangeM = 4.0f; // GUESS metres
        else if (m == "strength") out.strengthMul = 1.5f; // GUESS multiplier
        else if (m == "duration") out.durationS = 30.0f; // GUESS seconds
        else if (m == "target") out.target = std::min(out.target + 1, 2); // 0 self, 1 touch, 2 area, capped
    }

    // Strain: base 10 + 5 per ring GUESS; a cleaner drawing cuts up to 25% of it (GUESS)
    const int rings = (r.verb.empty() ? 0 : 1) + (int)r.modifiers.size();
    out.strain = (10.0f + 5.0f * (float)rings) * (1.0f - 0.25f * GlyphPrecisionBonus(r.precision));

    return true;
}

bool Ritual_StartFromGlyph(Scene& world, const GlyphReading& r, int tier, std::string& why) {
    // The start path below changes the local player's magic, reagents and the weather, which a joined client
    // does not own (the server does), and there is no request for it yet.
    if (!Net_IsAuthority()) { why = "glyphs do not answer on a server yet"; return false; }
    GlyphRitual gr;
    if (!BindRitual(r, tier, gr, why)) return false;

    // The ritual whose glyph-resolution keys match: aspect == sigil, verb == effect (ritual.h).
    const RitualDef* def = nullptr;
    for (const auto& d : Ritual_All()) {
        if (d.aspect == gr.sigil && d.verb == gr.effect) { def = &d; break; }
    }
    if (!def) { why = "no rite answers this glyph yet"; return false; }

    // (#5327) A joined client's rituals are refused (as in Ritual_StartLocal): no glyph strain or backlash before that.
    if (!Net_IsAuthority()) { why = "rituals do not answer on a server yet"; return false; }

    // The glyph's strain through the ritual's own Strain call; a backlash consumes nothing.
    MagicPlayerState& me = LocalSession().magic;
    const MagicPlayerState before = me; // restored if the start fails before it takes effect
    if (Strain_Add(me, gr.strain)) {
        LocalSession().survival.health = Burden_BacklashHealth(LocalSession().survival.health, 100.0f);
        me.pool = 0.0f;
        why = "backlash";
        return false;
    }

    // The existing start path (gate, check, toll, reagents, effect). GlyphReading precision 0..1
    // clamped to the ritual contract's [0.5, 1.5].
    const float precision = std::min(1.5f, std::max(0.5f, r.precision));
    std::string inner;
    if (!Ritual_StartLocal(world, def->id, def->sites.front(), precision, inner)) {
        // A refused start (magic off, not learned, reagents, daily) charges no glyph strain; the
        // ritual's own backlash stands, it already happened.
        if (inner != "backlash") me = before;
        why = inner;
        return false;
    }
    ReportIfDrawnOnLiving(world, me, (gr.effect.empty() ? 0 : 1) + (int)r.modifiers.size());
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS

#include <gtest/gtest.h>
#include "unit_helpers.h"  // UnitTest::FieldOnlyScene
#include "playersession.h" // LocalSession
#include "playerrecord.h"  // Teams_Reset, Teams_CreateSolo, PlayerId_Local
#include "ritual.h"        // Ritual_LoadText

TEST(GlyphRitual, BindsOkReading) {
    GlyphReading r;
    r.ok = true; r.sigil = "fire"; r.verb = "push"; r.precision = 0.5f;
    GlyphRitual out;
    std::string why;
    EXPECT_TRUE(BindRitual(r, 2, out, why));
    EXPECT_EQ(why, "");
    EXPECT_EQ(out.effect, "push");
    EXPECT_EQ(out.sigil, "fire");
    EXPECT_EQ(out.rangeM, 0.0f);
    EXPECT_EQ(out.strengthMul, 1.0f);
    EXPECT_EQ(out.durationS, 0.0f);
    EXPECT_EQ(out.target, 0);
}

TEST(GlyphRitual, FailsWhenNotOk) {
    GlyphReading r;
    r.ok = false; r.problem = "The seal has no core sign at its centre"; r.sigil = "fire";
    GlyphRitual out;
    std::string why;
    EXPECT_FALSE(BindRitual(r, 1, out, why));
    EXPECT_EQ(why, r.problem);
}

TEST(GlyphRitual, FailsOnEmptySigil) {
    GlyphReading r;
    r.ok = true; r.sigil = ""; r.verb = "push";
    GlyphRitual out;
    std::string why;
    EXPECT_FALSE(BindRitual(r, 1, out, why));
    EXPECT_EQ(why, "the glyph has no sigil at its centre");
}

TEST(GlyphRitual, EmptyVerbAllowedAtT1) {
    GlyphReading r;
    r.ok = true; r.sigil = "fire"; r.verb = "";
    GlyphRitual out;
    std::string why;
    EXPECT_TRUE(BindRitual(r, 1, out, why));
    EXPECT_EQ(out.effect, "");
    EXPECT_EQ(out.sigil, "fire");
}

TEST(GlyphRitual, EmptyVerbFailsAtT2) {
    GlyphReading r;
    r.ok = true; r.sigil = "fire"; r.verb = "";
    GlyphRitual out;
    std::string why;
    EXPECT_FALSE(BindRitual(r, 2, out, why));
    EXPECT_EQ(why, "a verb ring is required for a T2 circle");
}

TEST(GlyphRitual, ModifiersMap) {
    GlyphReading r;
    r.ok = true; r.sigil = "water"; r.verb = "push";
    r.modifiers = {"range", "strength", "duration"};
    r.precision = 0.5f;
    GlyphRitual out;
    std::string why;
    EXPECT_TRUE(BindRitual(r, 2, out, why));
    EXPECT_NEAR(out.rangeM, 4.0f, 1e-4);
    EXPECT_NEAR(out.strengthMul, 1.5f, 1e-4);
    EXPECT_NEAR(out.durationS, 30.0f, 1e-4);
    EXPECT_EQ(out.target, 0);
}

TEST(GlyphRitual, TargetStepsUpToArea) {
    GlyphReading r;
    r.ok = true; r.sigil = "fire"; r.verb = "push";

    r.modifiers = {"target"};
    GlyphRitual out1;
    std::string why;
    EXPECT_TRUE(BindRitual(r, 2, out1, why));
    EXPECT_EQ(out1.target, 1);

    r.modifiers = {"target", "target", "target"};
    GlyphRitual out2;
    EXPECT_TRUE(BindRitual(r, 2, out2, why));
    EXPECT_EQ(out2.target, 2);

    r.modifiers = {"range"};
    GlyphRitual out3;
    EXPECT_TRUE(BindRitual(r, 2, out3, why));
    EXPECT_EQ(out3.target, 0);
}

TEST(GlyphRitual, StrainFormula) {
    // (a) verb "push", modifiers {"range"}, precision 0.5 -> rings 2, bonus 0, strain 20
    GlyphRitual outA;
    std::string why;
    {
        GlyphReading r;
        r.ok = true; r.sigil = "fire"; r.verb = "push";
        r.modifiers = {"range"};
        r.precision = 0.5f;
        EXPECT_TRUE(BindRitual(r, 2, outA, why));
        EXPECT_NEAR(outA.strain, 20.0f, 1e-4);
    }
    // (b) same but precision 0.75 -> bonus 0.5, cut 12.5%, strain 17.5
    GlyphRitual outB;
    {
        GlyphReading r;
        r.ok = true; r.sigil = "fire"; r.verb = "push";
        r.modifiers = {"range"};
        r.precision = 0.75f;
        EXPECT_TRUE(BindRitual(r, 2, outB, why));
        EXPECT_NEAR(outB.strain, 17.5f, 1e-4);
    }
    // precision 1.0 -> full bonus, cut capped at 25%, strain 15
    {
        GlyphReading r;
        r.ok = true; r.sigil = "fire"; r.verb = "push";
        r.modifiers = {"range"};
        r.precision = 1.0f;
        GlyphRitual out;
        EXPECT_TRUE(BindRitual(r, 2, out, why));
        EXPECT_NEAR(out.strain, 15.0f, 1e-4);
    }
    // (c) practice glyph verb "", tier 1, no modifiers, precision 0.5 -> rings 0, strain 10
    GlyphRitual outC;
    {
        GlyphReading r;
        r.ok = true; r.sigil = "fire"; r.verb = "";
        r.precision = 0.5f;
        EXPECT_TRUE(BindRitual(r, 1, outC, why));
        EXPECT_NEAR(outC.strain, 10.0f, 1e-4);
    }
}

TEST(GlyphRitual, StartFromGlyphFailsOnBadReading) {
    GlyphReading r; // ok = false
    r.problem = "the seal is smudged past reading";
    std::string why;
    EXPECT_FALSE(Ritual_StartFromGlyph(UnitTest::FieldOnlyScene(), r, 1, why));
    EXPECT_EQ(why, "the seal is smudged past reading");
}

TEST(GlyphRitual, StartFromGlyphRefusedOnJoinedClient) {
    const NetRole was = gNetRole;
    gNetRole = NetRole::Client;
    LocalSession().magic = MagicPlayerState{};
    GlyphReading r;
    r.ok = true; r.sigil = "fire"; r.verb = "push"; r.precision = 0.5f;
    std::string why;
    EXPECT_FALSE(Ritual_StartFromGlyph(UnitTest::FieldOnlyScene(), r, 2, why));
    gNetRole = was;
    EXPECT_EQ(why, "glyphs do not answer on a server yet");
    EXPECT_FLOAT_EQ(LocalSession().magic.strain, 0.0f);
}

// Empties the global ritual table when a test ends, so Ritual.Declarations still sees it empty.
struct RitualTableGuard {
    ~RitualTableGuard() { std::string e; Ritual_LoadText("", e); }
};

TEST(GlyphRitual, StartFromGlyphAppliesStrain) {
    RitualTableGuard tableGuard;
    // A clean slate as ritual.cpp's StartLocal tests use: a team (Ritual_Unlocked needs one),
    // fresh magic, an empty inventory, magic on.
    Teams_Reset();
    Teams_CreateSolo(PlayerId_Local(), "glyph test");
    LocalSession().magic = MagicPlayerState{};
    LocalSession().inventory.clear();
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_MAGIC", "");
#else
    unsetenv("RAYLIBGAME_MAGIC");
#endif
    std::string err;
    ASSERT_TRUE(Ritual_LoadText("ritual grou | Grou | aspect fire | verb push | effect cure_burden 0 | strain 5 | sites circle\n", err)) << err;

    GlyphReading r;
    r.ok = true; r.sigil = "fire"; r.verb = "push"; r.precision = 0.5f; // 1 ring -> glyph strain 15
    std::string why;
    EXPECT_TRUE(Ritual_StartFromGlyph(UnitTest::FieldOnlyScene(), r, 2, why)) << why;
    EXPECT_FLOAT_EQ(LocalSession().magic.strain, 20.0f) << "glyph strain 15 + def strain 5";
    EXPECT_FLOAT_EQ(LocalSession().magic.burden, 2.0f) << "the ritual's burden toll";
}

TEST(GlyphRitual, StartFromGlyphRefusedStartChargesNoStrain) {
    RitualTableGuard tableGuard;
    Teams_Reset();
    // No team: the rite is not learned, so the start is refused after the glyph strain.
    LocalSession().magic = MagicPlayerState{};
    LocalSession().inventory.clear();
#ifdef _WIN32
    _putenv_s("RAYLIBGAME_MAGIC", "");
#else
    unsetenv("RAYLIBGAME_MAGIC");
#endif
    std::string err;
    ASSERT_TRUE(Ritual_LoadText("ritual grou | Grou | aspect fire | verb push | effect cure_burden 0 | strain 5 | sites circle\n", err)) << err;

    GlyphReading r;
    r.ok = true; r.sigil = "fire"; r.verb = "push"; r.precision = 0.5f;
    std::string why;
    EXPECT_FALSE(Ritual_StartFromGlyph(UnitTest::FieldOnlyScene(), r, 2, why));
    EXPECT_FLOAT_EQ(LocalSession().magic.strain, 0.0f) << "a refused start charges no strain";
    EXPECT_FLOAT_EQ(LocalSession().magic.burden, 0.0f);
}

#endif // RAYLIBGAME_UNIT_TESTS
