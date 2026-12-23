#include "glyphritual.h"

#include <algorithm>
#include <string>

#include <raymath.h>

#include "animals.h"        // Animals_Count, Animals_Position
#include "factionmemory.h"  // kFactionMemWitnessRadius
#include "forbiddenmagic.h" // ForbiddenMagic_Report
#include "gameui.h"         // GameUI_Toast
#include "glyphui.h"        // GlyphCompose_Add
#include "net.h"            // Net_IsAuthority, gNetRole
#include "scene.h"          // Scene
#include "ritual.h"         // Ritual_All, Ritual_StartLocal, Ritual_NearSite
#include "burden.h"         // Strain_Add, Burden_BacklashHealth
#include "playersession.h"  // LocalSession
#include "survival.h"       // survival.health
#include "world.h"          // player, Planetoid

namespace {
constexpr float kGlyphFootprintM = 1.5f; // GUESS (#3799): a creature this near the circle's centre has the glyph drawn on it
}

// Everyone on the body within the witness radius saw it. Settlers and the caster's own body are not judged yet.
bool Glyph_ReportIfDrawnOnLiving(Scene& world, MagicPlayerState& caster, float& health, const Planetoid& body,
                                 const DVec3& bodyLocal,
                                 uint64_t casterId, long long day, int rings, bool localQuest) {
    if (!body.plots) return false;
    DVec3 spot;
    if (Ritual_NearSite(*body.plots, bodyLocal, &spot).empty()) return false;
    const Vector3 at = spot.toFloat();
    const Vector3 up = Vector3Normalize(at);
    ForbiddenCastEvent ev;
    bool onLiving = false;
    for (int i = 0; i < Animals_Count(); ++i) {
        if (Animals_Body(i) != body.name) continue;
        const Vector3 to = Vector3Subtract(Animals_Position(i), at);
        const float rise = Vector3DotProduct(to, up);
        const float across = Vector3Length(Vector3Subtract(to, Vector3Scale(up, rise)));
        // The height limit keeps out a creature in a cave below or flying above.
        if (across <= kGlyphFootprintM && fabsf(rise) <= kGlyphFootprintM) onLiving = true;
        if (Vector3Length(to) <= kFactionMemWitnessRadius) ev.witnessCreatures.push_back(Animals_NetId(i));
    }
    if (!onLiving) return false;
    ev.casterId = casterId;
    ev.day = (int)day;
    ev.rings = std::max(1, rings);
    ForbiddenMagic_Report(world, caster, health, ev, localQuest);
    return true;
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

GlyphReading Glyph_ReadCast(const MsgGlyphCast& m, const MagicPlayerState& me, int tier) {
    if (m.picks.empty()) return ReadGlyphWire(m.strokes, tier);
    const std::vector<std::string> unlocked = Glyphs_Unlocked(me, tier);
    GlyphReading g;
    std::string why;
    for (const uint8_t code : m.picks) {
        const std::string sign = Glyph_SignName(code);
        if (std::find(unlocked.begin(), unlocked.end(), sign) == unlocked.end()) why = "you have not learned that sign";
        else if (GlyphCompose_Add(g, sign, tier, why)) continue;
        g.ok = false; g.problem = why;
        break;
    }
    return g;
}

bool Glyph_Perform(MagicPlayerState& me, float& health, const GlyphReading& r, int tier, const GlyphStart& start, std::string& why) {
    GlyphRitual gr;
    if (!BindRitual(r, tier, gr, why)) return false;

    // The ritual whose glyph-resolution keys match: aspect == sigil, verb == effect (ritual.h).
    const RitualDef* def = nullptr;
    for (const auto& d : Ritual_All()) {
        if (d.aspect == gr.sigil && d.verb == gr.effect) { def = &d; break; }
    }
    if (!def) { why = "no rite answers this glyph yet"; return false; }

    // The glyph's strain through the ritual's own Strain call; a backlash consumes nothing.
    const MagicPlayerState before = me; // restored if the start fails before it takes effect
    if (Strain_Add(me, gr.strain)) {
        health = Burden_BacklashHealth(health, 100.0f);
        me.pool = 0.0f;
        why = "backlash";
        return false;
    }

    // The existing start path (gate, check, toll, reagents, effect). GlyphReading precision 0..1
    // clamped to the ritual contract's [0.5, 1.5].
    const float precision = std::min(1.5f, std::max(0.5f, r.precision));
    std::string inner;
    if (!start(*def, precision, inner)) {
        // A refused start (magic off, not learned, reagents, daily) charges no glyph strain; the
        // ritual's own backlash stands, it already happened.
        if (inner != "backlash") me = before;
        why = inner;
        return false;
    }
    return true;
}

bool Ritual_StartFromGlyph(Scene& world, const GlyphReading& r, int tier, std::string& why) {
    // This starts it on the local player's magic, reagents and weather, which a joined client does not own: it sends
    // its drawing to the server instead (NetClient_CastGlyph, #5443).
    if (!Net_IsAuthority()) { why = "glyphs are cast by the server here"; return false; }
    MagicPlayerState& me = LocalSession().magic;
    const GlyphStart start = [&world](const RitualDef& def, float precision, std::string& inner) {
        return Ritual_StartLocal(world, def.id, def.sites.front(), precision, inner);
    };
    if (!Glyph_Perform(me, LocalSession().survival.health, r, tier, start, why)) return false;
    const Planetoid* body = player.nearest;
    if (body && Glyph_ReportIfDrawnOnLiving(world, me, LocalSession().survival.health, *body, body->toLocalD(player.position), LocalSession().netId,
                                           Ritual_GameDay(), (r.verb.empty() ? 0 : 1) + (int)r.modifiers.size(), true))
        GameUI_Toast("The glyph bites into living flesh");
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS

#include <gtest/gtest.h>
#include <random>          // std::mt19937
#include "unit_helpers.h"  // UnitTest::FieldOnlyScene
#include "playersession.h" // LocalSession
#include "playerrecord.h"  // Teams_Reset, Teams_CreateSolo, PlayerId_Local
#include "ritual.h"        // Ritual_LoadText
#include "glyphdraw.h"     // GlyphRecorder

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
    EXPECT_EQ(why, "glyphs are cast by the server here");
    EXPECT_FLOAT_EQ(LocalSession().magic.strain, 0.0f);
}

// (#5443) The client reads its quantised drawing with the same function as the server reads the message: the same verb
// and, to the bit, the same precision.
TEST(GlyphWire, SameStrokesSameReadingOnBothSides) {
    for (int seed = 1; seed <= 6; ++seed) {
        std::mt19937 rng(seed);
        const MsgGlyphCast sent{ Glyph_Quantise(SynthesizeSeal("aether", "mend", {}, 0, 0.05f * seed, { 210.0f, 190.0f }, 170.0f, rng)), {} };
        NetWriter w; NetWrite(w, sent);
        EXPECT_LE(w.bytes.size(), 4096u) << "netguard's message cap";
        MsgGlyphCast got;
        NetReader in(w.bytes.data() + 1, w.bytes.size() - 1);
        ASSERT_TRUE(NetRead(in, got)) << "seed " << seed;
        const GlyphReading mine = ReadGlyphWire(sent.strokes, 2), theirs = Glyph_ReadCast(got, MagicPlayerState{}, 2);
        EXPECT_EQ(mine.ok, theirs.ok);
        EXPECT_EQ(mine.sigil, theirs.sigil);
        EXPECT_EQ(mine.verb, theirs.verb);
        EXPECT_EQ(mine.precision, theirs.precision);
        if (seed == 1) { EXPECT_EQ(theirs.sigil, "aether"); EXPECT_EQ(theirs.verb, "mend"); }
    }
}

TEST(GlyphWire, QuantiseStaysInTheMessageBounds) {
    std::vector<Stroke> huge(20);
    for (Stroke& s : huge)
        for (int i = 0; i < 900; ++i) s.push_back({ (float)(i % 300) * 7.0f, (float)(i / 3) * 5.0f });
    const MsgGlyphCast sent{ Glyph_Quantise(huge), {} };
    EXPECT_EQ(sent.strokes.size(), kNetGlyphMaxStrokes);
    NetWriter w; NetWrite(w, sent);
    EXPECT_LE(w.bytes.size(), 4096u);
    MsgGlyphCast got;
    NetReader in(w.bytes.data() + 1, w.bytes.size() - 1);
    EXPECT_TRUE(NetRead(in, got));
}

// The drawing as GlyphRecorder keeps it from a mouse moving in steps of `stepPx` along the synthesised strokes; a
// stroke too long for the recorder's point cap is drawn with just long enough steps to fill it, so none is cut off.
static std::vector<Stroke> Recorded(const std::vector<Stroke>& path, float stepPx) {
    GlyphRecorder rec;
    for (const Stroke& s : path) {
        float length = 0.0f;
        for (size_t i = 1; i < s.size(); ++i) length += Vector2Distance(s[i - 1], s[i]);
        const auto points = [&](float step) {
            int n = 1;
            for (size_t i = 1; i < s.size(); ++i) n += std::max(1, (int)(Vector2Distance(s[i - 1], s[i]) / step));
            return n;
        };
        float step = stepPx;
        while (points(step) >= kGlyphMaxPointsPerStroke && step < length) step *= 1.02f;
        rec.Begin();
        for (size_t i = 0; i < s.size(); ++i) {
            const Vector2 a = s[i ? i - 1 : 0], b = s[i];
            const int n = std::max(1, (int)(Vector2Distance(a, b) / step));
            for (int k = 1; k <= n; ++k) rec.AddPoint(Vector2Lerp(a, b, (float)k / n));
        }
        rec.End();
    }
    return rec.Strokes();
}

// Quantising (rounding, downscaling, thinning) does not change what the drawing reads as, against the raw points.
TEST(GlyphWire, QuantisedReadsAsTheRawDrawing) {
    int thinned = 0, cases = 0;
    std::string diffs;
    float worst = 0.0f;
    const auto& verbs = VerbSigns();
    const auto& mods = ModifierSigns();
    for (size_t i = 0; i < SigilSigns().size(); ++i)
        for (int seed = 1; seed <= 4; ++seed)
            for (const float radius : { 60.0f, 170.0f, 500.0f, 700.0f })
                for (const float stepPx : { 2.1f, 12.0f }) {
                    std::mt19937 rng((unsigned)(i * 100 + seed));
                    const std::string& sigil = SigilSigns()[i];
                    // Two modifiers or dots, not both: the synthesiser puts the second modifier on top of the dots.
                    const int dots = seed % 3;
                    std::vector<std::string> ring = { mods[seed % mods.size()] };
                    if (dots == 0) ring.push_back(mods[(seed + 1) % mods.size()]);
                    const std::vector<Stroke> raw = Recorded(SynthesizeSeal(sigil, verbs[(i + seed) % verbs.size()],
                        ring, dots, 0.1f * seed,
                        { 960.0f, 540.0f }, radius, rng), stepPx);
                    size_t points = 0;
                    for (const Stroke& s : raw) points += s.size();
                    if (points > kNetGlyphMaxPoints) ++thinned;
                    ++cases;
                    const GlyphReading a = ReadGlyph(raw, 3), b = ReadGlyphWire(Glyph_Quantise(raw), 3);
                    worst = std::max(worst, std::fabs(a.precision - b.precision));
                    if (a.ok != b.ok || a.sigil != b.sigil || a.verb != b.verb || a.modifiers != b.modifiers || a.dots != b.dots
                        || std::fabs(a.precision - b.precision) > 0.1f)
                        diffs += sigil + " seed " + std::to_string(seed) + " r " + std::to_string((int)radius) + " pts "
                               + std::to_string(points) + ": raw " + a.sigil + "/" + a.verb + " m" + std::to_string(a.modifiers.size())
                               + " d" + std::to_string(a.dots) + " p" + std::to_string(a.precision) + " wire " + b.sigil + "/" + b.verb
                               + " m" + std::to_string(b.modifiers.size()) + " d" + std::to_string(b.dots) + " p"
                               + std::to_string(b.precision) + " (" + b.problem + ")\n";
                }
    EXPECT_GT(thinned, 0) << "no case went over the message's point total";
    EXPECT_EQ(diffs, "") << cases << " cases, " << thinned << " thinned, worst precision gap " << worst;
}

TEST(GlyphWire, ReaderRefusesBadAndOversizedCasts) {
    const auto reads = [](const MsgGlyphCast& m) {
        NetWriter w; NetWrite(w, m);
        MsgGlyphCast got;
        NetReader in(w.bytes.data() + 1, w.bytes.size() - 1);
        return NetRead(in, got);
    };
    const NetGlyphStroke dot(1), lengthy(kNetGlyphMaxStrokePoints), over(kNetGlyphMaxStrokePoints + 1);
    EXPECT_TRUE(reads({ { dot }, {} }));
    EXPECT_TRUE(reads({ {}, { 0 } }));
    EXPECT_FALSE(reads({ {}, {} })) << "nothing";
    EXPECT_FALSE(reads({ { dot }, { 0 } })) << "both";
    EXPECT_FALSE(reads({ { NetGlyphStroke{} }, {} })) << "an empty stroke";
    EXPECT_FALSE(reads({ std::vector<NetGlyphStroke>(kNetGlyphMaxStrokes + 1, dot), {} }));
    EXPECT_FALSE(reads({ { over }, {} }));
    EXPECT_FALSE(reads({ { lengthy, lengthy, lengthy, dot }, {} })) << "over the total";
    EXPECT_FALSE(reads({ {}, std::vector<uint8_t>(kNetGlyphMaxPicks + 1, 0) }));
}

TEST(GlyphWire, PicksAreReadAsTheQuickPickPanelDoes) {
    MagicPlayerState me;
    const MsgGlyphCast m{ {}, { Glyph_SignCode("aether"), Glyph_SignCode("mend") } };
    EXPECT_EQ(Glyph_ReadCast(m, me, 2).problem, "you have not learned that sign");
    me.aspects["aether"] = kGlyphSigilPoints;
    const GlyphReading r = Glyph_ReadCast(m, me, 2);
    EXPECT_TRUE(r.ok) << r.problem;
    EXPECT_EQ(r.sigil, "aether");
    EXPECT_EQ(r.verb, "mend");
    EXPECT_FLOAT_EQ(r.precision, 0.5f);
    EXPECT_FALSE(Glyph_ReadCast({ {}, { 200 } }, me, 2).ok);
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
