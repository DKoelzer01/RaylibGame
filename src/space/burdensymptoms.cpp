#include "burdensymptoms.h"

#include "animals.h"
#include "audio.h"
#include "burden.h"
#include "envflag.h"
#include "gameui.h"
#include "magic.h"
#include "magicsight.h"
#include "net.h"
#include "playersession.h"
#include "shrine.h"
#include "subtitles.h"
#include "world.h"

#include <raylib.h>
#include <raymath.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <unordered_map>
#include <utility>
#include <vector>

// ---- The rules (pure) ----

float Burden_ShimmerStrength(float burden) {
    if (Burden_Band(burden) < BurdenBand::Unsettled) return 0.0f;
    return 0.25f + 0.75f * std::clamp((burden - 20.0f) / 80.0f, 0.0f, 1.0f);
}

namespace {
    float Roll(BurdenWisp& w) { // 0..1, xorshift32: the wisp's own stream, so it never disturbs the world's random numbers
        w.rng ^= w.rng << 13; w.rng ^= w.rng >> 17; w.rng ^= w.rng << 5;
        return (w.rng & 0xFFFFFF) / 16777216.0f;
    }
    void StartFade(BurdenWisp& w) { if (w.present && w.fadeOut <= 0.0f) w.fadeOut = kWispFade; }
}

void Wisp_Update(BurdenWisp& w, float burden, float dt, const BurdenQuiet& quiet) {
    const bool marked = Burden_Band(burden) >= BurdenBand::Marked;
    if (w.present) {
        if (quiet.any() || !marked) StartFade(w);
        w.age += dt;
        if (w.fadeOut > 0.0f) {
            w.fadeOut -= dt;
            if (w.fadeOut <= 0.0f) { w.present = false; w.fadeOut = 0.0f; w.untilNext = kWispChanceEvery; }
        } else if (w.age > kWispStays) StartFade(w);
        return;
    }
    if (!marked || quiet.any()) return; // the clock only runs while it could show
    w.untilNext -= dt;
    if (w.untilNext > 0.0f) return;
    w.untilNext = kWispChanceEvery;
    if (Roll(w) < kWispChance) { w.present = true; w.age = 0.0f; w.fadeOut = 0.0f; }
}

void Wisp_Shoo(BurdenWisp& w) { StartFade(w); }

float Wisp_Alpha(const BurdenWisp& w) {
    if (!w.present) return 0.0f;
    const float in = std::min(w.age / kWispFade, 1.0f);
    const float out = w.fadeOut > 0.0f ? std::clamp(w.fadeOut / kWispFade, 0.0f, 1.0f) : 1.0f;
    return in * out;
}

void Wisp_Offset(const BurdenWisp& w, float& right, float& up, float& fwd) {
    const float t = w.age;
    right = 0.7f + 0.15f * sinf(t * 0.9f);          // off to the right, at the edge of view (~25 degrees)
    up = 0.1f + 0.12f * sinf(t * 1.7f + 1.0f);      // bobbing around eye height
    fwd = 1.5f + 0.25f * sinf(t * 0.6f + 2.0f);     // a little ahead, drifting
}

ShadeAct Shade_Update(BurdenShade& s, float burden, long long day, float dist, float dt, const BurdenQuiet& quiet) {
    if (s.present) {
        s.away = (dist < 0.0f || dist > kShadeLeash) ? s.away + dt : 0.0f;
        if (s.away < kShadeLeashFor) return ShadeAct::None;
        s.present = false; s.away = 0.0f;
        return ShadeAct::Dismiss;
    }
    if (s.warnIn >= 0.0f) {
        if (quiet.any() || burden < kShadeBurden) { s.warnIn = -1.0f; return ShadeAct::None; } // called off; the day keeps its shade
        s.warnIn -= dt;
        if (s.warnIn > 0.0f) return ShadeAct::None;
        s.warnIn = -1.0f; s.present = true; s.away = 0.0f; s.lastDay = day;
        return ShadeAct::Summon;
    }
    if (burden < kShadeBurden || quiet.any() || day == s.lastDay) return ShadeAct::None;
    s.warnIn = kShadeWarn;
    return ShadeAct::Warn;
}

void Shade_Gone(BurdenShade& s) { s.present = false; s.away = 0.0f; }

// ---- The game (the local player) ----

namespace {
    BurdenWisp gWisp;

    BurdenQuiet LocalQuiet() {
        BurdenQuiet q;
        q.menu = GameUI_InventoryOpen();
        q.inWard = Shrine_LocalInWard(); // (#2402)
        // Not yet wired: asleep, fight, pause (no shared flag for them yet).
        return q;
    }

    BurdenShade gShade;
    uint64_t gShadeId = 0; // the shade's animal net id (0: none out)

    // (#4024) The shade's coming and going read by caption, not by toast.
    void ShadeCaption(ShadeAct act) { // (no position: a threat arc would point at nothing)
        if (act == ShadeAct::Warn) Subtitles_Event("A cold presence draws near", true, nullptr, Audio_GetListener());
        else if (act == ShadeAct::Dismiss) Subtitles_Event("The cold presence fades", true, nullptr, Audio_GetListener());
    }

    // Only a host or single player owns the shade's animal; a client runs the presentation only.
    bool Shade_OwnsCreature(bool isClient) { return !isClient; }

    long long ShadeDay(Scene& world) {
        const double daySec = BodyDaySeconds(world) > 0.0 ? BodyDaySeconds(world) : 3600.0; // (no spin: an hour)
        return (long long)std::floor(WorldTime() / daySec);
    }

    // The shade on the game side: every role runs the presentation; a host or a single player also owns the creature
    // (a client's animals are the server's, so it spawns and despawns nothing).
    void ShadeUpdate(Scene& world, float dt) {
        const bool isClient = gNetRole == NetRole::Client;
        const long long day = ShadeDay(world);
        float dist = -1.0f; // unknown on a client: counts as away, so it fades after kShadeLeashFor
        if (Shade_OwnsCreature(isClient) && gShade.present) {
            if (Animals_FindNet(gShadeId) < 0) { Shade_Gone(gShade); gShadeId = 0; } // it fell (its drops were toasted)
            else dist = Animals_DistanceToPlayer(gShadeId);
        }
        switch (Shade_Update(gShade, LocalSession().magic.burden, day, dist, dt, LocalQuiet())) {
            case ShadeAct::Warn:
                Audio_Play(Sfx::Jump, 0.7f, 0.35f); // (#4024) a low swoop: the cue with subtitles off
                ShadeCaption(ShadeAct::Warn);
                break;
            case ShadeAct::Summon:
                if (Shade_OwnsCreature(isClient)) { // a client keeps `present` and fades on the unknown distance
                    gShadeId = Animals_SpawnHaunt(world, "shade", kShadeDist);
                    if (!gShadeId) Shade_Gone(gShade); // no ground round the player: today's is spent (GUESS: not retried)
                }
                break;
            case ShadeAct::Dismiss:
                ShadeCaption(ShadeAct::Dismiss);
                if (Shade_OwnsCreature(isClient)) { Animals_Despawn(gShadeId); gShadeId = 0; }
                break;
            case ShadeAct::None: break;
        }
    }
}

uint64_t BurdenSymptoms_ShadeId() { return gShadeId; }

// Host-side per-session shade state (#6995): one BurdenShade and creature id per joined session.
namespace {
    std::unordered_map<uint32_t, std::pair<BurdenShade, uint64_t>> gRemoteShades; // state, creature net id
}

bool BurdenSymptoms_RemoteInWard(Planetoid* body, const DVec3& worldPos) {
    if (!body || !body->plots) return false;
    return Shrine_InWard(*body->plots, body->toLocalD(worldPos));
}

void BurdenSymptoms_HostShade(Scene& world, uint32_t session, float burden, Planetoid* body, const DVec3& worldPos, float dt) {
    auto it = gRemoteShades.find(session);
    const bool present = it != gRemoteShades.end() && it->second.first.present;
    if ((!body || dt <= 0.0f) && !present && burden < kShadeBurden) return; // no shade to fade and nothing to summon: don't create state
    if (it == gRemoteShades.end()) it = gRemoteShades.emplace(session, std::make_pair(BurdenShade{}, 0ull)).first;
    BurdenShade& state = it->second.first;
    uint64_t& id = it->second.second;
    float dist = -1.0f;
    if (state.present && id != 0) {
        if (Animals_FindNet(id) < 0) { Shade_Gone(state); id = 0; } // it fell
        else dist = Animals_DistanceTo(id, body, worldPos); // null body: -1 (away)
    }
    BurdenQuiet quiet; quiet.inWard = BurdenSymptoms_RemoteInWard(body, worldPos);
    switch (Shade_Update(state, burden, ShadeDay(world), dist, dt, quiet)) {
        case ShadeAct::Warn: break; // a remote shade makes no caption or sound
        case ShadeAct::Summon:
            id = body ? Animals_SpawnHauntAt(world, body, worldPos, "shade", kShadeDist, session) : 0;
            if (!id) { Shade_Gone(state); id = 0; } // no ground round the player: today's is spent
            break;
        case ShadeAct::Dismiss:
            if (id) { Animals_Despawn(id); id = 0; }
            break;
        case ShadeAct::None: break;
    }
}

void BurdenSymptoms_HostShadeDrop(uint32_t session) {
    auto it = gRemoteShades.find(session);
    if (it == gRemoteShades.end()) return;
    if (it->second.second) Animals_Despawn(it->second.second);
    gRemoteShades.erase(it);
}

uint64_t BurdenSymptoms_HostShadeId(uint32_t session) {
    auto it = gRemoteShades.find(session);
    return it == gRemoteShades.end() ? 0 : it->second.second;
}

void BurdenSymptoms_HostShadeClearAll() {
    for (const auto& kv : gRemoteShades)
        if (kv.second.second) Animals_Despawn(kv.second.second);
    gRemoteShades.clear();
}

bool BurdenSymptoms_HostShadeHasState(uint32_t session) {
    return gRemoteShades.find(session) != gRemoteShades.end();
}

void BurdenSymptoms_Update(Scene& world, float dt) {
    if (!Magic_Enabled()) return;
    ShadeUpdate(world, dt);
    // Captures: RAYLIBGAME_MAGIC_BURDEN=<0-100> sets the burden once; RAYLIBGAME_MAGIC_WISP=1 brings the wisp at once.
    static bool seeded = false;
    if (!seeded) {
        seeded = true;
        if (const char* b = getenv("RAYLIBGAME_MAGIC_BURDEN")) LocalSession().magic.burden = std::clamp((float)atof(b), 0.0f, 100.0f);
        if (EnvFlag("RAYLIBGAME_MAGIC_WISP")) { gWisp.present = true; gWisp.age = 0.0f; }
    }
    Wisp_Update(gWisp, LocalSession().magic.burden, dt, LocalQuiet());
}

void BurdenSymptoms_Shoo() { Wisp_Shoo(gWisp); }

void BurdenSymptoms_DrawHUD() {
    if (!Magic_Enabled()) return;
    const float k = Burden_ShimmerStrength(LocalSession().magic.burden);
    if (k <= 0.0f || LocalQuiet().any()) return;
    const int W = GetScreenWidth(), H = GetScreenHeight();
    // A slow, uneven breathing: two sines that never line up.
    const float t = (float)GetTime();
    const float pulse = 0.65f + 0.2f * sinf(t * 1.3f) + 0.15f * sinf(t * 2.9f + 1.7f);
    const unsigned char a = (unsigned char)std::clamp(150.0f * k * pulse, 0.0f, 255.0f);
    const Color edge{ 190, 160, 255, a }, clear{ 190, 160, 255, 0 };
    const int bx = (int)(W * (0.04f + 0.06f * k)), by = (int)(H * (0.04f + 0.06f * k)); // the reach grows with the burden
    DrawRectangleGradientH(0, 0, bx, H, edge, clear);
    DrawRectangleGradientH(W - bx, 0, bx, H, clear, edge);
    DrawRectangleGradientV(0, 0, W, by, edge, clear);
    DrawRectangleGradientV(0, H - by, W, by, clear, edge);
}

void BurdenSymptoms_Draw3D(Scene& world) {
    if (!Magic_Enabled()) return;
    const float alpha = Wisp_Alpha(gWisp);
    if (alpha <= 0.0f || LocalQuiet().any()) return;
    const Camera3D& cam = world.camera;
    const Vector3 fwd = Vector3Normalize(Vector3Subtract(cam.target, cam.position));
    const Vector3 right = Vector3Normalize(Vector3CrossProduct(fwd, cam.up));
    float r, u, f;
    Wisp_Offset(gWisp, r, u, f);
    const Vector3 p = Vector3Add(cam.position, Vector3Add(Vector3Scale(right, r), Vector3Add(Vector3Scale(cam.up, u), Vector3Scale(fwd, f))));
    DrawSphere(p, 0.02f, Color{ 220, 200, 255, (unsigned char)(230 * alpha) });
    DrawSphere(p, 0.045f, Color{ 190, 160, 255, (unsigned char)(60 * alpha) }); // the glow
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2403): the shimmer's strength, when a wisp comes, stays, fades and is shooed ----
#include <gtest/gtest.h>
#include "unit_helpers.h"

TEST(BurdenSymptoms, ShimmerStartsAtUnsettledAndGrows) {
    EXPECT_FLOAT_EQ(Burden_ShimmerStrength(0.0f), 0.0f);
    EXPECT_FLOAT_EQ(Burden_ShimmerStrength(19.9f), 0.0f);
    EXPECT_FLOAT_EQ(Burden_ShimmerStrength(20.0f), 0.25f);
    EXPECT_GT(Burden_ShimmerStrength(60.0f), Burden_ShimmerStrength(30.0f));
    EXPECT_FLOAT_EQ(Burden_ShimmerStrength(100.0f), 1.0f);
}

namespace {
    // Runs the wisp for `seconds` at a burden; returns whether it was ever present.
    bool EverPresent(BurdenWisp& w, float burden, float seconds, const BurdenQuiet& q = {}) {
        bool seen = false;
        for (float t = 0.0f; t < seconds; t += 0.5f) { Wisp_Update(w, burden, 0.5f, q); seen = seen || w.present; }
        return seen;
    }
}

TEST(BurdenSymptoms, NoWispBelowMarked) {
    BurdenWisp w;
    EXPECT_FALSE(EverPresent(w, 39.0f, 3600.0f)) << "Unsettled only shimmers";
}

TEST(BurdenSymptoms, WispComesAtMarkedAndFadesOnItsOwn) {
    BurdenWisp w;
    EXPECT_TRUE(EverPresent(w, 45.0f, 3600.0f)) << "an hour at Marked: it came";
    // Once present it leaves again within its stay plus the fade.
    BurdenWisp v; v.present = true; v.age = 0.0f;
    EverPresent(v, 45.0f, kWispStays + kWispFade + 1.0f);
    EXPECT_FALSE(v.present);
    EXPECT_FLOAT_EQ(Wisp_Alpha(v), 0.0f);
}

TEST(BurdenSymptoms, WispLeavesWhenBurdenFallsOrAShrineQuietsIt) {
    BurdenWisp w; w.present = true; w.age = 5.0f;
    EverPresent(w, 10.0f, 3.0f); // cured: fades out
    EXPECT_FALSE(w.present);
    BurdenWisp v; v.present = true; v.age = 5.0f;
    BurdenQuiet ward; ward.inWard = true;
    EverPresent(v, 45.0f, 3.0f, ward);
    EXPECT_FALSE(v.present) << "inside a ward symptoms pause";
}

TEST(BurdenSymptoms, NothingStartsWhileQuiet) {
    for (int bit = 0; bit < 6; ++bit) {
        BurdenQuiet q;
        (&q.loading)[bit] = true;
        BurdenWisp w;
        EXPECT_FALSE(EverPresent(w, 90.0f, 7200.0f, q)) << "quiet reason " << bit;
        EXPECT_FLOAT_EQ(w.untilNext, 60.0f) << "and its clock does not run";
    }
}

TEST(BurdenSymptoms, ACastShoosIt) {
    BurdenWisp w; w.present = true; w.age = 10.0f;
    Wisp_Shoo(w);
    EXPECT_GT(w.fadeOut, 0.0f);
    EverPresent(w, 45.0f, kWispFade + 0.5f);
    EXPECT_FALSE(w.present);
    EXPECT_GT(w.untilNext, kWispChanceEvery - 1.0f) << "and it does not come straight back (the clock restarted)";
}

// ---- The shade (#2496) ----
namespace {
    // Runs the shade's rules for `seconds` in 0.5 s steps; returns the actions seen, in order (None left out).
    std::vector<ShadeAct> RunShade(BurdenShade& s, float burden, long long day, float seconds, float dist = 10.0f, const BurdenQuiet& q = {}) {
        std::vector<ShadeAct> out;
        for (float t = 0.0f; t < seconds; t += 0.5f) { const ShadeAct a = Shade_Update(s, burden, day, dist, 0.5f, q); if (a != ShadeAct::None) out.push_back(a); }
        return out;
    }
}

TEST(BurdenShade, OnlyAtOverburdened) {
    BurdenShade s;
    EXPECT_TRUE(RunShade(s, 79.0f, 1, 600.0f).empty()) << "Frayed: no shade";
    BurdenShade t;
    EXPECT_EQ(RunShade(t, 85.0f, 1, kShadeWarn + 1.0f), (std::vector<ShadeAct>{ ShadeAct::Warn, ShadeAct::Summon })) << "announced, then it comes";
    EXPECT_TRUE(t.present);
}

TEST(BurdenShade, OnceAnInGameDay) {
    BurdenShade s;
    RunShade(s, 90.0f, 3, kShadeWarn + 1.0f);
    ASSERT_TRUE(s.present);
    Shade_Gone(s); // killed
    EXPECT_TRUE(RunShade(s, 90.0f, 3, 3600.0f).empty()) << "the same day: no second shade";
    EXPECT_EQ(RunShade(s, 90.0f, 4, kShadeWarn + 1.0f).size(), 2u) << "the next day: another";
}

TEST(BurdenShade, QuietCancelsTheAnnouncementWithoutSpendingTheDay) {
    for (int bit = 0; bit < 6; ++bit) {
        BurdenQuiet q;
        (&q.loading)[bit] = true;
        BurdenShade s;
        EXPECT_TRUE(RunShade(s, 95.0f, 2, 600.0f, 10.0f, q).empty()) << "nothing starts while quiet, reason " << bit;
        ASSERT_EQ(Shade_Update(s, 95.0f, 2, 10.0f, 0.5f, {}), ShadeAct::Warn);
        RunShade(s, 95.0f, 2, 1.0f, 10.0f, q); // a menu opened during the announcement
        EXPECT_LT(s.warnIn, 0.0f);
        EXPECT_FALSE(s.present);
        EXPECT_EQ(RunShade(s, 95.0f, 2, kShadeWarn + 1.0f).size(), 2u) << "the day still has its shade";
    }
}

TEST(BurdenShade, FadesWhenItsPlayerGetsAway) {
    BurdenShade s;
    RunShade(s, 90.0f, 1, kShadeWarn + 1.0f);
    ASSERT_TRUE(s.present);
    EXPECT_TRUE(RunShade(s, 90.0f, 1, 60.0f, 20.0f).empty()) << "near: it stays";
    EXPECT_TRUE(RunShade(s, 90.0f, 1, kShadeLeashFor - 1.0f, kShadeLeash + 5.0f).empty()) << "a moment away: not yet";
    RunShade(s, 90.0f, 1, 1.0f, 10.0f); // back again: the clock restarts
    const auto acts = RunShade(s, 90.0f, 1, kShadeLeashFor + 1.0f, kShadeLeash + 5.0f);
    EXPECT_EQ(acts, (std::vector<ShadeAct>{ ShadeAct::Dismiss }));
    EXPECT_FALSE(s.present);
    EXPECT_EQ(RunShade(s, 90.0f, 1, 3600.0f).size(), 0u) << "and it does not come back that day";
    BurdenShade o;
    RunShade(o, 90.0f, 1, kShadeWarn + 1.0f);
    EXPECT_EQ(RunShade(o, 90.0f, 1, kShadeLeashFor + 1.0f, -1.0f).size(), 1u) << "its player on another body counts as away";
}

TEST(BurdenSymptoms, WispFadesInAndStaysNearTheShoulder) {
    BurdenWisp w; w.present = true; w.age = 0.0f;
    EXPECT_FLOAT_EQ(Wisp_Alpha(w), 0.0f);
    w.age = kWispFade; EXPECT_FLOAT_EQ(Wisp_Alpha(w), 1.0f);
    for (float t = 0.0f; t < 60.0f; t += 0.7f) {
        w.age = t;
        float r, u, f; Wisp_Offset(w, r, u, f);
        EXPECT_LT(std::fabs(r) + std::fabs(u) + std::fabs(f), 3.0f);
    }
}

TEST(BurdenShade, ComingAndGoingAreCaptionsNotToasts) { // (#4024)
    const SubtitleLevel lvl = Subtitles_Level();
    Subtitles_SetLevel(SubtitleLevel::Important);
    const int t0 = GameUI_TestToastCount();
    ShadeCaption(ShadeAct::Warn);
    ShadeCaption(ShadeAct::Dismiss);
    EXPECT_EQ(GameUI_TestToastCount(), t0);
    float ang = 0.0f;
    bool dir = false;
    EXPECT_TRUE(Subtitles_DebugLine("A cold presence draws near", &ang, &dir));
    EXPECT_TRUE(Subtitles_DebugLine("The cold presence fades", &ang, &dir));
    Subtitles_SetLevel(lvl);
}

TEST(BurdenShade, HostShadeClearAllDropsEverySession) {
    Scene& world = UnitTest::FieldOnlyScene();
    BurdenSymptoms_HostShadeDrop(5150);
    BurdenSymptoms_HostShade(world, 5150, 90.0f, nullptr, DVec3{}, 1.0f);
    BurdenSymptoms_HostShadeDrop(5151);
    BurdenSymptoms_HostShade(world, 5151, 90.0f, nullptr, DVec3{}, 1.0f);
    ASSERT_TRUE(BurdenSymptoms_HostShadeHasState(5150));
    ASSERT_TRUE(BurdenSymptoms_HostShadeHasState(5151));
    BurdenSymptoms_HostShadeClearAll();
    EXPECT_FALSE(BurdenSymptoms_HostShadeHasState(5150));
    EXPECT_FALSE(BurdenSymptoms_HostShadeHasState(5151));
    EXPECT_EQ(BurdenSymptoms_HostShadeId(5150), 0u);
}

TEST(BurdenShade, HostShadeDropUnknownSessionIsNoop) {
    EXPECT_EQ(BurdenSymptoms_HostShadeId(4242), 0u);
    BurdenSymptoms_HostShadeDrop(4242);
    EXPECT_EQ(BurdenSymptoms_HostShadeId(4242), 0u);
}

TEST(BurdenShade, HostShadeSessionsAreIndependent) {
    BurdenSymptoms_HostShadeDrop(4243);
    BurdenSymptoms_HostShadeDrop(4244);
    EXPECT_EQ(BurdenSymptoms_HostShadeId(4243), 0u);
    EXPECT_EQ(BurdenSymptoms_HostShadeId(4244), 0u);
}

TEST(BurdenShade, RemoteInWardFollowsTheShrineWard) {
    Planetoid body("ward-test", DVec3{}, std::make_shared<EmptyField>(1000.0f), 1000.0f);
    body.plots = std::make_unique<PlotSet>();
    Plot* plot = body.plots->createAt(1, Vector3{0.0f, 100.0f, 0.0f});
    ASSERT_NE(plot, nullptr);
    ASSERT_GE(plot->place(Part{PartType::Shrine, {0, 0, 0}, 0, 0}), 0);
    EXPECT_TRUE(BurdenSymptoms_RemoteInWard(&body, body.toWorldD(DVec3(plot->toBody(Vector3{0.5f, 0.75f, 0.5f}))))) << "pillar middle";
    EXPECT_FALSE(BurdenSymptoms_RemoteInWard(&body, body.toWorldD(DVec3(plot->toBody(Vector3{17.5f, 0.75f, 0.5f}))))) << "past the 16 m ward";
    EXPECT_FALSE(BurdenSymptoms_RemoteInWard(nullptr, DVec3{}));
}

TEST(BurdenShade, ClientRunsPresentationWithoutOwningTheCreature) { // (#3907)
    EXPECT_FALSE(Shade_OwnsCreature(true));
    EXPECT_TRUE(Shade_OwnsCreature(false));
    BurdenShade s;
    EXPECT_EQ(RunShade(s, 90.0f, 1, kShadeWarn + 1.0f, -1.0f), (std::vector<ShadeAct>{ ShadeAct::Warn, ShadeAct::Summon })) << "announced, then it comes (no creature on a client)";
    ASSERT_TRUE(s.present);
    EXPECT_EQ(RunShade(s, 90.0f, 1, kShadeLeashFor + 1.0f, -1.0f), (std::vector<ShadeAct>{ ShadeAct::Dismiss })) << "unknown distance fades it, caption and all";
    EXPECT_FALSE(s.present);
}
#endif
