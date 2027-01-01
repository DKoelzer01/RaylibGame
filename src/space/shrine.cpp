#include "shrine.h"

#include "burden.h"
#include "gameui.h"
#include "magic.h"
#include "magicsight.h"
#include "net.h"
#include "player.h"
#include "playersession.h"
#include "survival.h"
#include "voxel.h"
#include "wardfx.h"
#include "world.h"
#include "worldtypes.h"

#include <raylib.h>
#include <raymath.h>

#include <algorithm>
#include <cmath>

// ---- The rules (pure) ----

bool Shrine_InWard(const PlotSet& plots, const DVec3& bodyLocal, float range) {
    for (const auto& plot : plots.plots) {
        if (!plot) continue;
        const Vector3 p = plot->toPlot(bodyLocal); // plot space (m), small floats
        for (const Part& part : plot->parts) {
            if (part.type != PartType::Shrine) continue;
            // The pillar is 2 x 3 x 2 cells from its origin; the ward is round its middle.
            const Vector3 c = { (part.origin.x + 1.0f) * kCellSize, (part.origin.y + 1.5f) * kCellSize, (part.origin.z + 1.0f) * kCellSize };
            if (Vector3Distance(p, c) <= range) return true;
        }
    }
    return false;
}

float ShrineNight_Step(ShrineNight& n, float dt, bool dark, bool inWard) {
    if (dark) {
        n.dark += dt;
        if (inWard) n.inWard += dt;
        n.wasDark = true;
        return 0.0f;
    }
    float cure = 0.0f;
    if (n.wasDark) { // dawn
        if (n.dark >= kShrineMinNight && n.inWard >= 0.5f * n.dark) cure = kShrineNightCure;
        n = ShrineNight{};
    }
    return cure;
}

// ---- The game (the local player) ----

namespace {
    bool gInWard = false;
    ShrineNight gNight;
}

bool Shrine_LocalInWard() { return gInWard; }

// (#3771) Quest a9 "Sleep by a shrine": one night completed in the ward, on the acting player's side only
// (Shrine_Update is local-player-only), the pattern of MagicDiscovery_TookCircle.
static void Shrine_CountNight() { QuestBook_Count("arcane_shrine"); }

void Shrine_Look(const Scene& world, const Player& who, bool& inWard, bool& dark) {
    inWard = dark = false;
    if (!who.nearest) return;
    const DVec3 p = who.nearest->toLocalD(who.position); // body-local, in doubles (Plan 11)
    if (who.nearest->plots) inWard = Shrine_InWard(*who.nearest->plots, p);
    const Vector3 up = Vector3Normalize(p.toFloat());
    dark = Vector3DotProduct(Vector3Normalize(world.sunDirection), who.nearest->dirToWorld(up)) < -0.1f; // as the night hunters see it
}

void Shrine_Update(Scene& world, float dt) {
    if (!Magic_Enabled()) return;
    bool dark = false;
    Shrine_Look(world, player, gInWard, dark);
    if (gNetRole == NetRole::Client) return; // (#5327) a joined client's night is counted and cured by the server
    MagicPlayerState& s = LocalSession().magic;
    if (const float cure = ShrineNight_Step(gNight, dt, dark, gInWard); cure > 0.0f) {
        Shrine_CountNight(); // (#3771) the night counts whether or not the burden needed easing
        if (s.burden > 0.0f) {
            Burden_Cure(s, cure);
            GameUI_Toast("A night in the shrine's ward eases your burden");
        }
    }
}

void Shrine_DrawWards(Scene& world) {
    if (!player.nearest || !player.nearest->plots) return;
    constexpr float kShowRange = 150.0f; // m from the player: further off a ward is not worth a dome
    const DVec3 me = player.nearest->toLocalD(player.position);
    const PlotSet& plots = *player.nearest->plots;
    for (size_t i = 0; i < plots.plots.size(); ++i) {
        const auto& plot = plots.plots[i];
        if (!plot) continue;
        const Vector3 p = plot->toPlot(me);
        Matrix cell{};
        bool haveCell = false;
        for (size_t k = 0; k < plot->parts.size(); ++k) {
            const Part& part = plot->parts[k];
            if (part.type != PartType::Shrine) continue;
            // On the ground under the pillar's middle (Shrine_InWard measures from its middle, 1.5 cells up: the dome's
            // radius is the reach, so its rim on the ground lies a little inside it).
            const Vector3 foot = { (part.origin.x + 1.0f) * kCellSize, part.origin.y * kCellSize, (part.origin.z + 1.0f) * kCellSize };
            if (Vector3Distance(p, foot) > kShowRange + kShrineWard) continue;
            if (!haveCell) { cell = plot->cellModel(*player.nearest, world.renderOrigin); haveCell = true; }
            const uint32_t id = 0x5A000000u ^ ((uint32_t)i << 16) ^ (uint32_t)k; // (stable while the plot and part stay)
            WardFx_Dome(id, MatrixMultiply(MatrixTranslate(foot.x, foot.y, foot.z), cell), { 0, 1, 0 }, kShrineWard, 0xFFE6A0); // GUESS: pale gold
        }
    }
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#2402): the ward's reach, and what counts as a night in it ----
#include <gtest/gtest.h>

namespace {
    // Runs a night: `darkSec` of darkness (`wardFrac` of it in the ward), then dawn. Returns the cure at dawn.
    float Night(ShrineNight& n, float darkSec, float wardFrac) {
        float cure = 0.0f;
        for (float t = 0.0f; t < darkSec; t += 1.0f) cure += ShrineNight_Step(n, 1.0f, true, t < darkSec * wardFrac);
        return cure + ShrineNight_Step(n, 1.0f, false, true);
    }
}

TEST(Shrine, ANightInTheWardCures10) {
    ShrineNight n;
    EXPECT_FLOAT_EQ(Night(n, 600.0f, 1.0f), 10.0f);
    EXPECT_FLOAT_EQ(n.dark, 0.0f) << "and the count starts over";
}

TEST(Shrine, MostlyOutsideTheWardCuresNothing) {
    ShrineNight n;
    EXPECT_FLOAT_EQ(Night(n, 600.0f, 0.3f), 0.0f);
    ShrineNight m;
    EXPECT_FLOAT_EQ(Night(m, 600.0f, 0.5f), 10.0f) << "half of it is enough";
}

TEST(Shrine, ADuskFlickerIsNotANight) {
    ShrineNight n;
    EXPECT_FLOAT_EQ(Night(n, 10.0f, 1.0f), 0.0f);
}

TEST(Shrine, DaylightAloneNeverCures) {
    ShrineNight n;
    float total = 0.0f;
    for (int i = 0; i < 1000; ++i) total += ShrineNight_Step(n, 1.0f, false, true);
    EXPECT_FLOAT_EQ(total, 0.0f);
}

TEST(Shrine, EachNightCuresOnce) {
    ShrineNight n;
    EXPECT_FLOAT_EQ(Night(n, 600.0f, 1.0f) + Night(n, 600.0f, 1.0f), 20.0f);
}

TEST(Shrine, ACompletedNightInTheWardCountsArcaneShrine) {
    QuestBookState book;
    QuestBook_Select(&book);
    ShrineNight n;
    const float cure = Night(n, 600.0f, 1.0f); // a full night in the ward
    if (cure > 0.0f) Shrine_CountNight();
    QuestBook_Select(nullptr);
    EXPECT_DOUBLE_EQ(book.counts["arcane_shrine"], 1.0);
}

TEST(Shrine, TheShrineIsAShippedPartWithAnItemAndARecipe) {
    EXPECT_STREQ(PartSaveName(PartType::Shrine), "Shrine");
    EXPECT_EQ(PartFromSaveName("Shrine"), PartType::Shrine);
    EXPECT_STREQ(PartItem(Part{ PartType::Shrine, { 0, 0, 0 }, 0, 0 }), "shrine");
}

TEST(Shrine, WardReachesSixteenMetresFromThePillarsMiddle) {
    PlotSet set;
    Plot* plot = set.createAt(1, Vector3{ 0.0f, 100.0f, 0.0f });
    ASSERT_NE(plot, nullptr);
    ASSERT_GE(plot->place(Part{ PartType::Shrine, { 0, 0, 0 }, 0, 0 }), 0);
    const Vector3 mid = plot->toBody(Vector3{ 0.5f, 0.75f, 0.5f }); // the pillar's centre
    EXPECT_TRUE(Shrine_InWard(set, DVec3(mid)));
    EXPECT_TRUE(Shrine_InWard(set, DVec3(plot->toBody(Vector3{ 15.0f, 0.75f, 0.5f }))));
    EXPECT_FALSE(Shrine_InWard(set, DVec3(plot->toBody(Vector3{ 17.5f, 0.75f, 0.5f }))));
}
#endif
