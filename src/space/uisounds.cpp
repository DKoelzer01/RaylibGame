#include "uisounds.h"

#include "audio.h"
#include "gameui.h"
#include "music.h"
#include "playersession.h"
#include "research.h"
#include "researchtab.h"
#include "rocket.h"
#include "scene.h"
#include "ship.h"
#include "skills.h"
#include "structures.h"
#include "survival.h"
#include "worldtypes.h"

#include <raylib.h>
#include <raymath.h>

void UiSoundTracker::update(const UiSoundSample& s, double now, std::vector<UiCue>& out) {
    foundMagic = false;
    if (s.entering) { known = false; return; }
    if (!s.inWorld) return;
    if (!known) { known = true; settledAt = now + kSettleSeconds; last = s; return; }
    if (s.windowOpen != last.windowOpen) out.push_back(s.windowOpen ? UiCue::InventoryOpen : UiCue::InventoryClose);
    else if (s.windowOpen && (s.screen != last.screen || s.database != last.database)) out.push_back(UiCue::Tab);
    if (now >= settledAt) {
        if (s.skillLevels > last.skillLevels) out.push_back(UiCue::LevelUp);
        // A tier reached has its own fanfare; another team's book or research is not news.
        if (s.team == last.team && s.tier == last.tier && s.tasksDone > last.tasksDone) out.push_back(UiCue::QuestTask);
        if (s.team == last.team && s.milestones > last.milestones) out.push_back(UiCue::Research);
        foundMagic = s.magicFound && !last.magicFound;
    }
    last = s;
}

namespace {
    // A place reached on foot: the discovery sting, once. The mark is a quest-book count (saved with the book).
    void Discover(UiDiscoveries& found, const std::string& key) {
        if (found.hear(key, QuestBook_CountOf(key) > 0.0, [] { return Music_Event(MusicEvent::Discovery); }))
            QuestBook_AtLeast(key, 1.0);
    }
}

void UiSounds_Update(Scene& world, bool inWorld, bool entering) {
    static UiSoundTracker tracker;
    static UiDiscoveries found;
    static double nextPlaceLook = 0.0;
    if (entering) found.heard.clear(); // another world's places are its own

    UiSoundSample s;
    s.entering = entering;
    s.inWorld = inWorld;
    if (inWorld) {
        s.windowOpen = GameUI_InventoryOpen();
        s.screen = (int)GameUI_Screen();
        s.database = GameUI_DatabaseOpen();
        const SkillState& skills = LocalSession().skills;
        for (const SkillDef& d : Skills_All()) s.skillLevels += Skills_Level(skills, d.id);
        const QuestBookState& book = QuestBook_LocalState();
        s.tier = book.tier;
        s.tasksDone = (int)book.tasksDone.size();
        s.team = ResearchTab_Team();
        s.milestones = (int)Research_Team(s.team).milestoneDone.size();
        s.magicFound = LocalSession().magic.found;
    }
    const double now = GetTime();
    static std::vector<UiCue> cues;
    cues.clear();
    tracker.update(s, now, cues);
    for (UiCue c : cues) UiCue_Play(c);
    if (tracker.foundMagic) Music_Event(MusicEvent::Discovery);

    // Discovery: a body first walked on (not the start one), the first ruin, the first dungeon.
    const Player& p = LocalSession().player;
    if (!Audio_V2()) return; // no sting to hear: nothing is marked
    if (!inWorld || now < tracker.settledAt || now < nextPlaceLook || !p.nearest) return;
    if (LocalSession().survival.dead || p.flyMode || ship.piloted || Rocket_Boarded()) return;
    nextPlaceLook = now + 1.0;
    int index = 0;
    for (auto& obj : world.objects) {
        const auto* body = dynamic_cast<const Planetoid*>(obj.get());
        if (!body) continue;
        if (body == p.nearest) break;
        ++index;
    }
    if (index > 0 && p.grounded) Discover(found, TextFormat("heard_landed_%d", index));
    const Vector3 local = p.nearest->toLocalOf(p.position, world.renderOrigin);
    const SiteEntry e = Structures_EntryAt(*p.nearest, local);
    if (e == SiteEntry::Ruin) Discover(found, "heard_ruin");
    else if (e == SiteEntry::Dungeon) Discover(found, "heard_dungeon");
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

namespace {
    std::vector<UiCue> Cues(UiSoundTracker& t, const UiSoundSample& s, double now) {
        std::vector<UiCue> out;
        t.update(s, now, out);
        return out;
    }
}

TEST(UiSounds, TheGameWindowOpensChangesTabAndClosesOnce) {
    UiSoundTracker t;
    UiSoundSample s;
    s.inWorld = true;
    EXPECT_TRUE(Cues(t, s, 0.0).empty());
    s.windowOpen = true;
    EXPECT_EQ(Cues(t, s, 0.1), std::vector<UiCue>{ UiCue::InventoryOpen });
    EXPECT_TRUE(Cues(t, s, 0.2).empty());
    s.screen = 2;
    EXPECT_EQ(Cues(t, s, 0.3), std::vector<UiCue>{ UiCue::Tab });
    s.database = true;
    EXPECT_EQ(Cues(t, s, 0.4), std::vector<UiCue>{ UiCue::Tab });
    s.windowOpen = false;
    EXPECT_EQ(Cues(t, s, 0.5), std::vector<UiCue>{ UiCue::InventoryClose });
}

TEST(UiSounds, ProgressSoundsAfterTheStateHasSettledAndOnce) {
    UiSoundTracker t;
    UiSoundSample s;
    s.inWorld = true;
    Cues(t, s, 0.0);
    s.skillLevels = 12; s.tasksDone = 3; s.milestones = 2; // the save's state arriving
    EXPECT_TRUE(Cues(t, s, 1.0).empty());
    s.skillLevels = 13;
    EXPECT_EQ(Cues(t, s, 5.0), std::vector<UiCue>{ UiCue::LevelUp });
    EXPECT_TRUE(Cues(t, s, 5.1).empty());
    s.tasksDone = 4;
    EXPECT_EQ(Cues(t, s, 6.0), std::vector<UiCue>{ UiCue::QuestTask });
    s.milestones = 3;
    EXPECT_EQ(Cues(t, s, 7.0), std::vector<UiCue>{ UiCue::Research });
    s.magicFound = true;
    EXPECT_TRUE(Cues(t, s, 7.5).empty());
    EXPECT_TRUE(t.foundMagic);
    Cues(t, s, 7.6);
    EXPECT_FALSE(t.foundMagic);
    s.tier = 1; s.tasksDone = 6; // the tier's fanfare speaks for its last task
    EXPECT_TRUE(Cues(t, s, 8.0).empty());
    s.team = 2; s.milestones = 9; s.tasksDone = 7; // another team's research and book
    EXPECT_TRUE(Cues(t, s, 9.0).empty());
}

TEST(UiSounds, EnteringAWorldForgetsTheBaseline) {
    UiSoundTracker t;
    UiSoundSample s;
    s.inWorld = true;
    Cues(t, s, 0.0);
    s.inWorld = false; s.entering = true;
    Cues(t, s, 10.0);
    s.inWorld = true; s.entering = false; s.skillLevels = 30; s.tasksDone = 8; s.magicFound = true;
    EXPECT_TRUE(Cues(t, s, 20.0).empty());
    EXPECT_FALSE(t.foundMagic); // a save that had found magic
}

TEST(UiSounds, PauseOrLoadingHoldsTheLastSample) {
    UiSoundTracker t;
    UiSoundSample s;
    s.inWorld = true;
    Cues(t, s, 0.0);
    UiSoundSample away; // paused, or a respawn's loading screen
    EXPECT_TRUE(Cues(t, away, 10.0).empty());
    s.skillLevels = 1;
    EXPECT_EQ(Cues(t, s, 11.0), std::vector<UiCue>{ UiCue::LevelUp });
}

TEST(UiSounds, APlaceIsDiscoveredOnceItsStingPlayed) {
    UiDiscoveries d;
    int asked = 0;
    auto dropped = [&] { ++asked; return false; }; // within a minute of another sting, or audio v2 off
    auto played = [&] { ++asked; return true; };
    EXPECT_FALSE(d.hear("heard_ruin", false, dropped)); // no mark
    EXPECT_TRUE(d.hear("heard_ruin", false, played));   // asked again
    EXPECT_FALSE(d.hear("heard_ruin", false, played));  // (a joined client's book was replaced: still heard)
    EXPECT_FALSE(d.hear("heard_dungeon", true, played)); // the save knows it
    EXPECT_EQ(asked, 2);
}
#endif
