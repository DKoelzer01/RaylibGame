#include "townquests.h"

#include <cctype>
#include <cstdio>
#include <cstdlib>
#include <algorithm> // std::min, std::find
#include <cstring>   // strcmp: the extras line token
#include <map>
#include <string>
#include <vector>

namespace {
    struct Template {
        std::string id, kind, regions, target, title, item;
        int minTier = 1, count = 1, chance = 100, itemCount = 0;
        int64_t copper = 0;
    };
    std::vector<Template> templates;
    bool loaded = false;

    struct QuestState {
        TownQuestState state = TownQuestState::None;
        int progress = 0;
    };
    // Player uuid -> quest id -> state (host-authoritative, in-memory only)
    std::map<std::string, std::map<std::string, QuestState>> state_;

    // Split on sep and trim every field (spaces, tabs and line ends): the data files are hand-edited.
    std::vector<std::string> Split(const std::string& s, char sep) {
        std::vector<std::string> out;
        size_t start = 0, at;
        while ((at = s.find(sep, start)) != std::string::npos) { out.push_back(s.substr(start, at - start)); start = at + 1; }
        out.push_back(s.substr(start));
        for (auto& c : out) { const size_t a = c.find_first_not_of(" \t"), b = c.find_last_not_of(" \t\r\n"); c = a == std::string::npos ? "" : c.substr(a, b - a + 1); }
        return out;
    }

    void Load() {
        if (loaded) return;
        loaded = true;
        FILE* f = fopen("resources/data/townquests.txt", "r"); // relative: the tests run from the repo root
        if (!f) return;
        char buf[1024];
        while (fgets(buf, sizeof buf, f)) {
            const auto c = Split(buf, '|');
            if (c.empty() || c[0].empty() || c[0][0] == '#') continue; // comments and blank lines
            if (c.size() < 12 || c[0] != "tpl") continue;
            Template t;
            t.id = c[1]; t.kind = c[2]; t.minTier = atoi(c[3].c_str()); t.regions = c[4]; t.target = c[5];
            t.count = atoi(c[6].c_str()); t.title = c[7]; t.chance = atoi(c[8].c_str()); t.item = c[9];
            t.itemCount = atoi(c[10].c_str()); t.copper = atoll(c[11].c_str());
            templates.push_back(t); // file order is the roll order: the offers stay deterministic
        }
        fclose(f);
    }

    uint64_t Fnv1a64(const std::string& s) { // FNV-1a 64: the same hash the loot rolls use
        uint64_t h = 14695981039346656037ull;
        for (char c : s) { h ^= (unsigned char)c; h *= 1099511628211ull; }
        return h;
    }

    std::string Sanitize(const std::string& s) { // ids end up in file names and keys: keep them plain
        std::string out;
        for (char c : s) out += (isalnum((unsigned char)c) || c == '_' || c == '-') ? c : '_';
        return out;
    }
}

int TownQuests_TemplateCount() {
    Load();
    return (int)templates.size();
}

std::vector<TownQuestOffer> TownQuests_Offers(const std::string& town, int tier,
    const std::string& region, uint64_t seed, bool escortAvailable) {
    Load();
    const int t = tier < 1 ? 1 : tier;
    std::vector<TownQuestOffer> out;
    const int cap = std::min(6, 2 + t); // a higher town tier posts more offers at once
    for (const Template& tpl : templates) {
        if (tpl.minTier > t) continue;
        if (tpl.regions != "-") { // "-" lists no region: every region may ask
            bool ok = false;
            for (const std::string& r : Split(tpl.regions, ',')) if (r == region) { ok = true; break; }
            if (!ok) continue;
        }
        TownQuestOffer o;
        o.quest.id = Sanitize(town) + "_" + tpl.id;
        o.quest.kind = tpl.kind;
        o.quest.title = tpl.title;
        o.quest.target = tpl.target;
        o.quest.count = tpl.count * t;
        o.quest.item = tpl.item;
        o.quest.itemCount = tpl.itemCount * t;
        o.quest.copper = tpl.copper * t;
        o.quest.tier = t;
        if (tpl.kind == "escort" && !escortAvailable) {
            // Shown as deferred, and never counted against the cap: the board still offers something else.
            o.deferred = true;
            o.deferReason = "escort: no escortable body";
            out.push_back(o);
            continue;
        }
        if (Fnv1a64(town + "|" + region + "|" + std::to_string(seed) + "|" + tpl.id) % 100 >= tpl.chance) continue;
        int live = 0;
        for (const TownQuestOffer& e : out) if (!e.deferred) ++live;
        if (live >= cap) continue;
        out.push_back(o);
    }
    return out;
}

TownQuestState TownQuests_State(const std::string& uuid, const std::string& questId) {
    auto pU = state_.find(uuid);
    if (pU == state_.end()) return TownQuestState::None;
    auto pQ = pU->second.find(questId);
    if (pQ == pU->second.end()) return TownQuestState::None;
    return pQ->second.state;
}

int TownQuests_Progress(const std::string& uuid, const std::string& questId) {
    auto pU = state_.find(uuid);
    if (pU == state_.end()) return 0;
    auto pQ = pU->second.find(questId);
    if (pQ == pU->second.end()) return 0;
    return pQ->second.progress;
}

bool TownQuests_Accept(const std::string& uuid, const TownQuest& q) {
    if (uuid.empty() || q.id.empty()) return false;
    auto& quests = state_[uuid];
    if (quests.count(q.id)) return false; // already Accepted or Completed
    quests[q.id] = { TownQuestState::Accepted, 0 };
    return true;
}

void TownQuests_ProgressAdd(const std::string& uuid, const TownQuest& q, int n) {
    auto pU = state_.find(uuid);
    if (pU == state_.end()) return;
    auto pQ = pU->second.find(q.id);
    if (pQ == pU->second.end() || pQ->second.state != TownQuestState::Accepted) return;
    if (n <= 0) return;
    if (q.count >= 1) {
        pQ->second.progress = std::min(pQ->second.progress + n, q.count);
    }
}

bool TownQuests_Complete(const std::string& uuid, const TownQuest& q,
    const std::function<void(const TownQuest&)>& pay) {
    auto pU = state_.find(uuid);
    if (pU == state_.end()) return false;
    auto pQ = pU->second.find(q.id);
    if (pQ == pU->second.end() || pQ->second.state != TownQuestState::Accepted) return false;
    if (q.count < 1 || pQ->second.progress < q.count) return false;
    pQ->second.state = TownQuestState::Completed;
    pay(q); // exactly once, on success only
    return true;
}

void TownQuests_Reset() {
    state_.clear();
}

// (#3818) Deltas only: TownQuestState::None is what a fresh load holds, so those lines are never written.
void TownQuests_Save(FILE* f) {
    for (const auto& [uuid, quests] : state_) {
        for (const auto& [questId, qs] : quests) {
            if (qs.state == TownQuestState::None) continue;
            fprintf(f, "townquest %s %s %d %d\n", uuid.c_str(), questId.c_str(), (int)qs.state, qs.progress);
        }
    }
}

bool TownQuests_LoadLine(const char* tok, FILE* f) {
    if (strcmp(tok, "townquest") != 0) return false;
    char uuid[128] = {}, qid[128] = {};
    int st = 0, pr = -1;
    if (fscanf(f, " %127s %127s %d %d", uuid, qid, &st, &pr) != 4) return true; // the whole line is consumed either way
    if (uuid[0] && qid[0] && st >= 1 && st <= 2 && pr >= 0) state_[uuid][qid] = { (TownQuestState)st, pr };
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests: the board's templates load and the offers stay deterministic ----
#include <gtest/gtest.h>

TEST(TownQuests, TemplatesLoad) {
    ASSERT_EQ(TownQuests_TemplateCount(), 6);
}

TEST(TownQuests, OffersAreDeterministic) {
    const auto a = TownQuests_Offers("test town", 3, "forest", 42, true);
    const auto b = TownQuests_Offers("test town", 3, "forest", 42, true);
    ASSERT_EQ(a.size(), b.size());
    for (size_t i = 0; i < a.size(); ++i) {
        EXPECT_EQ(a[i].quest.id, b[i].quest.id) << i;
        EXPECT_EQ(a[i].quest.kind, b[i].quest.kind) << i;
        EXPECT_EQ(a[i].quest.title, b[i].quest.title) << i;
        EXPECT_EQ(a[i].quest.target, b[i].quest.target) << i;
        EXPECT_EQ(a[i].quest.count, b[i].quest.count) << i;
        EXPECT_EQ(a[i].quest.item, b[i].quest.item) << i;
        EXPECT_EQ(a[i].quest.itemCount, b[i].quest.itemCount) << i;
        EXPECT_EQ(a[i].quest.copper, b[i].quest.copper) << i;
        EXPECT_EQ(a[i].quest.tier, b[i].quest.tier) << i;
        EXPECT_EQ(a[i].deferred, b[i].deferred) << i;
        EXPECT_EQ(a[i].deferReason, b[i].deferReason) << i;
    }
    ASSERT_FALSE(a.empty());
    EXPECT_EQ(a[0].quest.id, "test_town_fetch_copper");
}

TEST(TownQuests, EveryKindGeneratesAValidQuest) {
    const auto a = TownQuests_Offers("t", 5, "forest", 1, true);
    ASSERT_EQ(a.size(), 6u);
    std::vector<std::string> kinds;
    for (const auto& o : a) {
        EXPECT_FALSE(o.deferred);
        EXPECT_GE(o.quest.count, 1);
        EXPECT_EQ(o.quest.tier, 5);
        EXPECT_EQ(o.quest.id.rfind("t_", 0), 0u) << o.quest.id;
        kinds.push_back(o.quest.kind);
    }
    for (const char* k : { "fetch", "craft", "ruin", "explore", "escort" }) {
        EXPECT_NE(std::find(kinds.begin(), kinds.end(), k), kinds.end()) << k;
    }
}

TEST(TownQuests, EscortDefersWhenNoBody) {
    const auto a = TownQuests_Offers("t", 5, "forest", 1, false);
    int deferred = 0, live = 0;
    for (const auto& o : a) {
        if (o.deferred) {
            ++deferred;
            EXPECT_EQ(o.quest.kind, "escort");
            EXPECT_EQ(o.deferReason, "escort: no escortable body");
        } else ++live;
    }
    EXPECT_EQ(deferred, 1);
    EXPECT_EQ(live, 5);
}

TEST(TownQuests, RegionFiltersTemplates) {
    const auto polar = TownQuests_Offers("t", 5, "polar", 1, true);
    EXPECT_EQ(polar.size(), 5u);
    for (const auto& o : polar) EXPECT_NE(o.quest.kind, "escort");
    const auto forest = TownQuests_Offers("t", 5, "forest", 1, true);
    EXPECT_EQ(forest.size(), 6u);
    bool escort = false;
    for (const auto& o : forest) if (o.quest.kind == "escort") escort = true;
    EXPECT_TRUE(escort);
}

TEST(TownQuests, RewardsScaleWithTier) {
    const auto low = TownQuests_Offers("t", 1, "forest", 1, true);
    const TownQuest* q = nullptr;
    for (const auto& o : low) if (o.quest.id == "t_fetch_copper") q = &o.quest;
    ASSERT_TRUE(q);
    EXPECT_EQ(q->count, 8);
    EXPECT_EQ(q->itemCount, 2);
    EXPECT_EQ(q->copper, 40);
    const auto high = TownQuests_Offers("t", 3, "forest", 1, true);
    q = nullptr;
    for (const auto& o : high) if (o.quest.id == "t_fetch_copper") q = &o.quest;
    ASSERT_TRUE(q);
    EXPECT_EQ(q->count, 24);
    EXPECT_EQ(q->itemCount, 6);
    EXPECT_EQ(q->copper, 120);
    EXPECT_EQ(q->tier, 3);
}

TEST(TownQuests, OfferCapScalesWithTier) {
    auto countLive = [](const std::vector<TownQuestOffer>& a) {
        int live = 0;
        for (const auto& o : a) if (!o.deferred) ++live;
        return live;
    };
    EXPECT_EQ(countLive(TownQuests_Offers("t", 1, "forest", 1, true)), 3);
    EXPECT_EQ(countLive(TownQuests_Offers("t", 6, "forest", 1, true)), 6);
}

TEST(TownQuests, AcceptProgressComplete) {
    TownQuests_Reset();
    const auto offers = TownQuests_Offers("t", 1, "forest", 1, true);
    ASSERT_FALSE(offers.empty());
    const TownQuest q = offers[0].quest;
    ASSERT_GE(q.count, 8);

    EXPECT_EQ(TownQuests_State("u1", q.id), TownQuestState::None);
    EXPECT_TRUE(TownQuests_Accept("u1", q));
    EXPECT_FALSE(TownQuests_Accept("u1", q));
    EXPECT_EQ(TownQuests_State("u1", q.id), TownQuestState::Accepted);
    EXPECT_EQ(TownQuests_Progress("u1", q.id), 0);

    TownQuests_ProgressAdd("u1", q, 3);
    EXPECT_EQ(TownQuests_Progress("u1", q.id), 3);
    TownQuests_ProgressAdd("u1", q, q.count * 100); // far past the requirement: clamp to q.count
    EXPECT_EQ(TownQuests_Progress("u1", q.id), q.count);

    int payCount = 0;
    TownQuest paidQuest;
    bool payCalled = false;
    EXPECT_TRUE(TownQuests_Complete("u1", q, [&](const TownQuest& paid) {
        ++payCount;
        paidQuest = paid;
        payCalled = true;
    }));
    EXPECT_EQ(payCount, 1);
    EXPECT_TRUE(payCalled);
    EXPECT_EQ(paidQuest.id, q.id);
    EXPECT_EQ(TownQuests_State("u1", q.id), TownQuestState::Completed);

    EXPECT_FALSE(TownQuests_Complete("u1", q, [&](const TownQuest&) { ++payCount; }));
    EXPECT_EQ(payCount, 1);
    TownQuests_ProgressAdd("u1", q, 1);
    EXPECT_EQ(TownQuests_Progress("u1", q.id), q.count);

    EXPECT_TRUE(TownQuests_Accept("u2", q));
    TownQuests_ProgressAdd("u2", q, 1);
    EXPECT_FALSE(TownQuests_Complete("u2", q, [](const TownQuest&) {}));
    EXPECT_EQ(TownQuests_State("u2", q.id), TownQuestState::Accepted);
}

TEST(TownQuests, StateIsPerPlayer) {
    TownQuests_Reset();
    const auto offers = TownQuests_Offers("t", 1, "forest", 1, true);
    ASSERT_FALSE(offers.empty());
    const TownQuest q = offers[0].quest;
    ASSERT_GE(q.count, 3);

    EXPECT_TRUE(TownQuests_Accept("u1", q));
    EXPECT_TRUE(TownQuests_Accept("u2", q));
    TownQuests_ProgressAdd("u1", q, q.count); // u1 alone reaches the requirement

    EXPECT_TRUE(TownQuests_Complete("u1", q, [](const TownQuest&) {}));
    EXPECT_EQ(TownQuests_State("u2", q.id), TownQuestState::Accepted);
    EXPECT_EQ(TownQuests_Progress("u2", q.id), 0);
}

TEST(TownQuests, ResetClearsState) {
    TownQuests_Reset();
    const auto offers = TownQuests_Offers("t", 1, "forest", 1, true);
    ASSERT_FALSE(offers.empty());
    const TownQuest q = offers[0].quest;

    TownQuests_Accept("u1", q);
    TownQuests_ProgressAdd("u1", q, 2);
    TownQuests_Reset();

    EXPECT_EQ(TownQuests_State("u1", q.id), TownQuestState::None);
    EXPECT_EQ(TownQuests_Progress("u1", q.id), 0);
    EXPECT_TRUE(TownQuests_Accept("u1", q));
}
#endif
