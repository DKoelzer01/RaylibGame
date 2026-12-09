#include "terrainjournal.h"

const char* EditCauseName(EditCause c) {
    switch (c) {
        case EditCause::Unknown: return "unknown";
        case EditCause::Player: return "player";
        case EditCause::Farming: return "farming";
        case EditCause::Structure: return "structure";
        case EditCause::Crater: return "crater";
        case EditCause::Trap: return "trap";
        case EditCause::Ambience: return "ambience";
        case EditCause::Conjure: return "conjure";
        case EditCause::Fluid: return "fluid";
        case EditCause::Remote: return "remote";
        case EditCause::RegionInstall: return "region-install";
        case EditCause::Test: return "test";
    }
    return "?";
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3343): numbering, reader cursors, overflow, key list ----
#include <gtest/gtest.h>

namespace {
EditRecord Rec(uint32_t strokes, EditCause cause = EditCause::Test) {
    EditRecord r;
    r.strokes = strokes;
    r.cause = cause;
    return r;
}
std::vector<uint64_t> ReadAll(const TerrainEditLog& log, EditCursor& c, EditRead* info = nullptr) {
    std::vector<uint64_t> revs;
    EditRead got = log.read(c, [&](const EditRecord& r) { revs.push_back(r.revision); return true; });
    if (info) *info = got;
    return revs;
}
}

TEST(TerrainEditLog, EveryCauseHasAName) {
    // A value appended to the enum without a name (or without moving kLastEditCause) fails here.
    for (unsigned i = 0; i <= (unsigned)kLastEditCause; ++i) {
        EXPECT_STRNE(EditCauseName((EditCause)i), "?") << "cause " << i;
        EXPECT_STRNE(EditCauseName((EditCause)i), "") << "cause " << i;
    }
    EXPECT_STREQ(EditCauseName((EditCause)((unsigned)kLastEditCause + 1)), "?"); // kLastEditCause really is the last
}

TEST(TerrainEditLog, AppendThenReadByCursor) {
    TerrainEditLog log;
    for (uint32_t i = 1; i <= 5; ++i) log.append(Rec(i));
    EditCursor c = log.tail();
    std::vector<uint32_t> strokes;
    EditRead got = log.read(c, [&](const EditRecord& r) { strokes.push_back(r.strokes); return true; });
    EXPECT_EQ(got.delivered, 5u);
    EXPECT_EQ(got.lost, 0u);
    EXPECT_EQ(strokes, (std::vector<uint32_t>{ 1, 2, 3, 4, 5 })); // in resolve order
    EXPECT_EQ(c.next, 6u);
    EXPECT_FALSE(log.pending(c));
    EXPECT_EQ(ReadAll(log, c).size(), 0u); // each record exactly once
}

TEST(TerrainEditLog, TwoCursorsAtDifferentPaces) {
    TerrainEditLog log;
    EditCursor a = log.head(), b = log.head();
    std::vector<uint64_t> seenA, seenB;
    for (int i = 0; i < 25; ++i) {
        log.append(Rec(1));
        for (uint64_t r : ReadAll(log, a)) seenA.push_back(r);
        if (i % 10 == 9) for (uint64_t r : ReadAll(log, b)) seenB.push_back(r); // B reads every 10th append
    }
    for (uint64_t r : ReadAll(log, b)) seenB.push_back(r);
    ASSERT_EQ(seenA.size(), 25u);
    EXPECT_EQ(seenA, seenB);
    for (size_t i = 0; i < seenA.size(); ++i) EXPECT_EQ(seenA[i], i + 1);
}

TEST(TerrainEditLog, OverflowReportsLostAndResyncs) {
    TerrainEditLog log;
    const EditCursor early = log.head();     // taken before any append
    EditCursor behind = early;
    const size_t total = TerrainEditLog::kCapacity + 40;
    for (size_t i = 0; i < total; ++i) log.append(Rec((uint32_t)i));
    EXPECT_EQ(log.held(), TerrainEditLog::kCapacity);
    EXPECT_EQ(log.oldest(), 41u);
    EditRead info;
    std::vector<uint64_t> revs = ReadAll(log, behind, &info);
    EXPECT_EQ(info.lost, 40u);
    EXPECT_EQ(revs.size(), TerrainEditLog::kCapacity);
    EXPECT_EQ(revs.front(), 41u);
    EXPECT_EQ(revs.back(), (uint64_t)total);
    EXPECT_EQ(behind.next, (uint64_t)total + 1);
    // A reader that kept up loses nothing, whatever the ring did meanwhile.
    TerrainEditLog log2;
    EditCursor keen = log2.head();
    uint64_t lost = 0, seen = 0;
    for (size_t i = 0; i < total; ++i) {
        log2.append(Rec(1));
        EditRead r = log2.read(keen, [](const EditRecord&) { return true; });
        lost += r.lost; seen += r.delivered;
    }
    EXPECT_EQ(lost, 0u);
    EXPECT_EQ(seen, (uint64_t)total);
}

TEST(TerrainEditLog, RevisionMonotonicAndStartsAtOne) {
    TerrainEditLog log;
    EXPECT_EQ(log.revision(), 0u);
    EXPECT_EQ(log.oldest(), 1u); // empty
    EXPECT_EQ(log.held(), 0u);
    uint64_t prev = 0;
    for (size_t i = 0; i < TerrainEditLog::kCapacity + 5; ++i) {
        const uint64_t r = log.append(Rec(1));
        EXPECT_EQ(r, prev + 1);
        EXPECT_EQ(log.revision(), r);
        prev = r;
        if (i == 2) { EXPECT_EQ(log.oldest(), 1u); EXPECT_EQ(log.held(), 3u); } // partly filled
    }
    EXPECT_EQ(log.oldest(), 6u); // full: the last kCapacity revisions
    EditCursor c = log.tail();
    EXPECT_EQ(ReadAll(log, c).front(), 6u);
}

TEST(TerrainEditLog, MaxRecordsAndEarlyStopLeaveCursorOnNext) {
    TerrainEditLog log;
    for (int i = 0; i < 6; ++i) log.append(Rec(1));
    EditCursor c = log.tail();
    std::vector<uint64_t> revs;
    auto take = [&](const EditRecord& r) { revs.push_back(r.revision); return true; };
    EXPECT_EQ(log.read(c, take, 2).delivered, 2u);
    EXPECT_EQ(c.next, 3u);
    log.read(c, [&](const EditRecord& r) { revs.push_back(r.revision); return r.revision < 4; }, 10); // stops after 4
    EXPECT_EQ(c.next, 5u);
    log.read(c, take);
    EXPECT_EQ(revs, (std::vector<uint64_t>{ 1, 2, 3, 4, 5, 6 })); // none skipped, none twice
}

TEST(TerrainEditLog, KeyListSortedAndTruncated) {
    std::unordered_set<TerrainDeltas::Key> keys;
    for (uint64_t k = 0; k < 100; ++k) keys.insert(1000 - k * 7);
    EditRecord r;
    r.setChunks(keys);
    EXPECT_EQ(r.chunks.size(), EditRecord::kMaxKeys);
    EXPECT_TRUE(r.chunksTruncated);
    EXPECT_TRUE(std::is_sorted(r.chunks.begin(), r.chunks.end()));
    EXPECT_EQ(r.chunks.front(), 1000u - 99u * 7u); // the lowest keys are kept
    EditRecord small;
    small.setChunks({ 9, 3, 5 });
    EXPECT_FALSE(small.chunksTruncated);
    EXPECT_EQ(small.chunks, (std::vector<TerrainDeltas::Key>{ 3, 5, 9 }));
}

TEST(TerrainEditLog, CursorAheadOfRevisionIsLost) {
    // A promoted ring rock restarts at revision 0: a reader holding a cursor from before sees the log go backwards.
    TerrainEditLog log;
    EditCursor c{ 50 };
    log.append(Rec(1));
    EditRead info;
    EXPECT_EQ(ReadAll(log, c, &info).size(), 0u);
    EXPECT_GT(info.lost, 0u);
    EXPECT_EQ(c.next, log.head().next); // reset to "from now on"
    log.append(Rec(1));
    EXPECT_EQ(ReadAll(log, c, &info).size(), 1u);
    EXPECT_EQ(info.lost, 0u);
}
#endif
