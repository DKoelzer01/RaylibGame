#include "ptstall.h"

#include <vector>

std::string PtStall_Check(const std::vector<PtTurn>& h) {
    const size_t n = h.size();
    // Rule 1: died - the newest turn ended in death.
    if (n >= 1 && h[n - 1].died) return "died";
    // Rule 2: bad_reply - the newest three replies were unparseable.
    if (n >= 3 && !h[n - 1].parsed && !h[n - 2].parsed && !h[n - 3].parsed) return "bad_reply";
    // Rule 3: repeat_fail - three straight turns failed with the same verb and the same non-empty code.
    if (n >= 3 && !h[n - 1].ok && !h[n - 2].ok && !h[n - 3].ok && h[n - 1].verb == h[n - 2].verb &&
        h[n - 2].verb == h[n - 3].verb && !h[n - 1].code.empty() && h[n - 1].code == h[n - 2].code &&
        h[n - 2].code == h[n - 3].code) return "repeat_fail";
    // Rule 4: loop - the last eight turns share one inventory, and verb and code cycle with period 2 or 4.
    if (n >= 8) {
        bool invSame = true;
        for (size_t i = n - 8; i < n; ++i) {
            if (h[i].invKey != h[n - 8].invKey) { invSame = false; break; }
        }
        // Only two periods to check, so p is listed instead of stepped.
        for (size_t p : {size_t(2), size_t(4)}) {
            bool pat = true;
            for (size_t i = n - 8 + p; i < n; ++i) {
                if (h[i].verb != h[i - p].verb || h[i].code != h[i - p].code) { pat = false; break; }
            }
            if (pat && invSame) return "loop";
        }
    }
    // Rule 5: idle - the last ten turns kept the same inventory and the same position.
    if (n >= 10) {
        bool idle = true;
        for (size_t i = n - 10; i < n; ++i) {
            if (h[i].invKey != h[n - 10].invKey || h[i].posKeyX != h[n - 10].posKeyX ||
                h[i].posKeyZ != h[n - 10].posKeyZ) { idle = false; break; }
        }
        if (idle) return "idle";
    }
    // Rule 6: no_progress - tasksDone and taskProgress unchanged for 40 turns, or for 20 game minutes
    // (1,200 s) measured from the turn where they last changed (the first turn of the unchanged run).
    if (n >= 1) {
        size_t start = n - 1;
        while (start > 0 && h[start - 1].tasksDone == h[n - 1].tasksDone &&
               h[start - 1].taskProgress == h[n - 1].taskProgress) --start;
        if (n - start >= 40 || h[n - 1].gameSeconds - h[start].gameSeconds >= 1200.0) return "no_progress";
    }
    return "";
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

namespace {
// n turns, turn i ending at i*stepS seconds; only the fields the stall rules read differ.
std::vector<PtTurn> PtHist(int n, double stepS = 60.0) {
    std::vector<PtTurn> h;
    for (int i = 0; i < n; ++i) {
        PtTurn t;
        t.turn = i;
        t.gameSeconds = i * stepS;
        t.tasksDone = i / 5;
        t.taskProgress = i;
        h.push_back(t);
    }
    return h;
}
} // namespace

TEST(PtStall, Died) {
    std::vector<PtTurn> h = PtHist(3);
    h[2].died = true;
    EXPECT_EQ(std::string("died"), PtStall_Check(h));
}

TEST(PtStall, DiedNeedsOneTurn) {
    std::vector<PtTurn> h = PtHist(0);
    EXPECT_EQ(std::string(""), PtStall_Check(h));
}

TEST(PtStall, BadReply) {
    std::vector<PtTurn> h = PtHist(3);
    h[0].parsed = false; h[1].parsed = false; h[2].parsed = false;
    EXPECT_EQ(std::string("bad_reply"), PtStall_Check(h));
}

TEST(PtStall, BadReplyNeedsThree) {
    std::vector<PtTurn> h = PtHist(2);
    h[0].parsed = false; h[1].parsed = false;
    EXPECT_EQ(std::string(""), PtStall_Check(h));
}

TEST(PtStall, RepeatFail) {
    std::vector<PtTurn> h = PtHist(3);
    for (int i = 0; i < 3; ++i) { h[i].verb = "craft"; h[i].code = "unknown_item"; h[i].ok = false; }
    EXPECT_EQ(std::string("repeat_fail"), PtStall_Check(h));
}

TEST(PtStall, RepeatFailNeedsThree) {
    std::vector<PtTurn> h = PtHist(2);
    for (int i = 0; i < 2; ++i) { h[i].verb = "craft"; h[i].code = "missing"; h[i].ok = false; }
    EXPECT_EQ(std::string(""), PtStall_Check(h));
}

TEST(PtStall, Loop) {
    std::vector<PtTurn> h = PtHist(8);
    for (int i = 0; i < 8; ++i) {
        h[i].verb = (i % 2 ? "mine" : "gather");
        h[i].ok = true;
        h[i].invKey = "invA";
    }
    EXPECT_EQ(std::string("loop"), PtStall_Check(h));
}

TEST(PtStall, LoopPattern4) {
    std::vector<PtTurn> h = PtHist(8);
    const char* verbs[] = {"wait", "gather", "mine", "craft"};
    for (int i = 0; i < 8; ++i) {
        h[i].verb = verbs[i % 4];
        h[i].ok = true;
        h[i].invKey = "invB";
    }
    EXPECT_EQ(std::string("loop"), PtStall_Check(h));
}

TEST(PtStall, LoopNeedsEight) {
    std::vector<PtTurn> h = PtHist(7);
    for (int i = 0; i < 7; ++i) {
        h[i].verb = (i % 2 ? "mine" : "gather");
        h[i].ok = true;
        h[i].invKey = "invA";
    }
    EXPECT_EQ(std::string(""), PtStall_Check(h));
}

TEST(PtStall, Idle) {
    std::vector<PtTurn> h = PtHist(10);
    const char* verbs[] = {"wait", "gather", "mine"};
    for (int i = 0; i < 10; ++i) {
        h[i].verb = verbs[i % 3];
        h[i].ok = true;
        h[i].invKey = "invC";
        h[i].posKeyX = 5;
        h[i].posKeyZ = 7;
    }
    EXPECT_EQ(std::string("idle"), PtStall_Check(h));
}

TEST(PtStall, IdleNeedsTen) {
    std::vector<PtTurn> h = PtHist(9);
    const char* verbs[] = {"wait", "gather", "mine"};
    for (int i = 0; i < 9; ++i) {
        h[i].verb = verbs[i % 3];
        h[i].ok = true;
        h[i].invKey = "invC";
        h[i].posKeyX = 5;
        h[i].posKeyZ = 7;
    }
    EXPECT_EQ(std::string(""), PtStall_Check(h));
}

TEST(PtStall, NoProgress) {
    std::vector<PtTurn> h;
    for (int i = 0; i < 40; ++i) {
        PtTurn t;
        t.turn = i;
        t.gameSeconds = i * 10.0;
        t.tasksDone = 2;
        t.taskProgress = 5;
        t.invKey = "inv" + std::to_string(i);  // a distinct inventory line, so rule 4 cannot fire
        h.push_back(t);
    }
    EXPECT_EQ(std::string("no_progress"), PtStall_Check(h));
}

TEST(PtStall, NoProgressWindow) {
    std::vector<PtTurn> h;
    for (int i = 0; i < 40; ++i) {
        PtTurn t;
        t.turn = i;
        t.gameSeconds = i * 100.0;
        t.tasksDone = (i < 20 ? 0 : 2);
        t.taskProgress = (i < 20 ? i : 5);
        t.invKey = "inv" + std::to_string(i);  // a distinct inventory line, so rule 4 cannot fire
        h.push_back(t);
    }
    EXPECT_EQ(std::string("no_progress"), PtStall_Check(h));
}

TEST(PtStall, NoProgressNeedsForty) {
    std::vector<PtTurn> h;
    for (int i = 0; i < 39; ++i) {
        PtTurn t;
        t.turn = i;
        t.gameSeconds = i * 10.0;
        t.tasksDone = 2;
        t.taskProgress = 5;
        t.invKey = "inv" + std::to_string(i);  // a distinct inventory line, so rule 4 cannot fire
        t.posKeyX = i;                          // and so rule 5 cannot fire
        h.push_back(t);
    }
    EXPECT_EQ(std::string(""), PtStall_Check(h));
}

TEST(PtStall, NoProgressEarlyTurns) {
    std::vector<PtTurn> h;
    for (int i = 0; i < 2; ++i) {
        PtTurn t;
        t.turn = i;
        t.gameSeconds = i * 30.0;
        t.tasksDone = 0;
        t.taskProgress = 0;
        t.invKey = "a" + std::to_string(i);
        t.posKeyX = i;
        h.push_back(t);
    }
    EXPECT_EQ(std::string(""), PtStall_Check(h));
}

TEST(PtStall, NoProgressLongGap) {
    std::vector<PtTurn> h;
    for (int i = 0; i < 39; ++i) {
        PtTurn t;
        t.turn = i;
        t.gameSeconds = i * 2000.0;
        t.tasksDone = 2;
        t.taskProgress = 5;
        t.invKey = "inv" + std::to_string(i);
        t.posKeyX = i;
        h.push_back(t);
    }
    EXPECT_EQ(std::string("no_progress"), PtStall_Check(h));
}

TEST(PtStall, CleanFiftyTurns) {
    std::vector<PtTurn> h = PtHist(50);
    const char* verbs[] = {"wait", "gather", "mine"};
    for (int i = 0; i < 50; ++i) {
        h[i].verb = verbs[i % 3];
        h[i].ok = true;
        h[i].invKey = "inv" + std::to_string(i / 10);
        h[i].posKeyX = (i / 5) * 4;
        h[i].tasksDone = i / 10;
    }
    EXPECT_EQ(std::string(""), PtStall_Check(h));
}
#endif // RAYLIBGAME_UNIT_TESTS
