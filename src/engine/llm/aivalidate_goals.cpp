#include "llm/aischema.h"
#include <cstdlib>

namespace {
// Short reason for *reason (it may be null: callers that only branch on the bool pass nullptr).
void Fail(std::string* reason, const std::string& text) { if (reason) *reason = text; }
bool AllDigits(const std::string& s) {
    if (s.empty()) return false;
    for (char c : s) if (c < '0' || c > '9') return false;
    return true;
}
bool InStrArray(const AiJson& arr, const std::string& value) {
    if (arr.kind != AiJson::Arr) return false;
    for (const AiJson& v : arr.arr) if (v.kind == AiJson::Str && v.s == value) return true;
    return false;
}
int CurrentWeight(const AiJson& ctx, const std::string& kind, const std::string& target) {
    const AiJson* cur = ctx.Get("current");
    if (!cur || cur->kind != AiJson::Arr) return 0;
    for (const AiJson& e : cur->arr) {
        if (e.kind != AiJson::Obj) continue;
        const AiJson* k = e.Get("kind");
        const AiJson* t = e.Get("target");
        const AiJson* w = e.Get("weight");
        if (k && t && w && k->kind == AiJson::Str && t->kind == AiJson::Str &&
            k->s == kind && t->s == target && w->IsInt()) return static_cast<int>(w->n);
    }
    return 0;
}
bool SayOk(const std::string& text) {
    if (text.empty() || text.size() > 120) return false;
    for (unsigned char c : text) if (c < 0x20) return false;
    return true;
}
}  // namespace

bool Ai_ValidateGoalLines(const AiJson& out, const AiJson& ctx, std::string* reason) {
    if (out.kind != AiJson::Str) { Fail(reason, "not a string"); return false; }
    const AiJson none;  // a missing ctx list is an empty one: nothing allowed
    const AiJson* kindsP = ctx.Get("kinds");
    const AiJson* targetsP = ctx.Get("targets");
    const AiJson* kinds = kindsP ? kindsP : &none;
    const AiJson* targets = targetsP ? targetsP : &none;
    std::vector<std::string> seen;  // "kind target" of the goal lines so far
    int goalCount = 0, changedCount = 0, sayCount = 0;
    size_t pos = 0;
    while (pos <= out.s.size()) {
        if (pos == out.s.size()) break;
        size_t nl = out.s.find('\n', pos);
        std::string line = nl == std::string::npos ? out.s.substr(pos) : out.s.substr(pos, nl - pos);
        pos = nl == std::string::npos ? out.s.size() : nl + 1;
        if (line.empty()) continue;
        if (line.rfind("goal ", 0) == 0) {
            std::vector<std::string> t;
            size_t i = 0;
            while (i < line.size()) {
                size_t sp = line.find(' ', i);
                std::string tok = sp == std::string::npos ? line.substr(i) : line.substr(i, sp - i);
                t.push_back(tok);
                if (sp == std::string::npos) break;
                i = sp + 1;
            }
            if (t.size() != 5) { Fail(reason, "bad line: " + line.substr(0, 20)); return false; }
            if (goalCount >= 3) { Fail(reason, "too many goals"); return false; }
            if (!InStrArray(*kinds, t[1])) { Fail(reason, "kind not allowed: " + t[1]); return false; }
            if (!InStrArray(*targets, t[2])) { Fail(reason, "target not found: " + t[2]); return false; }
            if (!AllDigits(t[3]) || !AllDigits(t[4])) { Fail(reason, "bad line: " + line.substr(0, 20)); return false; }
            int weight = std::atoi(t[3].c_str());
            int days = std::atoi(t[4].c_str());
            if (weight < 0 || weight > 100) { Fail(reason, "bad line: " + line.substr(0, 20)); return false; }
            if (days < 1 || days > 3650) { Fail(reason, "bad line: " + line.substr(0, 20)); return false; }
            const std::string key = t[1] + " " + t[2];
            for (const std::string& s : seen) if (s == key) { Fail(reason, "duplicate goal"); return false; }
            seen.push_back(key);
            int change = std::abs(weight - CurrentWeight(ctx, t[1], t[2]));
            if (change > 30) { Fail(reason, "weight change over 30"); return false; }
            if (change != 0) ++changedCount;
            ++goalCount;
        } else if (line.rfind("say ", 0) == 0) {
            if (sayCount >= 1) { Fail(reason, "duplicate say"); return false; }
            std::string text = line.substr(4);
            if (!SayOk(text)) { Fail(reason, "bad line: " + line.substr(0, 20)); return false; }
            ++sayCount;
        } else {
            Fail(reason, "bad line: " + line.substr(0, 20));
            return false;
        }
    }
    if (changedCount > 2) { Fail(reason, "more than 2 goals changed"); return false; }
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
// The ctx the goal-lines prompt always sends: the kinds and targets the player may name, and the goals already set
// (weight 40 on expand Dunpit, so a new line for it may only move the weight by up to 30 points).
const char kCtx[] = R"({"kinds":["stock_food","expand","avenge"],"targets":["Saltford","Dunpit","grain"],)"
                    R"("current":[{"kind":"expand","target":"Dunpit","weight":40}]})";
// Runs the validator on `text` as the model's string output; *why gets the short reason when it fails. Named RunCtx
// because a free `Run` would hide testing::Test::Run() inside the test bodies.
bool RunCtx(const std::string& text, std::string* why) {
    AiJson out;
    out.kind = AiJson::Str;
    out.s = text;
    AiJson ctx;
    std::string err;
    if (!AiJson_Parse(kCtx, &ctx, &err)) return false;  // the ctx is fixed by the test, so it must always parse
    return Ai_ValidateGoalLines(out, ctx, why);
}
}  // namespace

TEST(AiGoalLines, EmptyText) {
    std::string why;
    EXPECT_TRUE(RunCtx("", &why));
}

TEST(AiGoalLines, GoalsAndSay) {
    std::string why;
    // Two goals plus one speech line: Dunpit is named again with a weight within 30 of the current 40.
    EXPECT_TRUE(RunCtx("goal stock_food grain 30 10\ngoal expand Dunpit 60 5\nsay Hold the line.", &why)) << why;
}

TEST(AiGoalLines, KindNotAllowed) {
    std::string why;
    EXPECT_FALSE(RunCtx("goal conquer Dunpit 30 10", &why));
    EXPECT_NE(why.find("kind"), std::string::npos) << why;
}

TEST(AiGoalLines, TargetNotListed) {
    std::string why;
    EXPECT_FALSE(RunCtx("goal expand Atlantis 30 10", &why));
    EXPECT_NE(why.find("target"), std::string::npos) << why;
}

TEST(AiGoalLines, TooManyGoals) {
    std::string why;
    EXPECT_FALSE(RunCtx("goal stock_food grain 30 10\ngoal expand Dunpit 40 10\ngoal avenge Saltford 10 10\n"
                        "goal avenge Dunpit 10 10", &why));
}

TEST(AiGoalLines, WeightOver100) {
    std::string why;
    EXPECT_FALSE(RunCtx("goal stock_food grain 101 10", &why));
}

TEST(AiGoalLines, WeightChangeOver30) {
    std::string why;
    // expand Dunpit already sits at weight 40: 71 is a change of 31, too far. 70 is exactly 30 and allowed, and it is
    // 70 is a change of exactly 30.
    EXPECT_FALSE(RunCtx("goal expand Dunpit 71 5", &why));
    EXPECT_TRUE(RunCtx("goal expand Dunpit 70 5", &why)) << why;
}

TEST(AiGoalLines, TooManyChangedGoals) {
    std::string why;
    // Three goals differ from what the player set, which the prompt caps at two.
    EXPECT_FALSE(RunCtx("goal stock_food grain 10 10\ngoal avenge Saltford 10 10\ngoal avenge Dunpit 10 10", &why));
}

TEST(AiGoalLines, TwoSayLines) {
    std::string why;
    EXPECT_FALSE(RunCtx("say Hold the line.\nsay And stand.", &why));
}

TEST(AiGoalLines, SayTooLong) {
    std::string why;
    EXPECT_FALSE(RunCtx("say " + std::string(121, 'a'), &why));  // the budget is 120 bytes of speech
}

TEST(AiGoalLines, SameGoalTwice) {
    std::string why;
    EXPECT_FALSE(RunCtx("goal stock_food grain 30 10\ngoal stock_food grain 30 10", &why));
    EXPECT_NE(why.find("duplicate"), std::string::npos) << why;
}

TEST(AiGoalLines, NotAGoalLine) {
    std::string why;
    EXPECT_FALSE(RunCtx("hello", &why));
}

TEST(AiGoalLines, DaysZero) {
    std::string why;
    EXPECT_FALSE(RunCtx("goal stock_food grain 30 0", &why));
}
#endif
