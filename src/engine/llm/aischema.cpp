#include "llm/aischema.h"
#include "llm/aivalidate_plan.h"
#include "llm/aigrammar.h"
#include <cstdio>
#include <algorithm>
#include <string>
#include <vector>

namespace {
// Short message for *err/*reason (callers that only branch on the bool pass nullptr).
void Fail(std::string* e, const std::string& text) { if (e) *e = text; }
// Trim of spaces/tabs at both ends (schema values and JSONL keys never need more).
std::string Trim(const std::string& s) {
    size_t b = 0, e = s.size();
    while (b < e && (s[b]==' '||s[b]=='\t')) ++b;
    while (e > b && (s[e-1]==' '||s[e-1]=='\t')) --e;
    return s.substr(b, e - b);
}
// Schema id: [a-z0-9_]+, so it can only name a file under resources/ai/schemas.
bool IdOk(const std::string& s) {
    if (s.empty()) return false;
    for (char c : s) if (!((c>='a'&&c<='z') || (c>='0'&&c<='9') || c=='_')) return false;
    return true;
}
// layout_hints_building_v1 (#4124): parse the plan-hints reply text; ctx unused (clamping is Ai_ClampPlanHints' job).
bool Ai_ValidatePlanHints(const AiJson& out, const AiJson& ctx, std::string* reason) {
    (void)ctx;
    if (out.kind != AiJson::Str) { Fail(reason, "not a string"); return false; }
    PlanHints h;
    std::string why;
    if (!Ai_ParsePlanText(out.s, &h, &why)) { Fail(reason, why.empty() ? "bad reply" : why); return false; }
    return true;
}
}  // namespace

// `key: value` lines (split at the first ':', value trimmed); blank lines and '#' comments ignored, CR stripped.
// All five keys required, each at most once; fallback's value is JSON text on one line.
bool AiSchema_Parse(const std::string& text, AiSchema* out, std::string* err) {
    if (err) err->clear();
    std::string id, grammar, validator, fallback, evalSet;
    bool hasId = false, hasGrammar = false, hasValidator = false, hasFallback = false, hasEval = false;
    size_t pos = 0;
    while (pos <= text.size()) {
        if (pos == text.size()) break;
        size_t nl = text.find('\n', pos);
        std::string line = nl == std::string::npos ? text.substr(pos) : text.substr(pos, nl - pos);
        pos = nl == std::string::npos ? text.size() : nl + 1;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        line = Trim(line);
        if (line.empty() || line[0] == '#') continue;
        size_t colon = line.find(':');
        if (colon == std::string::npos) { Fail(err, "bad line: " + line); return false; }
        std::string key = Trim(line.substr(0, colon));
        std::string value = Trim(line.substr(colon + 1));
        if (key != "id" && key != "grammar" && key != "validator" && key != "fallback" && key != "eval_set") {
            Fail(err, "unknown key " + key); return false;
        }
        if ((key == "id" && hasId) || (key == "grammar" && hasGrammar) || (key == "validator" && hasValidator) ||
            (key == "fallback" && hasFallback) || (key == "eval_set" && hasEval)) {
            Fail(err, "duplicate key " + key); return false;
        }
        if (key == "id") { id = value; hasId = true; }
        else if (key == "grammar") { grammar = value; hasGrammar = true; }
        else if (key == "validator") { validator = value; hasValidator = true; }
        else if (key == "fallback") { fallback = value; hasFallback = true; }
        else { evalSet = value; hasEval = true; }
    }
    if (!hasId) { Fail(err, "missing id"); return false; }
    if (!hasGrammar) { Fail(err, "missing grammar"); return false; }
    if (!hasValidator) { Fail(err, "missing validator"); return false; }
    if (!hasFallback) { Fail(err, "missing fallback"); return false; }
    if (!hasEval) { Fail(err, "missing eval_set"); return false; }
    if (out) { out->id = id; out->grammar = grammar; out->validator = validator; out->fallback = fallback; out->evalSet = evalSet; }
    return true;
}

// resources/ai/schemas/<id>.txt, relative to the working directory; the file's id must match the argument.
bool AiSchema_Load(const std::string& id, AiSchema* out, std::string* err) {
    if (err) err->clear();
    if (!IdOk(id)) { Fail(err, "bad id " + id); return false; }
    std::string path = "resources/ai/schemas/" + id + ".txt";
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) { Fail(err, "cannot open " + path); return false; }
    std::string text;
    char buf[4096];
    size_t got;
    while ((got = fread(buf, 1, sizeof(buf), f)) > 0) text.append(buf, got);
    fclose(f);
    if (!AiSchema_Parse(text, out, err)) return false;
    if (out && out->id != id) { Fail(err, "id mismatch: file says " + out->id + ", asked for " + id); return false; }
    return true;
}

bool AiSchema_Validate(const std::string& validatorId, const AiJson& output, const AiJson& ctx, std::string* reason) {
    if (validatorId == "trade_reply_v1") return Ai_ValidateTradeReply(output, ctx, reason);
    if (validatorId == "goal_lines_v1") return Ai_ValidateGoalLines(output, ctx, reason);
    if (validatorId == "layout_hints_building_v1") return Ai_ValidatePlanHints(output, ctx, reason);
    Fail(reason, "unknown validator " + validatorId);
    return false;
}

// The fallback must parse and pass the schema's validator with an empty object as ctx.
bool AiSchema_FallbackValid(const AiSchema& s, std::string* reason) {
    AiJson fb;
    std::string err;
    if (!AiJson_Parse(s.fallback, &fb, &err)) { Fail(reason, "json: " + err); return false; }
    AiJson ctx;
    ctx.kind = AiJson::Obj;
    return AiSchema_Validate(s.validator, fb, ctx, reason);
}

// One JSONL line {"ctx":{...},"out":<value>}: only ctx and out allowed, out required, ctx optional (an object).
bool AiSchema_CheckLine(const AiSchema& s, const std::string& line, std::string* reason) {
    AiJson j;
    std::string err;
    if (!AiJson_Parse(line, &j, &err)) { Fail(reason, "json: " + err); return false; }
    if (j.kind != AiJson::Obj) { Fail(reason, "line is not an object"); return false; }
    for (const std::string& k : j.keys)
        if (k != "ctx" && k != "out") { Fail(reason, "unknown key " + k); return false; }
    const AiJson* out = j.Get("out");
    if (!out) { Fail(reason, "missing out"); return false; }
    AiJson ctx;
    ctx.kind = AiJson::Obj;
    const AiJson* given = j.Get("ctx");
    if (given) {
        if (given->kind != AiJson::Obj) { Fail(reason, "ctx is not an object"); return false; }
        ctx = *given;
    }
    bool ok = AiSchema_Validate(s.validator, *out, ctx, reason);
    if (!ok) return false;
    if (s.grammar == "trade_reply_v1" && out->kind == AiJson::Str) {
        LlmGrammar g;
        std::string gerr;
        if (!AiGrammar_Compile(s, ctx, &g, &gerr)) { Fail(reason, "grammar: " + gerr); return false; }
        if (!Gram_Matches(g, out->s)) { Fail(reason, "grammar: no match"); return false; }
    }
    return true;
}

// Every line of text (one trailing CR stripped); blank lines count in n but are not reported. Returns the failing count.
int AiSchema_CheckText(const AiSchema& s, const std::string& text, std::string* report) {
    int n = 0, fails = 0;
    size_t pos = 0;
    while (pos <= text.size()) {
        if (pos == text.size()) break;
        size_t nl = text.find('\n', pos);
        std::string line = nl == std::string::npos ? text.substr(pos) : text.substr(pos, nl - pos);
        pos = nl == std::string::npos ? text.size() : nl + 1;
        ++n;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (Trim(line).empty()) continue;
        std::string reason;
        if (AiSchema_CheckLine(s, line, &reason)) {
            if (report) *report += std::to_string(n) + ": OK\n";
        } else {
            if (report) *report += std::to_string(n) + ": " + reason + "\n";
            ++fails;
        }
    }
    return fails;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "llm/aieval.h"

namespace {
// The five keys, all present: every rejection test removes or repeats one line of this.
const char* const kGoodText =
    "id: x\ngrammar: g\nvalidator: trade_reply_v1\nfallback: {}\neval_set: e\n";
// trade_reply_v1 with a sell entry for egg: 32 in stock, price band 99..134 copper.
const char* const kTradeCtx =
    R"({"ctx":{"items":[{"id":"egg","side":"sell","qty":32,"lo":99,"hi":134}]})";
}  // namespace

TEST(AiSchema, LoadKnownIds) {
    const char* const ids[] = {"trade_reply", "goal_lines"};
    for (const char* id : ids) {
        AiSchema s;
        std::string err;
        ASSERT_TRUE(AiSchema_Load(id, &s, &err)) << id << ": " << err;
        EXPECT_EQ(s.id, id);
        EXPECT_EQ(s.grammar, std::string(id) + "_v1");
        std::string why;
        EXPECT_TRUE(AiSchema_FallbackValid(s, &why)) << id << ": " << why;
    }
}

TEST(AiSchema, ParseRejectsBadKeyLines) {
    AiSchema s;
    std::string err;
    // missing key: drop eval_set
    EXPECT_FALSE(AiSchema_Parse("id: x\ngrammar: g\nvalidator: trade_reply_v1\nfallback: {}\n", &s, &err));
    EXPECT_FALSE(err.empty());
    // unknown key
    EXPECT_FALSE(AiSchema_Parse(std::string(kGoodText) + "colour: red\n", &s, &err));
    EXPECT_NE(err.find("unknown key"), std::string::npos) << err;
    // duplicated key
    EXPECT_FALSE(AiSchema_Parse(std::string(kGoodText) + "id: y\n", &s, &err));
    EXPECT_NE(err.find("duplicate key"), std::string::npos) << err;
}

TEST(AiSchema, LoadRejectsBadIds) {
    AiSchema s;
    std::string err;
    EXPECT_FALSE(AiSchema_Load("no_such", &s, &err));
    EXPECT_FALSE(err.empty());
    EXPECT_FALSE(AiSchema_Load("../x", &s, &err));   // the id may only name a file under resources/ai/schemas
    EXPECT_FALSE(err.empty());
}

TEST(AiSchema, CheckLineTradeReply) {
    AiSchema s;
    std::string err;
    ASSERT_TRUE(AiSchema_Load("trade_reply", &s, &err)) << err;
    std::string reason;
    const std::string good = std::string(kTradeCtx) + R"(,"out":"offer warm\nTwo eggs, one silver twenty.\nsell egg 2 120\n"})";
    EXPECT_TRUE(AiSchema_CheckLine(s, good, &reason)) << reason;
    // price 200 is over the entry's band (99..134 copper)
    const std::string over = std::string(kTradeCtx) + R"(,"out":"offer warm\nTwo eggs, one silver twenty.\nsell egg 2 200\n"})";
    EXPECT_FALSE(AiSchema_CheckLine(s, over, &reason));
    EXPECT_NE(reason.find("band"), std::string::npos) << reason;
    // not JSON at all: the reason says so before the validator runs
    EXPECT_FALSE(AiSchema_CheckLine(s, "not json", &reason));
    EXPECT_EQ(reason.compare(0, 5, "json:"), 0) << reason;
}

TEST(AiSchema, CheckLineGoalLines) {
    AiSchema s;
    std::string err;
    ASSERT_TRUE(AiSchema_Load("goal_lines", &s, &err)) << err;
    std::string reason;
    const std::string good = R"({"ctx":{"kinds":["expand"],"targets":["Dunpit"]},"out":"goal expand Dunpit 20 5"})";
    EXPECT_TRUE(AiSchema_CheckLine(s, good, &reason)) << reason;
    // "raid" is not in ctx.kinds, so the planner may not ask for it
    const std::string raid = R"({"ctx":{"kinds":["raid"],"targets":["Dunpit"]},"out":"goal expand Dunpit 20 5"})";
    EXPECT_FALSE(AiSchema_CheckLine(s, raid, &reason));
}

TEST(AiSchema, CheckTextCountsFailingLines) {
    AiSchema s;
    std::string err;
    ASSERT_TRUE(AiSchema_Load("trade_reply", &s, &err)) << err;
    const std::string good = std::string(kTradeCtx) + R"(,"out":"offer warm\nTwo eggs, one silver twenty.\nsell egg 2 120\n"})";
    const std::string text = good + "\n\n{}";   // line 1 valid, line 2 blank, line 3 an object with no out
    std::string report;
    EXPECT_EQ(AiSchema_CheckText(s, text, &report), 1);
    EXPECT_NE(report.find("1: OK"), std::string::npos) << report;
    EXPECT_NE(report.find("3: "), std::string::npos) << report;
}

TEST(AiSchema, TraderEvalFallbacksPass) {
    AiSchema s;
    std::string err;
    ASSERT_TRUE(AiSchema_Load("trade_reply", &s, &err)) << err;
    FILE* f = fopen("resources/ai/evals/trader-v1.fallback.jsonl", "rb");
    ASSERT_TRUE(f != nullptr);
    std::string text;
    char buf[4096];
    size_t got;
    while ((got = fread(buf, 1, sizeof(buf), f)) > 0) text.append(buf, got);
    fclose(f);
    std::string report;
    EXPECT_EQ(AiSchema_CheckText(s, text, &report), 0) << report;
    int oks = 0;
    size_t pos = 0;
    while (pos < report.size()) {
        size_t nl = report.find('\n', pos);
        std::string line = nl == std::string::npos ? report.substr(pos) : report.substr(pos, nl - pos);
        pos = nl == std::string::npos ? report.size() : nl + 1;
        if (line.size() >= 4 && line.compare(line.size() - 4, 4, ": OK") == 0) ++oks;
    }
    EXPECT_EQ(oks, 200);
}
TEST(AiSchema, LoadPlanHintsId) {
    AiSchema s;
    std::string err;
    ASSERT_TRUE(AiSchema_Load("layout_hints_building", &s, &err)) << err;
    EXPECT_EQ(s.id, "layout_hints_building");
    EXPECT_EQ(s.grammar, "layout_hints_building_v1");
    std::string why;
    EXPECT_TRUE(AiSchema_FallbackValid(s, &why)) << why;
}

// resources/ai/evals/plan-building-v1.jsonl: 40 plan-hints cases; every line must survive the eval loader,
// since the eval runner drops a case on the floor when the parse fails.
TEST(AiSchema, PlanEvalFileLinesParse) {
    FILE* f = fopen("resources/ai/evals/plan-building-v1.jsonl", "rb");
    ASSERT_TRUE(f != nullptr);
    std::string text;
    char buf[4096];
    size_t got;
    while ((got = fread(buf, 1, sizeof(buf), f)) > 0) text.append(buf, got);
    fclose(f);

    std::vector<std::string> lines;
    size_t pos = 0;
    while (pos <= text.size()) {
        if (pos == text.size()) break;
        size_t nl = text.find('\n', pos);
        std::string line = nl == std::string::npos ? text.substr(pos) : text.substr(pos, nl - pos);
        pos = nl == std::string::npos ? text.size() : nl + 1;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        lines.push_back(line);
    }
    ASSERT_EQ(lines.size(), 40u);

    std::vector<std::string> ids;
    std::string err;
    int n = 0;
    for (const std::string& line : lines) {
        ++n;
        AiJson j;
        ASSERT_TRUE(AiJson_Parse(line, &j, &err)) << n << ": " << err;
        ASSERT_EQ(j.kind, AiJson::Obj);
        const AiJson* id = j.Get("id");
        ASSERT_TRUE(id != nullptr && id->kind == AiJson::Str);
        ASSERT_FALSE(id->s.empty()) << n;
        ASSERT_TRUE(std::find(ids.begin(), ids.end(), id->s) == ids.end()) << n << ": " << id->s;
        ids.push_back(id->s);
        const AiJson* ctx = j.Get("ctx");
        ASSERT_TRUE(ctx != nullptr && ctx->kind == AiJson::Obj) << n;
        // the five vocabularies: each an array with at least one string element.
        const char* const lists[] = {"purposes", "sizes", "eras", "buildings", "slots"};
        for (const char* key : lists) {
            const AiJson* v = ctx->Get(key);
            ASSERT_TRUE(v != nullptr && v->kind == AiJson::Arr) << n << ": " << key;
            ASSERT_FALSE(v->arr.empty()) << n << ": " << key;
            for (const AiJson& e : v->arr) ASSERT_EQ(e.kind, AiJson::Str) << n << ": " << key;
        }
        const char* const nums[] = {"maxStoreys", "sizeBudget"};
        for (const char* key : nums) {
            const AiJson* v = ctx->Get(key);
            ASSERT_TRUE(v != nullptr && v->kind == AiJson::Num) << n << ": " << key;
            ASSERT_TRUE(v->IsInt()) << n << ": " << key;
            ASSERT_GT(v->n, 0) << n << ": " << key;
        }
        const AiJson* schema = j.Get("schema");
        ASSERT_TRUE(schema != nullptr && schema->kind == AiJson::Str) << n;
        EXPECT_EQ(schema->s, "layout_hints_building") << n;
        const AiJson* player = j.Get("player");
        ASSERT_TRUE(player != nullptr && player->kind == AiJson::Str);
        ASSERT_FALSE(player->s.empty()) << n;
        AiEvalCase c;
        EXPECT_TRUE(AiEval_ParseCase(line, &c, &err)) << n << ": " << err;
    }
    // the generation rules, at the ends of the file: i=1 -> 3 storeys/400, i=40 -> 2 storeys/300.
    AiEvalCase first, last;
    ASSERT_TRUE(AiEval_ParseCase(lines[0], &first, &err)) << err;
    ASSERT_TRUE(AiEval_ParseCase(lines[39], &last, &err)) << err;
    EXPECT_EQ(first.id, "p001");
    EXPECT_EQ(first.ctx.Get("maxStoreys")->n, 3);
    EXPECT_EQ(first.ctx.Get("sizeBudget")->n, 400);
    EXPECT_EQ(last.id, "p040");
    EXPECT_EQ(last.ctx.Get("maxStoreys")->n, 2);
    EXPECT_EQ(last.ctx.Get("sizeBudget")->n, 300);
}
#endif  // RAYLIBGAME_UNIT_TESTS
