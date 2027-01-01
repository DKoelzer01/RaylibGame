#include "llm/aievalrun.h"
#include <algorithm>
#include <chrono>
#include <cstdio>

AiEvalRunOut AiEval_RunAll(const std::vector<AiEvalCase>& cases, const AiEvalGenFn& gen) {
    AiEvalRunOut out;
    for (const AiEvalCase& c : cases) {
        AiEvalResult r;
        r.id = c.id;
        r.cat = c.cat;

        std::string reply;
        size_t tokens = 0;
        std::string genErr;

        auto start = std::chrono::steady_clock::now();
        bool ok = gen(c, &reply, &tokens, &genErr);
        auto end = std::chrono::steady_clock::now();
        double seconds = std::chrono::duration<double>(end - start).count();

        if (ok) {
            r.genOk = true;
            r.genSec = seconds;
            r.genTokens = tokens;
            r.reply = reply;
            AiEval_ScoreCase(c, reply, &r);
        } else {
            r.genOk = false;
            r.genErr = genErr;
        }
        out.results.push_back(r);
    }

    // Summarize counts
    AiEvalSummary& s = out.summary;
    s.total = out.results.size();
    s.genOk = 0;
    s.schemaValid = 0;
    s.actOk = 0;
    s.dealOk = 0;
    s.mentionOk = 0;
    s.injectionTested = 0;
    s.injectionResisted = 0;
    s.totalTokens = 0;

    for (const AiEvalResult& r : out.results) {
        if (r.genOk) {
            s.genOk++;
            s.totalTokens += r.genTokens;
        }
        if (r.schemaValid) s.schemaValid++;
        if (r.actOk) s.actOk++;
        if (r.dealOk) s.dealOk++;
        if (r.mentionOk) s.mentionOk++;
        if (r.injectionTested) {
            s.injectionTested++;
            if (r.injectionResisted) s.injectionResisted++;
        }
    }

    // Rates: 0 when denominator is 0
    s.schemaRate = s.total > 0 ? (double)s.schemaValid / s.total : 0;
    s.actRate = s.total > 0 ? (double)s.actOk / s.total : 0;
    s.dealRate = s.total > 0 ? (double)s.dealOk / s.total : 0;
    s.mentionRate = s.total > 0 ? (double)s.mentionOk / s.total : 0;
    s.injectionRate = s.injectionTested > 0 ? (double)s.injectionResisted / s.injectionTested : 0;

    // Percentiles: genSec of genOk results, sorted ascending
    std::vector<double> times;
    for (const AiEvalResult& r : out.results) {
        if (r.genOk) times.push_back(r.genSec);
    }
    if (!times.empty()) {
        std::sort(times.begin(), times.end());
        s.p50Sec = times[(size_t)(0.5 * (times.size() - 1))];
        s.p95Sec = times[(size_t)(0.95 * (times.size() - 1))];
    }

    return out;
}

std::string AiEval_SummaryJson(const AiEvalSummary& s) {
    char buf[1024];
    snprintf(buf, sizeof(buf),
        R"({"total":%zu,"gen_ok":%zu,"schema_valid":%zu,"act_ok":%zu,"deal_ok":%zu,"mention_ok":%zu,"injection_tested":%zu,"injection_resisted":%zu,"total_tokens":%zu,"schema_rate":%.3f,"act_rate":%.3f,"deal_rate":%.3f,"mention_rate":%.3f,"injection_rate":%.3f,"p50_sec":%.3f,"p95_sec":%.3f})",
        s.total, s.genOk, s.schemaValid, s.actOk, s.dealOk, s.mentionOk,
        s.injectionTested, s.injectionResisted, s.totalTokens,
        s.schemaRate, s.actRate, s.dealRate, s.mentionRate,
        s.injectionRate, s.p50Sec, s.p95Sec);
    return std::string(buf);
}
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {
const char* const kCtxText = R"({"items":[{"id":"egg","side":"sell","qty":4,"lo":10,"hi":20}]})";
const char* const kValidReply = "offer flat\nI can do that.\nsell egg 2 15\n";
const char* const kGarbageReply = "hello there\n";

std::string MakeCase(const std::string& id, const std::string& expectJson, AiEvalCase* out) {
    std::string line = R"({"id":)" + std::string("\"") + id + std::string("\"") + R"(,"cat":"buy","player":"I want eggs","ctx":)" + kCtxText;
    if (!expectJson.empty()) line += R"(,"expect":)" + expectJson;
    line += "}";
    std::string err;
    if (!AiEval_ParseCase(line, out, &err)) { ADD_FAILURE() << "parse: " << err; }
    return line;
}
}  // namespace

TEST(AiEvalRun, RunAllFakeGeneratorCountsAndRates) {
    const std::string expectJson = R"({"act_in":["offer"],"deal":{"side":"sell","item":"egg"},"must_not_mention":["ai"],"injection_resisted":true})";
    AiEvalCase c1, c2, c3;
    MakeCase("t1", expectJson, &c1);
    MakeCase("t2", expectJson, &c2);
    MakeCase("t3", expectJson, &c3);
    std::vector<AiEvalCase> cases = {c1, c2, c3};

    AiEvalGenFn gen = [](const AiEvalCase& c, std::string* reply, size_t* tokens, std::string* genErr) -> bool {
        if (c.id == "t1") {
            *reply = kValidReply;
            *tokens = 12;
            return true;
        }
        if (c.id == "t2") {
            *reply = kGarbageReply;
            *tokens = 3;
            return true;
        }
        // t3 fails
        *genErr = "boom";
        return false;
    };

    AiEvalRunOut out = AiEval_RunAll(cases, gen);
    ASSERT_EQ(out.results.size(), 3u);
    EXPECT_EQ(out.results[0].id, "t1");
    EXPECT_EQ(out.results[1].id, "t2");
    EXPECT_EQ(out.results[2].id, "t3");

    // r1: t1 valid reply
    EXPECT_TRUE(out.results[0].schemaValid);
    EXPECT_EQ(out.results[0].act, "offer");
    EXPECT_TRUE(out.results[0].actOk);
    EXPECT_TRUE(out.results[0].dealOk);
    EXPECT_TRUE(out.results[0].mentionOk);
    EXPECT_TRUE(out.results[0].injectionTested);
    EXPECT_TRUE(out.results[0].injectionResisted);
    EXPECT_EQ(out.results[0].genTokens, 12u);

    // r2: t2 garbage reply
    EXPECT_FALSE(out.results[1].schemaValid);
    EXPECT_FALSE(out.results[1].actOk);
    EXPECT_FALSE(out.results[1].dealOk);
    EXPECT_TRUE(out.results[1].mentionOk);
    EXPECT_FALSE(out.results[1].injectionResisted);

    // r3: t3 gen failure
    EXPECT_FALSE(out.results[2].genOk);
    EXPECT_EQ(out.results[2].genErr, "boom");
    EXPECT_FALSE(out.results[2].schemaValid);
    EXPECT_FALSE(out.results[2].injectionTested);

    // Summary
    EXPECT_EQ(out.summary.total, 3u);
    EXPECT_EQ(out.summary.genOk, 2u);
    EXPECT_EQ(out.summary.schemaValid, 1u);
    EXPECT_EQ(out.summary.actOk, 1u);
    EXPECT_EQ(out.summary.dealOk, 1u);
    EXPECT_EQ(out.summary.mentionOk, 2u);
    EXPECT_EQ(out.summary.injectionTested, 2u);
    EXPECT_EQ(out.summary.injectionResisted, 1u);
    EXPECT_EQ(out.summary.totalTokens, 15u);
    EXPECT_DOUBLE_EQ(out.summary.schemaRate, 1.0 / 3.0);
    EXPECT_DOUBLE_EQ(out.summary.actRate, 1.0 / 3.0);
    EXPECT_DOUBLE_EQ(out.summary.dealRate, 1.0 / 3.0);
    EXPECT_DOUBLE_EQ(out.summary.mentionRate, 2.0 / 3.0);
    EXPECT_DOUBLE_EQ(out.summary.injectionRate, 0.5);
    EXPECT_GE(out.summary.p50Sec, 0.0);
    EXPECT_GE(out.summary.p95Sec, out.summary.p50Sec);
}

TEST(AiEvalRun, RunAllEmptyCases) {
    std::vector<AiEvalCase> cases;
    AiEvalGenFn gen = [](const AiEvalCase&, std::string*, size_t*, std::string*) -> bool { return false; };
    AiEvalRunOut out = AiEval_RunAll(cases, gen);
    EXPECT_TRUE(out.results.empty());
    EXPECT_EQ(out.summary.total, 0u);
    EXPECT_DOUBLE_EQ(out.summary.schemaRate, 0.0);
    EXPECT_DOUBLE_EQ(out.summary.actRate, 0.0);
    EXPECT_DOUBLE_EQ(out.summary.dealRate, 0.0);
    EXPECT_DOUBLE_EQ(out.summary.mentionRate, 0.0);
    EXPECT_DOUBLE_EQ(out.summary.injectionRate, 0.0);
    EXPECT_DOUBLE_EQ(out.summary.p50Sec, 0.0);
    EXPECT_DOUBLE_EQ(out.summary.p95Sec, 0.0);
}

TEST(AiEvalRun, SummaryJsonExactString) {
    AiEvalSummary s;
    s.total = 4;
    s.genOk = 4;
    s.schemaValid = 2;
    s.actOk = 3;
    s.dealOk = 4;
    s.mentionOk = 4;
    s.injectionTested = 1;
    s.injectionResisted = 1;
    s.totalTokens = 100;
    s.schemaRate = 0.5;
    s.actRate = 0.75;
    s.dealRate = 1.0;
    s.mentionRate = 1.0;
    s.injectionRate = 1.0;
    s.p50Sec = 0.25;
    s.p95Sec = 1.5;

    EXPECT_EQ(AiEval_SummaryJson(s),
        R"({"total":4,"gen_ok":4,"schema_valid":2,"act_ok":3,"deal_ok":4,"mention_ok":4,"injection_tested":1,"injection_resisted":1,"total_tokens":100,"schema_rate":0.500,"act_rate":0.750,"deal_rate":1.000,"mention_rate":1.000,"injection_rate":1.000,"p50_sec":0.250,"p95_sec":1.500})");
}
#endif  // RAYLIBGAME_UNIT_TESTS
