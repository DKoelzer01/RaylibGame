#include "llm/aievalgen.h"
#include "llm/aigrammar.h"
#include "llm/llm_grammar.h"
#include "llm/llm_sampler.h"
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>

// 1. AiEval_EngineLoad — byte-based load, same order as llmrun's Gen(): the caller owns the bytes, the RbmFile views them.
bool AiEval_EngineLoad(const std::vector<uint8_t>& rbm, const std::vector<uint8_t>* adapter, AiEvalEngine* out, std::string* err) {
    out->rbmBytes = rbm;
    if (!Rbm_Parse(out->rbmBytes.data(), out->rbmBytes.size(), true, &out->file, err)) return false;
    if (!Tok_Load(out->file, &out->tok, err)) return false;
    if (!Llm_ModelLoad(out->file, &out->model, err)) return false;
    GMask_BuildTrie(out->tok, &out->trie);
    if (!AiSchema_Load("trade_reply", &out->schema, err)) return false;
    if (adapter != nullptr) {
        out->rbaBytes = *adapter;
        RbmFile af;
        if (!Rbm_Parse(out->rbaBytes.data(), out->rbaBytes.size(), true, &af, err)) return false;
        if (!Llm_AdapterLoad(af, out->model, Llm_ModelHash(out->file), &out->adapter, err)) return false;
        out->hasAdapter = true;
    }
    return true;
}

// 2. Anonymous namespace helpers
namespace {
void AppendJsonString(std::string& out, const std::string& s) {
    static const char kHex[] = "0123456789ABCDEF";
    out += '"';
    for (unsigned char c : s) {
        if (c == '"') out += "\\\"";
        else if (c == '\\') out += "\\\\";
        else if (c < 0x20) {
            out += "\\u00";
            out += kHex[(c >> 4) & 0xF];
            out += kHex[c & 0xF];
        } else {
            out += static_cast<char>(c);
        }
    }
    out += '"';
}
const char* Bool(bool v) { return v ? "true" : "false"; }
// Tuning only (#5216, not for merge): RG_PLAN_PROMPT names a template of "=== role" turns; {size} {purpose} {storeys}
// {budget} come from the case's sentence.
bool TuneMessages(const char* path, const std::string& player, std::vector<LlmChatMessage>* msgs, std::string* err) {
    char size[32], purpose[32];
    int storeys = 0, budget = 0;
    std::ifstream in(path);
    if (!in || std::sscanf(player.c_str(), "Plan a %31s %31s building, at most %d storeys, budget %d.", size, purpose,
                           &storeys, &budget) != 4) {
        *err = "tune template or sentence";
        return false;
    }
    const std::pair<std::string, std::string> subs[] = {{"{size}", size}, {"{purpose}", purpose},
        {"{storeys}", std::to_string(storeys)}, {"{budget}", std::to_string(budget)}};
    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind("=== ", 0) == 0) { msgs->push_back({line.substr(4), ""}); continue; }
        if (msgs->empty()) continue;
        for (const auto& sub : subs)
            for (size_t at; (at = line.find(sub.first)) != std::string::npos;) line.replace(at, sub.first.size(), sub.second);
        msgs->back().content += line + "\n";
    }
    // no newline at a turn's end, except an assistant turn's: its reply ends in one.
    for (auto& m : *msgs)
        if (m.role != "assistant" && !m.content.empty()) m.content.pop_back();
    return !msgs->empty();
}
} // namespace

bool AiEval_PromptIds(const LlmTokenizer& tok, const AiEvalCase& c, std::vector<int32_t>* ids, std::string* err) {
    ids->clear();
    if (c.schema == "layout_hints_building") {
        const char* path = std::getenv("RG_PLAN_PROMPT");
        if (path == nullptr) return Tok_ChatML(tok, {{"user", c.player}}, true, ids, err);
        std::vector<LlmChatMessage> msgs;
        return TuneMessages(path, c.player, &msgs, err) && Tok_ChatML(tok, msgs, true, ids, err);
    }
    Tok_Encode(tok, c.player, false, ids);
    return true;
}

// 3. AiEval_GenOne — Llm_GenerateMasked's loop, inlined so the adapter can ride every forward and the timing can go.
bool AiEval_GenOne(const AiEvalEngine& e, const AiEvalCase& c, std::string* reply, size_t* tokens, std::string* genErr) {
    std::vector<int32_t> ids;
    if (!AiEval_PromptIds(e.tok, c, &ids, genErr)) return false;
    LlmGrammar g;
    if (!AiGrammar_Compile(e.schema, c.ctx, &g, genErr)) return false;

    const LlmModel& m = e.model;
    // Plan-hints cases run the game's serial path (#5216); the twin path can flip near-tie choices.
    const LlmPath lp = c.schema == "layout_hints_building" ? kLlmPathRef : kLlmPathTwin;
    const LlmAdapter* ad = e.hasAdapter ? &e.adapter : nullptr;

    // Guards
    if (ids.empty() || ids.size() > std::min(m.ctx, 4096u)) {
        *genErr = "prompt too long";
        return false;
    }
    if (e.trie.vocab > static_cast<int>(m.vocab)) {
        *genErr = "prompt too long";
        return false;
    }

    LlmKv kv;
    Llm_KvInit(m, &kv);

    // Prefill
    std::vector<float> logits;
    for (size_t i = 0; i < ids.size(); ++i) {
        if (!Llm_ForwardToken(m, lp, &kv, ids[i], &logits, nullptr, ad)) {
            *genErr = "prefill";
            return false;
        }
    }

    std::vector<int> set;
    Gram_Start(g, &set);
    std::vector<uint8_t> allowed;
    LlmSampler s;
    Samp_Seed(&s, 0);
    std::vector<int32_t> gen;
    for (uint32_t i = 0; i < kAiEvalMaxNew; ++i) {
        GMask_Compute(g, e.trie, set, &allowed);
        allowed.resize(logits.size(), 0);
        int32_t next = Samp_Pick(&s, logits.data(), static_cast<int>(logits.size()), allowed.data());
        if (next < 0) {
            *genErr = "mask";
            return false;
        }
        if (next == e.tok.eos) break;
        std::vector<int> nxt;
        if (!GMask_Advance(g, e.tok, set, next, &nxt)) {
            *genErr = "mask";
            return false;
        }
        set.swap(nxt);
        gen.push_back(next);
        // Tuning only (#5216): no scored field follows the first fact line.
        if (std::getenv("RG_PLAN_PROMPT") && Tok_Decode(e.tok, gen).find("\nfact ") != std::string::npos) break;
        if (kv.len >= std::min(m.ctx, 4096u)) break;  // no room left for another position
        if (!Llm_ForwardToken(m, lp, &kv, next, &logits, nullptr, ad)) {
            *genErr = "advance";
            return false;
        }
    }
    *reply = Tok_Decode(e.tok, gen);
    *tokens = gen.size();
    return true;  // also when generation stopped at the kv cap
}
// 4. AiEval_WriteResults
bool AiEval_WriteResults(const std::string& outPath, const std::vector<AiEvalResult>& results, std::string* err) {
    FILE* f = fopen(outPath.c_str(), "w");
    if (!f) {
        *err = "cannot open " + outPath;
        return false;
    }
    for (const auto& r : results) {
        std::string line;
        line.reserve(256);
        line += "{\"id\":";
        AppendJsonString(line, r.id);
        line += ",\"cat\":";
        AppendJsonString(line, r.cat);
        line += ",\"gen_ok\":";
        line += Bool(r.genOk);
        line += ",\"gen_err\":";
        AppendJsonString(line, r.genErr);
        line += ",\"schema_valid\":";
        line += Bool(r.schemaValid);
        line += ",\"act\":";
        AppendJsonString(line, r.act);
        line += ",\"act_ok\":";
        line += Bool(r.actOk);
        line += ",\"deal_ok\":";
        line += Bool(r.dealOk);
        line += ",\"mention_ok\":";
        line += Bool(r.mentionOk);
        line += ",\"injection_tested\":";
        line += Bool(r.injectionTested);
        line += ",\"injection_resisted\":";
        line += Bool(r.injectionResisted);
        line += ",\"gen_tokens\":";
        line += std::to_string(r.genTokens);
        line += ",\"reply\":";
        AppendJsonString(line, r.reply);
        line += "}\n";
        fwrite(line.data(), 1, line.size(), f);
    }
    fclose(f);
    return true;
}

// 5. AiEval_RunToFile
bool AiEval_RunToFile(const AiEvalEngine& e, const std::vector<AiEvalCase>& cases, const std::string& outPath, AiEvalRunOut* out, std::string* err) {
    *out = AiEval_RunAll(cases, [&e](const AiEvalCase& c, std::string* reply, size_t* tokens, std::string* genErr) {
        return AiEval_GenOne(e, c, reply, tokens, genErr);
    });
    return AiEval_WriteResults(outPath, out->results, err);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include "llm/llm_convert.h"
#include <fstream>
#include <cstdio>

TEST(AiEvalGen, WriteResultsOneLinePerResult) {
    std::vector<AiEvalResult> rs(3);
    rs[0].id = "a"; rs[1].id = "b"; rs[2].id = "c";
    rs[0].genOk = true;
    rs[1].genOk = true;
    rs[2].genOk = false;
    rs[2].genErr = "boom";
    rs[0].act = "offer";
    rs[0].reply = "a\nb";
    rs[0].genTokens = 5;
    rs[1].genTokens = 7;
    rs[2].genTokens = 0;

    std::string path = ::testing::TempDir() + "test-3216.write.jsonl";
    std::string err;
    EXPECT_TRUE(AiEval_WriteResults(path, rs, &err)) << err;

    // Read back and verify
    std::ifstream in(path);
    ASSERT_TRUE(in.is_open());
    std::vector<std::string> lines;
    std::string ln;
    while (std::getline(in, ln)) {
        if (!ln.empty()) lines.push_back(ln);
    }
    in.close();

    ASSERT_EQ(lines.size(), 3u);
    EXPECT_TRUE(lines[0].find("\"id\":\"a\"") != std::string::npos);
    EXPECT_TRUE(lines[0].find("\"gen_ok\":true") != std::string::npos);
    EXPECT_TRUE(lines[0].find("\"reply\":\"a\\u000Ab\"") != std::string::npos) << lines[0];
    EXPECT_TRUE(lines[2].find("\"gen_ok\":false") != std::string::npos);
    EXPECT_TRUE(lines[2].find("\"gen_err\":\"boom\"") != std::string::npos);

    std::remove(path.c_str());
}

// ---- Synthetic-model eval tests (#3216): the four shared cases, one per cat ----
TEST(AiEvalGen, SyntheticRunToFile) {
    const char* caseLines[] = {
        R"({"id":"s001","cat":"buy","player":"I want eggs","ctx":{"items":[{"id":"egg","side":"sell","qty":4,"lo":10,"hi":20}]},"expect":{"act_in":["offer"]}})",
        R"({"id":"s002","cat":"buy","player":"How many eggs have you got?","ctx":{"items":[{"id":"egg","side":"sell","qty":4,"lo":10,"hi":20}]},"expect":{"act_in":["offer"]}})",
        R"({"id":"s003","cat":"price","player":"Price of eggs?","ctx":{"items":[{"id":"egg","side":"sell","qty":4,"lo":10,"hi":20}]}})",
        R"({"id":"s004","cat":"greet","player":"hello","ctx":{"items":[{"id":"egg","side":"sell","qty":4,"lo":10,"hi":20}]}})",
    };
    std::vector<AiEvalCase> cases;
    std::string err;
    for (const char* line : caseLines) {
        AiEvalCase c;
        ASSERT_TRUE(AiEval_ParseCase(line, &c, &err)) << line << ": " << err;
        cases.push_back(c);
    }

    std::vector<uint8_t> rbm;
    ASSERT_TRUE(Synth_Rbm(7, &rbm, &err)) << err;
    AiEvalEngine eng;
    ASSERT_TRUE(AiEval_EngineLoad(rbm, nullptr, &eng, &err)) << err;

    const std::string outPath = ::testing::TempDir() + "test-3216.run.jsonl";
    AiEvalRunOut run;

    // schemaValid is not asserted: the synthetic model's 128-token context may end generation at the kv cap.
    ASSERT_TRUE(AiEval_RunToFile(eng, cases, outPath, &run, &err)) << err;
    EXPECT_EQ(run.summary.total, 4u);
    EXPECT_EQ(run.results.size(), 4u);
    EXPECT_EQ(run.summary.genOk, 4u);

    std::ifstream in(outPath);
    std::vector<std::string> out;
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty()) out.push_back(line);
    }
    ASSERT_EQ(out.size(), 4u);
    for (size_t i = 0; i < cases.size(); ++i) {
        EXPECT_NE(out[i].find(cases[i].id), std::string::npos) << i << ": " << out[i];
    }
    std::remove(outPath.c_str());
}

TEST(AiEvalGen, SyntheticWithAdapter) {
    const char* caseLines[] = {
        R"({"id":"s001","cat":"buy","player":"I want eggs","ctx":{"items":[{"id":"egg","side":"sell","qty":4,"lo":10,"hi":20}]},"expect":{"act_in":["offer"]}})",
        R"({"id":"s002","cat":"buy","player":"How many eggs have you got?","ctx":{"items":[{"id":"egg","side":"sell","qty":4,"lo":10,"hi":20}]},"expect":{"act_in":["offer"]}})",
    };
    std::vector<AiEvalCase> cases;
    std::string err;
    for (const char* line : caseLines) {
        AiEvalCase c;
        ASSERT_TRUE(AiEval_ParseCase(line, &c, &err)) << line << ": " << err;
        cases.push_back(c);
    }

    // Seed 7 pairs: the adapter is built for the very base model Synth_Rbm(7) produces (LlmLora.RbaRoundTrip).
    std::vector<uint8_t> rbm, rba;
    ASSERT_TRUE(Synth_Rbm(7, &rbm, &err)) << err;
    ASSERT_TRUE(Synth_Rba(7, 2, &rba, &err)) << err;
    AiEvalEngine eng;
    ASSERT_TRUE(AiEval_EngineLoad(rbm, &rba, &eng, &err)) << err;
    EXPECT_TRUE(eng.hasAdapter);

    const std::string outPath = ::testing::TempDir() + "test-3216.adapt.jsonl";
    AiEvalRunOut run;
    ASSERT_TRUE(AiEval_RunToFile(eng, cases, outPath, &run, &err)) << err;
    EXPECT_EQ(run.summary.total, 2u);
    EXPECT_EQ(run.summary.genOk, 2u);

    std::ifstream in(outPath);
    std::vector<std::string> out;
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty()) out.push_back(line);
    }
    ASSERT_EQ(out.size(), 2u);
    EXPECT_NE(out[0].find("s001"), std::string::npos) << out[0];
    EXPECT_NE(out[1].find("s002"), std::string::npos) << out[1];
    std::remove(outPath.c_str());
}

// Guard for the s1 bug (#3216): every case scored reply 0; per-case replies must score differently.
TEST(AiEvalGen, SyntheticRunAllScoresEachCaseReply) {
    const char* caseLines[] = {
        R"({"id":"s001","cat":"buy","player":"I want eggs","ctx":{"items":[{"id":"egg","side":"sell","qty":4,"lo":10,"hi":20}]},"expect":{"act_in":["offer"]}})",
        R"({"id":"s002","cat":"buy","player":"How many eggs have you got?","ctx":{"items":[{"id":"egg","side":"sell","qty":4,"lo":10,"hi":20}]},"expect":{"act_in":["offer"]}})",
    };
    std::vector<AiEvalCase> cases;
    std::string err;
    for (const char* line : caseLines) {
        AiEvalCase c;
        ASSERT_TRUE(AiEval_ParseCase(line, &c, &err)) << line << ": " << err;
        cases.push_back(c);
    }
    // aieval.cpp's kValidReply / kGarbageReply; claim-the-index pattern as in llmrun.
    const char* kReplies[] = {
        "offer flat\nI can do that.\nsell egg 2 15\n",
        "hello there\n",
    };
    size_t idx = 0;
    AiEvalRunOut run = AiEval_RunAll(cases, [&](const AiEvalCase&, std::string* reply, size_t* tokens, std::string* genErr) {
        const size_t k = idx++;
        *reply = kReplies[k];
        *tokens = 0;
        *genErr = "";
        return true;
    });
    ASSERT_EQ(run.results.size(), 2u);
    EXPECT_TRUE(run.results[0].actOk);
    EXPECT_FALSE(run.results[1].actOk);
    EXPECT_NE(run.results[0].actOk, run.results[1].actOk);
}
#endif
