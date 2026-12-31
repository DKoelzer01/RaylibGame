#include "llm/aievalgen.h"
#include "llm/aigrammar.h"
#include "llm/llm_grammar.h"
#include "llm/llm_sampler.h"
#include "llm/llm_sha256.h"
#include "llm/trader_prompt.h"
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <set>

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

std::string Str(const AiJson& obj, const char* key) {
    const AiJson* v = obj.Get(key);
    return v && v->kind == AiJson::Str ? v->s : std::string();
}
int Int(const AiJson& obj, const char* key) {
    const AiJson* v = obj.Get(key);
    return v && v->kind == AiJson::Num ? static_cast<int>(v->n) : 0;
}

} // namespace

// A standing deal is written as in the trader's training turns: "theirs <side> <item> <qty> <price>". Eval cases
// carry the game's own [here] strings: "time" is the whole line's text and "them" has no rep.
TraderPromptCtx AiEval_TraderCtx(const AiJson& j) {
    TraderPromptCtx ctx;
    std::string* persona[] = {&ctx.trade, &ctx.temper, &ctx.honesty, &ctx.haggle, &ctx.speech};
    const std::string packed = Str(j, "persona");  // "trade-temper-honesty-haggle-speech"
    size_t from = 0;
    for (std::string* part : persona) {
        if (from > packed.size()) break;
        const size_t dash = std::min(packed.find('-', from), packed.size());
        *part = packed.substr(from, dash - from);
        from = dash + 1;
    }
    ctx.name = Str(j, "name");
    ctx.of = "none";
    ctx.place = Str(j, "place");
    if (const AiJson* t = j.Get("time"))
        ctx.time = t->kind == AiJson::Str ? t->s : "day " + std::to_string(Int(*t, "day")) + ", " + Str(*t, "season") + ", " + Str(*t, "part");
    ctx.them = Str(j, "them");
    if (j.Get("rep")) ctx.them += ", rep " + Str(j, "rep");
    if (const AiJson* mem = j.Get("memory"))
        for (const AiJson& m : mem->arr) ctx.memory.push_back(m.s);
    const std::string round = Str(j, "round");  // "n/max"
    std::sscanf(round.c_str(), "%d/%d", &ctx.round, &ctx.maxRounds);
    if (const AiJson* d = j.Get("deal"); d && d->kind == AiJson::Obj)
        ctx.deal = std::string(Str(*d, "by") == "them" ? "theirs " : "yours ") + Str(*d, "side") + " " + Str(*d, "item") + " " +
                   std::to_string(Int(*d, "qty")) + " " + std::to_string(Int(*d, "price"));
    if (const AiJson* items = j.Get("items"))
        for (const AiJson& it : items->arr)
            (Str(it, "side") == "buy" ? ctx.wants : ctx.stock).push_back({Str(it, "id"), Int(it, "qty"), Int(it, "lo"), Int(it, "hi")});
    return ctx;
}

// ctx of a "trader_talk" case (#3087): code's decided result, hand-fixed in the case file.
TraderTalkResult AiEval_TalkResult(const AiJson& j) {
    TraderTalkResult r;
    r.action = Str(j, "action");
    r.good = Str(j, "good");
    r.count = Int(j, "count");
    r.price = Int(j, "price");
    r.traderBuys = Str(j, "side") == "buy";
    r.place = Str(j, "place");
    r.time = Str(j, "time");
    for (const auto& [key, field] : {std::pair<const char*, std::string*>{"tier", &r.tier}, {"tone", &r.tone},
             {"name", &r.name}, {"trade", &r.trade}, {"temper", &r.temper}, {"speech", &r.speech}})
        if (j.Get(key)) *field = Str(j, key);  // absent: the builder's default
    for (const char* key : {"sells", "buys"})
        if (const AiJson* a = j.Get(key))
            for (const AiJson& e : a->arr) (key[0] == 's' ? r.sells : r.buys).push_back(e.s);
    return r;
}

namespace {
// Lower-cased words of s (letters, digits, '_'); gaps[i] is the text before word i with its whitespace dropped.
void SplitWords(const std::string& s, std::vector<std::string>* words, std::vector<std::string>* gaps) {
    std::string word, gap;
    for (const char ch : s + " ") {
        const unsigned char u = static_cast<unsigned char>(ch);
        if (std::isalnum(u) || ch == '_') {
            word += static_cast<char>(std::tolower(u));
            continue;
        }
        if (!word.empty()) {
            words->push_back(word);
            gaps->push_back(gap);
            word.clear();
            gap.clear();
        }
        if (!std::isspace(u)) gap += ch;
    }
}
} // namespace

bool AiEval_PlanPromptLeak(const std::vector<LlmChatMessage>& msgs, const AiEvalCase& c, std::string* err) {
    std::string frame;  // the prompt without the player's sentence
    for (const LlmChatMessage& m : msgs) {
        std::string text = m.content;
        for (size_t at; !c.player.empty() && (at = text.find(c.player)) != std::string::npos;) text.replace(at, c.player.size(), ". ");
        frame += text + " . ";
    }
    std::vector<std::string> words, gaps;
    SplitWords(frame, &words, &gaps);

    std::vector<std::string> expected;
    std::vector<bool> listed(words.size(), false);
    for (const char* key : {"sizes", "purposes"}) {
        const AiJson* a = c.ctx.Get(key);
        if (a == nullptr) continue;
        std::set<std::string> options, ignored;
        for (const AiJson& e : a->arr) {
            std::vector<std::string> w, g;
            SplitWords(e.s, &w, &g);
            options.insert(w.begin(), w.end());
        }
        expected.insert(expected.end(), options.begin(), options.end());
        if (options.size() < 2) continue;  // one option is the answer, not a list
        // A run "a, b or c" that names every option is the schema's fixed vocabulary.
        for (size_t i = 0, end = 0; i < words.size(); i = end) {
            std::set<std::string> seen;
            for (end = i; end < words.size() && (options.count(words[end]) || (end > i && (words[end] == "or" || words[end] == "and"))); ++end) {
                if (end > i && gaps[end] != "" && gaps[end] != "," && gaps[end] != "|" && gaps[end] != "/") break;
                if (options.count(words[end])) seen.insert(words[end]);
            }
            if (seen == options) std::fill(listed.begin() + i, listed.begin() + end, true);
            if (end == i) ++end;
        }
    }
    for (const char* key : {"maxStoreys", "sizeBudget"})
        if (c.ctx.Get(key) != nullptr) expected.push_back(std::to_string(Int(c.ctx, key)));
    for (const AiJson& v : c.expect.arr) {
        std::vector<std::string> g;
        if (v.kind == AiJson::Str) SplitWords(v.s, &expected, &g);
        if (v.kind == AiJson::Num) expected.push_back(std::to_string(static_cast<int>(v.n)));
    }

    for (size_t i = 0; i < words.size(); ++i) {
        if (listed[i] || std::find(expected.begin(), expected.end(), words[i]) == expected.end()) continue;
        if (err != nullptr) *err = "prompt leak: " + words[i];
        return true;
    }
    return false;
}

bool AiEval_PromptIds(const LlmTokenizer& tok, const AiEvalCase& c, std::vector<int32_t>* ids, std::string* err, bool adapter) {
    ids->clear();
    if (!c.history.empty() && c.schema != "trader_talk") {  // never drop history silently
        if (err) *err = "history is only supported for trader_talk cases: " + c.id;
        return false;
    }
    if (c.schema == "layout_hints_building") {
        const std::vector<LlmChatMessage> msgs = {{"user", c.player}};
        return !AiEval_PlanPromptLeak(msgs, c, err) && Tok_ChatML(tok, msgs, true, ids, err);
    }
    if (c.schema == "trader_talk") {  // ctx "think" overrides kTraderTalkThinkBlock, ctx "example" the example block (#3087)
        const AiJson* think = c.ctx.Get("think");
        const AiJson* example = c.ctx.Get("example");
        std::vector<std::pair<std::string, std::string>> history;
        for (const AiEvalHistory& h : c.history) history.push_back({h.d, h.reply});
        return Trader_TalkPromptIds(tok, AiEval_TalkResult(c.ctx), c.player, think ? think->b : kTraderTalkThinkBlock, ids, err,
                                    adapter, example && example->kind == AiJson::Str ? example->s.c_str() : nullptr, history);
    }
    if (c.schema.empty() || c.schema == "trade_reply") {
        const TraderPromptCtx ctx = AiEval_TraderCtx(c.ctx);
        return Tok_ChatML(tok, {{"system", Trader_BuildSystem(ctx)}, {"user", Trader_BuildTurn(ctx, Trader_SanitizePlayerLine(c.player))}},
                          true, ids, err);
    }
    Tok_Encode(tok, c.player, false, ids);
    return true;
}

std::string AiEval_HashPromptIds(const std::vector<std::vector<int32_t>>& prompts) {
    std::string text;
    for (const std::vector<int32_t>& ids : prompts) {
        for (size_t i = 0; i < ids.size(); ++i) text += (i ? "," : "") + std::to_string(ids[i]);
        text += '\n';
    }
    return Llm_Sha256Hex(text.data(), text.size());
}

bool AiEval_ProbeHash(const LlmTokenizer& tok, const std::string& probes, const std::string& schema, std::string* hash,
                      std::string* err) {
    std::vector<std::vector<int32_t>> prompts;
    for (size_t at = 0; at < probes.size();) {
        const size_t end = std::min(probes.find('\n', at), probes.size());
        const std::string text = probes.substr(at, end - at);
        at = end + 1;
        if (text.find_first_not_of(" \t\r") == std::string::npos) continue;
        AiEvalCase c;
        if (!AiEval_ParseCase(text, &c, err)) return false;
        if (c.schema != schema) continue;
        prompts.emplace_back();
        if (!AiEval_PromptIds(tok, c, &prompts.back(), err, true)) return false;
    }
    if (prompts.empty()) {
        *err = "no probe case for " + schema;
        return false;
    }
    *hash = AiEval_HashPromptIds(prompts);
    return true;
}

bool AiEval_CheckPrompt(const LlmTokenizer& tok, const std::vector<AiEvalCase>& cases, const std::string& probes,
                        const std::vector<uint8_t>* adapter, const std::string* record, bool allowUnchecked,
                        std::string* line) {
    std::set<std::string> kinds;
    for (const AiEvalCase& c : cases) kinds.insert(c.schema.empty() ? "trade_reply" : c.schema);
    std::string kind;
    for (const std::string& k : kinds) kind += (kind.empty() ? "" : "+") + k;
    const bool probed = kind == "trader_talk";  // the only kind with a data generator that writes probes
    std::string hash, err;
    if (probed && !AiEval_ProbeHash(tok, probes, kind, &hash, &err)) {
        *line = "REFUSED: cannot render the prompt probe (" + std::string(kAiEvalProbePath) + "): " + err;
        return false;
    }
    const std::string mine = probed ? kind + " " + hash : "none for " + kind + " cases";
    // A malformed ctx.example must be refused even with no adapter, or the run silently uses the default example.
    for (const AiEvalCase& c : cases) {
        if (c.schema != "trader_talk") continue;
        const AiJson* example = c.ctx.Get("example");
        if (example && example->kind != AiJson::Str) {
            *line = "REFUSED: a trader_talk case sets example to a non-string value";
            return false;
        }
        if (example && !example->s.empty() && example->s[0] != '\n') {
            *line = "REFUSED: a trader_talk case sets example to a non-empty string that does not start with a newline";
            return false;
        }
    }
    if (adapter == nullptr) {
        *line = mine + " (no adapter: nothing to compare)";
        return true;
    }
    // A think:true case renders differently from the probe, so the record cannot vouch for it;
    // think:false (or no think key) renders exactly as the probe and is accepted.
    for (const AiEvalCase& c : cases) {
        if (c.schema != "trader_talk") continue;
        if (c.ctx.Get("example")) {
            *line = "REFUSED: a trader_talk case sets example so it renders differently from the prompt probe";
            return false;
        }
        const AiJson* think = c.ctx.Get("think");
        const bool effective = think ? think->b : kTraderTalkThinkBlock;
        if (effective != kTraderTalkThinkBlock) {
            *line = "REFUSED: a trader_talk case sets think so it renders differently from the prompt probe";
            return false;
        }
    }
    if (record == nullptr) {
        *line = allowUnchecked ? mine + " (UNCHECKED: the adapter has no prompt record)"
                               : "REFUSED: the adapter has no prompt record (<adapter>.prompt.json), so its training "
                                 "template cannot be compared; --unchecked-prompt runs it anyway";
        return allowUnchecked;
    }
    AiJson j;
    if (!AiJson_Parse(*record, &j, &err) || j.kind != AiJson::Obj) {
        *line = "REFUSED: the adapter's prompt record is not a JSON object";
        return false;
    }
    if (Str(j, "adapter_sha256") != Llm_Sha256Hex(adapter->data(), adapter->size())) {
        *line = "REFUSED: the prompt record belongs to another adapter file (adapter_sha256 differs)";
        return false;
    }
    if (!probed || Str(j, "kind") != kind) {
        *line = "REFUSED: the adapter was trained on " + Str(j, "kind") + " prompts, the cases are " + kind;
        return false;
    }
    if (Str(j, "prompt_sha256") != hash) {
        *line = "REFUSED: this eval's prompt differs from the trainer's template (eval " + hash + ", adapter " +
                Str(j, "prompt_sha256") + "); rebuild llmrun from the training data's source, or fix the trainer";
        return false;
    }
    *line = mine + " (matches the adapter's record)";
    return true;
}

// 3. AiEval_GenOne — Llm_GenerateMasked's loop, inlined so the adapter can ride every forward and the timing can go.
bool AiEval_GenOne(const AiEvalEngine& e, const AiEvalCase& c, std::string* reply, size_t* tokens, std::string* genErr) {
    std::vector<int32_t> ids;
    if (!AiEval_PromptIds(e.tok, c, &ids, genErr, e.hasAdapter)) return false;
    LlmGrammar g;
    const bool talk = c.schema == "trader_talk";
    if (talk ? !Gram_CompileText(AiGrammar_TalkText(), "root", &g, genErr) : !AiGrammar_Compile(e.schema, c.ctx, &g, genErr))
        return false;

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
    for (uint32_t i = 0; i < (talk ? kTraderTalkMaxTokens : kAiEvalMaxNew); ++i) {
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
    eng.model.ctx = 4096;  // the synthetic 128 is too small for the trader prompt

    const std::string outPath = ::testing::TempDir() + "test-3216.run.jsonl";
    AiEvalRunOut run;

    // schemaValid is not asserted: the synthetic model's text is noise and may stop at kAiEvalMaxNew.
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
    eng.model.ctx = 4096;  // the synthetic 128 is too small for the trader prompt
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

// A plan-hints prompt that writes a case's values outside the player's sentence fails that case (#5216).
TEST(AiEvalGen, PlanPromptLeakIsCaught) {
    AiEvalCase c;
    std::string err;
    ASSERT_TRUE(AiEval_ParseCase(
        R"({"id":"p001","player":"Plan a small farm building, at most 3 storeys, budget 400.",)"
        R"("ctx":{"purposes":["farm"],"sizes":["small","medium","large"],"maxStoreys":3,"sizeBudget":400},)"
        R"("schema":"layout_hints_building"})",
        &c, &err)) << err;
    const LlmChatMessage ask = {"user", c.player};
    const LlmChatMessage lists = {"system",
        "You turn a building request into plan lines. After \"intent\", always write a size line, then a storeys line, then a "
        "budget line. Copy each value from the request.\nsize is small, medium or large. storeys is the number after \"at most\". "
        "budget is the number after \"budget\"."};
    EXPECT_FALSE(AiEval_PlanPromptLeak({ask}, c, &err)) << err;
    EXPECT_FALSE(AiEval_PlanPromptLeak({lists, ask}, c, &err)) << err;
    EXPECT_FALSE(AiEval_PlanPromptLeak({{"system", "plan v1: size small | medium | large"}, ask}, c, &err)) << err;
    for (const char* leak : {"intent farm", "size small", "storeys 3", "budget 400", "size is small or medium.",
                             "intent farm\nsize small\nstoreys 3\nbudget 400"}) {
        SCOPED_TRACE(leak);
        err.clear();
        EXPECT_TRUE(AiEval_PlanPromptLeak({lists, {"user", c.player + "\nAnswer with these lines:\n" + leak}}, c, &err));
        EXPECT_EQ(err.rfind("prompt leak: ", 0), 0u) << err;
    }
}

// The eval's prompt is the game's trader prompt: system text, memory and the standing deal included (#3216).
TEST(AiEvalGen, TraderPromptIdsCarryCtx) {
    std::vector<std::string> tokens, merges;
    std::vector<uint8_t> types;
    Tok_FixtureParts(&tokens, &merges, &types);
    LlmTokenizer tok;
    std::string err;
    ASSERT_TRUE(Tok_FromParts(tokens, merges, types, "qwen2", -1, 510, 508, &tok, &err)) << err;
    AiEvalCase c;
    ASSERT_TRUE(AiEval_ParseCase(
        R"({"id":"s001","cat":"price","player":"Too  dear \u00bbfriend\u00ab","ctx":{"persona":"smith-stern-straight-firm-terse","name":"Hale Ibsen",)"
        R"("place":"Ashgate, town","time":{"day":12,"season":"autumn","part":"night"},"them":"Rook","rep":"wary","mood":"stern",)"
        R"("memory":["d10 they threatened you","d11 they insulted you"],"round":"2/4",)"
        R"("deal":{"by":"them","side":"buy","item":"coal","qty":30,"price":200},)"
        R"("items":[{"id":"axe","side":"sell","qty":3,"lo":90,"hi":120},{"id":"coal","side":"buy","qty":40,"lo":20,"hi":30}]}})",
        &c, &err)) << err;

    TraderPromptCtx ctx;
    ctx.name = "Hale Ibsen"; ctx.trade = "smith"; ctx.temper = "stern"; ctx.honesty = "straight"; ctx.haggle = "firm";
    ctx.speech = "terse"; ctx.of = "none";
    ctx.memory = {"d10 they threatened you", "d11 they insulted you"};
    ctx.place = "Ashgate, town"; ctx.time = "day 12, autumn, night"; ctx.them = "Rook, rep wary";
    ctx.stock = {{"axe", 3, 90, 120}};
    ctx.wants = {{"coal", 40, 20, 30}};
    ctx.round = 2; ctx.maxRounds = 4; ctx.deal = "theirs buy coal 30 200";
    std::vector<int32_t> want, got;
    ASSERT_TRUE(Tok_ChatML(tok, {{"system", Trader_BuildSystem(ctx)}, {"user", Trader_BuildTurn(ctx, "Too dear friend")}},
                           true, &want, &err)) << err;
    ASSERT_TRUE(AiEval_PromptIds(tok, c, &got, &err)) << err;
    EXPECT_EQ(got, want);
}

// A talk case's prompt ids are the builder's (#3087).
TEST(AiEvalGen, TalkPromptIdsEqualBuilder) {
    std::vector<std::string> tokens, merges;
    std::vector<uint8_t> types;
    Tok_FixtureParts(&tokens, &merges, &types);
    LlmTokenizer tok;
    std::string err;
    ASSERT_TRUE(Tok_FromParts(tokens, merges, types, "qwen2", -1, 510, 508, &tok, &err)) << err;
    AiEvalCase c;
    ASSERT_TRUE(AiEval_ParseCase(
        R"({"id":"k001","schema":"trader_talk","player":"two loaves","ctx":{"action":"offer","good":"bread","count":2,)"
        R"("price":24,"side":"sell","place":"Longpit, camp","time":"day 2","think":false}})", &c, &err)) << err;
    TraderTalkResult r;
    r.action = "offer"; r.good = "bread"; r.count = 2; r.price = 24; r.place = "Longpit, camp"; r.time = "day 2";
    std::vector<int32_t> want, got;
    ASSERT_TRUE(Trader_TalkPromptIds(tok, r, "two loaves", false, &want, &err)) << err;
    ASSERT_TRUE(AiEval_PromptIds(tok, c, &got, &err)) << err;
    EXPECT_EQ(got, want);
    EXPECT_FALSE(Trader_TalkPromptIds(tok, r, "two loaves", true, &got, &err));  // the fixture has no think tokens
}

TEST(AiEvalGen, PromptIdsRefusesHistoryOnOtherSchemas) {
    std::vector<std::string> tokens, merges;
    std::vector<uint8_t> types;
    Tok_FixtureParts(&tokens, &merges, &types);
    LlmTokenizer tok;
    std::string err;
    ASSERT_TRUE(Tok_FromParts(tokens, merges, types, "qwen2", -1, 510, 508, &tok, &err)) << err;
    AiEvalCase c;
    ASSERT_TRUE(AiEval_ParseCase(
        R"({"id":"hist-trade","schema":"trade_reply","player":"hello","ctx":{},"history":[{"d":"d1","reply":"r1"}]})",
        &c, &err)) << err;
    std::vector<int32_t> got;
    EXPECT_FALSE(AiEval_PromptIds(tok, c, &got, &err));
    EXPECT_NE(err.find("hist-trade"), std::string::npos) << err;
}

// The adapter runs only when its record matches the prompt this eval builds; a wrong template is refused (#3216).
TEST(AiEvalGen, PromptCheckRefusesAWrongTemplate) {
    std::vector<std::string> tokens, merges;
    std::vector<uint8_t> types;
    Tok_FixtureParts(&tokens, &merges, &types);
    LlmTokenizer tok;
    std::string err;
    ASSERT_TRUE(Tok_FromParts(tokens, merges, types, "qwen2", -1, 510, 508, &tok, &err)) << err;
    std::ifstream in(kAiEvalProbePath, std::ios::binary);
    ASSERT_TRUE(in.is_open()) << "the test cwd is the repo root";
    const std::string probes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());

    // tools/llm/test_peft_to_rba.py pins the trainer's prompt_sha256 to the same text.
    EXPECT_EQ(AiEval_HashPromptIds({{1, 2}, {3}}), Llm_Sha256Hex("1,2\n3\n", 6));

    std::vector<AiEvalCase> talk(1), trade(1);
    ASSERT_TRUE(AiEval_ParseCase(R"({"id":"k","schema":"trader_talk","player":"hello","ctx":{"action":"talk"}})", &talk[0], &err)) << err;
    ASSERT_TRUE(AiEval_ParseCase(R"({"id":"t","player":"hello","ctx":{"items":[]}})", &trade[0], &err)) << err;
    std::string hash;
    ASSERT_TRUE(AiEval_ProbeHash(tok, probes, "trader_talk", &hash, &err)) << err;

    // The trainer that sent the bare player line, as the void eval of #3087 did.
    std::vector<std::vector<int32_t>> bare(1);
    Tok_Encode(tok, "what do you sell and buy?", false, &bare[0]);
    const std::string wrongHash = AiEval_HashPromptIds(bare);
    ASSERT_NE(wrongHash, hash);

    const std::vector<uint8_t> rba = {1, 2, 3};
    const std::string sha = Llm_Sha256Hex(rba.data(), rba.size());
    const auto record = [](const std::string& kind, const std::string& prompt, const std::string& adapter) {
        return "{\"kind\":\"" + kind + "\",\"prompt_sha256\":\"" + prompt + "\",\"adapter_sha256\":\"" + adapter + "\"}";
    };
    const std::string good = record("trader_talk", hash, sha), wrong = record("trader_talk", wrongHash, sha),
                      other = record("trader_talk", hash, "00"), junk = "[";
    std::string line;
    EXPECT_TRUE(AiEval_CheckPrompt(tok, talk, probes, &rba, &good, false, &line)) << line;
    EXPECT_NE(line.find(hash), std::string::npos) << line;
    for (const bool allow : {false, true}) {
        SCOPED_TRACE(allow);
        EXPECT_FALSE(AiEval_CheckPrompt(tok, talk, probes, &rba, &wrong, allow, &line));
        EXPECT_NE(line.find("differs from the trainer's template"), std::string::npos) << line;
        EXPECT_FALSE(AiEval_CheckPrompt(tok, talk, probes, &rba, &other, allow, &line)) << line;
        EXPECT_FALSE(AiEval_CheckPrompt(tok, talk, probes, &rba, &junk, allow, &line)) << line;
        EXPECT_FALSE(AiEval_CheckPrompt(tok, trade, probes, &rba, &good, allow, &line)) << line;
        EXPECT_EQ(AiEval_CheckPrompt(tok, talk, probes, &rba, nullptr, allow, &line), allow) << line;
        EXPECT_EQ(AiEval_CheckPrompt(tok, trade, probes, &rba, nullptr, allow, &line), allow) << line;
    }
    EXPECT_TRUE(AiEval_CheckPrompt(tok, talk, probes, nullptr, nullptr, false, &line)) << line;
    EXPECT_TRUE(AiEval_CheckPrompt(tok, trade, "", nullptr, nullptr, false, &line)) << line;
    EXPECT_FALSE(AiEval_CheckPrompt(tok, talk, "", nullptr, nullptr, false, &line)) << line;
}

TEST(AiEvalGen, PromptCheckRefusesThinkCase) {
    std::vector<std::string> tokens, merges;
    std::vector<uint8_t> types;
    Tok_FixtureParts(&tokens, &merges, &types);
    LlmTokenizer tok;
    std::string err;
    ASSERT_TRUE(Tok_FromParts(tokens, merges, types, "qwen2", -1, 510, 508, &tok, &err)) << err;
    std::ifstream in(kAiEvalProbePath, std::ios::binary);
    ASSERT_TRUE(in.is_open()) << "the test cwd is the repo root";
    const std::string probes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    std::string hash;
    ASSERT_TRUE(AiEval_ProbeHash(tok, probes, "trader_talk", &hash, &err)) << err;
    const std::vector<uint8_t> rba = {1, 2, 3};
    const std::string good =
        "{\"kind\":\"trader_talk\",\"prompt_sha256\":\"" + hash + "\",\"adapter_sha256\":\"" +
        Llm_Sha256Hex(rba.data(), rba.size()) + "\"}";
    std::vector<AiEvalCase> thinkTrue(1), thinkFalse(1);
    ASSERT_TRUE(AiEval_ParseCase(
        R"({"id":"k","schema":"trader_talk","player":"hello","ctx":{"action":"talk","think":true}})", &thinkTrue[0], &err)) << err;
    ASSERT_TRUE(AiEval_ParseCase(
        R"({"id":"k","schema":"trader_talk","player":"hello","ctx":{"action":"talk","think":false}})", &thinkFalse[0], &err)) << err;
    std::string line;
    for (const bool allow : {false, true}) {
        SCOPED_TRACE(allow);
        EXPECT_FALSE(AiEval_CheckPrompt(tok, thinkTrue, probes, &rba, &good, allow, &line)) << line;
        EXPECT_NE(line.find("think"), std::string::npos) << line;
    }
    EXPECT_TRUE(AiEval_CheckPrompt(tok, thinkTrue, probes, nullptr, nullptr, false, &line)) << line;
    EXPECT_TRUE(AiEval_CheckPrompt(tok, thinkFalse, probes, &rba, &good, false, &line)) << line;
}

TEST(AiEvalGen, TalkPromptIdsExampleOverride) {
    std::vector<std::string> tokens, merges;
    std::vector<uint8_t> types;
    Tok_FixtureParts(&tokens, &merges, &types);
    LlmTokenizer tok;
    std::string err;
    ASSERT_TRUE(Tok_FromParts(tokens, merges, types, "qwen2", -1, 510, 508, &tok, &err)) << err;
    const std::string custom = "\nExample, when they say their axe is dull:\nwry\nSharpen it yourself|and mind my floor.";
    AiEvalCase c;
    ASSERT_TRUE(AiEval_ParseCase(
        R"({"id":"k001","schema":"trader_talk","player":"hello","ctx":{"action":"talk","example":"\nExample, when they say their axe is dull:\nwry\nSharpen it yourself|and mind my floor."}})",
        &c, &err)) << err;
    TraderTalkResult r;
    std::vector<int32_t> want, got, def;
    ASSERT_TRUE(Trader_TalkPromptIds(tok, r, "hello", false, &want, &err, false, custom.c_str())) << err;
    ASSERT_TRUE(AiEval_PromptIds(tok, c, &got, &err, false)) << err;
    EXPECT_EQ(got, want);
    ASSERT_TRUE(Trader_TalkPromptIds(tok, r, "hello", false, &def, &err, false)) << err;
    EXPECT_NE(got, def);
    AiEvalCase none;
    ASSERT_TRUE(AiEval_ParseCase(
        R"({"id":"k001","schema":"trader_talk","player":"hello","ctx":{"action":"talk","example":""}})", &none, &err)) << err;
    ASSERT_TRUE(Trader_TalkPromptIds(tok, r, "hello", false, &want, &err, false, "")) << err;
    ASSERT_TRUE(AiEval_PromptIds(tok, none, &got, &err, false)) << err;
    EXPECT_EQ(got, want);
}

TEST(AiEvalGen, PromptCheckRefusesExampleCase) {
    std::vector<std::string> tokens, merges;
    std::vector<uint8_t> types;
    Tok_FixtureParts(&tokens, &merges, &types);
    LlmTokenizer tok;
    std::string err;
    ASSERT_TRUE(Tok_FromParts(tokens, merges, types, "qwen2", -1, 510, 508, &tok, &err)) << err;
    std::ifstream in(kAiEvalProbePath, std::ios::binary);
    ASSERT_TRUE(in.is_open()) << "the test cwd is the repo root";
    const std::string probes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    std::string hash;
    ASSERT_TRUE(AiEval_ProbeHash(tok, probes, "trader_talk", &hash, &err)) << err;
    const std::vector<uint8_t> rba = {1, 2, 3};
    const std::string good =
        "{\"kind\":\"trader_talk\",\"prompt_sha256\":\"" + hash + "\",\"adapter_sha256\":\"" +
        Llm_Sha256Hex(rba.data(), rba.size()) + "\"}";
    std::vector<AiEvalCase> none(1), custom(1);
    ASSERT_TRUE(AiEval_ParseCase(
        R"({"id":"k","schema":"trader_talk","player":"hello","ctx":{"action":"talk","example":""}})", &none[0], &err)) << err;
    ASSERT_TRUE(AiEval_ParseCase(
        R"({"id":"k","schema":"trader_talk","player":"hello","ctx":{"action":"talk","example":"\nExample, when they say their axe is dull:\nwry\nSharpen it yourself."}})",
        &custom[0], &err)) << err;
    std::string line;
    for (const bool allow : {false, true}) {
        SCOPED_TRACE(allow);
        EXPECT_FALSE(AiEval_CheckPrompt(tok, none, probes, &rba, &good, allow, &line)) << line;
        EXPECT_NE(line.find("example"), std::string::npos) << line;
        EXPECT_FALSE(AiEval_CheckPrompt(tok, custom, probes, &rba, &good, allow, &line)) << line;
        EXPECT_NE(line.find("example"), std::string::npos) << line;
    }
    EXPECT_TRUE(AiEval_CheckPrompt(tok, none, probes, nullptr, nullptr, false, &line)) << line;
    EXPECT_TRUE(AiEval_CheckPrompt(tok, custom, probes, nullptr, nullptr, false, &line)) << line;
    std::vector<AiEvalCase> malformed(4);
    ASSERT_TRUE(AiEval_ParseCase(
        R"({"id":"k","schema":"trader_talk","player":"hello","ctx":{"action":"talk","example":[]}})", &malformed[0], &err)) << err;
    ASSERT_TRUE(AiEval_ParseCase(
        R"({"id":"k","schema":"trader_talk","player":"hello","ctx":{"action":"talk","example":null}})", &malformed[1], &err)) << err;
    ASSERT_TRUE(AiEval_ParseCase(
        R"({"id":"k","schema":"trader_talk","player":"hello","ctx":{"action":"talk","example":42}})", &malformed[2], &err)) << err;
    ASSERT_TRUE(AiEval_ParseCase(
        R"({"id":"k","schema":"trader_talk","player":"hello","ctx":{"action":"talk","example":"Example, no leading newline"}})",
        &malformed[3], &err)) << err;
    for (const AiEvalCase& bad : malformed) {
        EXPECT_FALSE(AiEval_CheckPrompt(tok, std::vector<AiEvalCase>{bad}, probes, nullptr, nullptr, false, &line)) << line;
        EXPECT_NE(line.find("example"), std::string::npos) << line;
        EXPECT_FALSE(AiEval_CheckPrompt(tok, std::vector<AiEvalCase>{bad}, probes, &rba, &good, false, &line)) << line;
    }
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
