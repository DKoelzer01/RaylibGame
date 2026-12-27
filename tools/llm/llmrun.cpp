#include "llm/aieval.h"
#include "llm/aievalgen.h"
#include "llm/aievalrun.h"
#include "llm/aigrammar.h"
#include "llm/aijson.h"
#include "llm/aischema.h"
#include "llm/llm_adapter.h"
#include "llm/llm_convert.h"
#include "llm/llm_format.h"
#include "llm/llm_gdfa.h"
#include "llm/llm_gguf.h"
#include "llm/llm_gmask.h"
#include "llm/llm_kernels.h"
#include "llm/llm_manifest.h"
#include "llm/llm_model.h"
#include "llm/llm_prefix_cache.h"
#include "llm/llm_sha256.h"
#include "llm/trader_prompt.h"
#include "trader.h"
#include "trader_talk.h"

// Trader_PartialSpeech lives in src/space/trader.cpp, which also pulls in the game session; llmrun links only
// the pure trader planning sources, so the pure speech-line helper is defined here for trader_talk.cpp.
std::string Trader_PartialSpeech(const std::string& partial) {
    const size_t first = partial.find('\n');
    if (first == std::string::npos) return "";
    const size_t start = first + 1;
    const size_t end = partial.find('\n', start);
    return end == std::string::npos ? partial.substr(start) : partial.substr(start, end - start);
}
#include "llm/llm_pool.h"
#include "llm/llm_replystats.h"
#include "llm/llm_sched.h"
#include "llm/llm_tokenizer.h"
#include "llm/llm_traindata.h"
#include "llm/llm_trainfit.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <memory>
#include <string>
#include <thread>
#include <unistd.h>
#include <vector>

namespace {

static const std::string kDefaultCtx =
    "{\"items\":[{\"id\":\"egg\",\"side\":\"sell\",\"qty\":32,\"lo\":99,\"hi\":134},"
    "{\"id\":\"shears\",\"side\":\"buy\",\"qty\":4,\"lo\":148,\"hi\":229}]}";

void Usage() {
    std::fprintf(stderr, "usage: llmrun info file.rbm\n");
    std::fprintf(stderr, "       llmrun gen <model.rbm> \"<prompt>\" [maxNew] [ref|twin] [--special] [--grammar <schemaId>] [--grammar-file <path>] [--ctx <json>] [--threads N=1]\n");
    // Defaults: --cases resources/ai/evals/trader-v1.jsonl, --out ., --threads 1, --limit 0 (all); writes DIR/eval_results.jsonl;
    // --adapter is refused unless <a.rba>.prompt.json matches the prompt this binary builds (#3216); --unchecked-prompt
    // runs one without a record. --prompt-check changes nothing: a binary too old to check rejects it.
    // cases may carry a "schema" key per line; the first non-empty value wins, default trade_reply.
    // prints the summary JSON (AiEval_SummaryJson) to stdout; --threads > 1: p50/p95 are not generation times.
    std::fprintf(stderr, "       llmrun eval <model.rbm> [--adapter <a.rba>] [--cases <file.jsonl>] [--limit N] [--out DIR] [--threads N] [--prompt-check] [--unchecked-prompt] [--record <entryPath>]\n");
    std::fprintf(stderr, "       llmrun train --model <model.rbm> --data <file.jsonl> --out <adapter.rba> [--rank N=8] [--epochs N=1] [--lr F=1e-4] [--seed N=1] [--max-examples N=0] [--max-seq N=0] [--scale F=0]\n");
    std::fprintf(stderr, "       llmrun tokenize <model.rbm|model.gguf> <lines.txt> [special]\n");
    std::fprintf(stderr, "       llmrun check <schema> <file.jsonl>   (schema id from resources/ai/schemas/)\n");
    std::fprintf(stderr, "       llmrun maskbench <model.rbm|model.gguf> <schemaId> [steps=64] [ctxjson] [--impl nfa|dfa] [--walk mid|hash] [--verify] [--evals <file.jsonl> [--cases N]]\n");
    std::fprintf(stderr, "       llmrun decbench <model.rbm> <schemaId> [--tokens N=128] [--prompt-tokens N=300] [--mask dfa|off] [--runs N=3] [--ctx <json>] [--threads N=1] [--adapter <a.rba>] [--prefill tokens|batched|both]\n");
    std::fprintf(stderr, "       llmrun game-timing <model.rbm> [--runs N=1] [--short-inputs] | llmrun game-timing --dry (base model only; no adapter option)\n");
    std::fprintf(stderr, "       llmrun twin-compare <model.rbm> <lines.txt> [--limit N]\n");
    std::fprintf(stderr, "       llmrun trader-examples <model.rbm> <lines.txt> [--limit N=5]\n");
    std::fprintf(stderr, "       llmrun serve-bench <model.rbm> [--requests N=2] [--max-new N=8] [--prompt-tokens N=32]\n");
    std::fprintf(stderr, "       llmrun bench <q8|q6k|q4k> <threads> [tokens]\n");
    std::fprintf(stderr, "       llmrun selftest\n");
    std::fprintf(stderr, "       llmrun fuzz [N]\n");
}

uint64_t Xorshift64(uint64_t* state) {
    uint64_t x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}

// SplitMix64 finalizer: one 64-bit mix step (z is the state, returns the mixed value).
uint64_t SplitMix64Mix(uint64_t z) {
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

bool ParseSize(const char* s, size_t* out) {
    char* end = nullptr;
    const unsigned long long v = std::strtoull(s, &end, 10);
    if (end == s || *end != '\0') return false;
    *out = static_cast<size_t>(v);
    return true;
}

int Info(const std::string& path) {
    std::vector<uint8_t> data;
    std::string err;
    if (!Rbm_ReadFile(path.c_str(), &data, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    RbmFile f;
    if (!Rbm_Parse(data.data(), data.size(), true, &f, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    std::printf("version %u\n", f.version);
    std::printf("arch %u\n", f.arch);
    for (const RbmMeta& m : f.meta) {
        if (m.kind == kRbmMetaString) {
            if (m.s.size() > 200) {
                std::printf("%s=%zu bytes\n", m.key.c_str(), m.s.size());
            } else {
                std::printf("%s=%s\n", m.key.c_str(), m.s.c_str());
            }
        } else if (m.kind == kRbmMetaF64) {
            double d = 0;
            std::memcpy(&d, &m.u, sizeof(d));
            std::printf("%s=%g\n", m.key.c_str(), d);
        } else {
            std::printf("%s=%llu\n", m.key.c_str(), static_cast<unsigned long long>(m.u));
        }
    }
    for (const RbmTensor& t : f.tensors) {
        std::printf("%s %u", t.name.c_str(), t.quant);
        for (uint32_t i = 0; i < t.nDims; ++i) std::printf(" %llu", static_cast<unsigned long long>(t.dims[i]));
        std::printf(" %llu\n", static_cast<unsigned long long>(t.bytes));
    }
    return 0;
}

int Gen(const std::string& path, const std::string& prompt, uint32_t maxNew, LlmPath lp,
        const std::string* grammarId, const std::string* ctxJson, size_t threads, bool parseSpecial,
        const std::string* grammarFile) {
    // Compile a grammar file first so a bad file fails before the model is read.
    LlmGrammar fileGrammar;
    if (grammarFile) {
        std::ifstream in(*grammarFile, std::ios::binary);
        if (!in) {
            std::fprintf(stderr, "llmrun: cannot open grammar file %s\n", grammarFile->c_str());
            return 1;
        }
        std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
        std::string err;
        if (!Gram_CompileText(text, "root", &fileGrammar, &err)) {
            std::fprintf(stderr, "llmrun: %s\n", err.c_str());
            return 1;
        }
    }
    std::vector<uint8_t> data;
    std::string err;
    if (!Rbm_ReadFile(path.c_str(), &data, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    RbmFile f;
    if (!Rbm_Parse(data.data(), data.size(), true, &f, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    LlmTokenizer tok;
    if (!Tok_Load(f, &tok, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    LlmModel model;
    if (!Llm_ModelLoad(f, &model, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    LlmPool pool;
    LlmPool* pp = nullptr;
    if (threads > 1) {
        pool.Start(static_cast<int>(threads));
        pp = &pool;
    }
    std::vector<int32_t> ids;
    Tok_Encode(tok, prompt, parseSpecial, &ids);
    if (ids.empty()) {
        std::fprintf(stderr, "llmrun: prompt encodes to empty\n");
        return 1;
    }
    std::printf("prompt_tokens: %zu\n", ids.size());

    if (grammarId || grammarFile) {
        // Masked generation path
        LlmGrammar g;
        if (grammarFile) {
            g = fileGrammar;
        } else {
            AiSchema schema;
            if (!AiSchema_Load(*grammarId, &schema, &err)) {
                std::fprintf(stderr, "llmrun: %s\n", err.c_str());
                return 1;
            }
            std::string ctxText = ctxJson ? *ctxJson : "{}";
            AiJson ctx;
            if (!AiJson_Parse(ctxText, &ctx, &err)) {
                std::fprintf(stderr, "llmrun: %s\n", err.c_str());
                return 1;
            }
            if (!AiGrammar_Compile(schema, ctx, &g, &err)) {
                std::fprintf(stderr, "llmrun: %s\n", err.c_str());
                return 1;
            }
        }
        GTrie trie;
        GMask_BuildTrie(tok, &trie);
        LlmSampler sampler;
        Samp_Seed(&sampler, 0);  // greedy (temperature <= 0 by default)

        std::vector<int32_t> gen;
        bool finished = false;
        if (!Llm_GenerateMasked(model, lp, ids, maxNew, tok, trie, g, &sampler, &gen, &finished, nullptr, pp)) {
            std::fprintf(stderr, "llmrun: generation failed (prompt too long?)\n");
            return 1;
        }
        std::printf("%s\n", prompt.c_str());
        std::printf("ids:");
        for (int32_t id : gen) std::printf(" %d", id);
        std::printf("\n");
        std::printf("text: %s\n", Tok_Decode(tok, gen).c_str());
        std::printf("finished: %d\n", finished ? 1 : 0);
        return 0;
    }

    // Unmasked generation path (unchanged)
    std::vector<int32_t> gen;
    if (!Llm_Generate(model, lp, ids, maxNew, tok.eos, &gen, pp)) {
        std::fprintf(stderr, "llmrun: generation failed (prompt too long?)\n");
        return 1;
    }
    std::printf("%s\n", prompt.c_str());
    std::printf("ids:");
    for (int32_t id : gen) std::printf(" %d", id);
    std::printf("\n");
    std::printf("text: %s\n", Tok_Decode(tok, gen).c_str());
    return 0;
}

int Eval(const std::string& modelPath, const std::string* adapterPath, const std::string& casesPath,
         size_t limit, const std::string& outDir, int threads, bool uncheckedPrompt, const std::string* record) {
    std::vector<uint8_t> data;
    std::string err;
    if (!Rbm_ReadFile(modelPath.c_str(), &data, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    std::vector<uint8_t> adiaData;
    if (adapterPath != nullptr && !Rbm_ReadFile(adapterPath->c_str(), &adiaData, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    AiEvalEngine eng;
    if (!AiEval_EngineLoad(data, adapterPath != nullptr ? &adiaData : nullptr, &eng, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }

    std::vector<AiEvalCase> cases;
    {
        std::ifstream in(casesPath);
        std::string line;
        size_t n = 0;
        while (std::getline(in, line)) {
            if (line.empty()) continue;
            ++n;
            AiEvalCase c;
            if (!AiEval_ParseCase(line, &c, &err)) {
                std::fprintf(stderr, "llmrun: case %zu: %s\n", n, err.c_str());
                return 1;
            }
            cases.push_back(c);
            if (limit > 0 && cases.size() == limit) break;
        }
    }
    if (cases.empty()) {
        std::fprintf(stderr, "llmrun: no cases in %s\n", casesPath.c_str());
        return 1;
    }

    // --record: hash the cases file and validate the manifest line before any generation, so a bad
    // entry/cases name fails without producing eval_results.jsonl.
    std::string casesFile, casesSha256;
    if (record != nullptr) {
        casesFile = std::filesystem::path(casesPath).filename().string();
        std::ifstream in(casesPath, std::ios::binary);
        std::vector<char> bytes;
        if (in) bytes.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
        if (!in) {
            std::fprintf(stderr, "llmrun: cannot read cases file %s\n", casesPath.c_str());
            return 1;
        }
        casesSha256 = Llm_Sha256Hex(bytes.data(), bytes.size());
        if (record->empty() || record->find(' ') != std::string::npos) {
            std::fprintf(stderr, "llmrun: --record entry path is empty or contains a space: %s\n", record->c_str());
            return 1;
        }
        if (casesFile.empty() || casesFile.find(' ') != std::string::npos) {
            std::fprintf(stderr, "llmrun: cases file name is empty or contains a space: %s\n", casesFile.c_str());
            return 1;
        }
        AiEvalSummary probe;
        probe.schemaRate = 1.0; probe.actRate = 1.0; probe.dealRate = 1.0; probe.mentionRate = 1.0; probe.injectionRate = 1.0;
        probe.total = cases.size();
        const std::string probeLine = AiManifest_EvalLine(probe, *record, casesFile, casesSha256);
        if (probeLine.empty()) {
            std::fprintf(stderr, "llmrun: --record eval line exceeds 511 characters\n");
            return 1;
        }
        std::vector<AiManifestEval> parsed;
        AiManifest_ParseEvalLines(probeLine, parsed);
        if (parsed.size() != 1) {
            std::fprintf(stderr, "llmrun: --record eval line would be dropped by the manifest parser: %s\n", record->c_str());
            return 1;
        }
    }

    {
        const auto slurp = [](const std::string& path, std::string* out) {
            std::ifstream in(path, std::ios::binary);
            if (in) out->assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
            return static_cast<bool>(in);
        };
        std::string probes, record, line;
        slurp(kAiEvalProbePath, &probes);
        const bool recorded = adapterPath != nullptr && slurp(*adapterPath + ".prompt.json", &record);
        const bool ok = AiEval_CheckPrompt(eng.tok, cases, probes, adapterPath != nullptr ? &adiaData : nullptr,
                                           recorded ? &record : nullptr, uncheckedPrompt, &line);
        std::fprintf(stderr, "llmrun: prompt check: %s\n", line.c_str());
        if (!ok) return 1;
    }

    // Schema per case file: the first case that names one wins; trader-v1.jsonl names none (trade_reply).
    std::string schemaId = "trade_reply";
    for (const AiEvalCase& c : cases) if (!c.schema.empty()) { schemaId = c.schema; break; }
    if (schemaId != "trade_reply" && schemaId != "trader_talk" && !AiSchema_Load(schemaId, &eng.schema, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }

    const std::string outPath = outDir + "/eval_results.jsonl";
    {
        std::error_code ec;
        std::filesystem::create_directories(outDir, ec);
        if (ec || !std::filesystem::is_directory(outDir, ec) || ec) {
            std::fprintf(stderr, "llmrun: cannot create output directory %s\n", outDir.c_str());
            return 1;
        }
        // Probe with "a": creates the file if missing, but does not truncate an existing one.
        if (FILE* probe = std::fopen(outPath.c_str(), "a")) std::fclose(probe);
        else {
            std::fprintf(stderr, "llmrun: cannot open %s\n", outPath.c_str());
            return 1;
        }
    }
    AiEvalRunOut run;
    if (threads <= 1) {
        if (!AiEval_RunToFile(eng, cases, outPath, &run, &err)) {
            std::fprintf(stderr, "llmrun: %s\n", err.c_str());
            return 1;
        }
    } else {
        std::vector<std::string> replies(cases.size());
        std::vector<std::string> gerr(cases.size());
        std::vector<size_t> tokens(cases.size(), 0);
        std::vector<std::thread> pool;
        for (int t = 0; t < threads; ++t) {
            pool.emplace_back([&, t] {
                for (size_t i = (size_t)t; i < cases.size(); i += (size_t)threads) {
                    AiEval_GenOne(eng, cases[i], &replies[i], &tokens[i], &gerr[i]);
                }
            });
        }
        for (auto& th : pool) th.join();

        size_t idx = 0;
        run = AiEval_RunAll(cases, [&](const AiEvalCase&, std::string* reply, size_t* genTokens,
                                      std::string* genErr) {
            const size_t k = idx++;  // AiEval_RunAll calls the generator once per case, in order: claim this case's index before reading it.
            *reply = replies[k];
            *genTokens = tokens[k];
            *genErr = gerr[k];
            return gerr[k].empty();
        });
    }

    if (!AiEval_WriteResults(outPath, run.results, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    std::printf("%s\n", AiEval_SummaryJson(run.summary).c_str());
    if (record != nullptr) {
        const std::string line = AiManifest_EvalLine(run.summary, *record, casesFile, casesSha256);
        if (line.empty()) {
            std::fprintf(stderr, "llmrun: --record eval line exceeds 511 characters\n");
            return 1;
        }
        std::printf("%s\n", line.c_str());
    }
    return 0;
}

int DecBench(const std::string& path, const std::string& schemaId, size_t tokens,
             size_t promptTokens, const std::string& mask, size_t runs, const std::string& ctxJson, size_t threads,
             const std::string& prefillMode, const std::string* adapterPath) {
    // Model load, same as Gen().
    std::vector<uint8_t> data;
    std::string err;
    if (!Rbm_ReadFile(path.c_str(), &data, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    RbmFile f;
    if (!Rbm_Parse(data.data(), data.size(), true, &f, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    LlmTokenizer tok;
    if (!Tok_Load(f, &tok, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    LlmModel model;
    if (!Llm_ModelLoad(f, &model, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    RbmFile af;
    LlmAdapter adapter;
    const LlmAdapter* ad = nullptr;
    if (adapterPath != nullptr) {
        std::vector<uint8_t> adata;
        if (!Rbm_ReadFile(adapterPath->c_str(), &adata, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
        if (!Rbm_Parse(adata.data(), adata.size(), true, &af, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
        if (!Llm_AdapterLoad(af, model, Llm_ModelHash(f), &adapter, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
        ad = &adapter;
    }
    const LlmPath lp = kLlmPathTwin;
    LlmPool pool;
    LlmPool* pp = nullptr;
    if (threads > 1) {
        pool.Start(static_cast<int>(threads));
        pp = &pool;
    }

    // Prompt: the fixed sentence repeated until the encoded text reaches at least promptTokens ids; the trailing
    // partial repetition is cut off by the resize (a fresh encode each round keeps it exact).
    std::vector<int32_t> ids;
    std::string text;
    const std::string sentence = "The trader at the crossing sells eggs and buys shears at a fair price today. ";
    for (;;) {
        Tok_Encode(tok, text, false, &ids);
        if (ids.size() >= promptTokens) break;
        text += sentence;
    }
    ids.resize(promptTokens);

    // Grammar and flat trie, built once before the runs (not timed).
    GTrie trie;
    GFlatTrie flat;
    GDfa dfa;
    LlmGrammar g;  // dfa.g points at it for every run, so it outlives the runs
    if (mask == "dfa") {
        AiSchema schema;
        if (!AiSchema_Load(schemaId, &schema, &err)) {
            std::fprintf(stderr, "llmrun: %s\n", err.c_str());
            return 1;
        }
        AiJson ctx;
        if (!AiJson_Parse(ctxJson, &ctx, &err)) {
            std::fprintf(stderr, "llmrun: %s\n", err.c_str());
            return 1;
        }
        if (!AiGrammar_Compile(schema, ctx, &g, &err)) {
            std::fprintf(stderr, "llmrun: %s\n", err.c_str());
            return 1;
        }
        GMask_BuildTrie(tok, &trie);
        GMask_Flatten(trie, &flat);
        GDfa_Init(g, &dfa);
    }

    // Percentile of a sorted sample, maskbench's indexing: sorted[(size_t)(p*(size-1))]; 0 when nothing was measured.
    auto percentile = [](const std::vector<double>& sorted, double p) -> double {
        return sorted.empty() ? 0.0 : sorted[static_cast<size_t>(p * (sorted.size() - 1))];
    };

    for (size_t r = 1; r <= runs; ++r) {
        LlmKv kv;
        Llm_KvInit(model, &kv);
        std::vector<float> logits;

        // Timed prefill: default one Llm_ForwardToken per token; "batched" one Llm_ForwardPrefill.
        // An empty prompt skips the batched call (it returns false on T == 0).
        const auto prefillBegin = std::chrono::steady_clock::now();
        if (prefillMode == "batched") {
            if (!ids.empty() && !Llm_ForwardPrefill(model, lp, &kv, ids, &logits, ad, nullptr, pp)) {
                std::fprintf(stderr, "llmrun: prefill failed\n");
                return 1;
            }
        } else {
            for (int32_t id : ids) {
                if (!Llm_ForwardToken(model, lp, &kv, id, &logits, nullptr, ad, nullptr, pp)) {
                    std::fprintf(stderr, "llmrun: forward failed\n");
                    return 1;
                }
            }
        }
        const auto prefillEnd = std::chrono::steady_clock::now();
        const double prefillMs = std::chrono::duration<double, std::milli>(prefillEnd - prefillBegin).count();

        // "both": also time a batched prefill into a scratch cache; its first-token time reuses the first
        // step's mask+pick time (the two paths' logits are bit-identical).
        double batchedPrefillMs = 0.0;
        if (prefillMode == "both") {
            LlmKv kvB;
            Llm_KvInit(model, &kvB);
            std::vector<float> logitsB;
            const auto batchedBegin = std::chrono::steady_clock::now();
            if (!ids.empty() && !Llm_ForwardPrefill(model, lp, &kvB, ids, &logitsB, ad, nullptr, pp)) {
                std::fprintf(stderr, "llmrun: prefill failed\n");
                return 1;
            }
            batchedPrefillMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - batchedBegin).count();
        }

        std::vector<double> stepMs, maskMs;
        stepMs.reserve(tokens);
        maskMs.reserve(tokens);
        double firstTokenMs = 0.0;
        double firstStepMs = 0.0;
        int32_t st = dfa.start;  // reset each run; the DFA itself stays warm across runs
        LlmSampler sampler;
        if (mask == "dfa") Samp_Seed(&sampler, 0);  // greedy
        for (size_t i = 0; i < tokens; ++i) {
            // One step, timed as a whole: mask + pick + advance + forward.
            const auto stepBegin = std::chrono::steady_clock::now();
            // The mask part is timed on its own, like Llm_GenerateMaskedDfa's maskMs: from the mask lookup to the
            // token being chosen.
            const auto maskBegin = std::chrono::steady_clock::now();
            int32_t next;
            if (mask == "dfa") {
                const uint8_t* m = GDfa_Mask(&dfa, flat, st, logits.size());
                if (m == nullptr) {
                    std::fprintf(stderr, "llmrun: dfa fell back\n");
                    return 1;
                }
                next = Samp_Pick(&sampler, logits.data(), static_cast<int>(logits.size()), m);
                if (next == tok.eos) break;
                int32_t nxt = -1;
                if (GDfa_Advance(&dfa, tok, st, next, &nxt) != 1) {
                    std::fprintf(stderr, "llmrun: dfa advance failed\n");
                    return 1;
                }
                st = nxt;
            } else {
                next = Llm_Argmax(logits.data(), logits.size());
            }
            const auto pickEnd = std::chrono::steady_clock::now();
            // Time until the first token is chosen, prefill included.
            if (i == 0) {
                firstStepMs = std::chrono::duration<double, std::milli>(pickEnd - stepBegin).count();
                firstTokenMs = prefillMs + firstStepMs;
            }
            maskMs.push_back(std::chrono::duration<double, std::milli>(pickEnd - maskBegin).count());
            if (!Llm_ForwardToken(model, lp, &kv, next, &logits, nullptr, ad, nullptr, pp)) {
                std::fprintf(stderr, "llmrun: forward failed\n");
                return 1;
            }
            stepMs.push_back(std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - stepBegin).count());
        }

        const size_t decoded = stepMs.size();
        std::sort(stepMs.begin(), stepMs.end());
        std::sort(maskMs.begin(), maskMs.end());
        double decodeSec = 0.0;
        for (double t : stepMs) decodeSec += t / 1000.0;
        // Every rate is 0 when there is nothing to divide by (an empty prompt, no decoded step).
        std::printf("decbench run=%zu mask=%s prompt_tokens=%zu prefill_ms=%.1f prefill_tok_s=%.2f first_token_ms=%.1f decoded=%zu decode_tok_s=%.2f step_ms_p50=%.2f step_ms_p95=%.2f mask_ms_p50=%.3f mask_ms_p95=%.3f\n",
                    r, mask.c_str(), ids.size(), prefillMs,
                    prefillMs <= 0.0 ? 0.0 : static_cast<double>(ids.size()) / (prefillMs / 1000.0),
                    firstTokenMs, decoded,
                    decodeSec <= 0.0 ? 0.0 : static_cast<double>(decoded) / decodeSec,
                    percentile(stepMs, 0.50), percentile(stepMs, 0.95),
                    percentile(maskMs, 0.50), percentile(maskMs, 0.95));
        if (prefillMode == "both") {
            std::printf("decbench-batched run=%zu prompt_tokens=%zu prefill_ms=%.1f prefill_tok_s=%.2f first_token_ms=%.1f\n",
                        r, ids.size(), batchedPrefillMs,
                        batchedPrefillMs <= 0.0 ? 0.0 : static_cast<double>(ids.size()) / (batchedPrefillMs / 1000.0),
                        batchedPrefillMs + firstStepMs);
        }
        if (r == 1 && mask == "dfa") {
            std::fprintf(stderr, "llmrun: dfa warm after run 1\n");
        }
    }
    return 0;
}

int ServeBench(const std::string& path, uint32_t requests, uint32_t maxNew, uint32_t promptTokens) {
    std::vector<uint8_t> data;
    std::string err;
    RbmFile f;
    LlmModel model;
    if (!Rbm_ReadFile(path.c_str(), &data, &err) || !Rbm_Parse(data.data(), data.size(), true, &f, &err) ||
        !Llm_ModelLoad(f, &model, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    const auto t0 = std::chrono::steady_clock::now();
    const std::vector<LlmServeBenchRow> rows = Llm_ServeBench(model, kLlmPathTwin, requests, maxNew, promptTokens);
    const double totalMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    uint32_t totalTokens = 0;
    for (const LlmServeBenchRow& r : rows) {
        std::printf("servebench p=%d req=%u done=%u tok=%u\n", r.priority, r.submitted, r.done, r.tokens);
        totalTokens += r.tokens;
    }
    std::printf("servebench total_ms=%.1f tok=%u tok_s=%.2f\n", totalMs, totalTokens,
                totalMs > 0.0 ? static_cast<double>(totalTokens) / (totalMs / 1000.0) : 0.0);
    return 0;
}

// #3205: fit a LoRA adapter on a wire2 JSONL file and write the .rba bytes.
int Train(const std::string& modelPath, const std::string& dataPath, const std::string& outPath, LlmTrainFitOptions opt) {
    std::vector<uint8_t> data;
    std::string err;
    if (!Rbm_ReadFile(modelPath.c_str(), &data, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    RbmFile f;
    if (!Rbm_Parse(data.data(), data.size(), true, &f, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    LlmTokenizer tok;
    if (!Tok_Load(f, &tok, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    LlmModel model;
    if (!Llm_ModelLoad(f, &model, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    LlmTrainFitReport rep;
    std::vector<uint8_t> rba;
    if (!LlmTrainFit(model, tok, dataPath, opt, &rep, &rba, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    std::ofstream out(outPath, std::ios::binary | std::ios::trunc);
    if (!out) {
        std::fprintf(stderr, "llmrun: cannot write %s\n", outPath.c_str());
        return 1;
    }
    out.write(reinterpret_cast<const char*>(rba.data()), static_cast<std::streamsize>(rba.size()));
    out.close();
    if (!out) {
        std::fprintf(stderr, "llmrun: cannot write %s\n", outPath.c_str());
        return 1;
    }
    std::printf("loaded %zu skippedBad %zu skippedLong %zu trained %zu firstLoss %.6f lastLoss %.6f -> %s (%zu bytes)\n",
                rep.loaded, rep.skippedBad, rep.skippedLong, rep.trained, rep.firstLoss, rep.lastLoss, outPath.c_str(), rba.size());
    // #3104: reply-length stats of the loaded training targets (the masked-in tokens). LlmTrainFit does not
    // expose per-example lengths, so the data file is loaded a second time; a failed reload prints nothing.
    std::vector<LlmTrainExample> statExamples;
    size_t statSkipped = 0;
    std::string statErr;
    if (LlmTrainDataLoad(dataPath, tok, LlmTrainDataOptions{}, &statExamples, &statSkipped, &statErr)) {
        std::vector<size_t> lens;
        lens.reserve(statExamples.size());
        for (const auto& ex : statExamples) {
            size_t target = 0;
            for (size_t i = 0; i < ex.mask.size(); ++i) {
                if (ex.mask[i] != 0) ++target;
            }
            lens.push_back(target);
        }
        const LlmReplyStats rs = LlmReplyStatsCompute(lens, 44);  // shipped trader maxTokens, src/space/trader.cpp:288
        std::printf("reply tokens: n=%zu p50=%.1f p95=%.1f max=%zu over44=%.1f%%\n",
                    rs.n, rs.p50, rs.p95, rs.maxTokens, rs.overPct);
    }
    return 0;
}

int Selftest() {
    std::vector<uint8_t> data;
    std::string err;
    if (!Synth_Rbm(1, &data, &err)) {
        std::fprintf(stderr, "selftest FAILED: %s\n", err.c_str());
        return 1;
    }
    RbmFile f;
    if (!Rbm_Parse(data.data(), data.size(), true, &f, &err)) {
        std::fprintf(stderr, "selftest FAILED: %s\n", err.c_str());
        return 1;
    }
    if (f.tensors.size() != 20) {
        std::fprintf(stderr, "selftest FAILED: expected 20 tensors, got %zu\n", f.tensors.size());
        return 1;
    }
    std::printf("selftest ok\n");
    return 0;
}

int Fuzz(size_t n) {
    std::vector<uint8_t> base;
    std::string err;
    if (!Synth_Rbm(1, &base, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    if (base.empty()) {
        std::fprintf(stderr, "llmrun: synthetic model is empty\n");
        return 1;
    }

    uint64_t rng = 0x9E3779B97F4A7C15ull;
    size_t accepted = 0;
    size_t rejected = 0;
    for (size_t i = 0; i < n; ++i) {
        std::vector<uint8_t> buf = base;
        const uint32_t nMut = static_cast<uint32_t>(1 + (Xorshift64(&rng) % 4));
        for (uint32_t k = 0; k < nMut; ++k) {
            const size_t pos = static_cast<size_t>(Xorshift64(&rng) % buf.size());
            buf[pos] ^= static_cast<uint8_t>(1 + (Xorshift64(&rng) & 0xFF));
        }
        RbmFile f;
        if (Rbm_Parse(buf.data(), buf.size(), true, &f, &err)) {
            ++accepted;
        } else {
            ++rejected;
        }
    }
    std::printf("accepted %zu rejected %zu\n", accepted, rejected);
    return 0;
}

bool LoadTokenizer(const std::string& modelPath, LlmTokenizer* tok, std::string* err) {
    // Determine model type by extension
    bool isRbm = modelPath.size() >= 4 && modelPath.compare(modelPath.size() - 4, 4, ".rbm") == 0;
    bool isGguf = modelPath.size() >= 5 && modelPath.compare(modelPath.size() - 5, 5, ".gguf") == 0;

    if (isRbm) {
        std::vector<uint8_t> data;
        if (!Rbm_ReadFile(modelPath.c_str(), &data, err)) return false;
        RbmFile f;
        if (!Rbm_Parse(data.data(), data.size(), false, &f, err)) return false;
        if (!Tok_Load(f, tok, err)) return false;
    } else if (isGguf) {
        // Read at most the first 128 MiB with fopen/fread (bounded read, never the whole file)
        constexpr size_t kMaxGgufRead = 128u * 1024u * 1024u;  // 128 MiB
        std::FILE* fp = std::fopen(modelPath.c_str(), "rb");
        if (!fp) {
            *err = "cannot open " + modelPath;
            return false;
        }
        std::vector<uint8_t> buf(kMaxGgufRead);
        size_t n = std::fread(buf.data(), 1, kMaxGgufRead, fp);
        std::fclose(fp);
        buf.resize(n);

        GgufFile g;
        if (!Gguf_Parse(buf.data(), n, &g, err, true)) return false;

        // tokenizer.ggml.tokens (required)
        const GgufKv* kvTokens = Gguf_FindKv(g, "tokenizer.ggml.tokens");
        if (!kvTokens) {
            *err = "missing tokenizer.ggml.tokens";
            return false;
        }
        const std::vector<std::string>& tokens = kvTokens->strs;

        // tokenizer.ggml.merges (absent ok)
        std::vector<std::string> merges;
        const GgufKv* kvMerges = Gguf_FindKv(g, "tokenizer.ggml.merges");
        if (kvMerges) merges = kvMerges->strs;

        // tokenizer.ggml.token_type (absent -> empty vector)
        std::vector<uint8_t> types;
        const GgufKv* kvType = Gguf_FindKv(g, "tokenizer.ggml.token_type");
        if (kvType) {
            types.reserve(kvType->ints.size());
            for (int64_t v : kvType->ints) types.push_back(static_cast<uint8_t>(v));
        }

        // tokenizer.ggml.pre
        std::string pre = "qwen2";
        const GgufKv* kvPre = Gguf_FindKv(g, "tokenizer.ggml.pre");
        if (kvPre && kvPre->s == "qwen35") pre = "qwen35";

        // bos/eos/padding ids
        int32_t bos = -1, eos = -1, pad = -1;
        const GgufKv* kvBos = Gguf_FindKv(g, "tokenizer.ggml.bos_token_id");
        if (kvBos) bos = static_cast<int32_t>(kvBos->u);
        const GgufKv* kvEos = Gguf_FindKv(g, "tokenizer.ggml.eos_token_id");
        if (kvEos) eos = static_cast<int32_t>(kvEos->u);
        const GgufKv* kvPad = Gguf_FindKv(g, "tokenizer.ggml.padding_token_id");
        if (kvPad) pad = static_cast<int32_t>(kvPad->u);

        if (!Tok_FromParts(tokens, merges, types, pre, bos, eos, pad, tok, err)) return false;
    } else {
        *err = "model must be .rbm or .gguf";
        return false;
    }
    return true;
}

int Tokenize(const std::string& modelPath, const std::string& linesPath, bool parseSpecial) {
    LlmTokenizer tok;
    std::string err;
    if (!LoadTokenizer(modelPath, &tok, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }

    // --- read lines.txt ---
    constexpr size_t kMaxLine = 1u * 1024u * 1024u;   // 1 MiB per line cap
    constexpr size_t kMaxFile = 64u * 1024u * 1024u;  // 64 MiB file cap
    std::FILE* fp = std::fopen(linesPath.c_str(), "rb");
    if (!fp) {
        std::fprintf(stderr, "llmrun: cannot open %s\n", linesPath.c_str());
        return 1;
    }
    // Read entire file up to 64 MiB
    std::vector<uint8_t> fileData;
    {
        constexpr size_t kReadChunk = 64u * 1024u;  // 64 KiB
        uint8_t chunk[kReadChunk];
        size_t total = 0;
        while (total < kMaxFile) {
            size_t want = (kMaxFile - total < kReadChunk) ? (kMaxFile - total) : kReadChunk;
            size_t got = std::fread(chunk, 1, want, fp);
            fileData.insert(fileData.end(), chunk, chunk + got);
            total += got;
            if (got < want) break;
        }
    }
    std::fclose(fp);

    // --- split on '\n', strip one trailing '\r', cap at 1 MiB, process escapes ---
    size_t pos = 0;
    while (pos < fileData.size()) {   // a final newline does not start another (empty) line
        size_t nl = pos;
        while (nl < fileData.size() && fileData[nl] != '\n') ++nl;
        size_t end = nl;  // end of line content (before '\n' if present)
        if (end > pos && fileData[end - 1] == '\r') --end;  // strip one trailing '\r'

        // Cap at 1 MiB
        size_t lineEnd = (end - pos > kMaxLine) ? (pos + kMaxLine) : end;

        // Build the line, processing \n and \t escapes
        std::string line;
        line.reserve(lineEnd - pos);
        for (size_t i = pos; i < lineEnd; ++i) {
            if (fileData[i] == '\\' && i + 1 < lineEnd) {
                if (fileData[i + 1] == 'n') { line += '\n'; ++i; continue; }
                if (fileData[i + 1] == 't') { line += '\t'; ++i; continue; }
            }
            line += static_cast<char>(fileData[i]);
        }

        // Encode and print ids
        std::vector<int32_t> ids;
        Tok_Encode(tok, line, parseSpecial, &ids);
        for (size_t i = 0; i < ids.size(); ++i) {
            if (i > 0) std::printf(" ");
            std::printf("%d", ids[i]);
        }
        std::printf("\n");

        if (nl >= fileData.size()) break;
        pos = nl + 1;
    }

    return 0;
}

// Check a JSONL file against a schema: one report line per input line, then the failing count.
int Check(const std::string& schemaId, const std::string& path) {
    AiSchema s;
    std::string err;
    if (!AiSchema_Load(schemaId, &s, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    // Read at most the first 64 MiB with fopen/fread (bounded read, never the whole file)
    constexpr size_t kMaxRead = 64u * 1024u * 1024u;  // 64 MiB
    std::FILE* fp = std::fopen(path.c_str(), "rb");
    if (!fp) {
        std::fprintf(stderr, "llmrun: cannot open %s\n", path.c_str());
        return 1;
    }
    std::vector<uint8_t> buf(kMaxRead);
    size_t n = std::fread(buf.data(), 1, kMaxRead, fp);
    std::fclose(fp);
    buf.resize(n);

    std::string report;
    const int failures = AiSchema_CheckText(s, std::string(reinterpret_cast<const char*>(buf.data()), buf.size()), &report);
    std::fputs(report.c_str(), stdout);
    std::printf("checked: %d failing\n", failures);
    return failures == 0 ? 0 : 1;
}

// Benchmark mask computation (NFA or DFA) over a grammar walk.
// Parameters:
//   impl = "nfa" | "dfa": NFA (GMask_Compute) or DFA (GDfa_Mask).
//   walk = "mid" | "hash": how to choose the next token from allowed candidates.
//         mid = deterministic (step * 7919 mod count) index.
//         hash = splitmix64 hash of (step * 131071 + id), pick candidate with max hash.
// The first pass records chosen token ids; subsequent passes replay them.
int MaskBench(const std::string& modelPath, const std::string& schemaId, size_t steps,
              const std::string& ctxJson, const std::string& impl, const std::string& walk,
              bool verify, const std::string& evalsPath, size_t cases) {
    LlmTokenizer tok;
    std::string err;
    if (!LoadTokenizer(modelPath, &tok, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }

    // Time trie build
    auto tBuild = std::chrono::steady_clock::now();
    GTrie trie;
    GMask_BuildTrie(tok, &trie);
    auto tBuildEnd = std::chrono::steady_clock::now();
    double buildMs = std::chrono::duration<double, std::milli>(tBuildEnd - tBuild).count();

    // Time trie flatten (for DFA)
    GFlatTrie flat;
    auto tFlat = std::chrono::steady_clock::now();
    GMask_Flatten(trie, &flat);
    auto tFlatEnd = std::chrono::steady_clock::now();
    double flatMs = std::chrono::duration<double, std::milli>(tFlatEnd - tFlat).count();

    AiSchema schema;
    if (!AiSchema_Load(schemaId, &schema, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    std::printf("vocab %d trie_nodes %zu build_ms %.3f flatten_ms %.3f\n", trie.vocab, trie.nodes.size(), buildMs, flatMs);

    std::vector<AiJson> ctxs;
    if (!evalsPath.empty() && verify) {
        FILE* f = fopen(evalsPath.c_str(), "rb");
        if (f == nullptr) {
            std::fprintf(stderr, "llmrun: cannot open %s\n", evalsPath.c_str());
            return 1;
        }
        std::string text;
        char buf[4096];
        size_t got;
        while ((got = fread(buf, 1, sizeof(buf), f)) > 0) text.append(buf, got);
        fclose(f);

        size_t pos = 0;
        while (pos < text.size() && ctxs.size() < cases) {
            size_t nl = text.find('\n', pos);
            std::string line = nl == std::string::npos ? text.substr(pos) : text.substr(pos, nl - pos);
            pos = nl == std::string::npos ? text.size() : nl + 1;
            if (line.empty()) continue;
            AiJson j;
            if (!AiJson_Parse(line, &j, &err)) continue;
            const AiJson* ctx = j.Get("ctx");
            if (ctx == nullptr) continue;
            ctxs.push_back(*ctx);
        }
    } else {
        AiJson ctx;
        if (!AiJson_Parse(ctxJson, &ctx, &err)) {
            std::fprintf(stderr, "llmrun: %s\n", err.c_str());
            return 1;
        }
        ctxs.push_back(ctx);
    }
    if (ctxs.empty()) {
        std::fprintf(stderr, "llmrun: no contexts\n");
        return 1;
    }

    bool isMidWalk = (walk == "mid");

    // Helper: compute candidates from a mask (size = trie.vocab), return ascending non-eos ids.
    auto candidatesFromMask = [&](const uint8_t* mask) {
        std::vector<int> candidates;
        for (int i = 0; i < trie.vocab; ++i) {
            if (mask[i] && i != tok.eos) candidates.push_back(i);
        }
        return candidates;
    };

    // Helper: choose next token id from candidates using the walk strategy.
    auto chooseWalk = [&](size_t step, const std::vector<int>& candidates) -> int32_t {
        size_t count = candidates.size();
        if (count == 0) return -1;
        if (isMidWalk) {
            size_t pick = (step * 7919u) % count;
            return static_cast<int32_t>(candidates[pick]);
        } else {
            // hash: pick the candidate with the largest splitmix64(step * 131071 + id)
            uint64_t bestHash = 0;
            int32_t bestId = candidates[0];
            for (int id : candidates) {
                uint64_t h = SplitMix64Mix(static_cast<uint64_t>(step) * 131071ULL + static_cast<uint64_t>(id));
                if (h > bestHash) {
                    bestHash = h;
                    bestId = id;
                }
            }
            return bestId;
        }
    };

    // Helper: print a timing summary line.
    auto printSummary = [&](const char* label, std::vector<double>& times) {
        size_t S = times.size();
        if (S == 0) {
            std::printf("%s steps 0 mean_ms 0 p50_ms 0 p95_ms 0 max_ms 0\n", label);
            return;
        }
        std::sort(times.begin(), times.end());
        double sum = 0;
        for (double t : times) sum += t;
        double mean = sum / static_cast<double>(S);
        double p50 = times[static_cast<size_t>(0.50 * static_cast<double>(S - 1))];
        double p95 = times[static_cast<size_t>(0.95 * static_cast<double>(S - 1))];
        double maxMs = times[S - 1];
        std::printf("%s steps %zu mean_ms %.3f p50_ms %.3f p95_ms %.3f max_ms %.3f\n",
                    label, S, mean, p50, p95, maxMs);
    };

    if (verify) {
        // --verify: check GDfa against GMask_Compute in lock-step, three runs per ctx.
        size_t totalSteps = 0, totalMismatches = 0;
        for (const AiJson& ctx : ctxs) {
            LlmGrammar g;
            if (!AiGrammar_Compile(schema, ctx, &g, &err)) {
                std::fprintf(stderr, "llmrun: %s\n", err.c_str());
                return 1;
            }
            for (int pass = 0; pass < 3; ++pass) {
                // cold: fresh GDfa with memoCap 64; warm: the same GDfa replaying the walk; memoCap 2: fresh GDfa.
                GDfa d;
                GDfa_Init(g, &d);
                d.memoCap = (pass == 2) ? 2 : 64;
                int32_t s = d.start;
                std::vector<int> set;
                Gram_Start(g, &set);
                std::vector<int32_t> chosenIds;
                for (size_t step = 0; step < steps; ++step) {
                    std::vector<uint8_t> allowed;
                    GMask_Compute(g, trie, set, &allowed);
                    const uint8_t* mask = GDfa_Mask(&d, flat, s, static_cast<size_t>(trie.vocab));
                    if (!mask) { ++totalMismatches; break; }  // overflow
                    if (memcmp(mask, allowed.data(), static_cast<size_t>(trie.vocab)) != 0) { ++totalMismatches; break; }
                    std::vector<int> candidates = candidatesFromMask(mask);
                    if (candidates.empty()) break;
                    int32_t chosenId = chooseWalk(step, candidates);
                    chosenIds.push_back(chosenId);
                    std::vector<int> nextSet;
                    if (!GMask_Advance(g, tok, set, chosenId, &nextSet)) { ++totalMismatches; break; }
                    int32_t nextS = -1;
                    if (GDfa_Advance(&d, tok, s, chosenId, &nextS) != 1 || d.sets[nextS] != nextSet) {
                        ++totalMismatches;
                        break;
                    }
                    set = std::move(nextSet);
                    s = nextS;
                    ++totalSteps;
                }
                if (pass == 1) {
                    // warm: replay the cold walk on the same GDfa.
                    int32_t replayS = d.start;
                    std::vector<int> replaySet;
                    Gram_Start(g, &replaySet);
                    for (int32_t id : chosenIds) {
                        std::vector<uint8_t> allowed;
                        GMask_Compute(g, trie, replaySet, &allowed);
                        const uint8_t* mask = GDfa_Mask(&d, flat, replayS, static_cast<size_t>(trie.vocab));
                        if (!mask) { ++totalMismatches; break; }
                        if (memcmp(mask, allowed.data(), static_cast<size_t>(trie.vocab)) != 0) { ++totalMismatches; break; }
                        std::vector<int> nextSet;
                        if (!GMask_Advance(g, tok, replaySet, id, &nextSet)) { ++totalMismatches; break; }
                        int32_t nextS = -1;
                        if (GDfa_Advance(&d, tok, replayS, id, &nextS) != 1 || d.sets[nextS] != nextSet) {
                            ++totalMismatches;
                            break;
                        }
                        replaySet = std::move(nextSet);
                        replayS = nextS;
                        ++totalSteps;
                    }
                }
            }
        }
        std::printf("verify cases %zu steps %zu mismatches %zu\n", ctxs.size(), totalSteps, totalMismatches);
        return totalMismatches > 0 ? 1 : 0;
    }

    // Benchmarking: only the first ctx, as before.
    AiJson ctx = ctxs[0];
    LlmGrammar g;
    if (!AiGrammar_Compile(schema, ctx, &g, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }

    // For replay: record the chosen token id at each step.
    std::vector<int32_t> chosenIds;
    chosenIds.reserve(steps);

    bool isNfa = (impl == "nfa");

    if (isNfa) {
        // NFA: one pass exactly as today (GMask_Compute / GMask_Advance).
        std::vector<int> set;
        Gram_Start(g, &set);

        std::vector<double> times;
        times.reserve(steps);

        for (size_t step = 0; step < steps; ++step) {
            std::vector<uint8_t> allowed;
            auto t0 = std::chrono::steady_clock::now();
            GMask_Compute(g, trie, set, &allowed);
            auto t1 = std::chrono::steady_clock::now();
            times.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());

            // Collect allowed non-eos token ids in id order (ascending).
            std::vector<int> candidates;
            for (int i = 0; i < static_cast<int>(allowed.size()); ++i) {
                if (allowed[i] && i != tok.eos) {
                    candidates.push_back(i);
                }
            }
            if (candidates.empty()) break;

            int32_t chosenId = chooseWalk(step, candidates);
            chosenIds.push_back(chosenId);

            std::vector<int> nextSet;
            if (!GMask_Advance(g, tok, set, chosenId, &nextSet)) {
                break;
            }
            set = std::move(nextSet);
        }

        printSummary("mask", times);
        return 0;
    }

    // DFA path.
    // Pass 1 (cold): fresh DFA, times include the lazy fill; drive the walk with GDfa_Mask and GDfa_Advance.
    GDfa d;
    GDfa_Init(g, &d);
    d.memoCap = 0;  // memo off for cold pass

    std::vector<double> coldTimes;
    coldTimes.reserve(steps);

    int32_t s = d.start;
    for (size_t step = 0; step < steps; ++step) {
        auto t0 = std::chrono::steady_clock::now();
        const uint8_t* mask = GDfa_Mask(&d, flat, s, static_cast<size_t>(trie.vocab));
        auto t1 = std::chrono::steady_clock::now();
        if (!mask) break;  // overflow
        coldTimes.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());

        std::vector<int> candidates = candidatesFromMask(mask);
        if (candidates.empty()) break;

        int32_t chosenId = chooseWalk(step, candidates);
        chosenIds.push_back(chosenId);

        int32_t nextS = -1;
        int32_t adv = GDfa_Advance(&d, tok, s, chosenId, &nextS);
        if (adv != 1) break;
        s = nextS;
    }

    printSummary("mask", coldTimes);

    // Pass 2 (warm): same DFA d, replay the recorded ids, timing mask calls only.
    {
        std::vector<double> warmTimes;
        warmTimes.reserve(chosenIds.size());

        int32_t replayS = d.start;
        for (int32_t id : chosenIds) {
            auto t0 = std::chrono::steady_clock::now();
            const uint8_t* mask = GDfa_Mask(&d, flat, replayS, static_cast<size_t>(trie.vocab));
            auto t1 = std::chrono::steady_clock::now();
            if (!mask) break;
            warmTimes.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());

            int32_t nextS = -1;
            int32_t adv = GDfa_Advance(&d, tok, replayS, id, &nextS);
            if (adv != 1) break;
            replayS = nextS;
        }

        printSummary("warm", warmTimes);
    }

    // Pass 3 (memo): set memoCap = 64, replay once untimed to fill the memo, then replay timed.
    {
        d.memoCap = 64;

        // First replay: untimed, to fill the memo.
        {
            int32_t replayS = d.start;
            for (int32_t id : chosenIds) {
                const uint8_t* mask = GDfa_Mask(&d, flat, replayS, static_cast<size_t>(trie.vocab));
                if (!mask) break;
                int32_t nextS = -1;
                int32_t adv = GDfa_Advance(&d, tok, replayS, id, &nextS);
                if (adv != 1) break;
                replayS = nextS;
            }
        }

        // Second replay: timed.
        {
            std::vector<double> memoTimes;
            memoTimes.reserve(chosenIds.size());

            int32_t replayS = d.start;
            for (int32_t id : chosenIds) {
                auto t0 = std::chrono::steady_clock::now();
                const uint8_t* mask = GDfa_Mask(&d, flat, replayS, static_cast<size_t>(trie.vocab));
                auto t1 = std::chrono::steady_clock::now();
                if (!mask) break;
                memoTimes.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());

                int32_t nextS = -1;
                int32_t adv = GDfa_Advance(&d, tok, replayS, id, &nextS);
                if (adv != 1) break;
                replayS = nextS;
            }

            printSummary("memo", memoTimes);
        }
    }

    // Print DFA stats.
    std::printf("dfa_states %zu trans_filled %zu memo_hits %zu memo_misses %zu\n",
                d.sets.size(), d.transFilled, d.memoHits, d.memoMisses);

    return 0;
}

// Benchmark mat-vec throughput for a Qwen3-1.7B-class decode token across 28 layers.
int Bench(const char* qname, int threads, int tokens) {
    if (threads < 1 || tokens < 1) { std::fprintf(stderr, "llmrun bench: threads and tokens must be >= 1\n"); return 2; }
    // Determine quant id, block elems, block bytes
    uint32_t quant;
    uint64_t blockElems, blockBytes;
    if (std::strcmp(qname, "q8") == 0) {
        quant = 8; blockElems = 32; blockBytes = 34;
    } else if (std::strcmp(qname, "q6k") == 0) {
        quant = 14; blockElems = 256; blockBytes = 210;
    } else if (std::strcmp(qname, "q4k") == 0) {
        quant = 12; blockElems = 256; blockBytes = 144;
    } else {
        std::fprintf(stderr, "llmrun bench: unknown quant '%s'\n", qname);
        return 1;
    }

    // Shapes for one layer: (rows, rowLen)
    struct Shape { uint64_t rows, rowLen; };
    const Shape layerShapes[] = {
        {2048, 2048},   // q
        {1024, 2048},   // k
        {1024, 2048},   // v
        {2048, 2048},   // o
        {6144, 2048},   // gate
        {6144, 2048},   // up
        {2048, 6144},   // down
    };
    const Shape headShape = {151936, 2048};
    const int numLayers = 28;

    // Helper to compute rowBytes
    auto calcRowBytes = [&](uint64_t rowLen) -> uint64_t {
        return rowLen / blockElems * blockBytes;
    };

    // Xorshift64 state for filling weight data
    uint64_t rngState = 0xDEADBEEF12345678ULL;

    // Allocate all weight matrices (one vector per matrix so a token streams the whole model)
    struct WeightMat {
        std::vector<uint8_t> data;
        LlmMat mat;
    };

    // Per-layer weights: 7 matrices each, plus 1 head
    std::vector<WeightMat> allWeights;
    uint64_t totalWeightBytes = 0;

    auto fillWeight = [&](uint64_t rows, uint64_t rowLen) -> WeightMat {
        uint64_t rb = calcRowBytes(rowLen);
        WeightMat wm;
        wm.mat.rows = rows;
        wm.mat.rowLen = rowLen;
        wm.mat.rowBytes = rb;
        wm.mat.quant = quant;
        wm.data.resize(rows * rb);
        // Fill with Xorshift64
        for (size_t i = 0; i < wm.data.size(); i += 8) {
            uint64_t r = Xorshift64(&rngState);
            size_t remaining = wm.data.size() - i;
            size_t copyN = remaining < 8 ? remaining : 8;
            std::memcpy(wm.data.data() + i, &r, copyN);
        }
        // Overwrite f16 scale bytes with 0x2400 little-endian (bytes: 0x00, 0x24)
        // Determine scale byte offsets per quant
        uint64_t scaleOff = 0, scaleLen = 0;
        if (quant == 8) { scaleOff = 0; scaleLen = 2; }       // Q8_0: bytes 0-1
        else if (quant == 14) { scaleOff = 208; scaleLen = 2; } // Q6_K: bytes 208-209
        else if (quant == 12) { scaleOff = 0; scaleLen = 4; }  // Q4_K: bytes 0-3
        // 0x2400 LE = 0x00, 0x24
        uint8_t scaleBytes[4] = {0x00, 0x24, 0x00, 0x24};
        uint64_t numBlocks = (rowLen / blockElems) * rows;
        for (uint64_t b = 0; b < numBlocks; b++) {
            uint8_t* blockPtr = wm.data.data() + b * blockBytes + scaleOff;
            std::memcpy(blockPtr, scaleBytes, scaleLen);
        }
        wm.mat.data = wm.data.data();
        totalWeightBytes += wm.data.size();
        return wm;
    };

    // Allocate all layer weights
    for (int L = 0; L < numLayers; L++) {
        for (const Shape& s : layerShapes) {
            allWeights.push_back(fillWeight(s.rows, s.rowLen));
        }
    }
    // Head weight
    allWeights.push_back(fillWeight(headShape.rows, headShape.rowLen));

    // Input buffers: one per distinct rowLen
    // Distinct rowLens: 2048, 6144
    std::vector<float> xBuf2048(2048);
    std::vector<float> xBuf6144(6144);
    for (uint64_t i = 0; i < 2048; i++) xBuf2048[i] = ((i * 37) % 101) / 50.0f - 1.0f;
    for (uint64_t i = 0; i < 6144; i++) xBuf6144[i] = ((i * 37) % 101) / 50.0f - 1.0f;

    // Output buffer: max rows across all matrices (151936 for head)
    std::vector<float> yBuf(151936);

    // Start pool
    LlmPool pool;
    pool.Start(threads);
    pool.SetPriority(kLlmPrioBelowNormal);

    // Run one token: for each layer do q,k,v,o,gate,up,down then head
    auto runToken = [&]() {
        int wIdx = 0;
        for (int L = 0; L < numLayers; L++) {
            // q: rows=2048, rowLen=2048
            Llm_MatVecPool(&pool, allWeights[wIdx].mat, xBuf2048.data(), yBuf.data()); wIdx++;
            // k: rows=1024, rowLen=2048
            Llm_MatVecPool(&pool, allWeights[wIdx].mat, xBuf2048.data(), yBuf.data()); wIdx++;
            // v: rows=1024, rowLen=2048
            Llm_MatVecPool(&pool, allWeights[wIdx].mat, xBuf2048.data(), yBuf.data()); wIdx++;
            // o: rows=2048, rowLen=2048
            Llm_MatVecPool(&pool, allWeights[wIdx].mat, xBuf2048.data(), yBuf.data()); wIdx++;
            // gate: rows=6144, rowLen=2048
            Llm_MatVecPool(&pool, allWeights[wIdx].mat, xBuf2048.data(), yBuf.data()); wIdx++;
            // up: rows=6144, rowLen=2048
            Llm_MatVecPool(&pool, allWeights[wIdx].mat, xBuf2048.data(), yBuf.data()); wIdx++;
            // down: rows=2048, rowLen=6144
            Llm_MatVecPool(&pool, allWeights[wIdx].mat, xBuf6144.data(), yBuf.data()); wIdx++;
        }
        // head: rows=151936, rowLen=2048
        Llm_MatVecPool(&pool, allWeights[wIdx].mat, xBuf2048.data(), yBuf.data());
    };

    // Warm-up
    runToken();

    // Timed tokens
    auto t0 = std::chrono::steady_clock::now();
    for (int t = 0; t < tokens; t++) {
        runToken();
    }
    auto t1 = std::chrono::steady_clock::now();

    pool.Stop();

    double elapsed = std::chrono::duration<double, std::milli>(t1 - t0).count();
    double msPerToken = elapsed / tokens;
    double tokensPerSec = tokens / (elapsed / 1000.0);
    double gbPerSec = (static_cast<double>(totalWeightBytes) / (1024.0 * 1024.0 * 1024.0)) / (msPerToken / 1000.0);

    // ISA name
    const char* isaName = "scalar";
    LlmIsa isa = Llm_IsaActive();
    if (isa == kLlmIsaAvx2) isaName = "avx2";
    else if (isa == kLlmIsaAvx512) isaName = "avx512";

    std::printf("bench quant=%s isa=%s threads=%d weights=%.2fMB ms/token=%.3f tokens/s=%.2f GB/s=%.2f\n",
                qname, isaName, threads,
                static_cast<double>(totalWeightBytes) / (1024.0 * 1024.0),
                msPerToken, tokensPerSec, gbPerSec);

    return 0;
}

}  // namespace

namespace {
// Mirrors EngineSplitPrefix (src/space/llm.cpp): a system-only encode of splitText is a prefix of `all`; a strict
// prefix of the persona drops its two end tokens. The 16-token floor keeps short personas on the full path.
bool GameTimingSplit(const LlmTokenizer& tok, const std::string& persona, const std::string& splitText,
                     const std::vector<int32_t>& all, std::vector<int32_t>* prefixTokens, std::vector<int32_t>* rest) {
    if (splitText.empty()) return false;
    std::vector<LlmChatMessage> sys; sys.push_back({"system", splitText});
    std::vector<int32_t> ids;
    if (!Tok_ChatML(tok, sys, false, &ids, nullptr)) return false;
    size_t len = ids.size();
    if (splitText.size() < persona.size()) { if (ids.size() < 3) return false; len = ids.size() - 2; }
    if (len < 16 || len > all.size()) return false;
    if (!std::equal(ids.begin(), ids.begin() + static_cast<ptrdiff_t>(len), all.begin())) return false;
    prefixTokens->assign(ids.begin(), ids.begin() + static_cast<ptrdiff_t>(len));
    rest->assign(all.begin() + static_cast<ptrdiff_t>(len), all.end());
    return true;
}
// Mirrors EnginePrefixKey with no adapter: same field order and FNV seed, so a prefix is never reused across models.
uint64_t GameTimingKey(const LlmModel& m, uint64_t weightsHash, const std::vector<int32_t>& tokens) {
    std::vector<uint8_t> buf;
    auto append = [&buf](const void* p, size_t n) { const uint8_t* b = static_cast<const uint8_t*>(p); buf.insert(buf.end(), b, b + n); };
    append(&m.id, sizeof(m.id)); append(&weightsHash, sizeof(weightsHash));
    const uint64_t baseHash = 0ull; append(&baseHash, sizeof(baseHash));
    const uint32_t rank = 0u; append(&rank, sizeof(rank));
    const uint64_t adId = 0ull; append(&adId, sizeof(adId));
    const uint32_t scaleBits = 0u; append(&scaleBits, sizeof(scaleBits));
    const uint8_t quant = 0u; append(&quant, sizeof(quant));  // f32 prefixes only
    for (int32_t t : tokens) { uint32_t u = static_cast<uint32_t>(t); append(&u, sizeof(u)); }
    return Rbm_Fnv1a64(buf.data(), buf.size(), 1469598103934665603ull);
}
}  // namespace

#ifdef _WIN32
static uint64_t ResidentMib() { return 0; }  // no /proc/self/statm or sysconf on Windows
#else
static uint64_t ResidentMib() {
    std::ifstream in("/proc/self/statm");
    if (!in) return 0;
    uint64_t total = 0, resident = 0;
    if (!(in >> total >> resident)) return 0;
    long pageSize = sysconf(_SC_PAGESIZE);
    if (pageSize <= 0) pageSize = 4096;  // fallback page size in bytes
    return resident * static_cast<uint64_t>(pageSize) / (1024u * 1024u);
}
#endif

// Times the game's trader talk path, base model only: llmrun links engine only, so src/space
// Trader_PlanTalk/Trader_BuildTalkRequest cannot be called. This mirrors only the base-model request
// (Trader_BuildTalkRequest minus the adapter fields) on engine APIs. One-shot turn 1, then, when
// conv_kv is enabled, fresh ConvKv turns 1 and 2, each a fresh single-user-message request.
int GameTiming(const std::string& path, size_t runs, bool dry, bool shortInputs = false) {
    TraderTalkResult r;
    // Short mode only: the byte-level fixture tokenizer makes every byte a token, so the real 200
    // own-position ConvKv cap (kLlmConvKvLimit) only fits with a short persona and player lines.
    r.action = "talk"; r.tier = "neutral"; r.tone = "plain";
    if (shortInputs) {
        r.name = "O"; r.trade = "t"; r.temper = "c"; r.speech = "p"; r.place = "m"; r.time = "a";
    } else {
        r.name = "Otto"; r.trade = "trader"; r.temper = "calm"; r.speech = "plain"; r.place = "market"; r.time = "morning";
    }
    r.sells = {"egg"}; r.buys = {"shears"};
    const std::string sharedPrefix = Trader_TalkSharedPrefix();
    const uint32_t maxNew = kTraderTalkMaxTokens;
    const std::string grammar = AiGrammar_TalkText();
    const bool emptyThink = kTraderTalkThinkBlock;
    const TraderTalkPrompt dryPrompt = Trader_BuildTalk(r, "What is your best price?");
    if (dry) {
        std::printf("game-timing dry base_only=1 prompt_chars=%zu shared_prefix_chars=%zu user_chars=%zu max_tokens=%u\n",
                    dryPrompt.system.size(), sharedPrefix.size(), dryPrompt.user.size(), maxNew);
        return 0;
    }
    std::vector<uint8_t> data; std::string err;
    if (!Rbm_ReadFile(path.c_str(), &data, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
    RbmFile f; if (!Rbm_Parse(data.data(), data.size(), true, &f, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
    LlmTokenizer tok; if (!Tok_Load(f, &tok, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
    LlmModel model; if (!Llm_ModelLoad(f, &model, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
    const uint64_t weightsHash = Rbm_Fnv1a64(data.data(), data.size());
    const char* poolEnv = getenv("RAYLIBGAME_LLM_ENGINE_POOL");
    const bool usePool = poolEnv == nullptr || std::strcmp(poolEnv, "0") != 0;
    LlmPool* pool = usePool ? Llm_SharedPool() : nullptr;
    const LlmPath lp = pool != nullptr ? kLlmPathTwin : kLlmPathRef;
    const char* convEnv = getenv("RAYLIBGAME_LLM_CONV_KV");
    const bool convKv = convEnv != nullptr && std::strcmp(convEnv, "1") == 0;
    LlmGrammar g;
    if (!Gram_CompileText(grammar, "root", &g, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
    std::shared_ptr<const GTrie> trie = GMask_TrieCached(tok);
    LlmSampler sampler; Samp_Seed(&sampler, 0);
    LlmPrefixCache prefixes;
    std::printf("game-timing base_only=1 inputs=%s conv_kv=%d pool=%d\n", shortInputs ? "short" : "game", convKv ? 1 : 0, pool != nullptr ? 1 : 0);
    if (convKv) std::printf("resident_mib=%llu phase=before\n", static_cast<unsigned long long>(ResidentMib()));
    auto prefixFor = [&](const std::string& persona, const std::vector<int32_t>& all,
                         std::shared_ptr<const LlmKvPrefix>* prefix, std::vector<int32_t>* ids) -> bool {
        *ids = all; prefix->reset();
        const char* prefixEnv = getenv("RAYLIBGAME_LLM_PREFIX");
        if (prefixEnv != nullptr && std::strcmp(prefixEnv, "0") == 0) return true;
        std::vector<int32_t> prefixTokens;
        bool split = false;
        if (!sharedPrefix.empty() && persona.size() >= sharedPrefix.size() &&
            persona.compare(0, sharedPrefix.size(), sharedPrefix) == 0)
            split = GameTimingSplit(tok, persona, sharedPrefix, all, &prefixTokens, ids);
        if (!split) split = GameTimingSplit(tok, persona, persona, all, &prefixTokens, ids);
        if (!split) return true;
        const uint64_t key = GameTimingKey(model, weightsHash, prefixTokens);
        *prefix = prefixes.Find(key);
        if (*prefix) return true;
        auto pre = std::make_shared<LlmKvPrefix>();
        if (!Llm_KvPrefixBuild(model, lp, nullptr, prefixTokens, pre.get())) {
            std::fprintf(stderr, "llmrun: kv prefix build failed\n"); return false;
        }
        pre->key = key;
        if (prefixTokens.size() <= 1024) *prefix = prefixes.Insert(pre);  // longer prefixes are used but never cached: memory cap
        else *prefix = pre;
        return true;
    };
    auto doRun = [&](const std::string& mode, int turn, size_t run, const std::string& line, ConvKv* conv, int convIdx) -> int {
        Samp_Seed(&sampler, 0);  // fresh seed per request, as LlmEngineRun
        const TraderTalkPrompt prompt = Trader_BuildTalk(r, line);
        std::vector<int32_t> all; std::string e;
        if (!Tok_ChatML(tok, {{"system", prompt.system}, {"user", prompt.user}}, true, &all, &e)) {
            std::fprintf(stderr, "llmrun: %s\n", e.c_str()); return 1;
        }
        if (emptyThink && !Trader_AppendEmptyThink(tok, &all, &e)) { std::fprintf(stderr, "llmrun: %s\n", e.c_str()); return 1; }
        const uint32_t cap = static_cast<uint32_t>(std::min(model.ctx, 4096u));
        if (all.size() > cap) { std::fprintf(stderr, "llmrun: prompt too long: %zu tokens > %u\n", all.size(), cap); return 1; }
        if (all.size() + maxNew > cap) { std::fprintf(stderr, "llmrun: prompt plus maxNew exceeds context\n"); return 1; }
        std::vector<int32_t> ids;
        std::shared_ptr<const LlmKvPrefix> prefix;
        if (!prefixFor(prompt.system, all, &prefix, &ids)) return 1;
        const uint32_t prefixLen = prefix ? prefix->len : 0u;
        if (conv != nullptr) {
            std::vector<int32_t> known;
            if (!Tok_ChatML(tok, {{"system", prompt.system}}, false, &known, nullptr)) {
                std::fprintf(stderr, "llmrun: system-only encode failed\n"); return 1;
            }
            if (!Llm_ConvKvPrefill(model, lp, conv, weightsHash, known, pool, nullptr, prefix)) {
                std::fprintf(stderr, "llmrun: conv kv prefill failed\n"); return 1;
            }
        }
        std::vector<int32_t> out; bool finished = false; size_t prefilled = 0; bool fallback = false;
        bool first = false;
        std::chrono::steady_clock::time_point tFirst;
        const auto start = std::chrono::steady_clock::now();
        std::function<void(uint32_t)> onToken = [&](uint32_t) { if (!first) { first = true; tFirst = std::chrono::steady_clock::now(); } };
        const uint64_t poolWaitBefore = pool ? pool->WaitNs() : 0;
        bool ok = false;
        if (conv != nullptr && Llm_ConvKvFits(model, all.size(), prefixLen, maxNew)) {
            try {
                ok = Llm_GenerateMasked(model, lp, conv, weightsHash, all, maxNew, tok, *trie, g, &sampler,
                                        &out, &finished, nullptr, pool, nullptr, prefix, &onToken, nullptr, &prefilled);
            } catch (const std::bad_alloc&) { fallback = true; }
            if (!ok && fallback) {
                Samp_Seed(&sampler, 0); first = false;
                ok = Llm_GenerateMasked(model, lp, ids, maxNew, tok, *trie, g, &sampler, &out, &finished,
                                        nullptr, pool, nullptr, prefix, &onToken);
                prefilled = ids.size();
            }
        } else {
            if (conv != nullptr) fallback = true;
            ok = Llm_GenerateMasked(model, lp, ids, maxNew, tok, *trie, g, &sampler, &out, &finished,
                                    nullptr, pool, nullptr, prefix, &onToken);
            prefilled = ids.size();
        }
        const auto end = std::chrono::steady_clock::now();
        if (!first) tFirst = end;  // no token: whole run counts as prefill
        const double totalMs = std::chrono::duration<double, std::milli>(end - start).count();
        const double prefillMs = std::chrono::duration<double, std::milli>(tFirst - start).count();
        const double decodeMs = totalMs - prefillMs;
        const double poolWaitMs = pool ? (pool->WaitNs() - poolWaitBefore) / 1e6 : 0.0;
        const double tokS = prefillMs > 0.0 ? static_cast<double>(prefilled) / (prefillMs / 1000.0) : 0.0;
        std::printf("game-timing mode=%s turn=%d run=%zu conv=%d prompt_tokens=%zu prefix_tokens=%u prefilled=%zu "
                    "prefill_ms=%.3f prefill_tok_s=%.2f decode_ms=%.3f total_ms=%.3f generated=%zu finished=%d "
                    "fallback=%d path=%s pool=%d queue_ms=%.3f pool_wait_ms=%.3f\n",
                    fallback && mode == "conv" ? "one-shot" : mode.c_str(), turn, run, convIdx, all.size(), prefixLen,
                    prefilled, prefillMs, tokS, decodeMs, totalMs, out.size(), finished ? 1 : 0, fallback ? 1 : 0,
                    pool != nullptr ? "twin" : "ref", pool != nullptr ? 1 : 0, 0.0, poolWaitMs);
        if (!ok) { std::fprintf(stderr, "llmrun: generation failed\n"); return 1; }
        // Unfinished generation is a normal timed result: the line above prints finished=0.
        return 0;
    };
    std::vector<ConvKv> keptConvs;  // kept alive for the whole run loop to measure resident growth
    if (convKv) keptConvs.resize(2);
    for (size_t run = 1; run <= runs; ++run) {
        if (doRun("one-shot", 1, run, "What is your best price?", nullptr, -1) != 0) return 1;
        if (convKv) {
            for (ConvKv& conv : keptConvs) conv = ConvKv{};  // fresh turn 1 each run
            const std::string convTurn1 = shortInputs ? "Hi?" : "What is your best price?";
            const std::string convTurn2 = shortInputs ? "Ok?" : "What do you sell?";
            for (size_t ci = 0; ci < keptConvs.size(); ++ci) {
                ConvKv& conv = keptConvs[ci];
                if (doRun("conv", 1, run, convTurn1, &conv, static_cast<int>(ci)) != 0) return 1;
                if (doRun("conv", 2, run, convTurn2, &conv, static_cast<int>(ci)) != 0) return 1;
            }
        }
    }
    if (convKv) {
        uint64_t keptBytes = 0;
        for (const ConvKv& conv : keptConvs)
            keptBytes += (conv.kv.k.size() + conv.kv.v.size()) * sizeof(float) +
                         (conv.kv.kq.size() + conv.kv.vq.size()) * sizeof(LlmQ8Block);
        std::printf("game-timing kept_kv_bytes=%llu convs=%zu\n", static_cast<unsigned long long>(keptBytes), keptConvs.size());
    }
    if (convKv) std::printf("resident_mib=%llu phase=after-two-convs\n", static_cast<unsigned long long>(ResidentMib()));
    return 0;
}

// #3123: input lines are plain text, or JSON rows whose "line" string is the player's line.
bool ReadPlayerLines(const std::string& linesPath, size_t limit, std::vector<std::string>* out) {
    std::ifstream in(linesPath);
    if (!in) { std::fprintf(stderr, "llmrun: cannot open %s\n", linesPath.c_str()); return false; }
    std::string raw; size_t row = 0;
    while (std::getline(in, raw)) {
        if (!raw.empty() && raw.back() == '\r') raw.pop_back();
        if (raw.empty()) continue;
        ++row;
        if (raw.front() == '{') {
            AiJson j; std::string err;
            const AiJson* v = AiJson_Parse(raw, &j, &err) ? j.Get("line") : nullptr;
            if (!v || v->kind != AiJson::Str) { std::fprintf(stderr, "llmrun: %s row %zu: JSON row without a \"line\" string\n", linesPath.c_str(), row); return false; }
            out->push_back(v->s);
        } else out->push_back(raw);
        if (limit > 0 && out->size() >= limit) break;
    }
    return true;
}

// Measurement-only ref vs twin comparison: same prompt, same seed, no prefix, no conv.
int TwinCompare(const std::string& path, const std::string& linesPath, size_t limit) {
    std::vector<std::string> lines;
    if (!ReadPlayerLines(linesPath, limit, &lines)) return 1;
    TraderRecord trader;
    trader.name = "Otto";
    trader.stock = {{"egg", 120, 32, false}, {"shears", 200, 4, true}};
    TradeRel rel = TradeRel_Outer();
    rel.payOpenPct = 135; rel.payBestPct = 125; rel.receiveOpenPct = 65; rel.receiveBestPct = 70; rel.tier = "neutral";
    const uint32_t maxNew = kTraderTalkMaxTokens;
    const std::string grammar = AiGrammar_TalkText();
    const bool emptyThink = kTraderTalkThinkBlock;
    std::vector<uint8_t> data; std::string err;
    if (!Rbm_ReadFile(path.c_str(), &data, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
    RbmFile f; if (!Rbm_Parse(data.data(), data.size(), true, &f, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
    LlmTokenizer tok; if (!Tok_Load(f, &tok, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
    LlmModel model; if (!Llm_ModelLoad(f, &model, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
    auto unquantized = [](const LlmMat& m) { return m.quant == kRbmF32 || m.quant == kRbmF16; };
    bool hasUnquantized = unquantized(model.embd) || unquantized(model.head);
    for (const LlmLayer& layer : model.layers)
        hasUnquantized = hasUnquantized || unquantized(layer.q) || unquantized(layer.k) || unquantized(layer.v) || unquantized(layer.o) || unquantized(layer.gate) || unquantized(layer.up) || unquantized(layer.down);
    if (hasUnquantized) { std::fprintf(stderr, "llmrun: twin-compare: unquantized F16/F32 weights present; refusing to compare unquantized weights\n"); return 1; }
    LlmGrammar g;
    if (!Gram_CompileText(grammar, "root", &g, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
    std::shared_ptr<const GTrie> trie = GMask_TrieCached(tok);
    LlmPool* pool = Llm_SharedPool();
    if (!pool) { std::fprintf(stderr, "llmrun: twin-compare: Llm_SharedPool() returned null (no pool threads); refusing to run the twin serially\n"); return 1; }
    auto escape = [](const std::string& s) {
        std::string out;
        for (char c : s) {
            if (c == '\\') out += "\\\\";
            else if (c == '\n') out += "\\n";
            else out += c;
        }
        return out;
    };
    LlmSampler sampler;
    bool anyFailed = false;
    size_t nIdentical = 0, nSameMood = 0, nRefGrammar = 0, nTwinGrammar = 0, nRefOutcomeOk = 0, nTwinOutcomeOk = 0;
    size_t nRefFinished = 0, nTwinFinished = 0;
    double refMsTotal = 0.0, twinMsTotal = 0.0;
    for (size_t i = 0; i < lines.size(); ++i) {
        TraderTalkResult r = Trader_PlanTalk(trader, lines[i], rel);
        r.name = "Otto"; r.trade = "trader"; r.temper = "calm"; r.speech = "plain"; r.place = "market"; r.time = "morning";
        const TraderTalkPrompt prompt = Trader_BuildTalk(r, lines[i]);
        std::vector<int32_t> all; std::string e;
        if (!Tok_ChatML(tok, {{"system", prompt.system}, {"user", prompt.user}}, true, &all, &e)) {
            std::fprintf(stderr, "llmrun: %s\n", e.c_str()); return 1;
        }
        if (emptyThink && !Trader_AppendEmptyThink(tok, &all, &e)) { std::fprintf(stderr, "llmrun: %s\n", e.c_str()); return 1; }
        const uint32_t cap = static_cast<uint32_t>(std::min(model.ctx, 4096u));
        if (all.size() > cap) { std::fprintf(stderr, "llmrun: prompt too long: %zu tokens > %u\n", all.size(), cap); return 1; }
        if (all.size() + maxNew > cap) { std::fprintf(stderr, "llmrun: prompt plus maxNew exceeds context\n"); return 1; }
        std::vector<int32_t> refOut, twinOut; bool refFinished = false, twinFinished = false;
        double refMs = 0.0, twinMs = 0.0;
        bool refOk = false, twinOk = false;
        Samp_Seed(&sampler, 0);
        auto t0 = std::chrono::steady_clock::now();
        refOk = Llm_GenerateMasked(model, kLlmPathRef, all, maxNew, tok, *trie, g, &sampler, &refOut, &refFinished, nullptr, nullptr);
        refMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        Samp_Seed(&sampler, 0);
        t0 = std::chrono::steady_clock::now();
        twinOk = Llm_GenerateMasked(model, kLlmPathTwin, all, maxNew, tok, *trie, g, &sampler, &twinOut, &twinFinished, nullptr, pool);
        twinMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        if (!refOk || !twinOk || !refFinished || !twinFinished) {
            if (!refOk) std::fprintf(stderr, "llmrun: twin-compare: i=%zu ref Llm_GenerateMasked failed\n", i);
            if (!twinOk) std::fprintf(stderr, "llmrun: twin-compare: i=%zu twin Llm_GenerateMasked failed\n", i);
            if (refOk && !refFinished) std::fprintf(stderr, "llmrun: twin-compare: i=%zu ref generation did not finish\n", i);
            if (twinOk && !twinFinished) std::fprintf(stderr, "llmrun: twin-compare: i=%zu twin generation did not finish\n", i);
            anyFailed = true;
        }
        if (!refOk) refFinished = false;
        if (!twinOk) twinFinished = false;
        const std::string refText = Tok_Decode(tok, refOut);
        const std::string twinText = Tok_Decode(tok, twinOut);
        const bool refGrammar = Gram_Matches(g, refText);
        const bool twinGrammar = Gram_Matches(g, twinText);
        std::string refWhy, twinWhy;
        const std::string refOutcome = Trader_TalkReply(trader, r, lines[i], refText, &refWhy);
        const std::string twinOutcome = Trader_TalkReply(trader, r, lines[i], twinText, &twinWhy);
        const bool refOutcomeOk = refFinished && refWhy.empty();
        const bool twinOutcomeOk = twinFinished && twinWhy.empty();
        auto firstLine = [](const std::string& s) { size_t p = s.find('\n'); return p == std::string::npos ? s : s.substr(0, p); };
        const bool sameMood = !refText.empty() && firstLine(refText) == firstLine(twinText);
        const bool identical = refFinished && twinFinished && !refText.empty() && refText == twinText;
        // First generation step where ref and twin chose different tokens, from the two
        // runs above (no extra generation). Logit margins are not reported: Llm_GenerateMasked
        // returns only token ids; the per-step logits stay local to DecodeMasked/Llm_MaskedPick
        // in src/engine/llm/llm_forward.cpp, so margins would need a library change.
        long firstDiffStep = -1;
        int32_t firstDiffRef = -1, firstDiffTwin = -1;
        const size_t common = std::min(refOut.size(), twinOut.size());
        for (size_t k = 0; k < common; ++k) {
            if (refOut[k] != twinOut[k]) { firstDiffStep = static_cast<long>(k); firstDiffRef = refOut[k]; firstDiffTwin = twinOut[k]; break; }
        }
        if (firstDiffStep < 0 && refOut.size() != twinOut.size()) {
            firstDiffStep = static_cast<long>(common);
            if (common < refOut.size()) firstDiffRef = refOut[common];
            if (common < twinOut.size()) firstDiffTwin = twinOut[common];
        }
        if (identical) { firstDiffStep = -1; firstDiffRef = -1; firstDiffTwin = -1; }
        const std::string firstDiffRefText = firstDiffRef >= 0 ? Tok_Decode(tok, {firstDiffRef}) : std::string();
        const std::string firstDiffTwinText = firstDiffTwin >= 0 ? Tok_Decode(tok, {firstDiffTwin}) : std::string();
        if (identical) ++nIdentical;
        if (sameMood) ++nSameMood;
        if (refGrammar) ++nRefGrammar;
        if (twinGrammar) ++nTwinGrammar;
        if (refOutcomeOk) ++nRefOutcomeOk;
        if (twinOutcomeOk) ++nTwinOutcomeOk;
        if (refFinished) ++nRefFinished;
        if (twinFinished) ++nTwinFinished;
        refMsTotal += refMs; twinMsTotal += twinMs;
        std::printf("twin-compare i=%zu ref_ms=%.3f twin_ms=%.3f identical=%d same_mood=%d ref_finished=%d twin_finished=%d ref_grammar_ok=%d twin_grammar_ok=%d ref_outcome_ok=%d twin_outcome_ok=%d action=%s good=%s count=%d price=%d first_diff_step=%ld first_diff_ref=%d first_diff_twin=%d first_diff_ref_text=\"%s\" first_diff_twin_text=\"%s\" ref_outcome=\"%s\" twin_outcome=\"%s\" ref=\"%s\" twin=\"%s\"\n",
                    i, refMs, twinMs, identical ? 1 : 0, sameMood ? 1 : 0, refFinished ? 1 : 0, twinFinished ? 1 : 0,
                    refGrammar ? 1 : 0, twinGrammar ? 1 : 0, refOutcomeOk ? 1 : 0, twinOutcomeOk ? 1 : 0,
                    r.action.c_str(), r.good.empty() ? "-" : r.good.c_str(), r.count, r.price,
                    firstDiffStep, firstDiffRef, firstDiffTwin,
                    escape(firstDiffRefText).c_str(), escape(firstDiffTwinText).c_str(),
                    escape(refOutcome).c_str(), escape(twinOutcome).c_str(),
                    escape(refText).c_str(), escape(twinText).c_str());
    }
    std::printf("twin-compare summary n=%zu identical=%zu same_mood=%zu ref_grammar_ok=%zu twin_grammar_ok=%zu ref_outcome_ok=%zu twin_outcome_ok=%zu ref_finished=%zu twin_finished=%zu ref_ms_total=%.3f twin_ms_total=%.3f\n",
                lines.size(), nIdentical, nSameMood, nRefGrammar, nTwinGrammar, nRefOutcomeOk, nTwinOutcomeOk, nRefFinished, nTwinFinished, refMsTotal, twinMsTotal);
    return anyFailed ? 1 : 0;
}

int TraderExamples(const std::string& path, const std::string& linesPath, size_t limit) {
    std::vector<std::string> lines;
    if (!ReadPlayerLines(linesPath, limit, &lines)) return 1;
    TraderRecord trader;
    trader.name = "Otto";
    trader.stock = {{"egg", 120, 32, false}, {"shears", 200, 4, true}};
    TradeRel rel = TradeRel_Outer();
    rel.payOpenPct = 135; rel.payBestPct = 125; rel.receiveOpenPct = 65; rel.receiveBestPct = 70; rel.tier = "neutral";
    const uint32_t maxNew = kTraderTalkMaxTokens;
    const std::string grammar = AiGrammar_TalkText();
    const bool emptyThink = kTraderTalkThinkBlock;
    std::vector<uint8_t> data; std::string err;
    if (!Rbm_ReadFile(path.c_str(), &data, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
    RbmFile f; if (!Rbm_Parse(data.data(), data.size(), true, &f, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
    LlmTokenizer tok; if (!Tok_Load(f, &tok, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
    LlmModel model; if (!Llm_ModelLoad(f, &model, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
    LlmGrammar g;
    if (!Gram_CompileText(grammar, "root", &g, &err)) { std::fprintf(stderr, "llmrun: %s\n", err.c_str()); return 1; }
    std::shared_ptr<const GTrie> trie = GMask_TrieCached(tok);
    LlmSampler sampler;
    for (size_t i = 0; i < lines.size(); ++i) {
        TraderTalkResult r = Trader_PlanTalk(trader, lines[i], rel);
        r.name = "Otto"; r.trade = "trader"; r.temper = "calm"; r.speech = "plain"; r.place = "the market"; r.time = "day 1, morning";
        const TraderTalkPrompt prompt = Trader_BuildTalk(r, lines[i]);
        std::vector<int32_t> all; std::string e;
        if (!Tok_ChatML(tok, {{"system", prompt.system}, {"user", prompt.user}}, true, &all, &e)) {
            std::fprintf(stderr, "llmrun: %s\n", e.c_str()); return 1;
        }
        if (emptyThink && !Trader_AppendEmptyThink(tok, &all, &e)) { std::fprintf(stderr, "llmrun: %s\n", e.c_str()); return 1; }
        const uint32_t cap = static_cast<uint32_t>(std::min(model.ctx, 4096u));
        if (all.size() > cap) { std::fprintf(stderr, "llmrun: prompt too long: %zu tokens > %u\n", all.size(), cap); return 1; }
        if (all.size() + maxNew > cap) { std::fprintf(stderr, "llmrun: prompt plus maxNew exceeds context\n"); return 1; }
        std::vector<int32_t> out; bool finished = false;
        Samp_Seed(&sampler, 0);
        const bool ok = Llm_GenerateMasked(model, kLlmPathRef, all, maxNew, tok, *trie, g, &sampler, &out, &finished, nullptr, nullptr);
        std::string modelText, why;
        if (!ok || !finished) { modelText = ""; why = "no reply"; }
        else { modelText = Tok_Decode(tok, out); why = ""; }
        const std::string reply = Trader_TalkReply(trader, r, lines[i], modelText, &why);
        const std::string speech = Trader_PartialSpeech(reply);
        // fallback means no model clause survived validation into the shown speech
        auto clauses = [](const std::string& text) {
            std::vector<std::string> out;
            size_t start = 0;
            while (true) {
                const size_t sep = text.find('|', start);
                const std::string part = text.substr(start, sep == std::string::npos ? std::string::npos : sep - start);
                if (!part.empty()) out.push_back(part);
                if (sep == std::string::npos) break;
                start = sep + 1;
            }
            return out;
        };
        const std::vector<std::string> modelClauses = clauses(Trader_PartialSpeech(modelText));
        const std::vector<std::string> speechClauses = clauses(speech);
        bool anyCommon = false;
        for (const std::string& m : modelClauses)
            for (const std::string& s : speechClauses)
                if (m == s) anyCommon = true;
        const bool fallback = !anyCommon;
        std::printf("--- %zu ---\nplayer: %s\nplan: action=%s good=%s count=%d price=%d\nfallback: %s\n",
                    i + 1, lines[i].c_str(), r.action.c_str(), r.good.empty() ? "-" : r.good.c_str(), r.count, r.price,
                    fallback ? "yes" : "no");
        if (!why.empty()) std::printf("why: %s\n", why.c_str());
        std::printf("reply:\n%s\ninternal:\n%smodel:\n%s", speech.c_str(), reply.c_str(), modelText.c_str());
        std::fflush(stdout);
    }
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        Usage();
        return 2;
    }
    const std::string cmd = argv[1];
    if (cmd == "info") {
        if (argc != 3) {
            Usage();
            return 2;
        }
        return Info(argv[2]);
    }
    if (cmd == "gen") {
        if (argc < 4) {
            Usage();
            return 2;
        }
        uint32_t maxNew = 32;
        size_t threads = 1;
        bool parseSpecial = false;
        LlmPath lp = kLlmPathTwin;
        const std::string* grammarId = nullptr;
        const std::string* ctxJson = nullptr;
        const std::string* grammarFile = nullptr;
        std::string grammarIdStore;
        std::string grammarFileStore;
        std::string ctxJsonStore;
        int positional = 0;

        int i = 4;
        while (i < argc) {
            if (std::strcmp(argv[i], "--grammar") == 0) {
                if (i + 1 >= argc) { Usage(); return 2; }
                grammarIdStore = argv[i + 1];
                grammarId = &grammarIdStore;
                i += 2;
            } else if (std::strcmp(argv[i], "--grammar-file") == 0) {
                if (i + 1 >= argc) { Usage(); return 2; }
                grammarFileStore = argv[i + 1];
                grammarFile = &grammarFileStore;
                i += 2;
            } else if (std::strcmp(argv[i], "--ctx") == 0) {
                if (i + 1 >= argc) { Usage(); return 2; }
                ctxJsonStore = argv[i + 1];
                ctxJson = &ctxJsonStore;
                i += 2;
            } else if (std::strcmp(argv[i], "--threads") == 0) {
                if (i + 1 >= argc) { Usage(); return 2; }
                size_t t = 0;
                if (!ParseSize(argv[i + 1], &t) || t == 0) { Usage(); return 2; }
                threads = t;
                i += 2;
            } else if (std::strcmp(argv[i], "--special") == 0) {
                parseSpecial = true;
                ++i;
            } else {
                // Positional args: maxNew then path (ref|twin), counted so options can
                // appear in any position without shifting them.
                if (positional == 0) {
                    size_t sz = 0;
                    if (!ParseSize(argv[i], &sz)) { Usage(); return 2; }
                    maxNew = static_cast<uint32_t>(sz);
                } else if (positional == 1) {
                    if (std::strcmp(argv[i], "ref") == 0) lp = kLlmPathRef;
                    else if (std::strcmp(argv[i], "twin") == 0) lp = kLlmPathTwin;
                    else { Usage(); return 2; }
                } else {
                    Usage(); return 2;
                }
                ++positional;
                ++i;
            }
        }
        if (grammarId && grammarFile) {
            std::fprintf(stderr, "llmrun: --grammar and --grammar-file are mutually exclusive\n");
            return 2;
        }
        return Gen(argv[2], argv[3], maxNew, lp, grammarId, ctxJson, threads, parseSpecial, grammarFile);
    }
    if (cmd == "tokenize") {
        if (argc != 4 && argc != 5) {
            Usage();
            return 2;
        }
        bool parseSpecial = (argc == 5 && std::strcmp(argv[4], "special") == 0);
        return Tokenize(argv[2], argv[3], parseSpecial);
    }
    if (cmd == "train") {
        std::string modelPath, dataPath, outPath;
        LlmTrainFitOptions opt;
        auto parseF = [](const char* s, float* out) -> bool {
            char* end = nullptr;
            const float v = std::strtof(s, &end);
            if (end == s || *end != '\0') return false;
            *out = v;
            return true;
        };
        size_t sz = 0;
        int i = 2;
        while (i < argc) {
            const std::string arg = argv[i];
            if (arg == "--model") {
                if (i + 1 >= argc) { Usage(); return 2; }
                modelPath = argv[i + 1]; i += 2;
            } else if (arg == "--data") {
                if (i + 1 >= argc) { Usage(); return 2; }
                dataPath = argv[i + 1]; i += 2;
            } else if (arg == "--out") {
                if (i + 1 >= argc) { Usage(); return 2; }
                outPath = argv[i + 1]; i += 2;
            } else if (arg == "--rank") {
                if (i + 1 >= argc || !ParseSize(argv[i + 1], &sz) || sz == 0 || sz > 256) { Usage(); return 2; }
                opt.rank = static_cast<uint32_t>(sz); i += 2;
            } else if (arg == "--epochs") {
                if (i + 1 >= argc || !ParseSize(argv[i + 1], &sz) || sz == 0) { Usage(); return 2; }
                opt.epochs = static_cast<uint32_t>(sz); i += 2;
            } else if (arg == "--lr") {
                if (i + 1 >= argc || !parseF(argv[i + 1], &opt.lr) || !(opt.lr > 0.0f)) { Usage(); return 2; }
                i += 2;
            } else if (arg == "--seed") {
                if (i + 1 >= argc || !ParseSize(argv[i + 1], &sz)) { Usage(); return 2; }
                opt.seed = static_cast<uint64_t>(sz); i += 2;
            } else if (arg == "--max-examples") {
                if (i + 1 >= argc || !ParseSize(argv[i + 1], &sz)) { Usage(); return 2; }
                opt.maxExamples = sz; i += 2;
            } else if (arg == "--max-seq") {
                if (i + 1 >= argc || !ParseSize(argv[i + 1], &sz)) { Usage(); return 2; }
                opt.maxSeq = static_cast<uint32_t>(sz); i += 2;
            } else if (arg == "--scale") {
                if (i + 1 >= argc || !parseF(argv[i + 1], &opt.scale) || opt.scale < 0.0f) { Usage(); return 2; }
                i += 2;
            } else {
                Usage(); return 2;
            }
        }
        if (modelPath.empty() || dataPath.empty() || outPath.empty()) { Usage(); return 2; }
        return Train(modelPath, dataPath, outPath, opt);
    }
    if (cmd == "selftest") {
        if (argc != 2) {
            Usage();
            return 2;
        }
        return Selftest();
    }
    if (cmd == "fuzz") {
        size_t n = 2000;
        if (argc == 2) {
            return Fuzz(n);
        }
        if (argc != 3) {
            Usage();
            return 2;
        }
        if (!ParseSize(argv[2], &n)) {
            Usage();
            return 2;
        }
        return Fuzz(n);
    }
    if (cmd == "bench") {
        if (argc < 4 || argc > 5) {
            Usage();
            return 2;
        }
        int thr = std::atoi(argv[3]);
        int tok = (argc == 5) ? std::atoi(argv[4]) : 8;
        return Bench(argv[2], thr, tok);
    }
    if (cmd == "check") {
        if (argc != 4) {
            Usage();
            return 2;
        }
        return Check(argv[2], argv[3]);
    }
    if (cmd == "maskbench") {
        if (argc < 4) {
            Usage();
            return 2;
        }
        size_t steps = 64;
        std::string impl = "dfa";  // default
        std::string walk = "mid";  // default
        bool verify = false;
        std::string evalsPath;
        size_t cases = 10;

        // Count positional arguments (non-flags and their values)
        std::vector<std::string> positionals;
        int i = 4;
        while (i < argc) {
            std::string arg = argv[i];
            if (arg == "--impl") {
                if (i + 1 >= argc) { Usage(); return 2; }
                impl = argv[i + 1];
                if (impl != "nfa" && impl != "dfa") { Usage(); return 2; }
                i += 2;
            } else if (arg == "--walk") {
                if (i + 1 >= argc) { Usage(); return 2; }
                walk = argv[i + 1];
                if (walk != "mid" && walk != "hash") { Usage(); return 2; }
                i += 2;
            } else if (arg == "--verify") {
                verify = true;
                ++i;
            } else if (arg == "--evals") {
                if (i + 1 >= argc) { Usage(); return 2; }
                evalsPath = argv[i + 1];
                i += 2;
            } else if (arg == "--cases") {
                if (i + 1 >= argc) { Usage(); return 2; }
                if (!ParseSize(argv[i + 1], &cases)) { Usage(); return 2; }
                i += 2;
            } else if (arg.find("--") == 0) {
                // Unknown flag
                Usage();
                return 2;
            } else {
                positionals.push_back(arg);
                ++i;
            }
        }

        // Parse positionals: steps (optional), ctxjson (optional)
        static const std::string kDefaultCtx =
            "{\"items\":[{\"id\":\"egg\",\"side\":\"sell\",\"qty\":32,\"lo\":99,\"hi\":134},"
            "{\"id\":\"shears\",\"side\":\"buy\",\"qty\":4,\"lo\":148,\"hi\":229}]}";
        std::string ctxJson = kDefaultCtx;
        if (!positionals.empty()) {
            if (!ParseSize(positionals[0].c_str(), &steps)) { Usage(); return 2; }
        }
        if (positionals.size() >= 2) {
            ctxJson = positionals[1];
        }

        return MaskBench(argv[2], argv[3], steps, ctxJson, impl, walk, verify, evalsPath, cases);
    }
    if (cmd == "decbench") {
        if (argc < 4) {
            Usage();
            return 2;
        }
        size_t tokens = 128;
        size_t promptTokens = 300;
        std::string mask = "dfa";
        size_t runs = 3;
        size_t threads = 1;
        std::string prefillMode = "tokens";
        std::string ctxJson = kDefaultCtx;
        std::string adapterStore; const std::string* adapterPath = nullptr;

        int i = 4;
        while (i < argc) {
            std::string arg = argv[i];
            if (arg == "--tokens") {
                if (i + 1 >= argc) { Usage(); return 2; }
                if (!ParseSize(argv[i + 1], &tokens)) { Usage(); return 2; }
                i += 2;
            } else if (arg == "--prompt-tokens") {
                if (i + 1 >= argc) { Usage(); return 2; }
                if (!ParseSize(argv[i + 1], &promptTokens)) { Usage(); return 2; }
                i += 2;
            } else if (arg == "--mask") {
                if (i + 1 >= argc) { Usage(); return 2; }
                mask = argv[i + 1];
                if (mask != "dfa" && mask != "off") { Usage(); return 2; }
                i += 2;
            } else if (arg == "--runs") {
                if (i + 1 >= argc) { Usage(); return 2; }
                if (!ParseSize(argv[i + 1], &runs)) { Usage(); return 2; }
                i += 2;
            } else if (arg == "--ctx") {
                if (i + 1 >= argc) { Usage(); return 2; }
                ctxJson = argv[i + 1];
                i += 2;
            } else if (arg == "--threads") {
                if (i + 1 >= argc) { Usage(); return 2; }
                size_t t = 0;
                if (!ParseSize(argv[i + 1], &t) || t == 0) { Usage(); return 2; }
                threads = t;
                i += 2;
            } else if (arg == "--prefill") {
                if (i + 1 >= argc) { Usage(); return 2; }
                prefillMode = argv[i + 1];
                if (prefillMode != "tokens" && prefillMode != "batched" && prefillMode != "both") { Usage(); return 2; }
                i += 2;
            } else if (arg == "--adapter") {
                if (i + 1 >= argc) { Usage(); return 2; }
                adapterStore = argv[i + 1];
                adapterPath = &adapterStore;
                i += 2;
            } else if (arg.find("--") == 0) {
                Usage();
                return 2;
            } else {
                Usage();
                return 2;
            }
        }

        return DecBench(argv[2], argv[3], tokens, promptTokens, mask, runs, ctxJson, threads, prefillMode, adapterPath);
    }
    if (cmd == "game-timing") {
        if (argc >= 3 && std::strcmp(argv[2], "--dry") == 0) {
            if (argc != 3) { Usage(); return 2; }
            return GameTiming("", 1, true);
        }
        if (argc < 3) { Usage(); return 2; }
        size_t runs = 1;
        bool shortInputs = false;
        int i = 3;
        while (i < argc) {
            if (std::strcmp(argv[i], "--runs") == 0) {
                if (i + 1 >= argc || !ParseSize(argv[i + 1], &runs)) { Usage(); return 2; }
                i += 2;
            } else if (std::strcmp(argv[i], "--short-inputs") == 0) {
                shortInputs = true;
                i += 1;
            } else { Usage(); return 2; }
        }
        return GameTiming(argv[2], runs, false, shortInputs);
    }
    if (cmd == "twin-compare") {
        if (argc < 4) { Usage(); return 2; }
        size_t limit = 0;
        int i = 4;
        while (i < argc) {
            if (std::strcmp(argv[i], "--limit") == 0) {
                if (i + 1 >= argc || !ParseSize(argv[i + 1], &limit)) { Usage(); return 2; }
                i += 2;
            } else { Usage(); return 2; }
        }
        return TwinCompare(argv[2], argv[3], limit);
    }
    if (cmd == "trader-examples") {
        if (argc < 4) { Usage(); return 2; }
        size_t limit = 5;
        int i = 4;
        while (i < argc) {
            if (std::strcmp(argv[i], "--limit") == 0) {
                if (i + 1 >= argc || !ParseSize(argv[i + 1], &limit)) { Usage(); return 2; }
                i += 2;
            } else { Usage(); return 2; }
        }
        return TraderExamples(argv[2], argv[3], limit);
    }
    if (cmd == "serve-bench") {
        if (argc < 3) { Usage(); return 2; }
        uint32_t requests = 2, maxNew = 8, promptTokens = 32;
        for (int i = 3; i < argc; i += 2) {
            const std::string arg = argv[i];
            size_t v = 0;
            if (i + 1 >= argc || !ParseSize(argv[i + 1], &v)) { Usage(); return 2; }
            if (arg == "--requests") requests = static_cast<uint32_t>(v);
            else if (arg == "--max-new") maxNew = static_cast<uint32_t>(v);
            else if (arg == "--prompt-tokens") promptTokens = static_cast<uint32_t>(v);
            else { Usage(); return 2; }
        }
        return ServeBench(argv[2], requests, maxNew, promptTokens);
    }
    if (cmd == "eval") {
        if (argc < 3) { Usage(); return 2; }
        const std::string modelPath = argv[2];
        const std::string* adapterPath = nullptr;
        std::string adapterStore;
        std::string casesPath = "resources/ai/evals/trader-v1.jsonl";
        size_t limit = 0;
        std::string outDir = ".";
        int threads = 1;
        bool uncheckedPrompt = false;
        const std::string* record = nullptr;
        std::string recordStore;

        int i = 3;
        while (i < argc) {
            const std::string arg = argv[i];
            if (arg == "--prompt-check") {
                i += 1;
            } else if (arg == "--unchecked-prompt") {
                uncheckedPrompt = true;
                i += 1;
            } else if (arg == "--adapter") {
                if (i + 1 >= argc) { Usage(); return 2; }
                adapterStore = argv[i + 1];
                adapterPath = &adapterStore;
                i += 2;
            } else if (arg == "--cases") {
                if (i + 1 >= argc) { Usage(); return 2; }
                casesPath = argv[i + 1];
                i += 2;
            } else if (arg == "--limit") {
                if (i + 1 >= argc) { Usage(); return 2; }
                if (!ParseSize(argv[i + 1], &limit)) { Usage(); return 2; }
                i += 2;
            } else if (arg == "--out") {
                if (i + 1 >= argc) { Usage(); return 2; }
                outDir = argv[i + 1];
                i += 2;
            } else if (arg == "--record") {
                if (i + 1 >= argc) { Usage(); return 2; }
                recordStore = argv[i + 1];
                record = &recordStore;
                i += 2;
            } else if (arg == "--threads") {
                if (i + 1 >= argc) { Usage(); return 2; }
                const int v = std::atoi(argv[i + 1]);
                if (v < 1) { Usage(); return 2; }
                threads = v;
                i += 2;
            } else {
                Usage();
                return 2;
            }
        }

        return Eval(modelPath, adapterPath, casesPath, limit, outDir, threads, uncheckedPrompt, record);
    }
    Usage();
    return 2;
}
