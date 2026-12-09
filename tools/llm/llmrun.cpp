#include "llm/aischema.h"
#include "llm/llm_convert.h"
#include "llm/llm_format.h"
#include "llm/llm_gguf.h"
#include "llm/llm_model.h"
#include "llm/llm_tokenizer.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace {

void Usage() {
    std::fprintf(stderr, "usage: llmrun info file.rbm\n");
    std::fprintf(stderr, "       llmrun gen <model.rbm> \"<prompt>\" [maxNew] [ref|twin]\n");
    std::fprintf(stderr, "       llmrun tokenize <model.rbm|model.gguf> <lines.txt> [special]\n");
    std::fprintf(stderr, "       llmrun check <schema> <file.jsonl>   (schema id from resources/ai/schemas/)\n");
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

int Gen(const std::string& path, const std::string& prompt, uint32_t maxNew, LlmPath lp) {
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
    std::vector<int32_t> ids;
    Tok_Encode(tok, prompt, false, &ids);
    if (ids.empty()) {
        std::fprintf(stderr, "llmrun: prompt encodes to empty\n");
        return 1;
    }
    std::vector<int32_t> gen;
    if (!Llm_Generate(model, lp, ids, maxNew, tok.eos, &gen)) {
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

int Tokenize(const std::string& modelPath, const std::string& linesPath, bool parseSpecial) {
    // --- load tokenizer ---
    LlmTokenizer tok;
    std::string err;

    // Determine model type by extension
    bool isRbm = modelPath.size() >= 4 && modelPath.compare(modelPath.size() - 4, 4, ".rbm") == 0;
    bool isGguf = modelPath.size() >= 5 && modelPath.compare(modelPath.size() - 5, 5, ".gguf") == 0;

    if (isRbm) {
        std::vector<uint8_t> data;
        if (!Rbm_ReadFile(modelPath.c_str(), &data, &err)) {
            std::fprintf(stderr, "llmrun: %s\n", err.c_str());
            return 1;
        }
        RbmFile f;
        if (!Rbm_Parse(data.data(), data.size(), false, &f, &err)) {
            std::fprintf(stderr, "llmrun: %s\n", err.c_str());
            return 1;
        }
        if (!Tok_Load(f, &tok, &err)) {
            std::fprintf(stderr, "llmrun: %s\n", err.c_str());
            return 1;
        }
    } else if (isGguf) {
        // Read at most the first 128 MiB with fopen/fread (bounded read, never the whole file)
        constexpr size_t kMaxGgufRead = 128u * 1024u * 1024u;  // 128 MiB
        std::FILE* fp = std::fopen(modelPath.c_str(), "rb");
        if (!fp) {
            std::fprintf(stderr, "llmrun: cannot open %s\n", modelPath.c_str());
            return 1;
        }
        std::vector<uint8_t> buf(kMaxGgufRead);
        size_t n = std::fread(buf.data(), 1, kMaxGgufRead, fp);
        std::fclose(fp);
        buf.resize(n);

        GgufFile g;
        if (!Gguf_Parse(buf.data(), n, &g, &err, true)) {
            std::fprintf(stderr, "llmrun: %s\n", err.c_str());
            return 1;
        }

        // tokenizer.ggml.tokens (required)
        const GgufKv* kvTokens = Gguf_FindKv(g, "tokenizer.ggml.tokens");
        if (!kvTokens) {
            std::fprintf(stderr, "llmrun: missing tokenizer.ggml.tokens\n");
            return 1;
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

        if (!Tok_FromParts(tokens, merges, types, pre, bos, eos, pad, &tok, &err)) {
            std::fprintf(stderr, "llmrun: %s\n", err.c_str());
            return 1;
        }
    } else {
        std::fprintf(stderr, "llmrun: model must be .rbm or .gguf\n");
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

}  // namespace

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
        if (argc < 4 || argc > 6) {
            Usage();
            return 2;
        }
        uint32_t maxNew = 32;
        if (argc >= 5) {
            size_t sz = 0;
            if (!ParseSize(argv[4], &sz)) {
                Usage();
                return 2;
            }
            maxNew = static_cast<uint32_t>(sz);
        }
        LlmPath lp = kLlmPathTwin;
        if (argc >= 6) {
            if (std::strcmp(argv[5], "ref") == 0) lp = kLlmPathRef;
            else if (std::strcmp(argv[5], "twin") == 0) lp = kLlmPathTwin;
            else { Usage(); return 2; }
        }
        return Gen(argv[2], argv[3], maxNew, lp);
    }
    if (cmd == "tokenize") {
        if (argc != 4 && argc != 5) {
            Usage();
            return 2;
        }
        bool parseSpecial = (argc == 5 && std::strcmp(argv[4], "special") == 0);
        return Tokenize(argv[2], argv[3], parseSpecial);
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
    if (cmd == "check") {
        if (argc != 4) {
            Usage();
            return 2;
        }
        return Check(argv[2], argv[3]);
    }
    Usage();
    return 2;
}
