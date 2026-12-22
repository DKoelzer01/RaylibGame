#include "llm/llm_convert.h"
#include "llm/llm_gguf.h"

#include "llm/llm_format.h"
#include "llm/llm_tokenizer.h"

#include <functional>
#include <string>
#include <vector>

namespace {

constexpr uint32_t kF32 = 0;
constexpr uint32_t kI32 = 5;
constexpr uint32_t kString = 8;
constexpr uint32_t kArray = 9;
constexpr uint32_t kU32 = 4;
constexpr uint32_t kF32Kv = 6;
constexpr uint32_t kQ8_0 = 8;
constexpr uint32_t kQ4_K = 12;
constexpr uint32_t kQ6_K = 14;

struct SynthWriter {
    std::vector<uint8_t> bytes;

    void u8(uint8_t v) { bytes.push_back(v); }
    void u32(uint32_t v) {
        for (int i = 0; i < 4; ++i) bytes.push_back(static_cast<uint8_t>((v >> (8 * i)) & 0xFF));
    }
    void u64(uint64_t v) {
        for (int i = 0; i < 8; ++i) bytes.push_back(static_cast<uint8_t>((v >> (8 * i)) & 0xFF));
    }
    void f32Bits(uint32_t v) { u32(v); }
    void str(const std::string& v) {
        u64(v.size());
        for (char c : v) bytes.push_back(static_cast<uint8_t>(c));
    }
    void pad32() {
        while (bytes.size() % 32 != 0) bytes.push_back(0);
    }
};

struct SynthTensor {
    std::string name;
    uint32_t type = 0;
    uint64_t dims[2] = {1, 1};
    uint32_t nDims = 2;
    uint64_t offset = 0;
    uint64_t bytes = 0;
};

uint64_t SynthNext(uint64_t* state) {
    *state += 0x9E3779B97F4A7C15ull;
    uint64_t z = *state;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

uint32_t SynthF32NearOne(uint64_t* state) {
    return 0x3F800000u + static_cast<uint32_t>(SynthNext(state) % 64) * 0x2000u;
}

void WriteF32Tensor(SynthWriter* w, uint64_t* state, uint64_t count) {
    for (uint64_t k = 0; k < count; ++k) w->f32Bits(SynthF32NearOne(state));
}

void WriteQ8Tensor(SynthWriter* w, uint64_t* state, uint64_t count) {
    for (uint64_t i = 0; i < count; i += 32) {
        const uint64_t block = w->bytes.size();
        for (int b = 0; b < 34; ++b) w->u8(static_cast<uint8_t>(SynthNext(state)));
        const uint32_t scale = 0x2000u + static_cast<uint32_t>(SynthNext(state) % 0x1000u);
        w->bytes[block] = static_cast<uint8_t>(scale & 0xFF);
        w->bytes[block + 1] = static_cast<uint8_t>((scale >> 8) & 0xFF);
    }
}

void WriteQ6Tensor(SynthWriter* w, uint64_t* state, uint64_t count) {
    for (uint64_t i = 0; i < count; i += 256) {
        const uint64_t block = w->bytes.size();
        for (int b = 0; b < 210; ++b) w->u8(static_cast<uint8_t>(SynthNext(state)));
        const uint32_t scale = 0x2000u + static_cast<uint32_t>(SynthNext(state) % 0x1000u);
        w->bytes[block + 208] = static_cast<uint8_t>(scale & 0xFF);
        w->bytes[block + 209] = static_cast<uint8_t>((scale >> 8) & 0xFF);
    }
}

void WriteQ4Tensor(SynthWriter* w, uint64_t* state, uint64_t count) {
    for (uint64_t i = 0; i < count; i += 256) {
        const uint64_t block = w->bytes.size();
        for (int b = 0; b < 144; ++b) w->u8(static_cast<uint8_t>(SynthNext(state)));
        const uint32_t d = 0x2000u + static_cast<uint32_t>(SynthNext(state) % 0x1000u);
        const uint32_t dmin = 0x2000u + static_cast<uint32_t>(SynthNext(state) % 0x1000u);
        w->bytes[block] = static_cast<uint8_t>(d & 0xFF);
        w->bytes[block + 1] = static_cast<uint8_t>((d >> 8) & 0xFF);
        w->bytes[block + 2] = static_cast<uint8_t>(dmin & 0xFF);
        w->bytes[block + 3] = static_cast<uint8_t>((dmin >> 8) & 0xFF);
    }
}

void WriteTensor(SynthWriter* w, uint64_t* state, const SynthTensor& t) {
    switch (t.type) {
        case kF32:
            WriteF32Tensor(w, state, t.dims[0] * t.dims[1]);
            break;
        case kQ8_0:
            WriteQ8Tensor(w, state, t.dims[0] * t.dims[1]);
            break;
        case kQ6_K:
            WriteQ6Tensor(w, state, t.dims[0] * t.dims[1]);
            break;
        case kQ4_K:
            WriteQ4Tensor(w, state, t.dims[0] * t.dims[1]);
            break;
    }
    w->pad32();
}

void AddTensor(std::vector<SynthTensor>* tensors, const std::string& name, uint32_t type, uint64_t rows, uint64_t cols) {
    SynthTensor t;
    t.name = name;
    t.type = type;
    t.dims[0] = rows;
    t.dims[1] = cols;
    Rbm_TensorBytes(type, t.dims, t.nDims, &t.bytes);
    tensors->push_back(t);
}

void WriteKvString(SynthWriter* w, const std::string& key, const std::string& value) {
    w->str(key);
    w->u32(kString);
    w->str(value);
}

void WriteKvU32(SynthWriter* w, const std::string& key, uint32_t value) {
    w->str(key);
    w->u32(kU32);
    w->u32(value);
}

void WriteKvF32Bits(SynthWriter* w, const std::string& key, uint32_t bits) {
    w->str(key);
    w->u32(kF32Kv);
    w->f32Bits(bits);
}

// One kv entry: returns 1 (the entry count), so the header's kv count can be tallied as the entries are written.
size_t WriteKv(SynthWriter* w, const std::function<void(SynthWriter*)>& write) {
    write(w);
    return 1;
}

}  // namespace

std::vector<uint8_t> Synth_Gguf(uint64_t seed) {
    SynthWriter w;
    uint64_t state = seed;
    std::vector<SynthTensor> tensors;

    AddTensor(&tensors, "token_embd.weight", kQ8_0, 64, 512);
    for (int i = 0; i < 2; ++i) {
        const std::string prefix = "blk." + std::to_string(i) + ".";
        AddTensor(&tensors, prefix + "attn_norm.weight", kF32, 64, 1);
        AddTensor(&tensors, prefix + "attn_q.weight", kQ8_0, 64, 64);
        AddTensor(&tensors, prefix + "attn_k.weight", kQ8_0, 64, 32);
        AddTensor(&tensors, prefix + "attn_v.weight", kQ8_0, 64, 32);
        AddTensor(&tensors, prefix + "attn_output.weight", kQ8_0, 64, 64);
        AddTensor(&tensors, prefix + "ffn_norm.weight", kF32, 64, 1);
        AddTensor(&tensors, prefix + "ffn_gate.weight", kQ8_0, 64, 256);
        AddTensor(&tensors, prefix + "ffn_up.weight", kQ8_0, 64, 256);
        AddTensor(&tensors, prefix + "ffn_down.weight", i == 0 ? kQ6_K : kQ4_K, 256, 64);
    }
    AddTensor(&tensors, "output_norm.weight", kF32, 64, 1);

    w.bytes.insert(w.bytes.end(), {'G', 'G', 'U', 'F'});
    w.u32(3);
    w.u64(tensors.size());
    const size_t kvCountPos = w.bytes.size();
    w.u64(0);   // the kv count, patched once every entry below has been written

    std::vector<std::string> tokens, merges;
    std::vector<uint8_t> types;
    Tok_FixtureParts(&tokens, &merges, &types);

    uint64_t kvCount = 0;
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvString(x, "general.architecture", "qwen3"); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvString(x, "general.name", "rbm-synth"); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvU32(x, "general.alignment", 32); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvU32(x, "qwen3.block_count", 2); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvU32(x, "qwen3.context_length", 128); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvU32(x, "qwen3.embedding_length", 64); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvU32(x, "qwen3.feed_forward_length", 256); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvU32(x, "qwen3.attention.head_count", 4); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvU32(x, "qwen3.attention.head_count_kv", 2); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvF32Bits(x, "qwen3.attention.layer_norm_rms_epsilon", 0x358637BDu); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvF32Bits(x, "qwen3.rope.freq_base", 0x461C4000u); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) {   // the fixture vocabulary, as the GGUF tokenizer arrays
        x->str("tokenizer.ggml.tokens");
        x->u32(kArray);
        x->u32(kString);
        x->u64(tokens.size());
        for (const std::string& s : tokens) x->str(s);
    });
    kvCount += WriteKv(&w, [&](SynthWriter* x) {
        x->str("tokenizer.ggml.merges");
        x->u32(kArray);
        x->u32(kString);
        x->u64(merges.size());
        for (const std::string& s : merges) x->str(s);
    });
    kvCount += WriteKv(&w, [&](SynthWriter* x) {
        x->str("tokenizer.ggml.token_type");
        x->u32(kArray);
        x->u32(kI32);
        x->u64(types.size());
        for (const uint8_t t : types) x->u32(t);   // one u32 LE per token; i32 is signed, so the type id stays 1..5
    });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvU32(x, "tokenizer.ggml.eos_token_id", 510); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvU32(x, "tokenizer.ggml.padding_token_id", 508); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvString(x, "tokenizer.ggml.pre", "qwen2"); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvString(x, "tokenizer.chat_template", "chatml-fixture"); });
    for (int i = 0; i < 8; ++i) w.bytes[kvCountPos + i] = static_cast<uint8_t>((kvCount >> (8 * i)) & 0xFF);

    std::vector<uint8_t> data;
    SynthWriter dataWriter;
    for (SynthTensor& t : tensors) {
        t.offset = static_cast<uint64_t>(dataWriter.bytes.size());
        WriteTensor(&dataWriter, &state, t);
    }
    data.swap(dataWriter.bytes);

    SynthWriter info;
    for (const SynthTensor& t : tensors) {
        info.str(t.name);
        info.u32(t.nDims);
        info.u64(t.dims[0]);
        info.u64(t.dims[1]);
        info.u32(t.type);
        info.u64(t.offset);
    }
    w.bytes.insert(w.bytes.end(), info.bytes.begin(), info.bytes.end());
    w.pad32();  // tensor data must start on a 32-byte boundary
    w.bytes.insert(w.bytes.end(), data.begin(), data.end());

    return w.bytes;
}

bool Synth_Rbm(uint64_t seed, std::vector<uint8_t>* out, std::string* err) {
    const std::vector<uint8_t> gguf = Synth_Gguf(seed);
    return Rbm_ConvertGguf(gguf.data(), gguf.size(), out, err);
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <algorithm>
#include <cstring>
#include "llm/llm_format.h"
#include "llm/llm_gguf.h"
#include "llm/llm_tokenizer.h"

TEST(RbmConvert, SynthDeterministic) {
    // Same seed produces identical bytes.
    const std::vector<uint8_t> a = Synth_Gguf(1);
    const std::vector<uint8_t> b = Synth_Gguf(1);
    EXPECT_EQ(a, b);

    // Different seeds produce different bytes.
    const std::vector<uint8_t> c = Synth_Gguf(2);
    EXPECT_NE(a, c);

    // Gguf_Parse accepts the synthetic file.
    GgufFile g;
    std::string err;
    ASSERT_TRUE(Gguf_Parse(a.data(), a.size(), &g, &err)) << err;

    // 20 tensors.
    EXPECT_EQ(g.tensors.size(), 20u);

    // "token_embd.weight" has 34816 bytes.
    bool foundEmb = false;
    for (const GgufTensor& t : g.tensors) {
        if (t.name == "token_embd.weight") {
            EXPECT_EQ(t.bytes, 34816u);
            foundEmb = true;
            break;
        }
    }
    EXPECT_TRUE(foundEmb);

    // kv "qwen3.block_count" u == 2.
    const GgufKv* blocks = Gguf_FindKv(g, "qwen3.block_count");
    ASSERT_NE(blocks, nullptr);
    EXPECT_EQ(blocks->u, 2u);

    // kv "tokenizer.ggml.tokens" isArray with arrCount 512 and 512 strings.
    const GgufKv* toks = Gguf_FindKv(g, "tokenizer.ggml.tokens");
    ASSERT_NE(toks, nullptr);
    EXPECT_TRUE(toks->isArray);
    EXPECT_EQ(toks->arrCount, 512u);
    EXPECT_EQ(toks->strs.size(), 512u);
}

// A minimal granite file: one layer, no tokenizer, head_count_kv as an array, plus the optional scale keys.
// `hckvValues` are the per-layer head counts; they must all be equal or the conversion is rejected.
static std::vector<uint8_t> GraniteGguf(const std::vector<int64_t>& hckvValues) {
    SynthWriter w;
    uint64_t state = 11;
    std::vector<SynthTensor> tensors;
    AddTensor(&tensors, "blk.0.ffn_gate.weight", kF32, 64, 8);   // dims[1] = 8 stands in for a feed_forward_length

    w.bytes.insert(w.bytes.end(), {'G', 'G', 'U', 'F'});
    w.u32(3);
    w.u64(tensors.size());
    const size_t kvCountPos = w.bytes.size();
    w.u64(0);   // the kv count, patched once every entry below has been written

    uint64_t kvCount = 0;
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvString(x, "general.architecture", "granite"); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvU32(x, "granite.block_count", 1); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvU32(x, "granite.embedding_length", 64); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvU32(x, "granite.attention.head_count", 4); });
    kvCount += WriteKv(&w, [&](SynthWriter* x) {   // per-layer kv head counts, one i32 each
        x->str("granite.attention.head_count_kv");
        x->u32(kArray);
        x->u32(kI32);
        x->u64(hckvValues.size());
        for (int64_t v : hckvValues) x->u32(static_cast<uint32_t>(static_cast<uint64_t>(v)));
    });
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvF32Bits(x, "granite.attention.scale", 0x3C800000u); });   // 0.015625
    kvCount += WriteKv(&w, [&](SynthWriter* x) { WriteKvF32Bits(x, "granite.embedding_scale", 0x41400000u); });   // 12.0
    for (int i = 0; i < 8; ++i) w.bytes[kvCountPos + i] = static_cast<uint8_t>((kvCount >> (8 * i)) & 0xFF);

    std::vector<uint8_t> data;
    SynthWriter dataWriter;
    for (SynthTensor& t : tensors) {
        t.offset = static_cast<uint64_t>(dataWriter.bytes.size());
        WriteTensor(&dataWriter, &state, t);
    }
    data.swap(dataWriter.bytes);

    SynthWriter info;
    for (const SynthTensor& t : tensors) {
        info.str(t.name);
        info.u32(t.nDims);
        info.u64(t.dims[0]);
        info.u64(t.dims[1]);
        info.u32(t.type);
        info.u64(t.offset);
    }
    w.bytes.insert(w.bytes.end(), info.bytes.begin(), info.bytes.end());
    w.pad32();  // tensor data must start on a 32-byte boundary
    w.bytes.insert(w.bytes.end(), data.begin(), data.end());
    return w.bytes;
}

TEST(RbmConvert, GraniteWhitelistKvArray) {
    const std::vector<uint8_t> gguf = GraniteGguf({2, 2});
    std::vector<uint8_t> rbm;
    std::string err;
    ASSERT_TRUE(Rbm_ConvertGguf(gguf.data(), gguf.size(), &rbm, &err)) << err;

    RbmFile f;
    ASSERT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), false, &f, &err)) << err;

    const RbmMeta* hckv = nullptr;
    for (const RbmMeta& m : f.meta) {
        if (m.key == "granite.attention.head_count_kv") hckv = &m;
    }
    ASSERT_NE(hckv, nullptr);
    EXPECT_EQ(hckv->kind, kRbmMetaU64);
    EXPECT_EQ(hckv->u, 2u);

    auto f64Of = [](const RbmFile& g, const char* key) -> double {
        for (const RbmMeta& m : g.meta) {
            if (m.key == key) {
                EXPECT_EQ(m.kind, kRbmMetaF64);
                double d = 0;
                std::memcpy(&d, &m.u, sizeof(d));
                return d;
            }
        }
        return 0.0;
    };
    EXPECT_DOUBLE_EQ(f64Of(f, "granite.attention.scale"), 0.015625);
    EXPECT_DOUBLE_EQ(f64Of(f, "granite.embedding_scale"), 12.0);

    // Layers disagreeing on head_count_kv is rejected, and the message names the key.
    const std::vector<uint8_t> bad = GraniteGguf({2, 3});
    std::vector<uint8_t> rbm2;
    std::string err2;
    EXPECT_FALSE(Rbm_ConvertGguf(bad.data(), bad.size(), &rbm2, &err2));
    EXPECT_NE(err2.find("head_count_kv"), std::string::npos) << err2;
}

TEST(RbmConvert, RejectsUnsupportedType) {
    // Patch the type of "token_embd.weight" to 2 (Q4_0), which is unsupported.
    std::vector<uint8_t> gguf = Synth_Gguf(3);
    const std::string name = "token_embd.weight";
    auto it = std::search(gguf.begin(), gguf.end(), name.begin(), name.end());
    ASSERT_TRUE(it != gguf.end());
    // After the name: u32 nDims (4) + u64 dims[0] (8) + u64 dims[1] (8) = 20 bytes, then u32 type.
    const size_t typeOffset = static_cast<size_t>(it - gguf.begin()) + name.size() + 4 + 16;
    // Patch u32 to 2 (Q4_0).
    gguf[typeOffset] = 2;
    gguf[typeOffset + 1] = 0;
    gguf[typeOffset + 2] = 0;
    gguf[typeOffset + 3] = 0;

    std::vector<uint8_t> rbm;
    std::string err;
    EXPECT_FALSE(Rbm_ConvertGguf(gguf.data(), gguf.size(), &rbm, &err));
    EXPECT_NE(err.find("unsupported"), std::string::npos) << err;
}

TEST(RbmConvert, RejectsGarbage) {
    std::vector<uint8_t> rbm;
    std::string err;

    // Empty buffer (valid non-null pointer, size 0).
    uint8_t dummy = 0;
    EXPECT_FALSE(Rbm_ConvertGguf(&dummy, 0, &rbm, &err));

    // 100 bytes of 0xFF.
    std::vector<uint8_t> garbage(100, 0xFF);
    EXPECT_FALSE(Rbm_ConvertGguf(garbage.data(), garbage.size(), &rbm, &err));

    // Synth_Gguf(3) truncated to half its size.
    const std::vector<uint8_t> full = Synth_Gguf(3);
    const size_t half = full.size() / 2;
    EXPECT_FALSE(Rbm_ConvertGguf(full.data(), half, &rbm, &err));
}

TEST(RbmConvert, FuzzConvert) {
    for (uint64_t seed = 1; seed <= 300; ++seed) {
        // xorshift64 PRNG seeded from the loop index.
        uint64_t x = seed * 0x9E3779B97F4A7C15ull;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;

        std::vector<uint8_t> data = Synth_Gguf(5);
        // Change 1-4 bytes at random positions to random values.
        const int nChanges = 1 + static_cast<int>(x % 4);
        for (int i = 0; i < nChanges; ++i) {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            const size_t pos = static_cast<size_t>(x % data.size());
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            data[pos] = static_cast<uint8_t>(x & 0xFF);
        }

        std::vector<uint8_t> rbm;
        std::string err;
        if (Rbm_ConvertGguf(data.data(), data.size(), &rbm, &err)) {
            // If conversion succeeds, parsing the output must also succeed.
            RbmFile f;
            EXPECT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), true, &f, &err))
                << "seed " << seed << ": " << err;
        }
        // Never crash: just continue regardless.
    }
}

TEST(RbmConvert, RoundTrip) {
    // Synth_Rbm(7) succeeds.
    std::vector<uint8_t> rbm;
    std::string err;
    ASSERT_TRUE(Synth_Rbm(7, &rbm, &err)) << err;

    // Rbm_Parse with verifyData succeeds.
    RbmFile f;
    ASSERT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), true, &f, &err)) << err;

    // 20 tensors.
    EXPECT_EQ(f.tensors.size(), 20u);

    // arch == kRbmArchPlainGqa.
    EXPECT_EQ(f.arch, kRbmArchPlainGqa);

    // Meta entry "qwen3.block_count" of kind kRbmMetaU64 with u == 2.
    bool foundBlockCount = false;
    for (const RbmMeta& m : f.meta) {
        if (m.key == "qwen3.block_count") {
            EXPECT_EQ(m.kind, kRbmMetaU64);
            EXPECT_EQ(m.u, 2u);
            foundBlockCount = true;
            break;
        }
    }
    EXPECT_TRUE(foundBlockCount);

    // The tokenizer rode along as meta strings and loads back into the fixture vocabulary.
    const RbmMeta* tokMeta = nullptr;
    for (const RbmMeta& m : f.meta) {
        if (m.key == "tokenizer.ggml.tokens") tokMeta = &m;
    }
    ASSERT_NE(tokMeta, nullptr);
    EXPECT_EQ(tokMeta->kind, kRbmMetaString);

    LlmTokenizer tok;
    ASSERT_TRUE(Tok_Load(f, &tok, &err)) << err;
    EXPECT_EQ(tok.tokens.size(), 512u);
    EXPECT_EQ(tok.eos, 510);
    EXPECT_EQ(tok.pad, 508);
    EXPECT_EQ(tok.chatTemplate, "chatml-fixture");

    std::vector<int32_t> ids;
    Tok_Encode(tok, "hello world", false, &ids);
    EXPECT_EQ(ids, (std::vector<int32_t>{259, 264}));

    // Parse the GGUF for seed 7 to compare tensor data and quant.
    const std::vector<uint8_t> gguf = Synth_Gguf(7);
    GgufFile g;
    ASSERT_TRUE(Gguf_Parse(gguf.data(), gguf.size(), &g, &err)) << err;

    // For every tensor in .rbm, bytes match GGUF and quant matches GGUF type id.
    ASSERT_EQ(f.tensors.size(), g.tensors.size());
    for (size_t i = 0; i < f.tensors.size(); ++i) {
        const RbmTensor& rt = f.tensors[i];
        const GgufTensor& gt = g.tensors[i];
        EXPECT_EQ(rt.name, gt.name);
        EXPECT_EQ(rt.quant, gt.type);
        EXPECT_EQ(rt.bytes, gt.bytes);

        // Compare data bytes.
        const uint8_t* rbmData = Rbm_TensorData(f, rt);
        const uint8_t* ggufData = gguf.data() + g.dataStart + gt.offset;
        EXPECT_EQ(std::memcmp(rbmData, ggufData, static_cast<size_t>(rt.bytes)), 0)
            << "mismatch in tensor " << rt.name;
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
