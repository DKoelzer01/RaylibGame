#include "llm/llm_convert.h"
#include "llm/llm_gguf.h"

#include "llm/llm_format.h"

#include <string>
#include <vector>

namespace {

constexpr uint32_t kF32 = 0;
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
    w.u64(11);

    WriteKvString(&w, "general.architecture", "qwen3");
    WriteKvString(&w, "general.name", "rbm-synth");
    WriteKvU32(&w, "general.alignment", 32);
    WriteKvU32(&w, "qwen3.block_count", 2);
    WriteKvU32(&w, "qwen3.context_length", 128);
    WriteKvU32(&w, "qwen3.embedding_length", 64);
    WriteKvU32(&w, "qwen3.feed_forward_length", 256);
    WriteKvU32(&w, "qwen3.attention.head_count", 4);
    WriteKvU32(&w, "qwen3.attention.head_count_kv", 2);
    WriteKvF32Bits(&w, "qwen3.attention.layer_norm_rms_epsilon", 0x358637BDu);
    WriteKvF32Bits(&w, "qwen3.rope.freq_base", 0x461C4000u);
    w.str("tokenizer.ggml.tokens");
    w.u32(kArray);
    w.u32(kString);
    w.u64(512);
    for (int i = 0; i < 512; ++i) w.str("t" + std::to_string(i));

    uint64_t dataStart = w.bytes.size();
    dataStart = (dataStart + 31ull) & ~31ull;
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
    while (w.bytes.size() < dataStart) w.bytes.push_back(0);
    w.bytes.insert(w.bytes.end(), info.bytes.begin(), info.bytes.end());
    w.pad32();
    w.bytes.insert(w.bytes.end(), data.begin(), data.end());

    return w.bytes;
}

bool Synth_Rbm(uint64_t seed, std::vector<uint8_t>* out, std::string* err) {
    const std::vector<uint8_t> gguf = Synth_Gguf(seed);
    return Rbm_ConvertGguf(gguf.data(), gguf.size(), out, err);
}
