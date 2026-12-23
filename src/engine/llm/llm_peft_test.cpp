// tools/llm/peft_to_rba.py against the runtime (#3087): a PEFT checkpoint with known weights is converted, loaded as
// .rba and run; the reference is the same model with W + scale * B A merged into its weights and no adapter.
// Skipped where no python 3 is installed.
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <filesystem>
#include <string>
#include <system_error>
#include <vector>

#include "llm/llm_adapter.h"
#include "llm/llm_convert.h"
#include "llm/llm_format.h"
#include "llm/llm_model.h"
#include "llm/llm_quant.h"

namespace {

const char* Python() {
    for (const char* py : {"python3", "python"})
        if (std::system((std::string(py) + " -c \"import sys; sys.exit(sys.version_info[0] != 3)\"").c_str()) == 0) return py;
    return nullptr;
}

const char* kModules[7] = {"self_attn.q_proj", "self_attn.k_proj", "self_attn.v_proj", "self_attn.o_proj",
                           "mlp.gate_proj", "mlp.up_proj", "mlp.down_proj"};

LlmMat* Slot(LlmLayer& l, int s) {
    LlmMat* m[7] = {&l.q, &l.k, &l.v, &l.o, &l.gate, &l.up, &l.down};
    return m[s];
}

// Known weights, exact in f32, f16 and bf16.
float WeightA(uint32_t l, int s, size_t i) { return static_cast<float>(static_cast<int>((i * 7 + l + s * 3) % 11) - 5) / 32.0f; }
float WeightB(uint32_t l, int s, size_t i) { return static_cast<float>(static_cast<int>((i * 5 + l + s) % 13) - 6) / 64.0f; }

void PointAt(LlmMat* m, const std::vector<float>& w) {
    m->data = reinterpret_cast<const uint8_t*>(w.data());
    m->quant = kRbmF32;
    m->rowBytes = m->rowLen * sizeof(float);
}

float MaxAbsDiff(const std::vector<float>& a, const std::vector<float>& b) {
    float mx = 0.0f;
    for (size_t i = 0; i < a.size(); ++i) mx = std::max(mx, std::fabs(a[i] - b[i]));
    return mx;
}

// One safetensors tensor of `rows` x `cols` in F32 or BF16.
void AddTensor(std::string* header, std::string* data, const std::string& name, uint64_t rows, uint64_t cols,
               const std::vector<float>& v, bool bf16) {
    const size_t begin = data->size();
    for (float x : v) {
        uint32_t u = 0;
        std::memcpy(&u, &x, 4);
        for (int i = bf16 ? 2 : 0; i < 4; ++i) data->push_back(static_cast<char>((u >> (8 * i)) & 0xFF));
    }
    if (!header->empty()) *header += ",";
    *header += "\"" + name + "\":{\"dtype\":\"" + (bf16 ? "BF16" : "F32") + "\",\"shape\":[" + std::to_string(rows) + "," +
               std::to_string(cols) + "],\"data_offsets\":[" + std::to_string(begin) + "," + std::to_string(data->size()) + "]}";
}

bool WriteText(const std::filesystem::path& p, const std::string& s, std::string* err) {
    return Rbm_WriteFile(p.string().c_str(), std::vector<uint8_t>(s.begin(), s.end()), err);
}

void RoundTrip(const char* py, const std::filesystem::path& dir, bool rslora, bool bf16) {
    const uint32_t rank = 4;
    const double alpha = 6.0;
    const float scale = static_cast<float>(rslora ? alpha / 2.0 : alpha / 4.0);   // sqrt(rank) = 2
    std::string err;
    std::vector<uint8_t> rbm, rba;
    ASSERT_TRUE(Synth_Rbm(7, &rbm, &err)) << err;
    RbmFile baseFile;
    LlmModel base;
    ASSERT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), true, &baseFile, &err)) << err;
    ASSERT_TRUE(Llm_ModelLoad(baseFile, &base, &err)) << err;

    // `base` gets every adapted matrix in f32 (so both runs use the same float math), `merged` adds scale * B A.
    LlmModel merged = base, halfScale = base;
    std::deque<std::vector<float>> store;   // stable addresses for the LlmMat views
    std::string header, data;
    for (uint32_t l = 0; l < base.nLayers; ++l) {
        for (int s = 0; s < 7; ++s) {
            LlmMat* w = Slot(base.layers[l], s);
            const size_t in = w->rowLen, out = w->rows;
            std::vector<float> a(rank * in), b(out * rank), f(out * in);
            for (size_t i = 0; i < a.size(); ++i) a[i] = WeightA(l, s, i);
            for (size_t i = 0; i < b.size(); ++i) b[i] = WeightB(l, s, i);
            for (size_t r = 0; r < out; ++r)
                ASSERT_TRUE(Llm_DequantRow(w->quant, w->data + r * w->rowBytes, in, f.data() + r * in));
            std::vector<float> full = f, half = f;
            for (size_t r = 0; r < out; ++r)
                for (size_t c = 0; c < in; ++c) {
                    float d = 0.0f;
                    for (uint32_t k = 0; k < rank; ++k) d += b[r * rank + k] * a[k * in + c];
                    full[r * in + c] += scale * d;
                    half[r * in + c] += 0.5f * scale * d;
                }
            store.push_back(std::move(f));
            PointAt(w, store.back());
            store.push_back(std::move(full));
            PointAt(Slot(merged.layers[l], s), store.back());
            store.push_back(std::move(half));
            PointAt(Slot(halfScale.layers[l], s), store.back());
            const std::string key = "base_model.model.model.layers." + std::to_string(l) + "." + kModules[s];
            AddTensor(&header, &data, key + ".lora_A.weight", rank, in, a, bf16);
            AddTensor(&header, &data, key + ".lora_B.weight", out, rank, b, bf16);
        }
    }

    header = "{" + header + "}";
    std::string st;
    for (int i = 0; i < 8; ++i) st.push_back(static_cast<char>((static_cast<uint64_t>(header.size()) >> (8 * i)) & 0xFF));
    ASSERT_TRUE(WriteText(dir / "adapter_model.safetensors", st + header + data, &err)) << err;
    ASSERT_TRUE(WriteText(dir / "adapter_config.json",
                          std::string("{\"peft_type\":\"LORA\",\"r\":4,\"lora_alpha\":6,\"fan_in_fan_out\":false,") +
                              "\"use_rslora\":" + (rslora ? "true" : "false") + "}",
                          &err)) << err;
    ASSERT_TRUE(Rbm_WriteFile((dir / "base.rbm").string().c_str(), rbm, &err)) << err;

    const std::string cmd = std::string(py) + " -I tools/llm/peft_to_rba.py \"" + dir.string() + "\" --base \"" +
                            (dir / "base.rbm").string() + "\" \"" + (dir / "out.rba").string() + "\"";
    ASSERT_EQ(std::system(cmd.c_str()), 0) << cmd;
    ASSERT_TRUE(Rbm_ReadFile((dir / "out.rba").string().c_str(), &rba, &err)) << err;
    RbmFile adapterFile;
    LlmAdapter adapter;
    ASSERT_TRUE(Rbm_Parse(rba.data(), rba.size(), true, &adapterFile, &err)) << err;
    ASSERT_TRUE(Llm_AdapterLoad(adapterFile, base, Llm_ModelHash(baseFile), &adapter, &err)) << err;
    EXPECT_EQ(adapter.rank, rank);
    EXPECT_FLOAT_EQ(adapter.scale, scale);

    const std::vector<int32_t> tokens{1, 2, 3};
    std::vector<float> got, want, plain, wrong;
    ASSERT_TRUE(Llm_ForwardSeqNoCache(base, kLlmPathRef, tokens, &got, nullptr, &adapter));
    ASSERT_TRUE(Llm_ForwardSeqNoCache(merged, kLlmPathRef, tokens, &want, nullptr, nullptr));
    ASSERT_TRUE(Llm_ForwardSeqNoCache(base, kLlmPathRef, tokens, &plain, nullptr, nullptr));
    ASSERT_TRUE(Llm_ForwardSeqNoCache(halfScale, kLlmPathRef, tokens, &wrong, nullptr, nullptr));
    ASSERT_EQ(got.size(), want.size());
    float mx = 0.0f;
    for (float v : want) mx = std::max(mx, std::fabs(v));
    const float tol = 1e-4f * std::max(1.0f, mx);   // float rounding only: B (A x) against (B A) x
    std::printf("LlmPeft rslora=%d bf16=%d: max |logit| %.4f, diff %.6f (tol %.6f), adapter off %.6f, half scale %.6f\n",
                rslora, bf16, mx, MaxAbsDiff(got, want), tol, MaxAbsDiff(plain, want), MaxAbsDiff(wrong, want));
    EXPECT_LE(MaxAbsDiff(got, want), tol);
    EXPECT_GT(MaxAbsDiff(plain, want), 10.0f * tol) << "the test cannot tell an ignored adapter apart";
    EXPECT_GT(MaxAbsDiff(wrong, want), 10.0f * tol) << "the test cannot tell a wrong scale apart";
}

}  // namespace

TEST(LlmPeft, RoundTrip) {
    const char* py = Python();
    if (!py) GTEST_SKIP() << "no python 3";
    const auto dir = std::filesystem::temp_directory_path() /
                     ("peft_rba_" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    std::filesystem::create_directories(dir);
    RoundTrip(py, dir, false, false);
    RoundTrip(py, dir, true, true);
    std::error_code ec;
    std::filesystem::remove_all(dir, ec);
}

TEST(LlmPeft, ConverterRefusals) {
    const char* py = Python();
    if (!py) GTEST_SKIP() << "no python 3";
    EXPECT_EQ(std::system((std::string(py) + " -I tools/llm/test_peft_to_rba.py").c_str()), 0);
}
#endif  // RAYLIBGAME_UNIT_TESTS
