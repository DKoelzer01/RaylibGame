// Twin forward golden test (#3119): last-token logits against llama.cpp on the same model and tokens, no adapter.
// Files and how they were made: tests/golden/llamacpp/PROVENANCE.txt. Needs Qwen3-0.6B-Q8_0.gguf:
// RAYLIBGAME_QWEN3_GGUF (the test fails if that file is missing), else $HOME/models/ (skipped if absent).
#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <string>
#include <system_error>
#include <vector>

#include "llm/llm_convert.h"
#include "llm/llm_format.h"
#include "llm/llm_model.h"

namespace {

struct LogitError {
    float maxAbs = 0.0f;
    double rms = 0.0;
};

LogitError Compare(const std::vector<float>& a, const std::vector<float>& b) {
    LogitError e;
    double sum = 0.0;
    for (size_t i = 0; i < a.size(); ++i) {
        const float d = std::fabs(a[i] - b[i]);
        e.maxAbs = std::max(e.maxAbs, d);
        sum += static_cast<double>(d) * d;
    }
    e.rms = std::sqrt(sum / static_cast<double>(a.size()));
    return e;
}

}  // namespace

TEST(LlmLlamaCppGolden, Qwen3TwinLogitsMatch) {
    std::string modelPath;
    std::error_code ec;
    if (const char* env = std::getenv("RAYLIBGAME_QWEN3_GGUF")) {
        modelPath = env;
        ASSERT_TRUE(std::filesystem::is_regular_file(modelPath, ec)) << "RAYLIBGAME_QWEN3_GGUF is not a file: " << modelPath;
    } else {
        if (const char* home = std::getenv("HOME")) modelPath = std::string(home) + "/models/Qwen3-0.6B-Q8_0.gguf";
        if (!std::filesystem::is_regular_file(modelPath, ec)) GTEST_SKIP() << "model absent: " << modelPath;
    }

    const std::string dir = "tests/golden/llamacpp/";
    std::string err;
    std::vector<uint8_t> tokenBytes, goldenBytes, rbm;
    ASSERT_TRUE(Rbm_ReadFile((dir + "llamacpp-Qwen3-0.6B-Q8_0-tokens.bin").c_str(), &tokenBytes, &err)) << err;
    ASSERT_TRUE(Rbm_ReadFile((dir + "llamacpp-Qwen3-0.6B-Q8_0.bin").c_str(), &goldenBytes, &err)) << err;
    {
        std::vector<uint8_t> gguf;
        ASSERT_TRUE(Rbm_ReadFile(modelPath.c_str(), &gguf, &err)) << err;
        ASSERT_TRUE(Rbm_ConvertGguf(gguf.data(), gguf.size(), &rbm, &err)) << err;
    }

    RbmFile file;
    LlmModel model;
    ASSERT_TRUE(Rbm_Parse(rbm.data(), rbm.size(), false, &file, &err)) << err;
    ASSERT_TRUE(Llm_ModelLoad(file, &model, &err)) << err;

    std::vector<int32_t> tokens(tokenBytes.size() / sizeof(int32_t));
    std::vector<float> golden(goldenBytes.size() / sizeof(float));
    ASSERT_GE(tokens.size(), 3u);
    ASSERT_EQ(golden.size(), static_cast<size_t>(model.vocab));
    std::memcpy(tokens.data(), tokenBytes.data(), tokens.size() * sizeof(int32_t));
    std::memcpy(golden.data(), goldenBytes.data(), golden.size() * sizeof(float));

    std::vector<float> logits;
    ASSERT_TRUE(Llm_ForwardSeqNoCache(model, kLlmPathTwin, tokens, &logits, nullptr));
    ASSERT_EQ(logits.size(), golden.size());
    const LogitError right = Compare(logits, golden);

    // Negative controls: the same forward on slightly wrong input has to land outside both limits.
    std::vector<int32_t> wrongLast = tokens;
    wrongLast.back() += 1;
    std::vector<float> wrongLogits;
    ASSERT_TRUE(Llm_ForwardSeqNoCache(model, kLlmPathTwin, wrongLast, &wrongLogits, nullptr));
    const LogitError wrong = Compare(wrongLogits, golden);
    std::vector<int32_t> swapped = tokens;
    std::swap(swapped[swapped.size() - 3], swapped[swapped.size() - 2]);
    std::vector<float> swappedLogits;
    ASSERT_TRUE(Llm_ForwardSeqNoCache(model, kLlmPathTwin, swapped, &swappedLogits, nullptr));
    const LogitError order = Compare(swappedLogits, golden);

    std::printf("LlmLlamaCppGolden max abs %.6f rms %.6f; wrong last token %.6f / %.6f; two tokens swapped %.6f / %.6f\n",
                right.maxAbs, right.rms, wrong.maxAbs, wrong.rms, order.maxAbs, order.rms);

    constexpr float kMaxAbsLimit = 0.35f;
    constexpr double kRmsLimit = 0.1;
    EXPECT_LT(right.maxAbs, kMaxAbsLimit);
    EXPECT_LT(right.rms, kRmsLimit);
    EXPECT_GT(wrong.maxAbs, kMaxAbsLimit);
    EXPECT_GT(wrong.rms, kRmsLimit);
    EXPECT_GT(order.maxAbs, kMaxAbsLimit);
    EXPECT_GT(order.rms, kRmsLimit);
}
#endif  // RAYLIBGAME_UNIT_TESTS
