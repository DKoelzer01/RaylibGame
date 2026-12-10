#include "llm/llm_lora.h"

#include <vector>

// y[0..b.rows) += scale * (B (A x)): the low-rank delta is two dense mat-vecs, so the adapter reuses Llm_MatVec.
void Llm_LoraAdd(const LlmLoraMat& m, LlmPath path, float scale, const float* x, float* y) {
    if (!m.present) return;
    std::vector<float> t(m.a.rows);
    Llm_MatVec(m.a, path, x, t.data());
    std::vector<float> d(m.b.rows);
    Llm_MatVec(m.b, path, t.data(), d.data());
    for (uint64_t i = 0; i < m.b.rows; ++i) y[i] += scale * d[i];
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3124): the adapter delta equals a hand-computed B (A x), on both paths ----
#include <gtest/gtest.h>

TEST(LlmLora, AddMatchesManual) {
    // A is 2x4 (rank 2, input dim 4), B is 3x2 (output dim 3, rank 2); f32 rows, rowBytes = rowLen*4.
    std::vector<float> av(2 * 4), bv(3 * 2);
    for (uint64_t r = 0; r < 2; ++r) for (uint64_t c = 0; c < 4; ++c) av[r * 4 + c] = 0.1f * (r * 4 + c + 1);
    for (uint64_t r = 0; r < 3; ++r) for (uint64_t c = 0; c < 2; ++c) bv[r * 2 + c] = 0.1f * (r * 2 + c + 1);

    LlmMat a;
    a.data = reinterpret_cast<const uint8_t*>(av.data());
    a.quant = 0;
    a.rowLen = 4;
    a.rows = 2;
    a.rowBytes = 4 * 4;
    LlmMat b;
    b.data = reinterpret_cast<const uint8_t*>(bv.data());
    b.quant = 0;
    b.rowLen = 2;
    b.rows = 3;
    b.rowBytes = 2 * 4;

    LlmLoraMat m;
    m.a = a;
    m.b = b;
    m.present = true;

    const float x[4] = {1.0f, -2.0f, 3.0f, 0.5f};
    const float scale = 0.5f;

    // The expected delta, by hand: t = A x, then d = B t, then y += scale * d.
    float exp[3];
    for (uint64_t r = 0; r < 3; ++r) {
        float d = 0.0f;
        for (uint64_t k = 0; k < 2; ++k) {
            float t = 0.0f;
            for (uint64_t c = 0; c < 4; ++c) t += av[k * 4 + c] * x[c];  // t[k] = row k of A dot x
            d += bv[r * 2 + k] * t;
        }
        exp[r] = 1.0f + scale * d;
    }

    for (int path = 0; path < 2; ++path) {
        const LlmPath p = path == 0 ? kLlmPathRef : kLlmPathTwin;
        float y[3] = {1.0f, 1.0f, 1.0f};
        Llm_LoraAdd(m, p, scale, x, y);
        for (uint64_t i = 0; i < 3; ++i) EXPECT_NEAR(y[i], exp[i], 1e-5f) << "path " << path << " row " << i;
    }
}

TEST(LlmLora, AbsentAdapterLeavesYUnchanged) {
    std::vector<float> av(2 * 4, 0.25f), bv(3 * 2, 0.5f);
    LlmLoraMat m;
    m.a.data = reinterpret_cast<const uint8_t*>(av.data());
    m.a.quant = 0;
    m.a.rowLen = 4;
    m.a.rows = 2;
    m.a.rowBytes = 4 * 4;
    m.b.data = reinterpret_cast<const uint8_t*>(bv.data());
    m.b.quant = 0;
    m.b.rowLen = 2;
    m.b.rows = 3;
    m.b.rowBytes = 2 * 4;
    m.present = false;  // no adapter loaded: the residual must not move

    const float x[4] = {1.0f, -2.0f, 3.0f, 0.5f};
    float y[3] = {1.0f, 1.0f, 1.0f};
    Llm_LoraAdd(m, kLlmPathRef, 0.5f, x, y);
    for (uint64_t i = 0; i < 3; ++i) EXPECT_FLOAT_EQ(y[i], 1.0f);
}
#endif // RAYLIBGAME_UNIT_TESTS
