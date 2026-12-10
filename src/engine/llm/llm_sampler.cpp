#include "llm/llm_sampler.h"
#include <algorithm>
#include <cmath>
#include <vector>

// splitmix64 next state and return value
static uint64_t splitmix64_next(uint64_t& state) {
    state += 0x9E3779B97F4A7C15ULL;
    uint64_t z = state;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

// Uniform double in [0,1)
static double uniform01(uint64_t& state) {
    return static_cast<double>(splitmix64_next(state) >> 11) * (1.0 / 9007199254740992.0); // 2^-53
}

void Samp_Seed(LlmSampler* s, uint64_t seed) {
    s->state = seed;
}

int32_t Samp_Pick(LlmSampler* s, const float* logits, int n, const uint8_t* allowed) {
    // Collect candidate ids
    std::vector<int> candidates;
    candidates.reserve(n);
    for (int i = 0; i < n; ++i) {
        if (!allowed || allowed[i] != 0) {
            candidates.push_back(i);
        }
    }
    if (candidates.empty()) return -1;

    // Greedy: temperature <= 0
    if (s->temperature <= 0.0f) {
        int best = candidates[0];
        float bestLogit = logits[best];
        for (size_t k = 1; k < candidates.size(); ++k) {
            int id = candidates[k];
            if (logits[id] > bestLogit) {
                bestLogit = logits[id];
                best = id;
            }
            // ties: lowest id wins (candidates are in increasing order)
        }
        return best;
    }

    // Sort candidates by logit descending, ties by lower id
    std::sort(candidates.begin(), candidates.end(), [&](int a, int b) {
        if (logits[a] != logits[b]) return logits[a] > logits[b];
        return a < b;
    });

    // Apply topK
    if (s->topK > 0 && static_cast<int>(candidates.size()) > s->topK) {
        candidates.resize(s->topK);
    }

    const double temp = static_cast<double>(s->temperature);
    const int m = static_cast<int>(candidates.size());

    // Compute probabilities: p_i = exp((l_i - l_0) / temperature)
    std::vector<double> probs(m);
    for (int i = 0; i < m; ++i) {
        probs[i] = std::exp((static_cast<double>(logits[candidates[i]]) - static_cast<double>(logits[candidates[0]])) / temp);
    }

    // Normalise to sum 1
    double sum = 0.0;
    for (int i = 0; i < m; ++i) sum += probs[i];
    for (int i = 0; i < m; ++i) probs[i] /= sum;

    // Apply topP
    int keepCount = m;
    if (s->topP < 1.0f) {
        double topP = static_cast<double>(s->topP);
        double cum = 0.0;
        keepCount = m; // at least 1 candidate
        for (int i = 0; i < m; ++i) {
            cum += probs[i];
            if (cum >= topP) {
                keepCount = i + 1;
                break;
            }
        }
        // Renormalise over kept prefix
        double prefixSum = 0.0;
        for (int i = 0; i < keepCount; ++i) prefixSum += probs[i];
        for (int i = 0; i < keepCount; ++i) probs[i] /= prefixSum;
    }

    // Draw one uniform and walk cumulative sum
    double u = uniform01(s->state);
    double cum = 0.0;
    for (int i = 0; i < keepCount; ++i) {
        cum += probs[i];
        if (cum > u) {
            return candidates[i];
        }
    }
    // Rounding fallback: return last candidate
    return candidates[keepCount - 1];
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3121): greedy, determinism, topK, topP, and distribution ----
#include <gtest/gtest.h>

TEST(LlmSampler, GreedyLowestIdOnTie) {
    // logits {1,5,5,2}: greedy picks id 1 (lowest id on tie between 1 and 2)
    float logits[] = {1.0f, 5.0f, 5.0f, 2.0f};
    LlmSampler s;
    Samp_Seed(&s, 42);
    uint64_t stateBefore = s.state;
    EXPECT_EQ(Samp_Pick(&s, logits, 4, nullptr), 1);
    EXPECT_EQ(s.state, stateBefore); // no random draw consumed
}

TEST(LlmSampler, GreedyWithMask) {
    // mask {1,0,1,1}: id 1 is blocked, so candidates are {0,2,3}, logits {1,_,5,2} -> id 2
    float logits[] = {1.0f, 5.0f, 5.0f, 2.0f};
    uint8_t mask[] = {1, 0, 1, 1};
    LlmSampler s;
    Samp_Seed(&s, 42);
    EXPECT_EQ(Samp_Pick(&s, logits, 4, mask), 2);
}

TEST(LlmSampler, GreedyAllZeroMaskReturnsMinusOne) {
    float logits[] = {1.0f, 2.0f, 3.0f};
    uint8_t mask[] = {0, 0, 0};
    LlmSampler s;
    Samp_Seed(&s, 42);
    EXPECT_EQ(Samp_Pick(&s, logits, 3, mask), -1);
}

TEST(LlmSampler, GreedyDoesNotChangeState) {
    float logits[] = {1.0f, 5.0f, 5.0f, 2.0f};
    LlmSampler s;
    Samp_Seed(&s, 99);
    uint64_t stateBefore = s.state;
    Samp_Pick(&s, logits, 4, nullptr);
    EXPECT_EQ(s.state, stateBefore);
}

TEST(LlmSampler, Determinism) {
    // 50 calls with temperature 0.8, topK 3, topP 0.9, fixed 10-logit vector
    float logits[10];
    for (int i = 0; i < 10; ++i) {
        logits[i] = static_cast<float>(i * 0.37);
        // values i*0.37 mod 2
        while (logits[i] >= 2.0f) logits[i] -= 2.0f;
    }

    LlmSampler s42, s43;
    s42.temperature = 0.8f; s42.topK = 3; s42.topP = 0.9f;
    s43.temperature = 0.8f; s43.topK = 3; s43.topP = 0.9f;
    Samp_Seed(&s42, 42);
    Samp_Seed(&s43, 43);

    int seq42[50], seq43[50];
    for (int i = 0; i < 50; ++i) {
        seq42[i] = Samp_Pick(&s42, logits, 10, nullptr);
        seq43[i] = Samp_Pick(&s43, logits, 10, nullptr);
    }

    // Same seed gives identical sequence
    LlmSampler s42b;
    s42b.temperature = 0.8f; s42b.topK = 3; s42b.topP = 0.9f;
    Samp_Seed(&s42b, 42);
    for (int i = 0; i < 50; ++i) {
        EXPECT_EQ(Samp_Pick(&s42b, logits, 10, nullptr), seq42[i]);
    }

    // Different seed gives different sequence
    bool different = false;
    for (int i = 0; i < 50; ++i) {
        if (seq42[i] != seq43[i]) { different = true; break; }
    }
    EXPECT_TRUE(different);
}

TEST(LlmSampler, TopK1AlwaysReturnsArgmax) {
    // With topK=1 and temperature 5, always returns the argmax
    float logits[] = {1.0f, 3.0f, 2.0f, 5.0f, 4.0f};
    LlmSampler s;
    s.temperature = 5.0f;
    s.topK = 1;
    s.topP = 1.0f;
    Samp_Seed(&s, 123);
    for (int i = 0; i < 100; ++i) {
        EXPECT_EQ(Samp_Pick(&s, logits, 5, nullptr), 3); // id 3 has logit 5.0 (max)
    }
}

TEST(LlmSampler, UniformDistribution) {
    // Over 4000 draws at temperature 1, logits {0, 0}: two ids each between 1700 and 2300
    float logits[] = {0.0f, 0.0f};
    LlmSampler s;
    s.temperature = 1.0f;
    s.topK = 0;
    s.topP = 1.0f;
    Samp_Seed(&s, 7777);
    int count0 = 0, count1 = 0;
    for (int i = 0; i < 4000; ++i) {
        int id = Samp_Pick(&s, logits, 2, nullptr);
        if (id == 0) ++count0;
        else if (id == 1) ++count1;
    }
    EXPECT_GE(count0, 1700);
    EXPECT_LE(count0, 2300);
    EXPECT_GE(count1, 1700);
    EXPECT_LE(count1, 2300);
}

TEST(LlmSampler, MaskRestrictsToAllowed) {
    // With mask {0,1}, always returns id 1
    float logits[] = {10.0f, 1.0f};
    uint8_t mask[] = {0, 1};
    LlmSampler s;
    s.temperature = 1.0f;
    s.topK = 0;
    s.topP = 1.0f;
    Samp_Seed(&s, 555);
    for (int i = 0; i < 100; ++i) {
        EXPECT_EQ(Samp_Pick(&s, logits, 2, mask), 1);
    }
}

TEST(LlmSampler, TopPCutsToSingleCandidate) {
    // topP 0.5 with logits {10,0,0}: id 0 dominates, always returns id 0
    float logits[] = {10.0f, 0.0f, 0.0f};
    LlmSampler s;
    s.temperature = 1.0f;
    s.topK = 0;
    s.topP = 0.5f;
    Samp_Seed(&s, 333);
    for (int i = 0; i < 100; ++i) {
        EXPECT_EQ(Samp_Pick(&s, logits, 3, nullptr), 0);
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
