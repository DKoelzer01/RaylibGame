#pragma once
// #3104: reply-length statistics of training targets (llmrun train).
#include <cstddef>
#include <vector>

struct LlmReplyStats {
    size_t n = 0;
    double p50 = 0.0, p95 = 0.0;  // nearest-rank percentiles of the lengths
    size_t maxTokens = 0;
    double overPct = 0.0;         // percent of lengths strictly greater than cap
};
LlmReplyStats LlmReplyStatsCompute(const std::vector<size_t>& lengths, size_t cap);
