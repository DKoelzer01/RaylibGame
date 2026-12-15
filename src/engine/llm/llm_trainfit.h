#pragma once
// wire2 fit driver #3205: JSONL -> masked Llm_TrainStep loop -> .rba adapter. Plain C++17, no raylib, no threads.
// One step per example (batch 1); no gradient accumulation - mimic a larger batch by lowering lr.
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>
#include "llm/llm_model.h"
#include "llm/llm_tokenizer.h"
#include "llm/llm_train.h"

struct LlmTrainFitOptions {
    uint32_t rank = 8;        // Llm_TrainInit rank (1..256)
    uint64_t seed = 1;        // init seed; the shuffle stream is seeded from seed (see .cpp)
    uint32_t epochs = 1;
    float lr = 1e-4f;         // pinned for every step
    size_t maxExamples = 0;   // 0 = all loaded
    uint32_t maxSeq = 0;      // 0 = m.ctx; longer examples are skipped
    float scale = 0.0f;       // > 0: st.scale = scale after init (alpha/rank); 0: keep init's 1.0
};
struct LlmTrainFitReport {
    size_t loaded = 0, skippedBad = 0, skippedLong = 0, trained = 0;
    double firstLoss = 0.0, lastLoss = 0.0;   // first/last executed step's loss
};
bool LlmTrainFit(const LlmModel& m, const LlmTokenizer& t, const std::string& jsonlPath,
                 const LlmTrainFitOptions& opt, LlmTrainFitReport* report,
                 std::vector<uint8_t>* rbaOut, std::string* err);
