#pragma once
// wire2 trainer data loader #3205: JSONL line -> ChatML ids + loss mask.
// Line keys id, split, system, history (array of {d, reply}), d, target; conversation = system message,
// then per history entry user entry.d + assistant entry.reply, then user d, then assistant target;
// other fields ignored; id and split copied to the example.

#include <cstdint>
#include <string>
#include <vector>

#include "llm/llm_tokenizer.h"

struct LlmTrainExample {
    std::vector<int32_t> ids;   // ChatML ids of the whole conversation
    std::vector<uint8_t> mask;  // same size as ids; 1 = trained, 0 = context
    std::string id;             // the line's "id" if a string, else empty
    std::string split;          // the line's "split" if a string, else empty
};

struct LlmTrainDataOptions {
    bool trainOnHistory = false;  // false: only the final assistant turn (target) is masked 1
};

bool LlmTrainDataLoad(const std::string& path, const LlmTokenizer& t, const LlmTrainDataOptions& opt,
                      std::vector<LlmTrainExample>* out, size_t* skipped, std::string* err);
