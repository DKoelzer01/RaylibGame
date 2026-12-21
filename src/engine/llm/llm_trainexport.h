#pragma once
// Trainer LoRA state -> .rba adapter file (#3205). Plain C++17, no raylib, no threads.
#include <cstdint>
#include <string>
#include <vector>
#include "llm/llm_train.h"

bool LlmTrainExport(const LlmTrainState& st, uint64_t baseHash, std::vector<uint8_t>* out, std::string* err);
