#pragma once
// GGUF -> .rbm converter and the synthetic tiny model (#3117). Engine code, no game types; used by tools/llm/rbmconvert and llmrun and the unit tests.
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

// Converts a GGUF buffer (tensors f32/f16/Q8_0/Q4_K/Q6_K only) to .rbm bytes. Scalar metadata is copied (arrays skipped; the tokenizer is a later step). Fails with *err on an unsupported tensor type or a bad file.
bool Rbm_ConvertGguf(const uint8_t* gguf, size_t size, std::vector<uint8_t>* rbmOut, std::string* err);

// A tiny deterministic model as a GGUF v3 file (2 layers, hidden 64, ffn 256, vocab 512, tied embedding), weights from an integer PRNG seeded with `seed`. Same seed = same bytes.
std::vector<uint8_t> Synth_Gguf(uint64_t seed);
bool Synth_Rbm(uint64_t seed, std::vector<uint8_t>* out, std::string* err);   // Synth_Gguf then Rbm_ConvertGguf
