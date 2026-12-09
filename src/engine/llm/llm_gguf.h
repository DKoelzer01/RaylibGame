#pragma once
// GGUF reader (#3117): parses header, metadata and tensor table of a GGUF v2/v3 file held in memory. Little-endian on disk.
// Never crashes on a malformed file: every length and count is checked against the bytes left; returns false + *err.
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

constexpr uint64_t kGgufMaxTensors = 100000, kGgufMaxKv = 100000, kGgufMaxString = 1ull << 24, kGgufMaxArray = 1ull << 26,
                 kGgufMaxTokArray = 1ull << 21;

struct GgufKv { std::string key; uint32_t type = 0;   // GGUF value type 0..12 (4 u32, 5 i32, 6 f32, 8 string, 9 array, 10 u64, 12 f64 ...)
                bool isArray = false; uint32_t arrType = 0; uint64_t arrCount = 0;   // array contents are kept only for tokenizer arrays, others are only counted
                uint64_t u = 0; int64_t i = 0; double f = 0; std::string s;       // scalar value: ints in u/i, floats in f, strings in s
                std::vector<std::string> strs;   // filled only for array keys starting with "tokenizer.ggml."
                std::vector<int64_t> ints; };     // filled only for array keys starting with "tokenizer.ggml."

struct GgufTensor { std::string name; uint32_t nDims = 0; uint64_t dims[4] = {1, 1, 1, 1}; uint32_t type = 0;
                    uint64_t offset = 0 /* from dataStart */; uint64_t bytes = 0; bool supported = false; /* type is one of f32,f16,Q8_0,Q4_K,Q6_K: bytes then computed and checked inside the file */ };

struct GgufFile { uint32_t version = 0; uint64_t alignment = 32; uint64_t dataStart = 0; std::vector<GgufKv> kv; std::vector<GgufTensor> tensors; };

// headerOnly skips the data-start and tensor-extent checks (for a prefix of a huge file: header, kv and tensor infos only);
// a tensor's bytes are still computed.
bool Gguf_Parse(const uint8_t* buf, size_t size, GgufFile* out, std::string* err, bool headerOnly = false);
const GgufKv* Gguf_FindKv(const GgufFile& f, const std::string& key);   // nullptr if absent
