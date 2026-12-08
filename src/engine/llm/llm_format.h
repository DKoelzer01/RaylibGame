#pragma once
// .rbm (Ringbound model) file format, version 1 (#3117). One file = header + meta + tensor table + data.
// ENDIANNESS: every integer in the file is LITTLE-endian, written and read byte by byte (never by casting a pointer),
//   so a file is identical on every host. f16/f32 tensor payloads are little-endian IEEE; quant blocks keep ggml's layout.
// ALIGNMENT: the data section starts at a multiple of 64 bytes and every tensor offset (relative to the data start)
//   is a multiple of 64; padding is zero. Header, meta and table fields are packed with no padding.
// Layout: header (64 bytes) | meta section | tensor table | zero padding | data section.
//   header: "RBM1" u32 version u32 arch u32 flags(0) u32 nTensors u32 nMeta u64 metaOffset u64 tableOffset u64 dataOffset
//           u64 fileSize u64 fnv1a64(header bytes 0..55)   [4+4+4+4+4+4+8+8+8+8+8 = 64]
//   meta section (at metaOffset): nMeta x { u32 keyLen, key bytes, u32 kind (0 u64, 1 string, 2 f64 bits), value:
//           u64 | (u32 len + bytes) | u64 bits }, then u64 fnv1a64 of the section bytes before it.
//   tensor table (at tableOffset): nTensors x { u32 nameLen, name bytes, u32 quant, u32 nDims, u64 dims[nDims],
//           u64 offset, u64 bytes, u64 fnv1a64(tensor data) }, then u64 fnv1a64 of the table bytes before it.
// A kind-1 (string) meta value is bytes, not text: it may hold binary bytes.
// The tokenizer is carried as the meta strings "tokenizer.ggml.tokens" and "tokenizer.ggml.merges" (Tok_PackStrings
// blobs) and "tokenizer.ggml.token_type" (one byte per token), see llm_tokenizer.h. The format version stays 1: the
// layout is unchanged and the format is unreleased.
// The file is read into memory whole (never memory-mapped: a page fault cannot be caught under MinGW).
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

constexpr uint32_t kRbmVersion = 1;
constexpr uint64_t kRbmAlign = 64;
constexpr size_t kRbmHeaderBytes = 64;
constexpr uint32_t kRbmMaxTensors = 65536, kRbmMaxMeta = 65536, kRbmMaxName = 256, kRbmMaxString = 1u << 26, kRbmMaxDims = 4;
constexpr uint64_t kRbmMaxFileBytes = 1ull << 33;   // 8 GiB reader cap
enum RbmQuant : uint32_t { kRbmF32 = 0, kRbmF16 = 1, kRbmQ8_0 = 8, kRbmQ4_K = 12, kRbmQ6_K = 14 };  // ggml type ids
enum RbmArch : uint32_t { kRbmArchUnspecified = 0, kRbmArchPlainGqa = 1, kRbmArchHybridDeltaNet = 2 };
enum RbmMetaKind : uint32_t { kRbmMetaU64 = 0, kRbmMetaString = 1, kRbmMetaF64 = 2 };
struct RbmMeta { std::string key; uint32_t kind = 0; uint64_t u = 0 /* u64 value, or f64 bit pattern */; std::string s; };
struct RbmTensor { std::string name; uint32_t quant = 0; uint32_t nDims = 0; uint64_t dims[4] = {1, 1, 1, 1};
                   uint64_t offset = 0 /* from dataOffset */; uint64_t bytes = 0; uint64_t checksum = 0; };
struct RbmFile {   // a parsed view: `buf` is NOT owned and must outlive it
    uint32_t version = 0, arch = 0; uint64_t dataOffset = 0;
    std::vector<RbmMeta> meta; std::vector<RbmTensor> tensors; const uint8_t* buf = nullptr; size_t size = 0; };
struct RbmBuildTensor { std::string name; uint32_t quant = 0; uint32_t nDims = 0; uint64_t dims[4] = {1, 1, 1, 1}; std::vector<uint8_t> data; };
struct RbmBuild { uint32_t arch = 0; std::vector<RbmMeta> meta; std::vector<RbmBuildTensor> tensors; };

uint64_t Rbm_Fnv1a64(const uint8_t* p, size_t n, uint64_t seed = 14695981039346656037ull);
// Elements and bytes of one quant block (f32: 1 elem 4 bytes, f16: 1 elem 2, Q8_0: 32 elems 34 bytes, Q4_K: 256 elems 144, Q6_K: 256 elems 210). False for an unknown type.
bool Rbm_QuantInfo(uint32_t quant, uint32_t* blockElems, uint32_t* blockBytes);
// Bytes of a tensor with `nDims` (1..4) dims, dims[0] = row length. False on unknown type, a zero dim, row length not a multiple of blockElems, or overflow.
bool Rbm_TensorBytes(uint32_t quant, const uint64_t* dims, uint32_t nDims, uint64_t* bytes);
// Parse + validate `size` bytes at `buf` (never crashes on bad input: returns false and fills *err). verifyData also checks every tensor's checksum.
// `out` must be non-null (nullptr gives "no output"); on every failure path *out is left empty.
bool Rbm_Parse(const uint8_t* buf, size_t size, bool verifyData, RbmFile* out, std::string* err);
const RbmTensor* Rbm_Find(const RbmFile& f, const std::string& name);   // nullptr if absent
const uint8_t* Rbm_TensorData(const RbmFile& f, const RbmTensor& t);    // f.buf + f.dataOffset + t.offset
bool Rbm_Write(const RbmBuild& in, std::vector<uint8_t>* out, std::string* err);  // checks each tensor's data.size() == Rbm_TensorBytes
bool Rbm_FileSizeOk(uint64_t size);   // size in bytes within the kRbmMaxFileBytes reader cap
bool Rbm_ReadFile(const char* path, std::vector<uint8_t>* out, std::string* err);   // whole file, capped at kRbmMaxFileBytes
bool Rbm_WriteFile(const char* path, const std::vector<uint8_t>& data, std::string* err);
