#pragma once
// Qwen-family byte-level BPE tokenizer (#3118, step 3 of the in-engine LLM runtime #3104). Engine-side, no game code.
//
// Vocabulary form: tokens are stored the way GGUF stores them, in the GPT-2 byte-to-unicode form: every byte of the
// token's real bytes is shown as one code point (printable Latin-1 bytes 33..126, 161..172, 174..255 map to
// themselves, the other 68 bytes b map to 256 + k in increasing byte order, so byte 32 (space) is U+0120 "Ġ"), the
// result encoded as UTF-8. Merges are strings "left right" (one ASCII space between two stored-form tokens), rank =
// position in the list. Token types follow GGUF: 1 normal, 2 unknown, 3 control, 4 user-defined, 5 unused, 6 byte.
// Types 3 and 4 are "special": matched in text only when the caller asks for it (parseSpecial).
//
// .rbm carriage (see llm_format.h): meta strings "tokenizer.ggml.tokens" and "tokenizer.ggml.merges" hold
// Tok_PackStrings blobs, "tokenizer.ggml.token_type" a packed array of u8 types (one byte per token), the ids are u64
// meta "tokenizer.ggml.bos_token_id" / "eos_token_id" / "padding_token_id", plus strings "tokenizer.ggml.pre"
// ("qwen2", "qwen35" or "dbrx") and "tokenizer.chat_template".
//
// Threading: a loaded LlmTokenizer is read-only; any function here may run on any thread (no GL, no globals).
#include <cstdint>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "llm/llm_format.h"

struct LlmTokenizer {
    std::vector<std::string> tokens;                    // id -> stored (byte-unicode) form
    std::vector<uint8_t> types;                         // id -> GGUF token type (same size as tokens)
    std::unordered_map<std::string, int32_t> idOf;      // stored form -> id (lowest id wins on a duplicate)
    std::unordered_map<std::string, uint32_t> rankOf;   // "left right" -> merge rank
    int32_t byteId[256];                                // byte value -> id of its single-byte token, -1 if absent
    std::vector<int32_t> specials;                      // ids of types 3 and 4, longest stored text first
    std::vector<std::string> raw;                       // id -> real bytes (stored form decoded; specials: their text)
    bool marks = false;                                 // set only by pre "qwen35" (\p{M} counts as a letter); false for "qwen2", "smollm", empty
    bool digitGroups = false;                           // set only by pre "dbrx" (\p{N}{1,3}); false for "qwen2", "smollm", empty
    int32_t bos = -1, eos = -1, pad = -1;               // -1 = absent
    std::string chatTemplate;                           // tokenizer.chat_template, kept for display only
    LlmTokenizer() { for (int i = 0; i < 256; ++i) byteId[i] = -1; }
};

struct LlmChatMessage { std::string role; std::string content; };   // role "system", "user" or "assistant"

// ---- loading (llm_tokenizer.cpp) ----
// u32 count, then count x { u32 len, bytes }, all little-endian. Unpack fails (false, *out empty) on a short blob, a
// count over 1<<22 or a length that runs past the end.
std::string Tok_PackStrings(const std::vector<std::string>& v);
bool Tok_UnpackStrings(const std::string& blob, std::vector<std::string>* out);
// Build from parts: derives idOf, rankOf, byteId, specials, raw. `types` may be empty (all 1) or the size of tokens.
// `pre` is "qwen2", "qwen35", "dbrx" or "smollm" ("smollm" uses the qwen2 rule: marks and digitGroups false; empty = "qwen2"); anything else fails. False + *err on a size mismatch or a bad pre.
bool Tok_FromParts(const std::vector<std::string>& tokens, const std::vector<std::string>& merges,
                   const std::vector<uint8_t>& types, const std::string& pre, int32_t bos, int32_t eos, int32_t pad,
                   LlmTokenizer* out, std::string* err);
// Read the meta entries above from a parsed .rbm; false + *err when tokens are missing or malformed.
bool Tok_Load(const RbmFile& f, LlmTokenizer* out, std::string* err);
// A small built-in fixture vocabulary (512 tokens, a dozen merges, 3 specials) for tests and rbmconvert --synthetic.
void Tok_FixtureParts(std::vector<std::string>* tokens, std::vector<std::string>* merges, std::vector<uint8_t>* types);

// Shared byte/UTF-8 helpers (llm_tokenizer.cpp). Tok_ByteToCp: the stored-form code point of byte b. Tok_CpToByte: the
// inverse, -1 when cp is not one of the 256 stored-form code points. Tok_AppendUtf8 appends cp (1..4 bytes; cp > 0x10FFFF
// or a surrogate appends U+FFFD). Tok_NextCp decodes the code point at *pos of UTF-8 that is known valid and advances *pos;
// at an invalid or truncated sequence it yields U+FFFD and advances one byte; false only when *pos >= s.size().
uint32_t Tok_ByteToCp(uint8_t b);
int Tok_CpToByte(uint32_t cp);
void Tok_AppendUtf8(std::string* out, uint32_t cp);
bool Tok_NextCp(const std::string& s, size_t* pos, uint32_t* cp);

// ---- pre-tokeniser (llm_pretok.cpp) ----
// Replace every invalid UTF-8 sequence (stray or truncated bytes, overlongs, surrogates, > U+10FFFF) with U+FFFD.
std::string Tok_SanitizeUtf8(const std::string& s);
// Split valid UTF-8 into pieces [start,end) byte ranges that tile the whole input, by the Qwen2 regex
//   (?:'[sS]|'[tT]|'[rR][eE]|'[vV][eE]|'[mM]|'[lL][lL]|'[dD])|[^\r\n\p{L}\p{N}]?\p{L}+|\p{N}| ?[^\s\p{L}\p{N}]+[\r\n]*|\s*[\r\n]+|\s+(?!\S)|\s+
// (with marks: \p{L} in both letter positions becomes [\p{L}\p{M}]; with digitGroups: alternative 3 is \p{N}{1,3}).
// Hand-written, no std::regex.
void Tok_PreSplit(const std::string& utf8, bool marks, std::vector<std::pair<size_t, size_t>>* pieces, bool digitGroups = false);

// ---- encode / decode (llm_bpe.cpp) ----
// Encode: sanitise, then (parseSpecial) cut out exact special-token texts, pre-split the rest, byte-map each piece, merge by rank.
// parseSpecial=false: special-token text is ordinary characters (user content). Appends to *ids; never adds bos/eos.
void Tok_Encode(const LlmTokenizer& t, const std::string& text, bool parseSpecial, std::vector<int32_t>* ids);
// Real bytes of one token (specials: their text; out-of-range id: empty).
std::string Tok_TokenBytes(const LlmTokenizer& t, int32_t id);
// Concatenated bytes of all ids (may end inside a code point; use TokStream for streaming).
std::string Tok_Decode(const LlmTokenizer& t, const std::vector<int32_t>& ids);
// Streaming decode: push one id at a time; the result is the longest prefix of the pending bytes that ends on a code
// point boundary (never splits a code point); an incomplete tail is held back. Flush emits a held tail as U+FFFD.
struct TokStream { std::string pending; };
std::string Tok_StreamPush(const LlmTokenizer& t, TokStream* s, int32_t id);
std::string Tok_StreamFlush(TokStream* s);

// ---- chat template (llm_chat.cpp) ----
// Hard-coded Qwen ChatML: per message "<|im_start|>" role "\n" content "<|im_end|>" "\n"; with addGenerationPrompt a
// trailing "<|im_start|>assistant\n". The special tokens are inserted by id (looked up by their text), the role and
// content are encoded with parseSpecial=false so user text can never forge a control token. False + *err when the
// vocabulary lacks <|im_start|> or <|im_end|> or a role is not system/user/assistant.
bool Tok_ChatML(const LlmTokenizer& t, const std::vector<LlmChatMessage>& msgs, bool addGenerationPrompt,
                std::vector<int32_t>* ids, std::string* err);
