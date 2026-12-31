#pragma once
// LLM forward pass and generation (#3117). Plain C++17, no raylib, no threads.
#include <atomic>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <vector>
#include "llm/llm_format.h"
#include "llm/llm_gdfa.h"
#include "llm/llm_gmask.h"
#include "llm/llm_quant.h"
#include "llm/llm_sampler.h"

class LlmPool;

enum LlmPath : int { kLlmPathRef = 0, kLlmPathTwin = 1 };

struct LlmMat { const uint8_t* data = nullptr; uint32_t quant = 0; uint64_t rowLen = 0, rows = 0, rowBytes = 0; };
// a VIEW into the RbmFile buffer; row r at data + r*rowBytes

struct LlmLayer { LlmMat q, k, v, o, gate, up, down; std::vector<float> attnNorm, ffnNorm, qNorm, kNorm, qBias, kBias, vBias; };

struct LlmModel { uint32_t nLayers = 0, hidden = 0, ffn = 0, nHeads = 0, nKvHeads = 0, headDim = 0, vocab = 0, ctx = 0; float eps = 1e-6f, ropeBase = 10000.0f;
    float attnScale = 0.0f, embScale = 1.0f, residScale = 1.0f, logitScale = 1.0f;  // attnScale 0 = use 1/sqrt(headDim)
    bool ropeInterleaved = false;  // false = neox pairing (i, i + headDim/2), true = interleaved pairing (2i, 2i+1)
    LlmMat embd, head; std::vector<float> outNorm; std::vector<LlmLayer> layers;
    // fnv1a64 of the .rbm bytes before the data section (header+meta+table), which holds every tensor checksum; 0 for a hand-built model.
    uint64_t id = 0; };

// A read-only shared prefix (persona tokens), built once: slabs hold nLayers * len * kvDim floats, layer stride = len.
// When q8 the f32 slabs are empty and kq/vq hold the same rows as Q8_0 blocks (layer stride len*kvDim/32 blocks).
struct LlmKvPrefix { std::vector<float> k, v; std::vector<LlmQ8Block> kq, vq; bool q8 = false; uint32_t len = 0; uint64_t key = 0; };
// len = ABSOLUTE position count (prefix->len + positions in the own slab); position t < prefix->len lives in the prefix.
// cap = positions the own slab holds; q8 as above, so k/v are empty and kq/vq carry the rows.
struct LlmKv { std::vector<float> k, v; std::vector<LlmQ8Block> kq, vq; bool q8 = false; uint32_t len = 0; uint32_t cap = 0; std::shared_ptr<const LlmKvPrefix> prefix; };

struct LlmAdapter;  // llm/llm_lora.h; only a pointer crosses this header.

bool Llm_KvPrefixBuild(const LlmModel& m, LlmPath path, const LlmAdapter* ad, const std::vector<int32_t>& tokens, LlmKvPrefix* out, bool q8 = false);

bool Llm_ModelLoad(const RbmFile& f, LlmModel* out, std::string* err);
bool Llm_KvBytesOk(uint64_t nLayers, uint64_t ctx, uint64_t kvDim, uint64_t* bytes);
void Llm_MatVec(const LlmMat& w, LlmPath path, const float* x, float* y);
// Batched: rows [rowBegin, rowBegin + rowCount) of w for n tokens in one call. x packs the n tokens back to back (token t at x + t*w.rowLen); y packs n rowCount-float rows back to back (token t at y + t*rowCount). Every output float is bit-identical to a per-token Llm_MatVec over the same rows. No-op when rowCount or n is 0, and when [rowBegin, rowBegin + rowCount) would reach past w.rows.
// Pooling (pool != nullptr) is only effective when path == kLlmPathTwin; pooled results are bit-identical to the serial call.
void Llm_MatMat(const LlmMat& w, LlmPath path, uint64_t rowBegin, uint64_t rowCount, uint64_t n, const float* x, float* y, LlmPool* pool = nullptr);
void Llm_RmsNorm(const float* x, const float* w, uint32_t n, float eps, float* y);
// Rotate one head: interleaved = false pairs i with i + headDim/2 (neox), true pairs 2i with 2i+1.
void Llm_Rope(float* v, uint32_t headDim, uint32_t pos, float base, bool interleaved = false);
void Llm_Softmax(float* v, uint32_t n);
float Llm_Silu(float x);
void Llm_KvInit(const LlmModel& m, LlmKv* kv, bool q8 = false);
// A cache of exactly `cap` positions per layer; the scheduler sizes each request to prompt+maxNew.
void Llm_KvInitSized(const LlmModel& m, LlmKv* kv, uint32_t cap, bool q8 = false);
// Rolls the own tail back to `len` absolute positions, clamped to [prefixLen, kv->len]: the shared prefix
// segment (kv->prefix) is never truncated and truncation never extends. Discarded rows stay in the slab
// until the next Llm_ForwardToken overwrites them.
void Llm_KvTruncate(LlmKv* kv, uint32_t len);
// cancel (may be null) is checked at the start of every layer; when set the call returns false, `logits` is left
// untouched and kv->len is NOT advanced (the cache rows of this position are abandoned).
// Pooling (pool != nullptr) is only effective when path == kLlmPathTwin; pooled results are bit-identical to the serial call.
bool Llm_ForwardToken(const LlmModel& m, LlmPath path, LlmKv* kv, int32_t token, std::vector<float>* logits, std::vector<float>* hiddenOut, const LlmAdapter* ad = nullptr, const std::atomic<bool>* cancel = nullptr, LlmPool* pool = nullptr);
bool Llm_ForwardSeqNoCache(const LlmModel& m, LlmPath path, const std::vector<int32_t>& tokens, std::vector<float>* logitsLast, std::vector<float>* hiddenLast, const LlmAdapter* ad = nullptr);
// Batched prefill: one pass feeds every prompt token as a row of ONE sequence and writes K/V into the cache; bit-identical to the token-by-token Llm_ForwardToken loop. False on bad args or a position that does not fit, or when cancel is set (cache untouched, kv->len unchanged).
// Pooling (pool != nullptr) is only effective when path == kLlmPathTwin; pooled results are bit-identical to the serial call.
bool Llm_ForwardPrefill(const LlmModel& m, LlmPath path, LlmKv* kv, const std::vector<int32_t>& tokens, std::vector<float>* logitsLast, const LlmAdapter* ad = nullptr, const std::atomic<bool>* cancel = nullptr, LlmPool* pool = nullptr);
// R rows, one decode step each: row r feeds tokens[r] into (*kvs)[r] with adapter adapters[adapterIds[r]-1]; id 0 = none.
bool Llm_ForwardRows(const LlmModel& m, LlmPath path, std::vector<LlmKv>* kvs, const std::vector<int32_t>& tokens,
                     const std::vector<uint32_t>& adapterIds, const std::vector<const LlmAdapter*>& adapters,
                     std::vector<std::vector<float>>* logitsOut);

// R rows, one decode step each, KV caches owned by the caller (pointers); row r feeds tokens[r] to kvs[r], adapter
// adapters[adapterIds[r]-1] (0 = none). Validated first; a failed row leaves its logits empty; true only if all succeeded.
// pool is passed to each row's Llm_ForwardToken.
bool Llm_ForwardRowsRef(const LlmModel& m, LlmPath path, const std::vector<LlmKv*>& kvs, const std::vector<int32_t>& tokens,
                        const std::vector<uint32_t>& adapterIds, const std::vector<const LlmAdapter*>& adapters,
                        std::vector<std::vector<float>>* logitsOut, LlmPool* pool = nullptr);
int32_t Llm_Argmax(const float* v, size_t n);
bool Llm_Generate(const LlmModel& m, LlmPath path, const std::vector<int32_t>& prompt, uint32_t maxNew, int32_t stopId, std::vector<int32_t>* out, LlmPool* pool = nullptr);
// One grammar-masked pick (#3121), shared by Llm_GenerateMasked and LlmSched (#3122): masks `logits` to the tokens that keep the
// match at *set alive, picks with sampler and advances *set. Returns the id; tok.eos = the grammar is complete (*set unchanged);
// -1 = nothing permitted or the advance failed. *allowed is scratch; maskMs (may be null) gets the mask time.
int32_t Llm_MaskedPick(const LlmTokenizer& tok, const GTrie& trie, const LlmGrammar& g, LlmSampler* sampler, const std::vector<float>& logits, std::vector<int>* set, std::vector<uint8_t>* allowed, std::vector<double>* maskMs);
// Masked decode: each step GMask_Compute limits Samp_Pick to grammar-legal tokens; eos (tok.eos) is only allowed when the grammar accepts. *finished = true when it stopped on eos (eos is not appended to out). maskMs (may be null) receives GMask_Compute's wall milliseconds per step. False on a forward error, a bad prompt, trie.vocab > m.vocab, or when no token is allowed. ad (may be null) is the loaded adapter whose LoRA delta is applied on every forward step. prefix (may be null) is a shared KV cache of the leading prompt tokens built by Llm_KvPrefixBuild; the prompt argument then holds the tokens AFTER the prefix, generation resumes at prefix->len, and the call returns false when prefix->len + prompt.size() + maxNew exceeds min(m.ctx, 4096). onToken (may be null) is called with every generated token id after it is appended to out; it never changes the output. cancel (may be null) is checked per decode step and inside the batched prefill; when set the call returns false with *finished = false, and out keeps the tokens appended so far (out is empty only when the cancel is seen before the first token is produced).
bool Llm_GenerateMasked(const LlmModel& m, LlmPath path, const std::vector<int32_t>& prompt, uint32_t maxNew, const LlmTokenizer& tok, const GTrie& trie, const LlmGrammar& g, LlmSampler* sampler, std::vector<int32_t>* out, bool* finished, std::vector<double>* maskMs, LlmPool* pool = nullptr, const LlmAdapter* ad = nullptr, std::shared_ptr<const LlmKvPrefix> prefix = nullptr, const std::function<void(uint32_t)>* onToken = nullptr, const std::atomic<bool>* cancel = nullptr);
// KV kept between the turns of one conversation (#3123). Invariant, on every exit of every call below, cancel included:
// ids.size() == kv.len, and ids[t] is the token whose rows are at absolute position t (shared prefix positions included).
// Not thread-safe: the owner serializes access, as for LlmPrefixCache. A default-constructed ConvKv is empty.
struct ConvKv { uint64_t key = 0; LlmKv kv; std::vector<int32_t> ids; };
// Memory limit (design): own-slab positions per conversation (the shared prefix is not counted), and conversations kept.
struct LlmConvKvLimits { uint32_t ownPositions; uint32_t conversations; };
inline constexpr LlmConvKvLimits kLlmConvKvLimit{200, 2};
// True when a run of promptSize tokens (prefix included) and maxNew more fits a ConvKv and the context. When false,
// the Llm_GenerateMasked overload below refuses the run: use the one-shot Llm_GenerateMasked above.
bool Llm_ConvKvFits(const LlmModel& m, size_t promptSize, uint32_t prefixLen, uint32_t maxNew);
// Llm_GenerateMasked on a caller-owned cache: same output as the one-shot call on the whole prompt, but only the tokens
// after the start that `prompt` shares with conv->ids are fed (at least the last one, for its logits). prompt is the WHOLE
// token list; with a prefix, its first prefix->len tokens are the ones the prefix was built from (the caller's duty).
// The cache is dropped and rebuilt when the model, weightsHash, adapter, adapter scale, path or prefix length differs from
// the last call's, or when the shared start is shorter than the prefix. prefilled (may be null) receives the number of
// prompt tokens this call set out to feed. A call refused for its arguments leaves conv untouched.
bool Llm_GenerateMasked(const LlmModel& m, LlmPath path, ConvKv* conv, uint64_t weightsHash, const std::vector<int32_t>& prompt, uint32_t maxNew, const LlmTokenizer& tok, const GTrie& trie, const LlmGrammar& g, LlmSampler* sampler, std::vector<int32_t>* out, bool* finished, std::vector<double>* maskMs, LlmPool* pool = nullptr, const LlmAdapter* ad = nullptr, std::shared_ptr<const LlmKvPrefix> prefix = nullptr, const std::function<void(uint32_t)>* onToken = nullptr, const std::atomic<bool>* cancel = nullptr, size_t* prefilled = nullptr);
// Feeds the known start of a coming prompt into conv, so that the Llm_GenerateMasked call above has only the rest to
// feed. known is the start of that prompt's WHOLE token list (with a prefix, at least the prefix's prefix->len tokens);
// model, weightsHash, adapter, path and prefix must be that call's. Rows conv already holds for known are kept, and it
// is not shortened when it already holds all of them. The rest goes in chunks of kLlmConvKvChunk tokens: on cancel the
// call returns false and conv keeps the whole chunks fed so far. onChunk (may be null) runs after every chunk;
// prefilled (may be null) receives the number of tokens actually fed. False also for a refused argument (conv untouched).
inline constexpr size_t kLlmConvKvChunk = 16;
bool Llm_ConvKvPrefill(const LlmModel& m, LlmPath path, ConvKv* conv, uint64_t weightsHash, const std::vector<int32_t>& known, LlmPool* pool = nullptr, const LlmAdapter* ad = nullptr, std::shared_ptr<const LlmKvPrefix> prefix = nullptr, const std::atomic<bool>* cancel = nullptr, size_t* prefilled = nullptr, const std::function<void()>* onChunk = nullptr);
// Same contract as Llm_GenerateMasked; mask from the lazy DFA; when the DFA hits its state cap the rest of the run uses the NFA path from the current state's set; *fellBack (may be null) reports it; a GDfa already initialised for g is reused warm.
bool Llm_GenerateMaskedDfa(const LlmModel& m, LlmPath path, const std::vector<int32_t>& prompt, uint32_t maxNew, const LlmTokenizer& tok, const GTrie& trie, const GFlatTrie& flat, const LlmGrammar& g, GDfa* dfa, LlmSampler* sampler, std::vector<int32_t>* out, bool* finished, std::vector<double>* maskMs, bool* fellBack);
