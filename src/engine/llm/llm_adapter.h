#pragma once
// .rba LoRA adapter = the .rbm container, meta rba.kind='adapter' (#3124)
#include <cstdint>
#include <string>
#include <vector>
#include "llm/llm_format.h"
#include "llm/llm_lora.h"
#include "llm/llm_model.h"

constexpr uint64_t kRbaVersion = 1;

// Rbm_Fnv1a64(base.buf, base.dataOffset): header+meta+table, which holds every tensor checksum
uint64_t Llm_ModelHash(const RbmFile& base);

// Writes an adapter file. tensors named "blk.<l>.<slot>.lora_a" / ".lora_b", slot in q k v o gate up down.
// a: dims {inDim, rank}; b: dims {rank, outDim}. Adds meta (in this order): "rba.kind" string "adapter",
// "rba.version" u64 kRbaVersion, "rba.base_hash" u64, "rba.rank" u64, "rba.scale" f64 bits (memcpy of double(scale));
// build.arch = kRbmArchPlainGqa; then Rbm_Write.
bool Rba_Write(uint64_t baseHash, uint32_t rank, float scale, const std::vector<RbmBuildTensor>& tensors, std::vector<uint8_t>* out, std::string* err);

// Reads an adapter parsed with Rbm_Parse. Checks: rba.kind=="adapter", rba.version==kRbaVersion,
// rba.base_hash==baseHash (else err "adapter is for a different base model"), rank 1..256, scale finite.
// For each layer l < m.nLayers and slot (q,k,v,o,gate,up,down): both lora_a and lora_b present -> shapes must be
// a: rowLen==base matrix rowLen and rows==rank, b: rowLen==rank and rows==base matrix rows (base matrix = m.layers[l].q etc.),
// quant f32/f16/Q8_0 only, rowBytes via Rbm_TensorBytes(quant,&rowLen,1,&rowBytes), tensor bytes == rows*rowBytes;
// set present=true and views (data=Rbm_TensorData, quant,rowLen,rows,rowBytes). Only one of the pair -> error.
// Every tensor in the file must be consumed (an unknown or out-of-range-layer name -> error).
// out->layers sized m.nLayers; out->baseHash, rank, scale set. On any failure *out is left default and *err set;
// never crash on bad input. Views alias f.buf, which must outlive the adapter.
bool Llm_AdapterLoad(const RbmFile& f, const LlmModel& m, uint64_t baseHash, LlmAdapter* out, std::string* err);

// A synthetic adapter for the Synth_Rbm(seed) model: every layer, all 7 slots, f32 A and B from an integer PRNG seeded with seed (values in [-0.05,0.05)), scale 0.5, baseHash = Llm_ModelHash of the parsed base.
bool Synth_Rba(uint64_t seed, uint32_t rank, std::vector<uint8_t>* out, std::string* err);

// Converts a llama.cpp LoRA GGUF to .rba bytes for the base with hash baseHash. Tensors "blk.<l>.<name>.weight.lora_a" / ".lora_b" with <name> attn_q->q, attn_k->k, attn_v->v, attn_output->o, ffn_gate->gate, ffn_up->up, ffn_down->down; any other tensor name or an unsupported type (only f32, f16, Q8_0 kept as-is) is an error naming the tensor. rank = dims[1] of the first lora_a (GGUF a: dims {inDim, rank}; b: dims {rank, outDim}; every a must have dims[1]==rank and every b dims[0]==rank, else error; zero tensors is an error). alpha from kv "adapter.lora.alpha" (GgufKv type 6, value in .f; default = rank if absent); scale = alpha / rank.
bool Rba_ConvertGgufLora(const uint8_t* gguf, size_t size, uint64_t baseHash, std::vector<uint8_t>* out, std::string* err);
