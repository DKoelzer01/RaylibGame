#include "llm/llm_convert.h"
#include "llm/llm_format.h"
#include "llm/llm_gguf.h"
#include "llm/llm_tokenizer.h"

#include <cstring>   // memcpy for float bit patterns

bool Rbm_ConvertGguf(const uint8_t* gguf, size_t size, std::vector<uint8_t>* rbmOut, std::string* err) {
    // (1) Parse the GGUF file.
    GgufFile g;
    if (!Gguf_Parse(gguf, size, &g, err)) return false;

    // (2) Architecture: look up "general.architecture" string kv.
    uint32_t arch = kRbmArchUnspecified;
    const GgufKv* archKv = Gguf_FindKv(g, "general.architecture");
    if (archKv && archKv->type == 8) {
        if (archKv->s == "qwen3" || archKv->s == "qwen2" || archKv->s == "llama" || archKv->s == "granite")
            arch = kRbmArchPlainGqa;
    }

    // (3) Meta: iterate kv entries in file order, skip arrays other than the tokenizer ones, skip keys > kRbmMaxName,
    // stop at kRbmMaxMeta.
    RbmBuild build;
    build.arch = arch;
    for (const GgufKv& kv : g.kv) {
        if (build.meta.size() >= kRbmMaxMeta) break;
        if (kv.key.size() > kRbmMaxName) continue;

        if (kv.isArray) {
            // The tokenizer arrays are carried as meta strings; every other array is still skipped.
            if (kv.key == "tokenizer.ggml.tokens" || kv.key == "tokenizer.ggml.merges") {
                if (kv.strs.size() != kv.arrCount) continue;
                const std::string blob = Tok_PackStrings(kv.strs);
                if (blob.size() > kRbmMaxString) continue;
                RbmMeta m;
                m.key = kv.key;
                m.kind = kRbmMetaString;
                m.s = blob;
                build.meta.push_back(std::move(m));
            } else if (kv.key == "tokenizer.ggml.token_type") {
                if (kv.ints.size() != kv.arrCount) continue;
                RbmMeta m;
                m.key = kv.key;
                m.kind = kRbmMetaString;
                m.s.reserve(kv.ints.size());
                for (const int64_t v : kv.ints) m.s.push_back(static_cast<char>(v >= 0 && v <= 255 ? (uint8_t)v : 1));
                build.meta.push_back(std::move(m));
            } else if (kv.key.size() >= 24 && kv.key.compare(kv.key.size() - 24, 24, ".attention.head_count_kv") == 0) {
                // head_count_kv is one value per layer; every layer must agree, so it becomes a single u64 meta.
                if (kv.ints.size() != kv.arrCount) continue;
                for (const int64_t v : kv.ints) {
                    if (v != kv.ints[0]) {
                        if (err) *err = kv.key + " differs between layers";
                        return false;
                    }
                }
                RbmMeta m;
                m.key = kv.key;
                m.kind = kRbmMetaU64;
                m.u = static_cast<uint64_t>(kv.ints[0]);
                build.meta.push_back(std::move(m));
            }
            continue;
        }

        RbmMeta m;
        m.key = kv.key;

        switch (kv.type) {
            case 8: {   // string
                if (kv.s.size() > kRbmMaxString) continue;
                m.kind = kRbmMetaString;
                m.s = kv.s;
                break;
            }
            case 0: case 2: case 4: case 7: case 10: {   // unsigned and bool -> u64
                m.kind = kRbmMetaU64;
                m.u = kv.u;
                break;
            }
            case 1: case 3: case 5: case 11: {   // signed: skip negatives
                if (kv.i < 0) continue;
                m.kind = kRbmMetaU64;
                m.u = static_cast<uint64_t>(kv.i);
                break;
            }
            case 6: case 12: {   // float -> f64 bit pattern
                m.kind = kRbmMetaF64;
                double d = kv.f;
                std::memcpy(&m.u, &d, sizeof(m.u));
                break;
            }
            default:
                continue;   // unknown type, skip
        }
        build.meta.push_back(std::move(m));
    }

    // (4) Tensors in file order.
    for (const GgufTensor& t : g.tensors) {
        if (!t.supported) {
            if (err) *err = "unsupported tensor type " + std::to_string(t.type) + ": " + t.name;
            return false;
        }
        if (t.name.empty() || t.name.size() > kRbmMaxName) {
            if (err) *err = "tensor name length invalid: " + t.name;
            return false;
        }

        // Re-check extent against size (parser already checked, but defensive).
        // Overflow-safe: avoid g.dataStart + t.offset + t.bytes wrapping by comparing each part.
        if (g.dataStart > size || t.offset > (size - g.dataStart) || t.bytes > (size - g.dataStart) - t.offset) {
            if (err) *err = "tensor outside file";
            return false;
        }

        RbmBuildTensor bt;
        bt.name = t.name;
        bt.quant = t.type;   // GGUF type id == RbmQuant numbering
        bt.nDims = t.nDims;
        for (uint32_t d = 0; d < t.nDims && d < 4; ++d)
            bt.dims[d] = t.dims[d];

        // Copy tensor data from the GGUF buffer.
        const uint8_t* src = gguf + g.dataStart + t.offset;
        bt.data.assign(src, src + t.bytes);
        build.tensors.push_back(std::move(bt));
    }

    // (5) Write the .rbm file.
    if (!Rbm_Write(build, rbmOut, err)) return false;
    return true;
}
