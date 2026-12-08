#include "llm/llm_convert.h"
#include "llm/llm_format.h"
#include "llm/llm_gguf.h"

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace {

void Usage() {
    std::fprintf(stderr, "usage: rbmconvert in.gguf out.rbm\n");
    std::fprintf(stderr, "       rbmconvert --synthetic [--seed N] out.rbm [--gguf out.gguf]\n");
}

bool ParseU64(const char* s, uint64_t* out) {
    char* end = nullptr;
    const unsigned long long v = std::strtoull(s, &end, 10);
    if (end == s || *end != '\0') return false;
    *out = static_cast<uint64_t>(v);
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    bool synthetic = false;
    uint64_t seed = 1;
    std::string inPath;
    std::string outPath;
    std::string ggufOutPath;

    for (int i = 1; i < argc; ++i) {
        const char* a = argv[i];
        if (std::strcmp(a, "--synthetic") == 0) {
            synthetic = true;
        } else if (std::strcmp(a, "--seed") == 0) {
            if (++i >= argc) {
                Usage();
                return 2;
            }
            if (!ParseU64(argv[i], &seed)) {
                Usage();
                return 2;
            }
        } else if (std::strcmp(a, "--gguf") == 0) {
            if (++i >= argc) {
                Usage();
                return 2;
            }
            ggufOutPath = argv[i];
        } else if (a[0] == '-') {
            Usage();
            return 2;
        } else if (inPath.empty()) {
            inPath = a;
        } else if (outPath.empty()) {
            outPath = a;
        } else {
            Usage();
            return 2;
        }
    }

    std::string err;
    if (synthetic) {
        if (outPath.empty()) outPath = inPath;   // the only positional is the output
        else {
            Usage();
            return 2;
        }
        if (outPath.empty()) {
            Usage();
            return 2;
        }
        std::vector<uint8_t> rbm;
        if (!Synth_Rbm(seed, &rbm, &err)) {
            std::fprintf(stderr, "rbmconvert: %s\n", err.c_str());
            return 1;
        }
        if (!Rbm_WriteFile(outPath.c_str(), rbm, &err)) {
            std::fprintf(stderr, "rbmconvert: %s\n", err.c_str());
            return 1;
        }
        std::printf("wrote %s: %zu tensors, %zu bytes\n", outPath.c_str(), static_cast<size_t>(20), rbm.size());

        if (!ggufOutPath.empty()) {
            const std::vector<uint8_t> gguf = Synth_Gguf(seed);
            if (!Rbm_WriteFile(ggufOutPath.c_str(), gguf, &err)) {
                std::fprintf(stderr, "rbmconvert: %s\n", err.c_str());
                return 1;
            }
        }
        return 0;
    }

    if (inPath.empty() || outPath.empty()) {
        Usage();
        return 2;
    }
    std::vector<uint8_t> gguf;
    if (!Rbm_ReadFile(inPath.c_str(), &gguf, &err)) {
        std::fprintf(stderr, "rbmconvert: %s\n", err.c_str());
        return 1;
    }
    std::vector<uint8_t> rbm;
    if (!Rbm_ConvertGguf(gguf.data(), gguf.size(), &rbm, &err)) {
        std::fprintf(stderr, "rbmconvert: %s\n", err.c_str());
        return 1;
    }
    if (!Rbm_WriteFile(outPath.c_str(), rbm, &err)) {
        std::fprintf(stderr, "rbmconvert: %s\n", err.c_str());
        return 1;
    }
    RbmFile parsed;
    if (!Rbm_Parse(rbm.data(), rbm.size(), false, &parsed, &err)) {
        std::fprintf(stderr, "rbmconvert: %s\n", err.c_str());
        return 1;
    }
    std::printf("wrote %s: %zu tensors, %zu bytes\n", outPath.c_str(), parsed.tensors.size(), rbm.size());
    return 0;
}
