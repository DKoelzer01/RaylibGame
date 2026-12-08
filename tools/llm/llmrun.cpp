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
    std::fprintf(stderr, "usage: llmrun info file.rbm\n");
    std::fprintf(stderr, "       llmrun selftest\n");
    std::fprintf(stderr, "       llmrun fuzz [N]\n");
}

uint64_t Xorshift64(uint64_t* state) {
    uint64_t x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}

bool ParseSize(const char* s, size_t* out) {
    char* end = nullptr;
    const unsigned long long v = std::strtoull(s, &end, 10);
    if (end == s || *end != '\0') return false;
    *out = static_cast<size_t>(v);
    return true;
}

int Info(const std::string& path) {
    std::vector<uint8_t> data;
    std::string err;
    if (!Rbm_ReadFile(path.c_str(), &data, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    RbmFile f;
    if (!Rbm_Parse(data.data(), data.size(), true, &f, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    std::printf("version %u\n", f.version);
    std::printf("arch %u\n", f.arch);
    for (const RbmMeta& m : f.meta) {
        if (m.kind == kRbmMetaString) {
            std::printf("%s=%s\n", m.key.c_str(), m.s.c_str());
        } else if (m.kind == kRbmMetaF64) {
            double d = 0;
            std::memcpy(&d, &m.u, sizeof(d));
            std::printf("%s=%g\n", m.key.c_str(), d);
        } else {
            std::printf("%s=%llu\n", m.key.c_str(), static_cast<unsigned long long>(m.u));
        }
    }
    for (const RbmTensor& t : f.tensors) {
        std::printf("%s %u", t.name.c_str(), t.quant);
        for (uint32_t i = 0; i < t.nDims; ++i) std::printf(" %llu", static_cast<unsigned long long>(t.dims[i]));
        std::printf(" %llu\n", static_cast<unsigned long long>(t.bytes));
    }
    return 0;
}

int Selftest() {
    std::vector<uint8_t> data;
    std::string err;
    if (!Synth_Rbm(1, &data, &err)) {
        std::fprintf(stderr, "selftest FAILED: %s\n", err.c_str());
        return 1;
    }
    RbmFile f;
    if (!Rbm_Parse(data.data(), data.size(), true, &f, &err)) {
        std::fprintf(stderr, "selftest FAILED: %s\n", err.c_str());
        return 1;
    }
    if (f.tensors.size() != 20) {
        std::fprintf(stderr, "selftest FAILED: expected 20 tensors, got %zu\n", f.tensors.size());
        return 1;
    }
    std::printf("selftest ok\n");
    return 0;
}

int Fuzz(size_t n) {
    std::vector<uint8_t> base;
    std::string err;
    if (!Synth_Rbm(1, &base, &err)) {
        std::fprintf(stderr, "llmrun: %s\n", err.c_str());
        return 1;
    }
    if (base.empty()) {
        std::fprintf(stderr, "llmrun: synthetic model is empty\n");
        return 1;
    }

    uint64_t rng = 0x9E3779B97F4A7C15ull;
    size_t accepted = 0;
    size_t rejected = 0;
    for (size_t i = 0; i < n; ++i) {
        std::vector<uint8_t> buf = base;
        const uint32_t nMut = static_cast<uint32_t>(1 + (Xorshift64(&rng) % 4));
        for (uint32_t k = 0; k < nMut; ++k) {
            const size_t pos = static_cast<size_t>(Xorshift64(&rng) % buf.size());
            buf[pos] ^= static_cast<uint8_t>(1 + (Xorshift64(&rng) & 0xFF));
        }
        RbmFile f;
        if (Rbm_Parse(buf.data(), buf.size(), true, &f, &err)) {
            ++accepted;
        } else {
            ++rejected;
        }
    }
    std::printf("accepted %zu rejected %zu\n", accepted, rejected);
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        Usage();
        return 2;
    }
    const std::string cmd = argv[1];
    if (cmd == "info") {
        if (argc != 3) {
            Usage();
            return 2;
        }
        return Info(argv[2]);
    }
    if (cmd == "selftest") {
        if (argc != 2) {
            Usage();
            return 2;
        }
        return Selftest();
    }
    if (cmd == "fuzz") {
        size_t n = 2000;
        if (argc == 2) {
            return Fuzz(n);
        }
        if (argc != 3) {
            Usage();
            return 2;
        }
        if (!ParseSize(argv[2], &n)) {
            Usage();
            return 2;
        }
        return Fuzz(n);
    }
    Usage();
    return 2;
}
