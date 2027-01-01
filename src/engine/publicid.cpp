// PlayerPublicId, kept out of netproto.cpp so that file needs no crypto headers:
// windows.h clashes with raylib.h, and OpenSSL headers/link are not wanted here.
#include "dynlib.h"
#include <cstdint>
#include <cstring>
#include <string>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include <bcrypt.h>
#else
struct EvpMd;
struct EvpMdCtx;
#endif

std::string PlayerPublicId(const std::string& uuid) {
    if (uuid.empty()) return "";
    static const char kLabel[] = "raylibgame/public-id/v1:";
    uint8_t digest[32]; // SHA-256 output, 32 bytes
    size_t digestLen = 0;
#ifdef _WIN32
    BCRYPT_ALG_HANDLE alg = nullptr;
    if (BCryptOpenAlgorithmProvider(&alg, BCRYPT_SHA256_ALGORITHM, nullptr, 0) != 0) return "";
    ULONG hashLen = 0, cbLen = 0;
    if (BCryptGetProperty(alg, BCRYPT_HASH_LENGTH, (PUCHAR)&hashLen, sizeof hashLen, &cbLen, 0) != 0 || hashLen != sizeof digest) { BCryptCloseAlgorithmProvider(alg, 0); return ""; }
    BCRYPT_HASH_HANDLE hash = nullptr;
    if (BCryptCreateHash(alg, &hash, nullptr, 0, nullptr, 0, 0) != 0) { BCryptCloseAlgorithmProvider(alg, 0); return ""; }
    // BCryptHash takes the data in one call; hash label then uuid via BCryptHash on a combined buffer is not possible, so hash label+uuid concatenated.
    std::string data(kLabel, sizeof(kLabel) - 1); data += uuid;
    if (BCryptHash(hash, (PUCHAR)data.data(), (ULONG)data.size(), digest, (ULONG)sizeof digest, 0) != 0) { BCryptDestroyHash(hash); BCryptCloseAlgorithmProvider(alg, 0); return ""; }
    BCryptDestroyHash(hash); BCryptCloseAlgorithmProvider(alg, 0);
    digestLen = sizeof digest;
#else
    // Load libcrypto at run time (no link-time OpenSSL): cache the library and
    // pointers once, never close it, and give up ("") if any symbol is missing.
    struct Crypto {
        bool ok = false;
        EvpMdCtx* (*mdCtxNew)(void) = nullptr;
        void (*mdCtxFree)(EvpMdCtx*) = nullptr;
        const EvpMd* (*sha256)(void) = nullptr;
        int (*digestInitEx)(EvpMdCtx*, const EvpMd*, void*) = nullptr;
        int (*digestUpdate)(EvpMdCtx*, const void*, size_t) = nullptr;
        int (*digestFinalEx)(EvpMdCtx*, unsigned char*, unsigned int*) = nullptr;
    };
    static Crypto crypto;
    static bool resolved = false;
    if (!resolved) {
        resolved = true;
        void* lib = DynLib_Open("libcrypto.so.3");
        if (!lib) lib = DynLib_Open("libcrypto.so");
        if (lib) {
            crypto.mdCtxNew = (EvpMdCtx* (*)(void))DynLib_Symbol(lib, "EVP_MD_CTX_new");
            crypto.mdCtxFree = (void (*)(EvpMdCtx*))DynLib_Symbol(lib, "EVP_MD_CTX_free");
            crypto.sha256 = (const EvpMd* (*)(void))DynLib_Symbol(lib, "EVP_sha256");
            crypto.digestInitEx = (int (*)(EvpMdCtx*, const EvpMd*, void*))DynLib_Symbol(lib, "EVP_DigestInit_ex");
            crypto.digestUpdate = (int (*)(EvpMdCtx*, const void*, size_t))DynLib_Symbol(lib, "EVP_DigestUpdate");
            crypto.digestFinalEx = (int (*)(EvpMdCtx*, unsigned char*, unsigned int*))DynLib_Symbol(lib, "EVP_DigestFinal_ex");
            crypto.ok = crypto.mdCtxNew && crypto.mdCtxFree && crypto.sha256 && crypto.digestInitEx && crypto.digestUpdate && crypto.digestFinalEx;
        }
    }
    if (!crypto.ok) return "";
    EvpMdCtx* ctx = crypto.mdCtxNew();
    if (!ctx) return "";
    if (crypto.digestInitEx(ctx, crypto.sha256(), nullptr) != 1) { crypto.mdCtxFree(ctx); return ""; }
    if (crypto.digestUpdate(ctx, kLabel, sizeof(kLabel) - 1) != 1 || crypto.digestUpdate(ctx, uuid.data(), uuid.size()) != 1) { crypto.mdCtxFree(ctx); return ""; }
    unsigned int len = 0;
    if (crypto.digestFinalEx(ctx, digest, &len) != 1 || len != sizeof digest) { crypto.mdCtxFree(ctx); return ""; }
    crypto.mdCtxFree(ctx);
    digestLen = len;
#endif
    static const char hex[] = "0123456789abcdef";
    std::string out;
    out.reserve(32);
    for (size_t i = 0; i < 16; ++i) { out.push_back(hex[digest[i] >> 4]); out.push_back(hex[digest[i] & 0xF]); }
    (void)digestLen;
    return out;
}
