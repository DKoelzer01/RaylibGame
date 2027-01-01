// PlayerPublicId (#3134): SHA-256 from a library the GameNetworkingSockets build already links (Windows: BCrypt,
// elsewhere: OpenSSL libcrypto). Without GNS there is no networking and no roster, so it returns "". Kept out of
// netproto.cpp, and without netproto.h: windows.h clashes with raylib.h.
#include <string>

#ifdef RAYLIBGAME_GNS
#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <bcrypt.h>
#else
#include <openssl/evp.h>
#endif

std::string PlayerPublicId(const std::string& uuid) {
    if (uuid.empty()) return "";
    std::string data = "raylibgame/public-id/v1:" + uuid;
    unsigned char digest[32]; // SHA-256
#ifdef _WIN32
    BCRYPT_ALG_HANDLE alg = nullptr;
    if (!BCRYPT_SUCCESS(BCryptOpenAlgorithmProvider(&alg, BCRYPT_SHA256_ALGORITHM, nullptr, 0))) return "";
    BCRYPT_HASH_HANDLE hash = nullptr;
    const bool ok = BCRYPT_SUCCESS(BCryptCreateHash(alg, &hash, nullptr, 0, nullptr, 0, 0)) &&
                    BCRYPT_SUCCESS(BCryptHashData(hash, reinterpret_cast<PUCHAR>(data.data()), static_cast<ULONG>(data.size()), 0)) &&
                    BCRYPT_SUCCESS(BCryptFinishHash(hash, digest, sizeof digest, 0));
    if (hash) BCryptDestroyHash(hash);
    BCryptCloseAlgorithmProvider(alg, 0);
    if (!ok) return "";
#else
    unsigned int len = 0;
    if (EVP_Digest(data.data(), data.size(), digest, &len, EVP_sha256(), nullptr) != 1 || len != sizeof digest) return "";
#endif
    static const char hex[] = "0123456789abcdef";
    std::string out;
    for (int i = 0; i < 16; ++i) { out.push_back(hex[digest[i] >> 4]); out.push_back(hex[digest[i] & 0xF]); } // 128 bits
    return out;
}
#else
std::string PlayerPublicId(const std::string&) { return ""; }
#endif
