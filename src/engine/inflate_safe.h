#ifndef INFLATE_SAFE_H
#define INFLATE_SAFE_H
#include <raylib.h>
#include "utils/logger.h"
#include <algorithm>
#include <atomic>
#include <cstddef>
#include <vector>

// stb_image's zlib decoder (public domain, nothings.org/stb, v2.30), already compiled into raylib (rtextures.c, for PNG).
// It checks both ends: no read past ibuffer + ilen, no write past obuffer + olen; -1 on a damaged stream.
extern "C" int stbi_zlib_decode_noheader_buffer(char* obuffer, int olen, const char* ibuffer, int ilen);

// The most one stream may inflate to: what raylib's DecompressData allowed, so no stored data is larger.
inline constexpr int kInflateMax = 64 << 20;

// The size fields of one stored piece, checked before anything is allocated from them. CompressData's output is at most
// its sdefl_bound(), which is under this.
inline bool PieceSizesSane(int rawLen, int compSize) {
    return rawLen >= 0 && rawLen <= kInflateMax && compSize >= 0 && compSize <= rawLen + rawLen / 8 + 1024;
}

// #3550 - raylib 5.5's DecompressData (sinfl) reads and writes out of bounds on a damaged DEFLATE stream, so it is not
// used on stored or received bytes. Inflates raw DEFLATE (CompressData's output) into at most maxOut bytes; returns the
// size, or -1 (out empty) for a damaged, empty or over-cap stream, and logs the first rejection once.
inline int InflateChecked(const unsigned char* comp, int compSize, int maxOut, std::vector<unsigned char>& out) {
    out.clear();
    auto warnOnce = [] { static std::atomic<bool> w{ false }; bool e = false;
        if (w.compare_exchange_strong(e, true)) LOG_WARN("Inflate", "rejecting a damaged DEFLATE stream (#3550)\n"); };
    if (!comp || compSize <= 0 || maxOut <= 0) { warnOnce(); return -1; }
    // DEFLATE expands at most 1032:1, so a short stream with a large claimed size allocates little.
    const int cap = (int)std::min<long long>(std::min(maxOut, kInflateMax), (long long)compSize * 1032);
    out.resize((size_t)cap);
    const int got = stbi_zlib_decode_noheader_buffer((char*)out.data(), cap, (const char*)comp, compSize);
    if (got <= 0) { out.clear(); warnOnce(); return -1; }
    out.resize((size_t)got);
    return got;
}

#endif // INFLATE_SAFE_H
