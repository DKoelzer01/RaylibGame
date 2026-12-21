#ifndef INFLATE_SAFE_H
#define INFLATE_SAFE_H
#include <raylib.h>
#include "utils/logger.h"
#include <atomic>
#include <vector>

// #3550 - raylib 5.5's DecompressData is unsafe on a damaged DEFLATE stream: one inflating to 0 bytes comes back as an
// already-freed pointer (*dataSize=0; MemFree'ing it double-frees) and the output is unbounded. InflateChecked caps the
// output at maxOut, rejects 0-byte and over-cap results, never frees the pointer raylib already freed, and logs the first
// rejection once.
inline int InflateChecked(const unsigned char* comp, int compSize, int maxOut, std::vector<unsigned char>& out) {
    out.clear();
    auto warnOnce = [] { static std::atomic<bool> w{ false }; bool e = false;
        if (w.compare_exchange_strong(e, true)) LOG_WARN("Inflate", "rejecting a damaged DEFLATE stream (#3550)\n"); };
    if (!comp || compSize <= 0 || maxOut <= 0) { warnOnce(); return -1; }
    int got = 0;
    unsigned char* d = DecompressData(comp, compSize, &got);
    if (!d || got <= 0) { warnOnce(); return -1; } // got == 0: raylib already freed d (#3550): never MemFree it
    if (got > maxOut) { MemFree(d); warnOnce(); return -1; }
    out.assign(d, d + got);
    MemFree(d);
    return got;
}

#endif // INFLATE_SAFE_H
