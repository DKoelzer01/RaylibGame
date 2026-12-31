#ifndef COMPRESS_SAFE_H
#define COMPRESS_SAFE_H

// #5276 - raylib 5.5's CompressData sizes its output with sdefl_bound, which is too small for incompressible input of
// more than about 1 MB: the compressor cuts the input into 256 KiB blocks and stores a noisy one as five pieces of at
// most 65535 bytes, 25 bytes of headers a block, where the bound allows about 20. Use CompressSafe instead.

// The most `size` bytes can deflate to with sdefl: per 256 KiB block, five 5-byte stored headers plus the padding left by
// the block before (rounded up to 32), and 64 spare.
inline long long CompressBound(int size) {
    const long long blocks = size > 0 ? (size + 262143LL) / 262144 : 1;
    return size + blocks * 32 + 64;
}

// Drop-in for CompressData: the same raw DEFLATE bytes in a buffer large enough for them (at the default level, 8). Free
// with MemFree. Returns nullptr (compSize 0) for no data, a size whose bound does not fit an int, or a failed allocation.
unsigned char* CompressSafe(const unsigned char* data, int size, int* compSize, int level = 8);

#endif // COMPRESS_SAFE_H
