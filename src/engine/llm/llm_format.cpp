#include "llm/llm_format.h"

#include <cstdio>
#include <set>

// FNV-1a 64 (the offset basis default is the spec's): one xor + one prime multiply per byte, so the checksum of any
// section or tensor is deterministic on every host.
uint64_t Rbm_Fnv1a64(const uint8_t* p, size_t n, uint64_t seed) {
    if (!p || n == 0) return seed;
    uint64_t h = seed;
    for (size_t i = 0; i < n; ++i) {
        h ^= p[i];
        h *= 1099511628211ull;   // FNV-64 prime
    }
    return h;
}

bool Rbm_QuantInfo(uint32_t quant, uint32_t* blockElems, uint32_t* blockBytes) {
    uint32_t elems, bytes;
    switch (quant) {
        case kRbmF32:  elems = 1;   bytes = 4;   break;
        case kRbmF16:  elems = 1;   bytes = 2;   break;
        case kRbmQ8_0: elems = 32;  bytes = 34;  break;   // ggml block: 32 x i8 + f16 scale
        case kRbmQ4_K: elems = 256; bytes = 144; break;   // ggml K-block
        case kRbmQ6_K: elems = 256; bytes = 210; break;   // ggml K-block
        default: return false;   // unknown type: outputs untouched
    }
    *blockElems = elems;
    *blockBytes = bytes;
    return true;
}

bool Rbm_TensorBytes(uint32_t quant, const uint64_t* dims, uint32_t nDims, uint64_t* bytes) {
    if (nDims == 0 || nDims > kRbmMaxDims) return false;
    uint32_t blockElems, blockBytes;
    if (!Rbm_QuantInfo(quant, &blockElems, &blockBytes)) return false;
    if (dims[0] == 0 || dims[0] % blockElems != 0) return false;   // rows are whole quant blocks
    uint64_t total = (dims[0] / blockElems) * static_cast<uint64_t>(blockBytes);
    for (uint32_t d = 1; d < nDims; ++d) {
        if (dims[d] == 0) return false;
        if (total != 0 && dims[d] > UINT64_MAX / total) return false;   // would overflow: checked before multiplying
        total *= dims[d];
    }
    *bytes = total;
    return true;
}

const RbmTensor* Rbm_Find(const RbmFile& f, const std::string& name) {
    for (const RbmTensor& t : f.tensors)
        if (t.name == name) return &t;
    return nullptr;
}

const uint8_t* Rbm_TensorData(const RbmFile& f, const RbmTensor& t) {
    return f.buf + f.dataOffset + t.offset;
}

// Whole file into memory (never memory-mapped: a page fault cannot be caught under MinGW). The FILE is closed on
// every path; the size cap is checked before any allocation.
bool Rbm_ReadFile(const char* path, std::vector<uint8_t>* out, std::string* err) {
    FILE* fp = std::fopen(path, "rb");
    if (!fp) {
        if (err) *err = std::string("cannot open: ") + path;
        return false;
    }
    if (std::fseek(fp, 0, SEEK_END) != 0) {
        std::fclose(fp);
        if (err) *err = std::string("cannot open: ") + path;
        return false;
    }
    const long size = std::ftell(fp);
    if (std::fseek(fp, 0, SEEK_SET) != 0 || size < 0 || static_cast<uint64_t>(size) > kRbmMaxFileBytes) {
        std::fclose(fp);
        if (err) *err = "file too large";
        return false;
    }
    if (out) {
        out->resize(static_cast<size_t>(size));
        const size_t got = std::fread(out->data(), 1, out->size(), fp);
        std::fclose(fp);
        if (got != out->size()) {
            if (err) *err = "short read";
            out->clear();
            return false;
        }
    } else {
        std::fclose(fp);
    }
    return true;
}

bool Rbm_WriteFile(const char* path, const std::vector<uint8_t>& data, std::string* err) {
    FILE* fp = std::fopen(path, "wb");
    if (!fp) {
        if (err) *err = std::string("cannot open: ") + path;
        return false;
    }
    const size_t got = data.empty() ? 0 : std::fwrite(data.data(), 1, data.size(), fp);
    const bool written = got == data.size();
    if (std::fclose(fp) != 0) {
        if (err) *err = std::string("cannot write: ") + path;
        return false;
    }
    if (!written) {
        if (err) *err = std::string("short write: ") + path;
        return false;
    }
    return true;
}

// Bounded reader over one section: every integer is little-endian, read byte by byte (never by casting a pointer, so
// the file is identical on every host). Each read fails when fewer bytes remain than asked; the count check compares
// end - pos (never pos + n, which could wrap).
namespace {
struct Cur {
    const uint8_t* p; size_t pos, end;
    bool u32(uint32_t* v) {
        if (end - pos < 4) return false;
        uint32_t x = 0;
        for (int i = 0; i < 4; ++i) x |= static_cast<uint32_t>(p[pos++]) << (8 * i);
        *v = x;
        return true;
    }
    bool u64(uint64_t* v) {
        if (end - pos < 8) return false;
        uint64_t x = 0;
        for (int i = 0; i < 8; ++i) x |= static_cast<uint64_t>(p[pos++]) << (8 * i);
        *v = x;
        return true;
    }
    bool str(uint32_t len, std::string* v) {   // len is checked by the caller against its cap, so the copy is bounded
        if (end - pos < len) return false;
        v->assign(reinterpret_cast<const char*>(p + pos), len);
        pos += len;
        return true;
    }
};
}   // namespace

// Parse + validate a whole .rbm buffer (see the header for the layout). Never crashes and never allocates from an
// unchecked count: every read goes through Cur, and the entry counts are capped before any vector is sized. On failure
// *err holds a short message and *out is left empty. verifyData also re-checks every tensor's checksum over its bytes.
bool Rbm_Parse(const uint8_t* buf, size_t size, bool verifyData, RbmFile* out, std::string* err) {
    if (out) { out->meta.clear(); out->tensors.clear(); }   // empty on every failure path
    if (!buf) {
        if (err) *err = "no data";
        return false;
    }
    if (size < kRbmHeaderBytes) {
        if (err) *err = "truncated header";
        return false;
    }
    if (size > kRbmMaxFileBytes) {
        if (err) *err = "file too large";
        return false;
    }
    if (buf[0] != 'R' || buf[1] != 'B' || buf[2] != 'M' || buf[3] != '1') {
        if (err) *err = "bad magic";
        return false;
    }
    Cur h{ buf, 4, kRbmHeaderBytes };   // the header alone, after the 4 magic bytes (checked above)
    uint32_t version = 0, arch = 0, flags = 0, nTensors = 0, nMeta = 0;
    uint64_t metaOffset = 0, tableOffset = 0, dataOffset = 0, fileSize = 0, checksum = 0;
    if (!h.u32(&version) || !h.u32(&arch) || !h.u32(&flags) || !h.u32(&nTensors) || !h.u32(&nMeta) ||
        !h.u64(&metaOffset) || !h.u64(&tableOffset) || !h.u64(&dataOffset) || !h.u64(&fileSize) || !h.u64(&checksum)) {
        if (err) *err = "truncated header";
        return false;
    }
    if (checksum != Rbm_Fnv1a64(buf, 56)) {
        if (err) *err = "header checksum";
        return false;
    }
    if (version != kRbmVersion) {
        if (err) *err = "unsupported version";
        return false;
    }
    if (flags != 0) {
        if (err) *err = "bad flags";
        return false;
    }
    if (nTensors > kRbmMaxTensors || nMeta > kRbmMaxMeta) {
        if (err) *err = "count too large";
        return false;
    }
    if (fileSize != static_cast<uint64_t>(size)) {
        if (err) *err = "size mismatch";
        return false;
    }
    // Ordered offsets, all inside the file: the sections may not overlap and the data section may hold no tensors at all.
    if (metaOffset < kRbmHeaderBytes || metaOffset > tableOffset || tableOffset > dataOffset || dataOffset > size) {
        if (err) *err = "bad offsets";
        return false;
    }
    if (dataOffset % kRbmAlign != 0) {
        if (err) *err = "misaligned data";
        return false;
    }

    // Meta section: nMeta entries, then the checksum of the section bytes before it.
    Cur m{ buf, static_cast<size_t>(metaOffset), static_cast<size_t>(tableOffset) };
    for (uint32_t i = 0; i < nMeta; ++i) {
        RbmMeta e;
        uint32_t keyLen = 0, kind = 0;
        if (!m.u32(&keyLen) || keyLen == 0 || keyLen > kRbmMaxName || !m.str(keyLen, &e.key) ||
            !m.u32(&kind) || kind > 2) {
            if (err) *err = "meta section";
            return false;
        }
        uint64_t v = 0;
        if (kind == kRbmMetaU64 || kind == kRbmMetaF64) {
            if (!m.u64(&v)) {
                if (err) *err = "meta section";
                return false;
            }
            e.u = v;
        } else {
            uint32_t len = 0;
            if (!m.u32(&len) || len > kRbmMaxString || !m.str(len, &e.s)) {
                if (err) *err = "meta section";
                return false;
            }
        }
        e.kind = kind;
        out->meta.push_back(std::move(e));   // nMeta <= kRbmMaxMeta: a bounded allocation
    }
    const size_t metaEnd = m.pos;
    uint64_t metaSum = 0;
    if (!m.u64(&metaSum) || metaSum != Rbm_Fnv1a64(buf + metaOffset, metaEnd - metaOffset) || m.pos != m.end) {
        if (err) *err = "meta section";
        return false;
    }

    // Tensor table: nTensors entries, then the checksum of the table bytes before it.
    Cur t{ buf, static_cast<size_t>(tableOffset), static_cast<size_t>(dataOffset) };
    std::set<std::string> names;   // a duplicate name would make Rbm_Find ambiguous
    uint64_t prevEnd = 0;   // end of the previous tensor, relative to dataOffset: table order = data order, no overlap
    for (uint32_t i = 0; i < nTensors; ++i) {
        RbmTensor e;
        uint32_t nameLen = 0, nDims = 0;
        if (!t.u32(&nameLen) || nameLen == 0 || nameLen > kRbmMaxName || !t.str(nameLen, &e.name) ||
            !t.u32(&e.quant) || !t.u32(&nDims) || nDims == 0 || nDims > kRbmMaxDims) {
            if (err) *err = "tensor table";
            return false;
        }
        e.nDims = nDims;
        for (uint32_t d = 0; d < nDims; ++d) {
            if (!t.u64(&e.dims[d])) {
                if (err) *err = "tensor table";
                return false;
            }
        }
        if (!t.u64(&e.offset) || !t.u64(&e.bytes) || !t.u64(&e.checksum)) {
            if (err) *err = "tensor table";
            return false;
        }
        uint64_t want = 0;
        if (!Rbm_TensorBytes(e.quant, e.dims, nDims, &want) || want != e.bytes) {
            if (err) *err = "bad tensor shape";
            return false;
        }
        if (e.offset % kRbmAlign != 0) {
            if (err) *err = "tensor table";
            return false;
        }
        if (e.offset < prevEnd) {
            if (err) *err = "tensor table";
            return false;
        }
        // Both offsets are relative to dataOffset, so both must fit in size - dataOffset (subtraction cannot underflow).
        if (e.bytes > size - dataOffset || e.offset > (size - dataOffset) - e.bytes) {
            if (err) *err = "tensor table";
            return false;
        }
        prevEnd = e.offset + e.bytes;
        if (!names.insert(e.name).second) {
            if (err) *err = "tensor table";
            return false;
        }
        out->tensors.push_back(std::move(e));   // nTensors <= kRbmMaxTensors: a bounded allocation
    }
    const size_t tableEnd = t.pos;
    uint64_t tableSum = 0;
    if (!t.u64(&tableSum) || tableSum != Rbm_Fnv1a64(buf + tableOffset, tableEnd - tableOffset) || t.pos > t.end) {
        if (err) *err = "tensor table";
        return false;
    }

    if (verifyData) {
        for (const RbmTensor& e : out->tensors) {   // offsets are inside the file, so this read never leaves the buffer
            if (Rbm_Fnv1a64(buf + dataOffset + e.offset, static_cast<size_t>(e.bytes)) != e.checksum) {
                if (err) *err = "tensor checksum: " + e.name;
                return false;
            }
        }
    }

    out->version = version;
    out->arch = arch;
    out->dataOffset = dataOffset;
    out->buf = buf;
    out->size = size;
    return true;
}

// Serialize a .rbm file (see the header for the layout). Every integer is little-endian, written byte by byte (never
// by casting a pointer, so the file is identical on every host). Sections are built into temporary buffers first so a
// later validation failure cannot leave a partial *out. On success *out holds the whole file; on failure it is empty.
bool Rbm_Write(const RbmBuild& in, std::vector<uint8_t>* out, std::string* err) {
    if (out) out->clear();   // empty on every failure path

    // Little-endian writers, byte by byte.
    auto putU32 = [](std::vector<uint8_t>& dst, uint32_t v) {
        for (int i = 0; i < 4; ++i) dst.push_back(static_cast<uint8_t>((v >> (8 * i)) & 0xFF));
    };
    auto putU64 = [](std::vector<uint8_t>& dst, uint64_t v) {
        for (int i = 0; i < 8; ++i) dst.push_back(static_cast<uint8_t>((v >> (8 * i)) & 0xFF));
    };
    auto putBytes = [](std::vector<uint8_t>& dst, const void* p, size_t n) {
        const uint8_t* src = static_cast<const uint8_t*>(p);
        for (size_t i = 0; i < n; ++i) dst.push_back(src[i]);
    };
    auto alignUp = [](uint64_t n) { return ((n + kRbmAlign - 1) / kRbmAlign) * kRbmAlign; };

    // Input validation before any allocation.
    if (in.tensors.size() > kRbmMaxTensors || in.meta.size() > kRbmMaxMeta) {
        if (err) *err = "count too large";
        return false;
    }
    for (const RbmMeta& m : in.meta) {
        if (m.key.empty() || m.key.size() > kRbmMaxName) {
            if (err) *err = "meta key";
            return false;
        }
        if (m.kind > 2) {
            if (err) *err = "meta kind";
            return false;
        }
        if (m.kind == kRbmMetaString && m.s.size() > kRbmMaxString) {
            if (err) *err = "meta string";
            return false;
        }
    }
    std::set<std::string> names;   // a duplicate name would make Rbm_Find ambiguous
    for (const RbmBuildTensor& t : in.tensors) {
        if (t.name.empty() || t.name.size() > kRbmMaxName) {
            if (err) *err = "tensor name";
            return false;
        }
        if (t.nDims == 0 || t.nDims > kRbmMaxDims) {
            if (err) *err = "tensor dims";
            return false;
        }
        uint64_t want = 0;
        if (!Rbm_TensorBytes(t.quant, t.dims, t.nDims, &want) || t.data.size() != want) {
            if (err) *err = "tensor data size: " + t.name;
            return false;
        }
        if (!names.insert(t.name).second) {
            if (err) *err = "duplicate tensor name: " + t.name;
            return false;
        }
    }

    // Meta section: entries first, then the checksum over those entry bytes (not the header or another section).
    std::vector<uint8_t> metaEntries;
    for (const RbmMeta& m : in.meta) {
        putU32(metaEntries, static_cast<uint32_t>(m.key.size()));
        putBytes(metaEntries, m.key.data(), m.key.size());
        putU32(metaEntries, m.kind);
        if (m.kind == kRbmMetaString) {
            putU32(metaEntries, static_cast<uint32_t>(m.s.size()));
            putBytes(metaEntries, m.s.data(), m.s.size());
        } else {
            putU64(metaEntries, m.u);
        }
    }
    std::vector<uint8_t> metaSection = metaEntries;
    putU64(metaSection, Rbm_Fnv1a64(metaEntries.data(), metaEntries.size()));

    // Tensor table: entries, then the checksum over those entry bytes. Offsets are relative to the data section.
    std::vector<uint8_t> tableEntries;
    uint64_t dataOffset = 0;
    uint64_t prevEnd = 0;
    for (const RbmBuildTensor& t : in.tensors) {
        const uint64_t bytes = t.data.size();
        const uint64_t offset = prevEnd == 0 ? 0 : alignUp(prevEnd);
        putU32(tableEntries, static_cast<uint32_t>(t.name.size()));
        putBytes(tableEntries, t.name.data(), t.name.size());
        putU32(tableEntries, t.quant);
        putU32(tableEntries, t.nDims);
        for (uint32_t d = 0; d < t.nDims; ++d) putU64(tableEntries, t.dims[d]);
        putU64(tableEntries, offset);
        putU64(tableEntries, bytes);
        putU64(tableEntries, Rbm_Fnv1a64(t.data.data(), t.data.size()));
        prevEnd = offset + bytes;
    }
    std::vector<uint8_t> table = tableEntries;
    putU64(table, Rbm_Fnv1a64(tableEntries.data(), tableEntries.size()));

    // Section order and data placement. The data section starts after the table, rounded up to 64 bytes; the first
    // tensor is always at relative offset 0.
    const uint64_t metaOffset = kRbmHeaderBytes;
    const uint64_t tableOffset = metaOffset + metaSection.size();
    dataOffset = alignUp(tableOffset + table.size());
    const uint64_t fileSize = in.tensors.empty() ? dataOffset : dataOffset + prevEnd;

    // Header: the checksum covers bytes 0..55, before the checksum field is appended.
    std::vector<uint8_t> header;
    header.reserve(kRbmHeaderBytes);
    putBytes(header, "RBM1", 4);
    putU32(header, kRbmVersion);
    putU32(header, in.arch);
    putU32(header, 0);   // flags reserved
    putU32(header, static_cast<uint32_t>(in.tensors.size()));
    putU32(header, static_cast<uint32_t>(in.meta.size()));
    putU64(header, metaOffset);
    putU64(header, tableOffset);
    putU64(header, dataOffset);
    putU64(header, fileSize);
    const uint64_t headerChecksum = Rbm_Fnv1a64(header.data(), header.size());
    putU64(header, headerChecksum);

    out->insert(out->end(), header.begin(), header.end());
    out->insert(out->end(), metaSection.begin(), metaSection.end());
    out->insert(out->end(), table.begin(), table.end());
    if (dataOffset > out->size()) out->resize(static_cast<size_t>(dataOffset), 0);   // zero padding after the table
    for (size_t i = 0; i < in.tensors.size(); ++i) {
        const RbmBuildTensor& t = in.tensors[i];
        uint64_t expectedOffset = i == 0 ? 0 : alignUp(out->size() - dataOffset);
        if (expectedOffset != out->size() - dataOffset) out->resize(static_cast<size_t>(expectedOffset), 0);
        out->insert(out->end(), t.data.begin(), t.data.end());
    }
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(RbmFormat, Fnv1aKnown) {
    EXPECT_EQ(Rbm_Fnv1a64(nullptr, 0), 0xcbf29ce484222325ull);   // the offset basis: empty input
    const uint8_t a[] = { 'a' };
    EXPECT_EQ(Rbm_Fnv1a64(a, 1), 0xaf63dc4c8601ec8cull);
}

TEST(RbmFormat, TensorBytes) {
    uint64_t bytes = 0;
    const uint64_t d43[2] = { 4, 3 };
    EXPECT_TRUE(Rbm_TensorBytes(kRbmF32, d43, 2, &bytes));
    EXPECT_EQ(bytes, 48u);   // 4 x 3 x 4 bytes
    const uint64_t d642[2] = { 64, 2 };
    EXPECT_TRUE(Rbm_TensorBytes(kRbmQ8_0, d642, 2, &bytes));
    EXPECT_EQ(bytes, 136u);   // 2 blocks x 34 bytes x 2
    const uint64_t d2562[2] = { 256, 2 };
    EXPECT_TRUE(Rbm_TensorBytes(kRbmQ6_K, d2562, 2, &bytes));
    EXPECT_EQ(bytes, 420u);   // 1 block x 210 bytes x 2
    const uint64_t d512[1] = { 512 };
    EXPECT_TRUE(Rbm_TensorBytes(kRbmQ4_K, d512, 1, &bytes));
    EXPECT_EQ(bytes, 288u);   // 2 blocks x 144 bytes
    const uint64_t d33[1] = { 33 };
    EXPECT_FALSE(Rbm_TensorBytes(kRbmQ8_0, d33, 1, &bytes));   // row not a multiple of 32
    const uint64_t d0[1] = { 0 };
    EXPECT_FALSE(Rbm_TensorBytes(kRbmQ8_0, d0, 1, &bytes));   // zero dim
    EXPECT_FALSE(Rbm_TensorBytes(7, d512, 1, &bytes));        // unknown quant
    const uint64_t big[3] = { 32, 1ull << 62, 4 };
    EXPECT_FALSE(Rbm_TensorBytes(kRbmQ8_0, big, 3, &bytes));  // overflow
    const uint64_t d5[5] = { 32, 1, 1, 1, 1 };
    EXPECT_FALSE(Rbm_TensorBytes(kRbmQ8_0, d5, 5, &bytes));   // more than kRbmMaxDims
}

TEST(RbmFormat, ReadWriteFile) {
    const char path[] = "rbm_test_rw.bin";
    std::vector<uint8_t> data(100);
    for (size_t i = 0; i < data.size(); ++i) data[i] = static_cast<uint8_t>(i * 7 + 1);   // nonzero: a short read can't look equal
    std::string err;
    ASSERT_TRUE(Rbm_WriteFile(path, data, &err)) << err;
    std::vector<uint8_t> back;
    ASSERT_TRUE(Rbm_ReadFile(path, &back, &err)) << err;
    EXPECT_EQ(back, data);
    std::remove(path);
    EXPECT_FALSE(Rbm_ReadFile("rbm_test_missing.bin", &back, &err));
    EXPECT_FALSE(err.empty());
}
#endif // RAYLIBGAME_UNIT_TESTS
