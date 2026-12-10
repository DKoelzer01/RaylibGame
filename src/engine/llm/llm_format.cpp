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

// The reader cap in bytes: a size at or below it fits in memory (the cap is checked before any allocation).
bool Rbm_FileSizeOk(uint64_t size) { return size <= kRbmMaxFileBytes; }

// Whole file into memory (never memory-mapped: a page fault cannot be caught under MinGW). The FILE is closed on
// every path; the size cap is checked before any allocation.
bool Rbm_ReadFile(const char* path, std::vector<uint8_t>* out, std::string* err) {
    FILE* fp = std::fopen(path, "rb");
    if (!fp) {
        if (err) *err = std::string("cannot open: ") + path;
        return false;
    }
#ifdef _WIN32
    // 64-bit offsets: long is 32 bits on Windows, so fseek/ftell would fail on a file over 2 GiB.
    if (_fseeki64(fp, 0, SEEK_END) != 0) {
        std::fclose(fp);
        if (err) *err = std::string("cannot open: ") + path;
        return false;
    }
    const int64_t size = _ftelli64(fp);
    if (_fseeki64(fp, 0, SEEK_SET) != 0 || size < 0 || !Rbm_FileSizeOk(static_cast<uint64_t>(size))) {
#else
    if (fseeko(fp, 0, SEEK_END) != 0) {
        std::fclose(fp);
        if (err) *err = std::string("cannot open: ") + path;
        return false;
    }
    const int64_t size = static_cast<int64_t>(ftello(fp));
    if (fseeko(fp, 0, SEEK_SET) != 0 || size < 0 || !Rbm_FileSizeOk(static_cast<uint64_t>(size))) {
#endif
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
static bool ParseImpl(const uint8_t* buf, size_t size, bool verifyData, RbmFile* out, std::string* err) {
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

// The public entry point: parse into a local RbmFile and only hand it over on success, so *out is empty on every
// failure path (a failure after the meta or tensor table was pushed would otherwise leave them filled).
bool Rbm_Parse(const uint8_t* buf, size_t size, bool verifyData, RbmFile* out, std::string* err) {
    if (!out) {
        if (err) *err = "no output";
        return false;
    }
    RbmFile tmp;
    if (!ParseImpl(buf, size, verifyData, &tmp, err)) {
        *out = RbmFile();
        return false;
    }
    *out = std::move(tmp);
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
        if (expectedOffset != out->size() - dataOffset) out->resize(static_cast<size_t>(dataOffset + expectedOffset), 0);
        out->insert(out->end(), t.data.begin(), t.data.end());
    }
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <cstring>   // memcpy for f64 bit pattern

// Build a small model with three tensors of different types for round-trip testing.
static RbmBuild MakeBuild() {
    RbmBuild b;
    b.arch = kRbmArchPlainGqa;

    // Meta: n_layer (u64), name (string), eps (f64 bit pattern).
    RbmMeta m1; m1.key = "n_layer"; m1.kind = kRbmMetaU64; m1.u = 2;
    b.meta.push_back(m1);
    RbmMeta m2; m2.key = "name"; m2.kind = kRbmMetaString; m2.s = "tiny";
    b.meta.push_back(m2);
    RbmMeta m3; m3.key = "eps"; m3.kind = kRbmMetaF64;
    double eps = 1e-5;
    std::memcpy(&m3.u, &eps, sizeof(m3.u));
    b.meta.push_back(m3);

    // Tensor "a": 12 f32 values (48 bytes).
    RbmBuildTensor t1;
    t1.name = "a"; t1.quant = kRbmF32; t1.nDims = 1; t1.dims[0] = 12; t1.dims[1] = t1.dims[2] = t1.dims[3] = 1;
    t1.data.resize(48);
    for (size_t i = 0; i < 48; ++i) t1.data[i] = static_cast<uint8_t>(i * 7);
    b.tensors.push_back(t1);

    // Tensor "b": 32×2 Q8_0 blocks (68 bytes).
    RbmBuildTensor t2;
    t2.name = "b"; t2.quant = kRbmQ8_0; t2.nDims = 2; t2.dims[0] = 32; t2.dims[1] = 2; t2.dims[2] = t2.dims[3] = 1;
    t2.data.resize(68);
    for (size_t i = 0; i < 68; ++i) t2.data[i] = static_cast<uint8_t>(i * 3 + 1);
    b.tensors.push_back(t2);

    // Tensor "c": 5 f16 values (10 bytes).
    RbmBuildTensor t3;
    t3.name = "c"; t3.quant = kRbmF16; t3.nDims = 1; t3.dims[0] = 5; t3.dims[1] = t3.dims[2] = t3.dims[3] = 1;
    t3.data.resize(10);
    for (size_t i = 0; i < 10; ++i) t3.data[i] = static_cast<uint8_t>(i + 9);
    b.tensors.push_back(t3);

    return b;
}

// Write the build to a byte vector, asserting success.
static std::vector<uint8_t> MakeFile() {
    std::vector<uint8_t> out;
    std::string err;
    RbmBuild build = MakeBuild();
    EXPECT_TRUE(Rbm_Write(build, &out, &err)) << err;
    return out;
}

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

TEST(RbmFormat, FileSizeOk) {
    EXPECT_TRUE(Rbm_FileSizeOk(3ull << 30));            // 3 GiB: within the 8 GiB cap
    EXPECT_FALSE(Rbm_FileSizeOk(9ull << 30));           // 9 GiB: over the cap
    EXPECT_TRUE(Rbm_FileSizeOk(kRbmMaxFileBytes));      // exactly the cap
    EXPECT_FALSE(Rbm_FileSizeOk(kRbmMaxFileBytes + 1)); // one byte over the cap
}

TEST(RbmFormat, ParseFailureLeavesOutEmpty) {
    std::vector<uint8_t> file = MakeFile();
    file.back() = static_cast<uint8_t>(file.back() ^ 0xFF);   // flip the last byte: the tensor checksum fails

    // A pre-filled out must come back empty: a failure after the meta and tensor table were pushed would
    // otherwise leave them filled.
    RbmFile parsed;
    RbmMeta dummyMeta; dummyMeta.key = "dummy"; dummyMeta.kind = kRbmMetaU64; dummyMeta.u = 1;
    parsed.meta.push_back(dummyMeta);
    RbmTensor dummyTensor; dummyTensor.name = "dummy";
    parsed.tensors.push_back(dummyTensor);

    std::string err;
    EXPECT_FALSE(Rbm_Parse(file.data(), file.size(), true, &parsed, &err)) << err;
    EXPECT_TRUE(parsed.meta.empty());
    EXPECT_TRUE(parsed.tensors.empty());
    EXPECT_EQ(parsed.buf, nullptr);
}

TEST(RbmFormat, RoundTrip) {
    RbmBuild build = MakeBuild();
    
    // Verify tensor sizes are correct before writing.
    uint64_t bytes = 0;
    EXPECT_TRUE(Rbm_TensorBytes(build.tensors[0].quant, build.tensors[0].dims, build.tensors[0].nDims, &bytes));
    EXPECT_EQ(bytes, 48u);
    EXPECT_TRUE(Rbm_TensorBytes(build.tensors[1].quant, build.tensors[1].dims, build.tensors[1].nDims, &bytes));
    EXPECT_EQ(bytes, 68u);
    EXPECT_TRUE(Rbm_TensorBytes(build.tensors[2].quant, build.tensors[2].dims, build.tensors[2].nDims, &bytes));
    EXPECT_EQ(bytes, 10u);
    
    // Write the file.
    std::vector<uint8_t> file;
    std::string err;
    ASSERT_TRUE(Rbm_Write(build, &file, &err)) << err;
    RbmFile parsed;
    ASSERT_TRUE(Rbm_Parse(file.data(), file.size(), true, &parsed, &err)) << err;

    // Architecture and meta.
    EXPECT_EQ(parsed.arch, kRbmArchPlainGqa);
    ASSERT_EQ(parsed.meta.size(), 3u);
    EXPECT_EQ(parsed.meta[0].key, "n_layer");
    EXPECT_EQ(parsed.meta[0].kind, kRbmMetaU64);
    EXPECT_EQ(parsed.meta[0].u, 2u);
    EXPECT_EQ(parsed.meta[1].key, "name");
    EXPECT_EQ(parsed.meta[1].kind, kRbmMetaString);
    EXPECT_EQ(parsed.meta[1].s, "tiny");
    EXPECT_EQ(parsed.meta[2].key, "eps");
    EXPECT_EQ(parsed.meta[2].kind, kRbmMetaF64);

    // Tensors.
    ASSERT_EQ(parsed.tensors.size(), 3u);
    EXPECT_EQ(parsed.tensors[0].name, "a");
    EXPECT_EQ(parsed.tensors[0].quant, kRbmF32);
    EXPECT_EQ(parsed.tensors[0].nDims, 1u);
    EXPECT_EQ(parsed.tensors[0].dims[0], 12u);
    EXPECT_EQ(parsed.tensors[0].bytes, 48u);
    EXPECT_EQ(parsed.tensors[1].name, "b");
    EXPECT_EQ(parsed.tensors[1].quant, kRbmQ8_0);
    EXPECT_EQ(parsed.tensors[1].nDims, 2u);
    EXPECT_EQ(parsed.tensors[1].dims[0], 32u);
    EXPECT_EQ(parsed.tensors[1].dims[1], 2u);
    EXPECT_EQ(parsed.tensors[1].bytes, 68u);
    EXPECT_EQ(parsed.tensors[2].name, "c");
    EXPECT_EQ(parsed.tensors[2].quant, kRbmF16);
    EXPECT_EQ(parsed.tensors[2].nDims, 1u);
    EXPECT_EQ(parsed.tensors[2].dims[0], 5u);
    EXPECT_EQ(parsed.tensors[2].bytes, 10u);

    // Tensor data bytes.
    EXPECT_EQ(std::memcmp(Rbm_TensorData(parsed, parsed.tensors[0]), build.tensors[0].data.data(), 48), 0);
    EXPECT_EQ(std::memcmp(Rbm_TensorData(parsed, parsed.tensors[1]), build.tensors[1].data.data(), 68), 0);
    EXPECT_EQ(std::memcmp(Rbm_TensorData(parsed, parsed.tensors[2]), build.tensors[2].data.data(), 10), 0);

    // Alignment: every tensor offset and dataOffset must be a multiple of 64.
    EXPECT_EQ(parsed.tensors[0].offset % 64, 0u);
    EXPECT_EQ(parsed.tensors[1].offset % 64, 0u);
    EXPECT_EQ(parsed.tensors[2].offset % 64, 0u);
    EXPECT_EQ(parsed.dataOffset % 64, 0u);

    // Find by name.
    EXPECT_NE(Rbm_Find(parsed, "b"), nullptr);
    EXPECT_EQ(Rbm_Find(parsed, "zz"), nullptr);

    // Determinism: two writes produce identical bytes.
    std::vector<uint8_t> file2 = MakeFile();
    EXPECT_EQ(file, file2);
}

TEST(RbmFormat, WriteRejectsWrongSize) {
    // A tensor with the wrong data size must fail.
    RbmBuild bad = MakeBuild();
    bad.tensors[0].data.resize(47);   // should be 48
    std::vector<uint8_t> out;
    std::string err;
    EXPECT_FALSE(Rbm_Write(bad, &out, &err));
    EXPECT_FALSE(err.empty());

    // A duplicate tensor name must fail.
    RbmBuild dup = MakeBuild();
    RbmBuildTensor t = dup.tensors[1];   // copy "b"
    t.name = "a";                        // same name as tensor[0]
    dup.tensors.push_back(t);
    out.clear();
    err.clear();
    EXPECT_FALSE(Rbm_Write(dup, &out, &err));
    EXPECT_FALSE(err.empty());
}

TEST(RbmFormat, CorruptTensorByte) {
    std::vector<uint8_t> file = MakeFile();
    file.back() = static_cast<uint8_t>(file.back() ^ 0xFF);   // flip the last byte

    // verifyData true: must fail with a checksum error.
    RbmFile parsed;
    std::string err;
    EXPECT_FALSE(Rbm_Parse(file.data(), file.size(), true, &parsed, &err));
    EXPECT_TRUE(err.find("checksum") != std::string::npos) << err;

    // verifyData false: must succeed (the header/table checksums are still valid).
    parsed = RbmFile{};
    err.clear();
    EXPECT_TRUE(Rbm_Parse(file.data(), file.size(), false, &parsed, &err)) << err;
}

TEST(RbmFormat, BadMagic) {
    std::vector<uint8_t> file = MakeFile();
    file[0] = static_cast<uint8_t>(file[0] ^ 0xFF);

    RbmFile parsed;
    std::string err;
    EXPECT_FALSE(Rbm_Parse(file.data(), file.size(), true, &parsed, &err));
    EXPECT_TRUE(err.find("magic") != std::string::npos) << err;
}

// Write value little-endian at off, then recompute the u64 header checksum at offset 56 over bytes 0..55 so the
// header checksum is valid and only the field under test is wrong.
static void PatchHeader(std::vector<uint8_t>& f, size_t off, uint64_t value, int nbytes) {
    for (int i = 0; i < nbytes; ++i) {
        f[off + i] = static_cast<uint8_t>((value >> (8 * i)) & 0xFF);
    }
    // Recompute header checksum over bytes 0..55.
    uint64_t cksum = Rbm_Fnv1a64(f.data(), 56);
    for (int i = 0; i < 8; ++i) {
        f[56 + i] = static_cast<uint8_t>((cksum >> (8 * i)) & 0xFF);
    }
}

TEST(RbmFormat, TruncatedEveryPrefix) {
    std::vector<uint8_t> file = MakeFile();
    // Every prefix of length 0..size-1 must fail with a non-empty error string and must not crash.
    for (size_t len = 0; len < file.size(); ++len) {
        RbmFile parsed;
        std::string err;
        EXPECT_FALSE(Rbm_Parse(file.data(), len, true, &parsed, &err))
            << "prefix len=" << len;
        EXPECT_FALSE(err.empty()) << "prefix len=" << len;
    }
}

TEST(RbmFormat, HugeCounts) {
    // nTensors = 0xFFFFFFFF (off 16, 4 bytes)
    {
        std::vector<uint8_t> f = MakeFile();
        PatchHeader(f, 16, 0xFFFFFFFF, 4);
        RbmFile parsed;
        std::string err;
        EXPECT_FALSE(Rbm_Parse(f.data(), f.size(), true, &parsed, &err));
        EXPECT_FALSE(err.empty());
    }
    // nMeta = 0xFFFFFFFF (off 20, 4 bytes)
    {
        std::vector<uint8_t> f = MakeFile();
        PatchHeader(f, 20, 0xFFFFFFFF, 4);
        RbmFile parsed;
        std::string err;
        EXPECT_FALSE(Rbm_Parse(f.data(), f.size(), true, &parsed, &err));
        EXPECT_FALSE(err.empty());
    }
    // tableOffset = 1ull<<63 (off 32, 8 bytes)
    {
        std::vector<uint8_t> f = MakeFile();
        PatchHeader(f, 32, 1ull << 63, 8);
        RbmFile parsed;
        std::string err;
        EXPECT_FALSE(Rbm_Parse(f.data(), f.size(), true, &parsed, &err));
        EXPECT_FALSE(err.empty());
    }
    // dataOffset = 0xFFFFFFFFFFFFFFC0 (off 40, 8 bytes)
    {
        std::vector<uint8_t> f = MakeFile();
        PatchHeader(f, 40, 0xFFFFFFFFFFFFFFC0ull, 8);
        RbmFile parsed;
        std::string err;
        EXPECT_FALSE(Rbm_Parse(f.data(), f.size(), true, &parsed, &err));
        EXPECT_FALSE(err.empty());
    }
}

TEST(RbmFormat, FuzzCorpus) {
    std::vector<uint8_t> base = MakeFile();
    for (int seed = 1; seed <= 3000; ++seed) {
        // xorshift64 PRNG
        uint64_t x = static_cast<uint64_t>(seed) * 0x9E3779B97F4A7C15ull;
        auto nextRand = [&x]() -> uint64_t {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            return x;
        };

        std::vector<uint8_t> f = base;
        // Change 1-4 random bytes at random positions to random values.
        const int nChanges = static_cast<int>((nextRand() % 4) + 1);
        for (int i = 0; i < nChanges; ++i) {
            if (f.empty()) break;
            size_t pos = static_cast<size_t>(nextRand()) % f.size();
            f[pos] = static_cast<uint8_t>(nextRand() & 0xFF);
        }

        // Every 7th seed: truncate or append.
        if (seed % 7 == 0) {
            if ((nextRand() & 1) && !f.empty()) {
                // Truncate to a random length.
                size_t newLen = static_cast<size_t>(nextRand()) % (f.size() + 1);
                f.resize(newLen);
            } else {
                // Append 1-64 random bytes.
                int nAppend = static_cast<int>((nextRand() % 64) + 1);
                for (int i = 0; i < nAppend; ++i) {
                    f.push_back(static_cast<uint8_t>(nextRand() & 0xFF));
                }
            }
        }

        // Only check it doesn't crash or hang; ignore the result.
        RbmFile parsed;
        std::string err;
        (void)Rbm_Parse(f.data(), f.size(), true, &parsed, &err);
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
