#include "llm/llm_gguf.h"

#include "llm/llm_format.h"   // Rbm_TensorBytes

#include <cstring>   // memcpy: f32/f64 bits -> double
#include <set>

// Helpers of this file only (one definition per file: no external linkage for Rd and Gguf_ScalarBytes).
namespace {

// Bounded reader over the whole buffer: every integer is little-endian, read byte by byte (never by casting a pointer,
// so the file is identical on every host). Each read fails when fewer bytes remain than asked; the count check
// compares size - pos (never pos + n, which could wrap).
struct Rd {
    const uint8_t* p; size_t pos, size;
    bool u8(uint8_t* v) {
        if (size - pos < 1) return false;
        *v = p[pos++];
        return true;
    }
    bool uN(uint32_t n, uint64_t* v) {   // n bytes little-endian: scalar values of 1, 2, 4 or 8 bytes
        if (size - pos < n) return false;
        uint64_t x = 0;
        for (uint32_t i = 0; i < n; ++i) x |= static_cast<uint64_t>(p[pos++]) << (8 * i);
        *v = x;
        return true;
    }
    bool u32(uint32_t* v) {
        if (size - pos < 4) return false;
        uint32_t x = 0;
        for (int i = 0; i < 4; ++i) x |= static_cast<uint32_t>(p[pos++]) << (8 * i);
        *v = x;
        return true;
    }
    bool u64(uint64_t* v) {
        if (size - pos < 8) return false;
        uint64_t x = 0;
        for (int i = 0; i < 8; ++i) x |= static_cast<uint64_t>(p[pos++]) << (8 * i);
        *v = x;
        return true;
    }
    bool skip(uint64_t n) {
        if (size - pos < n) return false;   // size_t and uint64_t are both 64-bit here: no narrowing
        pos += static_cast<size_t>(n);
        return true;
    }
    bool str(std::string* v) {   // u64 length capped at kGgufMaxString and at the bytes left, then the bytes
        uint64_t len = 0;
        if (!u64(&len) || len > kGgufMaxString || size - pos < len) return false;
        v->assign(reinterpret_cast<const char*>(p + pos), static_cast<size_t>(len));
        pos += static_cast<size_t>(len);
        return true;
    }
};

// Bytes of one scalar value type; 0 = not a scalar.
uint64_t Gguf_ScalarBytes(uint32_t t) {
    switch (t) {
        case 0: case 1: case 7: return 1;   // u8, i8, bool
        case 2: case 3:      return 2;      // u16, i16
        case 4: case 5: case 6: return 4;   // u32, i32, f32
        case 10: case 11: case 12: return 8; // u64, i64, f64
        default: return 0;                  // 8 string, 9 array: not fixed-size scalars
    }
}

}   // namespace

// Parse a whole GGUF v2/v3 buffer (see the header for the layout). Never crashes and never allocates from an
// unchecked count: every read goes through Rd, and the entry counts are capped before any vector is sized. On failure
// *err holds a short message; *out is written only while parsing succeeds (the caller resets it on failure).
static bool ParseImpl(const uint8_t* buf, size_t size, GgufFile* out, std::string* err, bool headerOnly) {
    if (!buf) {
        if (err) *err = "no data";
        return false;
    }
    Rd r{ buf, 0, size };
    if (size < 4 || buf[0] != 'G' || buf[1] != 'G' || buf[2] != 'U' || buf[3] != 'F') {
        if (err) *err = "bad magic";
        return false;
    }
    r.pos = 4;
    uint32_t version = 0;
    if (!r.u32(&version) || (version != 2 && version != 3)) {
        if (err) *err = "unsupported version";
        return false;
    }
    uint64_t tensorCount = 0, kvCount = 0;
    if (!r.u64(&tensorCount) || !r.u64(&kvCount) || tensorCount > kGgufMaxTensors || kvCount > kGgufMaxKv) {
        if (err) *err = "count too large";
        return false;
    }

    out->version = version;

    // Metadata: kvCount entries { str key, u32 type, value }. Scalars are decoded, arrays are only counted.
    for (uint64_t i = 0; i < kvCount; ++i) {
        GgufKv e;
        uint32_t type = 0;
        if (!r.str(&e.key) || !r.u32(&type) || type > 12) {
            if (err) *err = "metadata";
            return false;
        }
        e.type = type;
        if (type == 9) {   // array: u32 elemType, u64 count, then the contents (skipped, only counted)
            uint32_t elemType = 0;
            if (!r.u32(&elemType) || elemType > 12 || elemType == 9) {
                if (err) *err = "metadata";
                return false;
            }
            uint64_t count = 0;
            if (!r.u64(&count) || count > kGgufMaxArray) {
                if (err) *err = "metadata";
                return false;
            }
            e.isArray = true;
            e.arrType = elemType;
            e.arrCount = count;
            const bool tok = e.key.compare(0, 15, "tokenizer.ggml.") == 0;
            // The per-layer head_count_kv arrays (granite) ride as ints, like the tokenizer ones.
            const bool hckv = e.key.size() >= 24 && e.key.compare(e.key.size() - 24, 24, ".attention.head_count_kv") == 0;
            if (tok && count > kGgufMaxTokArray) {
                if (err) *err = "metadata";
                return false;
            }
            if (elemType == 8) {   // strings: read one by one, each bounded by Rd::str
                if (tok) e.strs.reserve(static_cast<size_t>(count < (size - r.pos) / 8 ? count : (size - r.pos) / 8));
                for (uint64_t k = 0; k < count; ++k) {
                    std::string s;
                    if (!r.str(&s)) {
                        if (err) *err = "metadata";
                        return false;
                    }
                    if (tok) e.strs.push_back(std::move(s));
                }
            } else {   // fixed-size elements: check the whole payload fits before skipping it
                const uint64_t elemBytes = Gguf_ScalarBytes(elemType);
                if (elemBytes == 0 || count > (size - r.pos) / elemBytes) {
                    if (err) *err = "metadata";
                    return false;
                }
                if ((tok || hckv) && (elemType == 0 || elemType == 1 || elemType == 2 || elemType == 3 ||
                            elemType == 4 || elemType == 5 || elemType == 10 || elemType == 11)) {
                    e.ints.reserve(static_cast<size_t>(count));
                    for (uint64_t k = 0; k < count; ++k) {
                        uint64_t bits = 0;
                        if (!r.uN(static_cast<uint32_t>(elemBytes), &bits)) {
                            if (err) *err = "metadata";
                            return false;
                        }
                        if (elemType == 1) e.ints.push_back(static_cast<int8_t>(static_cast<uint8_t>(bits)));
                        else if (elemType == 3) e.ints.push_back(static_cast<int16_t>(static_cast<uint16_t>(bits)));
                        else if (elemType == 5) e.ints.push_back(static_cast<int32_t>(static_cast<uint32_t>(bits)));
                        else if (elemType == 11) e.ints.push_back(static_cast<int64_t>(bits));
                        else e.ints.push_back(static_cast<int64_t>(bits));
                    }
                } else if (!r.skip(count * elemBytes)) {
                    if (err) *err = "metadata";
                    return false;
                }
            }
        } else if (type == 8) {   // string
            if (!r.str(&e.s)) {
                if (err) *err = "metadata";
                return false;
            }
        } else {   // scalars
            uint64_t bits = 0;
            const uint64_t n = Gguf_ScalarBytes(type);   // 1, 2, 4 or 8 bytes: 8 (string) and 9 (array) were handled above
            if (size - r.pos < n || !r.uN(static_cast<uint32_t>(n), &bits)) {
                if (err) *err = "metadata";
                return false;
            }
            switch (type) {
                case 0: case 2: case 4: case 7: case 10:   // unsigned and bool: value in .u
                    e.u = bits;
                    break;
                case 1: case 3: case 5: case 11:   // signed: sign-extended into .i, same bits into .u
                    if (type == 1) e.i = static_cast<int8_t>(static_cast<uint8_t>(bits));
                    else if (type == 3) e.i = static_cast<int16_t>(static_cast<uint16_t>(bits));
                    else if (type == 5) e.i = static_cast<int32_t>(static_cast<uint32_t>(bits));
                    else e.i = static_cast<int64_t>(bits);
                    e.u = bits;
                    break;
                default: {   // 6 f32, 12 f64: bits into .f by memcpy, never by casting a pointer
                    double f = 0;
                    if (type == 6) {   // f32: the 4 bits belong in a float; copying 4 bytes into the double would be wrong
                        float ff = 0;
                        const uint32_t b = static_cast<uint32_t>(bits);
                        std::memcpy(&ff, &b, 4);
                        f = ff;
                    } else {   // f64: the 8 bits are the double itself
                        std::memcpy(&f, &bits, sizeof(f));
                    }
                    e.f = f;
                    break;
                }
            }
        }
        out->kv.push_back(std::move(e));   // kvCount <= kGgufMaxKv: a bounded allocation
    }

    // Alignment: from the kv "general.alignment" when present (type 4, nonzero power of two), else 32.
    out->alignment = 32;
    for (const GgufKv& e : out->kv) {
        if (e.key == "general.alignment") {
            if (e.type != 4 || e.u == 0 || (e.u & (e.u - 1)) != 0) {
                if (err) *err = "bad alignment";
                return false;
            }
            out->alignment = e.u;
            break;
        }
    }

    // Tensor table: tensorCount infos { str name, u32 nDims, u64 dims[nDims], u32 type, u64 offset }.
    std::set<std::string> names;   // a duplicate name would make a lookup ambiguous
    for (uint64_t i = 0; i < tensorCount; ++i) {
        GgufTensor e;
        uint32_t nDims = 0, type = 0;
        if (!r.str(&e.name) || !r.u32(&nDims) || nDims == 0 || nDims > 4) {
            if (err) *err = "tensor table";
            return false;
        }
        e.nDims = nDims;
        for (uint32_t d = 0; d < nDims; ++d) {   // GGUF order: name, nDims, dims, type, offset
            if (!r.u64(&e.dims[d]) || e.dims[d] == 0) {
                if (err) *err = "tensor table";
                return false;
            }
        }
        if (!r.u32(&type) || !r.u64(&e.offset)) {
            if (err) *err = "tensor table";
            return false;
        }
        e.type = type;
        if (type == 0 || type == 1 || type == 8 || type == 12 || type == 14) {   // f32, f16, Q8_0, Q4_K, Q6_K
            uint64_t bytes = 0;
            if (!Rbm_TensorBytes(type, e.dims, nDims, &bytes)) {
                if (err) *err = "bad tensor shape";
                return false;
            }
            e.bytes = bytes;
            e.supported = true;
            if (e.offset % out->alignment != 0) {
                if (err) *err = "tensor table";
                return false;
            }
        }   // other types: supported = false, bytes = 0, no extent check (checked once dataStart is known)
        if (!names.insert(e.name).second) {
            if (err) *err = "tensor table";
            return false;
        }
        out->tensors.push_back(std::move(e));   // tensorCount <= kGgufMaxTensors: a bounded allocation
    }

    // Data starts where the tensor infos end, rounded up to the alignment; it must still be inside the file.
    const uint64_t pad = (out->alignment - (r.pos % out->alignment)) % out->alignment;
    const uint64_t dataStart = r.pos + pad;
    if (!headerOnly && dataStart > size) {
        if (err) *err = "data start past end";
        return false;
    }
    out->dataStart = dataStart;

    // The offset is relative to dataStart, so each supported tensor must fit in size - dataStart: dataStart is
    // already known here and cannot exceed size, so size - dataStart cannot underflow.
    if (!headerOnly) {
        for (const GgufTensor& e : out->tensors) {
            if (!e.supported) continue;
            if (e.bytes > size - dataStart || e.offset > size - dataStart - e.bytes) {   // the first test keeps the subtraction from wrapping
                if (err) *err = "tensor table";
                return false;
            }
        }
    }
    return true;
}

// The public entry point: parse into a local GgufFile and only hand it over on success, so *out is empty on every
// failure path (a failure after the kv or tensor table was pushed would otherwise leave them filled). out must be
// non-null; err may be nullptr.
bool Gguf_Parse(const uint8_t* buf, size_t size, GgufFile* out, std::string* err, bool headerOnly) {
    if (!out) {
        if (err) *err = "no output";
        return false;
    }
    GgufFile tmp;
    if (!ParseImpl(buf, size, &tmp, err, headerOnly)) {
        *out = GgufFile();
        return false;
    }
    *out = std::move(tmp);
    return true;
}

const GgufKv* Gguf_FindKv(const GgufFile& f, const std::string& key) {   // linear search: kv is small
    for (const GgufKv& e : f.kv)
        if (e.key == key) return &e;
    return nullptr;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// Byte offsets of every field of the sample file below, so a test can patch one field and leave the rest valid.
struct GgufSpots {
    size_t version = 0, tensorCount = 0, kvCount = 0;   // header
    size_t key0Len = 0, arrCount = 0;                   // first kv key length, the array element count
    size_t t0Type = 0, t1Offset = 0;                    // "t0" type, "t1" offset
    size_t size = 0;                                    // whole file
};

// A valid v3 file built byte by byte with little-endian helpers (the reader is little-endian too, so the bytes are
// the format, not the host): magic, version, 2 tensors, 4 kv (string, u32, f32, array of 3 strings), 2 tensor infos
// ("t0" f32 4x2 = 32 bytes at offset 0, "t1" Q8_0 32 = 34 bytes at offset 64), zero padding to the 32-byte
// alignment, then 64 + 34 = 98 zero data bytes.
static std::vector<uint8_t> MakeGguf(GgufSpots* sp) {
    std::vector<uint8_t> v;
    auto put8 = [&v](uint8_t x) { v.push_back(x); };
    auto put32 = [&v](uint32_t x) {   // little-endian: one byte per shift, no casting a pointer
        for (int i = 0; i < 4; ++i) v.push_back(static_cast<uint8_t>((x >> (8 * i)) & 0xFF));
    };
    auto put64 = [&v](uint64_t x) {
        for (int i = 0; i < 8; ++i) v.push_back(static_cast<uint8_t>((x >> (8 * i)) & 0xFF));
    };
    auto putStr = [&v, &put8, &put64](const char* s) {   // u64 length + bytes
        const size_t len = std::strlen(s);
        put64(len);
        for (size_t i = 0; i < len; ++i) put8(static_cast<uint8_t>(s[i]));
    };
    auto mark = [&v](size_t* out) { *out = v.size(); };

    for (const char c : {'G', 'G', 'U', 'F'}) put8(static_cast<uint8_t>(c));   // magic: exactly four bytes (a string literal would add its NUL)
    mark(&sp->version); put32(3);
    mark(&sp->tensorCount); put64(2);
    mark(&sp->kvCount); put64(4);

    mark(&sp->key0Len); putStr("general.architecture"); put32(8); putStr("qwen3");
    putStr("qwen3.block_count"); put32(4); put32(2);
    putStr("qwen3.rope"); put32(6); put32(0x3FC00000u);   // f32 1.5f, little-endian bits
    putStr("tokenizer.tokens"); put32(9); put32(8);       // array of strings
    mark(&sp->arrCount); put64(3);
    putStr("a"); putStr("bb"); putStr("ccc");

    putStr("t0"); put32(2); put64(4); put64(2);
    mark(&sp->t0Type); put32(0);                         // f32: 4 x 2 x 4 bytes = 32
    put64(0);
    putStr("t1"); put32(1); put64(32);
    put32(8);                                            // Q8_0: 1 block x 34 bytes = 34
    mark(&sp->t1Offset); put64(64);                      // 64 % 32 == 0: on the alignment

    while (v.size() % 32 != 0) put8(0);                  // padding to the alignment: the data starts on a 32-byte bound
    v.insert(v.end(), 64 + 34, 0);                       // tensor data: 64 bytes for "t0" at 0, 34 bytes for "t1" at 64
    sp->size = v.size();
    return v;
}

// Parse `buf` and require failure with a non-empty message.
static void ExpectGgufBad(const std::vector<uint8_t>& buf) {
    GgufFile f;
    std::string err;
    EXPECT_FALSE(Gguf_Parse(buf.data(), buf.size(), &f, &err));
    EXPECT_FALSE(err.empty());
}

TEST(Gguf, ParsesValid) {
    GgufSpots sp;
    const std::vector<uint8_t> buf = MakeGguf(&sp);
    GgufFile f;
    std::string err;
    ASSERT_TRUE(Gguf_Parse(buf.data(), buf.size(), &f, &err)) << err;
    EXPECT_EQ(f.version, 3u);
    EXPECT_EQ(f.alignment, 32u);
    EXPECT_EQ(f.kv.size(), 4u);
    const GgufKv* arch = Gguf_FindKv(f, "general.architecture");
    ASSERT_NE(arch, nullptr);
    EXPECT_EQ(arch->s, "qwen3");
    const GgufKv* blocks = Gguf_FindKv(f, "qwen3.block_count");
    ASSERT_NE(blocks, nullptr);
    EXPECT_EQ(blocks->u, 2u);
    const GgufKv* rope = Gguf_FindKv(f, "qwen3.rope");
    ASSERT_NE(rope, nullptr);
    EXPECT_DOUBLE_EQ(rope->f, 1.5);
    const GgufKv* toks = Gguf_FindKv(f, "tokenizer.tokens");
    ASSERT_NE(toks, nullptr);
    EXPECT_TRUE(toks->isArray);
    EXPECT_EQ(toks->arrCount, 3u);
    EXPECT_EQ(Gguf_FindKv(f, "nope"), nullptr);
    ASSERT_EQ(f.tensors.size(), 2u);
    EXPECT_EQ(f.tensors[0].name, "t0");
    EXPECT_TRUE(f.tensors[0].supported);
    EXPECT_EQ(f.tensors[0].bytes, 32u);   // 4 x 2 f32
    EXPECT_EQ(f.tensors[1].name, "t1");
    EXPECT_TRUE(f.tensors[1].supported);
    EXPECT_EQ(f.tensors[1].bytes, 34u);   // 32 values = 1 Q8_0 block
}

TEST(Gguf, BadMagic) {
    GgufSpots sp;
    std::vector<uint8_t> buf = MakeGguf(&sp);
    buf[0] = static_cast<uint8_t>(buf[0] ^ 0xFF);   // first magic byte changed
    ExpectGgufBad(buf);
}

TEST(Gguf, BadVersion) {
    GgufSpots sp;
    std::vector<uint8_t> buf = MakeGguf(&sp);
    for (const uint32_t bad : { 1u, 99u }) {   // v1 is gone, 99 never existed
        std::vector<uint8_t> patched = buf;
        for (int i = 0; i < 4; ++i) patched[sp.version + i] = static_cast<uint8_t>((bad >> (8 * i)) & 0xFF);
        ExpectGgufBad(patched);
    }
}

TEST(Gguf, TruncatedEveryPrefix) {
    GgufSpots sp;
    const std::vector<uint8_t> buf = MakeGguf(&sp);
    for (size_t n = 0; n < buf.size(); ++n) {   // every prefix must fail: the last ones cut the tensor data (extent check)
        GgufFile f;
        std::string err;
        EXPECT_FALSE(Gguf_Parse(buf.data(), n, &f, &err)) << "prefix " << n << " of " << buf.size() << " parsed";
        EXPECT_FALSE(err.empty());
    }
}

TEST(Gguf, HugeCounts) {
    GgufSpots sp;
    std::vector<uint8_t> buf = MakeGguf(&sp);
    auto patch64 = [&buf](size_t at, uint64_t x) {
        for (int i = 0; i < 8; ++i) buf[at + i] = static_cast<uint8_t>((x >> (8 * i)) & 0xFF);
    };
    patch64(sp.tensorCount, 0xFFFFFFFFFFFFFFFFull);
    ExpectGgufBad(buf);
    patch64(sp.tensorCount, 2);
    patch64(sp.kvCount, 0xFFFFFFFFFFFFFFFFull);
    ExpectGgufBad(buf);
    patch64(sp.kvCount, 100001);   // one past kGgufMaxKv
    ExpectGgufBad(buf);
}

TEST(Gguf, HugeStringLen) {
    GgufSpots sp;
    std::vector<uint8_t> buf = MakeGguf(&sp);
    for (int i = 0; i < 8; ++i) buf[sp.key0Len + i] = 0xFF;   // first key length 0xFFFFFFFFFFFFFFFF
    ExpectGgufBad(buf);
}

TEST(Gguf, HugeArrayCount) {
    GgufSpots sp;
    std::vector<uint8_t> buf = MakeGguf(&sp);
    for (int i = 0; i < 8; ++i) buf[sp.arrCount + i] = static_cast<uint8_t>((1ull << 40) >> (8 * i));
    ExpectGgufBad(buf);
}

TEST(Gguf, TensorOutsideFile) {
    GgufSpots sp;
    std::vector<uint8_t> buf = MakeGguf(&sp);
    for (int i = 0; i < 8; ++i) buf[sp.t1Offset + i] = static_cast<uint8_t>((0xFFFFFFFFFFFFFFE0ull >> (8 * i)) & 0xFF);
    ExpectGgufBad(buf);
}

TEST(Gguf, FailureLeavesOutEmpty) {
    GgufSpots sp;
    std::vector<uint8_t> buf = MakeGguf(&sp);
    // "t1" offset 0xFFFFFFFFFFFFFFE0: the extent check fails after the kv and tensor tables were pushed.
    for (int i = 0; i < 8; ++i) buf[sp.t1Offset + i] = static_cast<uint8_t>((0xFFFFFFFFFFFFFFE0ull >> (8 * i)) & 0xFF);

    // A pre-filled out must come back empty: a failure after the kv and tensor tables were pushed would
    // otherwise leave them filled.
    GgufFile parsed;
    GgufKv dummyKv; dummyKv.key = "dummy"; dummyKv.type = 10; dummyKv.u = 1;
    parsed.kv.push_back(dummyKv);
    GgufTensor dummyTensor; dummyTensor.name = "dummy";
    parsed.tensors.push_back(dummyTensor);

    std::string err;
    EXPECT_FALSE(Gguf_Parse(buf.data(), buf.size(), &parsed, &err)) << err;
    EXPECT_TRUE(parsed.kv.empty());
    EXPECT_TRUE(parsed.tensors.empty());
}

TEST(Gguf, UnsupportedTypeOk) {
    GgufSpots sp;
    std::vector<uint8_t> buf = MakeGguf(&sp);
    buf[sp.t0Type] = 2;   // Q4_0: not one of f32/f16/Q8_0/Q4_K/Q6_K
    GgufFile f;
    std::string err;
    ASSERT_TRUE(Gguf_Parse(buf.data(), buf.size(), &f, &err)) << err;
    ASSERT_EQ(f.tensors.size(), 2u);
    EXPECT_FALSE(f.tensors[0].supported);
    EXPECT_EQ(f.tensors[0].bytes, 0u);
}

TEST(Gguf, ArrayContentsKept) {
    std::vector<uint8_t> v;
    auto put8 = [&v](uint8_t x) { v.push_back(x); };
    auto put32 = [&v](uint32_t x) {
        for (int i = 0; i < 4; ++i) v.push_back(static_cast<uint8_t>((x >> (8 * i)) & 0xFF));
    };
    auto put64 = [&v](uint64_t x) {
        for (int i = 0; i < 8; ++i) v.push_back(static_cast<uint8_t>((x >> (8 * i)) & 0xFF));
    };
    auto putStr = [&v, &put8, &put64](const char* s) {
        const size_t len = std::strlen(s);
        put64(len);
        for (size_t i = 0; i < len; ++i) put8(static_cast<uint8_t>(s[i]));
    };

    for (const char c : {'G', 'G', 'U', 'F'}) put8(static_cast<uint8_t>(c));
    put32(3);
    put64(0);   // 0 tensors
    put64(3);   // 3 kv

    putStr("tokenizer.ggml.tokens"); put32(9); put32(8); put64(2);   // string array {"a", "bb"}
    putStr("a"); putStr("bb");

    putStr("tokenizer.ggml.token_type"); put32(9); put32(5); put64(2);   // i32 array {1, 3}
    put32(1); put32(3);

    putStr("other.arr"); put32(9); put32(4); put64(2);   // u32 array {7, 8}
    put32(7); put32(8);

    while (v.size() % 32 != 0) put8(0);

    GgufFile f;
    std::string err;
    ASSERT_TRUE(Gguf_Parse(v.data(), v.size(), &f, &err)) << err;

    const GgufKv* tokens = Gguf_FindKv(f, "tokenizer.ggml.tokens");
    ASSERT_NE(tokens, nullptr);
    EXPECT_EQ(tokens->strs.size(), 2u);
    EXPECT_EQ(tokens->strs[0], "a");
    EXPECT_EQ(tokens->strs[1], "bb");
    EXPECT_EQ(tokens->arrCount, 2u);

    const GgufKv* tokenType = Gguf_FindKv(f, "tokenizer.ggml.token_type");
    ASSERT_NE(tokenType, nullptr);
    EXPECT_EQ(tokenType->ints.size(), 2u);
    EXPECT_EQ(tokenType->ints[0], 1);
    EXPECT_EQ(tokenType->ints[1], 3);

    const GgufKv* other = Gguf_FindKv(f, "other.arr");
    ASSERT_NE(other, nullptr);
    EXPECT_TRUE(other->ints.empty());
    EXPECT_TRUE(other->strs.empty());
    EXPECT_EQ(other->arrCount, 2u);
}

TEST(Gguf, ArrayContentsNegative) {
    std::vector<uint8_t> v;
    auto put8 = [&v](uint8_t x) { v.push_back(x); };
    auto put32 = [&v](uint32_t x) {
        for (int i = 0; i < 4; ++i) v.push_back(static_cast<uint8_t>((x >> (8 * i)) & 0xFF));
    };
    auto put64 = [&v](uint64_t x) {
        for (int i = 0; i < 8; ++i) v.push_back(static_cast<uint8_t>((x >> (8 * i)) & 0xFF));
    };
    auto putStr = [&v, &put8, &put64](const char* s) {
        const size_t len = std::strlen(s);
        put64(len);
        for (size_t i = 0; i < len; ++i) put8(static_cast<uint8_t>(s[i]));
    };

    for (const char c : {'G', 'G', 'U', 'F'}) put8(static_cast<uint8_t>(c));
    put32(3);
    put64(0);
    put64(1);

    putStr("tokenizer.ggml.token_type"); put32(9); put32(5); put64(1);
    put32(0xFFFFFFFFu);

    while (v.size() % 32 != 0) put8(0);

    GgufFile f;
    std::string err;
    ASSERT_TRUE(Gguf_Parse(v.data(), v.size(), &f, &err)) << err;

    const GgufKv* tokenType = Gguf_FindKv(f, "tokenizer.ggml.token_type");
    ASSERT_NE(tokenType, nullptr);
    ASSERT_EQ(tokenType->ints.size(), 1u);
    EXPECT_EQ(tokenType->ints[0], -1);
}

TEST(Gguf, TokArrayTooBig) {
    // A tokenizer array of i32 with kGgufMaxTokArray + 1 elements, all bytes present: only the cap can reject it
    // (the same array under another key is accepted, so the file itself is well formed).
    for (const char* key : {"tokenizer.ggml.token_type", "other.arr"}) {
        std::vector<uint8_t> v;
        auto put32 = [&v](uint32_t x) {
            for (int i = 0; i < 4; ++i) v.push_back(static_cast<uint8_t>((x >> (8 * i)) & 0xFF));
        };
        auto put64 = [&v](uint64_t x) {
            for (int i = 0; i < 8; ++i) v.push_back(static_cast<uint8_t>((x >> (8 * i)) & 0xFF));
        };
        for (const char c : {'G', 'G', 'U', 'F'}) v.push_back(static_cast<uint8_t>(c));
        put32(3); put64(0); put64(1);
        put64(std::strlen(key));
        for (const char* p = key; *p; ++p) v.push_back(static_cast<uint8_t>(*p));
        put32(9); put32(5); put64(kGgufMaxTokArray + 1);
        v.insert(v.end(), static_cast<size_t>(kGgufMaxTokArray + 1) * 4, 0);
        while (v.size() % 32 != 0) v.push_back(0);
        GgufFile f;
        std::string err;
        if (std::strcmp(key, "other.arr") == 0) EXPECT_TRUE(Gguf_Parse(v.data(), v.size(), &f, &err)) << err;
        else ExpectGgufBad(v);
    }
}

TEST(Gguf, FuzzCorpus) {
    GgufSpots sp;
    const std::vector<uint8_t> base = MakeGguf(&sp);
    uint64_t state = 0;
    for (uint32_t seed = 1; seed <= 3000; ++seed) {
        state = seed;   // xorshift64: the same 3000 files on every run
        std::vector<uint8_t> buf = base;
        const uint32_t nChanges = 1 + static_cast<uint32_t>(state % 4);   // 1..4 bytes
        for (uint32_t c = 0; c < nChanges; ++c) {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            buf[state % buf.size()] = static_cast<uint8_t>(state >> 32);
        }
        GgufFile f;
        std::string err;
        Gguf_Parse(buf.data(), buf.size(), &f, &err);   // the result does not matter: only that it never crashes
    }
}

TEST(Gguf, HeaderOnly) {
    GgufSpots sp;
    const std::vector<uint8_t> buf = MakeGguf(&sp);

    // Truncate to the end of the tensor info section (before padding to data start).
    // The data is 64 + 34 = 98 bytes at the end.
    size_t headerSize = buf.size() - 98;

    GgufFile f1, f2;
    std::string err1, err2;

    // With headerOnly = true, should succeed.
    EXPECT_TRUE(Gguf_Parse(buf.data(), headerSize, &f1, &err1, true)) << err1;
    EXPECT_EQ(f1.tensors.size(), 2u);

    // Without headerOnly, should fail (extent check).
    EXPECT_FALSE(Gguf_Parse(buf.data(), headerSize, &f2, &err2, false));
}

#endif // RAYLIBGAME_UNIT_TESTS
