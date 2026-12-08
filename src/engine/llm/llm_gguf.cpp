#include "llm/llm_gguf.h"

#include "llm/llm_format.h"   // Rbm_TensorBytes

#include <cstring>   // memcpy: f32/f64 bits -> double
#include <set>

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
static uint64_t Gguf_ScalarBytes(uint32_t t) {
    switch (t) {
        case 0: case 1: case 7: return 1;   // u8, i8, bool
        case 2: case 3:      return 2;      // u16, i16
        case 4: case 5: case 6: return 4;   // u32, i32, f32
        case 10: case 11: case 12: return 8; // u64, i64, f64
        default: return 0;                  // 8 string, 9 array: not fixed-size scalars
    }
}

// Parse a whole GGUF v2/v3 buffer (see the header for the layout). Never crashes and never allocates from an
// unchecked count: every read goes through Rd, and the entry counts are capped before any vector is sized. On failure
// *err holds a short message and *out is left empty. err may be nullptr.
bool Gguf_Parse(const uint8_t* buf, size_t size, GgufFile* out, std::string* err) {
    if (out) *out = GgufFile();   // empty on every failure path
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
            if (elemType == 8) {   // strings: read one by one, each bounded by Rd::str
                for (uint64_t k = 0; k < count; ++k) {
                    std::string s;
                    if (!r.str(&s)) {
                        if (err) *err = "metadata";
                        return false;
                    }
                }
            } else {   // fixed-size elements: check the whole payload fits before skipping it
                const uint64_t elemBytes = Gguf_ScalarBytes(elemType);
                if (elemBytes == 0 || count > (size - r.pos) / elemBytes || !r.skip(count * elemBytes)) {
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
            if (!r.skip(Gguf_ScalarBytes(type)) || !r.u64(&bits)) {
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
                    if (type == 6) {
                        const uint32_t b = static_cast<uint32_t>(bits);
                        std::memcpy(&f, &b, sizeof(f));
                    } else {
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
        if (!r.str(&e.name) || !r.u32(&nDims) || nDims == 0 || nDims > 4 || !r.u32(&type) || !r.u64(&e.offset)) {
            if (err) *err = "tensor table";
            return false;
        }
        e.nDims = nDims;
        e.type = type;
        for (uint32_t d = 0; d < nDims; ++d) {
            if (!r.u64(&e.dims[d]) || e.dims[d] == 0) {
                if (err) *err = "tensor table";
                return false;
            }
        }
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
            // The offset is relative to dataStart, so both must fit in size - dataStart (subtraction cannot underflow).
            if (out->dataStart > size || e.offset > (size - out->dataStart) - e.bytes) {
                if (err) *err = "tensor table";
                return false;
            }
        }   // other types: supported = false, bytes = 0, no extent check
        if (!names.insert(e.name).second) {
            if (err) *err = "tensor table";
            return false;
        }
        out->tensors.push_back(std::move(e));   // tensorCount <= kGgufMaxTensors: a bounded allocation
    }

    // Data starts where the tensor infos end, rounded up to the alignment; it must still be inside the file.
    const uint64_t pad = (out->alignment - (r.pos % out->alignment)) % out->alignment;
    const uint64_t dataStart = r.pos + pad;
    if (dataStart > size) {
        if (err) *err = "data start past end";
        return false;
    }
    out->dataStart = dataStart;
    return true;
}

const GgufKv* Gguf_FindKv(const GgufFile& f, const std::string& key) {   // linear search: kv is small
    for (const GgufKv& e : f.kv)
        if (e.key == key) return &e;
    return nullptr;
}
