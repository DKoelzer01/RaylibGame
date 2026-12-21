#include "llm/llm_tokenizer.h"

#include <algorithm>   // std::sort for special-token ordering

// ---- GPT-2 byte-to-unicode mapping ----

uint32_t Tok_ByteToCp(uint8_t b) {
    static const uint32_t* table = []() {
        uint32_t* t = new uint32_t[256];
        uint32_t next = 256;
        for (int i = 0; i < 256; ++i) {
            uint8_t b = (uint8_t)i;
            if ((b >= 33 && b <= 126) || (b >= 161 && b <= 172) || (b >= 174 && b <= 255))
                t[i] = b;
            else
                t[i] = next++;
        }
        return t;
    }();
    return table[b];
}

int Tok_CpToByte(uint32_t cp) {
    // Linear search over the 256 stored-form code points.
    for (int b = 0; b < 256; ++b) {
        if (Tok_ByteToCp((uint8_t)b) == cp) return b;
    }
    return -1;
}

// ---- UTF-8 encoding ----

void Tok_AppendUtf8(std::string* out, uint32_t cp) {
    if (cp > 0x10FFFF || (cp >= 0xD800 && cp <= 0xDFFF)) {
        out->push_back('\xEF');
        out->push_back('\xBF');
        out->push_back('\xBD');
        return;
    }
    if (cp < 0x80) {
        out->push_back((char)cp);
    } else if (cp < 0x800) {
        out->push_back((char)(0xC0 | (cp >> 6)));
        out->push_back((char)(0x80 | (cp & 0x3F)));
    } else if (cp < 0x10000) {
        out->push_back((char)(0xE0 | (cp >> 12)));
        out->push_back((char)(0x80 | ((cp >> 6) & 0x3F)));
        out->push_back((char)(0x80 | (cp & 0x3F)));
    } else {
        out->push_back((char)(0xF0 | (cp >> 18)));
        out->push_back((char)(0x80 | ((cp >> 12) & 0x3F)));
        out->push_back((char)(0x80 | ((cp >> 6) & 0x3F)));
        out->push_back((char)(0x80 | (cp & 0x3F)));
    }
}

// ---- UTF-8 decoding ----

bool Tok_NextCp(const std::string& s, size_t* pos, uint32_t* cp) {
    if (*pos >= s.size()) return false;
    size_t p = *pos;
    uint8_t b0 = (uint8_t)s[p];

    if (b0 < 0x80) {
        *cp = b0;
        *pos = p + 1;
        return true;
    }

    int len;
    uint32_t val;

    if (b0 >= 0xC2 && b0 <= 0xDF) {
        if (p + 1 >= s.size()) goto invalid;
        uint8_t b1 = (uint8_t)s[p + 1];
        if (b1 < 0x80 || b1 > 0xBF) goto invalid;
        val = ((uint32_t)(b0 & 0x1F) << 6) | (uint32_t)(b1 & 0x3F);
        len = 2;
    } else if (b0 >= 0xE0 && b0 <= 0xEF) {
        if (p + 2 >= s.size()) goto invalid;
        uint8_t b1 = (uint8_t)s[p + 1];
        uint8_t b2 = (uint8_t)s[p + 2];
        if (b1 < 0x80 || b1 > 0xBF || b2 < 0x80 || b2 > 0xBF) goto invalid;
        if (b0 == 0xE0 && b1 < 0xA0) goto invalid;
        if (b0 == 0xED && b1 >= 0xA0) goto invalid;
        val = ((uint32_t)(b0 & 0x0F) << 12) | ((uint32_t)(b1 & 0x3F) << 6) | (uint32_t)(b2 & 0x3F);
        len = 3;
    } else if (b0 >= 0xF0 && b0 <= 0xF4) {
        if (p + 3 >= s.size()) goto invalid;
        uint8_t b1 = (uint8_t)s[p + 1];
        uint8_t b2 = (uint8_t)s[p + 2];
        uint8_t b3 = (uint8_t)s[p + 3];
        if (b1 < 0x80 || b1 > 0xBF || b2 < 0x80 || b2 > 0xBF || b3 < 0x80 || b3 > 0xBF) goto invalid;
        if (b0 == 0xF0 && b1 < 0x90) goto invalid;
        if (b0 == 0xF4 && b1 >= 0x90) goto invalid;
        val = ((uint32_t)(b0 & 0x07) << 18) | ((uint32_t)(b1 & 0x3F) << 12) |
              ((uint32_t)(b2 & 0x3F) << 6) | (uint32_t)(b3 & 0x3F);
        len = 4;
    } else {
        goto invalid;
    }

    *cp = val;
    *pos = p + len;
    return true;

invalid:
    *cp = 0xFFFD;
    *pos = p + 1;
    return true;
}
// ---- string blob (see the header): u32 count, then count x { u32 len, bytes }, all little-endian ----

// Every integer is written byte by byte (never by casting a pointer, so the blob is identical on every host).
std::string Tok_PackStrings(const std::vector<std::string>& v) {
    std::string blob;
    auto putU32 = [&blob](uint32_t x) {   // little-endian: one byte per shift
        for (int i = 0; i < 4; ++i) blob.push_back((char)((x >> (8 * i)) & 0xFFu));
    };
    putU32((uint32_t)v.size());
    for (const std::string& s : v) {
        putU32((uint32_t)s.size());
        for (char c : s) blob.push_back(c);
    }
    return blob;
}

// Parse into a local vector and only hand it over on success, so *out holds no partial results on any failure path.
// Never allocates from the unchecked count: the count is capped at 1<<22 strings and every read is bounded by the
// bytes left (the checks compare blob.size() - pos, never pos + n, which could wrap).
bool Tok_UnpackStrings(const std::string& blob, std::vector<std::string>* out) {
    out->clear();   // empty on every failure path
    if (blob.size() < 4) {
        out->clear();
        return false;
    }
    uint32_t count = 0;
    for (int i = 0; i < 4; ++i) count |= (uint32_t)(uint8_t)blob[i] << (8 * i);
    if (count > (1u << 22)) {
        out->clear();
        return false;
    }
    std::vector<std::string> tmp;
    size_t pos = 4;
    for (uint32_t k = 0; k < count; ++k) {
        if (blob.size() - pos < 4) {   // the length field itself is cut off
            out->clear();
            return false;
        }
        uint32_t len = 0;
        for (int i = 0; i < 4; ++i) len |= (uint32_t)(uint8_t)blob[pos + i] << (8 * i);
        pos += 4;
        if (blob.size() - pos < len) {   // the string runs past the end of the blob
            out->clear();
            return false;
        }
        tmp.push_back(blob.substr(pos, len));
        pos += len;
    }
    if (pos != blob.size()) {   // bytes remain after the last string
        out->clear();
        return false;
    }
    out->swap(tmp);
    return true;
}

// ---- the built-in fixture vocabulary (see the header) ----

// 512 tokens / 512 types / 13 merges: the 256 single-byte tokens, then 13 merge results, then 239 unused ids and the
// specials. The merge-result tokens and merges are written in the stored (byte-unicode) form, so a space is U+0120
// (0xC4 0xA0 in UTF-8) and the bytes C3 A9 are stored as U+00C3 U+00A9 (0xC3 0x83 0xC2 0xA9).
void Tok_FixtureParts(std::vector<std::string>* tokens, std::vector<std::string>* merges, std::vector<uint8_t>* types) {
    tokens->clear();
    merges->clear();
    types->clear();

    // ids 0..255: one token per byte, stored as the UTF-8 of its byte-to-unicode code point.
    for (int b = 0; b < 256; ++b) {
        std::string s;
        Tok_AppendUtf8(&s, Tok_ByteToCp((uint8_t)b));
        tokens->push_back(s);
        types->push_back(1);
    }

    // ids 256..268: the 13 merge results, in rank order.
    const char* merged[] = {
        "he", "ll", "hell", "hello", "\xC4\xA0" "w", "or", "\xC4\xA0" "wor", "ld", "\xC4\xA0" "world",
        "in", "ing", "\xC3\x83\xC2\xA9", "\xC4\xA0" "t"
    };
    for (const char* s : merged) {
        tokens->push_back(s);
        types->push_back(1);
    }

    // ids 269..507: unused filler, so the specials land at the ids the fixture promises.
    for (int id = 269; id <= 507; ++id) {
        tokens->push_back("<unused_" + std::to_string(id) + ">");
        types->push_back(5);
    }

    // ids 508..511: the specials, then one more unused id to round the vocabulary up to 512.
    tokens->push_back("<|endoftext|>");
    types->push_back(3);
    tokens->push_back("<|im_start|>");
    types->push_back(3);
    tokens->push_back("<|im_end|>");
    types->push_back(3);
    tokens->push_back("<unused_511>");
    types->push_back(5);

    // The merges in rank order: the two parts, one ASCII space between them.
    const char* mergeList[] = {
        "h e", "l l", "he ll", "hell o", "\xC4\xA0" " w", "o r", "\xC4\xA0" "w or", "l d", "\xC4\xA0" "wor ld",
        "i n", "in g", "\xC3\x83 \xC2\xA9", "\xC4\xA0" " t"
    };
    for (const char* s : mergeList) merges->push_back(s);
}

// Build from parts. All derived maps are built in a local LlmTokenizer and only assigned to *out on success, so a
// failure never leaves a half-built tokenizer behind.
bool Tok_FromParts(const std::vector<std::string>& tokens, const std::vector<std::string>& merges,
                   const std::vector<uint8_t>& types, const std::string& pre, int32_t bos, int32_t eos, int32_t pad,
                   LlmTokenizer* out, std::string* err) {
    if (out) *out = LlmTokenizer();
    if (tokens.empty() || tokens.size() > (1u << 22)) {
        if (err) *err = "bad token count";
        return false;
    }
    if (!types.empty() && types.size() != tokens.size()) {
        if (err) *err = "types size";
        return false;
    }

    bool marks = false;
    bool digitGroups = false;
    // smollm and qwen3 use the same split as qwen2: GPT-2 style, every digit its own piece.
    if (pre.empty() || pre == "qwen2" || pre == "qwen3" || pre == "smollm") {
        marks = false;
    } else if (pre == "qwen35") {
        marks = true;
    } else if (pre == "dbrx") {
        digitGroups = true;
    } else {
        if (err) *err = "unknown pre-tokeniser";
        return false;
    }

    LlmTokenizer t;
    t.tokens = tokens;
    if (types.empty()) t.types.assign(tokens.size(), 1);
    else t.types = types;
    t.marks = marks;
    t.digitGroups = digitGroups;

    // Lowest id wins on a duplicate stored form.
    for (size_t i = 0; i < tokens.size(); ++i) {
        t.idOf.emplace(tokens[i], static_cast<int32_t>(i));
    }
    for (size_t i = 0; i < merges.size(); ++i) {
        t.rankOf.emplace(merges[i], static_cast<uint32_t>(i));
    }

    // Single-byte tokens are looked up by their real byte value.
    for (int b = 0; b < 256; ++b) {
        std::string s;
        Tok_AppendUtf8(&s, Tok_ByteToCp(static_cast<uint8_t>(b)));
        auto it = t.idOf.find(s);
        t.byteId[b] = it == t.idOf.end() ? -1 : it->second;
    }

    // Real bytes for every id. Types 3 and 4 are used as text; the others are stored-form code points.
    t.raw.resize(tokens.size());
    for (size_t i = 0; i < tokens.size(); ++i) {
        if (i < t.types.size() && (t.types[i] == 3 || t.types[i] == 4)) {
            t.raw[i] = tokens[i];
            continue;
        }

        std::string decoded;
        size_t pos = 0;
        uint32_t cp = 0;
        bool bad = false;
        while (Tok_NextCp(tokens[i], &pos, &cp)) {
            int b = Tok_CpToByte(cp);
            if (b < 0) {
                bad = true;
                break;
            }
            decoded.push_back(static_cast<char>(static_cast<uint8_t>(b)));
        }
        t.raw[i] = bad ? tokens[i] : decoded;
    }

    // Specials are ordered by text length descending, then id ascending for stable ties.
    for (size_t i = 0; i < tokens.size(); ++i) {
        if (i < t.types.size() && (t.types[i] == 3 || t.types[i] == 4) && !tokens[i].empty()) {
            t.specials.push_back(static_cast<int32_t>(i));
        }
    }
    std::sort(t.specials.begin(), t.specials.end(), [&tokens](int32_t a, int32_t b) {
        if (tokens[a].size() != tokens[b].size()) return tokens[a].size() > tokens[b].size();
        return a < b;
    });

    auto checkedId = [tokens](int32_t id) {
        return id >= 0 && static_cast<size_t>(id) < tokens.size() ? id : -1;
    };
    t.bos = checkedId(bos);
    t.eos = checkedId(eos);
    t.pad = checkedId(pad);

    if (out) *out = std::move(t);
    return true;
}

// Find one .rbm meta entry by exact key; false when absent.
static bool Tok_FindMeta(const RbmFile& f, const std::string& key, const RbmMeta** out) {
    for (const RbmMeta& m : f.meta) {
        if (m.key == key) {
            *out = &m;
            return true;
        }
    }
    return false;
}

bool Tok_Load(const RbmFile& f, LlmTokenizer* out, std::string* err) {
    if (out) *out = LlmTokenizer();

    const RbmMeta* meta = nullptr;
    if (!Tok_FindMeta(f, "tokenizer.ggml.tokens", &meta) || meta->kind != kRbmMetaString) {
        if (err) *err = "no tokenizer tokens";
        return false;
    }

    std::vector<std::string> tokens;
    if (!Tok_UnpackStrings(meta->s, &tokens)) {
        if (err) *err = "no tokenizer tokens";
        return false;
    }

    std::vector<std::string> merges;
    if (Tok_FindMeta(f, "tokenizer.ggml.merges", &meta)) {
        if (meta->kind != kRbmMetaString || !Tok_UnpackStrings(meta->s, &merges)) {
            if (err) *err = "bad merges";
            return false;
        }
    }

    std::vector<uint8_t> types;
    if (Tok_FindMeta(f, "tokenizer.ggml.token_type", &meta)) {
        if (meta->kind != kRbmMetaString || meta->s.size() != tokens.size()) {
            if (err) *err = "bad token types";
            return false;
        }
        types.assign(meta->s.begin(), meta->s.end());
    }

    auto readId = [&f](const char* key, int32_t fallback) {
        const RbmMeta* m = nullptr;
        if (!Tok_FindMeta(f, key, &m) || m->kind != kRbmMetaU64) return fallback;
        return m->u > 0x7FFFFFFFull ? -1 : static_cast<int32_t>(m->u);
    };
    const int32_t bos = readId("tokenizer.ggml.bos_token_id", -1);
    const int32_t eos = readId("tokenizer.ggml.eos_token_id", -1);
    const int32_t pad = readId("tokenizer.ggml.padding_token_id", -1);

    std::string pre = "qwen2";
    if (Tok_FindMeta(f, "tokenizer.ggml.pre", &meta)) {
        if (meta->kind != kRbmMetaString) return false;
        pre = meta->s;
    }

    LlmTokenizer built;
    if (!Tok_FromParts(tokens, merges, types, pre, bos, eos, pad, &built, err)) return false;

    if (Tok_FindMeta(f, "tokenizer.chat_template", &meta) && meta->kind == kRbmMetaString) {
        built.chatTemplate = meta->s;
    }

    if (out) *out = std::move(built);
    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>
#include <algorithm>
#include <set>
#include <fstream>
#include <sstream>
#include <cstdlib>
#include "llm/llm_manifest.h"

// ---- Golden chunk 1: string + int-array scanners ----

static bool GoldenParseString(const std::string& s, size_t* pos, std::string* out) {
    if (*pos >= s.size() || s[*pos] != '"') return false;
    ++(*pos); // skip opening quote
    while (*pos < s.size()) {
        char c = s[*pos];
        if (c == '"') {
            ++(*pos); // skip closing quote
            return true;
        }
        if (c == '\\') {
            ++(*pos);
            if (*pos >= s.size()) return false;
            char esc = s[*pos];
            switch (esc) {
                case '"':  out->push_back('"');  ++(*pos); continue;
                case '\\': out->push_back('\\'); ++(*pos); continue;
                case '/':  out->push_back('/');  ++(*pos); continue;
                case 'b':  out->push_back('\b'); ++(*pos); continue;
                case 'f':  out->push_back('\f'); ++(*pos); continue;
                case 'n':  out->push_back('\n'); ++(*pos); continue;
                case 'r':  out->push_back('\r'); ++(*pos); continue;
                case 't':  out->push_back('\t'); ++(*pos); continue;
                case 'u': {
                    // Parse 4 hex digits
                    ++(*pos); // skip 'u'
                    if (*pos + 4 > s.size()) return false;
                    auto hexDigit = [](char h) -> int {
                        if (h >= '0' && h <= '9') return h - '0';
                        if (h >= 'a' && h <= 'f') return h - 'a' + 10;
                        if (h >= 'A' && h <= 'F') return h - 'A' + 10;
                        return -1;
                    };
                    uint32_t cp = 0;
                    for (int i = 0; i < 4; ++i) {
                        int d = hexDigit(s[*pos]);
                        if (d < 0) return false;
                        cp = (cp << 4) | (uint32_t)d;
                        ++(*pos);
                    }
                    // Check for high surrogate
                    if (cp >= 0xD800 && cp <= 0xDBFF) {
                        // Expect \u followed by 4 hex digits for low surrogate
                        if (*pos + 6 > s.size() || s[*pos] != '\\' || s[*pos + 1] != 'u') {
                            // Lone high surrogate
                            Tok_AppendUtf8(out, 0xFFFD);
                            continue;
                        }
                        *pos += 2; // skip \u
                        uint32_t lo = 0;
                        bool badLo = false;
                        for (int i = 0; i < 4; ++i) {
                            int d = hexDigit(s[*pos]);
                            if (d < 0) { badLo = true; break; }
                            lo = (lo << 4) | (uint32_t)d;
                            ++(*pos);
                        }
                        if (badLo || lo < 0xDC00 || lo > 0xDFFF) {
                            // Invalid low surrogate — lone high surrogate
                            Tok_AppendUtf8(out, 0xFFFD);
                            continue;
                        }
                        // Combine surrogate pair into one code point
                        uint32_t combined = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
                        Tok_AppendUtf8(out, combined);
                        continue;
                    }
                    // Lone low surrogate or normal code point
                    if (cp >= 0xDC00 && cp <= 0xDFFF) {
                        Tok_AppendUtf8(out, 0xFFFD);
                    } else {
                        Tok_AppendUtf8(out, cp);
                    }
                    continue;
                }
                default:
                    return false; // bad escape
            }
        }
        out->push_back(c);
        ++(*pos);
    }
    return false; // unterminated string
}

static bool GoldenParseIntArray(const std::string& s, size_t* pos, std::vector<int32_t>* out) {
    auto skipWs = [&]() {
        while (*pos < s.size() && (s[*pos] == ' ' || s[*pos] == '\t' || s[*pos] == '\n' || s[*pos] == '\r'))
            ++(*pos);
    };
    auto parseDigit = [&](int32_t* val) -> bool {
        size_t start = *pos;
        bool neg = false;
        if (*pos < s.size() && s[*pos] == '-') { neg = true; ++(*pos); }
        if (*pos >= s.size() || s[*pos] < '0' || s[*pos] > '9') { *pos = start; return false; }
        int32_t v = 0;
        while (*pos < s.size() && s[*pos] >= '0' && s[*pos] <= '9') {
            v = v * 10 + (s[*pos] - '0');
            ++(*pos);
        }
        *val = neg ? -v : v;
        return true;
    };

    size_t saved = *pos;
    skipWs();
    if (*pos >= s.size() || s[*pos] != '[') { *pos = saved; return false; }
    ++(*pos);
    skipWs();
    if (*pos < s.size() && s[*pos] == ']') { ++(*pos); skipWs(); return true; }
    int32_t val;
    if (!parseDigit(&val)) { *pos = saved; return false; }
    out->push_back(val);
    skipWs();
    while (*pos < s.size() && s[*pos] == ',') {
        ++(*pos);
        skipWs();
        if (!parseDigit(&val)) { *pos = saved; return false; }
        out->push_back(val);
        skipWs();
    }
    if (*pos >= s.size() || s[*pos] != ']') { *pos = saved; return false; }
    ++(*pos);
    skipWs();
    return true;
}

// Max JSON nesting depth to prevent unbounded recursion.
static constexpr int kGoldenSkipMaxDepth = 64;
// Skip one JSON value of any type (unknown keys must not fail the parse).
static bool GoldenSkipValue(const std::string& s, size_t* pos, int depth = 0) {
    auto ws = [&]() {
        while (*pos < s.size() && (s[*pos] == ' ' || s[*pos] == '\t' || s[*pos] == '\n' || s[*pos] == '\r'))
            ++(*pos);
    };
    ws();
    if (*pos >= s.size()) return false;
    char c = s[*pos];
    if (c == '"') { std::string d; return GoldenParseString(s, pos, &d); }
    if (c == '[') {
        if (depth > kGoldenSkipMaxDepth) return false;
        ++(*pos); ws();
        if (*pos < s.size() && s[*pos] == ']') { ++(*pos); return true; }
        while (true) {
            if (!GoldenSkipValue(s, pos, depth + 1)) return false;
            ws();
            if (*pos >= s.size()) return false;
            if (s[*pos] == ',') { ++(*pos); continue; }
            if (s[*pos] == ']') { ++(*pos); return true; }
            return false;
        }
    }
    if (c == '{') {
        if (depth > kGoldenSkipMaxDepth) return false;
        ++(*pos); ws();
        if (*pos < s.size() && s[*pos] == '}') { ++(*pos); return true; }
        while (true) {
            std::string k;
            if (!GoldenParseString(s, pos, &k)) return false;
            ws();
            if (*pos >= s.size() || s[*pos] != ':') return false;
            ++(*pos);
            if (!GoldenSkipValue(s, pos, depth + 1)) return false;
            ws();
            if (*pos >= s.size()) return false;
            if (s[*pos] == ',') { ++(*pos); continue; }
            if (s[*pos] == '}') { ++(*pos); return true; }
            return false;
        }
    }
    // number or literal (true/false/null): consume until the next delimiter
    size_t start = *pos;
    if (c != '-' && (c < '0' || c > '9') && c != 't' && c != 'f' && c != 'n') return false;
    while (*pos < s.size() && s[*pos] != ',' && s[*pos] != ']' && s[*pos] != '}' &&
           s[*pos] != ' ' && s[*pos] != '\t' && s[*pos] != '\n' && s[*pos] != '\r')
        ++(*pos);
    return *pos > start;
}

// ---- Golden chunk 2: document parser + loader ----

struct GoldenFile {
    std::string model, pre;
    std::vector<std::pair<std::string, std::vector<int32_t>>> entries;
    std::vector<std::string> tokens, merges;
    std::vector<int32_t> types;
};

static bool GoldenParseBody(const std::string& js, size_t& pos, GoldenFile* out) {
    auto skipWs = [&]() {
        while (pos < js.size() && (js[pos] == ' ' || js[pos] == '\t' || js[pos] == '\n' || js[pos] == '\r'))
            ++pos;
    };

    auto parseValue = [&](GoldenFile* res) -> bool {
        skipWs();
        std::string k;
        if (!GoldenParseString(js, &pos, &k)) return false;
        skipWs();
        if (pos >= js.size() || js[pos] != ':') return false;
        ++pos;
        skipWs();
        if (pos >= js.size()) return false;

        if (js[pos] == '"') {
            std::string val;
            if (!GoldenParseString(js, &pos, &val)) return false;
            if (k == "model") res->model = std::move(val);
            else if (k == "pre") res->pre = std::move(val);
            // Unknown string key: value already parsed and discarded
        } else if (js[pos] == '[') {
            if (k == "entries") {
                ++pos; // skip '['
                skipWs();
                if (pos >= js.size() || js[pos] == ']') {
                    ++pos;
                    return true;
                }
                while (true) {
                    skipWs();
                    if (pos >= js.size() || js[pos] != '{') return false;
                    ++pos;

                    std::string text;
                    std::vector<int32_t> ids;
                    bool hasText = false, hasIds = false;

                    skipWs();
                    if (pos >= js.size() || js[pos] == '}') {
                        ++pos;
                    } else {
                        while (true) {
                            skipWs();
                            std::string innerKey;
                            if (!GoldenParseString(js, &pos, &innerKey)) return false;
                            skipWs();
                            if (pos >= js.size() || js[pos] != ':') return false;
                            ++pos;
                            skipWs();
                            if (innerKey == "text") {
                                if (js[pos] != '"') return false;
                                if (!GoldenParseString(js, &pos, &text)) return false;
                                hasText = true;
                            } else if (innerKey == "ids") {
                                if (!GoldenParseIntArray(js, &pos, &ids)) return false;
                                hasIds = true;
                            } else {
                                if (!GoldenSkipValue(js, &pos)) return false;
                            }
                            skipWs();
                            if (pos >= js.size()) return false;
                            if (js[pos] == ',') {
                                ++pos;
                                continue;
                            }
                            if (js[pos] == '}') {
                                ++pos;
                                break;
                            }
                            return false;
                        }
                    }
                    if (!hasText || !hasIds) return false;
                    res->entries.emplace_back(std::move(text), std::move(ids));

                    skipWs();
                    if (pos >= js.size()) return false;
                    if (js[pos] == ',') {
                        ++pos;
                        continue;
                    }
                    if (js[pos] == ']') {
                        ++pos;
                        break;
                    }
                    return false;
                }
            } else if (k == "tokens" || k == "merges") {
                ++pos; // skip '['
                skipWs();
                if (pos >= js.size() || js[pos] == ']') {
                    ++pos;
                    return true;
                }
                std::vector<std::string>* target = (k == "tokens") ? &res->tokens : &res->merges;
                while (true) {
                    skipWs();
                    std::string val;
                    if (!GoldenParseString(js, &pos, &val)) return false;
                    target->push_back(std::move(val));
                    skipWs();
                    if (pos >= js.size()) return false;
                    if (js[pos] == ',') {
                        ++pos;
                        continue;
                    }
                    if (js[pos] == ']') {
                        ++pos;
                        break;
                    }
                    return false;
                }
            } else if (k == "types") {
                if (!GoldenParseIntArray(js, &pos, &res->types)) return false;
            } else {
                if (!GoldenSkipValue(js, &pos)) return false;
            }
        } else {
            if (!GoldenSkipValue(js, &pos)) return false;
        }
        return true;
    };

    skipWs();
    if (pos >= js.size() || js[pos] != '{') return false;
    ++pos;

    GoldenFile tmp;
    bool first = true;
    while (true) {
        skipWs();
        if (pos >= js.size()) return false;
        if (js[pos] == '}') {
            ++pos;
            break;
        }
        if (!first) {
            if (js[pos] != ',') return false;
            ++pos;
        }
        if (!parseValue(&tmp)) return false;
        first = false;
    }

    // Ensure we consumed the entire input
    skipWs();
    if (pos != js.size()) return false;

    if (out) *out = std::move(tmp);
    return true;
}

// Parse a golden document; on failure *badPos (if given) gets the offset where parsing stopped.
static bool GoldenParse(const std::string& js, GoldenFile* out, size_t* badPos = nullptr) {
    size_t pos = 0;
    bool ok = GoldenParseBody(js, pos, out);
    if (!ok && badPos) *badPos = pos;
    return ok;
}

static bool GoldenLoad(GoldenFile* g, std::string* err) {
    std::ifstream ifs("tests/golden/tokenizer_qwen3.json", std::ios::binary);
    if (!ifs.is_open()) return false;   // missing: callers skip
    std::ostringstream ss;
    ss << ifs.rdbuf();
    size_t bad = 0;
    if (GoldenParse(ss.str(), g, &bad)) return true;
    *err = "tests/golden/tokenizer_qwen3.json exists but fails to parse (first bad offset " +
           std::to_string(bad) + ")";
    return true;
}

TEST(TokHelpers, ByteMap) {
    EXPECT_EQ(Tok_ByteToCp(32), 0x120u);
    EXPECT_EQ(Tok_ByteToCp(0), 256u);
    EXPECT_EQ(Tok_ByteToCp(33), (uint32_t)'!');
    EXPECT_EQ(Tok_ByteToCp(0xA1), 0xA1u);
    EXPECT_NE(Tok_ByteToCp(0xAD), 0xADu);

    std::set<uint32_t> cps;
    for (int b = 0; b < 256; ++b) {
        uint32_t cp = Tok_ByteToCp((uint8_t)b);
        EXPECT_EQ(Tok_CpToByte(cp), b);
        cps.insert(cp);
    }
    EXPECT_EQ(cps.size(), 256u);

    EXPECT_EQ(Tok_CpToByte(0x41), 0x41);
    EXPECT_EQ(Tok_CpToByte(0x4E00), -1);
}

TEST(TokHelpers, Utf8) {
    uint32_t testCps[] = {0x24, 0xA2, 0x20AC, 0x1F600};
    for (uint32_t cp : testCps) {
        std::string s;
        Tok_AppendUtf8(&s, cp);
        size_t pos = 0;
        uint32_t decoded;
        ASSERT_TRUE(Tok_NextCp(s, &pos, &decoded));
        EXPECT_EQ(decoded, cp);
        EXPECT_EQ(pos, s.size());
    }

    {
        std::string s;
        Tok_AppendUtf8(&s, 0xD800);
        EXPECT_EQ(s, "\xEF\xBF\xBD");
    }

    {
        std::string s = "\xC0\x80";
        size_t pos = 0;
        uint32_t cp;
        EXPECT_TRUE(Tok_NextCp(s, &pos, &cp));
        EXPECT_EQ(cp, 0xFFFDu);
        EXPECT_EQ(pos, 1u);
        EXPECT_TRUE(Tok_NextCp(s, &pos, &cp));
        EXPECT_EQ(cp, 0xFFFDu);
        EXPECT_EQ(pos, 2u);
    }

    {
        std::string s = "\xE2\x82";
        size_t pos = 0;
        uint32_t cp;
        EXPECT_TRUE(Tok_NextCp(s, &pos, &cp));
        EXPECT_EQ(cp, 0xFFFDu);
        EXPECT_EQ(pos, 1u);
        EXPECT_TRUE(Tok_NextCp(s, &pos, &cp));
        EXPECT_EQ(cp, 0xFFFDu);
        EXPECT_EQ(pos, 2u);
    }

    {
        std::string s = "\xED\xA0\x80";
        size_t pos = 0;
        uint32_t cp;
        EXPECT_TRUE(Tok_NextCp(s, &pos, &cp));
        EXPECT_EQ(cp, 0xFFFDu);
        EXPECT_EQ(pos, 1u);
        EXPECT_TRUE(Tok_NextCp(s, &pos, &cp));
        EXPECT_EQ(cp, 0xFFFDu);
        EXPECT_EQ(pos, 2u);
        EXPECT_TRUE(Tok_NextCp(s, &pos, &cp));
        EXPECT_EQ(cp, 0xFFFDu);
        EXPECT_EQ(pos, 3u);
    }

    {
        std::string s;
        size_t pos = 0;
        uint32_t cp;
        EXPECT_FALSE(Tok_NextCp(s, &pos, &cp));
    }
}

TEST(TokHelpers, Pack) {
    const std::vector<std::string> in = {"", "a", "h\xC3\xA9llo", std::string("a\0b", 3)};
    const std::string blob = Tok_PackStrings(in);

    std::vector<std::string> got;
    ASSERT_TRUE(Tok_UnpackStrings(blob, &got));
    EXPECT_EQ(got, in);

    // Every truncation fails and leaves a pre-filled output vector empty.
    for (size_t n = 0; n <= blob.size() - 1; ++n) {
        std::vector<std::string> out(1, "pre");
        EXPECT_FALSE(Tok_UnpackStrings(blob.substr(0, n), &out)) << "n = " << n;
        EXPECT_TRUE(out.empty()) << "n = " << n;
    }

    // One trailing NUL byte (a real byte, not an empty C string) is left over after the last string.
    {
        std::vector<std::string> out(1, "pre");
        EXPECT_FALSE(Tok_UnpackStrings(blob + std::string(1, '\0'), &out));
        EXPECT_TRUE(out.empty());
    }

    // A count of 0xFFFFFFFF is over the 1<<22 cap.
    {
        std::vector<std::string> out(1, "pre");
        EXPECT_FALSE(Tok_UnpackStrings(std::string(4, (char)0xFF), &out));
        EXPECT_TRUE(out.empty());
    }

    // An empty vector is exactly the 4 count bytes, all zero.
    {
        const std::string empty = Tok_PackStrings(std::vector<std::string>());
        EXPECT_EQ(empty, std::string(4, '\0'));
        std::vector<std::string> out;
        EXPECT_TRUE(Tok_UnpackStrings(empty, &out));
        EXPECT_TRUE(out.empty());
    }
}

TEST(TokLoad, FixtureShape) {
    std::vector<std::string> tokens, merges;
    std::vector<uint8_t> types;
    Tok_FixtureParts(&tokens, &merges, &types);

    EXPECT_EQ(tokens.size(), 512u);
    EXPECT_EQ(merges.size(), 13u);
    EXPECT_EQ(types.size(), 512u);

    EXPECT_EQ(tokens[32], "\xC4\xA0");   // the space, stored as U+0120
    EXPECT_EQ(tokens[0x41], "A");
    EXPECT_EQ(tokens[259], "hello");
    EXPECT_EQ(tokens[264], std::string("\xC4\xA0") + "world");
    EXPECT_EQ(tokens[267], "\xC3\x83\xC2\xA9");   // the stored form of the bytes C3 A9
    EXPECT_EQ(tokens[508], "<|endoftext|>");
    EXPECT_EQ(types[509], 3);
    EXPECT_EQ(types[300], 5);

    EXPECT_EQ(merges[8], std::string("\xC4\xA0") + "wor ld");
    EXPECT_EQ(merges[11], "\xC3\x83 \xC2\xA9");
    EXPECT_EQ(merges[4], std::string("\xC4\xA0") + " w");
}

TEST(TokLoad, DbrxPreAccepted) {
    std::vector<std::string> tokens, merges;
    std::vector<uint8_t> types;
    Tok_FixtureParts(&tokens, &merges, &types);

    LlmTokenizer t;
    std::string err;
    EXPECT_TRUE(Tok_FromParts(tokens, merges, types, "dbrx", -1, 508, -1, &t, &err)) << err;
    EXPECT_FALSE(t.marks);
    EXPECT_TRUE(t.digitGroups);

    err.clear();
    // smollm is accepted: the same split as qwen2 (GPT-2 style, every digit its own piece).
    EXPECT_TRUE(Tok_FromParts(tokens, merges, types, "smollm", -1, 508, -1, &t, &err)) << err;
    EXPECT_FALSE(t.marks);
    EXPECT_FALSE(t.digitGroups);

    err.clear();
    // An unknown pre name still fails loudly.
    EXPECT_FALSE(Tok_FromParts(tokens, merges, types, "xyz", -1, 508, -1, &t, &err));
    EXPECT_EQ(err, "unknown pre-tokeniser");
}

TEST(TokLoad, SmolmPreAccepted) {
    std::vector<std::string> tokens, merges;
    std::vector<uint8_t> types;
    Tok_FixtureParts(&tokens, &merges, &types);

    LlmTokenizer t, q;
    std::string err;
    // smollm is accepted and uses the qwen2 split: no marks, no digit groups.
    EXPECT_TRUE(Tok_FromParts(tokens, merges, types, "smollm", -1, 508, -1, &t, &err)) << err;
    EXPECT_FALSE(t.marks);
    EXPECT_FALSE(t.digitGroups);
    EXPECT_TRUE(Tok_FromParts(tokens, merges, types, "qwen2", -1, 508, -1, &q, &err)) << err;
    EXPECT_EQ(t.marks, q.marks);
    EXPECT_EQ(t.digitGroups, q.digitGroups);

    // Digits split as individual pieces; the letters run splits as the qwen2 rule does.
    const std::string s = "ab12";
    std::vector<std::pair<size_t, size_t>> pieces;
    Tok_PreSplit(s, t.marks, &pieces, t.digitGroups);
    std::vector<std::string> got;
    for (const auto& p : pieces) got.push_back(s.substr(p.first, p.second - p.first));
    EXPECT_EQ(got, (std::vector<std::string>{"ab", "1", "2"}));

    // An unknown pre name still fails loudly.
    err.clear();
    EXPECT_FALSE(Tok_FromParts(tokens, merges, types, "xyz", -1, 508, -1, &t, &err));
    EXPECT_EQ(err, "unknown pre-tokeniser");
}

TEST(TokLoad, Qwen3PreAccepted) {
    std::vector<std::string> tokens, merges;
    std::vector<uint8_t> types;
    Tok_FixtureParts(&tokens, &merges, &types);

    LlmTokenizer t, q;
    std::string err;
    // qwen3 is accepted and uses the qwen2 split: no marks, no digit groups.
    EXPECT_TRUE(Tok_FromParts(tokens, merges, types, "qwen3", -1, 508, -1, &t, &err)) << err;
    EXPECT_FALSE(t.marks);
    EXPECT_FALSE(t.digitGroups);
    EXPECT_TRUE(Tok_FromParts(tokens, merges, types, "qwen2", -1, 508, -1, &q, &err)) << err;
    EXPECT_EQ(t.marks, q.marks);
    EXPECT_EQ(t.digitGroups, q.digitGroups);

    // An unknown pre name still fails loudly.
    err.clear();
    EXPECT_FALSE(Tok_FromParts(tokens, merges, types, "xyz", -1, 508, -1, &t, &err));
    EXPECT_EQ(err, "unknown pre-tokeniser");
}

TEST(TokGolden, ScannerHandlesEscapes) {
    // String with escaped quote and newline
    {
        size_t pos = 0;
        std::string js = "\"a\\\"\\nb\"";
        std::string out;
        EXPECT_TRUE(GoldenParseString(js, &pos, &out));
        EXPECT_EQ(out, std::string("a\"\nb"));
        EXPECT_EQ(pos, js.size());
    }
    // Raw UTF-8 é passes through
    {
        size_t pos = 0;
        std::string js = "\"\xC3\xA9\"";
        std::string out;
        EXPECT_TRUE(GoldenParseString(js, &pos, &out));
        EXPECT_EQ(out, std::string("\xC3\xA9"));
    }
    // Surrogate pair \uD83D\uDE00 → U+1F600
    {
        size_t pos = 0;
        std::string js = "\"\\uD83D\\uDE00\"";
        std::string out;
        EXPECT_TRUE(GoldenParseString(js, &pos, &out));
        EXPECT_EQ(out, std::string("\xF0\x9F\x98\x80"));
    }
    // Lone high surrogate \ud83d → replacement character
    {
        size_t pos = 0;
        std::string js = "\"\\ud83d\"";
        std::string out;
        EXPECT_TRUE(GoldenParseString(js, &pos, &out));
        EXPECT_EQ(out, std::string("\xEF\xBF\xBD"));
    }
    // Unterminated string
    {
        size_t pos = 0;
        std::string js = "\"abc";
        std::string out;
        EXPECT_FALSE(GoldenParseString(js, &pos, &out));
    }
    // Int array [1, 22,-3]
    {
        size_t pos = 0;
        std::string js = "[1, 22,-3]";
        std::vector<int32_t> out;
        EXPECT_TRUE(GoldenParseIntArray(js, &pos, &out));
        EXPECT_EQ(out, (std::vector<int32_t>{1, 22, -3}));
        EXPECT_EQ(pos, js.size());
    }
    // Malformed int array [1, x]
    {
        size_t pos = 0;
        std::string js = "[1, x]";
        std::vector<int32_t> out;
        EXPECT_FALSE(GoldenParseIntArray(js, &pos, &out));
    }
}

TEST(TokGolden, ParserHandlesInlineSample) {
    // Parse inline JSON sample (each JSON backslash is "\\" in C++ source)
    std::string js = "{\"model\":\"qwen3\",\"pre\":\"qwen2\",\"entries\":[{\"text\":\"say \\\"hi\\\"\\né\",\"ids\":[4,17]},{\"text\":\"😀\",\"ids\":[9]}],\"tokens\":[\"a\",\"b\"],\"merges\":[\"a b\"],\"types\":[1,1]}";
    GoldenFile g;
    ASSERT_TRUE(GoldenParse(js, &g));
    EXPECT_EQ(g.model, "qwen3");
    EXPECT_EQ(g.pre, "qwen2");
    EXPECT_EQ(g.entries.size(), 2u);
    EXPECT_EQ(g.entries[0].first, std::string("say \"hi\"\n\xC3\xA9"));
    EXPECT_EQ(g.entries[0].second, (std::vector<int32_t>{4, 17}));
    EXPECT_EQ(g.entries[1].first, std::string("\xF0\x9F\x98\x80"));
    EXPECT_EQ(g.entries[1].second, (std::vector<int32_t>{9}));
    EXPECT_EQ(g.tokens, (std::vector<std::string>{"a", "b"}));
    EXPECT_EQ(g.merges.size(), 1u);
    EXPECT_EQ(g.types, (std::vector<int32_t>{1, 1}));

    // Malformed input
    GoldenFile g2;
    EXPECT_FALSE(GoldenParse("{", &g2));
}

TEST(TokGolden, ParserRejectsMalformed) {
    GoldenFile g;
    EXPECT_FALSE(GoldenParse("{", &g));
    EXPECT_FALSE(GoldenParse(R"({"model":"m",})", &g));
    EXPECT_FALSE(GoldenParse(R"({"model":"m","entries":[{"text":"x","ids":[1]},]})", &g));
    EXPECT_FALSE(GoldenParse(R"({"model":"m","entries":[{"text":"x","ids":[1]}],"tokens":["a",]})", &g));
    size_t bad = 12345;
    EXPECT_FALSE(GoldenParse(R"({"model":"m",})", &g, &bad));
    EXPECT_LT(bad, 15u);
}

TEST(TokGolden, ParserSkipsUnknownKeysAndEmptyIds) {
    // GoldenParseIntArray accepts "[]" as an empty vector
    {
        size_t pos = 0;
        std::string js = "[ ]";
        std::vector<int32_t> out;
        EXPECT_TRUE(GoldenParseIntArray(js, &pos, &out));
        EXPECT_TRUE(out.empty());
        EXPECT_EQ(pos, js.size());
    }
    // GoldenParse skips unknown top-level keys of any type
    {
        GoldenFile g;
        EXPECT_TRUE(GoldenParse(R"({"model":"m","version":1,"flag":true,"note":null,"meta":{"a":[1,"x"],"b":null},"tags":["p","q"]})", &g));
        EXPECT_EQ(g.model, std::string("m"));
        EXPECT_TRUE(g.entries.empty());
    }
    // GoldenParse handles entries with empty ids and unknown inner keys
    {
        GoldenFile g;
        EXPECT_TRUE(GoldenParse(R"({"entries":[{"text":"x","ids":[],"note":1}]})", &g));
        ASSERT_EQ(g.entries.size(), 1u);
        EXPECT_EQ(g.entries[0].first, std::string("x"));
        EXPECT_TRUE(g.entries[0].second.empty());
    }
    // Malformed value (invalid char) still fails
    {
        GoldenFile g;
        EXPECT_FALSE(GoldenParse(R"({"model":"m","bad":@})", &g));
    }
}

TEST(TokGolden, SkipValueRejectsDeepNesting) {
    // 100 nesting levels under an unknown top-level key: GoldenSkipValue must reject depth > 64
    std::string js = std::string("{\"model\":\"m\",\"extra\":") + std::string(100, '[') + std::string(100, ']') + "}";
    GoldenFile g;
    EXPECT_FALSE(GoldenParse(js, &g));
}

TEST(TokGolden, SkipValueAcceptsShallowUnknownKey) {
    // A shallow unknown key is still accepted; known fields are read as in ParserHandlesInlineSample
    GoldenFile g;
    ASSERT_TRUE(GoldenParse(R"({"model":"m","extra":[[[1],[2]],{"a":[true,null]}],"entries":[{"text":"hi","ids":[7]}]})", &g));
    EXPECT_EQ(g.model, std::string("m"));
    ASSERT_EQ(g.entries.size(), 1u);
    EXPECT_EQ(g.entries[0].first, std::string("hi"));
    EXPECT_EQ(g.entries[0].second, (std::vector<int32_t>{7}));
}

// ---- Golden chunk 3: the PC-generated corpus (tests/golden/tokenizer_qwen3.json) ----

TEST(TokGolden, File) {
    GoldenFile g;
    std::string err;
    if (!GoldenLoad(&g, &err)) GTEST_SKIP() << "tests/golden/tokenizer_qwen3.json missing: generate on the PC (see #3721)";
    ASSERT_TRUE(err.empty()) << err;
    EXPECT_FALSE(g.entries.empty());
    for (size_t i = 0; i < g.entries.size(); ++i)
        for (int32_t id : g.entries[i].second) EXPECT_GE(id, 0) << "entry " << i;
}

// Builds the tokenizer from the base weights file of the pack in the directory named by
// RAYLIBGAME_LLM_WEIGHTS_DIR (#3721): <dir>/manifest.txt -> base entry -> Rbm -> Tok_Load.
// Returns false with *err set when the env is unset or the dir has no usable pack.
static bool Tok_LoadFromWeightsEnv(LlmTokenizer* out, std::string* err) {
    const char* dir = std::getenv("RAYLIBGAME_LLM_WEIGHTS_DIR");
    if (!dir || !*dir) { if (err) *err = "RAYLIBGAME_LLM_WEIGHTS_DIR is not set"; return false; }
    std::vector<uint8_t> mfBytes;
    if (!Rbm_ReadFile((std::string(dir) + "/manifest.txt").c_str(), &mfBytes, err)) return false;
    AiManifest m;
    if (!AiManifest_Parse(std::string(mfBytes.begin(), mfBytes.end()), m, *err)) return false;
    const AiManifestEntry* base = AiManifest_Base(m);
    if (!base) { if (err) *err = "manifest.txt names no base entry"; return false; }
    std::vector<uint8_t> bytes;
    if (!Rbm_ReadFile((std::string(dir) + "/" + base->path).c_str(), &bytes, err)) return false;
    RbmFile f;
    if (!Rbm_Parse(bytes.data(), bytes.size(), true, &f, err)) return false;
    return Tok_Load(f, out, err);
}

TEST(TokGolden, EncodeMatches) {
    GoldenFile g;
    std::string err;
    if (!GoldenLoad(&g, &err)) GTEST_SKIP() << "tests/golden/tokenizer_qwen3.json missing: generate on the PC (see #3721)";
    ASSERT_TRUE(err.empty()) << err;
    LlmTokenizer t;
    if (!Tok_LoadFromWeightsEnv(&t, &err)) GTEST_SKIP() << "RAYLIBGAME_LLM_WEIGHTS_DIR: " << err;
    for (size_t i = 0; i < g.entries.size(); ++i) {
        std::vector<int32_t> ids;
        Tok_Encode(t, g.entries[i].first, false, &ids);
        if (ids != g.entries[i].second) {
            size_t k = 0;
            while (k < ids.size() && k < g.entries[i].second.size() && ids[k] == g.entries[i].second[k]) ++k;
            ADD_FAILURE() << "entry " << i << " text=" << g.entries[i].first << ": first difference at "
                          << k << " (expected " << g.entries[i].second.size() << " ids, got " << ids.size() << ")";
            break;   // report only the first differing entry
        }
    }
}

TEST(TokGolden, DecodeRoundTrip) {
    GoldenFile g;
    std::string err;
    if (!GoldenLoad(&g, &err)) GTEST_SKIP() << "tests/golden/tokenizer_qwen3.json missing: generate on the PC (see #3721)";
    ASSERT_TRUE(err.empty()) << err;
    LlmTokenizer t;
    if (!Tok_LoadFromWeightsEnv(&t, &err)) GTEST_SKIP() << "RAYLIBGAME_LLM_WEIGHTS_DIR: " << err;
    for (size_t i = 0; i < g.entries.size(); ++i)
        EXPECT_EQ(Tok_Decode(t, g.entries[i].second), g.entries[i].first) << "entry " << i;
}
#endif // RAYLIBGAME_UNIT_TESTS
