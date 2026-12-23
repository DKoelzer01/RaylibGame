#include "splat.h"
#include <cmath>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <string>
#include <vector>

namespace {

// One typed field of a vertex record, in header order.
struct PlyProperty {
    std::string name;
    int typeSize;  // bytes per value: float 4, double 8, uchar/int8 1, short 2, int 4
    bool isFloat;  // true when the PLY type is float or double
};

// Copies the little-endian bytes of a float or double into a double.
double ReadLE(const uint8_t* p, int size) {
    if (size == 4) {
        float f;
        std::memcpy(&f, p, sizeof(float));
        return f;
    }
    double d;
    std::memcpy(&d, p, sizeof(double));
    return d;
}

// Returns v when it is finite, else fallback; guards every PLY-parsed float.
double finiteOr(double v, double fallback) { return std::isfinite(v) ? v : fallback; }
float finiteOr(float v, float fallback) { return std::isfinite(v) ? v : fallback; }
// Log-space scale in metres: non-finite -> -4, finite clamped to [-20, 10], then expf.
float logScale(double v) {
    double s = finiteOr(v, -4.0);
    if (s < -20.0) s = -20.0;
    if (s > 10.0) s = 10.0;
    return ::expf(static_cast<float>(s));
}

}  // namespace

bool SplatPLYLoad(const void* bytes, size_t byteCount, std::vector<Splat>& out, std::string* err) {
    out.clear();
    const uint8_t* data = static_cast<const uint8_t*>(bytes);
    size_t offset = 0;  // past the magic line, which may end in LF or CRLF
    if (data != nullptr && byteCount >= 4 && std::memcmp(data, "ply\n", 4) == 0) offset = 4;
    if (data != nullptr && byteCount >= 5 && std::memcmp(data, "ply\r\n", 5) == 0) offset = 5;
    if (offset == 0) {
        if (err != nullptr) *err = "not a PLY file";
        return false;
    }

    long vertexCount = -1;
    int recordSize = 0;  // bytes per vertex record
    bool headerDone = false;
    bool formatSeen = false;
    std::vector<PlyProperty> properties;

    // Scan ASCII header lines; vertex records start at the byte after end_header.
    while (!headerDone) {
        size_t lineEnd = offset;
        while (lineEnd < byteCount && data[lineEnd] != '\n') ++lineEnd;
        if (lineEnd >= byteCount) {  // header never terminated
            if (err != nullptr) *err = "unsupported PLY format";
            return false;
        }
        size_t textEnd = lineEnd;
        if (textEnd > offset && data[textEnd - 1] == '\r') --textEnd;  // strip CRLF
        std::string line(reinterpret_cast<const char*>(data + offset), textEnd - offset);
        offset = lineEnd + 1;

        const std::string keyword = line.substr(0, line.find_first_of(" \t"));
        if (keyword == "comment" || keyword == "obj_info") continue;
        if (line.rfind("element ", 0) == 0) {
            // A second "element vertex" would silently override the first count.
            if (line.rfind("element vertex ", 0) != 0 || vertexCount >= 0) {
                if (err != nullptr) *err = "unsupported PLY element";
                return false;
            }
            char* end = nullptr;
            long count = std::strtol(line.c_str() + 15, &end, 10);
            const bool noDigits = end == line.c_str() + 15;
            while (*end == ' ' || *end == '\t') ++end;
            // Compared with the line's end, not '\0': the line may hold a NUL byte.
            if (noDigits || end != line.c_str() + line.size() || count < 0) {
                if (err != nullptr) *err = "unsupported PLY element";
                return false;
            }
            vertexCount = count;
            continue;
        }
        if (line.rfind("property ", 0) == 0) {
            if (vertexCount < 0) {  // a property belongs to the element above it
                if (err != nullptr) *err = "unsupported PLY element";
                return false;
            }
            // "property <type> <name>" — type is a named scalar (float, uchar, …).
            const char* text = line.c_str() + 9;
            size_t space = 0;
            while (text[space] != '\0' && text[space] != ' ' && text[space] != '\t') ++space;
            if (text[space] == '\0') {
                if (err != nullptr) *err = "unknown PLY property type";
                return false;
            }
            std::string type(text, space);
            size_t nameStart = space;
            while (text[nameStart] == ' ' || text[nameStart] == '\t') ++nameStart;
            std::string propName(text + nameStart);
            while (!propName.empty() && (propName.back() == ' ' || propName.back() == '\t')) {
                propName.pop_back();
            }
            int size = 0;
            bool isFloat = false;
            if (type == "float" || type == "float32") { size = 4; isFloat = true; }
            else if (type == "double" || type == "float64") { size = 8; isFloat = true; }
            else if (type == "char" || type == "uchar" || type == "int8" || type == "uint8") size = 1;
            else if (type == "short" || type == "ushort" || type == "int16" || type == "uint16") size = 2;
            else if (type == "int" || type == "int32" || type == "uint" || type == "uint32") size = 4;
            else {
                if (err != nullptr) *err = "unknown PLY property type";
                return false;
            }
            properties.push_back({propName, size, isFloat});
            recordSize += size;
            continue;
        }
        if (line == "format binary_little_endian" ||
            line.rfind("format binary_little_endian ", 0) == 0) {
            formatSeen = true;
            continue;
        }
        if (line == "end_header") {
            headerDone = true;
            continue;
        }
        // Skipping it could add a later element's properties to the vertex stride.
        if (err != nullptr) *err = "unsupported PLY format";
        return false;
    }

    if (!formatSeen) {
        if (err != nullptr) *err = "unsupported PLY format";
        return false;
    }
    if (vertexCount < 0) {
        if (err != nullptr) *err = "unsupported PLY element";
        return false;
    }

    // Required scalar fields: each must be float or double, in any header order.
    const char* requiredNames[14] = {"x", "y", "z", "scale_0", "scale_1", "scale_2",
                                     "rot_0", "rot_1", "rot_2", "rot_3", "f_dc_0",
                                     "f_dc_1", "f_dc_2", "opacity"};
    int requiredIndex[14];
    for (int i = 0; i < 14; ++i) {
        requiredIndex[i] = -1;
        for (size_t j = 0; j < properties.size(); ++j) {
            if (properties[j].name == requiredNames[i]) {
                requiredIndex[i] = static_cast<int>(j);
                break;
            }
        }
        if (requiredIndex[i] < 0) {
            if (err != nullptr) *err = std::string("missing PLY property ") + requiredNames[i];
            return false;
        }
        if (!properties[requiredIndex[i]].isFloat) {
            if (err != nullptr) {
                *err = std::string("PLY property ") + requiredNames[i] + " must be float or double";
            }
            return false;
        }
    }

    // Divide instead of multiplying so a huge vertex count cannot overflow size_t.
    if (recordSize <= 0 ||
        static_cast<size_t>(vertexCount) > (byteCount - offset) / static_cast<size_t>(recordSize)) {
        if (err != nullptr) *err = "truncated PLY vertex data";
        return false;
    }

    out.resize(static_cast<size_t>(vertexCount));
    for (long v = 0; v < vertexCount; ++v) {
        const uint8_t* record = data + offset + static_cast<size_t>(v) * static_cast<size_t>(recordSize);
        double values[14] = {0};
        int cursor = 0;  // byte offset of the current field within the record
        for (size_t j = 0; j < properties.size(); ++j) {
            const uint8_t* field = record + cursor;
            int slot = -1;
            for (int i = 0; i < 14; ++i) {
                if (requiredIndex[i] == static_cast<int>(j)) { slot = i; break; }
            }
            if (slot >= 0) values[slot] = ReadLE(field, properties[j].typeSize);
            cursor += properties[j].typeSize;
        }

        Splat splat;
        // PLY positions are already world-relative; no render-origin offset here.
        splat.px = finiteOr(static_cast<float>(values[0]), 0.0f);
        splat.py = finiteOr(static_cast<float>(values[1]), 0.0f);
        splat.pz = finiteOr(static_cast<float>(values[2]), 0.0f);
        // PLY scales are log-space: convert to metres with expf().
        splat.sx = logScale(values[3]);
        splat.sy = logScale(values[4]);
        splat.sz = logScale(values[5]);

        // Quaternion is (w, x, y, z); normalise, then quantise each component.
        double length = std::sqrt(values[6] * values[6] + values[7] * values[7] +
                                  values[8] * values[8] + values[9] * values[9]);
        double qw = 1, qx = 0, qy = 0, qz = 0;
        if (std::isfinite(length) && length > 0) {
            qw = values[6] / length;
            qx = values[7] / length;
            qy = values[8] / length;
            qz = values[9] / length;
        }
        auto quantise = [](double c) {
            if (!std::isfinite(c)) return static_cast<int8_t>(0);
            long q = std::lround(c * 127.0);
            if (q > 127) q = 127;
            if (q < -127) q = -127;
            return static_cast<int8_t>(q);
        };
        splat.qw = quantise(qw);
        splat.qx = quantise(qx);
        splat.qy = quantise(qy);
        splat.qz = quantise(qz);

        // SH DC term to a 0..255 channel: clamp(0.5 + 0.28209479 * f_dc_i) * 255.
        auto channel = [](double dc) {
            double value = 0.5 + 0.28209479 * finiteOr(dc, 0.0);
            if (value < 0) value = 0;
            if (value > 1) value = 1;
            return static_cast<uint8_t>(std::lround(value * 255.0));
        };
        splat.r = channel(values[10]);
        splat.g = channel(values[11]);
        splat.b = channel(values[12]);

        // Opacity is a logit: sigmoid, then 0..255.
        double sigmoid = 1.0 / (1.0 + std::exp(-finiteOr(values[13], 0.0)));
        splat.opacity = static_cast<uint8_t>(std::lround(sigmoid * 255.0));

        out[static_cast<size_t>(v)] = splat;
    }

    return true;
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#3834): the splat layout is the SSBO contract ----
#include <gtest/gtest.h>
#include <cstddef>

TEST(SplatPLY, LayoutIs32BytesPacked) {
    EXPECT_EQ(sizeof(Splat), 32u);
    EXPECT_EQ(offsetof(Splat, sx), 12u);
    EXPECT_EQ(offsetof(Splat, qw), 24u);
    EXPECT_EQ(offsetof(Splat, r), 28u);
    EXPECT_EQ(offsetof(Splat, opacity), 31u);
}

static const std::vector<std::string> kSplatProps = {
    "x", "y", "z", "scale_0", "scale_1", "scale_2",
    "rot_0", "rot_1", "rot_2", "rot_3",
    "f_dc_0", "f_dc_1", "f_dc_2", "opacity"};

// Builds a binary little-endian PLY blob from header properties and vertex rows.
// Each float in each row is written as 4 little-endian bytes (native float memcpy).
static std::string MakeSplatPly(const std::vector<std::string>& props,
                                const std::vector<std::vector<float>>& rows) {
    std::string blob;
    blob += "ply\n";
    blob += "format binary_little_endian 1.0\n";
    blob += "element vertex " + std::to_string(rows.size()) + "\n";
    for (const auto& name : props) {
        blob += "property float " + name + "\n";
    }
    blob += "end_header\n";
    for (const auto& row : rows) {
        for (float v : row) {
            const uint8_t* bytes = reinterpret_cast<const uint8_t*>(&v);
            blob.append(reinterpret_cast<const char*>(bytes), sizeof(float));
        }
    }
    return blob;
}

TEST(SplatPLY, LoadsValidBlob) {
    std::vector<float> row0 = {1, 2, 3, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0};
    std::vector<float> row1 = {-4.5f, 0.25f, 100, log(2), log(2), log(2), 0, 1, 0, 0, 1, -1, 2, 100};
    std::string blob = MakeSplatPly(kSplatProps, {row0, row1});

    std::vector<Splat> out;
    std::string err;
    ASSERT_TRUE(SplatPLYLoad(blob.data(), blob.size(), out, &err)) << err;
    ASSERT_EQ(out.size(), 2u);

    // row0: position (1,2,3), scale=exp(0)=1, quaternion (1,0,0,0), colour white, opacity 0.5*255=128.
    EXPECT_FLOAT_EQ(out[0].px, 1.0f);
    EXPECT_FLOAT_EQ(out[0].py, 2.0f);
    EXPECT_FLOAT_EQ(out[0].pz, 3.0f);
    EXPECT_NEAR(out[0].sx, 1.0f, 1e-6f);
    EXPECT_NEAR(out[0].sy, 1.0f, 1e-6f);
    EXPECT_NEAR(out[0].sz, 1.0f, 1e-6f);
    EXPECT_EQ(out[0].qw, 127);
    EXPECT_EQ(out[0].qx, 0);
    EXPECT_EQ(out[0].qy, 0);
    EXPECT_EQ(out[0].qz, 0);
    EXPECT_EQ(out[0].r, 128);
    EXPECT_EQ(out[0].g, 128);
    EXPECT_EQ(out[0].b, 128);
    EXPECT_EQ(out[0].opacity, 128);

    // row1: position (-4.5,0.25,100), scale=exp(log(2))=2, quaternion (0,1,0,0),
    // colour from DC terms, opacity sigmoid(100)*255=255.
    EXPECT_FLOAT_EQ(out[1].px, -4.5f);
    EXPECT_FLOAT_EQ(out[1].py, 0.25f);
    EXPECT_FLOAT_EQ(out[1].pz, 100.0f);
    EXPECT_NEAR(out[1].sx, 2.0f, 1e-6f);
    EXPECT_EQ(out[1].qw, 0);
    EXPECT_EQ(out[1].qx, 127);
    EXPECT_EQ(out[1].qy, 0);
    EXPECT_EQ(out[1].qz, 0);
    EXPECT_EQ(out[1].r, 199);
    EXPECT_EQ(out[1].g, 56);
    EXPECT_EQ(out[1].b, 255);
    EXPECT_EQ(out[1].opacity, 255);
}

TEST(SplatPLY, TruncatedBlobFails) {
    std::vector<float> row0 = {1, 2, 3, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0};
    std::vector<float> row1 = {-4.5f, 0.25f, 100, log(2), log(2), log(2), 0, 1, 0, 0, 1, -1, 2, 100};
    std::string blob = MakeSplatPly(kSplatProps, {row0, row1});

    // Case a: truncate mid second record (10 bytes short of the full blob).
    {
        std::vector<Splat> out;
        std::string err;
        size_t byteCount = blob.size() - 10;
        EXPECT_FALSE(SplatPLYLoad(blob.data(), byteCount, out, &err));
        EXPECT_TRUE(out.empty());
        EXPECT_FALSE(err.empty());
    }
    // Case b: stop at end_header, so no vertex data bytes are present.
    {
        std::vector<Splat> out;
        std::string err;
        size_t h = blob.find("end_header\n") + 11;
        EXPECT_FALSE(SplatPLYLoad(blob.data(), h, out, &err));
        EXPECT_TRUE(out.empty());
        EXPECT_FALSE(err.empty());
    }
}

TEST(SplatPLY, WrongPropertySetFails) {
    std::vector<float> row0 = {1, 2, 3, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0};
    std::string base = MakeSplatPly(kSplatProps, {row0});

    // Case a: rename the required "opacity" property to "alpha" (unknown name).
    {
        std::string blob = base;
        size_t pos = blob.find("property float opacity");
        blob.replace(pos, std::string("property float opacity").size(),
                     "property float alpha");
        std::vector<Splat> out;
        std::string err;
        EXPECT_FALSE(SplatPLYLoad(blob.data(), blob.size(), out, &err));
        EXPECT_TRUE(out.empty());
        EXPECT_FALSE(err.empty());
    }
    // Case b: change format to ascii, which the loader does not support.
    {
        std::string blob = base;
        size_t pos = blob.find("format binary_little_endian 1.0");
        blob.replace(pos, std::string("format binary_little_endian 1.0").size(),
                     "format ascii 1.0");
        std::vector<Splat> out;
        std::string err;
        EXPECT_FALSE(SplatPLYLoad(blob.data(), blob.size(), out, &err));
        EXPECT_TRUE(out.empty());
        EXPECT_FALSE(err.empty());
    }
    // Case c: wrong magic bytes ("PLY\n" instead of "ply\n").
    {
        std::string blob = base;
        size_t pos = blob.find("ply\n");
        blob.replace(pos, 4, "PLY\n");
        std::vector<Splat> out;
        std::string err;
        EXPECT_FALSE(SplatPLYLoad(blob.data(), blob.size(), out, &err));
        EXPECT_TRUE(out.empty());
        EXPECT_FALSE(err.empty());
    }
}

TEST(SplatPLY, RejectsFormatSuffixAndHugeCount) {
    std::vector<float> row0 = {1, 2, 3, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0};
    std::string base = MakeSplatPly(kSplatProps, {row0});
    {   // "binary_little_endian_foo" must not pass the format check.
        std::string blob = base;
        blob.replace(blob.find("binary_little_endian 1.0"), 24, "binary_little_endian_foo");
        std::vector<Splat> out;
        std::string err;
        EXPECT_FALSE(SplatPLYLoad(blob.data(), blob.size(), out, &err));
        EXPECT_FALSE(err.empty());
    }
    {   // count * recordSize would wrap size_t; must fail cleanly, not allocate.
        std::string blob = base;
        blob.replace(blob.find("element vertex 1"), 16, "element vertex 9223372036854775807");
        std::vector<Splat> out;
        std::string err;
        EXPECT_FALSE(SplatPLYLoad(blob.data(), blob.size(), out, &err));
        EXPECT_TRUE(out.empty());
        EXPECT_FALSE(err.empty());
    }
}

TEST(SplatPLY, NonFiniteInputs) {
    const float nan = std::nanf("");
    const float inf = HUGE_VALF;
    {   // a: non-finite positions fall back to 0.
        std::vector<float> row = {nan, -inf, inf, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0};
        std::string blob = MakeSplatPly(kSplatProps, {row});
        std::vector<Splat> out;
        std::string err;
        ASSERT_TRUE(SplatPLYLoad(blob.data(), blob.size(), out, &err)) << err;
        ASSERT_EQ(out.size(), 1u);
        EXPECT_TRUE(std::isfinite(out[0].px));
        EXPECT_TRUE(std::isfinite(out[0].py));
        EXPECT_TRUE(std::isfinite(out[0].pz));
        EXPECT_TRUE(std::isfinite(out[0].sx));
        EXPECT_TRUE(std::isfinite(out[0].sy));
        EXPECT_TRUE(std::isfinite(out[0].sz));
        EXPECT_FLOAT_EQ(out[0].px, 0.0f);
        EXPECT_FLOAT_EQ(out[0].py, 0.0f);
        EXPECT_FLOAT_EQ(out[0].pz, 0.0f);
    }
    {   // b: non-finite log-scales fall back to -4, so expf(-4) metres.
        std::vector<float> row = {0, 0, 0, inf, -inf, nan, 1, 0, 0, 0, 0, 0, 0, 0};
        std::string blob = MakeSplatPly(kSplatProps, {row});
        std::vector<Splat> out;
        std::string err;
        ASSERT_TRUE(SplatPLYLoad(blob.data(), blob.size(), out, &err)) << err;
        ASSERT_EQ(out.size(), 1u);
        EXPECT_TRUE(std::isfinite(out[0].px));
        EXPECT_TRUE(std::isfinite(out[0].py));
        EXPECT_TRUE(std::isfinite(out[0].pz));
        EXPECT_TRUE(std::isfinite(out[0].sx));
        EXPECT_TRUE(std::isfinite(out[0].sy));
        EXPECT_TRUE(std::isfinite(out[0].sz));
        EXPECT_NEAR(out[0].sx, ::expf(-4.0f), 1e-6f);
        EXPECT_NEAR(out[0].sy, ::expf(-4.0f), 1e-6f);
        EXPECT_NEAR(out[0].sz, ::expf(-4.0f), 1e-6f);
    }
    {   // c: zero-length quaternion keeps the identity rotation.
        std::vector<float> row = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        std::string blob = MakeSplatPly(kSplatProps, {row});
        std::vector<Splat> out;
        std::string err;
        ASSERT_TRUE(SplatPLYLoad(blob.data(), blob.size(), out, &err)) << err;
        ASSERT_EQ(out.size(), 1u);
        EXPECT_TRUE(std::isfinite(out[0].px));
        EXPECT_TRUE(std::isfinite(out[0].py));
        EXPECT_TRUE(std::isfinite(out[0].pz));
        EXPECT_TRUE(std::isfinite(out[0].sx));
        EXPECT_TRUE(std::isfinite(out[0].sy));
        EXPECT_TRUE(std::isfinite(out[0].sz));
        EXPECT_EQ(out[0].qw, 127);
        EXPECT_EQ(out[0].qx, 0);
        EXPECT_EQ(out[0].qy, 0);
        EXPECT_EQ(out[0].qz, 0);
    }
    {   // d: non-finite rotations quantise to the identity, never UB from lround.
        std::vector<float> row = {0, 0, 0, 0, 0, 0, nan, nan, nan, nan, 0, 0, 0, 0};
        std::string blob = MakeSplatPly(kSplatProps, {row});
        std::vector<Splat> out;
        std::string err;
        ASSERT_TRUE(SplatPLYLoad(blob.data(), blob.size(), out, &err)) << err;
        ASSERT_EQ(out.size(), 1u);
        EXPECT_TRUE(std::isfinite(out[0].px));
        EXPECT_TRUE(std::isfinite(out[0].py));
        EXPECT_TRUE(std::isfinite(out[0].pz));
        EXPECT_TRUE(std::isfinite(out[0].sx));
        EXPECT_TRUE(std::isfinite(out[0].sy));
        EXPECT_TRUE(std::isfinite(out[0].sz));
        EXPECT_EQ(out[0].qw, 127);
        EXPECT_EQ(out[0].qx, 0);
        EXPECT_EQ(out[0].qy, 0);
        EXPECT_EQ(out[0].qz, 0);
    }
    {   // e: non-finite DC terms fall back to mid grey, opacity to 0.5.
        std::vector<float> row = {1, 2, 3, 0, 0, 0, 1, 0, 0, 0, nan, 0, 0, nan};
        std::string blob = MakeSplatPly(kSplatProps, {row});
        std::vector<Splat> out;
        std::string err;
        ASSERT_TRUE(SplatPLYLoad(blob.data(), blob.size(), out, &err)) << err;
        ASSERT_EQ(out.size(), 1u);
        EXPECT_TRUE(std::isfinite(out[0].px));
        EXPECT_TRUE(std::isfinite(out[0].py));
        EXPECT_TRUE(std::isfinite(out[0].pz));
        EXPECT_TRUE(std::isfinite(out[0].sx));
        EXPECT_TRUE(std::isfinite(out[0].sy));
        EXPECT_TRUE(std::isfinite(out[0].sz));
        EXPECT_EQ(out[0].opacity, 128);
        EXPECT_EQ(out[0].r, 128);
        EXPECT_EQ(out[0].g, 128);
        EXPECT_EQ(out[0].b, 128);
    }
}

static const std::vector<float> kPlainRow = {1, 2, 3, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0};

static std::string ReplaceOnce(std::string text, const std::string& from, const std::string& to) {
    size_t pos = text.find(from);
    EXPECT_NE(pos, std::string::npos) << from;
    if (pos != std::string::npos) text.replace(pos, from.size(), to);
    return text;
}

// Expects a failed load with an empty output and the given reason.
static void ExpectPlyError(const std::string& blob, const std::string& reason) {
    std::vector<Splat> out(1);
    std::string err;
    EXPECT_FALSE(SplatPLYLoad(blob.data(), blob.size(), out, &err));
    EXPECT_TRUE(out.empty());
    EXPECT_EQ(err, reason);
}

TEST(SplatPLY, AcceptsCrlfHeader) {
    std::string blob = MakeSplatPly(kSplatProps, {kPlainRow});
    const size_t headerEnd = blob.find("end_header\n") + 11;
    std::string crlf;
    for (size_t i = 0; i < headerEnd; ++i) {
        if (blob[i] == '\n') crlf += '\r';
        crlf += blob[i];
    }
    crlf += blob.substr(headerEnd);

    std::vector<Splat> out;
    std::string err;
    ASSERT_TRUE(SplatPLYLoad(crlf.data(), crlf.size(), out, &err)) << err;
    ASSERT_EQ(out.size(), 1u);
    EXPECT_FLOAT_EQ(out[0].px, 1.0f);
    EXPECT_FLOAT_EQ(out[0].pz, 3.0f);
}

TEST(SplatPLY, MissingEndHeaderFails) {
    std::string blob = MakeSplatPly(kSplatProps, {kPlainRow});
    ExpectPlyError(ReplaceOnce(blob, "end_header\n", ""), "unsupported PLY format");
    ExpectPlyError(blob.substr(0, blob.find("end_header")), "unsupported PLY format");
}

TEST(SplatPLY, PropertyTypes) {
    std::string base = MakeSplatPly(kSplatProps, {kPlainRow});
    ExpectPlyError(ReplaceOnce(base, "float opacity", "half opacity"), "unknown PLY property type");
    ExpectPlyError(ReplaceOnce(base, "float opacity", "list uchar int opacity"),
                   "unknown PLY property type");
    ExpectPlyError(ReplaceOnce(base, "float opacity", "uchar opacity"),
                   "PLY property opacity must be float or double");

    // Every standard scalar name is skipped by its size; the sized float aliases load.
    std::string extra;
    size_t extraBytes = 0;
    const std::pair<const char*, size_t> types[] = {
        {"char", 1},  {"uchar", 1},  {"int8", 1},  {"uint8", 1},  {"short", 2}, {"ushort", 2},
        {"int16", 2}, {"uint16", 2}, {"int", 4},   {"uint", 4},   {"int32", 4}, {"uint32", 4},
        {"float64", 8}};
    for (const auto& t : types) {
        extra += std::string("property ") + t.first + " skip_" + t.first + "\n";
        extraBytes += t.second;
    }
    std::string blob = ReplaceOnce(base, "property float x\n", extra + "property float32 x\n");
    blob.insert(blob.find("end_header\n") + 11, std::string(extraBytes, '\x7f'));
    std::vector<Splat> out;
    std::string err;
    ASSERT_TRUE(SplatPLYLoad(blob.data(), blob.size(), out, &err)) << err;
    ASSERT_EQ(out.size(), 1u);
    EXPECT_FLOAT_EQ(out[0].px, 1.0f);
    EXPECT_FLOAT_EQ(out[0].pz, 3.0f);
}

TEST(SplatPLY, ElementOrderAndCounts) {
    std::string base = MakeSplatPly(kSplatProps, {kPlainRow});
    const std::string element = "element vertex 1\n";
    const char* reason = "unsupported PLY element";

    ExpectPlyError(ReplaceOnce(base, element, ""), reason);
    ExpectPlyError(ReplaceOnce(ReplaceOnce(base, element, ""), "end_header\n",
                               element + "end_header\n"), reason);
    ExpectPlyError(ReplaceOnce(base, element, element + element), reason);
    ExpectPlyError(ReplaceOnce(base, element, "element face 1\n" + element), reason);
    // A later valid count must not override a negative one.
    ExpectPlyError(ReplaceOnce(base, element, "element vertex -1\n" + element), reason);
    ExpectPlyError(ReplaceOnce(base, element, std::string("element vertex 1") + '\0' + "\n"), reason);
    ExpectPlyError(ReplaceOnce(base, "end_header\n", "element face 0\nend_header\n"), reason);
    for (const char* count : {"", "x", "1x", "1.5", "-1"}) {
        SCOPED_TRACE(count);
        ExpectPlyError(ReplaceOnce(base, element, std::string("element vertex ") + count + "\n"), reason);
    }
    ExpectPlyError(ReplaceOnce(base, element, "element vertex 2\n"), "truncated PLY vertex data");

    std::vector<Splat> out(1);
    std::string err;
    std::string none = ReplaceOnce(base, element, "element vertex 0 \n");
    EXPECT_TRUE(SplatPLYLoad(none.data(), none.size(), out, &err)) << err;
    EXPECT_TRUE(out.empty());
}

TEST(SplatPLY, UnrecognisedHeaderLines) {
    const std::string base = MakeSplatPly(kSplatProps, {kPlainRow});
    for (const char* line : {"element\tface 1", "  element face 1", " property float extra",
                             "commentary", "bogus", ""}) {
        SCOPED_TRACE(line);
        ExpectPlyError(ReplaceOnce(base, "end_header\n", std::string(line) + "\nend_header\n"),
                       "unsupported PLY format");
    }

    const std::string blob = ReplaceOnce(
        base, "end_header\n", "comment\ncomment\ta b\r\nobj_info made by a test\nend_header\n");
    std::vector<Splat> out;
    std::string err;
    ASSERT_TRUE(SplatPLYLoad(blob.data(), blob.size(), out, &err)) << err;
    ASSERT_EQ(out.size(), 1u);
    EXPECT_FLOAT_EQ(out[0].px, 1.0f);
}

TEST(SplatPLY, NonFiniteDoubleProperty) {
    std::vector<float> row = kPlainRow;
    row.erase(row.begin());  // x is written separately, as a double
    std::string blob = ReplaceOnce(MakeSplatPly(kSplatProps, {row}), "float x\n", "double x\n");
    // A finite double too large for float, then the 13 floats.
    const double huge = 1e300;
    blob.insert(blob.find("end_header\n") + 11,
                std::string(reinterpret_cast<const char*>(&huge), sizeof(huge)));

    std::vector<Splat> out;
    std::string err;
    ASSERT_TRUE(SplatPLYLoad(blob.data(), blob.size(), out, &err)) << err;
    ASSERT_EQ(out.size(), 1u);
    EXPECT_FLOAT_EQ(out[0].px, 0.0f);
    EXPECT_FLOAT_EQ(out[0].py, 2.0f);
}
#endif
