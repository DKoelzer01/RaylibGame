#include "splat.h"
#include <cmath>
#include <cstdint>
#include <cstring>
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

}  // namespace

bool SplatPLYLoad(const void* bytes, size_t byteCount, std::vector<Splat>& out, std::string* err) {
    out.clear();
    if (bytes == nullptr || byteCount < 4 || std::memcmp(bytes, "ply\n", 4) != 0) {
        if (err != nullptr) *err = "not a PLY file";
        return false;
    }

    const uint8_t* data = static_cast<const uint8_t*>(bytes);
    size_t offset = 4;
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

        if (line.rfind("comment ", 0) == 0) continue;
        if (line.rfind("element ", 0) == 0) {
            if (line.rfind("element vertex ", 0) != 0) {
                if (err != nullptr) *err = "unsupported PLY element";
                return false;
            }
            char* end = nullptr;
            long count = std::strtol(line.c_str() + 15, &end, 10);
            if (end == line.c_str() + 15) {
                if (err != nullptr) *err = "unsupported PLY element";
                return false;
            }
            vertexCount = count;
            continue;
        }
        if (line.rfind("property ", 0) == 0) {
            const char* text = line.c_str() + 9;
            char* end = nullptr;
            long typeSize = std::strtol(text, &end, 10);
            if (end == text) {
                if (err != nullptr) *err = "unknown PLY property type";
                return false;
            }
            std::string rest(end);
            size_t space = rest.find(' ');
            if (space == std::string::npos) {
                if (err != nullptr) *err = "unknown PLY property type";
                return false;
            }
            std::string type = rest.substr(0, space);
            int size = 0;
            bool isFloat = false;
            if (type == "float") { size = 4; isFloat = true; }
            else if (type == "double") { size = 8; isFloat = true; }
            else if (type == "uchar" || type == "uint8" || type == "int8") size = 1;
            else if (type == "short" || type == "ushort") size = 2;
            else if (type == "int" || type == "int32" || type == "uint" || type == "uint32") size = 4;
            else {
                if (err != nullptr) *err = "unknown PLY property type";
                return false;
            }
            std::string propName = rest.substr(space + 1);
            while (!propName.empty() && (propName.back() == ' ' || propName.back() == '\t')) {
                propName.pop_back();
            }
            properties.push_back({propName, size, isFloat});
            recordSize += size;
            continue;
        }
        if (line == "format binary_little_endian") {
            formatSeen = true;
            continue;
        }
        if (line == "end_header") {
            headerDone = true;
            continue;
        }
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

    if (byteCount - offset < static_cast<size_t>(vertexCount) * static_cast<size_t>(recordSize)) {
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
        splat.px = static_cast<float>(values[0]);
        splat.py = static_cast<float>(values[1]);
        splat.pz = static_cast<float>(values[2]);
        // PLY scales are log-space: convert to metres with expf().
        splat.sx = ::expf(static_cast<float>(values[3]));
        splat.sy = ::expf(static_cast<float>(values[4]));
        splat.sz = ::expf(static_cast<float>(values[5]));

        // Quaternion is (w, x, y, z); normalise, then quantise each component.
        double length = std::sqrt(values[6] * values[6] + values[7] * values[7] +
                                  values[8] * values[8] + values[9] * values[9]);
        double qw = 0, qx = 0, qy = 0, qz = 0;
        if (length > 0) {
            qw = values[6] / length;
            qx = values[7] / length;
            qy = values[8] / length;
            qz = values[9] / length;
        }
        auto quantise = [](double c) {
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
            double value = 0.5 + 0.28209479 * dc;
            if (value < 0) value = 0;
            if (value > 1) value = 1;
            return static_cast<uint8_t>(std::lround(value * 255.0));
        };
        splat.r = channel(values[10]);
        splat.g = channel(values[11]);
        splat.b = channel(values[12]);

        // Opacity is a logit: sigmoid, then 0..255.
        double sigmoid = 1.0 / (1.0 + std::exp(-values[13]));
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
#endif
