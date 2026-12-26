#pragma once

#include "s0snapshot.h"
#include <cstdint>
#include <vector>

namespace s0pics {

struct Pixel {
    uint8_t r = 0, g = 0, b = 0;
    bool operator==(const Pixel& o) const { return r == o.r && g == o.g && b == o.b; }
};

struct Image {
    int w = 0, h = 0; std::vector<Pixel> px; // row 0 is the top
    const Pixel& at(int x, int y) const { return px[(size_t)y * w + x]; }
    Pixel& at(int x, int y) { return px[(size_t)y * w + x]; }
};

Image TopMap(const s0snap::Snapshot& s, const std::vector<int64_t>* groundUm = nullptr);
bool WritePpm(const char* path, const Image& img); // binary P6, maxval 255

enum class Axis { Row, Column }; // Row: fixed j, x runs over i. Column: fixed i, x runs over j.
Image CrossSection(const s0snap::Snapshot& s, Axis axis, int fixed, const std::vector<int64_t>* groundUm = nullptr);

} // namespace s0pics
