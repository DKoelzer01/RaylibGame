#include "skycube.h"
#include <cstring>

Image CubeStripFromCross(Image cross) {
    const int size = cross.width / 4;
    if (!cross.data || size <= 0 || (size & (size - 1)) || cross.width != size * 4 || cross.height != size * 3
        || cross.format >= PIXELFORMAT_COMPRESSED_DXT1_RGB) return Image{};

    int levels = 1;
    int bytes = GetPixelDataSize(size, size, cross.format) * 6;
    for (int s = size / 2; s > 0; s /= 2, ++levels) bytes += GetPixelDataSize(s, s, cross.format) * 6;
    Image strip{MemAlloc(bytes), size, size * 6, levels, cross.format};

    // Where each face sits in the cross, in faces: +X, -X, +Y, -Y, +Z, -Z (as in raylib's LoadTextureCubemap).
    const int at[6][2] = {{2, 1}, {0, 1}, {1, 0}, {1, 2}, {1, 1}, {3, 1}};
    for (int f = 0; f < 6; ++f) {
        Image face = ImageFromImage(cross, {(float)(at[f][0] * size), (float)(at[f][1] * size), (float)size, (float)size});
        ImageMipmaps(&face);
        const unsigned char* src = (const unsigned char*)face.data;
        unsigned char* dst = (unsigned char*)strip.data;
        for (int s = size; s > 0; s /= 2) {
            const int n = GetPixelDataSize(s, s, cross.format);
            memcpy(dst + n * f, src, n);
            src += n;
            dst += n * 6;
        }
        UnloadImage(face);
    }
    return strip;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

// The upload reads six s*s faces at each level, s halving to 1; the strip must hold exactly those, each face's own.
TEST(SkyCube, StripHoldsSixSquareFacesAtEveryLevel) {
    const int size = 8;
    const int at[6][2] = {{2, 1}, {0, 1}, {1, 0}, {1, 2}, {1, 1}, {3, 1}};
    Image cross = GenImageColor(size * 4, size * 3, BLACK);
    for (int f = 0; f < 6; ++f)
        ImageDrawRectangle(&cross, at[f][0] * size, at[f][1] * size, size, size, Color{(unsigned char)(40 * f), 7, 9, 255});

    Image strip = CubeStripFromCross(cross);
    ASSERT_NE(strip.data, nullptr);
    EXPECT_EQ(strip.width, size);
    EXPECT_EQ(strip.height, size * 6);
    EXPECT_EQ(strip.mipmaps, 4); // 8, 4, 2, 1

    Image copy = ImageCopy(strip); // what LoadTextureCubemap uploads from
    const Color* px = (const Color*)copy.data;
    for (int s = size; s > 0; s /= 2)
        for (int f = 0; f < 6; ++f)
            for (int i = 0; i < s * s; ++i, ++px) ASSERT_NEAR(px->r, 40 * f, 1) << "size " << s << " face " << f;

    UnloadImage(copy);
    UnloadImage(strip);
    UnloadImage(cross);
}

TEST(SkyCube, RejectsAnImageThatIsNotAPowerOfTwoCross) {
    Image wrong = GenImageColor(12, 9, BLACK);
    EXPECT_EQ(CubeStripFromCross(wrong).data, nullptr);
    UnloadImage(wrong);
}
#endif
