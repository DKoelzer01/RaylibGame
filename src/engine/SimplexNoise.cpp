/**
 * @file    SimplexNoise.cpp
 * @brief   A Perlin Simplex Noise C++ Implementation (1D, 2D, 3D).
 *
 * Copyright (c) 2014-2018 Sebastien Rombauts (sebastien.rombauts@gmail.com)
 *
 * This C++ implementation is based on the speed-improved Java version 2012-03-09
 * by Stefan Gustavson (original Java source code in the public domain).
 * http://webstaff.itn.liu.se/~stegu/simplexnoise/SimplexNoise.java:
 * - Based on example code by Stefan Gustavson (stegu@itn.liu.se).
 * - Optimisations by Peter Eastman (peastman@drizzle.stanford.edu).
 * - Better rank ordering method by Stefan Gustavson in 2012.
 *
 * This implementation is "Simplex Noise" as presented by
 * Ken Perlin at a relatively obscure and not often cited course
 * session "Real-Time Shading" at Siggraph 2001 (before real
 * time shading actually took on), under the title "hardware noise".
 * The 3D function is numerically equivalent to his Java reference
 * code available in the PDF course notes, although I re-implemented
 * it from scratch to get more readable code. The 1D, 2D and 4D cases
 * were implemented from scratch by me from Ken Perlin's text.
 *
 * Distributed under the MIT License (MIT) (See accompanying file LICENSE.txt
 * or copy at http://opensource.org/licenses/MIT)
 */

#include "SimplexNoise.h"

#include <cstdint>  // int32_t/uint8_t
#include <emmintrin.h> // SSE2: noise4

/**
 * Computes the largest integer value not greater than the float one
 *
 * This method is faster than using (int32_t)std::floor(fp).
 *
 * I measured it to be approximately twice as fast:
 *  float:  ~18.4ns instead of ~39.6ns on an AMD APU),
 *  double: ~20.6ns instead of ~36.6ns on an AMD APU),
 * Reference: http://www.codeproject.com/Tips/700780/Fast-floor-ceiling-functions
 *
 * @param[in] fp    float input value
 *
 * @return largest integer value not greater than fp
 */
static inline int32_t fastfloor(float fp) {
    int32_t i = static_cast<int32_t>(fp);
    return (fp < i) ? (i - 1) : (i);
}

/**
 * Permutation table. This is just a random jumble of all numbers 0-255.
 *
 * This produce a repeatable pattern of 256, but Ken Perlin stated
 * that it is not a problem for graphic texture as the noise features disappear
 * at a distance far enough to be able to see a repeatable pattern of 256.
 *
 * This needs to be exactly the same for all instances on all platforms,
 * so it's easiest to just keep it as static explicit data.
 * This also removes the need for any initialisation of this class.
 *
 * Note that making this an uint32_t[] instead of a uint8_t[] might make the
 * code run faster on platforms with a high penalty for unaligned single
 * byte addressing. Intel x86 is generally single-byte-friendly, but
 * some other CPUs are faster with 4-aligned reads.
 * However, a char[] is smaller, which avoids cache trashing, and that
 * is probably the most important aspect on most architectures.
 * This array is accessed a *lot* by the noise functions.
 * A vector-valued noise over 3D accesses it 96 times, and a
 * float-valued 4D noise 64 times. We want this to fit in the cache!
 */
static const uint8_t perm[256] = {
    151, 160, 137, 91, 90, 15,
    131, 13, 201, 95, 96, 53, 194, 233, 7, 225, 140, 36, 103, 30, 69, 142, 8, 99, 37, 240, 21, 10, 23,
    190, 6, 148, 247, 120, 234, 75, 0, 26, 197, 62, 94, 252, 219, 203, 117, 35, 11, 32, 57, 177, 33,
    88, 237, 149, 56, 87, 174, 20, 125, 136, 171, 168, 68, 175, 74, 165, 71, 134, 139, 48, 27, 166,
    77, 146, 158, 231, 83, 111, 229, 122, 60, 211, 133, 230, 220, 105, 92, 41, 55, 46, 245, 40, 244,
    102, 143, 54, 65, 25, 63, 161, 1, 216, 80, 73, 209, 76, 132, 187, 208, 89, 18, 169, 200, 196,
    135, 130, 116, 188, 159, 86, 164, 100, 109, 198, 173, 186, 3, 64, 52, 217, 226, 250, 124, 123,
    5, 202, 38, 147, 118, 126, 255, 82, 85, 212, 207, 206, 59, 227, 47, 16, 58, 17, 182, 189, 28, 42,
    223, 183, 170, 213, 119, 248, 152, 2, 44, 154, 163, 70, 221, 153, 101, 155, 167, 43, 172, 9,
    129, 22, 39, 253, 19, 98, 108, 110, 79, 113, 224, 232, 178, 185, 112, 104, 218, 246, 97, 228,
    251, 34, 242, 193, 238, 210, 144, 12, 191, 179, 162, 241, 81, 51, 145, 235, 249, 14, 239, 107,
    49, 192, 214, 31, 181, 199, 106, 157, 184, 84, 204, 176, 115, 121, 50, 45, 127, 4, 150, 254,
    138, 236, 205, 93, 222, 114, 67, 29, 24, 72, 243, 141, 128, 195, 78, 66, 215, 61, 156, 180
};

/**
 * Helper function to hash an integer using the above permutation table
 *
 *  This inline function costs around 1ns, and is called N+1 times for a noise of N dimension.
 *
 *  Using a real hash function would be better to improve the "repeatability of 256" of the above permutation table,
 * but fast integer Hash functions uses more time and have bad random properties.
 *
 * @param[in] i Integer value to hash
 *
 * @return 8-bits hashed value
 */
static inline uint8_t hash(int32_t i) {
    return perm[static_cast<uint8_t>(i)];
}

/* NOTE Gradient table to test if lookup-table are more efficient than calculs
static const float gradients1D[16] = {
        -8.f, -7.f, -6.f, -5.f, -4.f, -3.f, -2.f, -1.f,
         1.f,  2.f,  3.f,  4.f,  5.f,  6.f,  7.f,  8.f
};
*/

/**
 * Helper function to compute gradients-dot-residual vectors (1D)
 *
 * @note that these generate gradients of more than unit length. To make
 * a close match with the value range of classic Perlin noise, the final
 * noise values need to be rescaled to fit nicely within [-1,1].
 * (The simplex noise functions as such also have different scaling.)
 * Note also that these noise functions are the most practical and useful
 * signed version of Perlin noise.
 *
 * @param[in] hash  hash value
 * @param[in] x     distance to the corner
 *
 * @return gradient value
 */
static float grad(int32_t hash, float x) {
    const int32_t h = hash & 0x0F;  // Convert low 4 bits of hash code
    float grad = 1.0f + (h & 7);    // Gradient value 1.0, 2.0, ..., 8.0
    if ((h & 8) != 0) grad = -grad; // Set a random sign for the gradient
//  float grad = gradients1D[h];    // NOTE : Test of Gradient look-up table instead of the above
    return (grad * x);              // Multiply the gradient with the distance
}

/**
 * Helper functions to compute gradients-dot-residual vectors (2D)
 *
 * @param[in] hash  hash value
 * @param[in] x     x coord of the distance to the corner
 * @param[in] y     y coord of the distance to the corner
 *
 * @return gradient value
 */
static float grad(int32_t hash, float x, float y) {
    const int32_t h = hash & 0x3F;  // Convert low 3 bits of hash code
    const float u = h < 4 ? x : y;  // into 8 simple gradient directions,
    const float v = h < 4 ? y : x;
    return ((h & 1) ? -u : u) + ((h & 2) ? -2.0f * v : 2.0f * v); // and compute the dot product with (x,y).
}

/**
 * Helper functions to compute gradients-dot-residual vectors (3D)
 *
 * @param[in] hash  hash value
 * @param[in] x     x coord of the distance to the corner
 * @param[in] y     y coord of the distance to the corner
 * @param[in] z     z coord of the distance to the corner
 *
 * @return gradient value
 */
static float grad(int32_t hash, float x, float y, float z) {
    int h = hash & 15;     // Convert low 4 bits of hash code into 12 simple
    float u = h < 8 ? x : y; // gradient directions, and compute dot product.
    float v = h < 4 ? y : h == 12 || h == 14 ? x : z; // Fix repeats at h = 12 to 15
    return ((h & 1) ? -u : u) + ((h & 2) ? -v : v);
}

/**
 * 1D Perlin simplex noise
 *
 *  Takes around 74ns on an AMD APU.
 *
 * @param[in] x float coordinate
 *
 * @return Noise value in the range[-1; 1], value of 0 on all integer coordinates.
 */
float SimplexNoise::noise(float x) {
    float n0, n1;   // Noise contributions from the two "corners"

    // No need to skew the input space in 1D

    // Corners coordinates (nearest integer values):
    int32_t i0 = fastfloor(x);
    int32_t i1 = i0 + 1;
    // Distances to corners (between 0 and 1):
    float x0 = x - i0;
    float x1 = x0 - 1.0f;

    // Calculate the contribution from the first corner
    float t0 = 1.0f - x0*x0;
//  if(t0 < 0.0f) t0 = 0.0f; // not possible
    t0 *= t0;
    n0 = t0 * t0 * grad(hash(i0), x0);

    // Calculate the contribution from the second corner
    float t1 = 1.0f - x1*x1;
//  if(t1 < 0.0f) t1 = 0.0f; // not possible
    t1 *= t1;
    n1 = t1 * t1 * grad(hash(i1), x1);

    // The maximum value of this noise is 8*(3/4)^4 = 2.53125
    // A factor of 0.395 scales to fit exactly within [-1,1]
    return 0.395f * (n0 + n1);
}

/**
 * 2D Perlin simplex noise
 *
 *  Takes around 150ns on an AMD APU.
 *
 * @param[in] x float coordinate
 * @param[in] y float coordinate
 *
 * @return Noise value in the range[-1; 1], value of 0 on all integer coordinates.
 */
float SimplexNoise::noise(float x, float y) {
    float n0, n1, n2;   // Noise contributions from the three corners

    // Skewing/Unskewing factors for 2D
    static const float F2 = 0.366025403f;  // F2 = (sqrt(3) - 1) / 2
    static const float G2 = 0.211324865f;  // G2 = (3 - sqrt(3)) / 6   = F2 / (1 + 2 * K)

    // Skew the input space to determine which simplex cell we're in
    const float s = (x + y) * F2;  // Hairy factor for 2D
    const float xs = x + s;
    const float ys = y + s;
    const int32_t i = fastfloor(xs);
    const int32_t j = fastfloor(ys);

    // Unskew the cell origin back to (x,y) space
    const float t = static_cast<float>(i + j) * G2;
    const float X0 = i - t;
    const float Y0 = j - t;
    const float x0 = x - X0;  // The x,y distances from the cell origin
    const float y0 = y - Y0;

    // For the 2D case, the simplex shape is an equilateral triangle.
    // Determine which simplex we are in.
    int32_t i1, j1;  // Offsets for second (middle) corner of simplex in (i,j) coords
    if (x0 > y0) {   // lower triangle, XY order: (0,0)->(1,0)->(1,1)
        i1 = 1;
        j1 = 0;
    } else {   // upper triangle, YX order: (0,0)->(0,1)->(1,1)
        i1 = 0;
        j1 = 1;
    }

    // A step of (1,0) in (i,j) means a step of (1-c,-c) in (x,y), and
    // a step of (0,1) in (i,j) means a step of (-c,1-c) in (x,y), where
    // c = (3-sqrt(3))/6

    const float x1 = x0 - i1 + G2;            // Offsets for middle corner in (x,y) unskewed coords
    const float y1 = y0 - j1 + G2;
    const float x2 = x0 - 1.0f + 2.0f * G2;   // Offsets for last corner in (x,y) unskewed coords
    const float y2 = y0 - 1.0f + 2.0f * G2;

    // Work out the hashed gradient indices of the three simplex corners
    const int gi0 = hash(i + hash(j));
    const int gi1 = hash(i + i1 + hash(j + j1));
    const int gi2 = hash(i + 1 + hash(j + 1));

    // Calculate the contribution from the first corner
    float t0 = 0.5f - x0*x0 - y0*y0;
    if (t0 < 0.0f) {
        n0 = 0.0f;
    } else {
        t0 *= t0;
        n0 = t0 * t0 * grad(gi0, x0, y0);
    }

    // Calculate the contribution from the second corner
    float t1 = 0.5f - x1*x1 - y1*y1;
    if (t1 < 0.0f) {
        n1 = 0.0f;
    } else {
        t1 *= t1;
        n1 = t1 * t1 * grad(gi1, x1, y1);
    }

    // Calculate the contribution from the third corner
    float t2 = 0.5f - x2*x2 - y2*y2;
    if (t2 < 0.0f) {
        n2 = 0.0f;
    } else {
        t2 *= t2;
        n2 = t2 * t2 * grad(gi2, x2, y2);
    }

    // Add contributions from each corner to get the final noise value.
    // The result is scaled to return values in the interval [-1,1].
    return 45.23065f * (n0 + n1 + n2);
}


/**
 * 3D Perlin simplex noise
 *
 * @param[in] x float coordinate
 * @param[in] y float coordinate
 * @param[in] z float coordinate
 *
 * @return Noise value in the range[-1; 1], value of 0 on all integer coordinates.
 */
float SimplexNoise::noise(float x, float y, float z) {
    float n0, n1, n2, n3; // Noise contributions from the four corners

    // Skewing/Unskewing factors for 3D
    static const float F3 = 1.0f / 3.0f;
    static const float G3 = 1.0f / 6.0f;

    // Skew the input space to determine which simplex cell we're in
    float s = (x + y + z) * F3; // Very nice and simple skew factor for 3D
    int i = fastfloor(x + s);
    int j = fastfloor(y + s);
    int k = fastfloor(z + s);
    float t = (i + j + k) * G3;
    float X0 = i - t; // Unskew the cell origin back to (x,y,z) space
    float Y0 = j - t;
    float Z0 = k - t;
    float x0 = x - X0; // The x,y,z distances from the cell origin
    float y0 = y - Y0;
    float z0 = z - Z0;

    // For the 3D case, the simplex shape is a slightly irregular tetrahedron.
    // Determine which simplex we are in.
    int i1, j1, k1; // Offsets for second corner of simplex in (i,j,k) coords
    int i2, j2, k2; // Offsets for third corner of simplex in (i,j,k) coords
    if (x0 >= y0) {
        if (y0 >= z0) {
            i1 = 1; j1 = 0; k1 = 0; i2 = 1; j2 = 1; k2 = 0; // X Y Z order
        } else if (x0 >= z0) {
            i1 = 1; j1 = 0; k1 = 0; i2 = 1; j2 = 0; k2 = 1; // X Z Y order
        } else {
            i1 = 0; j1 = 0; k1 = 1; i2 = 1; j2 = 0; k2 = 1; // Z X Y order
        }
    } else { // x0<y0
        if (y0 < z0) {
            i1 = 0; j1 = 0; k1 = 1; i2 = 0; j2 = 1; k2 = 1; // Z Y X order
        } else if (x0 < z0) {
            i1 = 0; j1 = 1; k1 = 0; i2 = 0; j2 = 1; k2 = 1; // Y Z X order
        } else {
            i1 = 0; j1 = 1; k1 = 0; i2 = 1; j2 = 1; k2 = 0; // Y X Z order
        }
    }

    // A step of (1,0,0) in (i,j,k) means a step of (1-c,-c,-c) in (x,y,z),
    // a step of (0,1,0) in (i,j,k) means a step of (-c,1-c,-c) in (x,y,z), and
    // a step of (0,0,1) in (i,j,k) means a step of (-c,-c,1-c) in (x,y,z), where
    // c = 1/6.
    float x1 = x0 - i1 + G3; // Offsets for second corner in (x,y,z) coords
    float y1 = y0 - j1 + G3;
    float z1 = z0 - k1 + G3;
    float x2 = x0 - i2 + 2.0f * G3; // Offsets for third corner in (x,y,z) coords
    float y2 = y0 - j2 + 2.0f * G3;
    float z2 = z0 - k2 + 2.0f * G3;
    float x3 = x0 - 1.0f + 3.0f * G3; // Offsets for last corner in (x,y,z) coords
    float y3 = y0 - 1.0f + 3.0f * G3;
    float z3 = z0 - 1.0f + 3.0f * G3;

    // Work out the hashed gradient indices of the four simplex corners
    int gi0 = hash(i + hash(j + hash(k)));
    int gi1 = hash(i + i1 + hash(j + j1 + hash(k + k1)));
    int gi2 = hash(i + i2 + hash(j + j2 + hash(k + k2)));
    int gi3 = hash(i + 1 + hash(j + 1 + hash(k + 1)));

    // Calculate the contribution from the four corners
    float t0 = 0.6f - x0*x0 - y0*y0 - z0*z0;
    if (t0 < 0) {
        n0 = 0.0;
    } else {
        t0 *= t0;
        n0 = t0 * t0 * grad(gi0, x0, y0, z0);
    }
    float t1 = 0.6f - x1*x1 - y1*y1 - z1*z1;
    if (t1 < 0) {
        n1 = 0.0;
    } else {
        t1 *= t1;
        n1 = t1 * t1 * grad(gi1, x1, y1, z1);
    }
    float t2 = 0.6f - x2*x2 - y2*y2 - z2*z2;
    if (t2 < 0) {
        n2 = 0.0;
    } else {
        t2 *= t2;
        n2 = t2 * t2 * grad(gi2, x2, y2, z2);
    }
    float t3 = 0.6f - x3*x3 - y3*y3 - z3*z3;
    if (t3 < 0) {
        n3 = 0.0;
    } else {
        t3 *= t3;
        n3 = t3 * t3 * grad(gi3, x3, y3, z3);
    }
    // Add contributions from each corner to get the final noise value.
    // The result is scaled to stay just inside [-1,1]
    return 32.0f*(n0 + n1 + n2 + n3);
}



// Four 3D simplex samples at once (SSE2): the same arithmetic in the same order as noise(x, y, z), so
// the results are identical; only the permutation lookups stay scalar. fractal() and fractalLimited()
// evaluate their octaves four at a time with it (plan item 7: terrain sampling is mostly octaves).
void SimplexNoise::noise4(const float* xs, const float* ys, const float* zs, float* out) {
    const __m128 F3 = _mm_set1_ps(1.0f / 3.0f), G3 = _mm_set1_ps(1.0f / 6.0f);
    const __m128 x = _mm_loadu_ps(xs), y = _mm_loadu_ps(ys), z = _mm_loadu_ps(zs);
    const __m128 s = _mm_mul_ps(_mm_add_ps(_mm_add_ps(x, y), z), F3);
    auto vfloor = [](__m128 a) { // fastfloor: truncate, minus one where that went up
        __m128i t = _mm_cvttps_epi32(a);
        const __m128 lt = _mm_cmplt_ps(a, _mm_cvtepi32_ps(t));
        return _mm_add_epi32(t, _mm_castps_si128(lt));
    };
    const __m128i i = vfloor(_mm_add_ps(x, s)), j = vfloor(_mm_add_ps(y, s)), k = vfloor(_mm_add_ps(z, s));
    const __m128 fi = _mm_cvtepi32_ps(i), fj = _mm_cvtepi32_ps(j), fk = _mm_cvtepi32_ps(k);
    const __m128 t = _mm_mul_ps(_mm_cvtepi32_ps(_mm_add_epi32(_mm_add_epi32(i, j), k)), G3);
    const __m128 x0 = _mm_sub_ps(x, _mm_sub_ps(fi, t)), y0 = _mm_sub_ps(y, _mm_sub_ps(fj, t)), z0 = _mm_sub_ps(z, _mm_sub_ps(fk, t));
    // Which simplex (branch-free; matches the six cases of noise()).
    const __m128 xy = _mm_cmpge_ps(x0, y0), yz = _mm_cmpge_ps(y0, z0), xz = _mm_cmpge_ps(x0, z0);
    const __m128 one = _mm_set1_ps(1.0f);
    const __m128 i1m = _mm_and_ps(xy, xz), j1m = _mm_andnot_ps(xy, yz);
    const __m128 k1m = _mm_andnot_ps(_mm_or_ps(i1m, j1m), _mm_castsi128_ps(_mm_set1_epi32(-1)));
    const __m128 i2m = _mm_or_ps(xy, xz), j2m = _mm_or_ps(_mm_andnot_ps(xy, _mm_castsi128_ps(_mm_set1_epi32(-1))), _mm_and_ps(xy, yz));
    const __m128 k2m = _mm_andnot_ps(_mm_and_ps(i2m, j2m), _mm_castsi128_ps(_mm_set1_epi32(-1)));
    const __m128 i1 = _mm_and_ps(i1m, one), j1 = _mm_and_ps(j1m, one), k1 = _mm_and_ps(k1m, one);
    const __m128 i2 = _mm_and_ps(i2m, one), j2 = _mm_and_ps(j2m, one), k2 = _mm_and_ps(k2m, one);
    const __m128 G2 = _mm_set1_ps(2.0f * (1.0f / 6.0f)), G33 = _mm_set1_ps(3.0f * (1.0f / 6.0f));
    const __m128 x1 = _mm_add_ps(_mm_sub_ps(x0, i1), G3), y1 = _mm_add_ps(_mm_sub_ps(y0, j1), G3), z1 = _mm_add_ps(_mm_sub_ps(z0, k1), G3);
    const __m128 x2 = _mm_add_ps(_mm_sub_ps(x0, i2), G2), y2 = _mm_add_ps(_mm_sub_ps(y0, j2), G2), z2 = _mm_add_ps(_mm_sub_ps(z0, k2), G2);
    const __m128 x3 = _mm_add_ps(_mm_sub_ps(x0, one), G33), y3 = _mm_add_ps(_mm_sub_ps(y0, one), G33), z3 = _mm_add_ps(_mm_sub_ps(z0, one), G33);
    // Gradient indices (scalar table lookups).
    alignas(16) int32_t I[4], J[4], K[4], A1[4], B1[4], C1[4], A2[4], B2[4], C2[4];
    _mm_store_si128((__m128i*)I, i); _mm_store_si128((__m128i*)J, j); _mm_store_si128((__m128i*)K, k);
    _mm_store_si128((__m128i*)A1, _mm_cvttps_epi32(i1)); _mm_store_si128((__m128i*)B1, _mm_cvttps_epi32(j1)); _mm_store_si128((__m128i*)C1, _mm_cvttps_epi32(k1));
    _mm_store_si128((__m128i*)A2, _mm_cvttps_epi32(i2)); _mm_store_si128((__m128i*)B2, _mm_cvttps_epi32(j2)); _mm_store_si128((__m128i*)C2, _mm_cvttps_epi32(k2));
    alignas(16) int32_t g0[4], g1[4], g2[4], g3[4];
    for (int l = 0; l < 4; ++l) {
        g0[l] = hash(I[l] + hash(J[l] + hash(K[l])));
        g1[l] = hash(I[l] + A1[l] + hash(J[l] + B1[l] + hash(K[l] + C1[l])));
        g2[l] = hash(I[l] + A2[l] + hash(J[l] + B2[l] + hash(K[l] + C2[l])));
        g3[l] = hash(I[l] + 1 + hash(J[l] + 1 + hash(K[l] + 1)));
    }
    // grad(): h = hash & 15; u = h < 8 ? x : y; v = h < 4 ? y : (h == 12 || h == 14) ? x : z; signs from bits 0, 1.
    auto grad4 = [](const int32_t* g, __m128 gx, __m128 gy, __m128 gz) {
        const __m128i h = _mm_and_si128(_mm_load_si128((const __m128i*)g), _mm_set1_epi32(15));
        auto sel = [](__m128 m, __m128 a, __m128 b) { return _mm_or_ps(_mm_and_ps(m, a), _mm_andnot_ps(m, b)); };
        const __m128 lt8 = _mm_castsi128_ps(_mm_cmplt_epi32(h, _mm_set1_epi32(8)));
        const __m128 lt4 = _mm_castsi128_ps(_mm_cmplt_epi32(h, _mm_set1_epi32(4)));
        const __m128 h12 = _mm_castsi128_ps(_mm_or_si128(_mm_cmpeq_epi32(h, _mm_set1_epi32(12)), _mm_cmpeq_epi32(h, _mm_set1_epi32(14))));
        const __m128 u = sel(lt8, gx, gy);
        const __m128 v = sel(lt4, gy, sel(h12, gx, gz));
        const __m128 neg = _mm_set1_ps(-0.0f);
        const __m128 s1 = _mm_castsi128_ps(_mm_cmpeq_epi32(_mm_and_si128(h, _mm_set1_epi32(1)), _mm_set1_epi32(1)));
        const __m128 s2 = _mm_castsi128_ps(_mm_cmpeq_epi32(_mm_and_si128(h, _mm_set1_epi32(2)), _mm_set1_epi32(2)));
        return _mm_add_ps(_mm_xor_ps(u, _mm_and_ps(s1, neg)), _mm_xor_ps(v, _mm_and_ps(s2, neg)));
    };
    auto corner = [&](const int32_t* g, __m128 cx, __m128 cy, __m128 cz) {
        __m128 tt = _mm_sub_ps(_mm_sub_ps(_mm_sub_ps(_mm_set1_ps(0.6f), _mm_mul_ps(cx, cx)), _mm_mul_ps(cy, cy)), _mm_mul_ps(cz, cz));
        const __m128 pos = _mm_cmpge_ps(tt, _mm_setzero_ps());
        tt = _mm_mul_ps(tt, tt);
        return _mm_and_ps(pos, _mm_mul_ps(_mm_mul_ps(tt, tt), grad4(g, cx, cy, cz)));
    };
    const __m128 n0 = corner(g0, x0, y0, z0), n1 = corner(g1, x1, y1, z1), n2 = corner(g2, x2, y2, z2), n3 = corner(g3, x3, y3, z3);
    _mm_storeu_ps(out, _mm_mul_ps(_mm_set1_ps(32.0f), _mm_add_ps(_mm_add_ps(_mm_add_ps(n0, n1), n2), n3)));
}
/**
 * Fractal/Fractional Brownian Motion (fBm) summation of 1D Perlin Simplex noise
 *
 * @param[in] octaves   number of fraction of noise to sum
 * @param[in] x         float coordinate
 *
 * @return Noise value in the range[-1; 1], value of 0 on all integer coordinates.
 */
float SimplexNoise::fractal(size_t octaves, float x) const {
    float output    = 0.f;
    float denom     = 0.f;
    float frequency = mFrequency;
    float amplitude = mAmplitude;

    for (size_t i = 0; i < octaves; i++) {
        output += (amplitude * noise((x + mSeedX) * frequency)); // (#1856 M13) seeded, as the 3D one
        denom += amplitude;

        frequency *= mLacunarity;
        amplitude *= mPersistence;
    }

    return (output / denom);
}

/**
 * Fractal/Fractional Brownian Motion (fBm) summation of 2D Perlin Simplex noise
 *
 * @param[in] octaves   number of fraction of noise to sum
 * @param[in] x         x float coordinate
 * @param[in] y         y float coordinate
 *
 * @return Noise value in the range[-1; 1], value of 0 on all integer coordinates.
 */
float SimplexNoise::fractal(size_t octaves, float x, float y) const {

    float output = 0.f;
    float denom  = 0.f;
    float frequency = mFrequency;
    float amplitude = mAmplitude;

    for (size_t i = 0; i < octaves; i++) {
        output += (amplitude * noise((x + mSeedX) * frequency, (y + mSeedY) * frequency)); // (#1856 M13) seeded, as the 3D one
        denom += amplitude;

        frequency *= mLacunarity;
        amplitude *= mPersistence;
    }

    return (output / denom);
}

/**
 * Fractal/Fractional Brownian Motion (fBm) summation of 3D Perlin Simplex noise
 *
 * @param[in] octaves   number of fraction of noise to sum
 * @param[in] x         x float coordinate
 * @param[in] y         y float coordinate
 * @param[in] z         z float coordinate
 *
 * @return Noise value in the range[-1; 1], value of 0 on all integer coordinates.
 */

float SimplexNoise::fractalLimited(size_t octaves, float footprint, float x, float y, float z) const {
    float output = 0.f;
    float denom  = 0.f;
    float frequency = mFrequency;
    float amplitude = mAmplitude;
    // Octaves four at a time (noise4); summed in octave order, as the one-at-a-time loop did.
    for (size_t i0 = 0; i0 < octaves; i0 += 4) {
        alignas(16) float xs[4] = {}, ys[4] = {}, zs[4] = {}, ns[4], ws[4] = {}, as[4] = {};
        int live = 0;
        const size_t n = octaves - i0 < 4 ? octaves - i0 : 4;
        for (size_t l = 0; l < n; ++l) {
            denom += amplitude;
            // wavelength / (2 * footprint): >= 2 keeps the octave, <= 1 drops it, linear in between.
            const float w = footprint > 0.f ? 1.0f / (frequency * 2.0f * footprint) - 1.0f : 1.0f;
            ws[l] = w >= 1.0f ? 1.0f : (w <= 0.0f ? 0.0f : w);
            as[l] = amplitude;
            if (ws[l] > 0.0f) { live = 1; xs[l] = (x + mSeedX) * frequency; ys[l] = (y + mSeedY) * frequency; zs[l] = (z + mSeedZ) * frequency; }
            frequency *= mLacunarity;
            amplitude *= mPersistence;
        }
        if (!live) continue;
        noise4(xs, ys, zs, ns);
        for (size_t l = 0; l < n; ++l) if (ws[l] > 0.0f) output += ws[l] * as[l] * ns[l];
    }
    return (output / denom);
}

float SimplexNoise::fractal(size_t octaves, float x, float y, float z) const {
    float output = 0.f;
    float denom  = 0.f;
    float frequency = mFrequency;
    float amplitude = mAmplitude;
    for (size_t i0 = 0; i0 < octaves; i0 += 4) {
        alignas(16) float xs[4] = {}, ys[4] = {}, zs[4] = {}, ns[4], as[4] = {};
        const size_t n = octaves - i0 < 4 ? octaves - i0 : 4;
        for (size_t l = 0; l < n; ++l) {
            xs[l] = (x + mSeedX) * frequency; ys[l] = (y + mSeedY) * frequency; zs[l] = (z + mSeedZ) * frequency;
            as[l] = amplitude;
            frequency *= mLacunarity;
            amplitude *= mPersistence;
        }
        noise4(xs, ys, zs, ns);
        for (size_t l = 0; l < n; ++l) { output += as[l] * ns[l]; denom += as[l]; }
    }
    return (output / denom);
}

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#869): the SSE2 four-sample noise is bit-identical to the scalar one (--profile-density's check) ----
#include "unit_helpers.h"
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <random>
#include <string>

TEST(SimplexNoise, Noise4IsBitIdenticalToNoise) {
    std::mt19937 rng(42);
    std::uniform_real_distribution<float> big(-5000.0f, 5000.0f), small(-2.0f, 2.0f);
    int differ = 0;
    for (int k = 0; k < 250000; ++k) {
        float xs[4], ys[4], zs[4], o[4];
        auto& d = (k & 1) ? big : small; // far coordinates, and the lattice near the origin
        for (int l = 0; l < 4; ++l) { xs[l] = d(rng); ys[l] = d(rng); zs[l] = d(rng); }
        SimplexNoise::noise4(xs, ys, zs, o);
        for (int l = 0; l < 4; ++l) {
            const float s = SimplexNoise::noise(xs[l], ys[l], zs[l]);
            if (memcmp(&s, &o[l], sizeof s) != 0 && ++differ <= 5)
                ADD_FAILURE() << "noise4 " << o[l] << " != noise " << s << " at " << xs[l] << ", " << ys[l] << ", " << zs[l];
        }
    }
    EXPECT_EQ(differ, 0) << "of 1M samples";
}

TEST(SimplexNoise, StaysInRange) {
    std::mt19937 rng(7);
    std::uniform_real_distribution<float> d(-100.0f, 100.0f);
    for (int k = 0; k < 100000; ++k) {
        const float n = SimplexNoise::noise(d(rng), d(rng), d(rng));
        ASSERT_GE(n, -1.0f); ASSERT_LE(n, 1.0f);
    }
}

TEST(SimplexNoise, FractalLimitedWithoutFootprintIsFractal) {
    const SimplexNoise n(0.01f, 1.0f, 2.0f, 0.5f, 3.0f, 5.0f, 7.0f);
    std::mt19937 rng(9);
    std::uniform_real_distribution<float> d(-3000.0f, 3000.0f);
    for (int k = 0; k < 2000; ++k) {
        const float x = d(rng), y = d(rng), z = d(rng);
        EXPECT_EQ(n.fractalLimited(6, 0.0f, x, y, z), n.fractal(6, x, y, z));
    }
}

// (#1856 M13) The 1D and 2D fractals take the seed as the 3D one does (two seeds, two fields; the same seed, the same).
TEST(SimplexNoise, LowerDimensionFractalsAreSeeded) {
    const SimplexNoise a(0.01f, 1.0f, 2.0f, 0.5f, 100.0f, 200.0f, 300.0f), b(0.01f, 1.0f, 2.0f, 0.5f, 4100.0f, 5200.0f, 6300.0f), a2 = a;
    EXPECT_NE(a.fractal(3, 12.3f), b.fractal(3, 12.3f));
    EXPECT_NE(a.fractal(3, 12.3f, 45.6f), b.fractal(3, 12.3f, 45.6f));
    EXPECT_EQ(a.fractal(3, 12.3f, 45.6f), a2.fractal(3, 12.3f, 45.6f));
}

// (#5913) terrain.glsl divides a fractal's sum by its amplitude sum with a table of reciprocals (xdivOctaves) picked by
// `octaves`, while the remainder step uses the loop's own sum. This ties both to SimplexNoise::fractal's sum: the shader
// text mirrored below, the table's bits, and the helper's arithmetic for every mantissa. Run from the repo root.
TEST(SimplexNoise, TerrainShaderOctaveDivisorsMatchTheAmplitudeSums) {
    std::ifstream file("resources/compute/terrain.glsl");
    const std::string glsl((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
    ASSERT_FALSE(glsl.empty()) << "resources/compute/terrain.glsl not readable from the repo root";
    auto count = [&](const char* text) {
        int n = 0;
        for (size_t at = glsl.find(text); at != std::string::npos; at = glsl.find(text, at + 1)) ++n;
        return n;
    };
    // fractal() and fractalLimited(): amplitudes 1, 1/2, .. summed over `octaves`, divided by the helper.
    EXPECT_EQ(count("precise float frequency = p.x, amplitude = 1.0;"), 2);
    EXPECT_EQ(count("denom += amplitude;"), 2);
    EXPECT_EQ(count("amplitude *= 0.5;"), 2);
    EXPECT_EQ(count("precise float r = xdivOctaves(output_, denom, octaves);"), 2);
    // The helper, as emulated below.
    const size_t from = glsl.find("float xdivOctaves(float a, float b, int octaves) {");
    ASSERT_NE(from, std::string::npos);
    const std::string helper = glsl.substr(from, glsl.find("\n}", from) - from);
    for (const char* line : { "if (octaves == 1) return a;", "if (octaves < 2 || octaves > 5) return xdiv(a, b);",
                              "float inv = uintBitsToFloat(K_INV[clamp(octaves - 2, 0, 3)]);", "precise float q = a * inv;",
                              "precise float r = xrem(a, q, b);", "if (r == 0.0) return q;", "precise float res = q + r * inv;" })
        EXPECT_NE(helper.find(line), std::string::npos) << line;
    const std::string head = "const uint K_INV[4] = uint[4](";
    size_t at = glsl.find(head);
    ASSERT_NE(at, std::string::npos);
    const char* text = glsl.c_str() + at + head.size();
    float table[4];
    for (float& inv : table) {
        char* end = nullptr;
        const uint32_t bits = static_cast<uint32_t>(std::strtoul(text, &end, 16));
        ASSERT_EQ(*end, 'u');
        memcpy(&inv, &bits, sizeof inv);
        text = end + 2; // past "u," / "u)"
    }

    // The CPU's amplitude sum per octave count: fractal() is the octaves' sum over exactly this value.
    const SimplexNoise field(0.013f, 1.0f, 2.0f, 0.5f, 11.0f, 22.0f, 33.0f); // as the terrain's fields: 1, 2, 0.5
    float sum[9] = {};
    for (int octaves = 1; octaves <= 8; ++octaves) {
        sum[octaves] = sum[octaves - 1] + std::ldexp(1.0f, 1 - octaves);
        std::mt19937 rng(octaves);
        std::uniform_real_distribution<float> coord(-5000.0f, 5000.0f);
        int differ = 0;
        for (int k = 0; k < 2000; ++k) {
            const float x = coord(rng), y = coord(rng), z = coord(rng);
            float output = 0.0f, frequency = 0.013f, amplitude = 1.0f;
            for (int o = 0; o < octaves; ++o) {
                output += amplitude * SimplexNoise::noise((x + 11.0f) * frequency, (y + 22.0f) * frequency, (z + 33.0f) * frequency);
                frequency *= 2.0f;
                amplitude *= 0.5f;
            }
            const float want = output / sum[octaves], got = field.fractal(octaves, x, y, z);
            if (memcmp(&want, &got, sizeof got) != 0) ++differ;
        }
        EXPECT_EQ(differ, 0) << "fractal(" << octaves << ") does not divide by " << sum[octaves];
    }

    EXPECT_EQ(sum[1], 1.0f); // octaves == 1 returns the sum itself
    for (int octaves = 2; octaves <= 5; ++octaves) {
        const float b = sum[octaves], inv = table[octaves - 2], want = 1.0f / b;
        EXPECT_EQ(memcmp(&inv, &want, sizeof inv), 0) << "K_INV[" << octaves - 2 << "] is not 1 / " << b;
        // Every mantissa of a (other exponents and signs only scale the same operations).
        int differ = 0;
        for (uint32_t m = 0; m < (1u << 23); ++m) {
            const uint32_t bits = 0x3f800000u | m;
            float a;
            memcpy(&a, &bits, sizeof a);
            const float q = a * inv;
            const float r = std::fma(-q, b, a); // xrem: a - q * b rounded once
            const float got = r == 0.0f ? q : q + r * inv;
            const float exact = a / b;
            if (memcmp(&got, &exact, sizeof got) != 0) ++differ;
        }
        EXPECT_EQ(differ, 0) << "octaves " << octaves;
    }
}
#endif // RAYLIBGAME_UNIT_TESTS
