// Planet terrain on the GPU (Plan 6 step 3, #146): a port of SimplexNoise (3D noise, fractal,
// fractalLimited) and of PlanetField::land / climateAt / biomeShape / elevationBase (voxel.cpp), with
// the same arithmetic in the same order, so the results match the CPU within float rounding
// (--test-terrain-gpu). `precise` keeps the compiler from fusing multiply-adds the CPU does separately.
//
// Uniforms the includer provides: noiseParams[N_COUNT] (frequency, seed x, y, z per field, from
// PlanetField::gpuNoiseParams), planetRadius, planetMoon (0/1).

#define N_CONTINENTS 0
#define N_RIDGES 1
#define N_HILLS 2
#define N_VALLEYS 3
#define N_DETAIL 4
#define N_CAVES_A 5
#define N_CAVES_B 6
#define N_VEINS 7
#define N_CLIMATE 8
#define N_CAVERNS 9
#define N_RAVINES 10
#define N_RAVINE_MASK 11
#define N_STREAMS 12
#define N_ROCKS 13
#define N_ROCK_MASK 14
#define N_RUGGED 15
#define N_CLIFFS 16
#define N_WARP3 17
#define N_TEMP 18
#define N_MOIST 19
#define N_BIOME_JITTER 20
#define N_CAVE_MOUTHS 21
#define N_COUNT 22

uniform vec4 noiseParams[N_COUNT];
uniform float planetRadius;
uniform int planetMoon;
uniform vec4 genParams;     // #504 WorldGenParams: x ocean, y mountains, z roughness, w 1 / biome size (as PlanetField::land, climateAt)

const int kPerm[256] = int[256](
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
    138, 236, 205, 93, 222, 114, 67, 29, 24, 72, 243, 141, 128, 195, 78, 66, 215, 61, 156, 180);

// Division and square root as IEEE (correctly rounded) like the CPU: GPUs use faster approximations (a few
// ulp), so the quotient / root gets a refinement step and is then settled exactly. No fma() here (#5913): Mesa
// radeonsi on GFX9 (AMD Vega) lowers it to mul + add, which rounds twice and turns the remainder into noise.
// xrem = c - a * b rounded once, for c near a * b (what fma(-a, b, c) gives where it is fused): Dekker's exact
// product (Veltkamp split) from precise mul and add only; c - p is exact (Sterbenz).
float xrem(float c, float a, float b) {
    precise float p = a * b;
    precise float ca = 4097.0 * a, cb = 4097.0 * b;
    precise float ta = ca - a, tb = cb - b;
    precise float ah = ca - ta, bh = cb - tb;
    precise float al = a - ah, bl = b - bh;
    precise float e1 = ah * bh - p;
    precise float e2 = e1 + ah * bl;
    precise float e3 = e2 + al * bh;
    precise float e = e3 + al * bl;
    precise float d = c - p;
    precise float r = d - e;
    return r;
}
float xdiv(float a, float b) {
    precise float q = a / b;
    precise float r = xrem(a, q, b);
    if (r == 0.0) return q;                    // exact already (keeps the sign of a zero quotient)
    precise float res = q + r * (1.0 / b);
    // Settle it: e = a - res * b is exact, and a / b lies above the midpoint res + u/2 iff e/b > u/2 (u = the step to
    // the next float up; b * u is exact, u a power of two), below res - d/2 iff e/b < -d/2.
    precise float e = xrem(a, res, b);
    uint bits = floatBitsToUint(res);
    precise float up = uintBitsToFloat(res > 0.0 ? bits + 1u : bits - 1u);
    precise float dn = uintBitsToFloat(res > 0.0 ? bits - 1u : bits + 1u);
    precise float u = up - res, d = res - dn;
    precise float es = b < 0.0 ? -e : e;
    precise float two = 2.0 * es, hi = abs(b) * u, lo = abs(b) * d;
    if (two > hi) return up;
    if (two < -lo) return dn;
    return res;
}
float xsqrt(float x) {
    if (x <= 0.0) return 0.0;
    precise float s = sqrt(x);
    precise float r = xrem(x, s, s);
    precise float res = s + r * (0.5 / s);
    // (#1022) One Newton step can round the wrong way when the root lies near a midpoint between two floats (l2 = 64 + 1 ulp:
    // the CPU's sqrtf gives 8, this gave 8 + 1 ulp). Settle it exactly: e = x - res^2 is exact (xrem), and x lies above the
    // midpoint res + u/2 iff e - res*u > 0 (every term is a multiple of u^2, so these compare exactly; u = the ulp up), below
    // res - d/2 iff e + res*d <= 0 (d = the ulp down).
    precise float e = xrem(x, res, res);
    precise float up = uintBitsToFloat(floatBitsToUint(res) + 1u);
    precise float dn = uintBitsToFloat(floatBitsToUint(res) - 1u);
    precise float u = up - res, d = res - dn;
    precise float eu = e - res * u, ed = e + res * d;
    if (eu > 0.0) return up;
    if (ed <= 0.0) return dn;
    return res;
}

// (#5913) Most divisions need no exact quotient: each helper below returns the bits xdiv would lead to, cheaper.
// a / (the sum of `octaves` amplitudes 1, 1/2, ..: 2 - 2^(1 - octaves)): a constant divisor, so q = a * (1 / b) plus one
// remainder step is correctly rounded (checked on the CPU for all 2^23 mantissas of a, per divisor), no settle step.
float xdivOctaves(float a, float b, int octaves) {
    if (octaves == 1) return a;                // b = 1
    if (octaves < 2 || octaves > 5) return xdiv(a, b);
    const uint K_INV[4] = uint[4](0x3f2aaaabu, 0x3f124925u, 0x3f088889u, 0x3f042108u); // 1 / 1.5, 1.75, 1.875, 1.9375
    // (clamp: NVIDIA rejects the inlined out-of-range index of a constant `octaves` even behind the guard above)
    float inv = uintBitsToFloat(K_INV[clamp(octaves - 2, 0, 3)]);
    precise float q = a * inv;
    precise float r = xrem(a, q, b);
    if (r == 0.0) return q;
    precise float res = q + r * inv;
    return res;
}
// min(1, a / b) for b > 0: a >= b gives a quotient >= 1 (rounding is monotonic).
float xdivMin1(float a, float b) {
    if (a >= b) return 1.0;
    return xdiv(a, b);
}
// int(floor(a / b)) for b > 0: the fast product is within a few ulp of the quotient, so only next to an integer does the
// floor depend on the exact one.
int xfloorDiv(float a, float b) {
    float q = a * (1.0 / b);
    float n = floor(q), f = q - n, tol = abs(q) * 1e-6 + 1e-30;
    if (f > tol && 1.0 - f > tol) return int(n);
    return int(floor(xdiv(a, b)));
}
// p / d, kept for the point: terrain3D, rockFeature and stoneField all need it.
vec4 gDirKey = vec4(0.0);
vec3 gDir = vec3(0.0);
vec3 pointDir(vec3 p, float d) {
    if (vec4(p, d) != gDirKey) {
        gDirKey = vec4(p, d);
        gDir = vec3(xdiv(p.x, d), xdiv(p.y, d), xdiv(p.z, d));
    }
    return gDir;
}

int nHash(int i) { return kPerm[i & 255]; }
int nFloor(float f) { int i = int(f); return (f < float(i)) ? i - 1 : i; }
float nGrad(int h, float x, float y, float z) {
    h &= 15;
    float u = h < 8 ? x : y;
    float v = h < 4 ? y : (h == 12 || h == 14) ? x : z;
    return (((h & 1) != 0) ? -u : u) + (((h & 2) != 0) ? -v : v);
}

float snoise(float x, float y, float z) {
    const float F3 = 1.0 / 3.0;
    const float G3 = 1.0 / 6.0;
    precise float s = (x + y + z) * F3;
    int i = nFloor(x + s), j = nFloor(y + s), k = nFloor(z + s);
    precise float t = float(i + j + k) * G3;
    precise float X0 = float(i) - t, Y0 = float(j) - t, Z0 = float(k) - t;
    precise float x0 = x - X0, y0 = y - Y0, z0 = z - Z0;
    int i1, j1, k1, i2, j2, k2;
    if (x0 >= y0) {
        if (y0 >= z0)      { i1 = 1; j1 = 0; k1 = 0; i2 = 1; j2 = 1; k2 = 0; }
        else if (x0 >= z0) { i1 = 1; j1 = 0; k1 = 0; i2 = 1; j2 = 0; k2 = 1; }
        else               { i1 = 0; j1 = 0; k1 = 1; i2 = 1; j2 = 0; k2 = 1; }
    } else {
        if (y0 < z0)       { i1 = 0; j1 = 0; k1 = 1; i2 = 0; j2 = 1; k2 = 1; }
        else if (x0 < z0)  { i1 = 0; j1 = 1; k1 = 0; i2 = 0; j2 = 1; k2 = 1; }
        else               { i1 = 0; j1 = 1; k1 = 0; i2 = 1; j2 = 1; k2 = 0; }
    }
    precise float x1 = x0 - float(i1) + G3, y1 = y0 - float(j1) + G3, z1 = z0 - float(k1) + G3;
    precise float x2 = x0 - float(i2) + 2.0 * G3, y2 = y0 - float(j2) + 2.0 * G3, z2 = z0 - float(k2) + 2.0 * G3;
    precise float x3 = x0 - 1.0 + 3.0 * G3, y3 = y0 - 1.0 + 3.0 * G3, z3 = z0 - 1.0 + 3.0 * G3;
    int gi0 = nHash(i + nHash(j + nHash(k)));
    int gi1 = nHash(i + i1 + nHash(j + j1 + nHash(k + k1)));
    int gi2 = nHash(i + i2 + nHash(j + j2 + nHash(k + k2)));
    int gi3 = nHash(i + 1 + nHash(j + 1 + nHash(k + 1)));
    precise float n0 = 0.0, n1 = 0.0, n2 = 0.0, n3 = 0.0;
    precise float t0 = 0.6 - x0 * x0 - y0 * y0 - z0 * z0;
    if (t0 >= 0.0) { t0 *= t0; n0 = t0 * t0 * nGrad(gi0, x0, y0, z0); }
    precise float t1 = 0.6 - x1 * x1 - y1 * y1 - z1 * z1;
    if (t1 >= 0.0) { t1 *= t1; n1 = t1 * t1 * nGrad(gi1, x1, y1, z1); }
    precise float t2 = 0.6 - x2 * x2 - y2 * y2 - z2 * z2;
    if (t2 >= 0.0) { t2 *= t2; n2 = t2 * t2 * nGrad(gi2, x2, y2, z2); }
    precise float t3 = 0.6 - x3 * x3 - y3 * y3 - z3 * z3;
    if (t3 >= 0.0) { t3 *= t3; n3 = t3 * t3 * nGrad(gi3, x3, y3, z3); }
    precise float r = 32.0 * (n0 + n1 + n2 + n3);
    return r;
}

float fractal(int f, int octaves, float x, float y, float z) {
    vec4 p = noiseParams[f];
    precise float output_ = 0.0, denom = 0.0;
    precise float frequency = p.x, amplitude = 1.0;
    for (int o = 0; o < octaves; ++o) {
        precise float xs = (x + p.y) * frequency, ys = (y + p.z) * frequency, zs = (z + p.w) * frequency;
        output_ += amplitude * snoise(xs, ys, zs);
        denom += amplitude;
        frequency *= 2.0;
        amplitude *= 0.5;
    }
    precise float r = xdivOctaves(output_, denom, octaves);
    return r;
}

float fractalLimited(int f, int octaves, float footprint, float x, float y, float z) {
    vec4 p = noiseParams[f];
    precise float output_ = 0.0, denom = 0.0;
    precise float frequency = p.x, amplitude = 1.0;
    for (int o = 0; o < octaves; ++o) {
        denom += amplitude;
        // w = 1 / x - 1 clamped to 0..1: x <= 0.5 gives 1 and x >= 1 gives 0 without dividing.
        precise float x2f = frequency * 2.0 * footprint;
        precise float w = 1.0;
        if (footprint > 0.0 && x2f > 0.5) {
            if (x2f >= 1.0) w = 0.0;
            else {
                w = xdiv(1.0, x2f) - 1.0;
                w = w >= 1.0 ? 1.0 : (w <= 0.0 ? 0.0 : w);
            }
        }
        if (w > 0.0) {
            precise float xs = (x + p.y) * frequency, ys = (y + p.z) * frequency, zs = (z + p.w) * frequency;
            output_ += w * amplitude * snoise(xs, ys, zs);
        }
        frequency *= 2.0;
        amplitude *= 0.5;
    }
    precise float r = xdivOctaves(output_, denom, octaves);
    return r;
}

float tSmooth(float a, float b, float x) {
    precise float n = x - a, m = b - a;
    if (m < 0.0) { n = -n; m = -m; }             // the same quotient
    if (n <= 0.0) return 0.0;                    // outside the ramp: no division
    if (n >= m) return 1.0;
    precise float t = xdiv(n, m);
    precise float r = t * t * (3.0 - 2.0 * t);
    return r;
}

// PlanetField::Land: h, c, mountain, valley, valleyWeight, detail, stream, ridge.
struct Land { float h, c, mountain, valley, valleyWeight, detail, stream, ridge; };

Land landAt(vec3 dir, float fp) {
    precise float sx = dir.x * planetRadius, sy = dir.y * planetRadius, sz = dir.z * planetRadius;
    Land l = Land(0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0);
    if (planetMoon != 0) {
        precise float base = fractalLimited(N_CONTINENTS, 4, fp, sx, sy, sz) * 60.0;
        precise float r = 1.0 - abs(fractalLimited(N_RIDGES, 4, fp, sx, sy, sz));
        precise float hm = base + r * r * 250.0 + fractalLimited(N_HILLS, 3, fp, sx, sy, sz) * 25.0 + fractalLimited(N_DETAIL, 2, fp, sx, sy, sz) * 2.5;
        l.h = hm;
        return l;
    }
    precise float c = fractalLimited(N_CONTINENTS, 4, fp, sx, sy, sz) - 0.15 * genParams.x;
    precise float base = c < 0.0 ? c * 650.0 : c * 200.0;
    precise float landMask = tSmooth(-0.02, 0.06, c);
    precise float mountainMask = tSmooth(0.08, 0.35, c);
    precise float h = base;
    if (mountainMask > 0.0) {
        precise float r = 1.0 - abs(fractalLimited(N_RIDGES, 5, fp, sx, sy, sz));
        l.ridge = r * r * r * 1400.0 * mountainMask * genParams.y;
        h += l.ridge;
    }
    h += fractalLimited(N_HILLS, 3, fp, sx, sy, sz) * (25.0 + 60.0 * mountainMask) * genParams.z;
    precise float valleyWeight = landMask * clamp(2.0 - fp * 0.015625, 0.0, 1.0);
    l.valley = 1.0;
    precise float ravineWeight = landMask * clamp(2.0 - xdiv(fp, 24.0), 0.0, 1.0);
    if (ravineWeight > 0.0) {
        precise float region = tSmooth(0.25, 0.4, fractal(N_RAVINE_MASK, 2, sx, sy, sz));
        if (region > 0.0) {
            precise float r = abs(fractal(N_RAVINES, 2, sx, sy, sz));
            if (r < 0.006) h -= xsqrt(1.0 - xdiv(r, 0.006)) * 90.0 * region * ravineWeight;
        }
    }
    l.detail = fractalLimited(N_DETAIL, 2, fp, sx, sy, sz) * 2.5 * genParams.z;
    // (#5913) a * b + c handed to a function sits in a precise variable first (else it may be fused into an FMA).
    precise float iceAt = abs(dir.y) + 0.03 * fractalLimited(N_CLIMATE, 2, fp, sx, sy, sz);
    precise float iceCap = tSmooth(0.86, 0.92, iceAt);
    precise float hd = h + l.detail;
    if (iceCap > 0.0 && hd < 2.0) { hd += (2.0 - hd) * iceCap; h = hd - l.detail; }
    l.h = h;
    l.c = c;
    l.mountain = mountainMask;
    l.valleyWeight = valleyWeight * (1.0 - iceCap);
    return l;
}

// PlanetField::climateAt: (temperature C, moisture 0..1).
vec2 climateAt(vec3 dir, float elev) {
    if (planetMoon != 0) return vec2(-20.0, 0.0);
    precise float lat = abs(dir.y);
    precise float x = dir.x * planetRadius * genParams.w, y = dir.y * planetRadius * genParams.w, z = dir.z * planetRadius * genParams.w;
    precise float temp = 30.0 - 44.0 * (lat * xsqrt(lat)) - xdiv(6.5 * max(elev, 0.0), 1000.0) + 7.0 * fractal(N_TEMP, 2, x, y, z);
    precise float moist = 0.5 + 0.85 * fractal(N_MOIST, 3, x, y, z) + 0.08 * (1.0 - tSmooth(10.0, 150.0, elev));
    return vec2(temp, clamp(moist, 0.0, 1.0));
}

// PlanetField::biomeShape: dunes, mesas, swamp floors.
// The form without a bake (#2524: with one, the swamp's floor is in the bake's input and the CPU skips it here). Only the
// point kernel (terrain_test.comp, compared with the bake ignored) reaches this: chunk blocks take their heights from the
// CPU's grid (terrain_density.comp). A kernel that calls it on baked ground needs the CPU's gate as a uniform.
float biomeShape(vec3 dir, float h, float fp) {
    if (planetMoon != 0 || h < 2.0) return 0.0;
    vec2 cl = climateAt(dir, h);
    precise float hot = tSmooth(16.0, 20.0, cl.x);
    precise float desert = hot * tSmooth(0.27, 0.2, cl.y);
    precise float badlands = hot * tSmooth(0.2, 0.27, cl.y) * (1.0 - tSmooth(0.36, 0.42, cl.y));
    precise float swamp = tSmooth(0.7, 0.82, cl.y) * tSmooth(9.0, 15.0, cl.x) * (1.0 - tSmooth(60.0, 110.0, h));
    if (desert + badlands + swamp < 1e-3) return 0.0;
    precise float x = dir.x * planetRadius, y = dir.y * planetRadius, z = dir.z * planetRadius;
    precise float dh = 0.0;
    if (desert > 0.0 && fp < 48.0) {
        precise float warp = 2.2 * fractal(N_BIOME_JITTER, 2, x * 0.25, y * 0.25, z * 0.25);
        precise float along = x * 0.8 + z * 0.6;
        precise float u = xdiv(along, 55.0) + warp;
        precise float fu = u - floor(u), tri = 1.0 - abs(2.0 * fu - 1.0), sm = tri * tri * (3.0 - 2.0 * tri);
        precise float crest = sm * sm;
        precise float swell = 0.55 + 0.45 * fractal(N_MOIST, 1, x * 6.0, y * 6.0, z * 6.0);
        dh += desert * crest * 9.0 * swell * tSmooth(4.0, 20.0, h) * clamp(2.0 - xdiv(fp, 24.0), 0.0, 1.0);
    }
    if (swamp > 0.0) {
        precise float floorH = 3.5 + 1.5 * fractal(N_BIOME_JITTER, 1, x, y, z);
        if (h > floorH) dh += (floorH - h) * 0.85 * swamp;
    }
    return dh;
}

// PlanetField::elevationBase: the height map without rivers, lakes and ponds.
float elevationBase(vec3 dir, float fp) {
    Land l = landAt(dir, fp);
    if (planetMoon != 0) return l.h;
    precise float h = l.h + l.detail;
    precise float r = h + biomeShape(dir, h, fp);
    return r;
}

// ---------------------------------------------------------------------------------------------
// Density near the surface (Plan 6 step 4, #147): PlanetField::densityNear and its parts (terrain3D,
// rockFeature, caves, floatingIsland) from voxel.cpp. More uniforms: mantleRadius, islandCount; and the
// includer defines islandData(i, k): vec4 k of island i: (cell x, y, z, ok), (dir, waist), (r, depth, -, -).

#define ISO_LEVEL 0.5
#define DENSITY_GRADIENT 0.25
#define K_TUNNEL_LEVEL 0.096
#define K_CAVERN_LEVEL 0.68
#define K_BAND_BELOW 16.0
#define K_BAND_ABOVE 50.0
#define K_BOULDER_CELL 24.0
#define K_BOULDER_MAX 5.0
// (#4835) Stone size classes: cell size, radius min/max, cell occupancy share, hash seed (voxel.cpp kStone*).
const float K_STONE_CELL[4] = float[4](8.0, 16.0, 32.0, 64.0);
const float K_STONE_ICELL[4] = float[4](0.125, 0.0625, 0.03125, 0.015625); // 1 / K_STONE_CELL, exact
const float K_STONE_RMIN[4] = float[4](0.3, 0.8, 1.8, 3.2);
const float K_STONE_RMAX[4] = float[4](0.8, 1.8, 3.2, 5.0);
const float K_STONE_OCC[4] = float[4](0.22, 0.14, 0.09, 0.05);
const uint K_STONE_SEED[4] = uint[4](0x510e01u, 0x9a3c27u, 0x2f7b13u, 0x6d48a9u);
#define K_ISLAND_CELL 4000.0

uniform float mantleRadius;
int islandCount = 0;   // set per block by the includer
int caveSegCount = 0;  // (#615 step 2) the block's cave segments, set by the includer (caveSegData)
int cavesGraph = 0;    // 1: graph tunnels instead of the noise tunnels (RAYLIBGAME_CAVES=1)
int caveWalls = 1;     // (#1022) 1: the larger-outcrop walls (default); 0: the v22 walls (RAYLIBGAME_CAVE_WALLS=0)

float waveSin(float x) {
    precise float u = x * 0.15915494, f = u - floor(u);
    precise float r = f < 0.5 ? 16.0 * f * (0.5 - f) : -16.0 * (f - 0.5) * (1.0 - f);
    return r;
}
float vlen(vec3 v) { precise float s = v.x * v.x + v.y * v.y + v.z * v.z; return xsqrt(s); }
float vdot(vec3 a, vec3 b) { precise float s = a.x * b.x + a.y * b.y + a.z * b.z; return s; }

// PlanetField::terrain3D with the column given (mask, f).
float terrain3D(vec3 p, float d, float surface, float fp, float mask, float f) {
    if (planetMoon != 0 || d < 1e-3) return 0.0;
    precise float h = d - surface;
    if (h < -K_BAND_BELOW || h > K_BAND_ABOVE) return 0.0;
    vec3 dir = pointDir(p, d);
    if (mask <= 0.0) return 0.0;
    precise float amp = 16.0 * (0.5 + 1.5 * f), top = 20.0 + 26.0 * f;
    precise float hs = h * 0.6;
    precise vec3 q = vec3(p.x - dir.x * hs, p.y - dir.y * hs, p.z - dir.z * hs);
    precise float w = 9.0 * fractalLimited(N_WARP3, 2, fp, q.x, q.y, q.z);
    q = vec3(q.x + w, q.y - 0.7 * w, q.z + 0.4 * w);
    precise float n = fractalLimited(N_CLIFFS, 3, fp, q.x, q.y, q.z);
    precise float shape = n + 0.3 * (1.0 - 2.0 * abs(n)) + 0.15;
    precise float fade = (1.0 - tSmooth(3.0, top, h)) * tSmooth(-16.0, -8.0, h);
    precise float r = max(amp * mask * shape * fade, -3.0);
    return r;
}

uint pondHash(int x, int y, int z, uint seed) {
    uint h = uint(x) * 73856093u ^ uint(y) * 19349663u ^ uint(z) * 83492791u ^ seed * 2654435761u;
    h ^= h >> 16; h *= 0x7feb352du; h ^= h >> 15; h *= 0x846ca68bu; h ^= h >> 16;
    return h;
}
float pondUnit(inout uint h) { h = h * 1664525u + 1013904223u; precise float r = float(h >> 8) * (1.0 / 16777216.0); return r; }

// Whether the stone at cell point c is surely more than `lim` m across the surface from the point's direction, so the exact
// distance below would skip it too. Fast approximations: their error is centimetres, the margin a metre.
bool farFromPoint(vec3 c, vec3 dir, float lim) {
    vec3 e = c * inversesqrt(dot(c, c)) - dir;
    float l = lim + 1.0;
    return dot(e, e) * planetRadius * planetRadius > l * l;
}

// PlanetField::rockFeature: metres inside the nearest tor or boulder (< 0 outside).
float rockFeature(vec3 p, float d, float surface, float fp) {
    if (planetMoon != 0 || d < 1e-3) return -1e9;
    precise float w = clamp(2.0 - fp * 0.25, 0.0, 1.0);
    precise float h = d - surface;
    if (w <= 0.0 || h > 14.0 || h < -3.0) return -1e9; // tops reach 12 m (#242)
    precise float elev = surface - planetRadius;
    if (elev < 4.0) return -1e9;
    precise float best = -1e9;
    precise float maskAt = fractal(N_ROCK_MASK, 2, p.x, p.y, p.z) + 0.2 * tSmooth(150.0, 600.0, elev);
    precise float mask = tSmooth(0.5, 0.75, maskAt);
    vec3 dir = pointDir(p, d);
    precise vec3 s = vec3(dir.x * planetRadius, dir.y * planetRadius, dir.z * planetRadius);
    if (mask > 0.0) {
        precise float n = fractal(N_ROCKS, 2, s.x, s.y, s.z);
        precise float top = (3.0 + 9.0 * mask) * (0.6 + 0.4 * snoise(s.x * 0.01, s.y * 0.01, s.z * 0.01));
        precise float ff = clamp(xdiv(h, max(top, 0.5)), 0.0, 1.0);
        precise float phase = h * 2.1 + n * 9.0;
        precise float thr = 0.3 - 0.06 * ff * ff + 0.04 * waveSin(phase) * (1.0 - tSmooth(0.35, 0.7, ff));
        precise float side = (n - thr) * 14.0;
        best = max(best, min(side, top - h) * w);
    }
    precise float reach = K_BOULDER_MAX * 1.3;
    int x0 = xfloorDiv(s.x - reach, K_BOULDER_CELL), x1 = xfloorDiv(s.x + reach, K_BOULDER_CELL);
    int y0 = xfloorDiv(s.y - reach, K_BOULDER_CELL), y1 = xfloorDiv(s.y + reach, K_BOULDER_CELL);
    int z0 = xfloorDiv(s.z - reach, K_BOULDER_CELL), z1 = xfloorDiv(s.z + reach, K_BOULDER_CELL);
    for (int cz = z0; cz <= z1; ++cz)
        for (int cy = y0; cy <= y1; ++cy)
            for (int cx = x0; cx <= x1; ++cx) {
                uint hh = pondHash(cx, cy, cz, uint(planetRadius * 3.0) ^ 0xb01du);
                if (!(pondUnit(hh) < 0.16)) continue;
                precise float ux = pondUnit(hh);
                precise float uy = pondUnit(hh);
                precise float uz = pondUnit(hh);
                precise vec3 c = vec3((float(cx) + ux) * K_BOULDER_CELL, (float(cy) + uy) * K_BOULDER_CELL, (float(cz) + uz) * K_BOULDER_CELL);
                precise float u = pondUnit(hh);
                precise float br = 1.2 + (K_BOULDER_MAX - 1.2) * u * u;
                if (farFromPoint(c, dir, br * 1.3)) continue;
                precise float len = vlen(c);
                if (!(len > 1.0)) continue;
                precise float il = xdiv(1.0, len);
                precise vec3 bdir = vec3(c.x * il, c.y * il, c.z * il);
                precise vec3 q = vec3(bdir.x * planetRadius, bdir.y * planetRadius, bdir.z * planetRadius);
                if (!(xfloorDiv(q.x, K_BOULDER_CELL) == cx && xfloorDiv(q.y, K_BOULDER_CELL) == cy && xfloorDiv(q.z, K_BOULDER_CELL) == cz)) continue;
                precise float lift = br * (0.1 + 0.3 * pondUnit(hh));
                precise vec3 dd = vec3(bdir.x - dir.x, bdir.y - dir.y, bdir.z - dir.z);
                precise float horiz = vlen(dd) * planetRadius;
                if (horiz > br * 1.3) continue;
                precise float vert = xdiv(h - lift, 0.75);
                precise float lump = 0.25 * br * fractal(N_ROCKS, 2, p.x * 1.7, p.y * 1.7, p.z * 1.7);
                precise float rr = horiz * horiz + vert * vert;
                best = max(best, (br + lump - xsqrt(rr)) * w);
            }
    return best;
}

// (#4835) PlanetField::stoneField: metres inside the nearest stone of the four size classes (< 0 outside).
float stoneField(vec3 p, float d, float surface, float fp) {
    if (planetMoon != 0 || d < 1e-3) return -1e9;
    precise float w = clamp(2.0 - fp * 0.25, 0.0, 1.0);
    precise float h = d - surface;
    if (w <= 0.0 || h > 6.0 || h < -3.0) return -1e9;
    precise float elev = surface - planetRadius;
    if (elev < 4.0) return -1e9;
    precise float best = -1e9;
    vec3 dir = pointDir(p, d);
    precise vec3 s = vec3(dir.x * planetRadius, dir.y * planetRadius, dir.z * planetRadius);
    for (int cls = 0; cls < 4; ++cls) {
        precise float cell = K_STONE_CELL[cls], reach = K_STONE_RMAX[cls] * 1.3;
        float icell = K_STONE_ICELL[cls];
        int x0 = int(floor((s.x - reach) * icell)), x1 = int(floor((s.x + reach) * icell));
        int y0 = int(floor((s.y - reach) * icell)), y1 = int(floor((s.y + reach) * icell));
        int z0 = int(floor((s.z - reach) * icell)), z1 = int(floor((s.z + reach) * icell));
        for (int cz = z0; cz <= z1; ++cz)
            for (int cy = y0; cy <= y1; ++cy)
                for (int cx = x0; cx <= x1; ++cx) {
                    uint hh = pondHash(cx, cy, cz, uint(planetRadius * 3.0) ^ K_STONE_SEED[cls]);
                    if (pondUnit(hh) >= K_STONE_OCC[cls]) continue;
                    precise float ux = pondUnit(hh);
                    precise float uy = pondUnit(hh);
                    precise float uz = pondUnit(hh);
                    precise vec3 c = vec3((float(cx) + ux) * cell, (float(cy) + uy) * cell, (float(cz) + uz) * cell);
                    precise float u = pondUnit(hh);
                    precise float r = K_STONE_RMIN[cls] + (K_STONE_RMAX[cls] - K_STONE_RMIN[cls]) * u * u;
                    if (farFromPoint(c, dir, r * 1.3)) continue;
                    precise float len = vlen(c);
                    if (len < 1.0) continue;
                    precise float il = xdiv(1.0, len);
                    precise vec3 bdir = vec3(c.x * il, c.y * il, c.z * il);
                    precise vec3 q = vec3(bdir.x * planetRadius, bdir.y * planetRadius, bdir.z * planetRadius);
                    if (int(floor(q.x * icell)) != cx || int(floor(q.y * icell)) != cy || int(floor(q.z * icell)) != cz) continue;
                    precise float lift = r * (0.1 + 0.3 * pondUnit(hh));
                    precise vec3 dd = vec3(bdir.x - dir.x, bdir.y - dir.y, bdir.z - dir.z);
                    precise float horiz = vlen(dd) * planetRadius;
                    if (horiz > r * 1.3) continue;
                    precise float a = xdiv(horiz, r), b = xdiv(h - lift, 0.8 * r);
                    precise float a2 = a * a, b2 = b * b;
                    precise float val = (1.0 - a2 * a2 - b2 * b2) * r * w;
                    best = max(best, val);
                }
    }
    return best;
}

float islandTop(vec3 p, float q) {
    precise float hills = fractal(N_DETAIL, 2, p.x * 1.4, p.y * 1.4, p.z * 1.4);
    precise float t = 4.0 + 10.0 * max(hills, -0.2) * (1.0 - q * q);
    const float step_ = 5.0;
    precise float terr = xdiv(t, step_), fr = terr - floor(terr);
    precise float terraced = (floor(terr) + tSmooth(0.65, 0.9, fr)) * step_;
    precise float cliffMask = tSmooth(0.0, 0.3, fractal(N_RUGGED, 1, p.x * 8.0, p.y * 8.0, p.z * 8.0));
    t += (terraced - t) * cliffMask;
    precise float r = t + 2.0 * (1.0 - q);
    return r;
}

vec4 islandData(int i, int k);
vec4 caveSegData(int i, int k); // (#615 step 2) segment i: (a, ra), (b, rb), (up, flat)

// PlanetField::floatingIsland: metres inside an island (< 0 outside).
float floatingIsland(vec3 p, float d) {
    precise float sc = xdiv(planetRadius, d);
    precise vec3 s = vec3(p.x * sc, p.y * sc, p.z * sc);
    ivec3 cell = ivec3(xfloorDiv(s.x, K_ISLAND_CELL), xfloorDiv(s.y, K_ISLAND_CELL), xfloorDiv(s.z, K_ISLAND_CELL));
    int found = -1;
    for (int i = 0; i < islandCount; ++i) {
        vec4 c = islandData(i, 0);
        if (ivec3(c.xyz) == cell) { found = i; break; }
    }
    if (found < 0) return -1e9;
    vec4 dw = islandData(found, 1), rd = islandData(found, 2);
    vec3 idir = dw.xyz;
    float waist = dw.w, ir = rd.x, idepth = rd.y;
    precise float pd = vdot(p, idir);
    precise float along = pd - waist;
    if (along > 30.0 || along < -idepth - 6.0) return -1e9;
    precise vec3 lat3 = vec3(p.x - idir.x * pd, p.y - idir.y * pd, p.z - idir.z * pd);
    precise float lateral = vlen(lat3);
    if (lateral > ir * 1.5) return -1e9;
    precise float wobble = 0.35 * fractal(N_DETAIL, 2, p.x * 0.8, p.y * 0.8, p.z * 0.8) + 0.1 * fractal(N_DETAIL, 2, p.x * 2.5, p.y * 2.5, p.z * 2.5);
    precise float lumpX = p.x * 2.0 + 31.0;
    precise float lump = fractal(N_DETAIL, 2, lumpX, p.y * 2.0, p.z * 2.0);
    precise float rr = ir * (1.0 + wobble), q = clamp(xdiv(lateral, rr), 0.0, 1.0);
    precise float top = islandTop(p, q);
    precise float oq = 1.0 - q;
    precise float bottom = -idepth * (0.75 + 0.25 * lump) * (oq * xsqrt(xsqrt(oq))) - 2.0;
    return min(min(top - along, along - bottom), rr - lateral);
}

// PlanetField::densityNear with the column given.
// (#615 step 3) The graph tunnels' distance at q and `solid` (rubble aprons): PlanetField's CaveGraphDistance (voxel.cpp),
// the same operations in the same order. Every sum handed to xdiv / xsqrt sits in a precise variable first (else the
// compiler may fuse it into FMAs and miss the CPU by an ulp).
// (#1465) The segment kinds' table (kCK_*, caveKindIndex), generated from src/engine/cavekinds.h at load:
#pragma cave_kinds
float caveGraphDistance(vec3 q, out float solid) {
    solid = -1e9;
    bool any = false;
    precise float swell = 0.0, lev = 0.0, tilt = 0.0, pocket = 0.0, rub = 0.0, shift = 0.0, big = 0.0;
    precise float m = 1e9;
    for (int i = 0; i < caveSegCount; ++i) {
        vec4 lo = caveSegData(i, 3), hi = caveSegData(i, 4);
        if (q.x < lo.x || q.y < lo.y || q.z < lo.z || q.x > hi.x || q.y > hi.y || q.z > hi.z) continue;
        if (!any) {
            any = true; // every a * b + c handed to fractal() sits in a precise variable (arguments may be fused into FMAs)
            // Factors = features per metre x (1 / the noise's own base frequency), as CaveGraphDistance (voxel.cpp).
            precise float qx = q.x * 13.5, qy = q.y * 13.5, qz = q.z * 13.5;
            precise float qx17 = qx + 17.0, qy29 = qy + 29.0, qz41 = qz + 41.0;
            precise float wx, wy, wz;
            wx = q.x + 3.0 * fractal(N_CAVES_A, 1, qx17, qy, qz);
            wy = q.y + 3.0 * fractal(N_CAVES_A, 1, qx, qy29, qz);
            wz = q.z + 3.0 * fractal(N_CAVES_A, 1, qx, qy, qz41);
            swell = 1.0 + 0.3 * fractal(N_CAVES_B, 1, wx * 15.0, wy * 15.0, wz * 15.0);
            lev = 0.45 + 0.25 * fractal(N_CAVERNS, 1, wx * 13.2, wy * 13.2, wz * 13.2);
            precise float tx = wx * 35.0 + 7.0;
            tilt = 0.6 * fractal(N_CAVE_MOUTHS, 1, tx, wy * 35.0, wz * 35.0);
            precise float px = wx * 14.0 + 53.0;
            pocket = max(0.0, fractal(N_DETAIL, 1, px, wy * 14.0, wz * 14.0));
            precise float rx = wx * 35.0 + 71.0;
            rub = fractal(N_DETAIL, 1, rx, wy * 35.0, wz * 35.0);
            precise float sx = wx * 6.0 + 13.0;
            shift = 0.4 * fractal(N_CAVES_B, 1, sx, wy * 6.0, wz * 6.0);
            precise float gx = wx * 22.0 + 91.0;
            big = fractal(N_CAVERNS, 1, gx, wy * 22.0, wz * 22.0);
        }
        vec4 A = caveSegData(i, 0), Bs = caveSegData(i, 1), U = caveSegData(i, 2), Sd = caveSegData(i, 5);
        precise float abx = Bs.x - A.x, aby = Bs.y - A.y, abz = Bs.z - A.z;
        precise float apx = q.x - A.x, apy = q.y - A.y, apz = q.z - A.z;
        precise float num = apx * abx + apy * aby + apz * abz;
        precise float den = abx * abx + aby * aby + abz * abz;
        precise float t = clamp(xdiv(num, den), 0.0, 1.0);
        precise float hx = apx - abx * t, hy = apy - aby * t, hz = apz - abz * t;
        precise float hv = hx * U.x + hy * U.y + hz * U.z;
        precise float hhx = hx - U.x * hv, hhy = hy - U.y * hv, hhz = hz - U.z * hv;
        precise float hs = hhx * Sd.x + hhy * Sd.y + hhz * Sd.z;
        precise float r = A.w + (Bs.w - A.w) * t;
        int ki = caveKindIndex(lo.w);                                // (#1465) the kind's row (cavekinds.h): 0 passage, 1 mouth, 2 solid, 3 chamber
        if (kCK_solid[ki] == 1) {
            precise float va = xdiv(hv, U.w);
            precise float la2 = hhx * hhx + hhy * hhy + hhz * hhz + va * va;
            precise float la = xsqrt(la2);
            precise float rr = r * (1.0 + 0.3 * rub);
            solid = max(solid, rr - la);
            continue;
        }
        if (ki == 8) {                                              // (#2528) Alcove: as CaveGraphDistance (voxel.cpp)
            if (den < 1e-6) continue;
            precise float depth = xsqrt(den);
            precise float along = xdiv(num, depth);
            precise float dv = max(-U.w - hv, hv - A.w);
            precise float cand = max(max(-along, along - depth), max(dv, abs(hs) - Bs.w));
            m = min(m, cand);
            continue;
        }
        precise float bk = kCK_outline[ki];
        precise float rough = 1.0 + bk * big;
        precise float rs = swell * rough;
        if (kCK_scale[ki] == 1) {                                     // (#1116) a chamber's swell and outline at a passage's size
            precise float hk = min(1.0, xdiv(8.0, r));
            precise float sw0 = swell - 1.0;
            precise float sw1 = sw0 * hk;
            precise float sw = 1.0 + sw1;
            precise float rg0 = rough - 1.0;
            precise float rg1 = rg0 * hk;
            precise float rg = 1.0 + rg1;
            rs = sw * rg;
        }
        precise float rw = r * max(0.7, rs);
        precise float pk = hv > 0.0 ? pocket : 0.0;
        precise float sh = shift;
        if (kCK_wander[ki] == 1) {                                    // (#1465) caverns: pockets and wander at a passage's size
            precise float wk = min(1.0, xdiv(8.0, r));
            pk = pk * wk; sh = shift * wk;
        }
        precise float vfac = U.w * (1.0 + 0.5 * pk);
        precise float hp = hs - sh * rw;
        precise float hvM = hv - 0.5 * hp;
        precise float hvT = kCK_lopsided[ki] == 1 ? hvM : hv;
        precise float v2 = xdiv(hvT, vfac);
        precise float lh = hhx * hhx + hhy * hhy + hhz * hhz - hs * hs + hp * hp;
        precise float v22 = v2 * v2;
        precise float l2 = max(0.0, lh) + v22;
        precise float len = xsqrt(l2);
        precise float rub6 = kCK_rubble[ki] * max(0.0, rub);
        precise float rubble = kCK_rubble[ki] > 0.0 ? rub6 : 0.0;
        precise float levK = kCK_fixedLevel[ki] >= 0.0 ? kCK_fixedLevel[ki] : lev;
        precise float tiltK = kCK_tilt[ki] == 1 ? tilt : 0.0;
        precise float flo = kCK_floorR[ki] > 0.0 ? kCK_floorR[ki] * r : levK * rw;
        precise float floorCut = (0.0 - hv) - flo * U.w + 0.5 * tiltK * hp + rubble;
        // (#1022) Noise grows the wall inward, looked up at a point squeezed radially toward the wall (no voids behind it).
        precise float intrude = 0.0;
        precise float core = 0.5 * rw, far_ = rw + 40.0;
        if (len > core && len < far_) {
            precise float hl2 = hx * hx + hy * hy + hz * hz;
            precise float hl = xsqrt(hl2);
            if (hl > 1e-3) {
                precise float rw90 = 0.9 * rw;
                precise float sq = xdiv(rw90, kCK_slot[ki] == 1 ? len : hl);   // (#1076: a slot squeezes in its own measure, as voxel.cpp)
                precise float sc = 0.1 + sq;
                precise float px = A.x + abx * t + hx * sc, py = A.y + aby * t + hy * sc, pz = A.z + abz * t + hz * sc;
                bool v22 = caveWalls == 0;                                   // (#1022) 1: ~9 m forms, ~3.2 m creases; 0: v22
                int o3 = v22 ? 3 : 2, o1 = v22 ? 2 : 1;
                precise float f3 = v22 ? 24.5 : 7.8, f1 = v22 ? 135.0 : 47.0;
                precise float g3 = v22 ? 2.6 : 2.9, g1 = v22 ? 1.4 : 0.8;
                precise float p3x = px * f3 + 101.0;
                precise float r3 = fractal(N_DETAIL, o3, p3x, py * f3, pz * f3);
                precise float p1x = px * f1 + 7.0;
                precise float r1 = fractal(N_CAVES_B, o1, p1x, py * f1, pz * f1);
                precise float cr = 0.3 - abs(r1);
                precise float g1k = g1 * kCK_crease[ki];                       // (#2431: chambers 0.5, as voxel.cpp)
                precise float wn0 = 0.35 + g3 * r3 + g1k * cr;
                precise float wn = max(0.0, wn0);
                precise float fnum = len - 0.5 * rw;
                precise float fden = 0.4 * rw;
                precise float fa = xdiv(fnum, fden);
                precise float fc = clamp(fa, 0.0, 1.0);
                precise float fade = fc * fc * (3.0 - 2.0 * fc);
                precise float akk = kCK_intrude[ki];
                precise float ra = kCK_outcropCap[ki] > 0.0 ? min(rw, kCK_outcropCap[ki]) : rw; // (#1116: chambers 4 m, as voxel.cpp)
                intrude = akk * ra * fade * wn;
            }
        }
        precise float lw = len - rw + intrude;
        precise float cand = max(lw, floorCut);
        if (kSminK > 0.0) {
            precise float sminH = clamp(0.5 + xdiv(0.5 * (cand - m), kSminK), 0.0, 1.0);
            m = cand + sminH * (m - cand) - kSminK * sminH * (1.0 - sminH);
        } else {
            m = min(m, cand);
        }
    }
    return m;
}

// (#615 step 1) The caves in one place, bit-exact with PlanetField::caveDistance (voxel.cpp): metres to the nearest cave
// wall (< 0 inside; 1e9 where none reaches). Worm tunnels with #549's mouth regions (thin roofs collapse; #971: not in wet
// lowlands, cwet) and caverns.
float caveDistance(vec3 p, float d, float depth, float fp, float cwet, out float solid) {
    solid = -1e9;
    precise float caveWeight = clamp(2.0 - fp * 0.125, 0.0, 1.0);
    if (cavesGraph == 1) { // (#615 step 2) graph tunnels (no mouths yet) and the caverns: as PlanetField::caveDistance
        precise float mg = 1e9;
        if (caveWeight > 0.0 && depth > -12.0 && d > mantleRadius + 20.0) { // (#615 step 3: up to the surface at mouths)
            if (depth > -12.0 && caveSegCount > 0) { precise float sol; mg = caveGraphDistance(p, sol) + (1.0 - caveWeight) * 20.0; if (sol > -1e8) { precise float so = sol - (1.0 - caveWeight) * 20.0; solid = so; } }
            // (#1058) no noise caverns with graph caves: chambers in the graph replace them
        }
        return mg;
    }
    precise float caveTop = 5.0;
    precise float mouth = 0.0; // #549: in mouth regions tunnels open at full width where they meet the surface
    if (depth < 14.0 && depth > -14.0 && caveWeight > 0.0 && planetMoon == 0) { mouth = tSmooth(0.3, 0.45, fractal(N_CAVE_MOUTHS, 1, p.x, p.y, p.z)); if (mouth > 0.0) mouth = mouth * (1.0 - cwet); caveTop = 5.0 - 7.5 * mouth; } // (#971) wet lowlands keep their roofs
    // #549: in mouth regions a roof thinner than 4 m collapses.
    precise float gate = mouth > 0.0 ? -14.0 : caveTop;
    precise float m = 1e9;
    if (caveWeight > 0.0 && depth > gate && d > mantleRadius + 20.0) {
        precise float near_ = 2.0 * max(fp, 1.0) + 2.0;
        precise float reach = mouth > 0.0 ? max(near_, 4.0 + 1.0 - depth) : near_;
        precise float a = abs(fractal(N_CAVES_A, 2, p.x, p.y, p.z));
        if ((a - K_TUNNEL_LEVEL) * 100.0 <= reach) {
            precise float top = clamp((depth - caveTop) * 0.125, 0.0, 1.0);
            top = top + (1.0 - top) * mouth;
            precise float fade = top * xdivMin1(d - mantleRadius - 20.0, 10.0);
            precise float t = max(a, abs(fractal(N_CAVES_B, 2, p.x, p.y, p.z)));
            m = (t - K_TUNNEL_LEVEL) * 100.0 + (1.0 - fade * caveWeight) * 20.0;
            if (mouth > 0.0 && m > 0.0) {
                precise float roof = depth + m;
                precise float c = mouth * clamp((4.0 + 1.0 - roof) * 0.5, 0.0, 1.0);
                m = m + (-2.0 - m) * c;
            }
        }
        if (depth > 30.0 && d > mantleRadius + 40.0) { // (these depths mirror kDepth, src/engine/depthtable.h; --test-terrain-gpu checks)
            precise float fade = xdivMin1(depth - 30.0, 20.0) * xdivMin1(d - mantleRadius - 40.0, 20.0);
            precise float c = fractal(N_CAVERNS, 2, p.x, p.y * 1.4, p.z);
            m = min(m, (K_CAVERN_LEVEL - c) * 120.0 + (1.0 - fade * caveWeight) * 30.0);
        }
    }
    return m;
}

float densityNear(vec3 p, float d, float surface, float fp, float cmask, float cf, float cwet, float criver) { // cwet (#971): the wet lowland column; criver (#1438): the river channel
    precise float v = ISO_LEVEL + DENSITY_GRADIENT * (surface - d);
    precise float depth = surface - d;
    if (depth < K_BAND_BELOW && depth > -K_BAND_ABOVE) v += DENSITY_GRADIENT * terrain3D(p, d, surface, fp, cmask, cf);
    precise float river = abs(depth) < 14.0 ? criver : 0.0; // (#1438) faded out in river channels, as the CPU
    precise float noStones = river > 1.001 ? river - 1.0 : 0.0; // (#5827) over 1: the S0 spot's box, as the CPU
    if (noStones > 0.0) river = 1.0;
    if (abs(depth) < 6.0) v += DENSITY_GRADIENT * 1.5 * (1.0 - river) * fractalLimited(N_DETAIL, 2, fp, p.x, p.y * 1.3, p.z);
    if (depth < 3.0 && depth > -14.0) {
        precise float m = rockFeature(p, d, surface, fp) - 16.0 * river; // (#1438)
        if (m > -4.0) v = max(v, ISO_LEVEL + DENSITY_GRADIENT * m);
    }
    // (#4835) Stone size classes merge like the boulders; stoneField gates and fades.
    if (depth < 3.0 && depth > -14.0) {
        precise float m = stoneField(p, d, surface, fp) - 16.0 * noStones;
        if (m > -4.0) v = max(v, ISO_LEVEL + DENSITY_GRADIENT * m);
    }
    { // caves (#615 step 1: caveDistance, bit-exact with the CPU's)
        precise float solid;
        precise float m = caveDistance(p, d, depth, fp, cwet, solid);
        precise float near_ = 2.0 * max(fp, 1.0) + 2.0;
        if (m < near_) v = min(v, ISO_LEVEL + DENSITY_GRADIENT * m);
        if (solid > -4.0) { precise float vs = ISO_LEVEL + DENSITY_GRADIENT * solid; v = max(v, vs); } // (#615 step 3) rubble aprons, after the carve
    }
    if (depth < -15.0 && planetMoon == 0) {
        precise float m = floatingIsland(p, d);
        if (m > -4.0) v = max(v, ISO_LEVEL + DENSITY_GRADIENT * m);
    }
    return v;
}
