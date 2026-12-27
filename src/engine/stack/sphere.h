#ifndef STACK_SPHERE_H
#define STACK_SPHERE_H

// (#2516 planet gate 1) The stack's nodes on a cube-sphere: names, places, neighbours, lengths and areas. Offline tool only.
//
// The game's equiangular mapping (rivers.cpp, kN/kU/kV): face f, node (i, j), i and j from 0 to n, angles (2i - n) / n * 45
// degrees. Nodes on an edge are SHARED: one node, not one per face. All topology works on whole CUBE coordinates, x, y, z in
// -n..n in steps of 2 with at least one at +-n, which are the same number whichever face a node is seen from.
//   NAME   (lowest face the node lies on, i, j there) as one integer. Noise, ties and hashes use the name or the 3D place,
//          never the face or slot a node is stored in.
//   PLACE  mm from the planet's middle, whole numbers; the tangents are the only place with doubles (detmath.h: the same bits
//          on every machine), rounded to 1/2^30 before anything uses them.
#include <array>
#include <cmath>
#include "../detmath.h"
#include "layer.h"

namespace stack {

using Cube = std::array<int32_t, 3>;   // cube coordinates
using Place3 = std::array<int64_t, 3>; // mm

inline int64_t RoundDiv(int64_t a, int64_t b) { return a < 0 ? -((-a + b / 2) / b) : (a + b / 2) / b; } // b > 0; the same for a and -a
inline int64_t Length(const Place3& a, const Place3& b) { const int64_t x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2]; return (int64_t)Isqrt((uint64_t)(x * x + y * y + z * z)); }

struct CubeSphere {
    int n = 0;            // cells along a face's edge, even
    int64_t radius = 0;   // m
    int cell = 0;         // m: a cell at a face's middle, rounded
    std::vector<int32_t> tan; // n + 1, 1/2^30

    CubeSphere(int cells, int64_t metres) : n(cells), radius(metres), cell((int)std::lround(1.57079632679489661923 * metres / cells)), tan(cells + 1) {
        for (int i = 0; i <= n / 2; ++i) {
            tan[n / 2 + i] = i == n / 2 ? 1 << 30 : (int32_t)std::lround(det::Tan(2.0 * i / n * 0.78539816339744830962) * (1 << 30));
            tan[n / 2 - i] = -tan[n / 2 + i];
        }
    }
    int side() const { return n + 1; }
    // face f = axis * 2 + (looks down the axis): u along the next axis, v along the one after, turned on the negative faces
    static int Axis(int f) { return f >> 1; }
    static int Sign(int f) { return f & 1 ? -1 : 1; }
    Cube cube(int f, int i, int j) const {
        Cube p; const int a = Axis(f), s = Sign(f);
        p[a] = s * n; p[(a + 1) % 3] = 2 * i - n; p[(a + 2) % 3] = s * (2 * j - n);
        return p;
    }
    bool on(const Cube& p, int f) const { return p[Axis(f)] == Sign(f) * n; }
    void at(const Cube& p, int f, int& i, int& j) const { const int a = Axis(f); i = (p[(a + 1) % 3] + n) / 2; j = (Sign(f) * p[(a + 2) % 3] + n) / 2; }
    int32_t name(const Cube& p) const {
        for (int f = 0; f < 6; ++f) if (on(p, f)) { int i, j; at(p, f, i, j); return (f * side() + j) * side() + i; }
        return -1;
    }
    Cube cubeOf(int32_t name) const { return cube(name / (side() * side()), name % side(), name / side() % side()); }
    Place3 place(const Cube& p) const {
        const int64_t t[3] = { tan[(p[0] + n) / 2], tan[(p[1] + n) / 2], tan[(p[2] + n) / 2] };
        const int64_t norm = (int64_t)Isqrt((uint64_t)(t[0] * t[0]) + (uint64_t)(t[1] * t[1]) + (uint64_t)(t[2] * t[2]));
        return { RoundDiv(t[0] * radius * 1000, norm), RoundDiv(t[1] * radius * 1000, norm), RoundDiv(t[2] * radius * 1000, norm) };
    }
    // The neighbours, each once: 8, at a corner of the cube 6. straight: those that share a cell side (4, at a corner 3).
    // Ordered by name.
    struct Link { int32_t name; bool straight; Cube p; };
    int around(const Cube& p, Link out[8]) const {
        int count = 0;
        for (int f = 0; f < 6; ++f) {
            if (!on(p, f)) continue;
            int i, j; at(p, f, i, j);
            for (int y = std::max(0, j - 1); y <= std::min(n, j + 1); ++y)
                for (int x = std::max(0, i - 1); x <= std::min(n, i + 1); ++x) {
                    if (x == i && y == j) continue;
                    const Cube o = cube(f, x, y); const int32_t id = name(o);
                    bool known = false;
                    for (int k = 0; k < count; ++k) known = known || out[k].name == id;
                    if (!known) out[count++] = { id, x == i || y == j, o };
                }
        }
        std::sort(out, out + count, [](const Link& a, const Link& b) { return a.name < b.name; });
        return count;
    }
};

// Link lengths (mm) and node areas (m2) of ONE face; every face has the same, by symmetry. An area is a quarter of each cell
// that meets at the node, on every face, so the areas of all nodes add up to the planet.
struct SphereTable {
    enum { kU = 0, kV, kUV, kVU, kLinks }; // to (i+1, j), (i, j+1), (i+1, j+1), and from (i+1, j) to (i, j+1)
    int side = 0;
    std::vector<int32_t> len[kLinks], area; // [j * side + i]; 0 where the link leaves the face
    explicit SphereTable(const CubeSphere& s) : side(s.side()) {
        const int S = side, n = s.n; const size_t N = (size_t)S * S;
        for (auto& l : len) l.assign(N, 0);
        area.assign(N, 0);
        std::vector<Place3> p(N);
        for (int j = 0; j < S; ++j) for (int i = 0; i < S; ++i) p[(size_t)j * S + i] = s.place(s.cube(0, i, j));
        std::vector<int64_t> quarter(N, 0); // 1/1000 m2 of the cells on this face
        for (int j = 0; j < S; ++j)
            for (int i = 0; i < S; ++i) {
                const size_t c = (size_t)j * S + i;
                if (i < n) len[kU][c] = (int32_t)Length(p[c], p[c + 1]);
                if (j < n) len[kV][c] = (int32_t)Length(p[c], p[c + S]);
                if (i == n || j == n) continue;
                len[kUV][c] = (int32_t)Length(p[c], p[c + S + 1]); len[kVU][c] = (int32_t)Length(p[c + 1], p[c + S]);
                int64_t a[3], b[3], x[3]; // half the cross product of the diagonals; cm, so its square fits
                for (int k = 0; k < 3; ++k) { a[k] = RoundDiv(p[c + S + 1][k] - p[c][k], 10); b[k] = RoundDiv(p[c + S][k] - p[c + 1][k], 10); }
                for (int k = 0; k < 3; ++k) x[k] = std::abs(a[(k + 1) % 3] * b[(k + 2) % 3] - a[(k + 2) % 3] * b[(k + 1) % 3]);
                const int64_t cell = (int64_t)Isqrt((uint64_t)(x[0] * x[0] + x[1] * x[1] + x[2] * x[2])) / 20; // 1/1000 m2
                for (const size_t o : { c, c + 1, c + S, c + S + 1 }) quarter[o] += cell / 4;
            }
        for (int j = 0; j < S; ++j)
            for (int i = 0; i < S; ++i) {
                const bool ei = i == 0 || i == n, ej = j == 0 || j == n;
                area[(size_t)j * S + i] = (int32_t)RoundDiv(quarter[(size_t)j * S + i] * (ei && ej ? 3 : ei || ej ? 2 : 1), 1000);
            }
    }
};

// The nodes as stored: six squares of side x side one after another, in any order of faces (`order`, for the tests). The
// slot of a shared node on a face other than its name's is an alias: `real` says which slot holds it.
struct SphereGraph {
    CubeSphere s;
    int side = 0; size_t face = 0, slots = 0, count = 0; // slots of a face, of all, nodes
    int faceAt[6], placeOf[6]; bool plain = true;        // the face at each place, and back; plain: in order
    std::vector<int32_t> real;   // per slot
    std::vector<int32_t> ring;   // per slot: -1 inside (neighbours by offset), else its row in `links`
    std::vector<int32_t> links;  // 8 slots a row, by name; -1: none
    std::vector<int32_t> cycle;  // the same slots in their order round the node, for the triangles between them
    int32_t off[8];

    SphereGraph(const CubeSphere& sphere, const std::array<int, 6>& order = { 0, 1, 2, 3, 4, 5 }) : s(sphere), side(s.side()), face((size_t)side * side), slots(face * 6), real(slots), ring(slots, -1) {
        for (int k = 0; k < 6; ++k) { faceAt[k] = order[k]; placeOf[order[k]] = k; plain = plain && order[k] == k; }
        const int32_t o[8] = { -side - 1, -side, -side + 1, -1, 1, side - 1, side, side + 1 };
        std::copy(o, o + 8, off);
        for (int k = 0; k < 6; ++k)
            for (int j = 0; j < side; ++j)
                for (int i = 0; i < side; ++i) {
                    const size_t c = ((size_t)k * side + j) * side + i;
                    real[c] = (int32_t)c;
                    if (i > 1 && j > 1 && i < s.n - 1 && j < s.n - 1) { ++count; continue; }
                    const Cube p = s.cube(faceAt[k], i, j);
                    real[c] = slot(s.name(p));
                    if (real[c] != (int32_t)c) continue;
                    ++count; ring[c] = (int32_t)(links.size() / 8);
                    CubeSphere::Link l[8]; const int m = s.around(p, l);
                    for (int q = 0; q < 8; ++q) links.push_back(q < m ? slot(l[q].name) : -1);
                    // round the node: each shares a cell side with the next; starts at the lowest name
                    for (int q = 1; q < m; ++q) {
                        CubeSphere::Link near[8]; const int e = s.around(l[q - 1].p, near);
                        for (int z = q; z < m; ++z) {
                            bool joined = false; for (int y = 0; y < e; ++y) joined = joined || (near[y].straight && near[y].name == l[z].name);
                            if (joined) { std::swap(l[q], l[z]); break; }
                        }
                    }
                    for (int q = 0; q < 8; ++q) cycle.push_back(q < m ? slot(l[q].name) : -1);
                }
    }
    int32_t slot(int32_t name) const { return plain ? name : (int32_t)(placeOf[name / face] * face + name % face); }
    int32_t name(size_t c) const { return plain ? (int32_t)c : (int32_t)(faceAt[c / face] * face + c % face); }
    size_t inFace(size_t c) const { return c % face; }
    bool here(size_t c) const { return real[c] == (int32_t)c; }
    Cube cube(size_t c) const { return s.cubeOf(name(c)); }
    int round(size_t c, size_t out[8]) const { // the neighbours in their order round the node; how many
        const int32_t r = ring[c];
        if (r < 0) { static const int at[8] = { 0, 1, 2, 4, 7, 6, 5, 3 }; for (int k = 0; k < 8; ++k) out[k] = (size_t)((int64_t)c + off[at[k]]); return 8; }
        int m = 0; for (const int32_t* l = &cycle[(size_t)r * 8]; m < 8 && l[m] >= 0; ++m) out[m] = (size_t)l[m];
        return m;
    }
    template <class F> void next(size_t c, F&& f) const { // in the order of names
        const int32_t r = ring[c];
        if (r < 0) { for (const int32_t o : off) f((size_t)((int64_t)c + o)); return; }
        for (const int32_t *l = &links[(size_t)r * 8], *e = l + 8; l < e && *l >= 0; ++l) f((size_t)*l);
    }
};

} // namespace stack

#endif // STACK_SPHERE_H
