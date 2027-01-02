// SCRATCH (#6833), print only, never merge. Reads the stored 10 m fields of a run that already exists (no bake).
#define printf(...) fprintf(stderr, __VA_ARGS__)
#include <map>
namespace {

bool Read(const std::string& dir, Field& f) { // frame.cpp's .fld layout
    struct Head { char magic[8]; uint64_t key, hash; int64_t i0, j0; int32_t w, h, cell, pad; } h{};
    FILE* in = fopen((dir + "/" + f.layer + "." + f.name + ".fld").c_str(), "rb"); if (!in) return false;
    bool ok = fread(&h, sizeof h, 1, in) == 1 && !memcmp(h.magic, "STKFLD01", 8);
    if (ok) { f.i0 = h.i0; f.j0 = h.j0; f.w = h.w; f.h = h.h; f.cell = h.cell; f.v.resize((size_t)h.w * h.h); ok = fread(f.v.data(), 4, f.v.size(), in) == f.v.size(); }
    fclose(in);
    return ok;
}

struct Stored {
    Field H, Wa, De, A, dn, L, H25, Up, Ra, F[kColumnFields], fine, loose, slopes;
    bool ok = true;
    void get(const std::string& d, Field& f, const char* layer, const char* name) { f.layer = layer; f.name = name; if (!Read(d, f)) { ok = false; printf("missing %s.%s\n", layer, name); } }
    explicit Stored(const std::string& d) {
        get(d, H, "course10", "height"); get(d, Wa, "course10", "water"); get(d, De, "course10", "deep");
        get(d, A, "rivers25", "area"); get(d, dn, "rivers25", "down"); get(d, L, "rivers25", "lake"); get(d, H25, "rivers25", "height");
        get(d, Up, "plates400", "uplift"); get(d, Ra, "plates400", "rain");
        for (int k = 0; k < kColumnFields; ++k) get(d, F[k], "plates400", kColumnName[k]);
        get(d, fine, "fine10", "height"); get(d, loose, "fine10", "loose"); get(d, slopes, "slopes10", "height");
    }
    FineInputs in() const {
        FineInputs v; v.world = { 0, 0, 24000, 24000 }; v.H = &H; v.Wa = &Wa; v.De = &De; v.A = &A; v.dn = &dn; v.L = &L; v.Up = &Up; v.Ra = &Ra;
        for (int k = 0; k < kColumnFields; ++k) v.F[k] = &F[k];
        return v;
    }
};
const int kX[8] = { 1, -1, 0, 0, 1, -1, 1, -1 }, kY[8] = { 0, 0, 1, -1, 1, 1, -1, -1 };

struct At { // one 10 m node of ground z (a callable of global node indices)
    int64_t link, face; int k; int32_t used, bed, hbed, hused; bool layered;
};
template <class Z> At Read6833(const Stored& s, const FineInputs& in, Z&& z, int64_t i, int64_t j, int32_t loose) {
    At a{}; const Column col = in.column(i * 10, j * 10); const int32_t h = z(i, j);
    a.face = std::max(std::abs(z(i + 1, j) - z(i - 1, j)), std::abs(z(i, j + 1) - z(i, j - 1)));
    for (int k = 0; k < 8; ++k) { const int64_t f = (int64_t)h - z(i + kX[k], j + kY[k]); const int64_t p = f * 1000 / (k < 4 ? 10000 : 14480); if (p > a.link) { a.link = p; a.k = k; } } // permille on the sweeps' own length (1448/1024)
    a.hused = RockHard(col, h, (int)std::max<int64_t>(20, a.face / 200)); a.hbed = RockHard(col, h, 10);
    a.used = loose > 500 ? 600 : 450 + a.hused * 16 / 10; a.bed = loose > 500 ? 600 : 450 + a.hbed * 16 / 10;
    a.layered = Massive(col, h) < 0;
    return a;
}
struct Tally {
    int64_t n = 0, bed = 0, used = 0, used11 = 0, sumBed = 0, sumUsed = 0;
    void add(const At& a) { ++n; bed += a.link > a.bed; used += a.link > a.used; used11 += a.link > a.used * 11 / 10; sumBed += a.bed; sumUsed += a.used; }
    void print(const char* what) const { const double m = (double)std::max<int64_t>(1, n); printf("%-44s n %8lld | over bed stand %5.1f %% | over used stand %5.1f %% | over 1.1x used %5.1f %% | mean stand bed %4.0f used %4.0f\n", what, (long long)n, 100 * bed / m, 100 * used / m, 100 * used11 / m, sumBed / m, sumUsed / m); }
};
// dry layered ground of a box of nodes: all, and by the ground's own steepest link
template <class Z> void Count(const Stored& s, const FineInputs& in, const char* what, Z&& z, int64_t i0, int64_t j0, int64_t i1, int64_t j1) {
    Tally all, s35, s45, s60;
    for (int64_t j = j0; j <= j1; ++j) for (int64_t i = i0; i <= i1; ++i) {
        if (z(i, j) <= 0 || s.Wa.at(i, j) < 50000 || s.L.at(FloorDiv(i * 10 + 12, 25), FloorDiv(j * 10 + 12, 25)) > 0) continue;
        const At a = Read6833(s, in, z, i, j, s.loose.at(i, j)); if (!a.layered) continue;
        all.add(a); if (a.link >= 690) s35.add(a); if (a.link >= 1000) s45.add(a); if (a.link >= 1732) s60.add(a);
    }
    char t[96];
    snprintf(t, sizeof t, "%s all layered dry", what); all.print(t);
    snprintf(t, sizeof t, "%s  link >= 690 (35 deg)", what); s35.print(t);
    snprintf(t, sizeof t, "%s  link >= 1000 (45 deg)", what); s45.print(t);
    snprintf(t, sizeof t, "%s  link >= 1732 (60 deg)", what); s60.print(t);
}

// soft beds alone (the node's own bed at most 350), and the ground with weather5's ledge added at the 10 m nodes
void Closings(const Stored& s, const FineInputs& in, int seed) { // the existing `closing` setting: sweeps after the last cut and uplift
    auto fine = [&](int64_t i, int64_t j) { return s.fine.at(i, j); };
    std::map<std::pair<int64_t, int64_t>, int> cells;
    for (int64_t j = 2; j <= 2398; ++j) for (int64_t i = 2; i <= 2398; ++i) {
        if (s.fine.at(i, j) <= 0 || s.Wa.at(i, j) < 50000 || s.L.at(FloorDiv(i * 10 + 12, 25), FloorDiv(j * 10 + 12, 25)) > 0) continue;
        const At a = Read6833(s, in, fine, i, j, s.loose.at(i, j)); if (a.layered && a.hbed <= 350 && a.link > a.bed) ++cells[{ i / 64, j / 64 }];
    }
    auto most = std::max_element(cells.begin(), cells.end(), [](auto& a, auto& b) { return a.second < b.second; })->first;
    const int64_t wi0 = most.first * 64, wj0 = most.second * 64, wi1 = wi0 + 63, wj1 = wj0 + 63;
    Config cfg; cfg.world = cfg.area = { 0, 0, 24000, 24000 }; cfg.seed = (uint64_t)seed; cfg.threads = 6;
    for (const int closing : { 8, 40, 100 }) {
        FineErosion m; m.s.closing = closing; m.s.box = 640; m.s.atX = wi0 * 10 + 320; m.s.atY = wj0 * 10 + 320;
        ASSERT_TRUE(m.load(in, cfg)); m.run();
        auto z = [&](int64_t i, int64_t j) { const int64_t x = i - m.i0, y = j - m.j0; return x < 0 || y < 0 || x >= m.W || y >= m.D ? s.fine.at(i, j) : m.h[(size_t)y * m.W + x]; };
        int64_t differ = 0, water = 0, lower = 0, higher = 0; for (int64_t j = wj0; j <= wj1; ++j) for (int64_t i = wi0; i <= wi1; ++i) { const int64_t d = z(i, j) - s.fine.at(i, j); differ += d != 0; water += d != 0 && s.Wa.at(i, j) < 0; lower = std::min(lower, d); higher = std::max(higher, d); }
        printf("--- seed %d, box 640 m at %lld %lld (most soft over-limit nodes), closing %d: %lld nodes differ, %lld of them water, %.1f m to +%.1f m\n", seed, (long long)wi0 * 10, (long long)wj0 * 10, closing, (long long)differ, (long long)water, lower / 1e3, higher / 1e3);
        Count(s, in, "   box", z, wi0, wj0, wi1, wj1);
    }
}

void Soft(const Stored& s, const FineInputs& in, int seed) {
    int64_t soft = 0, over = 0, within = 0, over35 = 0, st[2] = {}, sh[2] = {}, n[2] = {};
    auto ledge = [&](int64_t i, int64_t j) {
        const int64_t px = i * 10, py = j * 10; const int64_t gx = (int64_t)s.fine.through(px + 10, py) - s.fine.through(px - 10, py), gy = (int64_t)s.fine.through(px, py + 10) - s.fine.through(px, py - 10);
        const int64_t face = std::clamp<int64_t>(((int64_t)Isqrt((uint64_t)(gx * gx + gy * gy)) / 20 - 360) * 1024 / 480, 0, 1024);
        const int32_t h = s.fine.at(i, j); if (!face || h <= 0) return h;
        return h + (int32_t)((int64_t)(BedHard(in.column(px, py), h, 5, BedAt(px, py, (uint64_t)seed)) - 550) * 2000 / 450 * face / 1024);
    };
    auto fine = [&](int64_t i, int64_t j) { return s.fine.at(i, j); };
    for (int64_t j = 2; j <= 2398; ++j) for (int64_t i = 2; i <= 2398; ++i) {
        if (s.fine.at(i, j) <= 0 || s.Wa.at(i, j) < 50000 || s.L.at(FloorDiv(i * 10 + 12, 25), FloorDiv(j * 10 + 12, 25)) > 0) continue;
        const At a = Read6833(s, in, fine, i, j, s.loose.at(i, j)); if (!a.layered) continue;
        if (a.hbed <= 350) { ++soft; if (a.link > a.bed) { ++over; within += a.link <= a.used; } }
        for (int w = 0; w < 2; ++w) { // 0: fine10; 1: with the ledge
            if (w && a.link < 360) continue;
            const At b = w ? Read6833(s, in, ledge, i, j, s.loose.at(i, j)) : a; const int64_t bed = w ? b.bed : a.bed;
            ++n[w]; sh[w] += b.link > bed; st[w] += b.link >= 1732;
        }
    }
    printf("soft beds (node's own bed <= 350), seed %d: %lld nodes; over bed stand %lld (%.1f %%), of these within the used (face-averaged) stand %lld (%.1f %% of the over ones)\n",
           seed, (long long)soft, (long long)over, 100.0 * over / std::max<int64_t>(1, soft), (long long)within, 100.0 * within / std::max<int64_t>(1, over));
    printf("weather5 ledge added at 10 m nodes, seed %d: layered dry links >= 60 deg: fine10 %lld, with ledge %lld (ledge count: only nodes with fine10 link >= 360)\n", seed, (long long)st[0], (long long)st[1]);
}

} // namespace

TEST(Stack, Print6833) {
    for (const int seed : { 42, 7 }) {
        const Stored s("/cache/karst-" + std::to_string(seed)); ASSERT_TRUE(s.ok);
        const FineInputs in = s.in();
        printf("=== seed %d, stored 24 km fields (no ice, no weather)\n", seed);
        Closings(s, in, seed);
        if (seed != 42) continue;
    }
}
#undef printf
