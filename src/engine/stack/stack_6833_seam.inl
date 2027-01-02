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
// (#6833) does CutOnly's result depend on the box asked for? The same ground in a 640 m box and in a 1280 m box round it.
} // namespace

TEST(Stack, Print6833Seam) {
    for (const int seed : { 42, 7 }) {
        const Stored s("/cache/karst-" + std::to_string(seed)); ASSERT_TRUE(s.ok);
        const FineInputs in = s.in();
        // centre: the 640 m cell with the most dry nodes whose steepest link is over 45 degrees
        std::map<std::pair<int64_t, int64_t>, int> cells;
        for (int64_t j = 128; j < 2240; ++j) for (int64_t i = 128; i < 2240; ++i) {
            const int64_t h = s.fine.at(i, j); if (h <= 0 || s.Wa.at(i, j) < 50000) continue;
            if (std::max(std::abs(h - s.fine.at(i + 1, j)), std::abs(h - s.fine.at(i, j + 1))) > 10000) ++cells[{ i / 64, j / 64 }];
        }
        const auto most = std::max_element(cells.begin(), cells.end(), [](auto& a, auto& b) { return a.second < b.second; })->first;
        const int64_t ci = most.first * 64 + 32, cj = most.second * 64 + 32;
        Config cfg; cfg.world = cfg.area = { 0, 0, 24000, 24000 }; cfg.seed = (uint64_t)seed; cfg.threads = 6;
        for (const int soft : { 0, 1 }) {
            FineErosion a, b;
            for (FineErosion* m : { &a, &b }) { m->s.softBeds = soft; m->s.box = m == &a ? 640 : 1280; m->s.atX = ci * 10; m->s.atY = cj * 10; ASSERT_TRUE(m->load(in, cfg)); m->run(); }
            int64_t n = 0, differ = 0, over1 = 0, most_mm = 0;
            for (int y = a.by; y < a.by + a.bh; ++y) for (int x = a.bx; x < a.bx + a.bw; ++x) {
                const int64_t bx = a.i0 + x - b.i0, by = a.j0 + y - b.j0;
                const int64_t d = std::abs((int64_t)a.h[(size_t)y * a.W + x] - b.h[(size_t)by * b.W + bx]);
                ++n; differ += d != 0; over1 += d > 1000; most_mm = std::max(most_mm, d);
            }
            fprintf(stderr, "seam seed %d centre %lld %lld softBeds %d: %lld nodes, %lld differ, %lld by over 1 m, most %.2f m\n", seed, (long long)ci * 10, (long long)cj * 10, soft, (long long)n, (long long)differ, (long long)over1, most_mm / 1000.0);
        }
    }
}
#undef printf
