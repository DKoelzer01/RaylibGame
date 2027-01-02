// SCRATCH (#6833), print only, never merge. Reads the stored 10 m fields of a run that already exists (no bake).
#define printf(...) fprintf(stderr, __VA_ARGS__)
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

} // namespace

TEST(Stack, Print6833) {
    for (const int seed : { 42, 7 }) {
        const Stored s("/cache/karst-" + std::to_string(seed)); ASSERT_TRUE(s.ok);
        const FineInputs in = s.in();
        printf("=== seed %d, stored 24 km fields (no ice, no weather)\n", seed);
        auto fine = [&](int64_t i, int64_t j) { return s.fine.at(i, j); };
        auto course = [&](int64_t i, int64_t j) { return s.H.at(i, j); };
        Count(s, in, "after fine10  ", fine, 2, 2, 2398, 2398);
        Count(s, in, "before fine10 ", course, 2, 2, 2398, 2398);
        if (seed != 42) continue;
        // the spot: the steepest layered dry link within 150 m of 9990 6645
        int64_t bi = 999, bj = 664, best = 0;
        for (int64_t j = 650; j <= 680; ++j) for (int64_t i = 984; i <= 1014; ++i) {
            const At a = Read6833(s, in, fine, i, j, s.loose.at(i, j)); if (a.layered && s.Wa.at(i, j) >= 50000 && a.link > best) { best = a.link; bi = i; bj = j; }
        }
        const At top = Read6833(s, in, fine, bi, bj, s.loose.at(bi, bj));
        printf("spot: steepest link near 9990 6645: node %lld %lld, %lld permille; at 9990 6650 the link is %lld permille\n", (long long)bi * 10, (long long)bj * 10, (long long)best, (long long)Read6833(s, in, fine, 999, 665, 0).link);
        // the window: fine10 again on a 400 m box round the spot, as layer fine10 does (whole units, 5 km margin)
        Config cfg; cfg.world = cfg.area = { 0, 0, 24000, 24000 }; cfg.seed = (uint64_t)seed; cfg.threads = 6;
        struct Probe { const char* name; int sweeps, closing, cap, cut, uplift, outlet; };
        const Probe probes[] = { { "default", 90, 8, 2000, 1000, 100, 40 }, { "sweeps x10", 900, 8, 2000, 1000, 100, 40 }, { "closing 0", 90, 0, 2000, 1000, 100, 40 },
                                 { "no cut", 90, 8, 2000, 0, 100, 40 }, { "no uplift", 90, 8, 2000, 1000, 0, 40 }, { "no cap", 90, 8, 0, 1000, 100, 40 }, { "no outlet", 90, 8, 2000, 1000, 100, 0 },
                                 { "sweeps x10, no cap, no cut", 900, 8, 0, 0, 100, 40 } };
        const int64_t wi0 = (bi - 20), wj0 = (bj - 20), wi1 = bi + 20, wj1 = bj + 20;
        for (const Probe& p : probes) {
            FineErosion m; m.s.sweeps = p.sweeps; m.s.closing = p.closing; m.s.cap = p.cap; m.s.cut = p.cut; m.s.uplift = p.uplift; m.s.outlet = p.outlet; m.s.box = 400; m.s.atX = bi * 10; m.s.atY = bj * 10;
            ASSERT_TRUE(m.load(in, cfg)); m.run();
            auto z = [&](int64_t i, int64_t j) { const int64_t x = i - m.i0, y = j - m.j0; return x < 0 || y < 0 || x >= m.W || y >= m.D ? s.fine.at(i, j) : m.h[(size_t)y * m.W + x]; };
            int64_t differ = 0; for (int64_t j = wj0; j <= wj1; ++j) for (int64_t i = wi0; i <= wi1; ++i) differ += z(i, j) != s.fine.at(i, j);
            const At a = Read6833(s, in, z, bi, bj, s.loose.at(bi, bj));
            printf("--- probe %s: box 400 m, %lld nodes differ from the stored fine10; spot link %lld permille, the issue's node %lld\n", p.name, (long long)differ, (long long)a.link, (long long)Read6833(s, in, z, 999, 665, 0).link);
            for (const auto& [ni, nj] : { std::pair<int64_t, int64_t>{ bi, bj }, { 999, 665 } }) {
                const At q = Read6833(s, in, z, ni, nj, 0); const size_t c = (size_t)(nj - m.j0) * m.W + (ni - m.i0); const int64_t li = ni + kX[q.k], lj = nj + kY[q.k]; const size_t o = (size_t)(lj - m.j0) * m.W + (li - m.i0);
                printf("    node %lld %lld: type %d z %.2f start %.2f top %.2f loose %.2f | used stand %d bed %d | lower %lld %lld: type %d z %.2f start %.2f loose %.2f wet-dist %.1f\n", (long long)ni * 10, (long long)nj * 10, (int)m.type[c], m.h[c] / 1e3, m.first[c] / 1e3, std::min(m.top[c] / 1e3, 9999.0), m.sed[c] / 1e3, q.used, q.bed,
                       (long long)li * 10, (long long)lj * 10, (int)m.type[o], m.h[o] / 1e3, m.first[o] / 1e3, m.sed[o] / 1e3, std::min(999.0, s.Wa.at(li, lj) / 1e3));
            }
            Count(s, in, "   box", z, wi0, wj0, wi1, wj1);
        }
        // the face, node by node, along the steepest way up and down from the spot
        for (const auto& [si, sj] : { std::pair<int64_t, int64_t>{ bi, bj }, { 999, 665 } }) {
        std::vector<std::pair<int64_t, int64_t>> line{ { si, sj } };
        for (int up = 0; up < 2; ++up) {
            int64_t i = si, j = sj;
            for (int n = 0; n < 5; ++n) {
                int pick = -1; int64_t most = 0;
                for (int k = 0; k < 8; ++k) { const int64_t f = ((int64_t)fine(i + kX[k], j + kY[k]) - fine(i, j)) * (up ? 1 : -1) * 1000 / (k < 4 ? 10000 : 14142); if (f > most) { most = f; pick = k; } }
                if (pick < 0) break;
                i += kX[pick]; j += kY[pick];
                if (up) line.insert(line.begin(), { i, j }); else line.push_back({ i, j });
            }
        }
        printf("face, top to foot (heights m; links permille on the sweeps' length; face = the neighbour-to-neighbour height whose beds are averaged)\n");
        printf("    x     y |    25m slopes10 course10 fine10 | loose water | face m | rock      | hard used/bed | stand used/bed | link: slopes10-in slopes10 course10 fine10 | slopes10 stand used/bed\n");
        for (const auto& [i, j] : line) {
            auto in25 = [&](int64_t a, int64_t b) { return s.H25.between(a * 10, b * 10); };
            auto sl = [&](int64_t a, int64_t b) { return s.slopes.at(a, b); };
            const At f = Read6833(s, in, fine, i, j, s.loose.at(i, j)), c = Read6833(s, in, course, i, j, 0), q = Read6833(s, in, sl, i, j, 0), q0 = Read6833(s, in, in25, i, j, 0);
            const Column col = in.column(i * 10, j * 10); const int32_t h = fine(i, j);
            const int32_t su = RockHard(col, sl(i, j), (int)std::max<int64_t>(10, q.face / 200)), sb = RockHard(col, sl(i, j), 10);
            printf("%5lld %5lld | %6.1f %8.1f %8.1f %6.1f | %5.2f %5.0f | %6.1f | %-9s | %4d / %4d | %4d / %4d | %5lld %5lld %5lld %5lld | %4d / %4d\n",
                   (long long)i * 10, (long long)j * 10, in25(i, j) / 1e3, sl(i, j) / 1e3, course(i, j) / 1e3, h / 1e3, s.loose.at(i, j) / 1e3, std::min(999.0, s.Wa.at(i, j) / 1e3), f.face / 1e3, kRockName[RockAt(col, h)],
                   f.hused, f.hbed, f.used, f.bed, (long long)q0.link, (long long)q.link, (long long)c.link, (long long)f.link, 2 * su - 100, 2 * sb - 100);
            // weather5's bed ledge at this place (its own formula, 5 m, on fine10 read as it hands it down)
            const int64_t px = i * 10, py = j * 10; const int64_t gx = (int64_t)s.fine.through(px + 10, py) - s.fine.through(px - 10, py), gy = (int64_t)s.fine.through(px, py + 10) - s.fine.through(px, py - 10);
            const int64_t slope = (int64_t)Isqrt((uint64_t)(gx * gx + gy * gy)) / 20, face5 = std::clamp<int64_t>((slope - 360) * 1024 / 480, 0, 1024);
            const Column c5 = col; const int32_t bh = BedHard(c5, h, 5, BedAt(px, py, (uint64_t)seed));
            printf("            weather5: slope %lld permille, bed hardness %d, ledge %+.2f m\n", (long long)slope, bh, (double)((int64_t)(bh - 550) * 2000 / 450 * face5 / 1024) / 1000);
        }
        }
    }
}
#undef printf
