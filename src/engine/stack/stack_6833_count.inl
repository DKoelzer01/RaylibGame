// SCRATCH (#6833), print only, never merge. fine10 again on the stored inputs, the whole 24 km box in one piece, softBeds off
// then on (the closing sweeps and the cut repeated from the same worked units). Dumps the node arrays for count.py.
namespace {
template <class T> void Dump(const std::string& path, const std::vector<T>& v) {
    FILE* o = fopen(path.c_str(), "wb"); ASSERT_TRUE(o != nullptr) << path; ASSERT_EQ(fwrite(v.data(), sizeof(T), v.size(), o), v.size()); fclose(o);
}
} // namespace

TEST(Stack, Print6833Count) {
    for (const int seed : { 42, 7 }) {
        const Stored s("/cache/karst-" + std::to_string(seed)); ASSERT_TRUE(s.ok);
        Field flow; flow.layer = "fine10"; flow.name = "flow"; ASSERT_TRUE(Read("/cache/karst-" + std::to_string(seed), flow));
        const FineInputs in = s.in();
        const std::string dir = "/cache/c8-6833-count/" + std::to_string(seed) + "-"; (void)system("mkdir -p /cache/c8-6833-count");
        const int n = s.fine.w; ASSERT_EQ(n, 2401); ASSERT_EQ(s.fine.h, 2401); ASSERT_EQ(s.fine.i0, 0);
        Config cfg; cfg.world = cfg.area = { 0, 0, 24000, 24000 }; cfg.seed = (uint64_t)seed; cfg.threads = 6;
        FineErosion m; ASSERT_TRUE(m.load(in, 0, 0, n, n, cfg.seed, cfg.threads)); m.run();
        ASSERT_TRUE(m.steps.empty());
        int cut = 0; for (const auto& u : m.units) cut += u.cutOff;
        const size_t N = (size_t)n * n;
        auto g = [&](size_t c) { return (size_t)(m.by + (int)(c / n)) * m.W + m.bx + c % n; };
        std::vector<int32_t> off(N), on(N), sedOff(N), sedOn(N), stand(N, 0), hbed(N), lake(N), wa(N), ledgeOff(N), ledgeOn(N), level(N, INT32_MIN), hbedOn(N);
        std::vector<uint8_t> type(N), layered(N), massive(N), massiveOn(N);
        int64_t dh = 0, dl = 0, df = 0, worst = 0;
        for (size_t c = 0; c < N; ++c) {
            off[c] = m.h[g(c)]; sedOff[c] = m.sed[g(c)];
            const int64_t d = std::abs((int64_t)off[c] - s.fine.v[c]); dh += d != 0; worst = std::max(worst, d); dl += sedOff[c] != s.loose.v[c]; df += m.area[g(c)] != flow.v[c];
        }
        fprintf(stderr, "seed %d: switch off against stored: heights differ %lld of %zu (most %.3f m), loose %lld, flow %lld; %zu units, %d over the window's edge\n", seed, (long long)dh, N, worst / 1e3, (long long)dl, (long long)df, m.units.size(), cut);
        const std::vector<int32_t> areaOff(m.area);
        // the stand the pass uses: as close() takes it, from the heights before the sweeps
        for (size_t c = 0; c < N; ++c) {
            const size_t o = g(c); type[c] = m.type[o];
            if (type[c] == FineErosion::kOut) { level[c] = m.level[o]; continue; }
            auto at = [&](size_t q) { return (int64_t)(m.type[q] == FineErosion::kOut ? m.level[q] : m.raw.h[q]); };
            const int64_t face = std::max(std::abs(at(o + 1) - at(o - 1)), std::abs(at(o + m.W) - at(o - m.W)));
            const Column col = in.column((int64_t)(c % n) * 10, (int64_t)(c / n) * 10);
            stand[c] = (int32_t)FineErosion::Stand(m.hardAt(col, m.raw.h[o], face), 0);
            layered[c] = Massive(col, m.raw.h[o]) < 0;
        }
        m.h = m.raw.h; m.sed = m.raw.sed; m.s.softBeds = 1; m.finish(m.units.size()); // no new units: pastes nothing, closes again
        for (size_t c = 0; c < N; ++c) { on[c] = m.h[g(c)]; sedOn[c] = m.sed[g(c)]; }
        fprintf(stderr, "seed %d: softBeds on against off: loose %s, flow %s\n", seed, sedOn == sedOff ? "same" : "DIFFERS", m.area == areaOff ? "same" : "DIFFERS");
        Field zoff = s.fine, zon = s.fine; zoff.v = off; zon.v = on;
        for (size_t c = 0; c < N; ++c) {
            const int64_t i = (int64_t)(c % n), j = (int64_t)(c / n), px = i * 10, py = j * 10;
            const Column col = in.column(px, py);
            hbed[c] = RockHard(col, off[c], 10); hbedOn[c] = RockHard(col, on[c], 10); massive[c] = Massive(col, off[c]) >= 0; massiveOn[c] = Massive(col, on[c]) >= 0;
            lake[c] = s.L.at(FloorDiv(px + 12, 25), FloorDiv(py + 12, 25)); wa[c] = s.Wa.at(i, j);
            for (int w = 0; w < 2; ++w) { // weather5's bed ledge added at the 10 m nodes (approximate, as in the reading)
                const Field& z = w ? zon : zoff; int32_t h = z.at(i, j);
                const int64_t gx = (int64_t)z.through(px + 10, py) - z.through(px - 10, py), gy = (int64_t)z.through(px, py + 10) - z.through(px, py - 10);
                const int64_t face = std::clamp<int64_t>(((int64_t)Isqrt((uint64_t)(gx * gx + gy * gy)) / 20 - 360) * 1024 / 480, 0, 1024);
                if (face && h > 0) h += (int32_t)((int64_t)(BedHard(col, h, 5, BedAt(px, py, (uint64_t)seed)) - 550) * 2000 / 450 * face / 1024);
                (w ? ledgeOn : ledgeOff)[c] = h;
            }
        }
        Dump(dir + "off.i32", off); Dump(dir + "on.i32", on); Dump(dir + "stand.i32", stand); Dump(dir + "hbed.i32", hbed);
        Dump(dir + "lake.i32", lake); Dump(dir + "wa.i32", wa); Dump(dir + "ledgeoff.i32", ledgeOff); Dump(dir + "ledgeon.i32", ledgeOn);
        Dump(dir + "hbedon.i32", hbedOn); Dump(dir + "level.i32", level); Dump(dir + "type.u8", type); Dump(dir + "layered.u8", layered); Dump(dir + "massive.u8", massive); Dump(dir + "massiveon.u8", massiveOn);
    }
}
