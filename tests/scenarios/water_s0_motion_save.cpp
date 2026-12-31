// water/s0-motion-save (#6368): a save holds the window's motion, so the loaded water goes on as if never saved. A river with
// a fall (and a box under it) and a dry walled valley beside it, saved while the river runs and again with a dam break in the
// valley, at 1 and 8 threads: N ticks, save, load, M ticks against the same run going on: the same window hash at the load and
// after, the same water in every column, mass exact. Then the file's size with a 256 x 256 window, the game's.
#include "scenario.h"
#include "jobsystem.h"
#include "s0save.h"
#include "s0sites.h"
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <string>
#include <thread>
#include <vector>

namespace {

using s0sites::Column;
using s0sites::Config;
using s0sites::Site;

constexpr int kLip = 96, kPx = 100, kPy = 101, kBefore = 600, kBreak = 16, kAfter = 400;

// A river 6 columns wide along rows 98..103 flowing west over a 6 m step at column kLip into a pool 12 long. Rows 108..127:
// ground at 14 m round a flat dry valley at 8 m (rows 110..125, columns 40..159).
struct Src : s0sites::ColumnSource {
    static Column At(int i, int j) {
        Column c;
        if (j >= 108 && j < 128) {
            c.bedUm = j >= 110 && j < 126 && i >= 40 && i < 160 ? 8000000 : 14000000;
            return c;
        }
        const auto bed = [](int x) { return x >= kLip ? 9000000ll + (x - kLip) * 5000 : std::max(500000ll, 3000000ll + (x - kLip) * 5000); };
        if (j < 98 || j >= 104) { c.bedUm = bed(i) + 2000000; return c; }
        const bool pool = i >= kLip - 12 && i < kLip;
        c.bedUm = pool ? bed(kLip - 13) - 1000000 : bed(i);
        c.depthUm = pool ? 1260000 : 260000;
        c.flow = s0sites::Flow::West;
        c.widthMm = 6000;
        c.carvedUm = 2000000;
        c.slopeE6 = 5000;
        c.riverMm3s = s0sites::InflowMm3s(6000, 260000, 5000);
        return c;
    }
    void chunk(int cx, int cy, Column* out) const override {
        for (int j = 0; j < s0sites::kChunk; ++j)
            for (int i = 0; i < s0sites::kChunk; ++i) out[j * s0sites::kChunk + i] = At(cx * s0sites::kChunk + i, cy * s0sites::kChunk + j);
    }
};

Config Cfg(int window) {
    Config c;
    c.swapTicks = 0;
    c.regionNx = c.regionNy = 512;
    c.layers = 16;
    c.window = window;
    c.moveAt = window / 4;
    c.settleMaxTicks = 0;
    return c;
}

bool Open(Site& s) {
    for (int n = 0; n < 20000 && !s.window(); ++n) {
        s.update(kPx, kPy);
        if (!s.window()) std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    return s.window() != nullptr;
}

void Run(Site& s, int ticks) {
    for (int t = 0; t < ticks; ++t) {
        s.update(kPx, kPy);
        s.tick();
    }
}

void BreakDam(Site& s, int columns) {
    for (int j = 110; j < 126; ++j)
        for (int i = 40; i < 40 + columns; ++i) s.pourUm(i, j, 3000000);
}

bool Falls(const swe::Hybrid& h) {
    for (int b = 0; b < h.boxCount(); ++b) {
        const swe::Cells& c = *h.cells(b);
        for (int k = 1; k < c.nz(); ++k)
            for (int j = 0; j < c.ny(); ++j)
                for (int i = 0; i < c.nx(); ++i)
                    if (c.fillUm(i, j, k) > 0 && !c.supported(i, j, k)) return true;
    }
    return false;
}

double MsSince(std::chrono::steady_clock::time_point t) {
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t).count(); // wall-clock: timing metric
}

std::string TempFile() {
    const auto dir = std::filesystem::temp_directory_path() / "raylibgame-s0-motion";
    std::filesystem::create_directories(dir);
    return s0save::PathFor((dir / "world.sav").string());
}

// the file's bytes; 0: the save failed
size_t Save(ScenarioCtx& c, const std::string& what, Site& s, const std::string& path) {
    // what the game's main thread does for a save: the words and a copy of the motion (the rest is the save worker's)
    std::vector<uint8_t> words;
    s0save::Io out(words);
    std::shared_ptr<s0sites::Motion> moving;
    const auto w = std::chrono::steady_clock::now(); // wall-clock: timing metric
    s.saveWords(out, moving);
    c.metric(what + ": main-thread words", MsSince(w), "ms");
    s0sites::SaveSite from(s, 1, 1);
    const auto t = std::chrono::steady_clock::now(); // wall-clock: timing metric
    const bool ok = s0save::Save(path, from);
    c.metric(what + ": save", MsSince(t), "ms");
    if (!c.check(what + ": saved", ok)) return 0;
    const size_t bytes = (size_t)std::filesystem::file_size(path);
    const swe::Hybrid& h = *s.window();
    c.note(what + TextFormat(": %zu bytes, %d boxes, %d of %d tiles awake", bytes, h.boxCount(), h.g.awakeTiles(), h.g.tileCount()));
    return bytes;
}

// the hash after the run going on
uint64_t SaveLoadGoOn(ScenarioCtx& c, const std::string& what, Site& a, const std::shared_ptr<Src>& src, JobSystem& js) {
    const std::string path = TempFile();
    c.check(what + ": part of the window asleep", a.window()->g.awakeTiles() < a.window()->g.tileCount());
    const uint64_t atSave = a.window()->stateHashFull();
    if (!Save(c, what, a, path)) return 0;
    c.check(what + ": saving changes nothing", a.window()->stateHashFull() == atSave);
    Site b(a.config(), src, &js);
    s0sites::SaveSite into(b, 1, 1);
    const s0save::Result res = s0save::Load(path, into);
    if (!c.check(what + ": loaded", res == s0save::Result::Ok) || !c.check(what + ": window built", Open(b))) return 0;
    c.check(what + ": the window as saved", b.window()->stateHashFull() == atSave,
            TextFormat("%016llx, saved %016llx", (unsigned long long)b.window()->stateHashFull(), (unsigned long long)atSave));
    Run(a, kAfter);
    Run(b, kAfter);
    const uint64_t want = a.window()->stateHashFull();
    c.check(what + ": the window after the load's ticks", b.window()->stateHashFull() == want,
            TextFormat("%016llx, unbroken %016llx", (unsigned long long)b.window()->stateHashFull(), (unsigned long long)want));
    c.check(what + ": total water", b.totalUm() == a.totalUm(), TextFormat("%lld, unbroken %lld", (long long)b.totalUm(), (long long)a.totalUm()));
    c.check(what + ": mass error", a.massErrorUm() == 0 && b.massErrorUm() == 0,
            TextFormat("%lld, unbroken %lld", (long long)b.massErrorUm(), (long long)a.massErrorUm()));
    int other = 0;
    for (int j = 0; j < a.config().regionNy; ++j)
        for (int i = 0; i < a.config().regionNx; ++i)
            if (a.loaded(i, j)) other += b.waterUm(i, j) != a.waterUm(i, j);
    c.check(what + ": every column of the window", other == 0, std::to_string(other) + " differ");
    std::filesystem::remove(path);
    return want;
}

} // namespace

SCENARIO("water/s0-motion-save") {
    s.tags = { "water", "local" };
    s.world = ScenarioWorld::Sandbox;
    s.needsWorld = false;
    s.timeout = 600.0;
    s.step("save, load and go on", 500.0, [](ScenarioCtx& c) {
        const auto src = std::make_shared<Src>();
        uint64_t river[2] = {}, broke[2] = {};
        for (int run = 0; run < 2; ++run) {
            JobSystem js(run ? 8 : 1);
            const std::string threads = run ? "8 threads" : "1 thread";
            {
                Site a(Cfg(128), src, &js);
                if (!c.check(threads + ": first window", Open(a))) return true;
                Run(a, kBefore);
                c.check(threads + ": water is falling in a box", Falls(*a.window()));
                river[run] = SaveLoadGoOn(c, threads + ", river and fall", a, src, js);
            }
            Site a(Cfg(128), src, &js);
            if (!c.check(threads + ": first window", Open(a))) return true;
            Run(a, kBefore);
            BreakDam(a, 24);
            Run(a, kBreak);
            broke[run] = SaveLoadGoOn(c, threads + ", mid dam break", a, src, js);
        }
        c.check("1 and 8 threads agree", river[0] == river[1] && broke[0] == broke[1] && river[0] != 0 && broke[0] != 0);
        // the game's window, with the valley flooded end to end
        JobSystem js(8);
        Site w(Cfg(256), src, &js);
        if (!c.check("256: first window", Open(w))) return true;
        Run(w, kBefore);
        const std::string path = TempFile();
        c.lt("256, river and fall: file KB", (double)Save(c, "256, river and fall", w, path) / 1024.0, 200.0);
        BreakDam(w, 60);
        Run(w, 60);
        c.lt("256, dam break: file KB", (double)Save(c, "256, dam break", w, path) / 1024.0, 200.0);
        // every column of the window under 3 m: the size only, no limit (the file grows with the water)
        for (int j = 0; j < w.config().regionNy; ++j)
            for (int i = 0; i < w.config().regionNx; ++i)
                if (w.loaded(i, j)) w.pourUm(i, j, 3000000);
        Run(w, 60);
        c.metric("256, flooded wall to wall: file", (double)Save(c, "256, flooded wall to wall", w, path) / 1024.0, "KB");
        std::filesystem::remove(path);
        return true;
    });
}
