#include "s0save.h"

#include "net.h"
#include "utils/logger.h"

#include <chrono>
#include <cstdio>
#include <cstring>
#include <filesystem>

namespace s0save {

namespace {

// File: Header, then size bytes of the site's words. sum covers the header before it and the words.
struct Header {
    char magic[4] = { 'S', '0', 'W', 'S' };
    uint32_t version = kVersion;
    uint64_t key = 0;
    int64_t totalUm = 0;
    uint64_t stateHash = 0;
    uint64_t size = 0;
    uint64_t sum = 0;
};
static_assert(sizeof(Header) == 48);
bool gNewWorld = true; // not loaded from the save: a sidecar beside it is another world's, even with the same seed
constexpr size_t kSummed = offsetof(Header, sum);

uint64_t Fnv(const void* p, size_t n, uint64_t h = 0xcbf29ce484222325ull) {
    const uint8_t* b = static_cast<const uint8_t*>(p);
    for (size_t i = 0; i < n; ++i) h = (h ^ b[i]) * 0x100000001b3ull;
    return h;
}

double Since(std::chrono::steady_clock::time_point& t) { // (#6244)
    const auto n = std::chrono::steady_clock::now();
    const double ms = std::chrono::duration<double, std::milli>(n - t).count();
    t = n;
    return ms;
}

} // namespace

void Io::raw(void* p, size_t n) {
    if (out) {
        const uint8_t* b = static_cast<const uint8_t*>(p);
        out->insert(out->end(), b, b + n);
    } else if (good && n <= left) {
        std::memcpy(p, in, n);
        in += n;
        left -= n;
    } else {
        std::memset(p, 0, n);
        good = false;
    }
}

std::string PathFor(const std::string& worldSave) { return worldSave + ".s0"; }

bool Save(const std::string& path, Site& site) {
    auto t = std::chrono::steady_clock::now();
    std::vector<uint8_t> words;
    Io io(words);
    site.io(io);
    if (!io.ok()) return false;
    gCost.saveWords = Since(t);
    Header h;
    h.key = site.key();
    h.totalUm = site.totalUm();
    h.stateHash = site.stateHash();
    h.size = words.size();
    gCost.rehash = Since(t);
    h.sum = Fnv(words.data(), words.size(), Fnv(&h, kSummed));
    gCost.sum = Since(t);
    const std::string tmp = path + ".tmp";
    FILE* f = std::fopen(tmp.c_str(), "wb");
    if (!f) return false;
    bool written = std::fwrite(&h, sizeof(h), 1, f) == 1 && std::fwrite(words.data(), 1, words.size(), f) == words.size();
    written = std::fclose(f) == 0 && written;
    std::error_code ec;
    if (written) std::filesystem::rename(tmp, path, ec);
    if (!written || ec) { std::filesystem::remove(tmp, ec); return false; }
    gCost.write = Since(t);
    return true;
}

Result Load(const std::string& path, Site& fresh) {
    std::error_code ec;
    if (!std::filesystem::exists(path, ec)) return ec ? Result::Damaged : Result::NoFile;
    const uintmax_t length = std::filesystem::file_size(path, ec);
    if (ec || length < sizeof(Header)) return Result::Damaged;
    auto t = std::chrono::steady_clock::now();
    FILE* f = std::fopen(path.c_str(), "rb");
    if (!f) return Result::Damaged;
    Header h;
    std::vector<uint8_t> words;
    bool read = std::fread(&h, sizeof(h), 1, f) == 1 && h.size == length - sizeof(Header);
    if (read) {
        words.resize((size_t)h.size);
        read = std::fread(words.data(), 1, words.size(), f) == words.size();
    }
    std::fclose(f);
    gCost.read = Since(t);
    if (!read || std::memcmp(h.magic, Header{}.magic, 4) != 0 || h.sum != Fnv(words.data(), words.size(), Fnv(&h, kSummed)))
        return Result::Damaged;
    gCost.loadSum = Since(t);
    if (h.version != kVersion || h.key != fresh.key()) return Result::Mismatch;
    Io io(words.data(), words.size());
    fresh.io(io);
    gCost.parse = Since(t);
    if (!io.ok() || io.remaining() != 0 || fresh.totalUm() != h.totalUm || fresh.stateHash() != h.stateHash) return Result::Damaged;
    gCost.loadHash = Since(t);
    return Result::Ok;
}

void AfterWorldSave(const std::string& worldSave) {
    if (gNewWorld) { // the save just written replaced whatever world the sidecar belonged to
        std::error_code ec;
        std::filesystem::remove(PathFor(worldSave), ec);
        if (ec) LOG_ERROR("World", "%s: could not remove the old S0 water\n", PathFor(worldSave).c_str());
        gNewWorld = false;
    }
    if (gNetRole != NetRole::Offline || !gHost.current) return;
    Site* site = gHost.current();
    if (site && !Save(PathFor(worldSave), *site)) LOG_ERROR("World", "%s: could not save the S0 water\n", PathFor(worldSave).c_str());
}

void AfterWorldLoad() {
    gNewWorld = false;
    if (gHost.worldLoaded) gHost.worldLoaded();
}

void OnWorldUnload() {
    gNewWorld = true;
    if (gHost.worldUnloaded) gHost.worldUnloaded();
}

} // namespace s0save

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#5739), on a mock site ----
#include <gtest/gtest.h>

namespace s0save {

namespace {

// Shaped like a swe::Hybrid's state: 2D arrays, film marks, a 3D box that may or may not be there, counted integers.
struct MockSite : Site {
    uint64_t place = 7;
    std::vector<int32_t> depth = std::vector<int32_t>(64, 0);
    std::vector<int64_t> vel = std::vector<int64_t>(72, 0);
    std::vector<int16_t> remainder = std::vector<int16_t>(72, 0);
    std::vector<uint8_t> filmFed = std::vector<uint8_t>(64, 0);
    std::vector<int32_t> fill; // the box's cells
    struct Src { int64_t col, rateMm3s, accMm3Us; };
    std::vector<Src> sources;
    int64_t filmUs = 0, evaporatedUm = 0, tick = 0;

    void Scramble() {
        for (size_t i = 0; i < depth.size(); ++i) { depth[i] = (int32_t)(i * 9973 + 1); filmFed[i] = (uint8_t)(i % 3 == 0); }
        for (size_t i = 0; i < vel.size(); ++i) { vel[i] = (int64_t)i * -1234567891011ll; remainder[i] = (int16_t)(i * 911 - 30000); }
        fill.assign(27, 999999);
        sources = { { 5, 3300000000ll, 17 }, { 60, -1000000, 999 } };
        filmUs = 9975000; evaporatedUm = 12345; tick = 400000;
    }
    uint64_t key() const override { return place; }
    void io(Io& io) override {
        io.fixed(depth); io.fixed(vel); io.fixed(remainder); io.fixed(filmFed);
        io.list(fill); io.list(sources);
        io.value(filmUs); io.value(evaporatedUm); io.value(tick);
    }
    int64_t totalUm() const override {
        int64_t t = 0;
        for (int32_t d : depth) t += d;
        for (int32_t d : fill) t += d;
        return t;
    }
    uint64_t stateHash() const override { // as the core's: not the film marks or the remainders
        return Fnv(fill.data(), fill.size() * 4, Fnv(vel.data(), vel.size() * 8, Fnv(depth.data(), depth.size() * 4)));
    }
    std::vector<uint8_t> Words() { std::vector<uint8_t> w; Io o(w); io(o); return w; }
};

struct TempDir {
    std::filesystem::path dir = std::filesystem::temp_directory_path() /
                                (std::string("s0save-") + ::testing::UnitTest::GetInstance()->current_test_info()->name());
    TempDir() { std::filesystem::remove_all(dir); std::filesystem::create_directories(dir); }
    ~TempDir() { std::error_code ec; std::filesystem::remove_all(dir, ec); }
    std::string File(const char* name) const { return (dir / name).string(); }
};

std::vector<char> Slurp(const std::string& path) {
    std::vector<char> b((size_t)std::filesystem::file_size(path));
    FILE* f = std::fopen(path.c_str(), "rb");
    EXPECT_EQ(std::fread(b.data(), 1, b.size(), f), b.size());
    std::fclose(f);
    return b;
}

void Spit(const std::string& path, const char* data, size_t n) {
    FILE* f = std::fopen(path.c_str(), "wb");
    std::fwrite(data, 1, n, f);
    std::fclose(f);
}

} // namespace

TEST(S0Save, RoundtripExactMassAndHash) {
    TempDir t;
    MockSite a;
    a.Scramble();
    const std::string path = PathFor(t.File("world.sav"));
    ASSERT_TRUE(Save(path, a));
    MockSite b;
    ASSERT_EQ(Load(path, b), Result::Ok);
    EXPECT_EQ(b.totalUm(), a.totalUm());
    EXPECT_EQ(b.stateHash(), a.stateHash());
    EXPECT_EQ(b.Words(), a.Words()); // the film marks and remainders too, which the hash does not cover
}

TEST(S0Save, NoFileAndAnotherPlace) {
    TempDir t;
    MockSite a, b;
    a.Scramble();
    EXPECT_EQ(Load(t.File("none.s0"), b), Result::NoFile);
    ASSERT_TRUE(Save(t.File("a.s0"), a));
    b.place = 8;
    EXPECT_EQ(Load(t.File("a.s0"), b), Result::Mismatch);
    EXPECT_EQ(b.totalUm(), 0) << "refused before the site was touched";
}

TEST(S0Save, TruncatedOrDamagedIsRefused) {
    TempDir t;
    MockSite a;
    a.Scramble();
    ASSERT_TRUE(Save(t.File("a.s0"), a));
    const std::vector<char> good = Slurp(t.File("a.s0"));
    const std::string bad = t.File("bad.s0");
    for (size_t n = 0; n < good.size(); ++n) {
        Spit(bad, good.data(), n);
        MockSite b;
        ASSERT_EQ(Load(bad, b), Result::Damaged) << "cut to " << n;
    }
    for (size_t i = 0; i < good.size(); ++i) {
        std::vector<char> x = good;
        x[i] ^= 0x40;
        Spit(bad, x.data(), x.size());
        MockSite b;
        ASSERT_EQ(Load(bad, b), Result::Damaged) << "byte " << i;
        ASSERT_EQ(b.totalUm(), 0) << "byte " << i;
    }
}

// Past the checksum (a site that reads other than it wrote): sizes are bounded, and the load is refused.
TEST(S0Save, WordsThatDoNotFitTheSiteAreRefused) {
    TempDir t;
    struct Odd : MockSite {
        int mode = 0;
        void io(Io& io) override {
            if (mode == 0) return MockSite::io(io);
            uint64_t huge = ~0ull;
            if (mode == 1) { // a list count far past the file
                io.fixed(depth); io.fixed(vel); io.fixed(remainder); io.fixed(filmFed);
                if (io.saving()) io.value(huge);
                else io.list(fill);
                return;
            }
            MockSite::io(io);
            if (mode == 2 && io.saving()) io.value(huge); // bytes left over
        }
    };
    for (int mode = 1; mode <= 2; ++mode) {
        Odd a;
        a.Scramble();
        a.mode = mode;
        ASSERT_TRUE(Save(t.File("a.s0"), a));
        Odd b;
        b.mode = mode;
        EXPECT_EQ(Load(t.File("a.s0"), b), Result::Damaged) << mode;
    }
    MockSite a;
    a.Scramble();
    ASSERT_TRUE(Save(t.File("a.s0"), a));
    MockSite smaller;
    smaller.depth.resize(32);
    EXPECT_EQ(Load(t.File("a.s0"), smaller), Result::Damaged);
}

TEST(S0Save, WorldSaveWritesBesideOnlyWithASiteOffline) {
    TempDir t;
    static MockSite site;
    static bool loaded, dropped;
    site = MockSite();
    site.Scramble();
    loaded = true;
    dropped = false;
    const Host before = gHost;
    const NetRole role = gNetRole;
    const std::string world = t.File("world.sav"), path = PathFor(world);
    gHost.current = [] { return loaded ? static_cast<Site*>(&site) : nullptr; };
    gHost.worldLoaded = [] { dropped = true; };

    gNetRole = NetRole::Host;
    AfterWorldSave(world);
    EXPECT_FALSE(std::filesystem::exists(path));
    gNetRole = NetRole::Offline;
    AfterWorldSave(world);
    ASSERT_TRUE(std::filesystem::exists(path));
    const std::vector<char> first = Slurp(path);
    // S0 off (no site): a later save leaves the S0 water as it was
    loaded = false;
    AfterWorldSave(world);
    gHost.current = nullptr;
    AfterWorldSave(world);
    EXPECT_EQ(Slurp(path), first);
    AfterWorldLoad();
    EXPECT_TRUE(dropped);

    static bool unloaded;
    unloaded = false;
    gHost.worldUnloaded = [] { unloaded = true; };
    OnWorldUnload();
    EXPECT_TRUE(unloaded);

    // a loaded world keeps the file with no site; a new world's first save removes the old world's, hosted or not
    AfterWorldLoad();
    AfterWorldSave(world);
    EXPECT_EQ(Slurp(path), first);
    for (const NetRole r : { NetRole::Offline, NetRole::Host }) {
        gNetRole = r;
        Spit(path, first.data(), first.size());
        OnWorldUnload();
        AfterWorldSave(world);
        EXPECT_FALSE(std::filesystem::exists(path));
    }
    // and with a site, the new world's own water is written
    gNetRole = NetRole::Offline;
    gHost.current = [] { return static_cast<Site*>(&site); };
    OnWorldUnload();
    AfterWorldSave(world);
    EXPECT_EQ(Slurp(path), first);

    gHost = before;
    gNetRole = role;
}

} // namespace s0save
#endif
