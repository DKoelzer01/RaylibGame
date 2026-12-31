#include "s0save.h"

#include "net.h"
#include "utils/logger.h"

#include <cstdio>
#include <cstring>
#include <filesystem>
#include <random>
#include <set>

namespace s0save {

namespace {

// File: Header, then size bytes of the site's words. sum covers the header before it, the serial and the words. A
// version 3 header ends at sum (no serial).
struct Header {
    char magic[4] = { 'S', '0', 'W', 'S' };
    uint32_t version = kVersion;
    uint64_t key = 0;
    int64_t totalUm = 0;
    uint64_t stateHash = 0;
    uint64_t size = 0;
    uint64_t sum = 0;
    uint64_t serial = 0;
};
static_assert(sizeof(Header) == 56);
bool gNewWorld = true; // not loaded from the save: a sidecar beside it is another world's, even with the same seed
uint64_t gWorldSerial = 0; // the loaded world file's
std::set<std::string> gRefusedUncopied; // refused files whose KeepAside copy failed: still at their path, to rename aside before overwriting
constexpr size_t kSummed = offsetof(Header, sum);
constexpr size_t kNoSerialSize = offsetof(Header, serial);

uint64_t Fnv(const void* p, size_t n, uint64_t h = 0xcbf29ce484222325ull) {
    const uint8_t* b = static_cast<const uint8_t*>(p);
    for (size_t i = 0; i < n; ++i) h = (h ^ b[i]) * 0x100000001b3ull;
    return h;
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

namespace {

uint64_t Sum(const Header& h, const uint8_t* words, size_t n) {
    uint64_t sum = Fnv(&h, kSummed);
    if (h.version >= 4) sum = Fnv(&h.serial, sizeof(h.serial), sum);
    return Fnv(words, n, sum);
}

// The whole file for the site as it stands; empty: the site could not give its state.
std::vector<uint8_t> Serialize(Site& site, uint64_t serial) {
    std::vector<uint8_t> bytes(sizeof(Header));
    Io io(bytes);
    site.io(io);
    if (!io.ok()) return {};
    Header h;
    h.version = site.version();
    h.key = site.key();
    h.totalUm = site.totalUm();
    h.stateHash = site.stateHash();
    h.size = bytes.size() - sizeof(Header);
    h.serial = serial;
    h.sum = Sum(h, bytes.data() + sizeof(Header), (size_t)h.size);
    std::memcpy(bytes.data(), &h, sizeof(h));
    return bytes;
}

bool WriteTmp(const std::string& path, const std::vector<uint8_t>& bytes) {
    if (bytes.empty()) return false;
    FILE* f = std::fopen((path + ".tmp").c_str(), "wb");
    if (!f) return false;
    const bool written = std::fwrite(bytes.data(), 1, bytes.size(), f) == bytes.size();
    return std::fclose(f) == 0 && written;
}

bool RenameTmp(const std::string& path) {
    std::error_code ec;
    std::filesystem::rename(path + ".tmp", path, ec);
    return !ec;
}

void RemoveTmp(const std::string& path) {
    std::error_code ec;
    std::filesystem::remove(path + ".tmp", ec);
}

} // namespace

#ifdef RAYLIBGAME_UNIT_TESTS
// Test hooks (#6303), declared in s0save.h; defined below the namespace.
extern bool gFailCopyForTest;
extern bool gFailRenameForTest;
extern bool gHalfCopyForTest;
#endif

// First free ".refused-N" (1..999) beside path; empty if none free.
std::string FirstFreeAside(const std::string& path) {
    for (int n = 1; n <= 999; ++n) {
        const std::string to = path + ".refused-" + std::to_string(n);
        std::error_code ec;
        if (!std::filesystem::exists(to, ec)) return to;
    }
    return {};
}

std::string KeepAside(const std::string& path) {
    std::error_code ec;
    if (!std::filesystem::exists(path, ec) && !ec) return {}; // nothing to keep: remember nothing; with an error, go on and remember below
    const std::string to = FirstFreeAside(path);
    bool copied = false;
    if (!to.empty()) {
#ifdef RAYLIBGAME_UNIT_TESTS
        if (gFailCopyForTest) {
            if (gHalfCopyForTest) { // a copy cut short by a full disk: half the file at `to`, then the failure
                std::error_code sec;
                const uintmax_t n = std::filesystem::file_size(path, sec);
                if (!sec && n > 0) {
                    FILE* in = std::fopen(path.c_str(), "rb");
                    FILE* out = std::fopen(to.c_str(), "wb");
                    if (in && out) {
                        std::vector<char> half((size_t)(n / 2));
                        if (std::fread(half.data(), 1, half.size(), in) == half.size()) std::fwrite(half.data(), 1, half.size(), out);
                    }
                    if (in) std::fclose(in);
                    if (out) std::fclose(out);
                }
            }
        } else copied = std::filesystem::copy_file(path, to, ec);
#else
        copied = std::filesystem::copy_file(path, to, ec);
#endif
    }
    if (copied) {
        gRefusedUncopied.erase(path);
        return to;
    }
    if (!to.empty()) {
        // A failed copy may have left a truncated `to` behind (free just before, so ours); remove it, so it
        // takes no space and the next rename takes this number. Never remove it if it already existed.
        std::error_code removal;
#ifdef RAYLIBGAME_UNIT_TESTS
        if (gFailCopyForTest) std::filesystem::remove(to, removal);
        else if (ec != std::make_error_code(std::errc::file_exists)) std::filesystem::remove(to, removal);
#else
        if (ec != std::make_error_code(std::errc::file_exists)) std::filesystem::remove(to, removal);
#endif
    }
    gRefusedUncopied.insert(path); // copy failed: the refused file is still at path, next save must rename it aside
    return {};
}

// Rename a remembered refused file aside instead of overwriting it; "" (kept remembered) if it cannot.
std::string RenameAside(const std::string& path) {
#ifdef RAYLIBGAME_UNIT_TESTS
    if (gFailRenameForTest) return {};
#endif
    const std::string to = FirstFreeAside(path);
    if (to.empty()) return {};
    std::error_code ec;
    std::filesystem::rename(path, to, ec);
    if (!ec) {
        gRefusedUncopied.erase(path);
        return to;
    }
    return {};
}

// Before overwriting path: true if no refused file waits there (or a new world drops it on purpose).
// On a rename-aside success, *aside (if given) is the aside path, to rename back if RenameTmp fails.
bool GuardBeforeOverwrite(const std::string& path, std::string* aside = nullptr) {
    if (gNewWorld || !gRefusedUncopied.count(path)) return true;
    std::error_code ec;
    if (!std::filesystem::exists(path, ec) && !ec) { gRefusedUncopied.erase(path); return true; } // gone (e.g. deleted to free a full disk): nothing to keep aside
    const std::string to = RenameAside(path);
    if (!to.empty()) { if (aside) *aside = to; return true; }
    LOG_ERROR("World", "%s: could not keep the refused S0 water aside, the old file is left and the save dropped\n", path.c_str());
    return false;
}

// Best effort: put a renamed-aside file back at path (after a failed RenameTmp). Only a successful restore
// re-enters the memory; if the restore fails the file is safe at the aside, and remembering the path
// would drop every later save on a rename of a now-missing file.
void RenameBack(const std::string& aside, const std::string& path) {
    std::error_code ec;
    std::filesystem::rename(aside, path, ec);
    if (ec) LOG_ERROR("World", "%s: could not restore the refused S0 water to %s\n", aside.c_str(), path.c_str());
    else gRefusedUncopied.insert(path);
}

bool Save(const std::string& path, Site& site, uint64_t serial) {
    if (!WriteTmp(path, Serialize(site, serial))) { RemoveTmp(path); return false; }
    std::string aside;
    if (!GuardBeforeOverwrite(path, &aside)) { RemoveTmp(path); return false; }
    if (RenameTmp(path)) return true;
    if (!aside.empty()) RenameBack(aside, path);
    RemoveTmp(path);
    return false;
}

Result Load(const std::string& path, Site& fresh, uint64_t* serial) {
    std::error_code ec;
    if (!std::filesystem::exists(path, ec)) return ec ? Result::Damaged : Result::NoFile;
    const uintmax_t length = std::filesystem::file_size(path, ec);
    if (ec || length < kNoSerialSize) return Result::Damaged;
    FILE* f = std::fopen(path.c_str(), "rb");
    if (!f) return Result::Damaged;
    Header h;
    std::vector<uint8_t> words;
    bool read = std::fread(&h, kNoSerialSize, 1, f) == 1;
    const size_t head = h.version >= 4 ? sizeof(Header) : kNoSerialSize;
    if (read && h.version >= 4) read = std::fread(&h.serial, sizeof(h.serial), 1, f) == 1;
    read = read && length >= head && h.size == length - head;
    if (read) {
        words.resize((size_t)h.size);
        read = std::fread(words.data(), 1, words.size(), f) == words.size();
    }
    std::fclose(f);
    if (!read || std::memcmp(h.magic, Header{}.magic, 4) != 0 || h.sum != Sum(h, words.data(), words.size()))
        return Result::Damaged;
    if ((h.version < 3 || h.version > kVersion) || h.key != fresh.key()) return Result::Mismatch;
    Io io(words.data(), words.size());
    io.version = h.version;
    fresh.io(io);
    if (!io.ok() || io.remaining() != 0 || fresh.totalUm() != h.totalUm || fresh.stateHash() != h.stateHash) return Result::Damaged;
    if (serial) *serial = h.serial;
    return Result::Ok;
}

Pair CheckSerial(const std::string& path, uint64_t fileSerial) {
    if (!fileSerial || !gWorldSerial) {
        LOG_INFO("World", "%s: no save serial in the %s, so not checked against the world file\n", path.c_str(),
                 fileSerial ? "world file" : "S0 water");
        return Pair::Unchecked;
    }
    if (fileSerial == gWorldSerial) return Pair::Same;
    LOG_WARN("World", "%s: the S0 water is from another save than the world file; loading it anyway\n", path.c_str());
    return Pair::Other;
}

WorldSave::WorldSave(const std::string& worldSave) : path(PathFor(worldSave)) {
    if (gNetRole != NetRole::Offline || !gHost.current) return;
    Site* site = gHost.current();
    if (!site) return;
    std::random_device random;
    id = (((uint64_t)random() << 32) ^ (uint64_t)random()) | 1u;
    worker = std::thread([this, site] { written = WriteTmp(path, Serialize(*site, id)); });
}

void WorldSave::Wait() {
    if (worker.joinable()) worker.join();
}

void WorldSave::Commit() {
    Wait();
    committed = true;
    bool ok = false;
    std::string aside;
    if (id && written) {
        if (!GuardBeforeOverwrite(path, &aside)) { RemoveTmp(path); return; } // guard blocked: skip gNewWorld removal and generic log
        ok = RenameTmp(path);
        if (!ok && !aside.empty()) RenameBack(aside, path);
    }
    if (gNewWorld) { // the save just written replaced whatever world the sidecar belonged to
        std::error_code ec;
        if (!ok) std::filesystem::remove(path, ec);
        if (ec) LOG_ERROR("World", "%s: could not remove the old S0 water\n", path.c_str());
        gNewWorld = false;
    }
    if (id && !ok) {
        RemoveTmp(path);
        LOG_ERROR("World", "%s: could not save the S0 water\n", path.c_str());
    }
}

WorldSave::~WorldSave() {
    Wait();
    if (id && !committed) RemoveTmp(path);
}

void AfterWorldLoad(uint64_t worldSerial) {
    gNewWorld = false;
    gWorldSerial = worldSerial;
    if (gHost.worldLoaded) gHost.worldLoaded();
}

void OnWorldUnload() {
    gNewWorld = true;
    gWorldSerial = 0;
    gRefusedUncopied.clear();
    if (gHost.worldUnloaded) gHost.worldUnloaded();
}

} // namespace s0save

#ifdef RAYLIBGAME_UNIT_TESTS
namespace s0save {
bool gFailCopyForTest = false; // test hook (#6303): treat a KeepAside copy as failed
bool gFailRenameForTest = false; // test hook (#6303): treat a RenameAside rename as failed
bool gHalfCopyForTest = false; // test hook (#6303): with gFailCopyForTest, leave a truncated copy behind
} // namespace s0save
#endif

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests (#5739), on a mock site ----
#include "scene.h"
#include "s0world.h"
#include "world.h"
#include <gtest/gtest.h>

void WorldLoadDoneForTest(); // world.cpp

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

// SaveWorld's side of the sidecar, the world file's rename being between Wait and Commit.
void AfterWorldSave(const std::string& world) {
    WorldSave save(world);
    save.Wait();
    save.Commit();
}

// SaveWorld and LoadWorldSave as the game runs them, on a world of no bodies, with a mock site's sidecar beside it.
struct GameSave {
    TempDir t;
    const Host before = gHost;
    const NetRole role = gNetRole;
    const std::string was = WorldSavePath(), world = t.File("world.sav"), path = PathFor(world);
    const decltype(worldGen) gen = worldGen;
    const bool newWorld = gNewWorld;
    const uint64_t worldSerial = gWorldSerial;
    static inline MockSite site;
    static inline Pair judged;
    static Scene& World() {
        static Scene* const scene = new Scene(Scene::NoGpu{}); // never destroyed (scene.h)
        return *scene;
    }
    GameSave() {
        site = MockSite();
        site.Scramble();
        SetWorldSavePath(world.c_str());
        worldGen.system = {};
        worldGen.systemLoaded = true;
        gNetRole = NetRole::Offline;
        gHost = {};
        gHost.current = [] { return static_cast<Site*>(&site); };
        gHost.worldLoaded = [] { // as s0world's: the sidecar beside the loaded world
            MockSite in;
            uint64_t serial = 0;
            const std::string beside = PathFor(WorldSavePath());
            if (Load(beside, in, &serial) == Result::Ok) judged = CheckSerial(beside, serial);
        };
    }
    ~GameSave() {
        gHost = before;
        gNetRole = role;
        SetWorldSavePath(was.c_str());
        worldGen = gen;
        gNewWorld = newWorld;
        gWorldSerial = worldSerial;
        WorldLoadDoneForTest();
    }
    Pair Reload() {
        judged = Pair::Unchecked;
        EXPECT_TRUE(LoadWorldSave(World())) << LastLoadError();
        return judged;
    }
};

} // namespace

// (#6244) The world file's serial comes back through a load.
TEST(S0Save, ALoadedWorldAndItsSidecarAreOnePair) {
    GameSave g;
    ASSERT_TRUE(SaveWorld(GameSave::World()));
    EXPECT_EQ(g.Reload(), Pair::Same);
}

// (#6244) The sidecar's .tmp cannot be written: the world is saved, the old water stays and the failure is logged.
TEST(S0Save, AGameSaveThatCannotWriteTheSidecarKeepsTheOldOne) {
    GameSave g;
    ASSERT_TRUE(SaveWorld(GameSave::World()));
    const std::vector<char> old = Slurp(g.path);
    std::filesystem::create_directory(g.path + ".tmp"); // in the way of the write
    GameSave::site.tick += 1;
    ::testing::internal::CaptureStderr();
    EXPECT_TRUE(SaveWorld(GameSave::World()));
    const std::string err = ::testing::internal::GetCapturedStderr();
    EXPECT_NE(err.find("could not save the S0 water"), std::string::npos) << err;
    EXPECT_EQ(Slurp(g.path), old);
    EXPECT_EQ(g.Reload(), Pair::Other);
}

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
    MockSite own;
    ASSERT_EQ(Load(path, own), Result::Ok);
    EXPECT_EQ(own.Words(), site.Words()); // (#6244) not byte for byte: each save has its own serial

    gHost = before;
    gNetRole = role;
}

// (#6244) A save cut off before the sidecar's rename leaves the old file whole, and its serial tells.
TEST(S0Save, WithoutCommitTheOldFileStaysAndTheSerialTells) {
    TempDir t;
    static MockSite site;
    site = MockSite();
    site.Scramble();
    const Host before = gHost;
    const NetRole role = gNetRole;
    const std::string world = t.File("world.sav"), path = PathFor(world);
    gNetRole = NetRole::Offline;
    gHost = {};
    gHost.current = [] { return static_cast<Site*>(&site); };
    uint64_t first = 0, second = 0, got = 0;
    {
        WorldSave save(world);
        first = save.serial();
        save.Commit();
    }
    const std::vector<char> old = Slurp(path);
    site.tick += 1;
    {
        WorldSave save(world);
        second = save.serial();
        save.Wait();
        EXPECT_EQ(Slurp(path), old) << "nothing but the .tmp is written before Commit";
    }
    EXPECT_EQ(Slurp(path), old);
    EXPECT_FALSE(std::filesystem::exists(path + ".tmp"));
    EXPECT_NE(first, 0u);
    EXPECT_NE(first, second);
    MockSite b;
    ASSERT_EQ(Load(path, b, &got), Result::Ok);
    EXPECT_EQ(got, first);
    EXPECT_EQ(b.tick, site.tick - 1) << "the older water";
    AfterWorldLoad(second);
    EXPECT_EQ(CheckSerial(path, got), Pair::Other);
    AfterWorldLoad(first);
    EXPECT_EQ(CheckSerial(path, got), Pair::Same);
    EXPECT_EQ(CheckSerial(path, 0), Pair::Unchecked) << "a sidecar without a serial";
    AfterWorldLoad();
    EXPECT_EQ(CheckSerial(path, got), Pair::Unchecked) << "a world file without one: saved with no site loaded";
    gHost = before;
    gNetRole = role;
}

// A write that cannot be made keeps the old file.
TEST(S0Save, FailedWriteKeepsTheOldFile) {
    TempDir t;
    MockSite a, b;
    a.Scramble();
    const std::string path = t.File("a.s0");
    ASSERT_TRUE(Save(path, a));
    const std::vector<char> old = Slurp(path);
    std::filesystem::create_directory(path + ".tmp"); // in the way of the write
    a.tick += 1;
    EXPECT_FALSE(Save(path, a));
    EXPECT_EQ(Slurp(path), old);
}

TEST(S0Save, AFileFromBeforeTheSerialStillLoads) {
    TempDir t;
    MockSite a, b;
    a.Scramble();
    const std::vector<uint8_t> words = a.Words();
    Header h;
    h.version = 3;
    h.key = a.key();
    h.totalUm = a.totalUm();
    h.stateHash = a.stateHash();
    h.size = words.size();
    h.sum = Fnv(words.data(), words.size(), Fnv(&h, kSummed));
    std::vector<char> file(kNoSerialSize + words.size());
    std::memcpy(file.data(), &h, kNoSerialSize);
    std::memcpy(file.data() + kNoSerialSize, words.data(), words.size());
    Spit(t.File("v3.s0"), file.data(), file.size());
    uint64_t serial = 7;
    ASSERT_EQ(Load(t.File("v3.s0"), b, &serial), Result::Ok);
    EXPECT_EQ(serial, 0u);
    EXPECT_EQ(b.Words(), words);
}

TEST(S0Save, AVersion5WorldLoadsWithNothingToppedUp) { // (#6427)
    TempDir t;
    s0world::Saved from, to;
    from.refused.push_back({ 7, { 1, 2, 3 }, 500 });
    std::vector<uint8_t> words;
    Io io(words);
    from.io(io);
    words.resize(words.size() - sizeof(int64_t)); // version 5 ends at the refused pours
    Header h;
    h.version = 5;
    h.key = from.key();
    h.totalUm = from.totalUm();
    h.size = words.size();
    h.sum = Sum(h, words.data(), words.size());
    std::vector<char> file(sizeof(Header) + words.size());
    std::memcpy(file.data(), &h, sizeof(Header));
    std::memcpy(file.data() + sizeof(Header), words.data(), words.size());
    Spit(t.File("v5.s0"), file.data(), file.size());
    to.toppedUpUm = 0;
    ASSERT_EQ(Load(t.File("v5.s0"), to), Result::Ok);
    EXPECT_EQ(to.toppedUpUm, 0);
    ASSERT_EQ(to.refused.size(), 1u);
    EXPECT_EQ(to.refused[0].um, 500);
}

TEST(S0Save, RefusedCopyFailureRenamesAsideOnNextSave) {
    TempDir t;
    MockSite a, b;
    a.Scramble();
    const std::string path = t.File("a.s0");
    AfterWorldLoad(1);
    ASSERT_TRUE(Save(path, a));
    const std::vector<char> snapshot = Slurp(path);
    gFailCopyForTest = true;
    EXPECT_EQ(KeepAside(path), "");
    gFailCopyForTest = false;
    a.tick += 1;
    ASSERT_TRUE(Save(path, a));
    EXPECT_EQ(Slurp(path + ".refused-1"), snapshot);
    ASSERT_EQ(Load(path, b), Result::Ok);
    EXPECT_EQ(b.tick, a.tick);
    EXPECT_FALSE(std::filesystem::exists(path + ".tmp"));
    OnWorldUnload();
}

TEST(S0Save, RefusedCopyAndRenameFailuresKeepTheOldFile) {
    TempDir t;
    MockSite a, b;
    a.Scramble();
    const std::string path = t.File("a.s0");
    AfterWorldLoad(1);
    ASSERT_TRUE(Save(path, a));
    const std::vector<char> old = Slurp(path);
    gFailCopyForTest = true;
    gFailRenameForTest = true;
    EXPECT_EQ(KeepAside(path), "");
    a.tick += 1;
    ::testing::internal::CaptureStderr();
    EXPECT_FALSE(Save(path, a));
    const std::string err = ::testing::internal::GetCapturedStderr();
    EXPECT_NE(err.find("could not keep the refused S0 water aside"), std::string::npos) << err;
    EXPECT_EQ(Slurp(path), old);
    EXPECT_FALSE(std::filesystem::exists(path + ".tmp"));
    gFailCopyForTest = false;
    gFailRenameForTest = false;
    ASSERT_TRUE(Save(path, a));
    ASSERT_EQ(Load(path, b), Result::Ok);
    EXPECT_EQ(b.tick, a.tick);
    OnWorldUnload();
}

TEST(S0Save, RefusedCopyFailureThenFileGoneSaveSucceeds) {
    TempDir t;
    MockSite a, b;
    a.Scramble();
    const std::string path = t.File("a.s0");
    AfterWorldLoad(1);
    ASSERT_TRUE(Save(path, a));
    gFailCopyForTest = true;
    EXPECT_EQ(KeepAside(path), "");
    gFailCopyForTest = false;
    std::filesystem::remove(path); // deleted to make room on the full disk
    a.tick += 1;
    ASSERT_TRUE(Save(path, a));
    ASSERT_EQ(Load(path, b), Result::Ok);
    EXPECT_EQ(b.tick, a.tick);
    EXPECT_FALSE(std::filesystem::exists(path + ".refused-1"));
    OnWorldUnload();
}

TEST(S0Save, HalfCopyLeavesNoTruncatedAside) {
    TempDir t;
    MockSite a, b;
    a.Scramble();
    const std::string path = t.File("a.s0");
    AfterWorldLoad(1);
    ASSERT_TRUE(Save(path, a));
    const std::vector<char> snapshot = Slurp(path);
    gFailCopyForTest = true;
    gHalfCopyForTest = true;
    EXPECT_EQ(KeepAside(path), "");
    gFailCopyForTest = false;
    gHalfCopyForTest = false;
    EXPECT_FALSE(std::filesystem::exists(path + ".refused-1")) << "the truncated copy must be removed";
    a.tick += 1;
    ASSERT_TRUE(Save(path, a));
    EXPECT_EQ(Slurp(path + ".refused-1"), snapshot);
    ASSERT_EQ(Load(path, b), Result::Ok);
    EXPECT_EQ(b.tick, a.tick);
    OnWorldUnload();
}

// The game's own path: a remembered refusal through WorldSave::Commit.
struct CommitFixture {
    TempDir t;
    static MockSite site;
    Host before = gHost;
    NetRole role = gNetRole;
    bool wasNewWorld = gNewWorld;
    std::string world, path;
    CommitFixture() {
        site = MockSite();
        site.Scramble();
        world = t.File("world.sav");
        path = PathFor(world);
        gNetRole = NetRole::Offline;
        gHost = {};
        gHost.current = [] { return static_cast<Site*>(&site); };
        AfterWorldLoad(1);
        WorldSave save(world);
        save.Commit();
        EXPECT_TRUE(std::filesystem::exists(path));
    }
    ~CommitFixture() { gHost = before; gNetRole = role; gNewWorld = wasNewWorld; OnWorldUnload(); }
    void RememberRefusal() {
        gFailCopyForTest = true;
        EXPECT_EQ(KeepAside(path), "");
        gFailCopyForTest = false;
    }
    void Commit() { WorldSave save(world); save.Commit(); }
};
inline MockSite CommitFixture::site;

TEST(S0Save, CommitCopyFailureRenamesAsideAndLoadsNew) {
    CommitFixture f;
    const std::vector<char> old = Slurp(f.path);
    f.RememberRefusal();
    CommitFixture::site.tick += 1;
    f.Commit();
    EXPECT_EQ(Slurp(f.path + ".refused-1"), old);
    MockSite b;
    ASSERT_EQ(Load(f.path, b), Result::Ok);
    EXPECT_EQ(b.tick, CommitFixture::site.tick);
    EXPECT_FALSE(std::filesystem::exists(f.path + ".tmp"));
}

TEST(S0Save, CommitCopyAndRenameFailuresKeepOldFileThenNextCommitWorks) {
    CommitFixture f;
    const std::vector<char> old = Slurp(f.path);
    gFailCopyForTest = true;
    gFailRenameForTest = true;
    EXPECT_EQ(KeepAside(f.path), "");
    CommitFixture::site.tick += 1;
    ::testing::internal::CaptureStderr();
    f.Commit();
    const std::string err = ::testing::internal::GetCapturedStderr();
    EXPECT_EQ(std::count(err.begin(), err.end(), '\n'), 1) << err;
    EXPECT_NE(err.find("could not keep the refused S0 water aside"), std::string::npos) << err;
    EXPECT_EQ(Slurp(f.path), old);
    EXPECT_FALSE(std::filesystem::exists(f.path + ".tmp"));
    gFailCopyForTest = false;
    gFailRenameForTest = false;
    f.Commit();
    MockSite b;
    ASSERT_EQ(Load(f.path, b), Result::Ok);
    EXPECT_EQ(b.tick, CommitFixture::site.tick);
    EXPECT_EQ(Slurp(f.path + ".refused-1"), old);
}

TEST(S0Save, CommitNewWorldDropsRememberedRefusalWithoutAside) {
    CommitFixture f;
    f.RememberRefusal();
    CommitFixture::site.tick += 1;
    gNewWorld = true; // a new world over this name: the old file is dropped on purpose, memory intact
    f.Commit();
    EXPECT_FALSE(std::filesystem::exists(f.path + ".refused-1"));
    MockSite b;
    ASSERT_EQ(Load(f.path, b), Result::Ok);
    EXPECT_EQ(b.tick, CommitFixture::site.tick);
}

TEST(S0Save, RefusedMemoryClearedOnUnload) {
    TempDir t;
    MockSite a, b;
    a.Scramble();
    const std::string path = t.File("a.s0");
    AfterWorldLoad(1);
    ASSERT_TRUE(Save(path, a));
    gFailCopyForTest = true;
    EXPECT_EQ(KeepAside(path), "");
    gFailCopyForTest = false;
    OnWorldUnload();
    AfterWorldLoad(1);
    a.tick += 1;
    ASSERT_TRUE(Save(path, a));
    EXPECT_FALSE(std::filesystem::exists(path + ".refused-1"));
    ASSERT_EQ(Load(path, b), Result::Ok);
    EXPECT_EQ(b.tick, a.tick);
    OnWorldUnload();
}

} // namespace s0save
#endif
