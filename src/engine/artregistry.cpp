// Art model registry (#2454): models.txt, job-thread loads, hot reload. See artregistry.h.
#include "artregistry.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <mutex>
#include <sstream>
#include <unordered_map>

#include "jobsystem.h"
#include "utils/logger.h"

JobSystem& WorldJobs(); // world.cpp: the shared worker pool

namespace art {

namespace {

constexpr double kCheckEvery = 0.5; // seconds between modification-time checks

using FileTime = long long; // std::filesystem::file_time_type ticks; 0 = missing

FileTime ModTime(const std::string& path) {
    std::error_code ec;
    const auto t = std::filesystem::last_write_time(path, ec);
    return ec ? 0 : (FileTime)t.time_since_epoch().count();
}

bool ReadText(const std::string& path, std::string& out) {
    std::ifstream f(path, std::ios::binary);
    if (!f) return false;
    std::ostringstream s;
    s << f.rdbuf();
    out = s.str();
    return true;
}

// What a job hands back. Shared with the job, so a registry reset while it runs is safe.
struct LoadResult {
    std::mutex m;
    bool done = false;
    std::shared_ptr<const ArtModel> model;
    std::string err;
};

struct Slot {
    ModelEntry entry;
    std::string path;                       // root + entry.file
    std::shared_ptr<const ArtModel> live;   // what draws
    std::shared_ptr<LoadResult> loading;    // a load in flight
    bool requested = false;                 // ArtModelFor asked for it: load, and watch the file
    FileTime loadedTime = 0;                // the file's time when the last load started
};

struct Registry {
    bool init = false;
    JobSystem* jobs = nullptr;
    std::string tablePath, root;
    FileTime tableTime = 0;
    double nextCheck = 0;
    std::vector<Slot> slots;
    std::unordered_map<std::string, size_t> byId;
    std::vector<AttachRule> attach; // (#2558) the table's attach lines
    std::vector<ModelEntry> testEntries; // (#2773) ArtModels_TestEntry: after the table's
};

Registry& R() {
    static Registry r;
    return r;
}

void StartLoad(Registry& r, Slot& s) {
    auto res = std::make_shared<LoadResult>();
    s.loading = res;
    s.loadedTime = ModTime(s.path);
    const std::string path = s.path;
    auto job = [res, path] {
        std::string err;
        auto m = LoadArtModel(path, &err);
        std::lock_guard<std::mutex> lock(res->m);
        res->model = std::move(m);
        res->err = std::move(err);
        res->done = true;
    };
    if (r.jobs) r.jobs->submit(5.0f, std::move(job), true);
    else job();
}

// (Re)reads the table. Slots whose id and file are unchanged keep their model; a changed file reloads.
void LoadTable(Registry& r) {
    r.tableTime = ModTime(r.tablePath);
    std::string text, err;
    std::vector<ModelEntry> entries;
    r.attach.clear();
    if (r.tableTime && ReadText(r.tablePath, text) && !ParseModelTable(text, entries, &err, &r.attach))
        LOG_WARN("art", "%s: %s (the entries before it are used)", r.tablePath.c_str(), err.c_str());
    for (const ModelEntry& t : r.testEntries) { // the later line wins
        auto same = std::find_if(entries.begin(), entries.end(), [&](const ModelEntry& e) { return e.id == t.id; });
        if (same != entries.end()) *same = t; else entries.push_back(t);
    }
    std::vector<Slot> slots;
    std::unordered_map<std::string, size_t> byId;
    for (ModelEntry& e : entries) {
        Slot s;
        s.path = r.root + e.file;
        auto old = r.byId.find(e.id);
        if (old != r.byId.end() && r.slots[old->second].path == s.path) {
            s = r.slots[old->second]; // keep the model, its load and its watch
        } else if (old != r.byId.end() && r.slots[old->second].requested) {
            s.requested = true; // the file changed: load the new one (the old model draws until it lands)
            s.live = r.slots[old->second].live;
        }
        s.entry = std::move(e);
        byId[s.entry.id] = slots.size();
        slots.push_back(std::move(s));
    }
    r.slots = std::move(slots);
    r.byId = std::move(byId);
    for (Slot& s : r.slots)
        if (s.requested && !s.loading && s.loadedTime == 0) StartLoad(r, s);
}

Registry& Ready() {
    Registry& r = R();
    if (!r.init) ArtModels_Init(&WorldJobs());
    return r;
}

} // namespace

Matrix ModelEntry::placement() const {
    return MatrixMultiply(MatrixMultiply(MatrixScale(scale, scale, scale), MatrixRotateY(yawDeg * DEG2RAD)),
                          MatrixTranslate(offset.x, offset.y, offset.z));
}

bool ParseModelTable(const std::string& text, std::vector<ModelEntry>& out, std::string* err, std::vector<AttachRule>* attach) {
    out.clear();
    if (attach) attach->clear();
    std::unordered_map<std::string, size_t> seen;
    std::istringstream in(text);
    std::string line;
    int lineNo = 0;
    auto bad = [&](const std::string& why) {
        if (err) *err = "line " + std::to_string(lineNo) + ": " + why;
        return false;
    };
    while (std::getline(in, line)) {
        ++lineNo;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        const size_t hash = line.find('#');
        if (hash != std::string::npos) line.resize(hash);
        std::istringstream w(line);
        std::string word;
        if (!(w >> word)) continue;
        if (word == "model") {
            ModelEntry e;
            if (!(w >> e.id >> e.file)) return bad("model needs <object id> <file>");
            if (e.id.find(':') == std::string::npos) return bad("object id '" + e.id + "' is not <kind>:<name>");
            if (e.file.size() < 5 || e.file.compare(e.file.size() - 4, 4, ".glb") != 0) return bad("file '" + e.file + "' is not a .glb");
            while (w >> word) {
                if (word == "scale") { if (!(w >> e.scale) || e.scale <= 0) return bad("scale needs a positive number"); }
                else if (word == "yaw") { if (!(w >> e.yawDeg)) return bad("yaw needs degrees"); }
                else if (word == "offset") { if (!(w >> e.offset.x >> e.offset.y >> e.offset.z)) return bad("offset needs x y z"); }
                else return bad("unknown option '" + word + "'");
            }
            auto it = seen.find(e.id);
            if (it != seen.end()) out[it->second] = std::move(e); // the later line wins
            else { seen[e.id] = out.size(); out.push_back(std::move(e)); }
        } else if (word == "clip") {
            std::string state, clip;
            if (out.empty()) return bad("clip before any model line");
            if (!(w >> state >> clip)) return bad("clip needs <game state> <clip name>");
            out.back().clips.emplace_back(state, clip);
        } else if (word == "attach") {
            AttachRule a;
            if (!(w >> a.attached >> a.host >> a.adapter >> a.anchor.x >> a.anchor.y >> a.anchor.z))
                return bad("attach needs <attached id> <host id> <adapter id> <x> <y> <z>");
            if (attach) attach->push_back(std::move(a));
        } else {
            return bad("unknown line '" + word + "'");
        }
    }
    return true;
}

void ArtModels_Init(JobSystem* jobs, const std::string& tablePath, const std::string& modelsRoot) {
    Registry& r = R();
    r = Registry{};
    r.init = true;
    r.jobs = jobs;
    r.tablePath = tablePath;
    r.root = modelsRoot;
    LoadTable(r);
}

void ArtModels_Shutdown() { R() = Registry{}; }

std::shared_ptr<const ArtModel> ArtModelFor(const std::string& id, const ModelEntry** entry) {
    Registry& r = Ready();
    auto it = r.byId.find(id);
    if (it == r.byId.end()) {
        if (entry) *entry = nullptr;
        return nullptr;
    }
    Slot& s = r.slots[it->second];
    if (entry) *entry = &s.entry;
    if (!s.requested) {
        s.requested = true;
        StartLoad(r, s);
    }
    return s.live;
}

const std::vector<AttachRule>& ArtAttachRules() { return Ready().attach; }

int ClipFor(const ArtModel& model, const ModelEntry* entry, const std::string& state) {
    if (entry)
        for (const auto& c : entry->clips)
            if (c.first == state) return model.clipIndex(c.second);
    return model.clipIndex(state);
}

int ArtModels_Poll(double now) {
    Registry& r = Ready();
    int swapped = 0;
    for (Slot& s : r.slots) {
        if (!s.loading) continue;
        std::shared_ptr<const ArtModel> m;
        std::string err;
        {
            std::lock_guard<std::mutex> lock(s.loading->m);
            if (!s.loading->done) continue;
            m = std::move(s.loading->model);
            err = std::move(s.loading->err);
        }
        s.loading.reset();
        if (m) {
            for (const std::string& w : m->warnings) LOG_WARN("art", "%s: %s", s.path.c_str(), w.c_str());
            LOG_INFO("art", "%s %s: %d triangles, %d clips", s.live ? "reloaded" : "loaded", s.entry.id.c_str(),
                     m->triangles, (int)m->clips.size());
            s.live = std::move(m);
            ++swapped;
        } else if (s.live) {
            LOG_WARN("art", "%s; keeping the model already loaded", err.c_str());
        } else {
            LOG_INFO("art", "%s: %s draws its code model", err.c_str(), s.entry.id.c_str());
        }
    }
    if (now >= r.nextCheck) {
        r.nextCheck = now + kCheckEvery;
        if (ModTime(r.tablePath) != r.tableTime) LoadTable(r);
        for (Slot& s : r.slots)
            if (s.requested && !s.loading && ModTime(s.path) != s.loadedTime) StartLoad(r, s);
    }
    return swapped;
}

void ArtModels_TestEntry(const std::string& id, const std::string& file) {
    Registry& r = Ready();
    ModelEntry e;
    e.id = id;
    e.file = file;
    r.testEntries.push_back(std::move(e));
    LoadTable(r);
}

} // namespace art

#ifdef RAYLIBGAME_UNIT_TESTS
// ---- Unit tests: models.txt parsing, the code-model fallback, load-on-first-use and hot reload ----
#include "unit_helpers.h"
#include <chrono>
#include <cstdio>
#include <thread>

namespace {
using art::ReadText;

// Copies src to dst, or writes text when src is null.
void PutFile(const std::string& dst, const char* text, const std::string& src = "") {
    std::string bytes = text ? text : "";
    if (!src.empty()) ReadText(src, bytes);
    FILE* f = fopen(dst.c_str(), "wb");
    ASSERT_TRUE(f);
    fwrite(bytes.data(), 1, bytes.size(), f);
    fclose(f);
}

// Pushes the file's modification time forward, so a rewrite within the clock's resolution still counts as a change.
void Touch(const std::string& path, int seconds) {
    std::error_code ec;
    std::filesystem::last_write_time(path, std::filesystem::last_write_time(path, ec) + std::chrono::seconds(seconds), ec);
}

} // namespace

// Writes <name>.glb with the loader tests' fixture (artmodel.cpp); declared here to share it.
std::string ArtModelTest_WriteGlb(const char* name, int texSize);

TEST(ArtRegistry, ParsesTable) {
    std::vector<art::ModelEntry> e;
    std::string err;
    ASSERT_TRUE(art::ParseModelTable("# comment\r\n"
                                     "model creature:woolback creatures/woolback.glb scale 0.5 yaw 90 offset 0 0.1 0  # tail\n"
                                     "clip walk trot\n"
                                     "clip idle graze\n"
                                     "\n"
                                     "model part:anvil machines/anvil.glb\n"
                                     "model part:anvil machines/anvil2.glb\n",
                                     e, &err)) << err;
    ASSERT_EQ(e.size(), 2u);
    EXPECT_EQ(e[0].id, "creature:woolback");
    EXPECT_FLOAT_EQ(e[0].scale, 0.5f);
    EXPECT_FLOAT_EQ(e[0].yawDeg, 90.0f);
    EXPECT_FLOAT_EQ(e[0].offset.y, 0.1f);
    ASSERT_EQ(e[0].clips.size(), 2u);
    EXPECT_EQ(e[0].clips[0].second, "trot");
    EXPECT_EQ(e[1].file, "machines/anvil2.glb"); // the later line wins
    // placement: scale 0.5, yaw 90 (x -> -z), then offset.
    const Vector3 p = Vector3Transform({2, 0, 0}, e[0].placement());
    EXPECT_NEAR(p.x, 0.0f, 1e-5f);
    EXPECT_NEAR(p.y, 0.1f, 1e-5f);
    EXPECT_NEAR(p.z, -1.0f, 1e-5f);

    EXPECT_FALSE(art::ParseModelTable("model woolback a.glb\n", e, &err));
    EXPECT_NE(err.find("line 1"), std::string::npos);
    EXPECT_FALSE(art::ParseModelTable("model creature:a a.obj\n", e, &err));
    EXPECT_FALSE(art::ParseModelTable("clip walk walk\n", e, &err));
    EXPECT_FALSE(art::ParseModelTable("model creature:a a.glb\nmodel creature:b b.glb tint 3\n", e, &err));
    EXPECT_NE(err.find("line 2"), std::string::npos);
    EXPECT_EQ(e.size(), 1u); // the entries before the bad line stay
}

// (#2558) attach lines: an adapter drawn where an attached part touches its host.
TEST(ArtRegistry, ParsesAttachLines) {
    std::vector<art::ModelEntry> e;
    std::vector<art::AttachRule> a;
    std::string err;
    const char* text = "model part:bellows machines/bellows.glb\n"
                       "attach part:bellows part:bloomery port:tuyere 0 0.19 0.25  # the nozzle tip\n";
    ASSERT_TRUE(art::ParseModelTable(text, e, &err, &a)) << err;
    ASSERT_EQ(a.size(), 1u);
    EXPECT_EQ(a[0].attached, "part:bellows");
    EXPECT_EQ(a[0].host, "part:bloomery");
    EXPECT_EQ(a[0].adapter, "port:tuyere");
    EXPECT_FLOAT_EQ(a[0].anchor.y, 0.19f);
    EXPECT_FLOAT_EQ(a[0].anchor.z, 0.25f);
    ASSERT_TRUE(art::ParseModelTable(text, e, &err)) << err; // without an attach list the lines are skipped
    EXPECT_EQ(e.size(), 1u);
    EXPECT_FALSE(art::ParseModelTable("attach part:bellows part:bloomery port:tuyere 0 0.19\n", e, &err, &a));
    EXPECT_NE(err.find("attach needs"), std::string::npos);
}

TEST(ArtRegistry, FallbackLoadAndHotReload) {
    namespace fs = std::filesystem;
    const std::string dir = "artregistry_test/";
    fs::remove_all(dir);
    fs::create_directories(dir + "models");
    const std::string table = dir + "models.txt", glb = dir + "models/thing.glb";
    PutFile(table, "model part:thing thing.glb\nclip work stretch\nmodel part:absent absent.glb\n");
    const std::string fixture = ArtModelTest_WriteGlb("artregistry_fixture", 4);
    PutFile(glb, nullptr, fixture);

    art::ArtModels_Init(nullptr, table, dir + "models/"); // inline loads: results at the next poll
    double now = 0;
    const art::ModelEntry* entry = nullptr;
    EXPECT_FALSE(art::ArtModelFor("part:unlisted", &entry)); // no entry: the code model
    EXPECT_EQ(entry, nullptr);
    EXPECT_FALSE(art::ArtModelFor("part:thing", &entry));    // first use starts the load
    ASSERT_NE(entry, nullptr);
    EXPECT_FALSE(art::ArtModelFor("part:absent"));
    EXPECT_EQ(art::ArtModels_Poll(now), 1);
    auto first = art::ArtModelFor("part:thing", &entry);
    ASSERT_TRUE(first);
    EXPECT_FALSE(art::ArtModelFor("part:absent"));           // missing file: still the code model
    EXPECT_EQ(art::ClipFor(*first, entry, "work"), first->clipIndex("stretch"));
    EXPECT_EQ(art::ClipFor(*first, entry, "bend"), first->clipIndex("bend")); // same-named clip
    EXPECT_EQ(art::ClipFor(*first, entry, "swim"), -1);

    // A broken re-export keeps the model shown.
    PutFile(glb, "not a model");
    Touch(glb, 2);
    now += 1.0;
    EXPECT_EQ(art::ArtModels_Poll(now), 0); // starts the reload (inline: done now), swaps at the next poll
    EXPECT_EQ(art::ArtModels_Poll(now), 0);
    EXPECT_EQ(art::ArtModelFor("part:thing"), first);

    // A good re-export swaps in a new generation.
    PutFile(glb, nullptr, fixture);
    Touch(glb, 4);
    now += 1.0;
    art::ArtModels_Poll(now);
    EXPECT_EQ(art::ArtModels_Poll(now), 1);
    auto second = art::ArtModelFor("part:thing");
    ASSERT_TRUE(second);
    EXPECT_NE(second->generation, first->generation);

    // The table changes: the entry is gone, so the object draws its code model again.
    PutFile(table, "model part:other thing.glb\n");
    Touch(table, 6);
    now += 1.0;
    art::ArtModels_Poll(now);
    EXPECT_FALSE(art::ArtModelFor("part:thing"));
    art::ArtModelFor("part:other");
    EXPECT_EQ(art::ArtModels_Poll(now), 1);
    EXPECT_TRUE(art::ArtModelFor("part:other"));

    art::ArtModels_Shutdown();
    remove(fixture.c_str());
    fs::remove_all(dir);
}

TEST(ArtRegistry, LoadsOnTheJobSystem) {
    namespace fs = std::filesystem;
    const std::string dir = "artregistry_jobs/";
    fs::remove_all(dir);
    fs::create_directories(dir);
    const std::string fixture = ArtModelTest_WriteGlb("artregistry_jobs_fixture", 4);
    PutFile(dir + "thing.glb", nullptr, fixture);
    PutFile(dir + "models.txt", "model part:thing thing.glb\n");
    {
        JobSystem jobs(1);
        art::ArtModels_Init(&jobs, dir + "models.txt", dir);
        EXPECT_FALSE(art::ArtModelFor("part:thing"));
        const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(10); // wall-clock: a worker thread
        while (!art::ArtModelFor("part:thing") && std::chrono::steady_clock::now() < deadline) {
            art::ArtModels_Poll(0);
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
        EXPECT_TRUE(art::ArtModelFor("part:thing"));
        art::ArtModels_Shutdown();
    } // the pool joins before the files go
    remove(fixture.c_str());
    fs::remove_all(dir);
}

// (#2454) The shipped table: every line parses, names a file that exists under assets/models/, and that file loads
// (cgltf_validate included, LoadArtModel). A broken export would otherwise only show as the code model in game. A
// checkout without the LFS bytes (hosted CI) has pointer files: those are checked for existence only.
TEST(ArtRegistry, ShippedModelsLoad) {
    std::string text;
    if (!ReadText("resources/data/models.txt", text)) FAIL() << "run from the repo root"; // (#3540) a missing data file is red, not off
    std::vector<art::ModelEntry> entries;
    std::string err;
    ASSERT_TRUE(art::ParseModelTable(text, entries, &err)) << err;
    EXPECT_FALSE(entries.empty());
    int loaded = 0, pointers = 0;
    for (const art::ModelEntry& e : entries) {
        const std::string path = "assets/models/" + e.file;
        if (!std::filesystem::exists(path)) { ADD_FAILURE() << e.id << ": " << path << " is missing"; continue; }
        std::string why;
        if (art::LoadArtModel(path, &why)) { ++loaded; continue; }
        if (why.find("LFS pointer") != std::string::npos) { ++pointers; continue; }
        ADD_FAILURE() << e.id << ": " << path << ": " << why;
    }
    printf("[ ShippedModelsLoad ] %d loaded, %d LFS pointers (existence only)\n", loaded, pointers);
}
#endif // RAYLIBGAME_UNIT_TESTS
