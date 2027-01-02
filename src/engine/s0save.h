#ifndef S0SAVE_H
#define S0SAVE_H

// (#5739) Saving S0 water (#4176). One site's state goes into a sidecar file, <world save>.s0, beside the world save.
// The world save keeps the old fluid data and its format: RAYLIBGAME_WATER_S0=0 restores the old water, and switching
// shows each sim's own last state. Only a single-player game writes the sidecar (multiplayer uses the old water), and a
// save with no site loaded leaves the file as it is, unless
// the world is new (not loaded from the save): a file there is then an older world's, and its first save removes it.
//
// The file holds the site's words as they are (no rounding): every field the site hands to Io, with the site's total
// volume and stateHash, which a load checks again. A truncated or damaged file is refused by its checksum before the
// site is touched. S0 saves may break between builds (bump kVersion): an old sidecar is refused and the site refills.
//
// (#6244) The sidecar and the world file are two renames. SaveWorld writes both under .tmp names (the sidecar's on a
// worker thread, beside the world file's writing), waits for the worker, then renames the two one after the other. Both
// carry the save's serial, so a load notices a pair from two saves (a kill between the renames, a failed sidecar write):
// it says so and loads the water anyway. No write is left in flight when SaveWorld returns, so quitting, loading and
// copying or backing up a save never meet one.

#include <cstddef>
#include <cstdint>
#include <string>
#include <thread>
#include <type_traits>
#include <vector>

namespace s0save {

// 8: a site's tile may carry the rock under its water (s0sites, #6776), older versions load with none. 7: it may carry cellar
// water (#6427), older versions load with none. A file is written with the lowest version that holds it: rock under water 8,
// else cellar water 7, else 6, which older builds read. 6: the bucket's topped-up tally ends s0world::Saved (#6427), a version 5 loads it as 0; 5: the window's motion after a site's words (#6368); 4: the save's serial (#6244). 3 (no serial) and 4 still load, their
// water at rest.
constexpr uint32_t kPlainVersion = 6;  // what it writes without cellar water or rock under water
constexpr uint32_t kCellarVersion = 7; // with cellar water only
constexpr uint32_t kRockVersion = 8;   // with rock under water
constexpr uint32_t kVersion = kRockVersion; // the newest this build reads

// One function for both directions, so saving and loading cannot drift apart: a site calls these on every state field,
// in a fixed order. After a failure (loading only) reads give zeros and empty lists, so loops over them end.
class Io {
public:
    explicit Io(std::vector<uint8_t>& out) : out(&out) {}
    Io(const uint8_t* data, size_t size) : in(data), left(size) {}
    bool saving() const { return out != nullptr; }
    uint32_t version = kVersion; // loading: the file's
    bool ok() const { return good; }
    void fail() { good = false; }
    size_t remaining() const { return left; } // loading: bytes not read yet

    // A number, an enum, or a struct without padding (no bool: a byte other than 0 or 1 is not one).
    template <class T> void value(T& v) {
        static_assert(!std::is_same_v<T, bool> && (std::is_floating_point_v<T> || std::has_unique_object_representations_v<T>));
        raw(&v, sizeof(T));
    }
    // An array the site's set-up sized (cells, faces, tiles): the file must hold exactly as many.
    template <class T> void fixed(std::vector<T>& v) {
        uint64_t n = v.size();
        value(n);
        if (n != v.size()) fail();
        for (T& e : v) value(e);
    }
    // A list whose length is state (sources, drops, boxes). count: for elements the site reads field by field; elemBytes
    // is the least one takes in the file, so a damaged count never sizes a list past the file.
    size_t count(size_t n, size_t elemBytes) {
        uint64_t v = n;
        value(v);
        if (!saving() && v > left / (elemBytes ? elemBytes : 1)) { fail(); return 0; }
        return (size_t)v;
    }
    template <class T> void list(std::vector<T>& v) {
        const size_t n = count(v.size(), sizeof(T));
        if (!saving()) v.resize(n);
        for (T& e : v) value(e);
    }

private:
    void raw(void* p, size_t n);
    std::vector<uint8_t>* out = nullptr;
    const uint8_t* in = nullptr;
    size_t left = 0;
    bool good = true;
};

// What a saved S0 site gives. s0sites::SaveSite implements it over the window's per-column water store; the core has no
// accessor for a swe::Hybrid's whole state.
struct Site {
    virtual ~Site() = default;
    // What the state belongs to: at least world seed and body; a fixed box also its origin, size and rock (a per-column
    // store that does not depend on a window leaves the window out). A file with another key is refused.
    virtual uint64_t key() const = 0;
    // Every state field: cells, momenta, film marks and clock, remainders, ledgers, sources, tick and counters. Saving
    // must not change the site. Loading is into a site built from the same terrain; call io.fail() on a bad value.
    virtual void io(Io& io) = 0;
    virtual uint32_t version() { return kVersion; } // what the words io() has just written need
    virtual int64_t totalUm() const = 0;    // exact water volume (swe::Hybrid::totalUm)
    virtual uint64_t stateHash() const = 0; // swe::Hybrid::stateHash
};

enum class Result {
    Ok,
    NoFile,   // nothing saved: fill the site as new
    Damaged,  // truncated or changed: the file was refused
    Mismatch, // another version or another place
};

std::string PathFor(const std::string& worldSave); // worldSave + ".s0"
// written to a .tmp and renamed over; false: the old file stays. serial: the world save's (0: none)
bool Save(const std::string& path, Site& site, uint64_t serial = 0);
// Into a freshly built site. Ok: the site's totalUm and stateHash are those saved, and *serial the file's (0: it has
// none). Anything else: the site may hold part of the file, so build it again.
Result Load(const std::string& path, Site& fresh, uint64_t* serial = nullptr);

enum class Pair {
    Same,      // the world file and the sidecar are from one save
    Other,     // from two saves
    Unchecked, // one of them has no serial (an older file, or a world saved with no site loaded)
};
// A loaded sidecar's serial against the loaded world file's (AfterWorldLoad); logs anything but Same.
Pair CheckSerial(const std::string& path, uint64_t fileSerial);

// (#6244) A copy of the file beside it that nothing writes over (path + ".refused-N", the first N free), for saved water a
// load refused: the next save drops it from `path`. Returns the copy's path; empty: no copy.
std::string KeepAside(const std::string& path);

// The game's side, set by whoever owns the S0 site; all may stay null.
struct Host {
    Site* (*current)() = nullptr;   // the loaded site; null: S0 off or not loaded (the saved file stays)
    void (*worldLoaded)() = nullptr; // a world was loaded: drop the site, and Load when building it again
    // The world goes (unloadWorld: before a new one is generated, and as the first step of a load, before worldLoaded):
    // drop the site, and do not Load unless worldLoaded follows.
    void (*worldUnloaded)() = nullptr;
};
inline Host gHost;
// One SaveWorld's sidecar. Made before the world file is written: Host::current takes the copy of the site's state here,
// then a worker encodes it (#6368) and writes it to the sidecar's .tmp. So what current() returns must read nothing live,
// and stay as it is until this is gone. Gone without Commit: the sidecar stays as it was.
class WorldSave {
public:
    explicit WorldSave(const std::string& worldSave);
    ~WorldSave();
    WorldSave(const WorldSave&) = delete;
    WorldSave& operator=(const WorldSave&) = delete;
    uint64_t serial() const { return id; } // for the world file; 0: this save writes no sidecar
    void Wait();   // the .tmp is complete, or failed: before the world file's rename
    void Commit(); // right after the world file's rename

private:
    std::string path;
    std::thread worker;
    uint64_t id = 0;
    bool written = false; // the worker's until Wait()
    bool committed = false;
};
void AfterWorldLoad(uint64_t worldSerial = 0); // LoadWorldSave calls it; the serial the world file holds
void OnWorldUnload();                          // unloadWorld calls it

#ifdef RAYLIBGAME_UNIT_TESTS
extern bool gFailCopyForTest;
extern bool gFailRenameForTest;
extern bool gHalfCopyForTest; // with gFailCopyForTest: leave a truncated copy at the aside, as a full disk would
#endif

} // namespace s0save

#endif
