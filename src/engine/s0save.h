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

#include <cstddef>
#include <cstdint>
#include <string>
#include <type_traits>
#include <vector>

namespace s0save {

constexpr uint32_t kVersion = 3; // 3: only the columns that differ from the generated (#6244)

// One function for both directions, so saving and loading cannot drift apart: a site calls these on every state field,
// in a fixed order. After a failure (loading only) reads give zeros and empty lists, so loops over them end.
class Io {
public:
    explicit Io(std::vector<uint8_t>& out) : out(&out) {}
    Io(const uint8_t* data, size_t size) : in(data), left(size) {}
    bool saving() const { return out != nullptr; }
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
bool Save(const std::string& path, Site& site);    // written to a .tmp and renamed over; false: the old file stays
// Into a freshly built site. Ok: the site's totalUm and stateHash are those saved. Anything else: the site may hold
// part of the file, so build it again.
Result Load(const std::string& path, Site& fresh);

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
void AfterWorldSave(const std::string& worldSave); // SaveWorld calls it
void AfterWorldLoad();                             // LoadWorldSave calls it
void OnWorldUnload();                              // unloadWorld calls it

} // namespace s0save

#endif
