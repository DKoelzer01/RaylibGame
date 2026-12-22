#ifndef UNIFORMCACHE_H
#define UNIFORMCACHE_H

#include <raylib.h>

// (#4854) Uniform locations for code that runs once per drawn item (glass sections, translucent ground, lit parts):
// looked up once per program per frame instead of once per item. Scene::drawScene starts each frame, and everything is
// fetched again then, so a hot reload or a program id GL hands out again cannot leave a stale location behind.
inline unsigned long long gUniformFrame = 1; // main thread only, as all GL here

template <int N> class UniformLocs {
public:
    // The locations of `names` in program `prog`, in their order; lookup(name) is called on a miss.
    template <class Lookup> const int* get(unsigned int prog, const char* const (&names)[N], Lookup lookup) {
        for (const Entry& e : entries)
            if (e.prog == prog && e.frame == gUniformFrame) return e.loc;
        Entry& e = entries[next++ % kEntries];
        e.prog = prog;
        e.frame = gUniformFrame;
        for (int i = 0; i < N; ++i) e.loc[i] = lookup(names[i]);
        return e.loc;
    }
    const int* get(const Shader& s, const char* const (&names)[N]) {
        return get(s.id, names, [&](const char* n) { return GetShaderLocation(s, n); });
    }

private:
    static constexpr int kEntries = 8; // programs one call site sees in a frame
    struct Entry { unsigned int prog = 0; unsigned long long frame = 0; int loc[N] = {}; };
    Entry entries[kEntries];
    unsigned int next = 0;
};

#endif
