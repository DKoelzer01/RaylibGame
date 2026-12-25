#ifndef FALLFOAM_H
#define FALLFOAM_H

// (#6014) Foam on S0's water, one value per column, for the surface shader: fed where a fall lands (each drop's (li, lj),
// by q x drop), carried by the column's velocity, gone in about 5 s. CPU only, no GL. A view, not simulation state:
// never read back into S0, not hashed.

#include "s0surface.h"

#include <cstdint>
#include <vector>

namespace fallfoam {

constexpr int kSide = s0surface::kMaxColumns; // the grid's side, as water.fs's s0Floor
constexpr int kStepTicks = 4;                 // the field moves on every 0.1 s of S0 time
constexpr float kFadeS = 3.0f;                // full foam is gone after this long (GUESS)
constexpr float kShown = 0.25f;               // foam from here up is meant to be seen
constexpr float kFeedMin = 0.4f;              // the weakest landing face's foam (GUESS)
constexpr float kTallM = 0.6f;            // (#6036 experiment) a fall from here up has a lip and a landing of its own (GUESS)
constexpr float kFreshS = 1.6f;           // (#6036 experiment) full landing foam is gone after this long (GUESS)
constexpr float kFullPower = 1.5f;            // q x drop (m^3/s per metre of lip) that gives full foam (GUESS)
constexpr float kBoreStepM = 1.0f;            // upstream surface step, m, that triggers a bore trail (GUESS)
constexpr float kBoreReachM = 2.0f;           // bore trail length, m (GUESS)

// Bore trail at (i, j): 0 .. 1. Drawing only; not read back into S0.
float BoreAt(const s0snap::Snapshot& s, int i, int j);

class Field {
public:
    Field(); // all the memory it will use

    // Takes the source's snapshot and tick. Columns are matched across a move of the box by src.originX, originY; another
    // frame (up, east, cellM) or an earlier tick (another filler's data) starts empty. True: upload bytes(), also the
    // first time after a Clear(). A source without a snapshot changes nothing.
    bool Update(const s0surface::Source& src);
    void Clear();

    // kSide x kSide, index j * kSide + i, 255 = full foam, 0 past the box.
    const uint8_t* bytes() const { return out.data(); }
    // (#6036 experiment) three bytes a column: at a tall fall's lip; its landing's short-lived foam; the share of bytes()
    // that came from such a landing (same fade).
    const uint8_t* fallBytes() const { return fall.data(); }
    // kSide x kSide, index j * kSide + i, 255 = full bore trail, 0 past the box.
    const uint8_t* boreBytes() const { return bore.data(); }
    float at(int i, int j) const { return cur[(size_t)j * kSide + i]; } // 0 .. 1, i and j under kSide

private:
    struct Rect {
        int x0 = 0, y0 = 0, x1 = 0, y1 = 0; // [x0, x1) x [y0, y1)
        bool empty() const { return x0 >= x1 || y0 >= y1; }
        void add(int i, int j);
    };
    void recomputeBore(const s0snap::Snapshot& s, int nx, int ny);
    uint64_t boreHashOf(const s0snap::Snapshot& s, int nx, int ny) const;
    void shift(int dx, int dy, int nx, int ny);
    void carry(const s0snap::Snapshot& s, int nx, int ny, float dt);
    bool feed(const s0snap::Snapshot& s, int nx, int ny);
    void set(int i, int j, float v); // cur, out and live

    std::vector<float> cur, next, power; // kSide * kSide; power: scratch, zero between calls
    std::vector<uint8_t> out, fall, bore;
    std::vector<float> fresh, tail, freshNext, tailNext;
    Rect live; // holds every column with foam
    bool started = false;
    bool cleared = false; // by Clear(), not yet told to the caller
    int originX = 0, originY = 0, boxNx = 0, boxNy = 0;
    float cellM = 1;
    Vector3 east{}, up{};
    int64_t tick = 0; // of the last step
    uint64_t boreHash = 0; // of the columns bore was last recomputed from
    bool boreValid = false;
};

} // namespace fallfoam

#endif
