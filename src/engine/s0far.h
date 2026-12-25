#ifndef S0FAR_H
#define S0FAR_H

// (#5854, board 10475) The level of a river outside the S0 window: generated + a correction, S0's level less the generated one
// where the river crosses the window's edge, fading to 0 over kFadeM. The one place it is computed: the far drawing (water.vs
// s0Lift), every question about far water (s0world::FarCorrection) and the window's own drawing while it eases in all read
// this. A picture and an answer, not water: never in the mass account or a save.
//
// Per region column it holds what is shown now (lift, m over the generated level). Outside the window it moves to the target at
// kRateMps at most, so a window move makes no step in time. Inside, a column that was not in the window is drawn at generated +
// lift until the lift has reached S0's level; from then on it is live: drawn as S0 has it.

#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <vector>

class JobSystem;

namespace s0far {

constexpr float kFadeM = 60.0f;   // the correction is gone this far from the crossing
constexpr float kRateMps = 0.18f; // a level's fastest change (the mark is 0.2 m/s)
constexpr float kStepS = 0.05f;   // it moves in steps of this
constexpr float kAimS = 0.25f;    // and its targets outside are worked out again this often, and when the window moves
constexpr float kLiveM = 0.01f;   // inside the window: this near S0's level is there
constexpr float kOtherM = 1.0f;   // this far off is no level offset (a new fall, a dug pit): live at once
constexpr int kTile = 16;         // columns a side
constexpr int kShoreM = 6;        // dry columns this near a river's water are eased with it inside the window
constexpr int kTex = 384;         // texels a side of the far drawing's texture: kMaxColumns + 2 * 64

// The generated river at a region column, m: its level over the region's floor, the most it may rise (to the bank), and its kind.
enum class Kind : uint8_t { None, Wet, Shore }; // Shore: dry, beside the water; level is the water's
struct Gen {
    float level = 0;
    float bank = 0;
    Kind kind = Kind::None;
};
// Thread safe, and owns all it reads: it runs on a worker. false from `near`: no river within the tile round (x, y).
struct Source {
    std::function<Gen(int x, int y)> at; // Wet or None
    std::function<bool(int x, int y)> near;
};

// The window as this step finds it: its columns covered (region columns [x0, x1) x [y0, y1)) and S0's surface over the floor
// there, NaN: dry.
struct Window {
    int x0 = 0, y0 = 0, x1 = 0, y1 = 0;
    std::function<float(int x, int y)> surf;
};

class Level {
public:
    Level(Source src, JobSystem* jobs); // jobs null: the generated river is read inside step
    // simS of sim time passed; (cx, cy): the player's column, half: half the window; w null: no window (the lift goes back to 0)
    void step(int cx, int cy, int half, const Window* w, double simS);
    float lift(int x, int y) const; // m over the generated level of a wet column; 0 elsewhere
    // Inside the window: the level over the floor at which column (x, y) is drawn where S0 has `surf`
    float drawn(int x, int y, float surf) const;
    bool ready(int cx, int cy, int half) const; // the generated river is read all round
    // kTex x kTex x 3 from region column (ox, oy): lift, generated level, 1 where there is river. false: nothing is lifted
    bool texels(int ox, int oy, std::vector<float>& out) const;
    uint64_t serial() const { return changes; } // another one: texels has other numbers
    // Tests and measures: |lift inside - lift outside| over the wet pairs across the window's edge, m
    // raw: |lift inside| of the same pairs, the step there would be without the correction
    std::vector<float> edgeSteps(std::vector<float>* raw = nullptr) const;

private:
    struct Col {
        Gen gen;
        float lift = 0, to = 0; // to: the last target outside the window
        bool live = false;
    };
    struct Tile {
        bool river = false;
        std::vector<Col> col; // kTile * kTile where river
    };
    struct Job;
    using Key = std::pair<int, int>; // (ty, tx)
    static Tile Read(const Source& src, int tx, int ty);
    const Col* find(int x, int y) const;
    void request(int x0, int y0, int x1, int y1);

    std::shared_ptr<const Source> src;
    JobSystem* jobs;
    std::shared_ptr<Job> job;
    std::map<Key, Tile> tiles;
    double owed = 0, aimed = kAimS;
    uint64_t changes = 0; // of all Levels: a new one repeats none
    int bx0 = 0, by0 = 0, bx1 = 0, by1 = 0; // the window's cover at the last step
};

} // namespace s0far

#endif
