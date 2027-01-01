// (#6504 step 2b) DIAG, throwaway, never merged: cure C's prototype solve inside the game window's Cells::substep, when
// RAYLIBGAME_6504_C=1. The box's side and bottom ports are cells at a fixed head: the 2D surface before the substep.
#ifndef SWE3D_CGATE_H
#define SWE3D_CGATE_H

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace swe {

class Cells;
struct StateOut;
struct StateIn;

struct CGate {
    static void substep(Cells& c, int64_t dtUs);
    // (#6504 halving) one box substep of length dtUs. level -1: no halving; 0..6: the piece is 1/2^level of the window's substep
    enum { kDone, kRetry, kGivenUp, kOther };
    static int attempt(Cells& c, int64_t dtUs, int level);
    // (14092 p.5) with C on: what the next substep reads of the solver's own, after Cells' state
    static void capture(const Cells& c, StateOut& w);
    static bool restore(Cells& c, StateIn& r);
    static void adopt(Cells& c, const Cells& o, int di, int dj); // a window rebuild: the face speeds and pieces come along
    static void spans(const Cells& c, std::vector<std::pair<const void*, size_t>>& out); // (#6504 time) the shadow compare
};
bool CGateOn();
#ifndef CGATE_ORIG_TU // swe3d_cgate_orig.cpp renames CGate to CGateOrig, which gives it these
// (#6504) DIAG: RAYLIBGAME_6504_SHADOW=1 steps a copy of the box with the code from before the used-cells change and compares
struct CGateOrig {
    static void substep(Cells& c, int64_t dtUs);
    static void capture(const Cells& c, StateOut& w);
    static bool restore(Cells& c, StateIn& r);
    static void adopt(Cells& c, const Cells& o, int di, int dj);
    static void spans(const Cells& c, std::vector<std::pair<const void*, size_t>>& out);
};
struct CGateShadow { static void substep(Cells& c, int64_t dtUs); };
bool CGateShadowOn();
#endif
struct CGateTotals { std::atomic<int64_t> rejectedUs{ 0 }; // (#6504 c2, diag) box time the rejected substeps did not advance the water
    std::atomic<int64_t> substeps{ 0 }, sweeps{ 0 }, fullChanges{ 0 }, unconverged{ 0 }, overMostUm{ 0 };
    std::atomic<int64_t> openMost{ 0 }, openPpm{ 0 }, films{ 0 }, filmUm{ 0 }, filmSubs{ 0 }, filmDtSubs{ 0 }, filmMmS{ 0 }; std::atomic<int64_t> rejected{ 0 }, mostInRow{ 0 }; // (#6504) box substeps the guard rejected; the longest run of them in one box
    int64_t atTick = -1; int atX = 0, atY = 0; // the window tick and box being stepped, for the guard's log line (-1: no window)
    // (#6504 halving, diag) attempts retried, given up at 1/64, box time asked of substep(), accepted pieces per level
    std::atomic<int64_t> retried{ 0 }, givenUp{ 0 }, askedUs{ 0 }, level[7]{};
    // accepted box substeps in which the donor limit cut a pressure cell (P: one with Y > 0), and the largest cut, um
    std::atomic<int64_t> accepted{ 0 }, cutSubs{ 0 }, cutSubsP{ 0 }, cutMostUm{ 0 }, cutMostPUm{ 0 };
    int half = 0;   // (#6504 c-look, diag) every box substep of the coarse solver starts at half length
    int force = 0; }; // test hook: 1 the solve counts as unconverged, 2 the mass check fails after the whole substep // largest open decisions, hanging films
extern CGateTotals gCGate; // since the process started, over every box
// One line per window tick. raise: the most the 30 m cap has lifted a column's floor; counted: water held off the solver.
void CGatePrintTick(int64_t tick, int64_t raiseMostUm, int raisedCols, int64_t countedUm, int64_t countedMostUm);

} // namespace swe

#endif
