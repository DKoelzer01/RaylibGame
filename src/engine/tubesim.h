#ifndef TUBESIM_H
#define TUBESIM_H

// (#1695) Tube item transport, modelled on beltsim: items riding a tube run, spaced along it, moving at the tube's speed and
// backing up when the end is blocked. Pure integer logic for the factory thread (deterministic: the same lines, inserts and
// sink answers give the same state on every machine, which the MP sync's per-tube checksums rely on).
//
// Units: positions along a tube are in 1/64-cell units (kBeltSub = 8 per conduit slot), measured from the run's first point.
//
// (#1695) Items are gap-encoded like BeltItem: each stores its distance to the packet ahead (the front packet: to the end),
// not its position. Taking the front and loading the back are O(1) (a deque); positions are derived when needed.

#include "conduit.h"

#include <cstdint>
#include <deque>
#include <functional>
#include <vector>

constexpr int64_t kTubeGap = 16;   // mirrors kBeltGap
constexpr int kTubeRechooseTicks = 20; // (#5789) a second blocked at a junction, then another way is looked for

struct TubePacket { int item = 0; int64_t gap = 0; int dest = -1; };
enum class TubeEnd { None, Sink, Out };
struct TubeOut { int line = -1; int sink = -1; int64_t pos = 0; };
struct TubeLine {
    int id = 0;
    int length = 0;               // 1/64 cell: Conduit_Length(run) * kBeltSub
    int speed = 0;                // 1/64 cell per tick
    std::deque<TubePacket> packets; // front first
    int64_t tailPos = 0;          // the last packet's position; meaningless when empty
    bool packed = false;          // reserved, unused in this part
    TubeEnd end = TubeEnd::None;
    int sink = -1;                // TubeEnd::Sink: the machine's item_in port id
    std::vector<TubeOut> outs;    // TubeEnd::Out: fixed-order candidate outputs
    std::vector<int> filter;      // empty = any item; else only the listed item ids
    int rr = 0;                   // round-robin cursor for tied routing choices
    int wait = 0;                 // (#5789) ticks the front packet has been held at this junction, 0 = not held; saved
    bool asleep = false;
};
typedef std::function<bool(int sink, int item)> TubeSinkFn;

bool Tube_FilterAccepts(const std::vector<int>& filter, int item);
int Tube_ChooseOut(std::vector<TubeLine>& lines, int from, int item, int dest);
int Tube_ChooseDest(std::vector<TubeLine>& lines, int from, int item, int& srcRR,
                    const std::function<bool(int dest, int item)>& canAccept, bool skipFull = true);
bool Tube_Reaches(const std::vector<TubeLine>& lines, int from, int item, int dest); // a way from `from` to that sink
// (#1695) The new destination of a packet on `from` whose old one the layout or a filter took away: the nearest sink that
// takes it; else the old one, or any, filters aside. -1: no sink can be reached.
int Tube_Redirect(std::vector<TubeLine>& lines, int from, int item, int dest);
uint32_t Tube_Checksum(const TubeLine& line);
uint32_t Tube_PlotChecksum(const std::vector<TubeLine>& lines);
TubeLine Tube_MakeLine(const ConduitRun& run, int speed);
bool Tube_TryInsert(TubeLine& line, const TubePacket& p, int64_t pos = 0);
bool Tube_HasRoom(const TubeLine& line, int64_t pos);
void Tube_Wake(TubeLine& line);
// canAccept: whether a destination would take the item now, asked when a held packet chooses again (empty = all would)
void Tube_Step(std::vector<TubeLine>& lines, const TubeSinkFn& sink, const TubeSinkFn& canAccept = TubeSinkFn());

#endif
