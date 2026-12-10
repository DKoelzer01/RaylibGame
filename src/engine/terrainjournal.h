#ifndef TERRAINJOURNAL_H
#define TERRAINJOURNAL_H

// Terrain-edit log (#3343, step 1): a numbered record of every resolved terrain edit on one body, which readers follow by
// cursor at their own pace. Step 1 only RECORDS: no consumer reads it yet, nothing is saved or sent.
//
// A record is one ApplyTerrainEdits / PublishTerrainFold / Region_Install call: its revision, cause, stroke count, the
// body-local box it reached and the delta chunks it touched. The log is a fixed ring (kCapacity records, the oldest is
// overwritten) with no reader registry, so a slow or dead reader never holds memory; a reader older than the ring is told
// how much it lost and resumes at the oldest record (it then rebuilds from the body's current snapshot, which is always
// right). Main thread only, like Planetoid::nodes: the worker fold never touches it.

#include "terraindeltas.h"
#include <raylib.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <unordered_set>
#include <vector>

// APPEND ONLY: a later step may put the number on the wire.
enum class EditCause : uint8_t {
    Unknown = 0, Player, Farming, Structure, Crater, Trap, Ambience, Conjure, Fluid, Remote, RegionInstall, Test
};
constexpr EditCause kLastEditCause = EditCause::Test; // move to the new last value when appending (a unit test checks the names)
const char* EditCauseName(EditCause c);

struct EditRecord {
    static constexpr size_t kMaxKeys = 64;
    uint64_t revision = 0;      // 1, 2, 3 ... per body per run; assigned by append
    EditCause cause = EditCause::Unknown;
    uint32_t strokes = 0;       // TerrainEdit count in the batch (0 for a region install)
    uint64_t bodyId = 0;        // Planetoid::id
    Vector3 lo{ 0, 0, 0 }, hi{ 0, 0, 0 }; // body-local box: union of (centre -/+ radius); the region box for an install
    double worldTime = 0.0;     // WorldTime() at append (s)
    bool chunksTruncated = false; // the touched list was cut at kMaxKeys
    std::vector<TerrainDeltas::Key> chunks; // touched delta chunks, sorted, at most kMaxKeys (the lowest keys when cut)

    // Sort the keys (the set's order is not deterministic) and keep at most kMaxKeys.
    void setChunks(const std::unordered_set<TerrainDeltas::Key>& keys) {
        chunks.assign(keys.begin(), keys.end());
        std::sort(chunks.begin(), chunks.end());
        chunksTruncated = chunks.size() > kMaxKeys;
        if (chunksTruncated) chunks.resize(kMaxKeys);
    }
};

struct EditCursor { uint64_t next = 1; };            // the next revision to read; a plain value the reader owns
// delivered: records passed to visit. lost: nonzero when the reader fell behind the ring (revisions overwritten before
// it read them) or its cursor was ahead of the log (the body restarted at revision 0): treat everything as changed once.
struct EditRead { size_t delivered = 0; uint64_t lost = 0; };

class TerrainEditLog {
public:
    static constexpr size_t kCapacity = 1024;        // GUESS: ~19 min of one stroke a second
    uint64_t revision() const { return rev; }        // last revision written; 0 = none
    size_t held() const { return (size_t)std::min<uint64_t>(rev, kCapacity); }
    uint64_t oldest() const { return rev - held() + 1; } // oldest revision still held (1 when empty)
    EditCursor head() const { return { rev + 1 }; }  // "from now on"
    EditCursor tail() const { return { oldest() }; } // "everything still kept"
    bool pending(const EditCursor& c) const { return c.next <= rev; }

    // Assigns the next revision (also written into r) and returns it; overwrites the oldest record when full.
    uint64_t append(EditRecord r) {
        r.revision = ++rev;
        if (ring.size() < kCapacity) ring.push_back(std::move(r));
        else ring[(size_t)((rev - 1) % kCapacity)] = std::move(r);
        return rev;
    }

    // Calls visit(const EditRecord&) in revision order from the cursor; stops after maxRecords or when visit returns
    // false (the cursor then sits on the first record not delivered, so none is skipped or repeated).
    template <class F> EditRead read(EditCursor& c, F&& visit, size_t maxRecords = SIZE_MAX) const {
        EditRead out;
        if (c.next > rev + 1) { out.lost = 1; c.next = rev + 1; }                 // ahead of the log: resync
        else if (c.next < oldest()) { out.lost = oldest() - c.next; c.next = oldest(); }
        while (c.next <= rev && out.delivered < maxRecords) {
            const EditRecord& r = ring[(size_t)((c.next - 1) % kCapacity)];
            ++c.next;
            ++out.delivered;
            if (!visit(r)) break;
        }
        return out;
    }

private:
    std::vector<EditRecord> ring; // record n lives in slot (n - 1) % kCapacity
    uint64_t rev = 0;
};

#endif
