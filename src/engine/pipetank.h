#ifndef PIPTANK_H
#define PIPTANK_H

#include <cstdint>
#include <vector>

// (#3682, user decision 2026-12-11, Factorio 2.0) One tank per pipe network: one fluid kind, an integer amount and a
// capacity in millilitres; pumps and buckets exchange whole millilitres in the same tick; only generated sources are
// infinite; mixed fluids are refused at build time. Pure integer logic for the factory thread (deterministic, like
// beltsim.h); nothing calls this yet. Units: ml (1 L = 1000 ml; 1 bucket = 1 m^3 = 1000 L, kBucketLitres in factory.cpp).
// Fluid kind = index into resources/data/fluids.txt (water = 0); kPipeTankEmpty = no fluid yet.

constexpr int kPipeTankEmpty = -1;             // fluid kind: tank holds no fluid
constexpr int64_t kPipeTankBucketMl = 1000000; // one bucket = 1 m^3 = 1000 L

struct PipeTank {
    int fluid = kPipeTankEmpty; // fluid kind index, or kPipeTankEmpty
    int64_t amount = 0;         // ml held (>= 0)
    int64_t capacity = 0;       // ml the network's pipes hold (>= 0)
};

struct PipeTankBucket {
    int fluid = kPipeTankEmpty;
    int64_t amount = 0;                   // ml held (>= 0)
    int64_t capacity = kPipeTankBucketMl; // ml the bucket holds: 1 m^3
};

struct PipeTankLedger { // ml moved by cause (#1885 pattern); source fills are not exchanges
    int64_t pumped = 0; // ml moved by PipeTank_Pump
    int64_t bucket = 0; // ml moved by PipeTank_Scoop and PipeTank_Pour
};

// True when the kinds can coexist: empty accepts anything, same kind is fine.
bool PipeTank_MixOk(int fluidA, int fluidB);

// Sums amount and capacity; an empty tank takes the other's kind. False, unchanged, on mixed kinds.
bool PipeTank_Join(PipeTank& a, const PipeTank& b);

// k parts by weights (each >= 0, sum > 0): floor shares, remainder (below k) one ml each to the lowest-index parts;
// capacity the same; out[i].fluid = t.fluid; amounts sum to t.amount exactly (zero drift). False on invalid weights.
bool PipeTank_Split(const PipeTank& t, const std::vector<int64_t>& weights, std::vector<PipeTank>& out);

// Same-tick pump exchange, clamped by from.amount and to's free capacity; an empty `to` takes from's kind; mixed kinds
// move nothing. ledger->pumped += moved; returns ml moved.
int64_t PipeTank_Pump(PipeTank& from, PipeTank& to, int64_t want, PipeTankLedger* ledger = nullptr);

// The only infinite source (#3682): fills `to` with up to want ml of kind `fluid`, clamped by free capacity; 0 when `to`
// holds a different non-empty kind. Not a ledger cause.
int64_t PipeTank_FillFromSource(PipeTank& to, int fluid, int64_t want);

// Same-tick bucket exchanges: Scoop moves up to want ml tank->bucket, Pour back; clamped like Pump; mixed kinds move
// nothing. ledger->bucket += moved; returns ml moved.
int64_t PipeTank_Scoop(PipeTank& tank, PipeTankBucket& bucket, int64_t want, PipeTankLedger* ledger = nullptr);
int64_t PipeTank_Pour(PipeTank& tank, PipeTankBucket& bucket, int64_t want, PipeTankLedger* ledger = nullptr);

#endif // PIPTANK_H
