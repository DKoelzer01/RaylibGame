#ifndef STORAGESIM_H
#define STORAGESIM_H

// (#3815, step 5 of #1695) Storage drives and networks, modelled on tubesim: pure integer logic for the factory thread
// (deterministic: the same drives and inserts/removes give the same state on every machine). No floats, no save/protocol
// change, no Factory integration yet.
//
// GUESS values from docs/notes/plans/tubes-build-steps.md step 5: 64k items per MV drive, 1M per HV drive, 8 EU/t per
// drive, and no per-type limits (capacity counts total items, so drives of different tiers hold any mix of item types).
//
// Units: capacities and counts are items; EU draw is EU/t.

#include <map>
#include <vector>

// GUESS (step 5 of #1695): MV drives hold 64k items, HV drives 1M; every drive draws 8 EU/t.
constexpr int kStorageDriveCapacityMV = 65536;
constexpr int kStorageDriveCapacityHV = 1000000;
constexpr int kStorageDriveEuPerTick = 8;

enum class StorageTier { MV, HV };

int Storage_Capacity(StorageTier tier);

// contents: item id -> count, ascending by id (std::map order). capacity is pinned by Storage_MakeDrive.
struct StorageDrive {
    int capacity = 0;
    std::map<int, int> contents;
};

struct StorageNetwork {
    std::vector<StorageDrive> drives; // first-fit order
};

StorageDrive Storage_MakeDrive(StorageTier tier); // capacity pinned by tier, empty contents
void Storage_AddDrive(StorageNetwork& net, StorageTier tier);

int Storage_DriveTotal(const StorageDrive& drive); // total items across all types
int Storage_DriveFree(const StorageDrive& drive);  // capacity minus total

// First-fit in drive order, filling each drive to capacity. Returns inserted count; count <= 0 inserts 0.
int Storage_Insert(StorageNetwork& net, int item, int count);
// Takes from drives in order. Returns removed count; count <= 0 removes 0.
int Storage_Remove(StorageNetwork& net, int item, int count);
int Storage_Count(const StorageNetwork& net, int item); // aggregated over drives
std::map<int, int> Storage_Contents(const StorageNetwork& net); // aggregated, ascending by item id
int Storage_EuDraw(const StorageNetwork& net); // 8 EU/t per drive, empty or not

#endif
