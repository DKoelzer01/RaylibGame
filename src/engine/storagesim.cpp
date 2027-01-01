#include "storagesim.h"

int Storage_Capacity(StorageTier tier) {
    return tier == StorageTier::HV ? kStorageDriveCapacityHV : kStorageDriveCapacityMV;
}

StorageDrive Storage_MakeDrive(StorageTier tier) {
    StorageDrive drive;
    drive.capacity = Storage_Capacity(tier);
    return drive;
}

void Storage_AddDrive(StorageNetwork& net, StorageTier tier) {
    net.drives.push_back(Storage_MakeDrive(tier));
}

int Storage_DriveTotal(const StorageDrive& drive) {
    int total = 0;
    for (const auto& [item, count] : drive.contents) total += count;
    return total;
}

int Storage_DriveFree(const StorageDrive& drive) {
    return drive.capacity - Storage_DriveTotal(drive);
}

int Storage_Insert(StorageNetwork& net, int item, int count) {
    if (count <= 0) return 0;
    int inserted = 0;
    for (StorageDrive& drive : net.drives) {
        if (inserted >= count) break;
        const int room = Storage_DriveFree(drive);
        if (room <= 0) continue;
        const int take = (count - inserted < room) ? (count - inserted) : room;
        drive.contents[item] += take;
        inserted += take;
    }
    return inserted;
}

int Storage_Remove(StorageNetwork& net, int item, int count) {
    if (count <= 0) return 0;
    int removed = 0;
    for (StorageDrive& drive : net.drives) {
        if (removed >= count) break;
        const auto it = drive.contents.find(item);
        if (it == drive.contents.end() || it->second <= 0) continue;
        const int take = (count - removed < it->second) ? (count - removed) : it->second;
        it->second -= take;
        if (it->second == 0) drive.contents.erase(it);
        removed += take;
    }
    return removed;
}

int Storage_Count(const StorageNetwork& net, int item) {
    int total = 0;
    for (const StorageDrive& drive : net.drives) {
        const auto it = drive.contents.find(item);
        if (it != drive.contents.end()) total += it->second;
    }
    return total;
}

std::map<int, int> Storage_Contents(const StorageNetwork& net) {
    std::map<int, int> all; // std::map keeps keys ascending by item id
    for (const StorageDrive& drive : net.drives)
        for (const auto& [item, count] : drive.contents) all[item] += count;
    return all;
}

int Storage_EuDraw(const StorageNetwork& net) {
    return kStorageDriveEuPerTick * (int)net.drives.size();
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include "unit_helpers.h"

TEST(StorageSim, CapacitiesPinned) {
    EXPECT_EQ(kStorageDriveCapacityMV, 65536);
    EXPECT_EQ(kStorageDriveCapacityHV, 1000000);
    EXPECT_EQ(kStorageDriveEuPerTick, 8);
    EXPECT_EQ(Storage_Capacity(StorageTier::MV), 65536);
    EXPECT_EQ(Storage_Capacity(StorageTier::HV), 1000000);
    const StorageDrive mv = Storage_MakeDrive(StorageTier::MV);
    EXPECT_EQ(mv.capacity, 65536);
    EXPECT_TRUE(mv.contents.empty());
    const StorageDrive hv = Storage_MakeDrive(StorageTier::HV);
    EXPECT_EQ(hv.capacity, 1000000);
    EXPECT_TRUE(hv.contents.empty());
}

TEST(StorageSim, InsertRemoveClamps) {
    StorageNetwork net;
    Storage_AddDrive(net, StorageTier::MV);
    EXPECT_EQ(Storage_Insert(net, 1, 70000), 65536); // past capacity clamps
    EXPECT_EQ(Storage_DriveTotal(net.drives[0]), 65536);
    EXPECT_EQ(Storage_DriveFree(net.drives[0]), 0);
    EXPECT_EQ(Storage_Insert(net, 1, 1), 0);
    EXPECT_EQ(Storage_Remove(net, 1, 70000), 65536); // past stock clamps
    EXPECT_EQ(Storage_Count(net, 1), 0);
    EXPECT_EQ(Storage_DriveTotal(net.drives[0]), 0);
    EXPECT_EQ(Storage_DriveFree(net.drives[0]), 65536);
    EXPECT_EQ(Storage_Insert(net, 1, 0), 0);
    EXPECT_EQ(Storage_Insert(net, 1, -5), 0);
    EXPECT_EQ(Storage_Remove(net, 1, 0), 0);
    EXPECT_EQ(Storage_Remove(net, 1, -5), 0);
    EXPECT_EQ(Storage_Count(net, 1), 0);
    EXPECT_EQ(Storage_Insert(net, 2, 100), 100);
    EXPECT_EQ(Storage_DriveTotal(net.drives[0]), 100);
    EXPECT_EQ(Storage_DriveFree(net.drives[0]), 65536 - 100);
    EXPECT_EQ(Storage_Remove(net, 2, 40), 40);
    EXPECT_EQ(Storage_DriveTotal(net.drives[0]), 60);
    EXPECT_EQ(Storage_DriveFree(net.drives[0]), 65536 - 60);
}

TEST(StorageSim, NoTypeLimitsMultipleTypes) {
    StorageNetwork net;
    Storage_AddDrive(net, StorageTier::MV);
    EXPECT_EQ(Storage_Insert(net, 1, 20000), 20000);
    EXPECT_EQ(Storage_Insert(net, 2, 20000), 20000);
    EXPECT_EQ(Storage_Insert(net, 3, 25536), 25536);
    EXPECT_EQ(Storage_DriveTotal(net.drives[0]), 65536);
    EXPECT_EQ(Storage_DriveFree(net.drives[0]), 0);
    EXPECT_EQ(Storage_Insert(net, 4, 1), 0); // 4th type past full inserts 0
    EXPECT_EQ(Storage_Count(net, 1), 20000);
    EXPECT_EQ(Storage_Count(net, 2), 20000);
    EXPECT_EQ(Storage_Count(net, 3), 25536);
    EXPECT_EQ(Storage_Count(net, 4), 0);
}

TEST(StorageSim, NetworkFirstFitAndEuDraw) {
    StorageNetwork net;
    EXPECT_EQ(Storage_EuDraw(net), 0);
    Storage_AddDrive(net, StorageTier::MV);
    EXPECT_EQ(Storage_EuDraw(net), 8);
    Storage_AddDrive(net, StorageTier::MV);
    EXPECT_EQ(Storage_EuDraw(net), 16);
    EXPECT_EQ(Storage_Insert(net, 7, 65536 + 10), 65536 + 10);
    EXPECT_EQ(Storage_DriveTotal(net.drives[0]), 65536); // first drive filled before second
    EXPECT_EQ(Storage_DriveTotal(net.drives[1]), 10);
    Storage_AddDrive(net, StorageTier::MV); // empty drive still draws
    EXPECT_EQ(Storage_EuDraw(net), 24);
    EXPECT_EQ(Storage_DriveTotal(net.drives[2]), 0);
}

TEST(StorageSim, ContentsAggregatedSorted) {
    StorageNetwork net;
    Storage_AddDrive(net, StorageTier::MV);
    Storage_AddDrive(net, StorageTier::MV);
    Storage_Insert(net, 3, 10);
    Storage_Insert(net, 1, 5);
    Storage_Insert(net, 2, 65536 - 15 + 3); // spills into second drive
    EXPECT_EQ(Storage_Count(net, 2), 65536 - 15 + 3);
    const std::map<int, int> contents = Storage_Contents(net);
    EXPECT_EQ(contents.size(), 3u);
    EXPECT_EQ(contents.at(1), 5);
    EXPECT_EQ(contents.at(2), 65536 - 15 + 3);
    EXPECT_EQ(contents.at(3), 10);
    int prev = -1;
    for (const auto& [item, count] : contents) {
        EXPECT_GT(item, prev); // keys ascending
        EXPECT_GT(count, 0);
        prev = item;
    }
    // Remove takes in drive order: first drive's stock goes first.
    const int firstDrive2 = net.drives[0].contents.at(2);
    EXPECT_EQ(Storage_Remove(net, 2, firstDrive2), firstDrive2);
    EXPECT_EQ(net.drives[0].contents.count(2), 0u);
    EXPECT_EQ(net.drives[1].contents.at(2), 3);
    EXPECT_EQ(Storage_Remove(net, 2, 3), 3);
    EXPECT_EQ(Storage_Count(net, 2), 0);
}
#endif
