#include "structplan.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace {

// Same pair as the other structplan files: a hash to seed the stream and one uniform draw from it.
uint32_t Hash(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdull; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ull; x ^= x >> 33;
    return (uint32_t)x;
}
float Unit(uint32_t& s) { s = Hash(s + 0x9e3779b97f4a7c15ull); return (s >> 8) * (1.0f / 16777216.0f); }

int AreaGuess(char c) { return c == 'S' ? 9 : (c == 'L' ? 40 : 20); } // bu^2; 'M' and anything else 20

// Plan room index by id, or -1 when the id is unknown (links may name "outside").
int SpRoomIdx(const StructPlan& p, const std::string& id) {
    for (int i = 0; i < (int)p.rooms.size(); ++i)
        if (p.rooms[i].id == id) return i;
    return -1;
}

bool SpCellIn(const SpRect& r, int x, int y) {
    return x >= r.x && x < r.x + r.w && y >= r.y && y < r.y + r.h;
}

// Shared wall segment of two rects, in bu: orient 0 = vertical wall (x shared, y range), 1 = horizontal wall
// (y shared, x range); orient -1 = no shared wall.
struct SpSeg { int orient = -1, lo = 0, hi = 0; };
SpSeg SpShared(const SpRect& a, const SpRect& b) {
    if (a.x + a.w == b.x || b.x + b.w == a.x) { // vertical wall: y overlap [max(a.y,b.y), min(a.y+a.h, b.y+b.h))
        const int lo = std::max(a.y, b.y);
        const int hi = std::min(a.y + a.h, b.y + b.h);
        if (hi > lo) return { 0, lo, hi };
    }
    if (a.y + a.h == b.y || b.y + b.h == a.y) { // horizontal wall: x overlap likewise
        const int lo = std::max(a.x, b.x);
        const int hi = std::min(a.x + a.w, b.x + b.w);
        if (hi > lo) return { 1, lo, hi };
    }
    return { -1, 0, 0 };
}

} // namespace

// Plan v2 massing: one volume per form, sized from the largest storey's room areas. Integer maths so the same
// (plan, seed) always gives the same footprint; w,h are the bounding box of the volumes.
SpMass StructPlan_Mass(const StructPlan& p, unsigned seed) {
    SpMass m;
    if (p.rooms.empty()) { m.form = "rectangle"; return m; }

    // Largest storey drives the footprint: rooms on other floors stack on top of it.
    std::vector<int> areaByFloor(p.storeys, 0);
    int maxA = 0;
    for (const SpRoom& r : p.rooms) {
        if (r.floor >= 0 && r.floor < p.storeys) {
            areaByFloor[r.floor] += AreaGuess(r.sizeClass);
            maxA = std::max(maxA, areaByFloor[r.floor]);
        }
    }
    const float A = (float)maxA * 1.15f; // bu^2, a little circulation over the rooms themselves

    // Aspect from the seed, then the longer side from that area.
    uint32_t rng = Hash(seed);
    const float aspect = 1.2f + 0.4f * Unit(rng);
    int Lx0 = (int)std::lround(std::sqrt(A * aspect));

    // The kind's size class bounds the footprint side; unknown kind or size falls back to a small building.
    const StructKind* k = StructKind_Get(p.building);
    const SpSizeClass* e = nullptr;
    if (k) {
        for (const SpSizeClass& sc : k->sizes) if (sc.name == p.size) { e = &sc; break; }
    }
    int minI = 6, maxI = 10;
    if (e) {
        minI = (int)e->minSide; maxI = (int)e->maxSide;
        if (minI > maxI) std::swap(minI, maxI);
    }
    // Clamp, then recompute the other side from the area: scaling the first side loses area.
    const int Lx = std::min(std::max(Lx0, minI), maxI);
    int Ly = (int)std::lround(A / (float)Lx);
    if (Ly > Lx) Ly = Lx;
    if (Ly < 4) Ly = 4;

    // An L needs a main block and a wing at least 4 bu wide each, otherwise it stays a rectangle.
    if (p.form == "l_shape") {
        const int lyMain = (int)std::ceil(0.65f * (float)Ly);
        const int wingDepth = Ly - lyMain;
        const int wingW = (int)std::ceil(0.45f * (float)Lx);
        if (lyMain >= 4 && wingDepth >= 4 && wingW >= 4) {
            m.volumes = std::vector<SpRect>{ SpRect{ 0, 0, Lx, lyMain } };
            m.volumes.push_back(SpRect{ 0, lyMain, wingW, wingDepth });
            m.form = "l_shape";
        } else {
            m.volumes = std::vector<SpRect>{ SpRect{ 0, 0, Lx, Ly } };
            m.form = "rectangle";
        }
    } else {
        m.volumes = std::vector<SpRect>{ SpRect{ 0, 0, Lx, Ly } };
        m.form = "rectangle";
    }
    m.w = Lx; m.h = Ly;
    return m;
}

SpLayout StructPlan_LayoutV2(const StructPlan& p, const SpMass& m, unsigned /*seed*/) {
    SpLayout L;
    if (p.rooms.empty() || m.volumes.empty()) {
        L.rooms.assign(p.rooms.size(), SpRect{});
        return L;
    }
    L.rooms.assign(p.rooms.size(), SpRect{}); // filled per floor below, in StructPlan::rooms order

    // Each floor gets one copy of the whole massing footprint; rooms are packed by guessed area.
    std::vector<int> floorValues;
    for (const SpRoom& r : p.rooms) {
        if (std::find(floorValues.begin(), floorValues.end(), r.floor) == floorValues.end())
            floorValues.push_back(r.floor);
    }
    std::sort(floorValues.begin(), floorValues.end());

    for (int floor : floorValues) {
        std::vector<int> roomsF;
        for (int i = 0; i < (int)p.rooms.size(); ++i)
            if (p.rooms[i].floor == floor) roomsF.push_back(i);
        std::stable_sort(roomsF.begin(), roomsF.end(), [&](int a, int b) {
            return AreaGuess(p.rooms[a].sizeClass) > AreaGuess(p.rooms[b].sizeClass);
        });

        const size_t nV = m.volumes.size();
        std::vector<int> remaining(nV);
        for (size_t v = 0; v < nV; ++v)
            remaining[v] = m.volumes[v].w * m.volumes[v].h;
        std::vector<std::vector<int>> assigned(nV);
        for (int room : roomsF) {
            int best = 0;
            for (size_t v = 1; v < nV; ++v)
                if (remaining[v] > remaining[best]) best = (int)v;
            assigned[best].push_back(room);
            remaining[best] -= AreaGuess(p.rooms[room].sizeClass);
        }

        // Keep every volume occupied when a larger volume can spare its smallest room.
        for (;;) {
            int empty = -1;
            for (size_t v = 0; v < nV; ++v) {
                if (assigned[v].empty()) { empty = (int)v; break; }
            }
            if (empty < 0) break;
            int donor = -1;
            for (size_t v = 0; v < nV; ++v) {
                if (assigned[v].size() >= 2 && (donor < 0 || assigned[v].size() > assigned[donor].size()))
                    donor = (int)v;
            }
            if (donor < 0) break;
            assigned[empty].push_back(assigned[donor].back());
            assigned[donor].pop_back();
        }

        std::function<void(const SpRect&, const std::vector<int>&)> bsp =
            [&](const SpRect& rect, const std::vector<int>& list) {
                if (list.empty()) return;
                if (list.size() == 1) {
                    L.rooms[list[0]] = rect;
                    return;
                }
                const size_t nA = (list.size() + 1) / 2;
                int sumA = 0, sumB = 0;
                for (size_t i = 0; i < nA; ++i) sumA += AreaGuess(p.rooms[list[i]].sizeClass);
                for (size_t i = nA; i < list.size(); ++i) sumB += AreaGuess(p.rooms[list[i]].sizeClass);

                const bool cutX = rect.w >= rect.h;
                const int side = cutX ? rect.w : rect.h;
                int cut;
                if (side >= 4) {
                    cut = (int)std::lround((float)side * (float)sumA / (float)(sumA + sumB));
                    if (cut < 2) cut = 2;
                    if (cut > side - 2) cut = side - 2;
                } else {
                    cut = side / 2; // defensive: volume sides are at least 4 bu and room guesses at least 9 bu^2
                }

                if (cutX) {
                    bsp(SpRect{ rect.x, rect.y, cut, rect.h },
                        std::vector<int>(list.begin(), list.begin() + (long)nA));
                    bsp(SpRect{ rect.x + cut, rect.y, rect.w - cut, rect.h },
                        std::vector<int>(list.begin() + (long)nA, list.end()));
                } else {
                    bsp(SpRect{ rect.x, rect.y, rect.w, cut },
                        std::vector<int>(list.begin(), list.begin() + (long)nA));
                    bsp(SpRect{ rect.x, rect.y + cut, rect.w, rect.h - cut },
                        std::vector<int>(list.begin() + (long)nA, list.end()));
                }
            };

        for (size_t v = 0; v < nV; ++v)
            if (!assigned[v].empty()) bsp(m.volumes[v], assigned[v]);
    }

    return L;
}

// Doors (#3244 E6): one gap cell per shared wall, one exterior door per "outside" link, then repairs that
// connect rooms left unreachable. Doors are appended to `doors`; repairs are returned.
int StructPlan_DoorsV2(const StructPlan& p, const SpLayout& L, std::vector<SpDoor>& doors, std::vector<SpIssue>& issues) {
    // 1. Per link: an exterior door for each "outside" end; a wall door on room b's side for each other pair.
    std::vector<int> extRoom; // exterior-door room index per link, -1 when the link gets no exterior door
    for (const SpLink& lnk : p.links) {
        extRoom.push_back(-1);
        if (lnk.type == SpLinkType::Ladder) continue;
        int r = -1;
        if (lnk.a == "outside") r = SpRoomIdx(p, lnk.b);
        else if (lnk.b == "outside") r = SpRoomIdx(p, lnk.a);
        if (r >= 0) { extRoom.back() = r; continue; }
        const int ai = SpRoomIdx(p, lnk.a), bi = SpRoomIdx(p, lnk.b);
        if (ai < 0 || bi < 0 || p.rooms[ai].floor != p.rooms[bi].floor) continue;
        const SpSeg seg = SpShared(L.rooms[ai], L.rooms[bi]);
        if (seg.orient < 0 || seg.hi - seg.lo < 2) continue;
        const int mid = seg.lo + (seg.hi - seg.lo) / 2;
        // Room bi's facing edge cell at the segment middle: the edge shared with ai.
        int x = 0, y = 0;
        if (seg.orient == 0) { // vertical wall
            y = mid;
            x = (L.rooms[ai].x < L.rooms[bi].x) ? L.rooms[bi].x : L.rooms[bi].x + L.rooms[bi].w - 1;
        } else { // horizontal wall
            x = mid;
            y = (L.rooms[ai].y < L.rooms[bi].y) ? L.rooms[bi].y : L.rooms[bi].y + L.rooms[bi].h - 1;
        }
        doors.push_back(SpDoor{ bi, x, y });
    }

    // 2. Reachability: rooms of an outside link are reachable; edges are same-floor Door/Open/Gate links with a
    // shared wall of at least 2 bu (both ways) and Ladder links between two rooms (both ways, any floors).
    const size_t nR = p.rooms.size();
    std::vector<std::vector<int>> adj(nR);
    for (size_t li = 0; li < p.links.size(); ++li) {
        const SpLink& lnk = p.links[li];
        if (lnk.a == "outside" || lnk.b == "outside") continue;
        const int ai = SpRoomIdx(p, lnk.a), bi = SpRoomIdx(p, lnk.b);
        if (ai < 0 || bi < 0) continue;
        if (lnk.type == SpLinkType::Ladder) {
            adj[ai].push_back(bi);
            adj[bi].push_back(ai);
            continue;
        }
        if (p.rooms[ai].floor != p.rooms[bi].floor) continue;
        const SpSeg seg = SpShared(L.rooms[ai], L.rooms[bi]);
        if (seg.orient < 0 || seg.hi - seg.lo < 2) continue;
        adj[ai].push_back(bi);
        adj[bi].push_back(ai);
    }
    std::vector<bool> reachable(nR, false);
    std::vector<int> queue;
    for (size_t li = 0; li < p.links.size(); ++li) {
        const SpLink& lnk = p.links[li];
        int r = -1;
        if (lnk.a == "outside") r = SpRoomIdx(p, lnk.b);
        else if (lnk.b == "outside") r = SpRoomIdx(p, lnk.a);
        if (r >= 0 && !reachable[r]) { reachable[r] = true; queue.push_back(r); }
    }
    for (size_t head = 0; head < queue.size(); ++head)
        for (int nb : adj[queue[head]])
            if (!reachable[nb]) { reachable[nb] = true; queue.push_back(nb); }

    // 3. Exterior door (room r, R = L.rooms[r], f = p.rooms[r].floor): the first side (bottom, right, top, left)
    // with at least one contiguous exterior cell (its outward neighbour lies in no other room rect of floor f).
    auto exteriorDoor = [&](int r) {
        const SpRect& R = L.rooms[r];
        const int f = p.rooms[r].floor;
        for (int side = 0; side < 4; ++side) {
            std::vector<int> cells; // boundary cell coords along the side, in side order
            const int span = (side == 0 || side == 2) ? R.w : R.h;
            for (int t = 0; t < span; ++t) {
                int bx = 0, by = 0, nx = 0, ny = 0;
                if (side == 0) { bx = R.x + t; by = R.y; nx = bx; ny = by - 1; }
                else if (side == 1) { bx = R.x + R.w - 1; by = R.y + t; nx = bx + 1; ny = by; }
                else if (side == 2) { bx = R.x + R.w - 1 - t; by = R.y + R.h - 1; nx = bx; ny = by + 1; }
                else { bx = R.x; by = R.y + R.h - 1 - t; nx = bx - 1; ny = by; }
                bool inRoom = false;
                for (size_t j = 0; j < nR; ++j)
                    if ((int)j != r && p.rooms[j].floor == f && SpCellIn(L.rooms[j], nx, ny)) { inRoom = true; break; }
                if (!inRoom) cells.push_back(side == 0 || side == 2 ? bx : by);
            }
            if (cells.empty()) continue;
            const int mid = (cells.front() + cells.back()) / 2;
            int x = 0, y = 0;
            if (side == 0) { x = mid; y = R.y; }
            else if (side == 1) { x = R.x + R.w - 1; y = mid; }
            else if (side == 2) { x = mid; y = R.y + R.h - 1; }
            else { x = R.x; y = mid; }
            doors.push_back(SpDoor{ r, x, y });
            return;
        }
    };
    for (int r : extRoom)
        if (r >= 0) exteriorDoor(r);

    // 4. Repairs: repeat passes until a pass adds no repair, because a repair can make a neighbour reachable.
    int repairs = 0;
    bool progress = true;
    while (progress) {
        progress = false;
        for (int i = 0; i < (int)nR; ++i) {
            if (reachable[i]) continue;
            int best = -1, bestLen = 0;
            for (int j = 0; j < (int)nR; ++j) {
                if (j == i || p.rooms[j].floor != p.rooms[i].floor || !reachable[j]) continue;
                const SpSeg seg = SpShared(L.rooms[i], L.rooms[j]);
                const int len = seg.orient < 0 ? 0 : seg.hi - seg.lo;
                if (len >= 2 && len > bestLen) { best = j; bestLen = len; }
            }
            if (best < 0) continue;
            const SpSeg seg = SpShared(L.rooms[i], L.rooms[best]);
            const int mid = seg.lo + (seg.hi - seg.lo) / 2;
            // Room i's facing edge cell at the segment middle, roles swapped from step 1.
            int x = 0, y = 0;
            if (seg.orient == 0) { // vertical wall
                y = mid;
                x = (L.rooms[best].x < L.rooms[i].x) ? L.rooms[i].x : L.rooms[i].x + L.rooms[i].w - 1;
            } else { // horizontal wall
                x = mid;
                y = (L.rooms[best].y < L.rooms[i].y) ? L.rooms[i].y : L.rooms[i].y + L.rooms[i].h - 1;
            }
            doors.push_back(SpDoor{ i, x, y });
            reachable[i] = true;
            ++repairs;
            progress = true;
            // Propagate reachability from i through adj (BFS like step 2).
            queue.clear();
            queue.push_back(i);
            for (size_t head = 0; head < queue.size(); ++head)
                for (int nb : adj[queue[head]])
                    if (!reachable[nb]) { reachable[nb] = true; queue.push_back(nb); }
        }
    }
    // Report rooms still unreachable after all repair passes.
    for (int i = 0; i < (int)nR; ++i)
        if (!reachable[i])
            issues.push_back({ "V1", "room " + p.rooms[i].id + " unreachable after repair" });
    return repairs;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

TEST(StructMass, FitsProgram200Seeds) {
  for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
    const StructKind* k = StructKind_Get(kindName);
    ASSERT_TRUE(k != nullptr) << kindName;
    for (const std::string& culture : k->cultures) {
      const BuildingStyle* st = StructStyle_Get(culture);
      if (st == nullptr) continue;
      for (const char* size : { "small", "medium" }) {
        for (int storeys = k->storeysMin; storeys <= k->storeysMax; ++storeys) {
          // The kind's own size line bounds the longer footprint side.
          int minI = 6, maxI = 10;
          for (const SpSizeClass& sc : k->sizes) {
            if (sc.name == size) { minI = (int)sc.minSide; maxI = (int)sc.maxSide; break; }
          }
          for (unsigned seed = 0; seed < 200; ++seed) {
            SiteBrief brief;
            brief.building = kindName;
            brief.culture = culture;
            brief.size = size;
            brief.storeys = storeys;
            StructPlan p;
            std::string err;
            ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
            // Area the massing has to cover: the largest storey, plus the 0.9f tolerance on room guesswork.
            std::vector<int> areaByFloor(p.storeys, 0);
            int maxA = 0;
            for (const SpRoom& r : p.rooms) {
              if (r.floor >= 0 && r.floor < p.storeys) {
                areaByFloor[r.floor] += (r.sizeClass == 'S' ? 9 : (r.sizeClass == 'L' ? 40 : 20));
                maxA = std::max(maxA, areaByFloor[r.floor]);
              }
            }
            const SpMass m = StructPlan_Mass(p, seed);
            ASSERT_GE(m.volumes.size(), 1u) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
            ASSERT_LE(m.volumes.size(), 2u) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
            for (const SpRect& v : m.volumes) {
              EXPECT_GE(v.w, 4) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
              EXPECT_GE(v.h, 4) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
            }
            for (size_t i = 0; i < m.volumes.size(); ++i)
              for (size_t j = i + 1; j < m.volumes.size(); ++j) {
                const SpRect& a = m.volumes[i];
                const SpRect& b = m.volumes[j];
                EXPECT_FALSE(a.x < b.x + b.w && b.x < a.x + a.w && a.y < b.y + b.h && b.y < a.y + a.h)
                  << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
              }
            int maxX = 0, maxY = 0;
            for (const SpRect& v : m.volumes) {
              maxX = std::max(maxX, v.x + v.w);
              maxY = std::max(maxY, v.y + v.h);
            }
            EXPECT_EQ(m.w, maxX) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
            EXPECT_EQ(m.h, maxY) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
            EXPECT_GE(std::max(m.w, m.h), minI) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
            EXPECT_LE(std::max(m.w, m.h), maxI) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
            int area = 0;
            for (const SpRect& v : m.volumes) area += v.w * v.h;
            EXPECT_GE(area, (int)(0.9f * (float)maxA)) << kindName << " " << culture << " " << size << " "
              << storeys << " " << seed;
            // Determinism: same plan and seed, every field the same again.
            const SpMass again = StructPlan_Mass(p, seed);
            EXPECT_EQ(again.form, m.form);
            EXPECT_EQ(again.w, m.w);
            EXPECT_EQ(again.h, m.h);
            ASSERT_EQ(again.volumes.size(), m.volumes.size());
            for (size_t i = 0; i < m.volumes.size(); ++i) {
              EXPECT_EQ(again.volumes[i].x, m.volumes[i].x);
              EXPECT_EQ(again.volumes[i].y, m.volumes[i].y);
              EXPECT_EQ(again.volumes[i].w, m.volumes[i].w);
              EXPECT_EQ(again.volumes[i].h, m.volumes[i].h);
            }
          }
        }
      }
    }
  }
}

TEST(StructLayout, BspNoOverlapFullCover) {
  for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
    const StructKind* k = StructKind_Get(kindName);
    ASSERT_TRUE(k != nullptr) << kindName;
    for (const std::string& culture : k->cultures) {
      const BuildingStyle* st = StructStyle_Get(culture);
      if (st == nullptr) continue;
      for (const char* size : { "small", "medium" }) {
        for (int storeys = k->storeysMin; storeys <= k->storeysMax; ++storeys) {
          for (unsigned seed = 0; seed < 200; ++seed) {
            SiteBrief brief;
            brief.building = kindName;
            brief.culture = culture;
            brief.size = size;
            brief.storeys = storeys;
            StructPlan p;
            std::string err;
            ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
            const SpMass m = StructPlan_Mass(p, seed);
            const SpLayout L = StructPlan_LayoutV2(p, m, seed);
            ASSERT_EQ(L.rooms.size(), p.rooms.size()) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;

            std::vector<int> floorValues;
            for (const SpRoom& r : p.rooms)
              if (std::find(floorValues.begin(), floorValues.end(), r.floor) == floorValues.end())
                floorValues.push_back(r.floor);
            std::sort(floorValues.begin(), floorValues.end());

            int footprintArea = 0;
            for (const SpRect& v : m.volumes) footprintArea += v.w * v.h;
            for (int floor : floorValues) {
              std::vector<SpRect> rects;
              for (size_t i = 0; i < p.rooms.size(); ++i)
                if (p.rooms[i].floor == floor) rects.push_back(L.rooms[i]);

              for (const SpRect& r : rects) {
                EXPECT_GE(r.w, 2) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
                EXPECT_GE(r.h, 2) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
              }
              for (size_t i = 0; i < rects.size(); ++i)
                for (size_t j = i + 1; j < rects.size(); ++j) {
                  const SpRect& a = rects[i];
                  const SpRect& b = rects[j];
                  EXPECT_FALSE(a.x < b.x + b.w && b.x < a.x + a.w && a.y < b.y + b.h && b.y < a.y + a.h)
                    << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
                }

              int area = 0;
              for (const SpRect& r : rects) area += r.w * r.h;
              EXPECT_EQ(area, footprintArea) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
            }

            const SpLayout again = StructPlan_LayoutV2(p, m, seed);
            ASSERT_EQ(again.rooms.size(), L.rooms.size());
            for (size_t i = 0; i < L.rooms.size(); ++i) {
              EXPECT_EQ(again.rooms[i].x, L.rooms[i].x);
              EXPECT_EQ(again.rooms[i].y, L.rooms[i].y);
              EXPECT_EQ(again.rooms[i].w, L.rooms[i].w);
              EXPECT_EQ(again.rooms[i].h, L.rooms[i].h);
            }
          }
        }
      }
    }
  }
}

TEST(StructLayout, AllRoomsReachable200Seeds) {
  for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
    const StructKind* k = StructKind_Get(kindName);
    ASSERT_TRUE(k != nullptr) << kindName;
    for (const std::string& culture : k->cultures) {
      const BuildingStyle* st = StructStyle_Get(culture);
      if (st == nullptr) continue;
      for (const char* size : { "small", "medium" }) {
        for (int storeys = k->storeysMin; storeys <= k->storeysMax; ++storeys) {
          for (unsigned seed = 0; seed < 200; ++seed) {
            SiteBrief brief;
            brief.building = kindName;
            brief.culture = culture;
            brief.size = size;
            brief.storeys = storeys;
            StructPlan p;
            std::string err;
            ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
            const SpMass m = StructPlan_Mass(p, seed);
            const SpLayout L = StructPlan_LayoutV2(p, m, seed);
            std::vector<SpDoor> doors;
            std::vector<SpIssue> issues;
            const int repairs = StructPlan_DoorsV2(p, L, doors, issues);
            EXPECT_TRUE(issues.empty()) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
            EXPECT_LE(repairs, 3) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
            for (const SpDoor& d : doors) {
              ASSERT_GE(d.room, 0) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
              ASSERT_LT(d.room, (int)p.rooms.size()) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
              const SpRect& R = L.rooms[d.room];
              ASSERT_GE(R.w, 2) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
              ASSERT_GE(R.h, 2) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
              const bool onX = (d.x == R.x || d.x == R.x + R.w - 1);
              const bool onY = (d.y == R.y || d.y == R.y + R.h - 1);
              ASSERT_TRUE(onX || onY) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
              // Outward neighbours of the door cell: one step beyond each boundary the door sits on. A good
              // neighbour lies inside another room rect of the same floor, or inside no volume rect of the mass.
              int good = 0;
              const bool atBottom = (d.y == R.y);
              const bool atTop = (d.y == R.y + R.h - 1);
              const bool atLeft = (d.x == R.x);
              const bool atRight = (d.x == R.x + R.w - 1);
              const int nb[4][2] = { { d.x, d.y - 1 }, { d.x, d.y + 1 }, { d.x - 1, d.y }, { d.x + 1, d.y } };
              const bool on[4] = { atBottom, atTop, atLeft, atRight };
              for (int k2 = 0; k2 < 4; ++k2) {
                if (!on[k2]) continue;
                const int nx = nb[k2][0], ny = nb[k2][1];
                bool inRoom = false;
                for (size_t j = 0; j < p.rooms.size(); ++j)
                  if ((int)j != d.room && p.rooms[j].floor == p.rooms[d.room].floor && SpCellIn(L.rooms[j], nx, ny)) { inRoom = true; break; }
                bool inVolume = false;
                for (const SpRect& v : m.volumes)
                  if (SpCellIn(v, nx, ny)) { inVolume = true; break; }
                if (inRoom || !inVolume) ++good;
              }
              EXPECT_GE(good, 1) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
            }
          }
        }
      }
    }
  }
}

#endif // RAYLIBGAME_UNIT_TESTS
