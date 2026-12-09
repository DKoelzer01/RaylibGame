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

#endif // RAYLIBGAME_UNIT_TESTS
