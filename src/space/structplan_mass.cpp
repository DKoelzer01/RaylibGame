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
// (#3563) Bigger size classes give the same program more floor: GUESS factors.
float SizeAreaScale(const std::string& size) { return size == "small" ? 1.6f : size == "medium" ? 2.4f : size == "large" ? 4.0f : 1.0f; }

// (#3563) door width in bu: doorW cells divided by the grid unit, rounded up, at least 1.
static int SpDoorWidthBu(int doorW, int u) { return std::max(1, (doorW + u - 1) / u); }

// Plan room index by id, or -1 when the id is unknown (links may name "outside").
int SpRoomIdx(const StructPlan& p, const std::string& id) {
    for (int i = 0; i < (int)p.rooms.size(); ++i)
        if (p.rooms[i].id == id) return i;
    return -1;
}

bool SpCellIn(const SpRect& r, int x, int y) {
    return x >= r.x && x < r.x + r.w && y >= r.y && y < r.y + r.h;
}

bool SpIsFormKind(const std::string& k) { return k == "main" || k == "wing"; }

// The massing forms: F is how much of the storey area a form's footprint gives back, so its short side shrinks
// as the form gets less dense; vols is how many volumes it builds, the most rooms it splits over; fallback is the
// row a form that will not hold the rooms drops to ("-" for the rectangle, which covers everything).
struct SpFormRow { const char* name; float F; int vols; const char* fallback; };
const SpFormRow kFormRows[] = {
    { "rectangle", 1.f,    1, "-"        },
    { "l_shape",   0.8f,   2, "rectangle"},
    { "t_shape",   0.8f,   2, "l_shape"  },
    { "u_shape",   0.75f,  3, "l_shape"  },
    { "h_shape",   0.75f,  3, "u_shape"  },
    { "cross",     0.6f,   3, "t_shape"  },
    { "z_shape",   0.65f,  2, "l_shape"  },
    { "courtyard", 0.65f,  4, "u_shape"  },
    { "dumbbell",  0.65f,  3, "l_shape"  }, // two end blocks and the link
};

// A name outside the table (empty, unknown, a style's own form) masses as the rectangle.
int FormRowIdx(const std::string& name) {
    for (size_t i = 0; i < sizeof kFormRows / sizeof kFormRows[0]; ++i)
        if (name == kFormRows[i].name) return (int)i;
    return 0;
}
float FormF(const std::string& name) { return kFormRows[FormRowIdx(name)].F; }
int FormFallback(const std::string& name) {
    const int fb = FormRowIdx(name);
    return fb == 0 ? 0 : FormRowIdx(kFormRows[fb].fallback);
}

// One form's rects on the W x D footprint (bu): the whole footprint for the rectangle, a handful of blocks for
// the rest. Every rect must stay at least 4 x 4 bu, so a form is only built once the footprint is large enough.
std::vector<SpRect> FormRects(const std::string& form, int W, int D) {
    const auto c = [](float f) { return (int)std::ceil(f); }; // a block never comes out short of its share
    const auto lr = [](float f) { return (int)std::lround(f); };
    if (form == "l_shape") {
        const int a = c(0.65f * (float)D); // the main block down the left, the wing along its top
        const int e = D - a;
        const int g = c(0.45f * (float)W);
        return { SpRect{ 0, 0, W, a }, SpRect{ 0, a, g, e } };
    }
    if (form == "t_shape") {
        const int b = c(0.6f * (float)D);  // the bar across the top
        const int s = c(0.4f * (float)W);  // the stem, centred under it
        return { SpRect{ 0, 0, W, b }, SpRect{ (W - s) / 2, b, s, D - b } };
    }
    if (form == "u_shape") {
        const int b = c(0.55f * (float)D); // the back wall
        const int g = c(0.3f * (float)W);  // and the two arms down either side
        return { SpRect{ 0, 0, W, b }, SpRect{ 0, b, g, D - b }, SpRect{ W - g, b, g, D - b } };
    }
    if (form == "h_shape") {
        const int q = c(0.3f * (float)W);          // the two arms
        const int d = c(0.4f * (float)D);          // the crossbar, centred between them
        return { SpRect{ 0, 0, q, D }, SpRect{ W - q, 0, q, D }, SpRect{ q, (D - d) / 2, W - 2 * q, d } };
    }
    if (form == "cross") {
        const int d = c(0.4f * (float)D);          // the horizontal arm
        const int a = c(0.35f * (float)W);         // the vertical arm
        return { SpRect{ 0, (D - d) / 2, W, d }, SpRect{ (W - a) / 2, 0, a, (D - d) / 2 },
                 SpRect{ (W - a) / 2, (D - d) / 2 + d, a, D - (D - d) / 2 - d } };
    }
    if (form == "z_shape") {
        const int z = c(0.6f * (float)W); // the bar along the top
        const int b = c(0.5f * (float)D); // and the half depth of the foot below it
        return { SpRect{ 0, 0, z, b }, SpRect{ W - z, b, z, D - b } };
    }
    if (form == "courtyard") {
        const int t = std::max(4, lr(0.3f * (float)std::min(W, D))); // the ring wall, at least 4 bu
        return { SpRect{ 0, 0, W, t }, SpRect{ 0, D - t, W, t }, SpRect{ 0, t, t, D - 2 * t },
                 SpRect{ W - t, t, t, D - 2 * t } };
    }
    if (form == "dumbbell") {
        const int q = c(0.35f * (float)W); // the two end blocks
        const int l = std::max(4, c(0.3f * (float)D)); // and the link between them, at least 4 bu deep
        return { SpRect{ 0, 0, q, D }, SpRect{ W - q, 0, q, D }, SpRect{ q, (D - l) / 2, W - 2 * q, l } };
    }
    return { SpRect{ 0, 0, W, D } }; // rectangle, and any name outside the table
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
    const int u = SpUnit(p); // (#3563) cells per bu: 1 = 0.5 m cell, 2 = 1 m

    // Largest storey drives the footprint: rooms on other floors stack on top of it.
    std::vector<int> areaByFloor(p.storeys, 0);
    int maxA = 0;
    for (const SpRoom& r : p.rooms) {
        if (r.floor >= 0 && r.floor < p.storeys) {
            areaByFloor[r.floor] += u == 1 ? AreaGuess(r.sizeClass) * 4 : AreaGuess(r.sizeClass); // u=1: 1 bu^2 = 0.25 m^2
            maxA = std::max(maxA, areaByFloor[r.floor]);
        }
    }
    const float A = (float)maxA * 1.15f * SizeAreaScale(p.size); // bu^2, a little circulation over the rooms themselves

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
    int minI = (int)std::lround(6.0 * 2.0 / u); int maxI = (int)std::lround(10.0 * 2.0 / u); // default band is metres (#3563)
    if (e) {
        minI = (int)std::lround(e->minSide * 2.0 / u); maxI = (int)std::lround(e->maxSide * 2.0 / u); // band is metres: bu = m * 2 / u (#3563)
        if (minI > maxI) std::swap(minI, maxI);
    }
    // Clamp, then recompute the other side from the area: scaling the first side loses area.
    int W = std::min(std::max(Lx0, minI), maxI);

    // Walk down from the plan's form: a form only holds when every block is at least 4 x 4 bu (a courtyard ring
    // also needs a hole of at least 4 bu) and when the volumes it builds are no more numerous than the rooms of
    // floor 0 they have to serve. The rectangle always holds.
    int n0 = 0;
    for (const SpRoom& r : p.rooms) if (r.floor == 0) ++n0;
    int row = FormRowIdx(p.form);
    // The form's F shares the storey area between the footprint sides, so the short side follows it.
    auto SideOf = [&](int w) {
        return std::min(std::max((int)std::lround(A / (kFormRows[row].F * (float)w)), 4), w);
    };
    // Whether this row's blocks fit on a footprint side: every one at least 4 x 4 bu, a ring's hole at least 4 bu.
    auto Fits = [&](int w) {
        for (const SpRect& r : FormRects(kFormRows[row].name, w, SideOf(w))) {
            if (r.w < 4 || r.h < 4) return false;
            if (kFormRows[row].name == std::string("courtyard") && w - 2 * r.h < 4) return false;
        }
        return true;
    };
    // Too narrow for the form's own blocks: widen the footprint until they fit, never past the size class.
    while (kFormRows[row].vols > 1 && !Fits(W) && W < maxI) ++W;
    std::vector<SpRect> rects = FormRects(kFormRows[row].name, W, 1);
    int D = 4;
    for (;;) {
        D = SideOf(W);
        rects = FormRects(kFormRows[row].name, W, D);
        if (Fits(W) && kFormRows[row].vols <= n0) break;
        const int next = FormFallback(kFormRows[row].name);
        if (next == row) break; // the fallback is this form itself: keep what it built
        row = next;
        while (kFormRows[row].vols > 1 && !Fits(W) && W < maxI) ++W;
    }
    // Biggest block first, so the layout fills the roomiest volume with the largest rooms.
    std::stable_sort(rects.begin(), rects.end(), [](const SpRect& a, const SpRect& b) {
        return a.w * a.h > b.w * b.h;
    });
    m.volumes = rects;
    m.form = kFormRows[row].name;
    m.w = W; m.h = D;
    // Volume 0 "main" carries every storey; a "wing" only serves floor 0, so its storeys are the plan's minus one, never below 1
    m.kinds.assign(m.volumes.size(), "wing");
    if (!m.volumes.empty()) m.kinds[0] = "main";
    m.storeys.assign(m.volumes.size(), std::max(1, p.storeys - 1));
    if (!m.volumes.empty()) m.storeys[0] = p.storeys;
    // Modules (#3244 E6c): 0-3 small blocks attached outside the form; each style extra is drawn with its chance.
    const BuildingStyle* st = StructStyle_Get(p.culture);
    uint32_t mrng = Hash((uint64_t)seed ^ 0x6d6f64ull); // salted stream: the form's own draws never move
    int placed = 0;
    // The gantry module comes from the plan's features, not the style's extras: it is always drawn (chance 2.0 > Unit()),
    // listed first so it claims a slot before the style extras.
    std::vector<std::pair<std::string, float>> extras;
    if (st) {
        if (std::find(p.features.begin(), p.features.end(), std::string("gantry")) != p.features.end())
            extras.push_back({ "gantry", 2.f });
        for (const auto& e : st->extras) extras.push_back(e);
    }
    for (const auto& ex : extras) {
        if (placed >= 3) break;
        if (Unit(mrng) >= ex.second) continue;
        const std::string kind = ex.first;
        if (kind != "bay" && kind != "porch" && kind != "annex" && kind != "tower" && kind != "gantry") continue;
        const int md = kind == "bay" ? 2 : kind == "porch" ? 3 : kind == "annex" ? 4 : kind == "gantry" ? 4 : 5; // depth, bu
        const int start = (int)(Unit(mrng) * 4.f) % 4; // seeded side order
        bool ok = false;
        for (size_t pv = 0; pv < m.volumes.size() && !ok; ++pv) {
            if (kind != "annex" && pv != 0) continue; // bay/porch/tower/gantry attach to volume 0; annex to any form volume
            const SpRect& V = m.volumes[pv];
            for (int i = 0; i < 4 && !ok; ++i) {
                const int side = (start + i) % 4; // 0 bottom, 1 right, 2 top, 3 left
                const int L = (side == 0 || side == 2) ? V.w : V.h; // the side's length
                const int Lother = (side == 0 || side == 2) ? V.h : V.w; // the other pair of sides
                if (kind == "gantry" && L < Lother) continue; // the gantry hangs off the longer side of V only
                const int mw = kind == "bay" ? 4 : kind == "tower" ? 5
                             : kind == "porch" ? std::max(4, (int)std::ceil(0.4f * (float)L))
                             : kind == "gantry" ? std::max(6, (int)std::ceil(0.6f * (float)L))
                                               : std::max(4, (int)std::ceil(0.5f * (float)L)); // width along the side
                if (mw > L && kind != "tower") continue; // the full width must fit the side
                int t = 0; // offset along the side
                if (kind == "tower") t = L >= mw ? (Unit(mrng) < 0.5f ? 0 : L - mw) : 0; // flush with a corner
                else if (kind == "gantry") t = Unit(mrng) < 0.5f ? 0 : L - mw; // flush with an end
                else t = (int)(Unit(mrng) * (float)(L - mw + 1));
                SpRect R;
                if (side == 0)      R = SpRect{ V.x + t, V.y - md, mw, md };
                else if (side == 1) R = SpRect{ V.x + V.w, V.y + t, md, mw };
                else if (side == 2) R = SpRect{ V.x + t, V.y + V.h, mw, md };
                else                R = SpRect{ V.x - md, V.y + t, md, mw };
                bool bad = false; // overlaps no volume, form or already placed
                for (const SpRect& o : m.volumes)
                    if (R.x < o.x + o.w && o.x < R.x + R.w && R.y < o.y + o.h && o.y < R.y + R.h) { bad = true; break; }
                if (bad) continue;
                int x0 = 0, y0 = 0, x1 = m.w, y1 = m.h; // the form volumes span 0..m.w, 0..m.h
                for (const SpRect& o : m.volumes) {
                    x0 = std::min(x0, o.x); y0 = std::min(y0, o.y);
                    x1 = std::max(x1, o.x + o.w); y1 = std::max(y1, o.y + o.h);
                }
                x0 = std::min(x0, R.x); y0 = std::min(y0, R.y);
                x1 = std::max(x1, R.x + R.w); y1 = std::max(y1, R.y + R.h);
                if (std::max(x1 - x0, y1 - y0) > maxI + 4 * 2 / SpUnit(p)) continue; // the band allows a module's reach: 4 m at any grid (#3563)
                m.volumes.push_back(R);
                m.kinds.push_back(kind);
                m.storeys.push_back(kind == "bay" ? p.storeys : kind == "tower" ? p.storeys + 1 : 1); // gantry holds no rooms: 1
                ++placed;
                ok = true;
            }
        }
    }
    // Recompute the bounding box; a module at negative coords shifts every volume so min x,y = 0.
    int minX = 0, minY = 0, maxX = m.w, maxY = m.h;
    for (const SpRect& v : m.volumes) {
        minX = std::min(minX, v.x); minY = std::min(minY, v.y);
        maxX = std::max(maxX, v.x + v.w); maxY = std::max(maxY, v.y + v.h);
    }
    if (minX < 0 || minY < 0)
        for (SpRect& v : m.volumes) { v.x -= minX; v.y -= minY; }
    m.w = maxX - minX; m.h = maxY - minY;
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
        std::vector<std::vector<int>> assigned(nV);
        std::vector<int> formV; // floor 0 volumes: main and wing only; modules hold no rooms (E7)
        for (size_t v = 0; v < nV; ++v)
            if (m.kinds.size() != nV || SpIsFormKind(m.kinds[v])) formV.push_back((int)v);
        if (floor == 0) {
            std::vector<int> remaining(nV);
            for (size_t v = 0; v < formV.size(); ++v) {
                const int vol = formV[v];
                remaining[vol] = m.volumes[vol].w * m.volumes[vol].h;
            }
            for (int room : roomsF) {
                int best = formV[0];
                for (size_t v = 1; v < formV.size(); ++v)
                    if (remaining[formV[v]] > remaining[best]) best = formV[v];
                assigned[best].push_back(room);
                remaining[best] -= AreaGuess(p.rooms[room].sizeClass);
            }

            // Keep every volume occupied when a larger volume can spare its smallest room.
            for (;;) {
                int empty = -1;
                for (size_t v = 0; v < formV.size(); ++v) {
                    const int vol = formV[v];
                    if (assigned[vol].empty()) { empty = vol; break; }
                }
                if (empty < 0) break;
                int donor = -1;
                for (size_t v = 0; v < formV.size(); ++v) {
                    const int vol = formV[v];
                    if (assigned[vol].size() >= 2 && (donor < 0 || assigned[vol].size() > assigned[donor].size()))
                        donor = vol;
                }
                if (donor < 0) break;
                assigned[empty].push_back(assigned[donor].back());
                assigned[donor].pop_back();
            }
        } else {
            assigned.assign(nV, {});
            assigned[0] = roomsF;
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

        for (int v : formV)
            if (!assigned[v].empty()) bsp(m.volumes[v], assigned[v]);
    }

    return L;
}

// Doors (#3244 E6): one gap cell per shared wall, one exterior door per "outside" link, then repairs that
// connect rooms left unreachable. Doors are appended to `doors`; repairs are returned.
int StructPlan_DoorsV2(const StructPlan& p, const SpMass& m, const SpLayout& L, std::vector<SpDoor>& doors, std::vector<SpIssue>& issues) {
    const int u = SpUnit(p); // (#3563) cells per bu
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

    // 3. Exterior door (room r, R = L.rooms[r], f = p.rooms[r].floor): on the first side (bottom, right, top, left)
    // whose exterior cells (outward neighbour in no other room rect of floor f and in no module volume) hold a run
    // of gw cells clear of the corners, the door goes in the middle of the longest such run; a corner cell would
    // seal the room's own wall, and a closed module (bay/annex/tower) in front of the door seals the building.
    int gw = 1;
    if (const BuildingStyle* sty = StructStyle_Get(p.culture)) gw = SpDoorWidthBu(sty->doorW, u);
    auto exteriorDoor = [&](int r) {
        const SpRect& R = L.rooms[r];
        const int f = p.rooms[r].floor;
        struct SpFallback { int side = -1, mid = 0; }; // the first side with any eligible cell, for the issue below
        SpFallback fb;
        for (int pass = 0; pass < 12; ++pass) { // pass 0-3: a door gw wide on side `pass`; 4-7: a 1-cell door; 8-11: a 1-cell door at a corner too (a 2 bu room)
            const int side = pass & 3;
            const int need = pass < 4 ? gw : 1;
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
                bool inModule = false;
                for (size_t v = 0; v < m.volumes.size(); ++v)
                    if (!SpIsFormKind(m.kinds[v]) && m.kinds[v] != "porch" && m.kinds[v] != "gantry" && SpCellIn(m.volumes[v], nx, ny)) { inModule = true; break; } // a porch has no walls: the door may open onto it
                if (!inRoom && !inModule) cells.push_back(side == 0 || side == 2 ? bx : by);
            }
            if (cells.empty()) continue;
            if (fb.side < 0) { fb.side = side; fb.mid = (cells.front() + cells.back()) / 2; }
            // The corner cells of the side carry no wall of their own (two edges hold there), so the door needs a
            // run of gw cells between them; the shell widens a wide door toward +x/+y from its cell.
            const int cLo = (side == 0 || side == 2) ? R.x : R.y;
            const int cHi = (side == 0 || side == 2) ? R.x + R.w - 1 : R.y + R.h - 1;
            std::vector<int> ok;
            for (int c : cells) if (pass >= 8 || (c != cLo && c != cHi)) ok.push_back(c);
            std::sort(ok.begin(), ok.end());
            // The longest run of consecutive cells of at least gw: a tie takes the lower start, so the same
            // (plan, seed) always gives the same door.
            int bestLo = -1, bestLen = 0;
            for (size_t i = 0; i < ok.size();) {
                size_t j = i;
                while (j + 1 < ok.size() && ok[j + 1] == ok[j] + 1) ++j; // the run of consecutive cells from i
                const int len = (int)(j - i + 1);
                if (len >= need && len > bestLen) { bestLen = len; bestLo = ok[i]; }
                i = j + 1;
            }
            if (bestLo < 0) continue; // no clear run on this side: the next one
            const int c = bestLo + (bestLen - need) / 2;
            int x = 0, y = 0;
            if (side == 0) { x = c; y = R.y; }
            else if (side == 1) { x = R.x + R.w - 1; y = c; }
            else if (side == 2) { x = c; y = R.y + R.h - 1; }
            else { x = R.x; y = c; }
            doors.push_back(SpDoor{ r, x, y });
            return;
        }
        // No side gave a door: the old middle of the first side with any eligible cell, and the reason reported.
        if (fb.side >= 0) {
            int x = 0, y = 0;
            if (fb.side == 0) { x = fb.mid; y = R.y; }
            else if (fb.side == 1) { x = R.x + R.w - 1; y = fb.mid; }
            else if (fb.side == 2) { x = fb.mid; y = R.y + R.h - 1; }
            else { x = R.x; y = fb.mid; }
            doors.push_back(SpDoor{ r, x, y });
            issues.push_back({ "V1", "room " + p.rooms[r].id + ": no clear exterior wall for the entry" });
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
#include <limits>

TEST(StructMass, FormsValid) {
  // Form -> F, the same table the massing walks (a name outside it masses as the rectangle).
  static const std::pair<const char*, float> kFormF[] = {
    { "rectangle", 1.f }, { "l_shape", 0.8f }, { "t_shape", 0.8f }, { "u_shape", 0.75f }, { "h_shape", 0.75f },
    { "cross", 0.6f }, { "z_shape", 0.65f }, { "courtyard", 0.65f }, { "dumbbell", 0.65f } };
  auto FillOf = [](const std::string& form) {
    for (const auto& f : kFormF) if (form == f.first) return f.second;
    return 1.f;
  };
  for (const char* kindName : { "hall", "hab" }) {
    const StructKind* k = StructKind_Get(kindName);
    ASSERT_TRUE(k != nullptr) << kindName;
    for (const char* size : { "tiny", "small", "large" }) {
      // The kind's own size line bounds the longer footprint side.
      int maxI = 10;
      for (const SpSizeClass& sc : k->sizes) if (std::string(size) == sc.name) { maxI = (int)sc.maxSide; break; }
      for (const char* formName : { "rectangle", "l_shape", "t_shape", "u_shape", "h_shape", "cross", "z_shape",
                                    "courtyard", "dumbbell", "tower" }) {
        for (int nRooms : { 2, 4, 8 }) {
          for (unsigned seed = 0; seed < 200; ++seed) {
            StructPlan p;
            p.building = kindName;
            p.culture = "medieval";
            p.size = size;
            p.storeys = 1;
            p.form = formName;
            for (int i = 0; i < nRooms; ++i) {
              SpRoom r;
              r.id = "r" + std::to_string(i + 1);
              r.sizeClass = 'M';
              r.floor = 0;
              p.rooms.push_back(r);
            }
            const SpMass m = StructPlan_Mass(p, seed);
            const std::string at = std::string(kindName) + " " + size + " " + formName + " n" + std::to_string(nRooms)
                                 + " seed " + std::to_string(seed);
            ASSERT_GE(m.volumes.size(), 1u) << at;
            for (size_t v = 0; v < m.volumes.size(); ++v)
              if (SpIsFormKind(m.kinds[v])) {
                EXPECT_GE(m.volumes[v].w, 4) << at;
                EXPECT_GE(m.volumes[v].h, 4) << at;
              }
            for (size_t i = 0; i < m.volumes.size(); ++i)
              for (size_t j = i + 1; j < m.volumes.size(); ++j) {
                const SpRect& a = m.volumes[i];
                const SpRect& b = m.volumes[j];
                EXPECT_FALSE(a.x < b.x + b.w && b.x < a.x + a.w && a.y < b.y + b.h && b.y < a.y + a.h) << at;
              }
            // Connected: volumes touch when they share a wall segment, however they were built.
            std::vector<bool> seen(m.volumes.size(), false);
            std::vector<size_t> queue{ 0 };
            seen[0] = true;
            for (size_t head = 0; head < queue.size(); ++head)
              for (size_t o = 0; o < m.volumes.size(); ++o)
                if (!seen[o] && SpShared(m.volumes[queue[head]], m.volumes[o]).orient >= 0) {
                  seen[o] = true;
                  queue.push_back(o);
                }
            for (size_t o = 0; o < m.volumes.size(); ++o) EXPECT_TRUE(seen[o]) << at;
            // A module may push the bounding box past the form's band.
            EXPECT_LE(std::max(m.w, m.h), maxI + 4) << at;
            // The form's own volumes only: the modules added per volume push m.w past the form footprint.
            int area = 0, fwMinX = std::numeric_limits<int>::max(), fwMaxX = 0;
            for (size_t v = 0; v < m.volumes.size(); ++v)
              if (SpIsFormKind(m.kinds[v])) {
                area += m.volumes[v].w * m.volumes[v].h;
                fwMinX = std::min(fwMinX, m.volumes[v].x);
                fwMaxX = std::max(fwMaxX, m.volumes[v].x + m.volumes[v].w);
              }
            const int fw = fwMaxX - fwMinX;
            // The rooms' guesswork is rounded up, so the footprint may come out under 20 n; the form's own
            // footprint is the bound it has to stay within. 0.85f leaves room for the side rounding on small
            // footprints (hall native small seed 173: 88 vs 90).
            EXPECT_GE(area, (int)(0.85f * std::min((float)(20 * nRooms), FillOf(m.form) * (float)fw * (float)fw)))
              << at;
            // An unknown form name masses as the rectangle.
            if (std::string(formName) == "tower") EXPECT_EQ(m.form, "rectangle") << at;
            // Determinism: same plan and seed, every field the same again.
            const SpMass again = StructPlan_Mass(p, seed);
            EXPECT_EQ(again.form, m.form) << at;
            EXPECT_EQ(again.w, m.w) << at;
            EXPECT_EQ(again.h, m.h) << at;
            ASSERT_EQ(again.volumes.size(), m.volumes.size()) << at;
            for (size_t o = 0; o < m.volumes.size(); ++o) {
              EXPECT_EQ(again.volumes[o].x, m.volumes[o].x) << at;
              EXPECT_EQ(again.volumes[o].y, m.volumes[o].y) << at;
              EXPECT_EQ(again.volumes[o].w, m.volumes[o].w) << at;
              EXPECT_EQ(again.volumes[o].h, m.volumes[o].h) << at;
            }
          }
        }
      }
    }
  }
  // Every form of the table is reachable: a large hall of 8 rooms in its own form, on some seed of the range.
  for (const auto& f : kFormF) {
    const std::string name = f.first;
    bool found = false;
    for (unsigned seed = 0; seed < 200 && !found; ++seed) {
      StructPlan p;
      p.building = "hall";
      p.culture = "medieval";
      p.size = "large";
      p.storeys = 1;
      p.form = name;
      for (int i = 0; i < 8; ++i) {
        SpRoom r;
        r.id = "r" + std::to_string(i + 1);
        r.sizeClass = 'M';
        r.floor = 0;
        p.rooms.push_back(r);
      }
      found = StructPlan_Mass(p, seed).form == name;
    }
    EXPECT_TRUE(found) << name;
  }
}

TEST(StructMass, AreaGrowsWithSizeClass) {
  for (unsigned seed = 0; seed < 10; ++seed) {
    int areaTiny = 0, areaLarge = 0;
    for (const char* size : { "tiny", "large" }) {
      StructPlan p;
      p.building = "hall";
      p.culture = "medieval";
      p.storeys = 1;
      p.form = "rectangle";
      p.size = size;
      for (int i = 0; i < 6; ++i) {
        SpRoom r;
        r.id = "r" + std::to_string(i + 1);
        r.sizeClass = 'M';
        r.floor = 0;
        p.rooms.push_back(r);
      }
      const SpMass m = StructPlan_Mass(p, seed);
      if (std::string(size) == "tiny") areaTiny = m.w * m.h;
      else areaLarge = m.w * m.h;
    }
    EXPECT_GT(areaLarge, 2 * areaTiny) << "seed " << seed;
  }
}

TEST(StructMass, FitsProgram200Seeds) {
  // Form -> F, the same table the massing walks (a name outside it masses as the rectangle).
  static const std::pair<const char*, float> kFormF[] = {
    { "rectangle", 1.f }, { "l_shape", 0.8f }, { "t_shape", 0.8f }, { "u_shape", 0.75f }, { "h_shape", 0.75f },
    { "cross", 0.6f }, { "z_shape", 0.65f }, { "courtyard", 0.65f }, { "dumbbell", 0.65f } };
  auto FillOf = [](const std::string& form) {
    for (const auto& f : kFormF) if (form == f.first) return f.second;
    return 1.f;
  };
  for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
    const StructKind* k = StructKind_Get(kindName);
    ASSERT_TRUE(k != nullptr) << kindName;
    for (const std::string& culture : k->cultures) {
      const BuildingStyle* st = StructStyle_Get(culture);
      if (st == nullptr) continue;
      for (const char* size : { "tiny", "small" }) {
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
            for (size_t v = 0; v < m.volumes.size(); ++v)
              if (SpIsFormKind(m.kinds[v])) {
                EXPECT_GE(m.volumes[v].w, 4) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
                EXPECT_GE(m.volumes[v].h, 4) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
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
            // A module may push the bounding box past the form's band.
            // (#3563) the +4 margin is 4 metres: in bu it is 4 * 2 / u.
            EXPECT_LE(std::max(m.w, m.h), (maxI + 4) * 2 / SpUnit(p)) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
            // The form's own volumes only: the modules added per volume push m.w past the form footprint.
            int area = 0, fwMinX = std::numeric_limits<int>::max(), fwMaxX = 0;
            for (size_t v = 0; v < m.volumes.size(); ++v)
              if (SpIsFormKind(m.kinds[v])) {
                area += m.volumes[v].w * m.volumes[v].h;
                fwMinX = std::min(fwMinX, m.volumes[v].x);
                fwMaxX = std::max(fwMaxX, m.volumes[v].x + m.volumes[v].w);
              }
            const int fw = fwMaxX - fwMinX;
            // The form's F shares the storey area between the footprint sides, so the footprint may come out
            // smaller than maxA: the bound is the area the form's own footprint promises. 0.85f leaves room for
            // the side rounding on small footprints (hall native small seed 173: 88 vs 90).
            EXPECT_GE(area, (int)(0.85f * std::min((float)maxA, FillOf(m.form) * (float)fw * (float)fw)))
              << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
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
      for (const char* size : { "tiny", "small" }) {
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
            for (size_t v = 0; v < m.volumes.size(); ++v)
              if (SpIsFormKind(m.kinds[v])) footprintArea += m.volumes[v].w * m.volumes[v].h;
            int vol0Area = m.volumes[0].w * m.volumes[0].h;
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
              EXPECT_EQ(area, floor == 0 ? footprintArea : vol0Area) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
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
      for (const char* size : { "tiny", "small" }) {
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
            const int repairs = StructPlan_DoorsV2(p, m, L, doors, issues);
            EXPECT_TRUE(issues.empty()) << kindName << " " << culture << " " << size << " " << storeys << " " << seed << " " << (issues.empty() ? std::string() : issues[0].message);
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
                bool inModule = false;
                for (size_t v = 0; v < m.volumes.size(); ++v)
                  if (!SpIsFormKind(m.kinds[v]) && SpCellIn(m.volumes[v], nx, ny)) { inModule = true; break; }
                // A neighbour inside a module volume leads into the building's own shell (a bay/porch/annex/tower is
                // part of the building, not outside) - good, like standing inside another room.
                if (inRoom || !inVolume || inModule) ++good;
              }
              EXPECT_GE(good, 1) << kindName << " " << culture << " " << size << " " << storeys << " " << seed;
            }
          }
        }
      }
    }
  }
}

TEST(StructLayout, EntryOpensOutside) {
  for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
    const StructKind* k = StructKind_Get(kindName);
    ASSERT_TRUE(k != nullptr) << kindName;
    for (const std::string& culture : k->cultures) {
      const BuildingStyle* st = StructStyle_Get(culture);
      if (st == nullptr) continue;
      for (const char* size : { "tiny", "small" }) {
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
            StructPlan_DoorsV2(p, m, L, doors, issues);
            const std::string at = std::string(kindName) + " " + culture + " " + size + " " + std::to_string(storeys)
                                 + " seed " + std::to_string(seed);
            if (!issues.empty()) continue; // a plan the doors already reported on is not judged here
            for (size_t li = 0; li < p.links.size(); ++li) {
              int r = -1;
              if (p.links[li].a == "outside") r = SpRoomIdx(p, p.links[li].b);
              else if (p.links[li].b == "outside") r = SpRoomIdx(p, p.links[li].a);
              if (r < 0) continue;
              const SpRect& R = L.rooms[r];
              int open = 0; // entry doors that step out into free space, not into the building's own shell
              for (const SpDoor& d : doors) {
                if (d.room != r) continue;
                const bool onBottom = (d.y == R.y), onTop = (d.y == R.y + R.h - 1);
                const bool onLeft = (d.x == R.x), onRight = (d.x == R.x + R.w - 1);
                if (!(onBottom || onTop || onLeft || onRight)) continue;
                const int nx = onBottom ? d.x : onTop ? d.x : onLeft ? d.x - 1 : d.x + 1;
                const int ny = onBottom ? d.y - 1 : onTop ? d.y + 1 : onLeft ? d.y : d.y;
                // A porch outside the entry is still outside; a bay/annex/tower in front of it seals the building.
                bool intoPorch = false;
                for (size_t v = 0; v < m.volumes.size(); ++v)
                  if ((m.kinds[v] == "porch" || m.kinds[v] == "gantry") && SpCellIn(m.volumes[v], nx, ny)) { intoPorch = true; break; }
                if (intoPorch) { ++open; continue; }
                bool blocked = false;
                for (size_t v = 0; v < m.volumes.size(); ++v)
                  if (!SpIsFormKind(m.kinds[v]) && SpCellIn(m.volumes[v], nx, ny)) { blocked = true; break; }
                if (!blocked) ++open;
              }
              EXPECT_GE(open, 1) << at;
            }
          }
        }
      }
    }
  }
}

TEST(StructMass, ModulesAttach) {
  // Every module the massing attaches must sit flush against the form it hangs off, inside the size band.
  bool sawBay = false, sawPorch = false, sawAnnex = false, sawTower = false;
  for (const char* kindName : { "cottage", "hall", "hab", "depot", "temple", "workshop" }) {
    const StructKind* k = StructKind_Get(kindName);
    if (k == nullptr) continue;
    for (const std::string& culture : k->cultures) {
      const BuildingStyle* st = StructStyle_Get(culture);
      if (st == nullptr) continue;
      for (const char* size : { "tiny", "small", "large" }) {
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
            const SpMass m = StructPlan_Mass(p, seed);
            const std::string at = std::string(kindName) + " " + culture + " " + size + " " + std::to_string(storeys)
                                 + " seed " + std::to_string(seed);
            ASSERT_EQ(m.kinds.size(), m.volumes.size()) << at;
            ASSERT_EQ(m.storeys.size(), m.volumes.size()) << at;
            ASSERT_GE(m.volumes.size(), 1u) << at;
            EXPECT_EQ(m.kinds[0], "main") << at;
            EXPECT_EQ(m.storeys[0], p.storeys) << at;
            int modules = 0;
            for (size_t v = 0; v < m.volumes.size(); ++v) {
              const std::string& kind = m.kinds[v];
              const SpRect& R = m.volumes[v];
              EXPECT_TRUE(kind == "main" || kind == "wing" || kind == "bay" || kind == "annex" || kind == "porch"
                          || kind == "tower" || kind == "gantry") << at;
              if (SpIsFormKind(kind)) continue;
              ++modules;
              if (kind == "bay") sawBay = true;
              else if (kind == "porch") sawPorch = true;
              else if (kind == "annex") sawAnnex = true;
              else if (kind == "tower") sawTower = true;
              // Storeys follow the module: a bay carries the whole building, a tower one more, the rest one.
              const int want = kind == "bay" ? p.storeys : kind == "tower" ? p.storeys + 1 : 1;
              EXPECT_EQ(m.storeys[v], want) << at;
              // Attached: the module shares a wall segment with some form volume, over its full width along that wall.
              bool attached = false;
              for (size_t o = 0; o < m.volumes.size() && !attached; ++o) {
                if (o == v || !SpIsFormKind(m.kinds[o])) continue;
                const SpSeg seg = SpShared(R, m.volumes[o]);
                if (seg.orient < 0) continue;
                const int span = seg.hi - seg.lo;
                if (kind == "tower") { if (span >= 4) attached = true; }
                else if ((seg.orient == 1 ? span == R.w : span == R.h)) attached = true;
              }
              EXPECT_TRUE(attached) << at;
            }
            EXPECT_LE(modules, 3) << at;
            for (size_t i = 0; i < m.volumes.size(); ++i)
              for (size_t j = i + 1; j < m.volumes.size(); ++j) {
                const SpRect& a = m.volumes[i];
                const SpRect& b = m.volumes[j];
                EXPECT_FALSE(a.x < b.x + b.w && b.x < a.x + a.w && a.y < b.y + b.h && b.y < a.y + a.h) << at;
              }
            // The bounding box covers every volume, and a module may push it past the form's band by at most 4 bu.
            int minX = 0, minY = 0, maxX = 0, maxY = 0;
            for (const SpRect& v : m.volumes) {
              minX = std::min(minX, v.x); minY = std::min(minY, v.y);
              maxX = std::max(maxX, v.x + v.w); maxY = std::max(maxY, v.y + v.h);
            }
            EXPECT_EQ(m.w, maxX - minX) << at;
            EXPECT_EQ(m.h, maxY - minY) << at;
            // (#3563) maxI here is raw metres (sc.maxSide); the generator scales the band to bu
            // (maxI * 2 / u), so at grid 1 the attached reach is up to ~2 * maxI bu plus the 4 m
            // margin (4 * 2 / u in bu).
            EXPECT_LE(std::max(m.w, m.h), 2 * maxI + 4 * 2 / SpUnit(p)) << at;
          }
        }
      }
    }
  }
  EXPECT_TRUE(sawBay) << "no bay attached anywhere in the sweep";
  EXPECT_TRUE(sawPorch) << "no porch attached anywhere in the sweep";
  EXPECT_TRUE(sawAnnex) << "no annex attached anywhere in the sweep";
  EXPECT_TRUE(sawTower) << "no tower attached anywhere in the sweep";
}

TEST(StructMass, GantryFromFeature) {
  // The gantry module is drawn from the plan's features: one open volume on the longer side of volume 0.
  int plansWithGantry = 0;
  for (const char* kindName : { "workshop", "depot" }) {
    for (const char* size : { "tiny", "small" }) {
      for (unsigned seed = 0; seed < 200; ++seed) {
        SiteBrief brief;
        brief.building = kindName;
        brief.culture = "steampunk";
        brief.size = size;
        brief.storeys = 1;
        StructPlan p;
        std::string err;
        ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
        const SpMass m = StructPlan_Mass(p, seed);
        const std::string at = std::string(kindName) + " " + size + " seed " + std::to_string(seed);
        const bool hasFeature = std::find(p.features.begin(), p.features.end(), std::string("gantry")) != p.features.end();
        int gantries = 0;
        for (const std::string& k : m.kinds) if (k == "gantry") ++gantries;
        if (hasFeature) ++plansWithGantry;
        // Volume 0's longer side: the gantry needs at least 6 bu of it to hang off.
        const SpRect& V0 = m.volumes[0];
        const int longSide = std::max(V0.w, V0.h);
        if (hasFeature && longSide >= 6) {
          ASSERT_EQ(gantries, 1) << at;
          int gv = -1;
          for (size_t v = 0; v < m.kinds.size(); ++v) if (m.kinds[v] == "gantry") { gv = (int)v; break; }
          ASSERT_GE(gv, 0) << at;
          const SpRect& G = m.volumes[gv];
          // Attached: the gantry shares volume 0's longer-side wall edge.
          const bool vertical = V0.w >= V0.h; // longer side runs along x: the gantry sits above/below volume 0
          const int span = vertical ? G.w : G.h;
          EXPECT_GE(span, 6) << at; // the gantry's own width along the wall
          EXPECT_TRUE(vertical ? (G.y + G.h == V0.y || G.y == V0.y + V0.h)
                               : (G.x + G.w == V0.x || G.x == V0.x + V0.w)) << at;
          // Overlaps no other volume.
          for (size_t o = 0; o < m.volumes.size(); ++o) {
            if ((int)o == gv) continue;
            const SpRect& O = m.volumes[o];
            EXPECT_FALSE(G.x < O.x + O.w && O.x < G.x + G.w && G.y < O.y + O.h && O.y < G.y + G.h) << at;
          }
        } else {
          EXPECT_EQ(gantries, 0) << at; // no feature, or the longer side too short: no gantry
        }
      }
    }
  }
  EXPECT_GE(plansWithGantry, 5) << "too few plans carried the gantry feature";
}

TEST(StructMass, DoorWidthBuGridUnit) {
  EXPECT_EQ(SpDoorWidthBu(2, 2), 1);
  EXPECT_EQ(SpDoorWidthBu(3, 2), 2);
  EXPECT_EQ(SpDoorWidthBu(4, 2), 2);
  EXPECT_EQ(SpDoorWidthBu(5, 2), 3);
  EXPECT_EQ(SpDoorWidthBu(2, 1), 2);
  EXPECT_EQ(SpDoorWidthBu(3, 1), 3);
  EXPECT_EQ(SpDoorWidthBu(1, 2), 1);
  EXPECT_EQ(SpDoorWidthBu(1, 1), 1);
  // Determinism: seeds 1..5, a cottage of 1 storey builds the same parts and doors twice.
  int withParts = 0;
  for (unsigned seed = 1; seed <= 5; ++seed) {
    SiteBrief brief;
    brief.building = "cottage";
    brief.culture = "medieval";
    brief.size = "small";
    brief.storeys = 1;
    SpBuilt out1, out2;
    std::vector<SpIssue> iss1, iss2;
    ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out1, iss1)) << "seed " << seed;
    ASSERT_TRUE(StructPlan_BuildV2(brief, seed, out2, iss2)) << "seed " << seed;
    const std::string at = "seed " + std::to_string(seed);
    ASSERT_EQ(out1.parts.size(), out2.parts.size()) << at;
    ASSERT_EQ(out1.roles.size(), out2.roles.size()) << at;
    for (size_t i = 0; i < out1.parts.size(); ++i) {
      EXPECT_EQ((int)out1.parts[i].type, (int)out2.parts[i].type) << at << " part " << i;
      EXPECT_EQ(out1.parts[i].origin.x, out2.parts[i].origin.x) << at << " part " << i;
      EXPECT_EQ(out1.parts[i].origin.y, out2.parts[i].origin.y) << at << " part " << i;
      EXPECT_EQ(out1.parts[i].origin.z, out2.parts[i].origin.z) << at << " part " << i;
      EXPECT_EQ((int)out1.parts[i].orient, (int)out2.parts[i].orient) << at << " part " << i;
      EXPECT_EQ((int)out1.parts[i].material, (int)out2.parts[i].material) << at << " part " << i;
      EXPECT_EQ((int)out1.roles[i], (int)out2.roles[i]) << at << " part " << i;
    }
    ASSERT_EQ(out1.doors.size(), out2.doors.size()) << at;
    for (size_t i = 0; i < out1.doors.size(); ++i) {
      EXPECT_EQ(out1.doors[i].room, out2.doors[i].room) << at << " door " << i;
      EXPECT_EQ(out1.doors[i].x, out2.doors[i].x) << at << " door " << i;
      EXPECT_EQ(out1.doors[i].y, out2.doors[i].y) << at << " door " << i;
    }
    if (out1.parts.size() > 0) ++withParts;
  }
  EXPECT_GE(withParts, 1) << "no seed of 1..5 built any parts";
}

TEST(StructMass, GridOneMetreSize) {
  // (#3563 R3) u = 1: the footprint bands the LONGER side only (structplan.h:174); m.h is area-bound by SideOf.
  const StructKind* k = StructKind_Get("hab");
  ASSERT_TRUE(k != nullptr);
  int tested = 0;
  for (const SpSizeClass& sc : k->sizes) {
    if (!StructKind_SizeEnabled(sc.name)) continue;
    for (int s = 0; s < 20; ++s) {
      const unsigned seed = (unsigned)s;
      {
        StructStyleGridOverride g("colony", 1);
        ASSERT_TRUE(g.style != nullptr);
        SiteBrief brief;
        brief.building = "hab";
        brief.culture = "colony";
        brief.size = sc.name;
        brief.storeys = 1;
        StructPlan p;
        std::string err;
        ASSERT_TRUE(StructPlan_Parse(StructPlan_RuleWriteV2(brief, seed), p, err)) << err;
        ASSERT_EQ(p.size, sc.name);
        const SpMass m = StructPlan_Mass(p, seed);
        const int minBu = (int)std::lround(sc.minSide * 2.0), maxBu = (int)std::lround(sc.maxSide * 2.0);
        EXPECT_GE(m.w, minBu);
        EXPECT_LE(m.w, maxBu + 4); // mass.cpp:170 clamp, :268 guard
        const int side = std::max(m.w, m.h);
        EXPECT_GE(side, minBu);
        EXPECT_LE(side, maxBu + 4); // longer side
        EXPECT_GE(m.h, std::min(4, minBu)); // SideOf floor 4, mass.cpp:180
        ++tested;
      }
    }
  }
  EXPECT_GT(tested, 0);
}

#endif // RAYLIBGAME_UNIT_TESTS
