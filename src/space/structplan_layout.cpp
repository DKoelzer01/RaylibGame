#include "structplan.h"
#include <algorithm>
#include <string>
#include <vector>
#include <cstdint>

namespace {

uint32_t Hash(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdull; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ull; x ^= x >> 33;
    return (uint32_t)x;
}
float Unit(uint32_t& s) { s = Hash(s + 0x9e3779b97f4a7c15ull); return (s >> 8) * (1.0f / 16777216.0f); }

bool SpIsDoorway(SpLinkType t) { return t == SpLinkType::Door || t == SpLinkType::Open || t == SpLinkType::Gate; }

int SpRoomIndex(const StructPlan& p, const std::string& id) {
    for (int i = 0; i < (int)p.rooms.size(); i++)
        if (p.rooms[i].id == id) return i;
    return -1;
}

bool SpPlaced(const SpRect& r) { return r.w > 0 && r.h > 0; }

bool SpInside(int FW, int FH, const SpRect& r) {
    return r.x >= 0 && r.y >= 0 && r.x + r.w <= FW && r.y + r.h <= FH;
}

bool SpIntersect(const SpRect& a, const SpRect& b) {
    return a.x < b.x + b.w && b.x < a.x + a.w && a.y < b.y + b.h && b.y < a.y + a.h;
}

SpRect SpInner(const SpRect& r) { return { r.x + 1, r.y + 1, r.w - 2, r.h - 2 }; }

bool SpInnerValid(const SpRect& r) { return r.w > 0 && r.h > 0; }

bool SpHitsPlacedInterior(const StructPlan& p, const SpLayout& L, int floor, const SpRect& c, int skip) {
    if (!SpInnerValid(c)) return false;
    SpRect ci = SpInner(c);
    for (int i = 0; i < (int)p.rooms.size(); i++) {
        if (i == skip) continue;
        if (p.rooms[i].floor != floor) continue;
        if (!SpPlaced(L.rooms[i])) continue;
        if (SpIntersect(ci, SpInner(L.rooms[i]))) return true;
    }
    return false;
}

int SpWallShared(const SpRect& a, const SpRect& b) {
    // Vertical wall line (shared x-edge)
    if (a.x + a.w == b.x || b.x + b.w == a.x) {
        int overlap = std::min(a.y + a.h, b.y + b.h) - std::max(a.y, b.y);
        return overlap > 0 ? overlap : 0;
    }
    // Horizontal wall line (shared y-edge)
    if (a.y + a.h == b.y || b.y + b.h == a.y) {
        int overlap = std::min(a.x + a.w, b.x + b.w) - std::max(a.x, b.x);
        return overlap > 0 ? overlap : 0;
    }
    return 0;
}

bool SpAllReachable(const StructPlan& p, int skip) {
    // BFS/fixed-point from "outside" links (excluding the link at index skip)
    int n = (int)p.rooms.size();
    if (n == 0) return true;
    std::vector<bool> reached(n, false);
    bool seeded = false;
    // Seed from links touching "outside" where the other end != skip
    for (int li = 0; li < (int)p.links.size(); li++) {
        if (li == skip) continue;
        if (!SpIsDoorway(p.links[li].type)) continue;
        const std::string& a = p.links[li].a;
        const std::string& b = p.links[li].b;
        if (a == "outside") {
            int ri = SpRoomIndex(p, b);
            if (ri >= 0 && ri != skip) { reached[ri] = true; seeded = true; }
        } else if (b == "outside") {
            int ri = SpRoomIndex(p, a);
            if (ri >= 0 && ri != skip) { reached[ri] = true; seeded = true; }
        }
    }
    if (!seeded && !p.rooms.empty()) {
        // No outside link at all: reachable only if no rooms
        return p.rooms.empty();
    }
    if (p.rooms.empty()) return true;
    // Propagate over all links to a fixed point (excluding link skip)
    bool changed = true;
    while (changed) {
        changed = false;
        for (int li = 0; li < (int)p.links.size(); li++) {
            if (li == skip) continue;
            if (!SpIsDoorway(p.links[li].type)) continue;
            int ai = SpRoomIndex(p, p.links[li].a);
            int bi = SpRoomIndex(p, p.links[li].b);
            if (ai >= 0 && bi >= 0) {
                if (reached[ai] && !reached[bi]) { reached[bi] = true; changed = true; }
                if (reached[bi] && !reached[ai]) { reached[ai] = true; changed = true; }
            }
        }
    }
    for (int i = 0; i < n; i++)
        if (i != skip && !reached[i]) return false;
    return true;
}

} // anonymous namespace

SpLayout StructPlan_Layout(const StructPlan& p, unsigned seed, const SpLimits& L, std::vector<SpIssue>& issues) {
    const int FW = p.footW / 2;
    const int FH = p.footH / 2;
    const int minDim = std::max(1, L.minRoom / 2);
    uint32_t h = seed;
    SpLayout out;
    out.rooms.assign(p.rooms.size(), SpRect{0, 0, 0, 0});

    // Step 1: Entry room — the first room that is the non-"outside" end of a floor-0 doorway link.
    for (int li = 0; li < (int)p.links.size(); li++) {
        const SpLink& lnk = p.links[li];
        if (!SpIsDoorway(lnk.type)) continue;
        // Check link touches floor-0 (room at non-outside end must be floor 0)
        std::string roomId;
        if (lnk.a != "outside") {
            roomId = lnk.a;
        } else if (lnk.b != "outside") {
            roomId = lnk.b;
        } else {
            continue;
        }
        if (roomId == "outside") continue;
        int idx = SpRoomIndex(p, roomId);
        if (idx < 0) continue;
        if (p.rooms[idx].floor != 0) continue;

        const SpRoom& R = p.rooms[idx];
        SpRect C = {0, 0, R.w / 2, R.h / 2};
        if (C.w > FW || C.h > FH) {
            issues.push_back({"layout", "layout: room " + R.id + " does not fit beside outside"});
            break;
        }
        int s = (int)(Unit(h) * 4) % 4;
        SpRect r;
        r.w = C.w; r.h = C.h;
        if (s == 0)      { r.x = 0;           r.y = (FH - C.h) / 2; }
        else if (s == 1) { r.x = FW - C.w;    r.y = (FH - C.h) / 2; }
        else if (s == 2) { r.y = 0;           r.x = (FW - C.w) / 2; }
        else             { r.y = FH - C.h;    r.x = (FW - C.w) / 2; }
        // Clamp inside footprint
        if (r.x < 0) r.x = 0;
        if (r.x > FW - C.w) r.x = FW - C.w;
        if (r.y < 0) r.y = 0;
        if (r.y > FH - C.h) r.y = FH - C.h;
        out.rooms[idx] = r;
        break;
    }

    // Step 2: Unplaced floor-0 rooms with a doorway link to a placed room (parent P).
    bool progress = true;
    while (progress) {
        progress = false;
        for (int i = 0; i < (int)p.rooms.size(); i++) {
            if (p.rooms[i].floor != 0) continue;
            if (SpPlaced(out.rooms[i])) continue;
            // Find a placed neighbor via doorway
            int parent = -1;
            for (int li = 0; li < (int)p.links.size(); li++) {
                if (!SpIsDoorway(p.links[li].type)) continue;
                const std::string& a = p.links[li].a;
                const std::string& b = p.links[li].b;
                int other = -1;
                if (a == p.rooms[i].id && b != "outside") other = SpRoomIndex(p, b);
                else if (b == p.rooms[i].id && a != "outside") other = SpRoomIndex(p, a);
                if (other >= 0 && SpPlaced(out.rooms[other])) { parent = other; break; }
            }
            if (parent < 0) continue;

            const SpRoom& P_room = p.rooms[parent];
            const SpRect& P = out.rooms[parent];
            const SpRoom& R = p.rooms[i];
            SpRect cur = {0, 0, R.w / 2, R.h / 2};
            bool placed = false;

            while (!placed) {
                // Try 4 sides starting from random offset
                int startSide = (int)(Unit(h) * 4) % 4;
                for (int ds = 0; ds < 4; ds++) {
                    int s = (startSide + ds) % 4;
                    // Overlap along the wall between P and cur
                    int overlap, span;
                    if (s == 0 || s == 1) {
                        overlap = std::min(P.h, cur.h);
                        span = std::max(0, overlap - cur.h);
                    } else {
                        overlap = std::min(P.w, cur.w);
                        span = std::max(0, overlap - cur.w);
                    }
                    int startAlong = (s == 0 || s == 1) ? P.y : P.x;
                    for (int o = 0; o <= span; o++) {
                        SpRect cand;
                        cand.w = cur.w; cand.h = cur.h;
                        if (s == 0) {
                            // -x side: cand is to the left of P
                            cand.x = P.x - cand.w;
                            cand.y = startAlong + o;
                        } else if (s == 1) {
                            // +x side: cand is to the right of P
                            cand.x = P.x + P.w;
                            cand.y = startAlong + o;
                        } else if (s == 2) {
                            // -z (top, -y) side: cand is above P
                            cand.y = P.y - cand.h;
                            cand.x = startAlong + o;
                        } else {
                            // +z (bottom, +y) side: cand is below P
                            cand.y = P.y + P.h;
                            cand.x = startAlong + o;
                        }
                        // Clamp inside footprint
                        if (cand.x < 0) cand.x = 0;
                        if (cand.x + cand.w > FW) cand.x = FW - cand.w;
                        if (cand.y < 0) cand.y = 0;
                        if (cand.y + cand.h > FH) cand.y = FH - cand.h;
                        if (cand.x < 0 || cand.y < 0) continue; // can't fit

                        if (!SpInside(FW, FH, cand)) continue;
                        if (SpWallShared(P, cand) < 3) continue;
                        if (SpHitsPlacedInterior(p, out, 0, cand, i)) continue;

                        out.rooms[i] = cand;
                        placed = true;
                        progress = true;
                        break;
                    }
                    if (placed) break;
                }
                if (placed) break;
                // Shrink and retry; a room already at the minimum size that did not fit is a misfit
                if (cur.w <= minDim && cur.h <= minDim) {
                    issues.push_back({"layout", "layout: room " + R.id + " does not fit beside " + P_room.id});
                    out.rooms[i] = SpRect{0, 0, 0, 0};
                    break;
                }
                if (cur.w > minDim) cur.w--;
                if (cur.h > minDim) cur.h--;
            }
        }
    }

    // Step 3: Floor >= 1 rooms with a Ladder link to a partner on floor k-1.
    for (int floor = 1; floor < p.floors; floor++) {
        for (int i = 0; i < (int)p.rooms.size(); i++) {
            if (p.rooms[i].floor != floor) continue;
            if (SpPlaced(out.rooms[i])) continue;
            // Find first Ladder link whose other end is a room on floor-1
            int partner = -1;
            for (int li = 0; li < (int)p.links.size(); li++) {
                if (p.links[li].type != SpLinkType::Ladder) continue;
                const std::string& a = p.links[li].a;
                const std::string& b = p.links[li].b;
                int other = -1;
                if (a == p.rooms[i].id && b != "outside") other = SpRoomIndex(p, b);
                else if (b == p.rooms[i].id && a != "outside") other = SpRoomIndex(p, a);
                if (other >= 0 && p.rooms[other].floor == floor - 1) { partner = other; break; }
            }
            if (partner < 0) continue;

            // Collect placed rooms on floor-1 in plan order
            std::vector<int> below;
            for (int j = 0; j < (int)p.rooms.size(); j++) {
                if (p.rooms[j].floor == floor - 1 && SpPlaced(out.rooms[j]))
                    below.push_back(j);
            }
            if (below.empty()) {
                issues.push_back({"layout", "layout: room " + p.rooms[i].id + " does not fit beside " + p.rooms[partner].id});
                continue;
            }

            const SpRoom& R = p.rooms[i];
            const SpRect& T = out.rooms[partner];
            SpRect ti = SpInner(T);
            int rot = (int)(Unit(h) * (unsigned)below.size()) % (int)below.size();
            SpRect cur = {0, 0, R.w / 2, R.h / 2};
            bool placed = false;

            while (!placed) {
                for (int m = 0; m < (int)below.size(); m++) {
                    int bi = below[(rot + m) % (int)below.size()];
                    const SpRect& Br = out.rooms[bi];
                    // x range: [Br.x, Br.x + Br.w - cur.w], y range: [Br.y, Br.y + Br.h - cur.h]
                    int xEnd = Br.x + Br.w - cur.w;
                    int yEnd = Br.y + Br.h - cur.h;
                    if (xEnd < Br.x) continue; // cur.w > Br.w, skip empty range
                    if (yEnd < Br.y) continue; // cur.h > Br.h, skip empty range
                    for (int x = Br.x; x <= xEnd; x++) {
                        for (int y = Br.y; y <= yEnd; y++) {
                            SpRect cand = {x, y, cur.w, cur.h};
                            if (!SpInside(FW, FH, cand)) continue;
                            SpRect ci = SpInner(cand);
                            if (!SpInnerValid(ci)) continue;
                            if (!SpInnerValid(ti)) continue;
                            if (!SpIntersect(ci, ti)) continue;
                            if (SpHitsPlacedInterior(p, out, floor, cand, i)) continue;
                            out.rooms[i] = cand;
                            placed = true;
                            break;
                        }
                        if (placed) break;
                    }
                    if (placed) break;
                }
                if (placed) break;
                // Shrink and retry; a room already at the minimum size that did not fit is a misfit
                if (cur.w <= minDim && cur.h <= minDim) {
                    issues.push_back({"layout", "layout: room " + R.id + " does not fit beside " + p.rooms[partner].id});
                    out.rooms[i] = SpRect{0, 0, 0, 0};
                    break;
                }
                if (cur.w > minDim) cur.w--;
                if (cur.h > minDim) cur.h--;
            }
        }
    }

    // Step 4: Door/Open/Gate links between placed rooms — must be adjacent or redundant for reachability.
    for (int li = 0; li < (int)p.links.size(); li++) {
        if (!SpIsDoorway(p.links[li].type)) continue;
        int ia = SpRoomIndex(p, p.links[li].a);
        int ib = SpRoomIndex(p, p.links[li].b);
        if (ia < 0 || ib < 0) continue;
        if (!SpPlaced(out.rooms[ia]) || !SpPlaced(out.rooms[ib])) continue;
        if (SpWallShared(out.rooms[ia], out.rooms[ib]) >= 1) continue;
        if (SpAllReachable(p, li)) continue;
        issues.push_back({"layout", "layout: link " + p.links[li].a + " " + p.links[li].b + " is not adjacent"});
    }

    // Step 5: Mirror in x (deterministic random coin flip)
    if (Unit(h) < 0.5f) {
        for (int i = 0; i < (int)out.rooms.size(); i++) {
            SpRect& r = out.rooms[i];
            if (!SpPlaced(r)) continue;
            r.x = FW - r.x - r.w;
        }
    }

    return out;
}

std::string StructPlan_Ascii(const StructPlan& p, const SpLayout& L, int floor) {
    const int W = p.footW / 2;
    const int H = p.footH / 2;
    std::string out((size_t)H * (W + 1), ' ');
    for (int y = 0; y < H; y++) out[(size_t)y * (W + 1) + (size_t)W] = '\n'; // each row ends in a newline

    for (int i = 0; i < (int)p.rooms.size(); i++) {
        if (p.rooms[i].floor != floor) continue;
        if (i >= (int)L.rooms.size()) continue;
        const SpRect& R = L.rooms[i];
        if (R.w <= 0 || R.h <= 0) continue;
        for (int x = R.x; x < R.x + R.w; x++) {
            for (int y = R.y; y < R.y + R.h; y++) {
                bool ring = (x == R.x || x == R.x + R.w - 1 || y == R.y || y == R.y + R.h - 1);
                out[(size_t)y * (W + 1) + (size_t)x] = ring ? '#' : '.';
            }
        }
    }

    return out;
}

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {

const char* kPlan = "plan 1\nname Test plan\nkind ruin\nbiomes Meadow\nstyle stone_brick oak_planks\nfootprint 16 16\nfloors 2\nroof none\nstory test \"layout test plan used by the checks\"\nroom a 0 8 8 entry\nroom b 0 8 8 hall\nroom c 1 8 8 sleeping\nlink outside a door\nlink a b open\nlink a c ladder\n";

StructPlan ParsePlan(const char* text) {
    StructPlan p;
    std::string err;
    EXPECT_TRUE(StructPlan_Parse(text, p, err)) << err;
    return p;
}

} // anonymous namespace

TEST(StructPlanLayout, Deterministic) {
    StructPlan p = ParsePlan(kPlan);
    std::vector<SpIssue> i1, i2;
    SpLayout L1 = StructPlan_Layout(p, 7u, SpLimits{}, i1);
    SpLayout L2 = StructPlan_Layout(p, 7u, SpLimits{}, i2);
    EXPECT_TRUE(i1.empty());
    EXPECT_TRUE(i2.empty());
    ASSERT_EQ(L1.rooms.size(), p.rooms.size());
    ASSERT_EQ(L2.rooms.size(), p.rooms.size());
    for (size_t i = 0; i < p.rooms.size(); i++) {
        EXPECT_EQ(L1.rooms[i].x, L2.rooms[i].x);
        EXPECT_EQ(L1.rooms[i].y, L2.rooms[i].y);
        EXPECT_EQ(L1.rooms[i].w, L2.rooms[i].w);
        EXPECT_EQ(L1.rooms[i].h, L2.rooms[i].h);
    }
}

TEST(StructPlanLayout, NoOverlap) {
    StructPlan p = ParsePlan(kPlan);
    std::vector<SpIssue> issues;
    SpLayout L = StructPlan_Layout(p, 7u, SpLimits{}, issues);
    int FW = p.footW / 2;
    int FH = p.footH / 2;
    for (size_t i = 0; i < L.rooms.size(); i++) {
        const SpRect& r = L.rooms[i];
        if (r.w > 0 || r.h > 0) {
            EXPECT_GE(r.x, 0);
            EXPECT_GE(r.y, 0);
            EXPECT_LE(r.x + r.w, FW + 1);
            EXPECT_LE(r.y + r.h, FH + 1);
        }
    }
    for (size_t i = 0; i < L.rooms.size(); i++) {
        for (size_t j = i + 1; j < L.rooms.size(); j++) {
            if (p.rooms[i].floor != p.rooms[j].floor) continue;
            if (!(L.rooms[i].w > 0 && L.rooms[i].h > 0)) continue;
            if (!(L.rooms[j].w > 0 && L.rooms[j].h > 0)) continue;
            SpRect ri = { L.rooms[i].x + 1, L.rooms[i].y + 1, L.rooms[i].w - 2, L.rooms[i].h - 2 };
            SpRect rj = { L.rooms[j].x + 1, L.rooms[j].y + 1, L.rooms[j].w - 2, L.rooms[j].h - 2 };
            bool intersects = ri.x < rj.x + rj.w && rj.x < ri.x + ri.w && ri.y < rj.y + rj.h && rj.y < ri.y + ri.h;
            EXPECT_FALSE(intersects) << "rooms " << p.rooms[i].id << " and " << p.rooms[j].id << " interiors overlap";
        }
    }
}

TEST(StructPlanLayout, Misfit) {
    const char* text = "plan 1\nname Test plan\nkind ruin\nbiomes Meadow\nstyle stone_brick oak_planks\nfootprint 8 8\nfloors 1\nroof none\nstory test \"layout test plan used by the checks\"\nroom a 0 8 8 entry\nroom b 0 8 8 hall\nlink outside a door\nlink a b door\n";
    StructPlan p = ParsePlan(text);
    std::vector<SpIssue> issues;
    StructPlan_Layout(p, 3u, SpLimits{}, issues);
    ASSERT_EQ(issues.size(), 1u);
    EXPECT_EQ(issues[0].validator, "layout");
    EXPECT_EQ(issues[0].message, "layout: room b does not fit beside a");
}

TEST(StructPlanLayout, LinkedAdjacent) {
    StructPlan p = ParsePlan(kPlan);
    std::vector<SpIssue> issues;
    SpLayout L = StructPlan_Layout(p, 7u, SpLimits{}, issues);
    ASSERT_TRUE(issues.empty());
    for (size_t li = 0; li < p.links.size(); li++) {
        SpLinkType t = p.links[li].type;
        if (t != SpLinkType::Door && t != SpLinkType::Open && t != SpLinkType::Gate) continue;
        if (p.links[li].a == "outside" || p.links[li].b == "outside") continue;
        int ia = -1, ib = -1;
        for (int i = 0; i < (int)p.rooms.size(); i++) {
            if (p.rooms[i].id == p.links[li].a) ia = i;
            if (p.rooms[i].id == p.links[li].b) ib = i;
        }
        ASSERT_GE(ia, 0);
        ASSERT_GE(ib, 0);
        const SpRect& a = L.rooms[ia];
        const SpRect& b = L.rooms[ib];
        ASSERT_TRUE(a.w > 0 && a.h > 0);
        ASSERT_TRUE(b.w > 0 && b.h > 0);
        EXPECT_TRUE(b.x == a.x + a.w || b.x + b.w == a.x || b.y == a.y + a.h || b.y + b.h == a.y);
        int shared;
        if (a.x + a.w == b.x || b.x + b.w == a.x)
            shared = std::min(a.y + a.h, b.y + b.h) - std::max(a.y, b.y);
        else if (a.y + a.h == b.y || b.y + b.h == a.y)
            shared = std::min(a.x + a.w, b.x + b.w) - std::max(a.x, b.x);
        else
            shared = 0;
        EXPECT_GE(shared, 1);
    }
}

TEST(StructPlanLayout, AsciiMarksWalls) {
    const char* text = "plan 1\nname Test plan\nkind ruin\nbiomes Meadow\nstyle stone_brick oak_planks\nfootprint 8 8\nfloors 1\nroof none\nstory test \"layout test plan used by the checks\"\nroom a 0 8 8 entry\nlink outside a door\n";
    StructPlan p = ParsePlan(text);
    std::vector<SpIssue> issues;
    SpLayout L = StructPlan_Layout(p, 3u, SpLimits{}, issues);
    ASSERT_TRUE(issues.empty());
    std::string s = StructPlan_Ascii(p, L, 0);
    ASSERT_EQ(s.size(), 20u);
    EXPECT_EQ(s.substr(0, 5), "####\n");
    EXPECT_EQ(s.substr(5, 5), "#..#\n");
    EXPECT_EQ(s.substr(10, 5), "#..#\n");
    EXPECT_EQ(s.substr(15, 5), "####\n");
}

#endif // RAYLIBGAME_UNIT_TESTS
