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
                if (cur.w <= minDim && cur.h <= minDim) {
                    issues.push_back({"layout", "layout: room " + R.id + " does not fit beside " + P_room.id});
                    out.rooms[i] = SpRect{0, 0, 0, 0};
                    break;
                }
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
                // Shrink and retry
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
                if (cur.w <= minDim && cur.h <= minDim) {
                    issues.push_back({"layout", "layout: room " + R.id + " does not fit beside " + p.rooms[partner].id});
                    out.rooms[i] = SpRect{0, 0, 0, 0};
                    break;
                }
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
                // Shrink and retry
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
