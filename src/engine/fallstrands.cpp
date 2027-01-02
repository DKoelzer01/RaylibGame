#include "fallstrands.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <tuple>

namespace fallstrands {
namespace {

constexpr float kGravity = 9.81f;
constexpr int kArc = 16; // samples of one step's fall, closer together at the lip

bool Wet(const s0snap::Drop& d) { return d.q > 0 && d.lipDepthM > 0; }
bool AlongY(uint8_t face) { return face == s0snap::kWest || face == s0snap::kEast; } // the lip runs along y
int Sign(uint8_t face) { return face == s0snap::kEast || face == s0snap::kNorth ? 1 : -1; }

using Drops = std::map<uint32_t, const s0snap::Drop*>; // by LipKey

Drops WetDrops(const s0snap::Snapshot& s) {
    Drops wet;
    for (const s0snap::Drop& d : s.drop)
        if (Wet(d)) wet[LipKey(d.i, d.j, d.face)] = &d;
    return wet;
}

// The column n beyond (i, j) the way the face looks; false: off the box.
bool Beyond(const s0snap::Snapshot& s, int i, int j, uint8_t face, int n, int& ci, int& cj) {
    ci = i + (AlongY(face) ? Sign(face) * n : 0);
    cj = j + (AlongY(face) ? 0 : Sign(face) * n);
    return ci >= 0 && cj >= 0 && ci < s.nx && cj < s.ny;
}

// The next step's drop under d: the first wet face downstream of its landing that stands no higher than the landing.
const s0snap::Drop* NextDrop(const s0snap::Snapshot& s, const Drops& wet, const s0snap::Drop& d) {
    for (int n = 0, ci, cj; n < kStepColumns && Beyond(s, d.li, d.lj, d.face, n, ci, cj); ++n) {
        const auto it = wet.find(LipKey(ci, cj, d.face));
        if (it != wet.end()) return it->second->lipBedM + it->second->lipDepthM <= d.landM + kStepTolM ? it->second : nullptr;
    }
    return nullptr;
}

// The drawn ground out from one lip face: per distance out, the highest inside the face's column. Not on its edges: a bank
// beside the fall stands there, and would throw the sheet out along it.
using Profile = std::array<float, (int)(kProfileM / kProfileStepM)>; // [k]: (k + 1) * kProfileStepM out

Profile Sample(const s0snap::Snapshot& s, const s0snap::Drop& d, float faceAt, float zLo, float zHi, const GroundAt& ground) {
    const bool alongY = AlongY(d.face);
    Profile top;
    top.fill(zLo);
    for (size_t k = 0; k < top.size(); ++k) {
        const float flow = faceAt + Sign(d.face) * (float)(k + 1) * kProfileStepM;
        for (float a : { 0.2f, 0.5f, 0.8f }) {
            const float along = ((alongY ? d.j : d.i) + a) * s.cellM;
            top[k] = std::max(top[k], alongY ? ground(flow, along, zLo, zHi) : ground(along, flow, zLo, zHi));
        }
        if (top[k] <= zLo + kProfileStepM) break; // under the foot: nothing further out counts (Out)
    }
    return top;
}

// How far out water at height z stands to be over that ground: to where it first drops under z, so that ground further on
// (a trench's other side) does not count.
float Out(const Profile& top, float z) {
    size_t k = 0;
    while (k < top.size() && top[k] > z) ++k;
    if (k == 0) return 0.0f;
    if (k == top.size()) return kProfileM;
    return (k + (top[k - 1] - z) / (top[k - 1] - top[k])) * kProfileStepM + kClearM;
}

// One lip face's water from the lip to the bottom.
struct Chain {
    uint8_t face = 0;
    int along = 0, across = 0; // the lip column: along the lip, and along the flow
    float lipZ = 0;
    Path path{};
    int i = 0, j = 0; // the top lip's column, and its water
    float depth = 0, velX = 0, velY = 0;
    std::vector<uint32_t> lips{};
};

// The polyline with the metres fallen: its first point, then kRows even steps of its length from its second point (the lip).
Path Resample(const std::vector<Point>& line) {
    std::vector<float> len(line.size(), 0), fallen(line.size(), 0);
    for (size_t k = 1; k < line.size(); ++k) {
        const float dz = line[k].z - line[k - 1].z;
        len[k] = len[k - 1] + std::hypot(line[k].flow - line[k - 1].flow, dz);
        fallen[k] = fallen[k - 1] + std::max(0.0f, -dz);
    }
    Path out;
    size_t k = 1;
    out[0] = { line[0].flow, line[0].z, 0.0f };
    for (int r = 1; r <= kRows; ++r) {
        const float at = len[1] + (len.back() - len[1]) * (r - 1) / (kRows - 1);
        while (k + 1 < line.size() && len[k] < at) ++k;
        const float span = len[k] - len[k - 1], f = span > 0 ? std::clamp((at - len[k - 1]) / span, 0.0f, 1.0f) : 0.0f;
        out[r] = { line[k - 1].flow + f * (line[k].flow - line[k - 1].flow), line[k - 1].z + f * (line[k].z - line[k - 1].z),
                   fallen[k - 1] + f * (fallen[k] - fallen[k - 1]) };
    }
    return out;
}

} // namespace

bool SlopeStep(const s0snap::Snapshot& s, int i, int j, int li, int lj) {
    const s0snap::Column& pool = s.at(li, lj);
    const float over = s.at(i, j).surfM - pool.surfM;
    if (!(pool.depthM >= kPoolM && over >= 0 && over <= kShortFallM)) return false;
    for (int n = 1; n <= kSlotColumns; ++n) {
        const int ci = li + (li - i) * n, cj = lj + (lj - j) * n;
        if (ci < 0 || cj < 0 || ci >= s.nx || cj >= s.ny) return false;
        const s0snap::Column& c = s.at(ci, cj);
        if (!(c.depthM > 0)) return false;
        if (c.surfM - pool.surfM > kBankM) return true;
    }
    return false;
}

std::set<uint32_t> Slopes(const s0snap::Snapshot& s) {
    const Drops wet = WetDrops(s);
    std::set<uint32_t> lower, out;
    for (const auto& [key, d] : wet)
        if (const s0snap::Drop* n = NextDrop(s, wet, *d)) lower.insert(LipKey(n->i, n->j, n->face));
    for (const auto& [key, d] : wet)
        if (!lower.count(key) && !NextDrop(s, wet, *d) && SlopeStep(s, d->i, d->j, d->li, d->lj)) out.insert(key);
    return out;
}

void Move(Landed& landed, int di, int dj, float cellM, int nx, int ny, int64_t tick) {
    const auto moved = [&](uint32_t key, uint32_t& to) {
        const int i = (int)(key & 0x3fffu) - di, j = (int)(key >> 14 & 0x3fffu) - dj, face = (int)(key >> 28);
        if (i < 0 || j < 0 || i >= nx || j >= ny) return false;
        to = LipKey(i, j, face);
        return true;
    };
    Landed out;
    for (auto& [key, fall] : landed) {
        uint32_t to = 0;
        bool keep = fall.tick <= tick && moved(key, to);
        for (uint32_t& lip : fall.lips) keep = keep && moved(lip, lip);
        if (!keep) continue;
        const float shift = (AlongY((uint8_t)(key >> 28)) ? di : dj) * cellM; // the path's flow is along the face's axis
        for (Point& p : fall.path) p.flow -= shift;
        out[to] = std::move(fall);
    }
    landed = std::move(out);
}

std::vector<Sheet> Build(const s0snap::Snapshot& s, const std::vector<int64_t>& groundUm, Landed& landed,
                         const std::vector<uint8_t>* only, const GroundAt* ground) {
    // water is drawn as drawn ground plus depth: what that adds to a height over the solver's bed of column (i, j)
    const auto lift = [&](int i, int j) {
        const s0snap::Column& c = s.at(i, j);
        return groundUm.empty() ? 0.0f : DrawnLift((float)groundUm[(size_t)j * s.nx + i] * 1e-6f, c.bedM, c.depthM);
    };
    const Drops wet = WetDrops(s);
    const std::set<uint32_t> slopes = Slopes(s);

    const auto Next = [&](const s0snap::Drop& d) { return NextDrop(s, wet, d); };
    // The water is at the bottom: it stands in the landing column and the ground does not step down again just beyond.
    const auto AtBottom = [&](const s0snap::Drop& d) {
        if (!(s.at(d.li, d.lj).depthM > 0)) return false;
        for (int n = 1, ci, cj; n <= kStepColumns && Beyond(s, d.li, d.lj, d.face, n, ci, cj); ++n) {
            const s0snap::Column& c = s.at(ci, cj);
            if (d.landM - (c.depthM > 0 ? c.surfM : c.bedM) > kDropStepM) return false;
        }
        return true;
    };

    std::map<uint32_t, bool> lower; // drops that are a lower step of another's path
    for (const auto& [key, d] : wet)
        if (const s0snap::Drop* n = Next(*d)) lower[LipKey(n->i, n->j, n->face)] = true;

    std::vector<Chain> chains;
    Landed now;
    for (const auto& [key, top] : wet) {
        if (lower.count(key)) continue;
        if (slopes.count(key)) continue; // (#6074)
        const int sign = Sign(top->face);
        const bool alongY = AlongY(top->face);
        std::vector<Point> line;
        const s0snap::Drop* d = top;
        const s0snap::Drop* last = top;
        std::vector<uint32_t> lips;
        for (; d; d = Next(*d)) {
            lips.push_back(LipKey(d->i, d->j, d->face));
            const float faceAt = ((alongY ? d->i : d->j) + (sign > 0 ? 1 : 0)) * s.cellM;
            const float lipZ = d->lipBedM + d->lipDepthM + lift(d->i, d->j);
            const float landZ = std::min(lipZ, d->landM + lift(d->li, d->lj));
            // (#6014) over the lip bent down as the surface is
            const float edgeZ = lipZ - LipBend(0, d->lipDepthM, s.cellM);
            const float footZ = std::min(edgeZ, landZ);
            if (line.empty()) line.push_back({ faceAt - sign * kOverlapM, lipZ - LipBend(kOverlapM, d->lipDepthM, s.cellM) });
            line.push_back({ faceAt, edgeZ });
            const s0snap::Drop* n = Next(*d); // the foot goes no further out than the next step's lip
            const float room = n ? sign * (((alongY ? n->i : n->j) + (sign > 0 ? 1 : 0)) * s.cellM - faceAt)
                                 : ground ? kProfileM : kWallRun * s.cellM;
            Profile wall{};
            if (ground && footZ < edgeZ) wall = Sample(s, *d, faceAt, footZ - kProfileStepM, lipZ, *ground);
            const auto depthAt = [&](int a) { return (edgeZ - footZ) * std::pow((float)a / kArc, 1.5f); };
            const float speed = std::max(TrialOn() ? kTrialLipMps : kLipMps, d->lipSpeed) /* (#6033) */;
            float lean = 0;
            for (int a = 1; a <= kArc; ++a) {
                const float fall = depthAt(a), t = edgeZ > footZ ? fall / (edgeZ - footZ) : 1.0f;
                const float thrown = std::min(kMaxLeanM, speed * std::sqrt(2 * fall / kGravity));
                // kWallRun out in proportion on the way down, and further where the profile says so: down to the next sample's
                // height, so that the segment to it clears a corner. Never closer: the profile alone left the foot of a
                // window fall behind its drawn wall (capture s0edges-window-41).
                float need = thrown * (1.0f - t) + kWallRun * s.cellM * t;
                if (ground && footZ < edgeZ) need = std::max(need, Out(wall, edgeZ - depthAt(std::min(a + 1, kArc))));
                lean = std::max(lean, need); // never back in under the water above
                const float flow = faceAt + sign * std::min(lean, room);
                // (#6014) Never run the foot over dry ground between the lip and the pool: a flat row lying on the
                // grass past the dry column's edge. Stop before the first sample over a dry column (not the
                // landing column) whose ground the sample would lie on. Wet columns keep the wall run.
                const int ci = alongY ? (int)std::floor(flow / s.cellM) : d->i;
                const int cj = alongY ? d->j : (int)std::floor(flow / s.cellM);
                if (ci >= 0 && cj >= 0 && ci < s.nx && cj < s.ny && (ci != d->li || cj != d->lj) &&
                    s.at(ci, cj).depthM <= 0 && edgeZ - fall <= s.at(ci, cj).bedM + lift(ci, cj))
                    break;
                line.push_back({ flow, edgeZ - fall });
            }
            last = d;
        }
        const auto was = landed.find(key);
        if (AtBottom(*last)) now[key] = { s.tick, Resample(line), lips };
        else if (was != landed.end() && s.tick - was->second.tick <= kHoldTicks) now[key] = was->second;
        else continue;
        if (only && !(*only)[(size_t)top->j * s.nx + top->i]) continue; // not drawn, but still landed
        const Path& path = now[key].path;
        const s0snap::Column& water = s.at(top->i, top->j);
        chains.push_back({ top->face, alongY ? top->j : top->i, alongY ? top->i : top->j, path[0].z, path,
                           top->i, top->j, top->lipDepthM, water.velX, water.velY, now[key].lips });
    }
    landed = std::move(now);

    std::sort(chains.begin(), chains.end(), [](const Chain& a, const Chain& b) {
        return std::tie(a.face, a.along, a.across) < std::tie(b.face, b.along, b.across);
    });
    std::vector<std::vector<const Chain*>> runs;
    for (const Chain& c : chains) {
        const auto joins = [&](const std::vector<const Chain*>& run) {
            const Chain& a = *run.back();
            return a.face == c.face && c.along == a.along + 1 && std::abs(c.across - a.across) <= 1 &&
                   std::fabs(c.lipZ - a.lipZ) <= kRunM;
        };
        const auto it = std::find_if(runs.begin(), runs.end(), joins);
        if (it != runs.end()) it->push_back(&c);
        else runs.push_back({ &c });
    }

    std::vector<Sheet> out;
    for (const auto& run : runs) {
        const int n = (int)run.size();
        const bool alongY = AlongY(run[0]->face);
        Sheet sh;
        sh.face = run[0]->face;
        sh.faces = n;
        sh.widthM = n * s.cellM;
        for (int r = 0; r <= kRows; ++r)
            for (int k = 0; k <= n; ++k) {
                // the edge between two faces takes their mean; the sheet's own edges are its outer faces'
                const Point& a = run[std::max(0, k - 1)]->path[r];
                const Point& b = run[std::min(n - 1, k)]->path[r];
                const float along = (run[0]->along + k) * s.cellM, flow = 0.5f * (a.flow + b.flow), z = 0.5f * (a.z + b.z);
                sh.v.push_back(alongY ? Vertex{ flow, along, z } : Vertex{ along, flow, z });
                sh.fallen.push_back(0.5f * (a.fallen + b.fallen));
            }
        for (int k = 0; k <= n; ++k) {
            const Chain& a = *run[std::max(0, k - 1)];
            const Chain& b = *run[std::min(n - 1, k)];
            sh.depth.push_back(0.5f * (a.depth + b.depth));
            sh.velX.push_back(0.5f * (a.velX + b.velX));
            sh.velY.push_back(0.5f * (a.velY + b.velY));
        }
        for (const Chain* chain : run) {
            sh.lipColumn.push_back({ chain->i, chain->j });
            sh.lips.insert(sh.lips.end(), chain->lips.begin(), chain->lips.end());
        }
        for (float out_ : kBandAtM)
            for (int k = 0; k <= n; ++k) {
                const Vertex& v = sh.v[(size_t)kRows * (n + 1) + k];
                const float flow = (alongY ? v.x : v.y) + Sign(sh.face) * out_, along = alongY ? v.y : v.x;
                const int f = (int)std::floor(flow / s.cellM);
                float z = v.z;
                for (float da : { -0.5f, 0.5f }) { // both columns at this edge
                    const int a = (int)std::floor(along / s.cellM + da);
                    const int i = alongY ? f : a, j = alongY ? a : f;
                    if (i < 0 || j < 0 || i >= s.nx || j >= s.ny || s.at(i, j).depthM <= 0) continue;
                    const float surf = s.at(i, j).surfM + lift(i, j);
                    if (surf <= v.z + kBandRiseM) z = std::max(z, surf);
                }
                sh.band.push_back(z);
            }
        // Normals from each column edge's path: up where it runs level, downstream where it hangs.
        const int sign = Sign(sh.face);
        for (int r = 0; r <= kRows; ++r)
            for (int k = 0; k <= n; ++k) {
                const Vertex& a = sh.v[(size_t)std::max(0, r - 1) * (n + 1) + k];
                const Vertex& b = sh.v[(size_t)std::min(kRows, r + 1) * (n + 1) + k];
                const float ahead = sign * (alongY ? b.x - a.x : b.y - a.y), rise = b.z - a.z, len = std::hypot(ahead, rise);
                const float out_ = len > 0 ? -rise / len * sign : 0.0f, up = len > 0 ? ahead / len : 1.0f;
                sh.n.push_back(alongY ? Vertex{ out_, 0.0f, up } : Vertex{ 0.0f, out_, up });
            }
        for (int k = 0; k <= n; ++k) {
            const size_t foot = (size_t)kRows * (n + 1) + k;
            sh.dropM += sh.fallen[foot] / (n + 1);
            sh.foot.x += sh.v[foot].x / (n + 1);
            sh.foot.y += sh.v[foot].y / (n + 1);
            sh.foot.z += sh.v[foot].z / (n + 1);
        }
        out.push_back(std::move(sh));
    }
    // (#6033) Along a lip that runs diagonally every column drops over two faces: one of the two is a long run and the
    // other comes out as sheets one column wide. Those kept the old look, as straight strips, lines and ribbons in and
    // beside the trial's streams. Only a sheet at right angles to the trial sheet is such a side face: one facing back
    // the opposite way (a spill through a notch behind the fall) is a fall of its own.
    for (Sheet& sh : out) {
        if (!TrialOn() || sh.widthM >= kTrialMinWidthM) continue;
        const auto [i, j] = sh.lipColumn[0];
        const float z = sh.v[(size_t)sh.faces + 1].z;
        sh.covered = std::any_of(out.begin(), out.end(), [&](const Sheet& by) {
            if (!TrialSheet(by) || AlongY(by.face) == AlongY(sh.face)) return false;
            for (int k = 0; k < by.faces; ++k)
                if (std::abs(by.lipColumn[k].first - i) <= 1 && std::abs(by.lipColumn[k].second - j) <= 1 &&
                    std::fabs(by.v[(size_t)by.faces + 1 + k].z - z) <= kRunM)
                    return true;
            return false;
        });
    }
    return out;
}

std::vector<Sheet> TrickleSheets(const s0snap::Snapshot& s, const std::vector<int64_t>& groundUm,
                                 const GroundAt* /*ground*/, const std::vector<uint8_t>* only,
                                 int originX, int originY) {
    if (!TrialOn()) return {};
    const auto lift = [&](int i, int j) {
        const s0snap::Column& c = s.at(i, j);
        return groundUm.empty() ? 0.0f : DrawnLift((float)groundUm[(size_t)j * s.nx + i] * 1e-6f, c.bedM, c.depthM);
    };
    // (#6782) Group neighbouring lips into one streak per lip instead of one sheet per drop.
    struct Cand { const s0snap::Drop* d; int across, along; float lipZ; };
    std::vector<Cand> cands;
    for (const s0snap::Drop& d : s.trickle) {
        if (!Wet(d) || !(d.q < kTrickleLimitQ) || !(s.at(d.li, d.lj).depthM > 0)) continue;
        if (SlopeStep(s, d.i, d.j, d.li, d.lj)) continue;
        if (only && !(*only)[(size_t)d.j * s.nx + d.i]) continue;
        bool bottom = true;
        for (int n = 1, ci, cj; n <= kStepColumns && Beyond(s, d.li, d.lj, d.face, n, ci, cj); ++n) {
            const s0snap::Column& c = s.at(ci, cj);
            if (d.landM - (c.depthM > 0 ? c.surfM : c.bedM) > kDropStepM) { bottom = false; break; }
        }
        if (!bottom) continue;
        const bool alongY = AlongY(d.face);
        cands.push_back({ &d, alongY ? (int)d.i : (int)d.j, alongY ? (int)d.j : (int)d.i, d.lipBedM + d.lipDepthM });
    }
    std::sort(cands.begin(), cands.end(), [](const Cand& a, const Cand& b) {
        return std::tie(a.d->face, a.across, a.along, a.d->i, a.d->j) < std::tie(b.d->face, b.across, b.along, b.d->i, b.d->j);
    });
    // Union-find over adjacent lips: neighbours in along/across, within kRunM in lip height and landing height,
    // so diagonal lips group alike instead of depending on the sort order's chain.
    std::vector<int> parent(cands.size());
    for (size_t k = 0; k < parent.size(); ++k) parent[k] = (int)k;
    auto findRoot = [&](int x) {
        while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; }
        return x;
    };
    for (size_t a = 0; a < cands.size(); ++a)
        for (size_t b = a + 1; b < cands.size(); ++b) {
            const Cand& ca = cands[a], &cb = cands[b];
            if (ca.d->face != cb.d->face || std::abs(ca.along - cb.along) > 1 || std::abs(ca.across - cb.across) > 1 ||
                std::fabs(ca.lipZ - cb.lipZ) > kRunM || std::fabs(ca.d->landM - cb.d->landM) > kRunM) continue;
            const int ra = findRoot((int)a), rb = findRoot((int)b);
            if (ra != rb) parent[ra] = rb;
        }
    std::vector<std::vector<Cand>> groups; // cands is already in sorted order, so groups emit in that order
    {
        std::map<int, size_t> byRoot;
        for (size_t k = 0; k < cands.size(); ++k) {
            const int r = findRoot((int)k);
            auto [it, inserted] = byRoot.emplace(r, groups.size());
            if (inserted) groups.push_back({});
            groups[it->second].push_back(cands[k]);
        }
    }
    for (std::vector<Cand>& group : groups) // members in (along, across, i, j) order, runs partition this order
        std::sort(group.begin(), group.end(), [](const Cand& a, const Cand& b) {
            return std::tie(a.along, a.across, a.d->i, a.d->j) < std::tie(b.along, b.across, b.d->i, b.d->j);
        });
    auto hashOf = [&](const s0snap::Drop& fd, int idx) -> uint32_t { // world columns: origin + local i/j
        uint32_t h = (uint32_t(originX + fd.i) * 73856093u) ^ (uint32_t(originY + fd.j) * 19349663u) ^ (uint32_t(fd.face) * 83492791u) ^
                     (uint32_t(idx) * 2971215073u) ^ 0x9E3779B9u;
        h *= 0x85EBCA6Bu; h ^= h >> 13; h *= 0xC2B2AE35u; h ^= h >> 16;
        return h;
    };
    auto fracOf = [&](const s0snap::Drop& fd, int idx) { return (hashOf(fd, idx) >> 8) * (1.0f / 16777216.0f); };
    std::vector<Sheet> out;
    for (const std::vector<Cand>& group : groups) {
    const int count = group.size() >= 3 ? 2 : 1;
    for (int idx = 0; idx < count; ++idx) {
        // Contiguous runs of the sorted members, sizes differing by at most 1; each run anchors on its own first member.
        const int lo = (int)((size_t)idx * group.size() / (size_t)count);
        const int hi = (int)((size_t)(idx + 1) * group.size() / (size_t)count);
        const std::vector<Cand> run(group.begin() + lo, group.begin() + hi);
        const s0snap::Drop& d = *run.front().d;
        const int sign = Sign(d.face);
        const bool alongY = AlongY(d.face);
        const float faceAt = ((alongY ? d.i : d.j) + (sign > 0 ? 1 : 0)) * s.cellM;
        const float lipZ = d.lipBedM + d.lipDepthM + lift(d.i, d.j);
        const float landZ = std::min(lipZ, d.landM + lift(d.li, d.lj));
        const float edgeZ = lipZ - LipBend(0, d.lipDepthM, s.cellM);
        const float footZ = std::min(edgeZ, landZ);
        std::vector<Point> line;
        line.push_back({ faceAt - sign * kOverlapM, lipZ - LipBend(kOverlapM, d.lipDepthM, s.cellM) });
        line.push_back({ faceAt, edgeZ });
        float lean = 0;
        for (int a = 1; a <= kArc; ++a) {
            const float fall = (edgeZ - footZ) * std::pow((float)a / kArc, 1.5f);
            const float t = edgeZ > footZ ? fall / (edgeZ - footZ) : 1.0f;
            const float thrown = std::min(kMaxLeanM, std::max(kTrialLipMps, d.lipSpeed) * std::sqrt(2 * fall / kGravity));
            lean = std::max(lean, thrown * (1 - t) + kWallRun * s.cellM * t); // never back in under the water above
            line.push_back({ faceAt + sign * std::min(lean, kWallRun * s.cellM), edgeZ - fall });
        }
        const Path path = Resample(line);
        Sheet sh;
        sh.faces = 1;
        sh.face = d.face;
        float meanQ = 0;
        for (const Cand& m : run) meanQ += m.d->q;
        meanQ /= (float)run.size();
        if (run.size() == 1) {
            // (#6782) Fade the hashed factor (0.8-1.2) to 1 as q approaches kTrickleLimitQ, so the width
            // reaches one cell continuously instead of jumping when the streak joins the normal fall.
            const float fade = std::clamp(1.0f - d.q / kTrickleLimitQ, 0.0f, 1.0f);
            sh.widthM = std::clamp(StreakWidthM(d.q, s.cellM) * (1.0f + (0.4f * fracOf(d, idx) - 0.2f) * fade), 0.0f, s.cellM);
        } else {
            sh.widthM = std::clamp(StreakWidthM(meanQ, s.cellM), 0.0f, s.cellM);
        }
        for (const Cand& m : run) { sh.lips.push_back(LipKey(m.d->i, m.d->j, m.d->face)); sh.lipColumn.push_back({ (int)m.d->i, (int)m.d->j }); }
        float meanDepth = 0, Qtot = 0; // m^3/s: each member's q (m^2/s) over its own widthM (m)
        for (const Cand& m : run) {
            meanDepth += m.d->lipDepthM;
            Qtot += m.d->q * (m.d->widthM > 0 ? m.d->widthM : s.cellM);
        }
        meanDepth /= (float)run.size();
        const float speed = (Qtot / std::max(sh.widthM, 1e-3f)) / std::max(meanDepth, 1e-3f); // m/s along the face: per-metre flow for this streak's own width
        const s0snap::Column& water = s.at(d.i, d.j);
        const float anchorVel = alongY ? water.velX : water.velY;
        const float velSign = anchorVel == 0 ? 1.0f : (anchorVel > 0 ? 1.0f : -1.0f);
        sh.depth = { meanDepth, meanDepth };
        if (alongY) { // S0ColumnFlowOf reads velX for West/East faces, velY otherwise
            sh.velX = { velSign * speed, velSign * speed };
            sh.velY = { 0.0f, 0.0f };
        } else {
            sh.velX = { 0.0f, 0.0f };
            sh.velY = { velSign * speed, velSign * speed };
        }
        float centre, spanLo, spanHi;
        if (group.size() == 1) {
            spanLo = (float)(alongY ? d.j : d.i) * s.cellM;
            spanHi = spanLo + s.cellM;
            centre = spanHi - spanLo <= sh.widthM ? (spanLo + spanHi) / 2
                : spanLo + sh.widthM / 2 + fracOf(d, idx + 1) * std::max(0.0f, (spanHi - spanLo) - sh.widthM);
        } else {
            const float loSpan = (float)group.front().along * s.cellM, hiSpan = (float)(group.back().along + 1) * s.cellM;
            const float subSpan = (hiSpan - loSpan) / (float)count;
            spanLo = loSpan + idx * subSpan;
            spanHi = spanLo + subSpan;
            centre = subSpan <= sh.widthM ? spanLo + subSpan / 2 : spanLo + sh.widthM / 2 + fracOf(d, idx + 1) * std::max(0.0f, subSpan - sh.widthM);
        }
        const uint32_t h2 = hashOf(d, idx + 100);
        for (int r = 0; r <= kRows; ++r) {
            float shift = 0;
            if (r > 1) {
                const float t = (float)(r - 1) / (float)(kRows - 1);
                shift = 0.15f * s.cellM * t * std::sin(6.2831853f * (t * (1.0f + float(h2 % 2)) + fracOf(d, idx + 100)));
                const float loShift = spanLo - (centre - sh.widthM / 2), hiShift = spanHi - (centre + sh.widthM / 2);
                shift = loShift <= hiShift ? std::clamp(shift, loShift, hiShift) : 0.0f;
            }
            for (int k = 0; k <= 1; ++k) {
                const float along = centre - sh.widthM / 2 + k * sh.widthM + shift;
                sh.v.push_back(alongY ? Vertex{ path[r].flow, along, path[r].z } : Vertex{ along, path[r].flow, path[r].z });
                sh.fallen.push_back(path[r].fallen);
            }
        }
        for (float out_ : kBandAtM)
            for (int k = 0; k <= 1; ++k) {
                const Vertex& v = sh.v[(size_t)kRows * 2 + k];
                const float flow = (alongY ? v.x : v.y) + sign * out_, along = alongY ? v.y : v.x;
                const int f = (int)std::floor(flow / s.cellM);
                float z = v.z;
                for (float da : { -0.5f, 0.5f }) {
                    const int a = (int)std::floor(along / s.cellM + da);
                    const int i = alongY ? f : a, j = alongY ? a : f;
                    if (i < 0 || j < 0 || i >= s.nx || j >= s.ny || s.at(i, j).depthM <= 0) continue;
                    const float surf = s.at(i, j).surfM + lift(i, j);
                    if (surf <= v.z + kBandRiseM) z = std::max(z, surf);
                }
                sh.band.push_back(z);
            }
        for (int r = 0; r <= kRows; ++r)
            for (int k = 0; k <= 1; ++k) {
                const Vertex& a = sh.v[(size_t)std::max(0, r - 1) * 2 + k];
                const Vertex& b = sh.v[(size_t)std::min(kRows, r + 1) * 2 + k];
                const float ahead = sign * (alongY ? b.x - a.x : b.y - a.y), rise = b.z - a.z, len = std::hypot(ahead, rise);
                const float out_ = len > 0 ? -rise / len * sign : 0.0f, up = len > 0 ? ahead / len : 1.0f;
                sh.n.push_back(alongY ? Vertex{ out_, 0.0f, up } : Vertex{ 0.0f, out_, up });
            }
        for (int k = 0; k <= 1; ++k) {
            const size_t foot = (size_t)kRows * 2 + k;
            sh.dropM += sh.fallen[foot] / 2;
            sh.foot.x += sh.v[foot].x / 2;
            sh.foot.y += sh.v[foot].y / 2;
            sh.foot.z += sh.v[foot].z / 2;
        }
        out.push_back(std::move(sh));
    }
    }
    return out;
}

} // namespace fallstrands

#ifdef RAYLIBGAME_UNIT_TESTS
#include <gtest/gtest.h>

namespace {

std::vector<fallstrands::Sheet> Fresh(const s0snap::Snapshot& s, const std::vector<int64_t>& groundUm = {}) {
    fallstrands::Landed landed;
    return fallstrands::Build(s, groundUm, landed);
}

void SetColumn(s0snap::Snapshot& s, int i, int j, float bed, float depth) {
    s0snap::Column& c = s.col[(size_t)j * s.nx + i];
    c.bedM = bed;
    c.depthM = depth;
    c.surfM = depth > 0 ? bed + depth : NAN;
}

void AddDrop(s0snap::Snapshot& s, int i, int j) {
    s0snap::Drop d;
    d.i = (uint16_t)i; d.j = (uint16_t)j; d.li = (uint16_t)(i - 1); d.lj = (uint16_t)j;
    d.face = s0snap::kWest;
    d.lipBedM = s.at(i, j).bedM;
    d.lipDepthM = s.at(i, j).depthM;
    d.q = 0.2f;
    d.lipSpeed = 0.5f;
    d.landM = s.at(d.li, d.lj).depthM > 0 ? s.at(d.li, d.lj).surfM : s.at(d.li, d.lj).bedM;
    s.drop.push_back(d);
}

// Westward flow over two steps, 3 rows: the river on a bed at 10 m (i >= 10), a step at 6 m (i = 8, 9), a pool 2 m deep
// (i < 8). The water has reached `rows` rows of the step, but has not left it.
s0snap::Snapshot TwoSteps(int rows = 3) {
    s0snap::Snapshot s;
    s.nx = 16; s.ny = 3; s.nz = 16; s.cellM = 1;
    s.col.resize((size_t)s.nx * s.ny);
    for (int j = 0; j < s.ny; ++j)
        for (int i = 0; i < s.nx; ++i)
            SetColumn(s, i, j, i >= 10 ? 10.0f : i >= 8 ? 6.0f : 0.0f, i >= 10 ? 0.5f : i >= 8 ? (j < rows ? 0.3f : 0.0f) : 2.0f);
    for (int j = 0; j < s.ny; ++j) AddDrop(s, 10, j);
    return s;
}

} // namespace

TEST(FallStrands, OneSheetPerRunOfWetFaces) {
    s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    auto sheets = Fresh(s);
    ASSERT_EQ(sheets.size(), 1u);
    EXPECT_EQ(sheets[0].faces, 13);
    EXPECT_FLOAT_EQ(sheets[0].widthM, 13.0f);
    EXPECT_FLOAT_EQ(sheets[0].v[0].y, 58.0f);
    EXPECT_FLOAT_EQ(sheets[0].v[13].y, 71.0f); // never wider than the faces
    s.drop[3].q = 0;                            // a dry face splits the run
    sheets = Fresh(s);
    ASSERT_EQ(sheets.size(), 2u);
    EXPECT_EQ(sheets[0].faces, 3);
    EXPECT_EQ(sheets[1].faces, 9);
    EXPECT_FLOAT_EQ(sheets[0].v[3].y, (float)s.drop[3].j);
    EXPECT_FLOAT_EQ(sheets[1].v[0].y, (float)s.drop[3].j + 1);
}

TEST(FallStrands, StreakWidthGrowsAndMeetsTheFaceAtTheTrickleLimit) {
    EXPECT_FLOAT_EQ(fallstrands::StreakWidthM(0.05f, 1.0f), 1.0f);
    EXPECT_FLOAT_EQ(fallstrands::StreakWidthM(0.0f, 1.0f), fallstrands::kStreakMinShare);
    EXPECT_LT(fallstrands::StreakWidthM(0.049f, 1.0f), 1.0f);
    EXPECT_GT(fallstrands::StreakWidthM(0.049f, 1.0f), fallstrands::StreakWidthM(0.01f, 1.0f));
    EXPECT_GT(fallstrands::StreakWidthM(0.01f, 1.0f), fallstrands::StreakWidthM(0.001f, 1.0f));
    EXPECT_NEAR(fallstrands::StreakWidthM(0.0499f, 1.0f), 1.0f, 0.02f); // continuous at the limit
}

TEST(FallStrands, WidthIsTheWetFacesWhateverTheFlow) {
    s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    for (s0snap::Drop& d : s.drop) d.q = 0.001f;
    EXPECT_FLOAT_EQ(Fresh(s).at(0).widthM, 13.0f);
    for (s0snap::Drop& d : s.drop) d.q = 3.0f;
    EXPECT_FLOAT_EQ(Fresh(s).at(0).widthM, 13.0f);
}

TEST(FallStrands, TheSheetStartsBehindTheLipAndEndsOnThePool) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot(); // lip face x = 80, flowing west, from 19.2 m to 12.8 m
    const auto sheets = Fresh(s);
    const fallstrands::Sheet& sh = sheets.at(0);
    EXPECT_FLOAT_EQ(sh.v[0].x, 80.0f + fallstrands::kOverlapM);
    const float top = s.drop[0].lipBedM + s.drop[0].lipDepthM;
    EXPECT_FLOAT_EQ(sh.v[0].z, top - fallstrands::LipBend(fallstrands::kOverlapM, s.drop[0].lipDepthM, s.cellM));
    EXPECT_FLOAT_EQ(sh.foot.z, s.drop[0].landM);
    EXPECT_NEAR(sh.foot.x, 80.0f - fallstrands::kWallRun, 1e-4f);
    EXPECT_NEAR(sh.dropM, sh.v[0].z - sh.foot.z, 0.05f);
    for (int r = 1; r <= fallstrands::kRows; ++r) EXPECT_GE(sh.fallen[r * 14], sh.fallen[(r - 1) * 14]) << r;
}

// (#5985) The drawn ground slopes out about a column from the face: the sheet stays over it all the way down.
TEST(FallStrands, TheSheetStandsOutOverTheGroundsSlope) {
    s0snap::Snapshot s = s0snap::BuildMockSnapshot(); // flowing west over x = 80
    for (float speed : { 0.0f, 4.0f }) {
        for (s0snap::Drop& d : s.drop) d.lipSpeed = speed;
        const fallstrands::Sheet sh = Fresh(s).at(0);
        const float top = sh.v[(size_t)sh.faces + 1].z;
        for (int r = 2; r <= fallstrands::kRows; ++r) {
            const fallstrands::Vertex& v = sh.v[(size_t)r * (sh.faces + 1)];
            EXPECT_GE(80.0f - v.x, (top - v.z) / (top - sh.foot.z) - 1e-3f) << speed << " " << r; // a column over the fall
        }
    }
}

// (#6014) The drawn wall under the mock's lip (x = 80, flowing west) by its distance out: every point of every segment of
// the sheet stays outside it.
void ExpectOverGround(float (*height)(float out, float lip, float pool)) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    const float lip = s.drop[0].lipBedM, pool = s.drop[0].landM;
    const fallstrands::GroundAt ground = [&](float x, float, float zLo, float zHi) { return std::clamp(height(80.0f - x, lip, pool), zLo, zHi); };
    fallstrands::Landed landed;
    const auto sheets = fallstrands::Build(s, {}, landed, nullptr, &ground);
    ASSERT_EQ(sheets.size(), 1u);
    const fallstrands::Sheet& sh = sheets[0];
    const int w = sh.faces + 1;
    for (int r = 2; r <= fallstrands::kRows; ++r)
        for (int q = 0; q <= 8; ++q) {
            const fallstrands::Vertex &a = sh.v[(size_t)(r - 1) * w], &b = sh.v[(size_t)r * w];
            const float out = 80.0f - (a.x + (b.x - a.x) * q / 8), z = a.z + (b.z - a.z) * q / 8;
            if (out > 1e-3f && z > pool + 0.01f) EXPECT_LE(height(out, lip, pool), z + 0.03f) << r << " " << q << " out " << out;
        }
}

TEST(FallStrands, TheSheetFollowsAWallSlopingFarOut) {
    // 2 m out at the foot, over twice kWallRun's measured slope
    ExpectOverGround([](float out, float lip, float pool) { return lip - (lip - pool + 0.5f) * std::max(0.0f, out) / 2.0f; });
}

TEST(FallStrands, TheSheetGoesOverABulgingWall) {
    // a ledge standing 1.5 m out half way down
    ExpectOverGround([](float out, float lip, float pool) { return out <= 0.2f ? lip : out <= 1.5f ? 0.5f * (lip + pool) : pool - 1.0f; });
}

TEST(FallStrands, ATrenchsFarSideDoesNotPushTheSheetOut) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    const float pool = s.drop[0].landM;
    // a sheer face, and the far side of a trench 2 m out
    const fallstrands::GroundAt ground = [&](float x, float, float zLo, float zHi) {
        const float out = 80.0f - x;
        return std::clamp(out < 0.1f || out > 2.0f ? 100.0f : pool - 1.0f, zLo, zHi);
    };
    fallstrands::Landed landed;
    const auto sheets = fallstrands::Build(s, {}, landed, nullptr, &ground);
    EXPECT_NEAR(80.0f - sheets.at(0).foot.x, fallstrands::kWallRun, 1e-4f);
}

TEST(FallStrands, ASideBankDoesNotPushTheSheetOut) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    const float pool = s.drop[0].landM;
    const fallstrands::Sheet was = Fresh(s).at(0);
    const float y0 = was.v[0].y, y1 = was.v[(size_t)was.faces].y; // the outer edges of the lip columns
    // a sheer face, with a bank over the lip's height on both sides of the fall, running out along it
    const fallstrands::GroundAt ground = [&](float x, float y, float zLo, float zHi) {
        const bool bank = y < y0 + 0.01f || y > y1 - 0.01f;
        return std::clamp(bank || 80.0f - x < 0.1f ? 100.0f : pool - 1.0f, zLo, zHi);
    };
    fallstrands::Landed landed;
    const fallstrands::Sheet sh = fallstrands::Build(s, {}, landed, nullptr, &ground).at(0);
    for (const fallstrands::Vertex& v : sh.v) EXPECT_LE(80.0f - v.x, fallstrands::kWallRun + 1e-4f);
}

TEST(FallStrands, TheFoamBandLiesOnAPoolStandingOverTheFoot) {
    s0snap::Snapshot s = s0snap::BuildMockSnapshot(); // flowing west over x = 80
    const fallstrands::Sheet was = Fresh(s).at(0);
    const size_t w = (size_t)was.faces + 1;
    ASSERT_EQ(was.band.size(), w * fallstrands::kBandAtM.size());
    for (int j = 0; j < s.ny; ++j)
        for (int i = 70; i < 79; ++i)
            if (s0snap::Column& c = s.col[(size_t)j * s.nx + i]; c.depthM > 0) c.surfM += 0.3f; // the pool stands up there
    const fallstrands::Sheet sh = Fresh(s).at(0);
    const size_t q = 2 * w + w / 2; // the row 1.1 m out, mid sheet
    EXPECT_NEAR(sh.band[q] - was.band[q], 0.3f, 0.01f);
    EXPECT_GE(sh.band[w / 2], sh.foot.z - 1e-4f); // never under the foot
}

TEST(FallStrands, TheLipBendsDownOverTheLastMetres) {
    EXPECT_FLOAT_EQ(fallstrands::LipBend(0.0f, 0.2f, 1.0f), 0.1f); // half the depth
    EXPECT_FLOAT_EQ(fallstrands::LipBend(0.0f, 3.0f, 1.0f), fallstrands::kBendMaxM);
    EXPECT_FLOAT_EQ(fallstrands::LipBend(1.0f, 0.2f, 1.0f), 0.025f);
    EXPECT_FLOAT_EQ(fallstrands::LipBend(0.5f, 0.2f, 1.0f), 0.0625f); // linear between columns, as the surface's quads
    EXPECT_FLOAT_EQ(fallstrands::LipBend(fallstrands::kBendM, 0.2f, 1.0f), 0.0f);
    EXPECT_FLOAT_EQ(fallstrands::LipBend(9.0f, 0.2f, 1.0f), 0.0f);
}

TEST(FallStrands, TheSheetsLipRowAndItsNormals) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot(); // flowing west over x = 80
    const auto sheets = Fresh(s);
    const fallstrands::Sheet& sh = sheets.at(0);
    ASSERT_EQ(sh.n.size(), sh.v.size());
    ASSERT_EQ(sh.lipColumn.size(), 13u);
    EXPECT_EQ(sh.lips.size(), 13u);
    const int w = sh.faces + 1;
    for (int k = 0; k < w; ++k) {
        EXPECT_FLOAT_EQ(sh.v[w + k].x, 80.0f) << k; // row 1 is the lip itself
        EXPECT_FLOAT_EQ(sh.v[w + k].z, s.drop[0].lipBedM + s.drop[0].lipDepthM - 0.1f) << k;
        EXPECT_GT(sh.n[k].z, 0.9f) << k; // on the river: up
        const fallstrands::Vertex& low = sh.n[(size_t)(fallstrands::kRows / 2) * w + k];
        EXPECT_LT(low.x, -0.9f) << k; // hanging: downstream
    }
}

TEST(FallStrands, TwoStepsAreOneSheetWithNoGap) {
    s0snap::Snapshot s = TwoSteps();
    for (int j = 0; j < 3; ++j) AddDrop(s, 8, j);
    const auto sheets = Fresh(s);
    ASSERT_EQ(sheets.size(), 1u);
    const fallstrands::Sheet& sh = sheets[0];
    EXPECT_EQ(sh.faces, 3);
    EXPECT_FLOAT_EQ(sh.v[0].z, 10.5f - fallstrands::LipBend(fallstrands::kOverlapM, 0.5f, 1.0f));
    EXPECT_FLOAT_EQ(sh.foot.z, 2.0f);
    EXPECT_NEAR(sh.dropM, 10.5f - 2.0f, 0.2f);
    bool onStep = false; // two rows running along the step, between its lip's edge and its water
    for (int r = 1; r <= fallstrands::kRows; ++r) {
        const fallstrands::Vertex &a = sh.v[(r - 1) * 4], &b = sh.v[r * 4];
        EXPECT_LT(std::hypot(b.x - a.x, b.z - a.z), 1.0f) << r; // unbroken
        onStep |= std::min(a.z, b.z) > 6.1f && std::max(a.z, b.z) < 6.35f;
    }
    EXPECT_TRUE(onStep);
}

TEST(FallStrands, NothingIsDrawnUntilTheWaterReachesTheBottom) {
    s0snap::Snapshot s = TwoSteps(0); // the step still dry
    EXPECT_TRUE(Fresh(s).empty());
    s = TwoSteps(); // water on the step, not over its edge
    EXPECT_TRUE(Fresh(s).empty());
    AddDrop(s, 8, 1); // over it in one row: that row only
    const auto sheets = Fresh(s);
    ASSERT_EQ(sheets.size(), 1u);
    EXPECT_EQ(sheets[0].faces, 1);
    EXPECT_FLOAT_EQ(sheets[0].v[0].y, 1.0f);
}

TEST(FallStrands, LandedStaysOverAShortGapAndADryFallGoesAtOnce) {
    s0snap::Snapshot s = TwoSteps();
    for (int j = 0; j < 3; ++j) AddDrop(s, 8, j);
    fallstrands::Landed landed;
    s.tick = 100;
    ASSERT_EQ(fallstrands::Build(s, {}, landed).size(), 1u);
    s.drop.resize(3); // the lower step stops running
    s.tick = 100 + fallstrands::kHoldTicks;
    const auto held = fallstrands::Build(s, {}, landed);
    ASSERT_EQ(held.size(), 1u);
    EXPECT_FLOAT_EQ(held[0].foot.z, 2.0f); // still down to the pool, not ending on the step
    s.tick += 1;
    EXPECT_TRUE(fallstrands::Build(s, {}, landed).empty());
    for (int j = 0; j < 3; ++j) AddDrop(s, 8, j);
    ASSERT_EQ(fallstrands::Build(s, {}, landed).size(), 1u);
    s.drop.clear(); // the lip dries
    EXPECT_TRUE(fallstrands::Build(s, {}, landed).empty());
    EXPECT_TRUE(landed.empty());
}

// (#5985) The walking window moves: a held fall stays where it is on the planet, one whose lip left the box goes.
TEST(FallStrands, AHeldFallMovesWithTheBox) {
    s0snap::Snapshot s = TwoSteps();
    for (int j = 0; j < 3; ++j) AddDrop(s, 8, j);
    fallstrands::Landed landed;
    s.tick = 100;
    const auto was = fallstrands::Build(s, {}, landed);
    ASSERT_EQ(was.size(), 1u);
    fallstrands::Landed moved = landed;
    fallstrands::Move(moved, 3, 1, s.cellM, s.nx, s.ny, 101);
    ASSERT_EQ(moved.size(), 2u); // row 0 left the box
    const fallstrands::Fall &a = landed.at(fallstrands::LipKey(10, 1, s0snap::kWest)), &b = moved.at(fallstrands::LipKey(7, 0, s0snap::kWest));
    EXPECT_FLOAT_EQ(b.path[1].flow, a.path[1].flow - 3.0f * s.cellM);
    EXPECT_FLOAT_EQ(b.path[1].z, a.path[1].z);
    ASSERT_EQ(b.lips.size(), a.lips.size());
    EXPECT_EQ(b.lips.front(), fallstrands::LipKey(7, 0, s0snap::kWest));
    fallstrands::Move(moved, 0, 0, s.cellM, s.nx, s.ny, 99); // ticks restarted
    EXPECT_TRUE(moved.empty());
}

TEST(FallStrands, LipAndFootSitOnTheDrawnGround) {
    const s0snap::Snapshot s = s0snap::BuildMockSnapshot();
    std::vector<int64_t> groundUm(s.col.size());
    for (size_t q = 0; q < s.col.size(); ++q) groundUm[q] = std::llround((double)s.col[q].bedM * 1e6);
    for (const s0snap::Drop& d : s.drop) {
        groundUm[(size_t)d.j * s.nx + d.i] += 125000;   // drawn over the solver's bed at the lip,
        groundUm[(size_t)d.lj * s.nx + d.li] -= 100000; // under it at the foot
    }
    const auto was = Fresh(s), now = Fresh(s, groundUm);
    EXPECT_NEAR(now.at(0).v[0].z - was.at(0).v[0].z, 0.125f, 1e-5f);
    EXPECT_NEAR(now.at(0).foot.z - was.at(0).foot.z, 0.0f, 1e-5f); // the lake is deep: its own level
}

// (#6014) A dry column between the lip and the pool: the foot stops short of it, never a row lying on the grass.
// With the column wet the fall reaches the pool exactly as before.
TEST(FallStrands, DryColumnBetweenLipAndPool) {
    const auto make = [](bool wetMiddle) {
        s0snap::Snapshot s;
        s.nx = 16; s.ny = 1; s.nz = 16; s.cellM = 1;
        s.col.resize((size_t)s.nx * s.ny);
        for (int i = 0; i < s.nx; ++i) {
            if (i >= 10) SetColumn(s, i, 0, 10.0f, 0.5f);        // river above the fall
            else if (i == 9) SetColumn(s, i, 0, wetMiddle ? 3.5f : 5.0f, wetMiddle ? 0.5f : 0.0f); // dry grass, or wet
            else SetColumn(s, i, 0, 2.0f, 2.0f);                // pool, surf 4 m
        }
        s0snap::Drop d;
        d.i = 10; d.j = 0; d.li = 8; d.lj = 0; d.face = s0snap::kWest;
        d.lipBedM = 10.0f; d.lipDepthM = 0.5f; d.q = 0.2f; d.lipSpeed = 0.5f; d.landM = 4.0f;
        s.drop.push_back(d);
        return s;
    };
    const auto dry = Fresh(make(false));
    ASSERT_EQ(dry.size(), 1u);
    EXPECT_GT(dry[0].foot.x, 9.0f); // stops over the lip column, not over the dry column at i = 9
    EXPECT_GT(dry[0].foot.z, 4.0f);
    const auto wet = Fresh(make(true));
    ASSERT_EQ(wet.size(), 1u);
    EXPECT_FLOAT_EQ(wet[0].foot.x, 9.0f); // all wet: the foot reaches the landing column as before
    EXPECT_FLOAT_EQ(wet[0].foot.z, 4.0f);
}

// (#6033) Trial: a diagonal lip's one-column side faces are not drawn beside the long sheet; with the switch off they are.
TEST(FallStrands, TheTrialLeavesOutTheSideFacesOfADiagonalLip) {
    s0snap::Snapshot s;
    s.nx = 16; s.ny = 16; s.nz = 16; s.cellM = 1;
    s.col.resize((size_t)s.nx * s.ny);
    for (int j = 0; j < s.ny; ++j)
        for (int i = 0; i < s.nx; ++i) SetColumn(s, i, j, i + j / 2 >= 10 ? 10.0f : 0.0f, i + j / 2 >= 10 ? 0.5f : 2.0f);
    for (int j = 2; j < 14; ++j) { // west over every lip column, and south over the step where the lip moves a column
        AddDrop(s, 10 - j / 2, j);
        s.drop.back().q = 1.0f;
        if (j % 2 == 0) {
            AddDrop(s, 10 - j / 2, j);
            s.drop.back().face = s0snap::kSouth;
            s.drop.back().li = (uint16_t)(10 - j / 2);
            s.drop.back().lj = (uint16_t)(j - 1);
        }
    }
    for (s0snap::Column& c : s.col) c.velX = c.velY = -1.0f;
    const auto count = [&](int trial) {
        fallstrands::gTrialForce = trial;
        int wide = 0, narrow = 0, covered = 0;
        for (const fallstrands::Sheet& sh : Fresh(s)) {
            (sh.faces > 1 ? wide : narrow)++;
            covered += sh.covered;
        }
        fallstrands::gTrialForce = -1;
        EXPECT_GE(wide, 1);
        EXPECT_GE(narrow, 1);
        return std::pair{ narrow, covered };
    };
    EXPECT_EQ(count(0).second, 0);
    const auto [narrow, covered] = count(1);
    EXPECT_EQ(covered, narrow);
}

// (#6033) Trial: a one-column spill through a notch behind a fall faces the opposite way: no side face of it, so drawn.
TEST(FallStrands, TheTrialKeepsAOneColumnSheetFacingTheOppositeWay) {
    s0snap::Snapshot s;
    s.nx = 16; s.ny = 3; s.nz = 16; s.cellM = 1;
    s.col.resize((size_t)s.nx * s.ny);
    for (int j = 0; j < s.ny; ++j)
        for (int i = 0; i < s.nx; ++i) {
            const bool high = i >= 10 && !(i == 11 && j == 1);
            SetColumn(s, i, j, high ? 10.0f : 0.0f, high ? 0.5f : 2.0f);
        }
    for (int j = 0; j < s.ny; ++j) AddDrop(s, 10, j);
    AddDrop(s, 10, 1);
    s.drop.back().face = s0snap::kEast;
    s.drop.back().li = 11;
    s.drop.back().landM = s.at(11, 1).surfM;
    for (s0snap::Column& c : s.col) c.velX = -1.0f;
    fallstrands::gTrialForce = 1;
    int trialWest = 0, east = 0;
    for (const fallstrands::Sheet& sh : Fresh(s)) {
        trialWest += sh.face == s0snap::kWest && fallstrands::TrialSheet(sh);
        if (sh.face != s0snap::kEast) continue;
        ++east;
        EXPECT_FALSE(sh.covered);
    }
    fallstrands::gTrialForce = -1;
    EXPECT_EQ(trialWest, 1);
    EXPECT_EQ(east, 1);
}

s0snap::Snapshot TrickleSnapshot(float q) {
    s0snap::Snapshot s;
    s.nx = 4; s.ny = 1; s.nz = 16; s.cellM = 1;
    s.col.resize((size_t)s.nx * s.ny);
    for (int i = 0; i < s.nx; ++i) SetColumn(s, i, 0, 0.0f, 2.0f);
    SetColumn(s, 2, 0, 10.0f, 0.5f);
    SetColumn(s, 1, 0, 0.0f, 2.0f);
    s0snap::Drop d;
    d.i = 2; d.j = 0; d.li = 1; d.lj = 0; d.face = s0snap::kWest;
    d.lipBedM = 10.0f; d.lipDepthM = 0.5f; d.q = q; d.lipSpeed = 0.5f;
    d.landM = 2.0f; d.widthM = 1.0f; d.offsetM = 0.0f;
    s.trickle.push_back(d);
    return s;
}

TEST(FallStrands, TrickleGivesANarrowStreak) {
    fallstrands::gTrialForce = 1;
    const auto sheets = fallstrands::TrickleSheets(TrickleSnapshot(0.01f), {});
    ASSERT_EQ(sheets.size(), 1u);
    const fallstrands::Sheet& sh = sheets[0];
    EXPECT_EQ(sh.faces, 1);
    EXPECT_GE(sh.widthM, 0.8f * fallstrands::StreakWidthM(0.01f, 1.0f));
    EXPECT_LE(sh.widthM, 1.2f * fallstrands::StreakWidthM(0.01f, 1.0f));
    EXPECT_LT(sh.widthM, 1.0f);
    EXPECT_EQ(sh.v.size(), (size_t)(fallstrands::kRows + 1) * 2);
    EXPECT_GT(sh.dropM, 5.0f);
    EXPECT_FLOAT_EQ(sh.foot.z, 2.0f);
    EXPECT_FLOAT_EQ(sh.v[1].y - sh.v[0].y, sh.widthM);
    fallstrands::gTrialForce = 0;
    EXPECT_TRUE(fallstrands::TrickleSheets(TrickleSnapshot(0.01f), {}).empty());
    fallstrands::gTrialForce = -1;
}

TEST(FallStrands, StreakWidthIsContinuousAtTheTrickleLimit) {
    fallstrands::gTrialForce = 1;
    const auto a = fallstrands::TrickleSheets(TrickleSnapshot(0.049f), {});
    const auto b = fallstrands::TrickleSheets(TrickleSnapshot(0.0499f), {});
    ASSERT_EQ(a.size(), 1u);
    ASSERT_EQ(b.size(), 1u);
    EXPECT_LT(a[0].widthM, 1.0f);
    EXPECT_LT(b[0].widthM, 1.0f);
    EXPECT_GT(b[0].widthM, a[0].widthM);
    EXPECT_NEAR(b[0].widthM, 1.0f, 0.02f);
    s0snap::Snapshot dry = TrickleSnapshot(0.01f);
    SetColumn(dry, 1, 0, 0.0f, 0.0f);
    EXPECT_TRUE(fallstrands::TrickleSheets(dry, {}).empty());
    fallstrands::gTrialForce = -1;
}

TEST(FallStrands, SlopeLipGivesNoStreak) {
    fallstrands::gTrialForce = 1;
    s0snap::Snapshot s;
    s.nx = 3; s.ny = 1; s.nz = 16; s.cellM = 1;
    s.col.resize((size_t)s.nx * s.ny);
    SetColumn(s, 0, 0, 1.0f, 2.0f);
    SetColumn(s, 1, 0, 0.0f, 1.0f);
    SetColumn(s, 2, 0, 0.0f, 2.0f);
    s0snap::Drop d;
    d.i = 2; d.j = 0; d.li = 1; d.lj = 0; d.face = s0snap::kWest;
    d.lipBedM = 0.0f; d.lipDepthM = 2.0f; d.q = 0.01f; d.lipSpeed = 0.5f; d.landM = 1.0f;
    s.trickle.push_back(d);
    EXPECT_TRUE(fallstrands::TrickleSheets(s, {}).empty());
    fallstrands::gTrialForce = -1;
}

TEST(FallStrands, CoveredLipGivesNoStreak) {
    fallstrands::gTrialForce = 1;
    s0snap::Snapshot s = TrickleSnapshot(0.01f);
    std::vector<uint8_t> only(4, 1);
    ASSERT_EQ(fallstrands::TrickleSheets(s, {}, nullptr, &only).size(), 1u);
    only[2] = 0;
    EXPECT_TRUE(fallstrands::TrickleSheets(s, {}, nullptr, &only).empty());
    fallstrands::gTrialForce = -1;
}

TEST(FallStrands, StreakAndFallAgreeAtTrickleLimit) {
    fallstrands::gTrialForce = 1;
    const auto trickle = fallstrands::TrickleSheets(TrickleSnapshot(0.049f), {});
    ASSERT_EQ(trickle.size(), 1u);
    s0snap::Snapshot s = TrickleSnapshot(0.05f);
    s.drop = s.trickle;
    s.trickle.clear();
    const auto fall = Fresh(s);
    ASSERT_EQ(fall.size(), 1u);
    EXPECT_NEAR(trickle[0].v[0].x, fall[0].v[0].x, 1e-4);
    EXPECT_NEAR(trickle[0].v[0].z, fall[0].v[0].z, 1e-4);
    EXPECT_NEAR(trickle[0].v[2].x, fall[0].v[2].x, 1e-4);
    EXPECT_NEAR(trickle[0].v[2].z, fall[0].v[2].z, 1e-4);
    fallstrands::gTrialForce = -1;
}

s0snap::Snapshot TrickleRow(int n, float q) {
    s0snap::Snapshot s;
    s.nx = 3; s.ny = n; s.nz = 16; s.cellM = 1;
    s.col.resize((size_t)s.nx * s.ny);
    for (int j = 0; j < n; ++j) {
        SetColumn(s, 0, j, 0.0f, 2.0f);
        SetColumn(s, 1, j, 0.0f, 2.0f);
        SetColumn(s, 2, j, 10.0f, 0.5f);
    }
    for (int j = 0; j < n; ++j) {
        s0snap::Drop d;
        d.i = 2; d.j = (uint16_t)j; d.li = 1; d.lj = (uint16_t)j; d.face = s0snap::kWest;
        d.lipBedM = 10.0f; d.lipDepthM = 0.5f; d.q = q; d.lipSpeed = 0.5f;
        d.landM = 2.0f; d.widthM = 1.0f; d.offsetM = 0.0f;
        s.trickle.push_back(d);
    }
    return s;
}

TEST(FallStrands, GroupedTrickleMakesFewerStreaks) {
    fallstrands::gTrialForce = 1;
    const auto sheets = fallstrands::TrickleSheets(TrickleRow(4, 0.01f), {});
    EXPECT_GE(sheets.size(), 1u);
    EXPECT_LE(sheets.size(), 2u);
    fallstrands::gTrialForce = -1;
}

TEST(FallStrands, GroupedTrickleStableUnderReorderedInput) {
    fallstrands::gTrialForce = 1;
    s0snap::Snapshot s = TrickleRow(4, 0.01f);
    const auto forward = fallstrands::TrickleSheets(s, {});
    std::reverse(s.trickle.begin(), s.trickle.end());
    const auto reversed = fallstrands::TrickleSheets(s, {});
    ASSERT_EQ(forward.size(), reversed.size());
    std::vector<float> fy, ry;
    for (const auto& sh : forward) fy.push_back(sh.v[1].y);
    for (const auto& sh : reversed) ry.push_back(sh.v[1].y);
    std::sort(fy.begin(), fy.end()); std::sort(ry.begin(), ry.end());
    for (size_t k = 0; k < forward.size(); ++k) {
        EXPECT_FLOAT_EQ(forward[k].widthM, reversed[k].widthM);
        EXPECT_FLOAT_EQ(fy[k], ry[k]);
    }
    fallstrands::gTrialForce = -1;
}

TEST(FallStrands, DifferentLipsStayApart) {
    fallstrands::gTrialForce = 1;
    // two groups of 2 split by a dry j gap
    s0snap::Snapshot s = TrickleRow(5, 0.01f);
    s.trickle.erase(s.trickle.begin() + 2);
    EXPECT_EQ(fallstrands::TrickleSheets(s, {}).size(), 2u);
    // lip heights differing by > kRunM also give 2 sheets
    s0snap::Snapshot s2 = TrickleRow(2, 0.01f);
    s2.trickle[1].lipBedM = 13.0f; // lipZ 13.5 vs 10.5: diff 3 > kRunM
    EXPECT_EQ(fallstrands::TrickleSheets(s2, {}).size(), 2u);
    fallstrands::gTrialForce = -1;
}

TEST(FallStrands, GroupedTrickleWidthUsesMeanQ) {
    fallstrands::gTrialForce = 1;
    s0snap::Snapshot s = TrickleRow(2, 0.01f);
    s.trickle[1].q = 0.04f;
    const auto sheets = fallstrands::TrickleSheets(s, {});
    ASSERT_EQ(sheets.size(), 1u);
    EXPECT_GT(sheets[0].widthM, fallstrands::StreakWidthM(0.01f, 1.0f));
    EXPECT_LE(sheets[0].widthM, fallstrands::StreakWidthM(0.04f, 1.0f));
    fallstrands::gTrialForce = -1;
}

TEST(FallStrands, SingleTrickleIsHashed) {
    fallstrands::gTrialForce = 1;
    auto lone = [](int keepJ) {
        s0snap::Snapshot s = TrickleRow(2, 0.01f);
        s.trickle.erase(s.trickle.begin() + (keepJ == 0 ? 1 : 0));
        return fallstrands::TrickleSheets(s, {});
    };
    const auto a = lone(0), b = lone(1);
    ASSERT_EQ(a.size(), 1u);
    ASSERT_EQ(b.size(), 1u);
    const float baseW = fallstrands::StreakWidthM(0.01f, 1.0f);
    for (int t = 0; t < 2; ++t) {
        const auto& sheets = t == 0 ? a : b;
        EXPECT_GE(sheets[0].widthM, 0.8f * baseW);
        EXPECT_LE(sheets[0].widthM, 1.2f * baseW);
        const float centre = (sheets[0].v[0].y + sheets[0].v[1].y) / 2;
        EXPECT_GE(centre - sheets[0].widthM / 2, (float)t - 1e-5f);
        EXPECT_LE(centre + sheets[0].widthM / 2, (float)t + 1.0f + 1e-5f);
    }
    const float relA = (a[0].v[0].y + a[0].v[1].y) / 2 - 0.0f, relB = (b[0].v[0].y + b[0].v[1].y) / 2 - 1.0f;
    EXPECT_TRUE(a[0].widthM != b[0].widthM || relA != relB);
    fallstrands::gTrialForce = -1;
}

TEST(FallStrands, WiggleStaysOnTheLip) {
    fallstrands::gTrialForce = 1;
    for (int keepJ = 0; keepJ < 8; ++keepJ) {
        s0snap::Snapshot s = TrickleRow(8, 0.04f);
        s.trickle.erase(std::remove_if(s.trickle.begin(), s.trickle.end(), [keepJ](const s0snap::Drop& d) { return d.j != (uint16_t)keepJ; }), s.trickle.end());
        const auto sheets = fallstrands::TrickleSheets(s, {});
        ASSERT_EQ(sheets.size(), 1u);
        for (const fallstrands::Vertex& v : sheets[0].v) {
            EXPECT_GE(v.y, (float)keepJ - 1e-5f);
            EXPECT_LE(v.y, (float)keepJ + 1.0f + 1e-5f);
        }
    }
    fallstrands::gTrialForce = -1;
}
#endif
