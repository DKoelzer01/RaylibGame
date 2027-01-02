// #6809 paper test 2 (board 18780). PROBE, NEVER MERGED. The pass: paths pin to pin, upstream first, the running minimum carried.
// Method and pass lines: path6809b.py. Build: g++ -O2 -std=c++17. Usage: <slopes10.height.fld> <tasks> <out> <mode: 100 | fall>
#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <map>
#include <queue>
#include <string>
#include <tuple>
#include <vector>

struct P { int i, j; };
struct Run { int a, b, lake; long long lowA, lowB; std::vector<P> starts, targets; std::vector<std::pair<double, double>> line; };
static int W, H;
static std::vector<int32_t> G;
static int64_t ground(int i, int j) { return G[(size_t)std::min(std::max(j, 0), H - 1) * W + std::min(std::max(i, 0), W - 1)]; }
static const int64_t NONE = LLONG_MIN;

// Smallest (cost, length, y, x) way inside `wide` m of the laid line. cost: sum (or, minimax, the largest) of ground - F over the
// nodes after the start, F = running minimum. A label is dropped when an earlier one at its node has F at least as high: exact.
static bool Search(const Run& r, int wide, bool minimax, int64_t Fin, std::vector<P>& way) {
    int x0 = INT_MAX, y0 = INT_MAX, x1 = INT_MIN, y1 = INT_MIN;
    for (auto& p : r.line) {
        x0 = std::min(x0, (int)std::floor((p.first - wide) / 10)); x1 = std::max(x1, (int)std::ceil((p.first + wide) / 10));
        y0 = std::min(y0, (int)std::floor((p.second - wide) / 10)); y1 = std::max(y1, (int)std::ceil((p.second + wide) / 10));
    }
    const int bw = x1 - x0 + 1, bh = y1 - y0 + 1;
    std::vector<char> in((size_t)bw * bh, 0), goal((size_t)bw * bh, 0);
    for (size_t s = 0; s + 1 < r.line.size(); ++s) {
        const double ax = r.line[s].first, ay = r.line[s].second, vx = r.line[s + 1].first - ax, vy = r.line[s + 1].second - ay;
        const double len = vx * vx + vy * vy > 0 ? vx * vx + vy * vy : 1;
        for (int i = (int)std::floor((std::min(ax, ax + vx) - wide) / 10); i <= (int)((std::max(ax, ax + vx) + wide) / 10); ++i)
            for (int j = (int)std::floor((std::min(ay, ay + vy) - wide) / 10); j <= (int)((std::max(ay, ay + vy) + wide) / 10); ++j) {
                if (i < x0 || i > x1 || j < y0 || j > y1 || i < 0 || j < 0 || i >= W || j >= H) continue;
                const double u = std::max(0.0, std::min(1.0, ((i * 10 - ax) * vx + (j * 10 - ay) * vy) / len));
                if (std::hypot(i * 10 - ax - vx * u, j * 10 - ay - vy * u) <= wide) in[(size_t)(j - y0) * bw + i - x0] = 1;
            }
    }
    auto node = [&](P p) { return (p.j - y0) * bw + p.i - x0; };
    auto inside = [&](P p) { return p.i >= x0 && p.i <= x1 && p.j >= y0 && p.j <= y1; };
    for (P t : r.targets) if (inside(t)) { goal[node(t)] = 1; in[node(t)] = 1; }
    // (cost, length, node = y then x, -F, predecessor's node, predecessor's label)
    typedef std::tuple<int64_t, int64_t, int, int64_t, int, int> Q;
    std::priority_queue<Q, std::vector<Q>, std::greater<Q>> q;
    std::vector<int64_t> best((size_t)bw * bh, NONE);
    std::vector<std::pair<int, int>> label; // node, parent label
    for (P s : r.starts) if (inside(s)) {
        in[node(s)] = 1;
        q.push(Q(0, 0, node(s), -(Fin != NONE ? Fin : ground(s.i, s.j)), -1, -1));
    }
    while (!q.empty()) {
        const Q e = q.top(); q.pop();
        const int64_t cost = std::get<0>(e), len = std::get<1>(e), F = -std::get<3>(e);
        const int n = std::get<2>(e);
        if (F <= best[n]) continue;
        best[n] = F;
        label.push_back({ n, std::get<5>(e) });
        const int id = (int)label.size() - 1;
        if (goal[n]) {
            way.clear();
            for (int l = id; l >= 0; l = label[l].second) way.push_back({ label[l].first % bw + x0, label[l].first / bw + y0 });
            std::reverse(way.begin(), way.end());
            return true;
        }
        const int i = n % bw, j = n / bw;
        for (int v = -1; v <= 1; ++v)
            for (int u = -1; u <= 1; ++u) {
                if ((!u && !v) || i + u < 0 || i + u >= bw || j + v < 0 || j + v >= bh) continue;
                const int m = n + v * bw + u;
                if (!in[m]) continue;
                const int64_t z = ground(i + u + x0, j + v + y0), Fm = std::min(F, z);
                if (Fm <= best[m]) continue;
                const int64_t exc = z <= 0 ? 0 : z - Fm;
                q.push(Q(minimax ? std::max(cost, exc) : cost + exc, len + (u && v ? 1414 : 1000), m, -Fm, n, id));
            }
    }
    return false;
}

// the largest ground - F over a way's nodes, and F at its end
static int64_t Deepest(const std::vector<P>& way, int64_t Fin, int64_t* end = nullptr) {
    int64_t F = Fin != NONE ? Fin : ground(way[0].i, way[0].j), worst = 0;
    for (size_t k = 1; k < way.size(); ++k) {
        const int64_t z = ground(way[k].i, way[k].j);
        F = std::min(F, z);
        if (z > 0) worst = std::max(worst, z - F);
    }
    if (end) *end = F;
    return worst;
}

int main(int argc, char** argv) {
    if (argc != 5) return 2;
    std::ifstream f(argv[1], std::ios::binary);
    char head[56];
    if (!f.read(head, 56)) return 2;
    int32_t dim[4];
    std::memcpy(dim, head + 40, 16); // w, h, cell
    W = dim[0]; H = dim[1];
    G.resize((size_t)W * H);
    if (dim[2] != 10 || !f.read((char*)G.data(), G.size() * 4)) return 2;
    std::ifstream in(argv[2]);
    std::vector<Run> runs;
    Run r;
    int ns, nt, nl;
    while (in >> r.a >> r.b >> r.lake >> r.lowA >> r.lowB >> ns >> nt >> nl) {
        r.starts.resize(ns); r.targets.resize(nt); r.line.resize(nl);
        for (P& p : r.starts) in >> p.i >> p.j;
        for (P& p : r.targets) in >> p.i >> p.j;
        for (auto& p : r.line) in >> p.first >> p.second;
        runs.push_back(r);
    }
    const bool fall = std::string(argv[4]) == "fall";
    FILE* out = fopen(argv[3], "w");
    std::map<int, int64_t> fin; // F at an anchor
    double pass = 0;
    int nowayAt100 = 0, noway = 0, widened = 0;
    for (size_t k = 0; k < runs.size(); ++k) {
        const Run& u = runs[k];
        const auto t0 = std::chrono::steady_clock::now();
        int64_t Fin = NONE; // none: a river's head, free
        const bool freeStart = u.starts.size() > 1;
        if (!freeStart) {
            const int64_t z = ground(u.starts[0].i, u.starts[0].j);
            Fin = u.lowA > z ? u.lowA : fin.count(u.a) ? std::min(fin[u.a], z) : z; // lowA = LLONG_MIN: not held
        }
        std::vector<P> way;
        int wide = 100;
        if (u.lake) way = { u.starts[0], u.targets[0] };
        else {
            bool ok = Search(u, 100, false, Fin, way);
            nowayAt100 += !ok;
            if (fall && (!ok || Deepest(way, Fin) > 8540)) {
                std::vector<P> w2;
                if (Search(u, 200, false, Fin, w2)) { way = w2; wide = 200; ok = true; ++widened; }
            }
            if (!ok) { ++noway; way = { u.starts[0], u.targets[0] }; }
        }
        int64_t end;
        const int64_t worst = Deepest(way, Fin, &end);
        end = fin.count(u.b) ? std::min(fin[u.b], end) : end;
        if (u.lowB > ground(way.back().i, way.back().j)) end = u.lowB;
        fin[u.b] = end;
        pass += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        int64_t wider = -1, mini = -1; // for the causes only, not in the pass's time
        if (!fall && !u.lake && worst > 1500) {
            std::vector<P> w2;
            if (Search(u, 200, false, Fin, w2)) wider = Deepest(w2, Fin);
            if (Search(u, 100, true, Fin, w2)) mini = Deepest(w2, Fin);
        }
        fprintf(out, "%zu %d %lld %lld %lld %zu", k, wide, (long long)worst, (long long)wider, (long long)mini, way.size());
        for (P p : way) fprintf(out, " %d %d", p.i, p.j);
        fprintf(out, "\n");
    }
    fclose(out);
    printf("PASS mode %s: %.2f s, %zu runs, no way within 100 m %d, widened to 200 m %d, no way at all %d\n", argv[4], pass, runs.size(), nowayAt100, widened, noway);
    return 0;
}
