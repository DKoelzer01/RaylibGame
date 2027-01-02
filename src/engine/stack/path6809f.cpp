// #6809 (board 19016). PROBE, NEVER MERGED. Paths pin to pin, upstream first, 32 directions, level = running minimum of the
// LOWER bank. Method and lines: path6809f.py. Build: g++ -O2 -std=c++17.
// Usage: <slopes10.height.fld> <lake mask: int32 level mm or INT32_MIN per node> <tasks> <out>
#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <map>
#include <queue>
#include <tuple>
#include <vector>

struct P { int i, j; };
struct Run { int a, b, lake; long long lowA, lowB; double off; std::vector<P> starts, targets; std::vector<std::pair<double, double>> line; };
static int W, H;
static std::vector<int32_t> G, M;
static double ground(int i, int j) { return G[(size_t)std::min(std::max(j, 0), H - 1) * W + std::min(std::max(i, 0), W - 1)]; }
static double lin(double x, double y) {
    const double fx = x / 10, fy = y / 10;
    const int i = (int)std::floor(fx), j = (int)std::floor(fy);
    const double u = fx - i, v = fy - j;
    return (ground(i, j) * (1 - u) + ground(i + 1, j) * u) * (1 - v) + (ground(i, j + 1) * (1 - u) + ground(i + 1, j + 1) * u) * v;
}
static int32_t mask(double x, double y) {
    const int i = (int)std::floor(x / 10 + .5), j = (int)std::floor(y / 10 + .5);
    return i < 0 || j < 0 || i >= W || j >= H ? INT32_MIN : M[(size_t)j * W + i];
}
static double side(double x, double y) { const int32_t L = mask(x, y); return L != INT32_MIN ? (double)L : lin(x, y); } // a side in lake water holds the lake's level
static const int64_t NONE = LLONG_MIN, FREE = LLONG_MAX; // NONE: not held. FREE: no level yet (a head)

// one straight step a -> b: F is carried along it (the lower bank every <= 5 m, a lake's level inside it); returns the sum of
// (ground - F) x metres
static int64_t Step(P a, P b, double off, int64_t& F) {
    const double dx = (b.i - a.i) * 10.0, dy = (b.j - a.j) * 10.0, len = std::hypot(dx, dy);
    if (len == 0) return 0;
    const int k = (int)std::ceil(len / 5);
    const double nx = -dy / len * off, ny = dx / len * off;
    double cost = 0;
    for (int s = 1; s <= k; ++s) {
        const double x = a.i * 10.0 + dx * s / k, y = a.j * 10.0 + dy * s / k, z = lin(x, y);
        const int32_t L = mask(x, y);
        const int64_t here = L != INT32_MIN ? (int64_t)L : (int64_t)std::llround(std::min(side(x + nx, y + ny), side(x - nx, y - ny)));
        F = std::min(F, here);
        if (z > 0 && z > F) cost += (z - F) * len / k;
    }
    return std::llround(cost);
}

static const int DIR[32][2] = {
    { 1, 0 }, { -1, 0 }, { 0, 1 }, { 0, -1 }, { 1, 1 }, { 1, -1 }, { -1, 1 }, { -1, -1 },
    { 2, 1 }, { 2, -1 }, { -2, 1 }, { -2, -1 }, { 1, 2 }, { 1, -2 }, { -1, 2 }, { -1, -2 },
    { 3, 1 }, { 3, -1 }, { -3, 1 }, { -3, -1 }, { 1, 3 }, { 1, -3 }, { -1, 3 }, { -1, -3 },
    { 3, 2 }, { 3, -2 }, { -3, 2 }, { -3, -2 }, { 2, 3 }, { 2, -3 }, { -2, 3 }, { -2, -3 } };

// smallest (cost, length, y, x) way inside 100 m of the raw chain. A label is dropped when an earlier one at its node has F at least as high.
static bool Search(const Run& r, int64_t Fin, std::vector<P>& way) {
    const int wide = 100;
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
    // (cost, length, node = y then x, -F, predecessor's label)
    typedef std::tuple<int64_t, int64_t, int, int64_t, int> Q;
    std::priority_queue<Q, std::vector<Q>, std::greater<Q>> q;
    std::vector<int64_t> best((size_t)bw * bh, NONE);
    std::vector<std::pair<int, int>> label; // node, parent label
    for (P s : r.starts) if (inside(s)) {
        in[node(s)] = 1;
        q.push(Q(0, 0, node(s), -Fin, -1));
    }
    while (!q.empty()) {
        const Q e = q.top(); q.pop();
        const int64_t cost = std::get<0>(e), len = std::get<1>(e), F = -std::get<3>(e);
        const int n = std::get<2>(e);
        if (F <= best[n]) continue;
        best[n] = F;
        label.push_back({ n, std::get<4>(e) });
        const int id = (int)label.size() - 1;
        if (goal[n]) {
            way.clear();
            for (int l = id; l >= 0; l = label[l].second) way.push_back({ label[l].first % bw + x0, label[l].first / bw + y0 });
            std::reverse(way.begin(), way.end());
            return true;
        }
        const int i = n % bw, j = n / bw;
        for (auto& d : DIR) {
            const int u = d[0], v = d[1];
            if (i + u < 0 || i + u >= bw || j + v < 0 || j + v >= bh) continue;
            const int m = n + v * bw + u;
            if (!in[m]) continue;
            if (F <= best[m]) continue;
            int64_t Fm = F;
            const int64_t c = Step({ i + x0, j + y0 }, { i + u + x0, j + v + y0 }, r.off, Fm);
            if (Fm <= best[m]) continue;
            q.push(Q(cost + c, len + std::llround(std::hypot(u, v) * 10000), m, -Fm, id));
        }
    }
    return false;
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
    M.resize((size_t)W * H);
    if (dim[2] != 10 || !f.read((char*)G.data(), G.size() * 4)) return 2;
    std::ifstream mk(argv[2], std::ios::binary);
    if (!mk.read((char*)M.data(), M.size() * 4)) return 2;
    std::ifstream in(argv[3]);
    std::vector<Run> runs;
    Run r;
    int ns, nt, nl;
    while (in >> r.a >> r.b >> r.lake >> r.lowA >> r.lowB >> r.off >> ns >> nt >> nl) {
        r.starts.resize(ns); r.targets.resize(nt); r.line.resize(nl);
        for (P& p : r.starts) in >> p.i >> p.j;
        for (P& p : r.targets) in >> p.i >> p.j;
        for (auto& p : r.line) in >> p.first >> p.second;
        runs.push_back(r);
    }
    FILE* out = fopen(argv[4], "w");
    std::map<int, int64_t> fin; // F at an anchor
    const auto t0 = std::chrono::steady_clock::now();
    int noway = 0;
    for (size_t k = 0; k < runs.size(); ++k) {
        const Run& u = runs[k];
        const int64_t Fin = u.lowA != NONE ? u.lowA : fin.count(u.a) ? fin[u.a] : FREE;
        std::vector<P> way;
        if (u.lake) way = { u.starts[0], u.targets[0] };
        else if (!Search(u, Fin, way)) { ++noway; way = { u.starts[0], u.targets[0] }; }
        int64_t F = Fin;
        for (size_t s = 0; s + 1 < way.size(); ++s) Step(way[s], way[s + 1], u.off, F);
        F = fin.count(u.b) ? std::min(fin[u.b], F) : F;
        if (u.lowB != NONE) F = u.lowB;
        fin[u.b] = F;
        fprintf(out, "%zu %zu", k, way.size());
        for (P p : way) fprintf(out, " %d %d", p.i, p.j);
        fprintf(out, "\n");
    }
    fclose(out);
    printf("PASS: %.2f s, %zu runs, no way within 100 m %d\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(), runs.size(), noway);
    return 0;
}
