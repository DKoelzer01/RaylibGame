#ifdef RAYLIBGAME_UNIT_TESTS
// (#2516 new stack, S1) See frame.h. All of it is in the unit-test build only, so the game does not carry it.
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <numeric>
#include <set>
#include <thread>
#include "frame.h"

namespace stack {
namespace {

double Now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
int64_t CeilDiv(int64_t a, int64_t b) { return -FloorDiv(-a, b); }

void Mix(uint64_t& h, uint64_t v) { h = (h ^ v) * 0x100000001b3ull; h ^= h >> 29; }
void Mix(uint64_t& h, const std::string& s) { Mix(h, s.size()); for (char c : s) Mix(h, (unsigned char)c); }
void Mix(uint64_t& h, const int32_t* v, size_t n) { for (size_t k = 0; k < n; ++k) Mix(h, (uint32_t)v[k]); }
constexpr uint64_t kBasis = 0xcbf29ce484222325ull;

void Unite(Box& a, const Box& b) { a = { std::min(a.x0, b.x0), std::min(a.y0, b.y0), std::max(a.x1, b.x1), std::max(a.y1, b.y1) }; }

long PeakKb() {
    long v = 0; char line[256];
    if (FILE* f = fopen("/proc/self/status", "r")) { while (fgets(line, sizeof line, f)) if (!strncmp(line, "VmHWM:", 6)) v = atol(line + 6); fclose(f); }
    return v;
}
void ResetPeak() { if (FILE* f = fopen("/proc/self/clear_refs", "w")) { fputs("5", f); fclose(f); } }

struct Rect { int64_t i0, j0; int w, h; };

// The nodes a layer computes. World scope: the world. Region: what is needed, rounded out to whole tiles (so a tile is the
// same whichever region asked for it) and cut at the world's edge.
Rect Nodes(const Layer& l, const Config& cfg, const Box& need) {
    const Box& b = l.scope == Scope::World ? cfg.world : need;
    int64_t i0 = FloorDiv(b.x0, l.cell), j0 = FloorDiv(b.y0, l.cell), i1 = CeilDiv(b.x1, l.cell), j1 = CeilDiv(b.y1, l.cell);
    if (l.scope == Scope::Region) {
        const int64_t t = cfg.tile;
        i0 = FloorDiv(i0, t) * t; j0 = FloorDiv(j0, t) * t; i1 = FloorDiv(i1, t) * t + t - 1; j1 = FloorDiv(j1, t) * t + t - 1;
        i0 = std::max(i0, FloorDiv(cfg.world.x0, l.cell)); j0 = std::max(j0, FloorDiv(cfg.world.y0, l.cell));
        i1 = std::min(i1, CeilDiv(cfg.world.x1, l.cell)); j1 = std::min(j1, CeilDiv(cfg.world.y1, l.cell));
    }
    return { i0, j0, (int)(i1 - i0 + 1), (int)(j1 - j0 + 1) };
}

// ------------------------------------------------------------------------------------------------------------- storage
struct Head { char magic[8]; uint64_t key, hash; int64_t i0, j0; int32_t w, h, cell, pad; };

std::string PathOf(const std::string& dir, const std::string& layer, const std::string& field) { return dir + "/" + layer + "." + field + ".fld"; }

bool Save(const std::string& dir, const Field& f, uint64_t key) {
    const std::string path = PathOf(dir, f.layer, f.name);
    FILE* o = fopen(path.c_str(), "wb"); if (!o) return false;
    Head h{ { 'S', 'T', 'K', 'F', 'L', 'D', '0', '1' }, key, f.hash, f.i0, f.j0, f.w, f.h, f.cell, 0 };
    const bool ok = fwrite(&h, sizeof h, 1, o) == 1 && fwrite(f.v.data(), 4, f.v.size(), o) == f.v.size();
    return fclose(o) == 0 && ok;
}

uint64_t HashField(const Field& f) {
    uint64_t h = kBasis;
    Mix(h, (uint64_t)f.i0); Mix(h, (uint64_t)f.j0); Mix(h, f.w); Mix(h, f.h); Mix(h, f.cell); Mix(h, f.v.data(), f.v.size());
    return h;
}

// False when nothing usable is stored. key == 0: take whatever is there (frozen input of a run of one layer).
bool Load(const std::string& dir, Field& f, uint64_t key) {
    FILE* in = fopen(PathOf(dir, f.layer, f.name).c_str(), "rb"); if (!in) return false;
    Head h{};
    bool ok = fread(&h, sizeof h, 1, in) == 1 && !memcmp(h.magic, "STKFLD01", 8) && (!key || h.key == key) && h.w > 0 && h.h > 0 && (int64_t)h.w * h.h <= (1 << 29);
    if (ok) {
        f.i0 = h.i0; f.j0 = h.j0; f.w = h.w; f.h = h.h; f.cell = h.cell; f.v.resize((size_t)h.w * h.h);
        ok = fread(f.v.data(), 4, f.v.size(), in) == f.v.size();
        if (ok) { f.hash = HashField(f); ok = f.hash == h.hash; }
    }
    fclose(in);
    return ok;
}

// ------------------------------------------------------------------------------------------------------------- one layer
// Field::spline along a row (board 11353).
void Spline(const Field& f, int cell, int64_t x0, int64_t j, int n, int32_t* out) {
    for (int k = 0; k < n; ++k) out[k] = f.spline((x0 + k) * cell, j * cell);
}

// Field::through along a row.
void Through(const Field& f, int cell, int64_t x0, int64_t j, int n, int32_t* out) {
    for (int k = 0; k < n; ++k) out[k] = f.through((x0 + k) * cell, j * cell);
}

// Field::between along a row.
void Between(const Field& f, int cell, int64_t x0, int64_t j, int n, int32_t* out) {
    for (int k = 0; k < n; ++k) out[k] = f.between((x0 + k) * cell, j * cell);
}

// The input's nodes [x0, x0 + n) of row j, resampled from the parent's cell size into the layer's.
void Resample(const Field& f, int cell, int64_t x0, int64_t j, int n, int32_t* out, bool pinch = false) {
    if (f.cell == cell) {
        for (int k = 0; k < n; ++k) out[k] = f.at(x0 + k, j);
        return;
    }
    // Field::sample along a row, with the two parent rows found once and no integer division (same values; a test holds it).
    const int64_t c = f.cell, d = c * c, y = j * cell, pj = FloorDiv(y, c), ry = y - pj * c;
    const int32_t* lo = &f.v[(size_t)std::clamp<int64_t>(pj - f.j0, 0, f.h - 1) * f.w];
    const int32_t* hi = &f.v[(size_t)std::clamp<int64_t>(pj + 1 - f.j0, 0, f.h - 1) * f.w];
    auto column = [&](int64_t i) { const int64_t q = std::clamp<int64_t>(i - f.i0, 0, f.w - 1); return (int64_t)lo[q] * (c - ry) + (int64_t)hi[q] * ry; };
    const double inv = 1.0 / (double)d; // only a first guess of the quotient; the remainder corrects it
    int64_t i = FloorDiv(x0 * cell, c), rx = x0 * cell - i * c, a = column(i), b = column(i + 1);
    for (int k = 0; k < n; ++k) {
        const int64_t num = a * (c - rx) + b * rx + d / 2;
        int64_t q = (int64_t)((double)num * inv), rest = num - q * d;
        while (rest < 0) { --q; rest += d; }
        while (rest >= d) { ++q; rest -= d; }
        if (pinch) {
            const int64_t p = std::clamp<int64_t>(i - f.i0, 0, f.w - 1), r = std::clamp<int64_t>(i + 1 - f.i0, 0, f.w - 1);
            q -= Pinch(lo[p], lo[r], hi[p], hi[r], rx, ry, c);
        }
        out[k] = (int32_t)q;
        for (rx += cell; rx >= c; rx -= c) { ++i; a = b; b = column(i + 1); }
    }
}

// Board 11468: the parent's ground is read between its nodes where they really are. The grid's topology stays; each square
// of four nodes is two triangles, linear in each. The square's edge is the diagonal a river flows along (the larger flow if
// both carry one), else the lower one, so no river link has a saddle across it. Jitter under 250 permille cannot fold a
// triangle. The point is the reader's own node (child jitter). One ring of parent cells, integers only.
void AtNodes(const Field& f, int cell, int childJitter, int64_t x0, int64_t j, int n, int32_t* out) {
    const int64_t c = f.cell;
    for (int k = 0; k < n; ++k) {
        int64_t ox, oy; NodeSpot(x0 + k, j, cell, childJitter, f.seed, ox, oy);
        const int64_t px = (x0 + k) * cell + ox, py = j * cell + oy, I = FloorDiv(px, c), J = FloorDiv(py, c);
        const int order[9][2] = { { 0, 0 }, { -1, 0 }, { 1, 0 }, { 0, -1 }, { 0, 1 }, { -1, -1 }, { 1, -1 }, { -1, 1 }, { 1, 1 } };
        bool done = false;
        for (int q = 0; q < 9 && !done; ++q) {
            const int64_t qi = I + order[q][0], qj = J + order[q][1];
            const int ci[4] = { 0, 1, 1, 0 }, cj[4] = { 0, 0, 1, 1 }; // a, b, c, d round the square
            int64_t x[4], y[4], z[4];
            for (int m = 0; m < 4; ++m) {
                int64_t ax, ay; NodeSpot(qi + ci[m], qj + cj[m], f.cell, f.jitter, f.seed, ax, ay);
                x[m] = (qi + ci[m]) * c + ax - px; y[m] = (qj + cj[m]) * c + ay - py; z[m] = f.at(qi + ci[m], qj + cj[m]);
            }
            // flow along the diagonal from corner m to corner o
            auto link = [&](int m, int o) -> int64_t {
                if (!f.down) return 0;
                const int dx = ci[o] - ci[m], dy = cj[o] - cj[m];
                if (f.down->at(qi + ci[m], qj + cj[m]) == (dy + 1) * 3 + dx + 1) return 1 + (int64_t)f.flow->at(qi + ci[m], qj + cj[m]);
                if (f.down->at(qi + ci[o], qj + cj[o]) == (1 - dy) * 3 + 1 - dx) return 1 + (int64_t)f.flow->at(qi + ci[o], qj + cj[o]);
                return 0;
            };
            const int64_t ac = link(0, 2), bd = link(1, 3);
            const bool useAc = ac || bd ? ac >= bd : z[0] + z[2] <= z[1] + z[3];
            const int tri[2][3] = { { 0, 1, useAc ? 2 : 3 }, { useAc ? 0 : 1, 2, 3 } };
            for (const auto& t : tri) {
                const int a = t[0], b = t[1], d = t[2];
                const int64_t wa = x[b] * y[d] - x[d] * y[b], wb = x[d] * y[a] - x[a] * y[d], wd = x[a] * y[b] - x[b] * y[a];
                if (wa < 0 || wb < 0 || wd < 0 || wa + wb + wd <= 0) continue;
                const int64_t all = wa + wb + wd;
                out[k] = (int32_t)FloorDiv(wa * z[a] + wb * z[b] + wd * z[d] + all / 2, all);
                done = true; break;
            }
        }
        if (!done) out[k] = f.at(I, J); // cannot happen with a jitter under 250
    }
}

// Layer::nearest: the parent's value at its node nearest to each place.
void Nearest(const Field& f, int cell, int64_t x0, int64_t j, int n, int32_t* out) {
    for (int k = 0; k < n; ++k) out[k] = f.at(FloorDiv((x0 + k) * cell + f.cell / 2, f.cell), FloorDiv(j * cell + f.cell / 2, f.cell));
}

void RunLayer(const Layer& l, const Config& cfg, const Rect& r, const std::vector<const Field*>& in, std::vector<Field>& out, Timing& tm) {
    std::vector<int32_t> set; for (const Setting& s : l.settings) set.push_back(s.value);
    std::vector<Rect> tiles;
    if (l.kind == Kind::Solve) tiles.push_back(r);
    else {
        const int64_t t = cfg.tile;
        for (int64_t tj = FloorDiv(r.j0, t) * t; tj < r.j0 + r.h; tj += t)
            for (int64_t ti = FloorDiv(r.i0, t) * t; ti < r.i0 + r.w; ti += t) {
                const int64_t a = std::max(ti, r.i0), b = std::max(tj, r.j0);
                tiles.push_back({ a, b, (int)(std::min(ti + t, r.i0 + r.w) - a), (int)(std::min(tj + t, r.j0 + r.h) - b) });
            }
    }
    std::vector<size_t> order(tiles.size()); std::iota(order.begin(), order.end(), (size_t)0);
    if (cfg.order == Order::Reverse) std::reverse(order.begin(), order.end());
    if (cfg.order == Order::Shuffled) std::sort(order.begin(), order.end(), [](size_t a, size_t b) { const uint32_t x = Hash32(a), y = Hash32(b); return x != y ? x < y : a < b; });

    const int threads = l.kind == Kind::Solve ? 1 : std::max(1, std::min<int>(cfg.threads, (int)tiles.size()));
    std::vector<double> kernel(threads, 0), inputs(threads, 0);
    std::vector<size_t> working(threads, 0);
    std::atomic<size_t> next{ 0 };
    auto work = [&](int who) {
        std::vector<std::vector<int32_t>> ib(in.size()), ob(out.size());
        for (size_t k; (k = next.fetch_add(1)) < order.size();) {
            const Rect& q = tiles[order[k]];
            Tile t;
            t.i0 = q.i0; t.j0 = q.j0; t.w = q.w; t.h = q.h; t.halo = l.kind == Kind::Solve && l.scope == Scope::World ? 0 : l.halo; t.x0 = cfg.world.x0; t.y0 = cfg.world.y0; t.x1 = cfg.world.x1; t.y1 = cfg.world.y1; t.cell = l.cell;
            t.stride = q.w + 2 * t.halo; t.seed = cfg.seed; t.set = set.data(); t.threads = l.kind == Kind::Solve ? cfg.threads : 1; t.fields = in;
            const double t0 = Now();
            for (size_t f = 0; f < in.size(); ++f) {
                ib[f].resize((size_t)t.stride * (q.h + 2 * t.halo));
                const bool spline = in[f]->cell > l.cell && ((l.smooth == 1 && l.in[f] == "height") || (l.smooth == 2 || l.smooth == 3 || l.smooth == 5) || (l.smooth == 3 && l.in[f] == "height"));
                const bool atNodes = l.nodes && in[f]->jitter > 0 && in[f]->jitter < 250 && in[f]->cell > l.cell;
                const bool near = std::find(l.nearest.begin(), l.nearest.end(), l.in[f]) != l.nearest.end();
                int childJitter = 0; for (const Setting& s : l.settings) if (!strcmp(s.name, "jitter")) childJitter = s.value;
                auto row = [&](size_t y) {
                    if (near) Nearest(*in[f], l.cell, q.i0 - t.halo, q.j0 - t.halo + (int64_t)y, t.stride, &ib[f][y * t.stride]);
                    else if (atNodes) AtNodes(*in[f], l.cell, childJitter, q.i0 - t.halo, q.j0 - t.halo + (int64_t)y, t.stride, &ib[f][y * t.stride]);
                    else if (l.smooth == 4 && l.in[f] == "height" && in[f]->cell > l.cell) Through(*in[f], l.cell, q.i0 - t.halo, q.j0 - t.halo + (int64_t)y, t.stride, &ib[f][y * t.stride]);
                    else if (l.smooth == 5 && l.in[f] == "height" && in[f]->cell > l.cell) Between(*in[f], l.cell, q.i0 - t.halo, q.j0 - t.halo + (int64_t)y, t.stride, &ib[f][y * t.stride]);
                    else if (spline) Spline(*in[f], l.cell, q.i0 - t.halo, q.j0 - t.halo + (int64_t)y, t.stride, &ib[f][y * t.stride]);
                    else Resample(*in[f], l.cell, q.i0 - t.halo, q.j0 - t.halo + (int64_t)y, t.stride, &ib[f][y * t.stride], l.pinch && l.in[f] == "height");
                };
                ParallelCells((size_t)(q.h + 2 * t.halo), t.threads, row);
                t.inputs.push_back(ib[f].data());
            }
            for (auto& o : ob) { o.assign((size_t)q.w * q.h, 0); t.outputs.push_back(o.data()); }
            const double t1 = Now();
            l.cpu(t);
            const double t2 = Now();
            inputs[who] += t1 - t0; kernel[who] += t2 - t1;
            for (size_t f = 0; f < out.size(); ++f)
                for (int y = 0; y < q.h; ++y)
                    memcpy(&out[f].v[(size_t)(q.j0 - r.j0 + y) * r.w + (q.i0 - r.i0)], &ob[f][(size_t)y * q.w], (size_t)q.w * 4);
            size_t bytes = 0; for (auto& b : ib) bytes += b.capacity() * 4; for (auto& b : ob) bytes += b.capacity() * 4;
            working[who] = std::max(working[who], bytes);
        }
    };
    std::vector<std::thread> team;
    for (int t = 1; t < threads; ++t) team.emplace_back(work, t);
    work(0);
    for (auto& t : team) t.join();
    tm.tiles = (int)tiles.size();
    for (int t = 0; t < threads; ++t) { tm.kernel += kernel[t]; tm.inputs += inputs[t]; tm.working += working[t]; }
}

} // namespace

void ResampleRow(const Field& f, int cell, int64_t x0, int64_t j, int n, int32_t* out) { Resample(f, cell, x0, j, n, out); }

int32_t Field::sample(int64_t x, int64_t y) const {
    const int64_t c = cell, i = FloorDiv(x, c), j = FloorDiv(y, c), rx = x - i * c, ry = y - j * c;
    if (!rx && !ry) return at(i, j);
    const int64_t lo = (int64_t)at(i, j) * (c - rx) + (int64_t)at(i + 1, j) * rx, hi = (int64_t)at(i, j + 1) * (c - rx) + (int64_t)at(i + 1, j + 1) * rx;
    return (int32_t)FloorDiv(lo * (c - ry) + hi * ry + c * c / 2, c * c);
}

Result Run(const std::vector<Layer>& layers, const Config& cfg) {
    Result res;
    const double start = Now();
    std::vector<const Layer*> on;
    std::set<std::string> names, written;
    for (const Layer& l : layers) {
        if (!l.on) continue;
        if (!l.cpu || l.cell < 1 || l.halo < 0 || l.out.empty()) { res.error = l.name + ": no kernel, cell, or output"; return res; }
        if (l.kind == Kind::Solve && l.scope != Scope::World && !l.halo) { res.error = l.name + ": a SOLVE layer of Region scope needs a halo"; return res; }
        if (!names.insert(l.name).second) { res.error = l.name + ": listed twice"; return res; }
        for (const std::string& f : l.in) if (!written.count(f)) { res.error = l.name + ": nothing below writes '" + f + "'"; return res; }
        for (const Out& o : l.out) written.insert(o.name);
        on.push_back(&l);
    }
    // Downwards: how far each layer must reach, so that every node above has its whole halo from real values.
    std::vector<Rect> rects(on.size());
    std::map<std::string, Box> need;
    for (size_t n = on.size(); n-- > 0;) {
        const Layer& l = *on[n];
        Box box = cfg.area;
        for (const Out& o : l.out) if (auto it = need.find(o.name); it != need.end()) Unite(box, it->second);
        for (const Out& o : l.out) need.erase(o.name);
        const Rect r = rects[n] = Nodes(l, cfg, box);
        const Box reads{ (r.i0 - l.halo) * l.cell, (r.j0 - l.halo) * l.cell, (r.i0 + r.w - 1 + l.halo) * l.cell, (r.j0 + r.h - 1 + l.halo) * l.cell };
        for (const std::string& f : l.in) { auto [it, isNew] = need.emplace(f, reads); if (!isNew) Unite(it->second, reads); }
    }
    if (!cfg.dir.empty()) { std::error_code ec; std::filesystem::create_directories(cfg.dir, ec); }
    bool found = cfg.only.empty();
    for (size_t n = 0; n < on.size(); ++n) {
        const Layer& l = *on[n];
        const Rect r = rects[n];
        std::vector<const Field*> in;
        for (const std::string& f : l.in) in.push_back(&res.at(f));
        Timing tm; tm.layer = l.name; tm.cell = l.cell; tm.nodes = (size_t)r.w * r.h;
        uint64_t key = kBasis;
        Mix(key, l.name); Mix(key, l.version); Mix(key, l.cell); Mix(key, l.halo); Mix(key, (int)l.kind); Mix(key, (int)l.scope); Mix(key, cfg.seed);
        for (const Setting& s : l.settings) { Mix(key, std::string(s.name)); Mix(key, (uint32_t)s.value); }
        Mix(key, (uint64_t)r.i0); Mix(key, (uint64_t)r.j0); Mix(key, r.w); Mix(key, r.h);
        for (const Field* f : in) { Mix(key, f->name); Mix(key, f->hash); }
        for (const Out& o : l.out) Mix(key, o.name);
        if (l.pinch) Mix(key, l.pinch);
        if (l.smooth) Mix(key, l.smooth + 16);
        if (l.nodes) Mix(key, l.nodes + 32);
        for (const std::string& n : l.nearest) Mix(key, n);
        if (!key) key = 1;
        const bool alone = l.name == cfg.only;
        found = found || alone;
        std::vector<Field> out(l.out.size());
        for (size_t f = 0; f < out.size(); ++f) { out[f].layer = l.name; out[f].name = l.out[f].name; out[f].unit = l.out[f].unit; out[f].cell = l.cell; }
        ResetPeak();
        const double t0 = Now();
        const bool frozen = !cfg.only.empty() && !alone; // beside the layer run alone, everything is read as stored
        bool have = !cfg.dir.empty() && !cfg.fresh && !alone;
        for (size_t f = 0; have && f < out.size(); ++f) have = Load(cfg.dir, out[f], frozen ? 0 : key);
        if (frozen && !have) {
            if (found) break; // above the layer run alone: nothing stored, nothing to do
            res.error = l.name + ": no stored output to freeze (run the whole stack once)"; return res;
        }
        tm.cached = have;
        if (!have) {
            for (Field& f : out) { f.i0 = r.i0; f.j0 = r.j0; f.w = r.w; f.h = r.h; f.cell = l.cell; f.v.assign((size_t)r.w * r.h, 0); }
            RunLayer(l, cfg, r, in, out, tm);
            const double t1 = Now();
            for (Field& f : out) {
                f.hash = HashField(f);
                if (!cfg.dir.empty() && !Save(cfg.dir, f, key)) { res.error = l.name + ": cannot save to " + cfg.dir; return res; }
            }
            tm.store = Now() - t1;
        }
        for (Field& f : out) {
            if (f.cell != l.cell || f.i0 != r.i0 || f.j0 != r.j0 || f.w != r.w || f.h != r.h) { res.error = l.name + ": the stored output is of another area or world"; return res; }
            tm.stored += f.v.size() * 4;
            const std::string id = l.name + "." + f.name;
            res.newest[f.name] = id;
            res.fields[id] = std::move(f);
        }
        for (const Out& o : l.out) {
            Field& g = res.fields[l.name + "." + o.name];
            g.seed = cfg.seed;
            for (const Setting& s : l.settings) if (!strcmp(s.name, "jitter")) g.jitter = s.value;
            if (auto it = res.fields.find(l.name + ".down"); it != res.fields.end()) { g.down = &it->second; g.flow = &res.fields.at(l.name + ".area"); }
        }
        tm.seconds = Now() - t0;
        tm.peakKb = PeakKb();
        res.times.push_back(tm);
    }
    if (!found) { res.error = "no layer named " + cfg.only; return res; }
    res.seconds = Now() - start;
    res.ok = true;
    return res;
}

uint64_t HashIn(const Field& f, const Box& box) {
    const int64_t i0 = std::max(f.i0, CeilDiv(box.x0, f.cell)), j0 = std::max(f.j0, CeilDiv(box.y0, f.cell));
    const int64_t i1 = std::min(f.i0 + f.w - 1, FloorDiv(box.x1, f.cell)), j1 = std::min(f.j0 + f.h - 1, FloorDiv(box.y1, f.cell));
    uint64_t h = kBasis;
    Mix(h, (uint64_t)i0); Mix(h, (uint64_t)j0); Mix(h, (uint64_t)i1); Mix(h, (uint64_t)j1);
    for (int64_t j = j0; j <= j1; ++j) if (i1 >= i0) Mix(h, &f.v[(size_t)(j - f.j0) * f.w + (i0 - f.i0)], (size_t)(i1 - i0 + 1));
    return h;
}

std::string Table(const Result& r) {
    std::string s = "| layer | cell m | tiles | nodes | wall s | ns/node wall | ns/node kernel (thread) | input resample s (thread) | hash+save s | bytes/node | tile buffers MB | peak MB |\n"
                    "|---|---|---|---|---|---|---|---|---|---|---|---|\n";
    char line[320];
    for (const Timing& t : r.times) {
        snprintf(line, sizeof line, "| %s%s | %d | %d | %zu | %.3f | %.1f | %.1f | %.3f | %.3f | %.1f | %.1f | %.0f |\n",
                 t.layer.c_str(), t.cached ? " (stored)" : "", t.cell, t.tiles, t.nodes, t.seconds, t.seconds * 1e9 / t.nodes, t.kernel * 1e9 / t.nodes,
                 t.inputs, t.store, (double)t.stored / t.nodes, t.working / 1048576.0, t.peakKb / 1024.0);
        s += line;
    }
    snprintf(line, sizeof line, "total %.3f s\n", r.seconds);
    return s + line;
}

// An 8-bit RGB PNG with stored (uncompressed) blocks, so the frame needs no picture library.
void WritePng(const std::string& path, int w, int h, const std::vector<uint8_t>& rgb) {
    std::vector<uint8_t> raw; raw.reserve((size_t)h * (w * 3 + 1));
    for (int y = 0; y < h; ++y) { raw.push_back(0); raw.insert(raw.end(), rgb.begin() + (size_t)y * w * 3, rgb.begin() + (size_t)(y + 1) * w * 3); }
    std::vector<uint8_t> z{ 0x78, 0x01 };
    for (size_t at = 0; at < raw.size();) {
        const size_t n = std::min<size_t>(65535, raw.size() - at);
        z.insert(z.end(), { (uint8_t)(at + n == raw.size()), (uint8_t)n, (uint8_t)(n >> 8), (uint8_t)~n, (uint8_t)(~n >> 8) });
        z.insert(z.end(), raw.begin() + at, raw.begin() + at + n);
        at += n;
    }
    uint32_t s1 = 1, s2 = 0;
    for (uint8_t c : raw) { s1 = (s1 + c) % 65521; s2 = (s2 + s1) % 65521; }
    const uint32_t adler = s2 << 16 | s1;
    for (int k = 24; k >= 0; k -= 8) z.push_back((uint8_t)(adler >> k));
    uint32_t table[256];
    for (uint32_t n = 0; n < 256; ++n) { uint32_t c = n; for (int k = 0; k < 8; ++k) c = c & 1 ? 0xedb88320u ^ (c >> 1) : c >> 1; table[n] = c; }
    FILE* o = fopen(path.c_str(), "wb"); if (!o) return;
    auto be = [](uint8_t* p, uint32_t v) { p[0] = v >> 24; p[1] = v >> 16; p[2] = v >> 8; p[3] = v; };
    auto chunk = [&](const char* type, const std::vector<uint8_t>& data) {
        uint8_t n[4]; be(n, (uint32_t)data.size()); fwrite(n, 1, 4, o);
        uint32_t c = 0xffffffffu;
        for (int k = 0; k < 4; ++k) c = table[(c ^ (uint8_t)type[k]) & 255] ^ (c >> 8);
        for (uint8_t b : data) c = table[(c ^ b) & 255] ^ (c >> 8);
        fwrite(type, 1, 4, o); fwrite(data.data(), 1, data.size(), o);
        be(n, c ^ 0xffffffffu); fwrite(n, 1, 4, o);
    };
    fwrite("\x89PNG\r\n\x1a\n", 1, 8, o);
    std::vector<uint8_t> head(13, 0); be(&head[0], (uint32_t)w); be(&head[4], (uint32_t)h); head[8] = 8; head[9] = 2;
    chunk("IHDR", head); chunk("IDAT", z); chunk("IEND", {});
    fclose(o);
}

// Heights ("mm") as shaded relief with fixed colour steps, everything else from its lowest (dark) to its highest value.
static void Draw(const Field& f, const Field* area, const Field* lake, int32_t minArea, const Box& box, const std::string& path, int maxPx) {
    const int64_t i0 = std::max(f.i0, CeilDiv(box.x0, f.cell)), j0 = std::max(f.j0, CeilDiv(box.y0, f.cell));
    const int64_t i1 = std::min(f.i0 + f.w - 1, FloorDiv(box.x1, f.cell)), j1 = std::min(f.j0 + f.h - 1, FloorDiv(box.y1, f.cell));
    if (i1 <= i0 || j1 <= j0) return;
    const int64_t side = std::max(i1 - i0, j1 - j0) + 1;
    const int step = (int)std::max<int64_t>(1, CeilDiv(side, maxPx)), zoom = (int)std::max<int64_t>(1, maxPx / side);
    const int w = (int)((i1 - i0) / step + 1) * zoom, h = (int)((j1 - j0) / step + 1) * zoom;
    int32_t lo = INT32_MAX, hi = INT32_MIN;
    for (int64_t j = j0; j <= j1; ++j) for (int64_t i = i0; i <= i1; ++i) { lo = std::min(lo, f.at(i, j)); hi = std::max(hi, f.at(i, j)); }
    const bool relief = f.unit == "mm";
    struct Color { unsigned char r, g, b, a; };
    std::vector<uint8_t> px((size_t)w * h * 3);
    for (int y = 0; y < h; ++y)
        for (int x = 0; x < w; ++x) {
            const int64_t i = i0 + (int64_t)(x / zoom) * step, j = j1 - (int64_t)(y / zoom) * step; // north up
            const int32_t v = f.at(i, j);
            float t = hi > lo ? (float)((double)v - lo) / (float)((double)hi - lo) : 0.0f;
            if (f.unit == "1000 m2") t = hi > 1 ? logf((float)std::max(1, v)) / logf((float)hi) : 0.0f; // river sizes by factor
            Color c{ (unsigned char)(20 + 220 * t), (unsigned char)(20 + 220 * t), (unsigned char)(40 + 200 * t), 255 };
            if (relief) {
                const float d = 2.0f * step * f.cell * 1000.0f;
                const float gx = (f.at(i + step, j) - f.at(i - step, j)) / d, gy = (f.at(i, j + step) - f.at(i, j - step)) / d;
                const float light = std::clamp((0.55f * gx - 0.55f * gy + 0.63f) / sqrtf(gx * gx + gy * gy + 1.0f), 0.0f, 1.0f); // sun north-west
                const float m = v * 0.001f, k = 0.35f + 0.85f * light;
                const float base[3] = { m <= 0 ? 60.0f : m < 100 ? 112.0f : m < 300 ? 140.0f : m < 700 ? 158.0f : 200.0f,
                                        m <= 0 ? 100.0f : m < 100 ? 140.0f : m < 300 ? 146.0f : m < 700 ? 136.0f : 196.0f,
                                        m <= 0 ? 170.0f : m < 100 ? 84.0f : m < 300 ? 96.0f : m < 700 ? 104.0f : 190.0f };
                c = { (unsigned char)std::min(255.0f, base[0] * k), (unsigned char)std::min(255.0f, base[1] * k), (unsigned char)std::min(255.0f, base[2] * k), 255 };
            }
            if (area && lake) { // any node under the pixel, so thin rivers show
                const int64_t wx = i * f.cell, wy = j * f.cell;
                bool river = false, pool = false;
                for (int64_t dj = 0; dj < step; ++dj)
                    for (int64_t di = 0; di < step; ++di) {
                        const int64_t ax = FloorDiv(wx + di * f.cell, area->cell), ay = FloorDiv(wy - dj * f.cell, area->cell);
                        river = river || area->at(ax, ay) >= minArea;
                        pool = pool || lake->at(ax, ay) > 1000;
                    }
                if (river) c = { 30, 90, 200, 255 };
                if (pool) c = { 70, 140, 220, 255 };
            }
            uint8_t* at = &px[((size_t)y * w + x) * 3]; at[0] = c.r; at[1] = c.g; at[2] = c.b;
        }
    WritePng(path, w, h, px);
}

void Picture(const Field& f, const Box& box, const std::string& path, int maxPx) { Draw(f, nullptr, nullptr, 0, box, path, maxPx); }
void Map(const Field& height, const Field& area, const Field& lake, int32_t minArea, const Box& box, const std::string& path, int maxPx) {
    Draw(height, &area, &lake, minArea, box, path, maxPx);
}

} // namespace stack
#endif
