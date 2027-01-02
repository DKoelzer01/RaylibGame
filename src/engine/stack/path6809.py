#!/usr/bin/env python3
"""#6809 paper test of the river path (order: board 18751). PROBE, NEVER MERGED. Written and pushed BEFORE the run.

PASS LINE (all three worlds together, seeds 42 / 7 / 1234):
  A. at most 10 of the 30 old places are faults (fault: rise on the new path still over half the old cut), AND
  B. none of the new 30 deepest rises (10 per seed) is deeper than the median of the old 30 cuts, 8.54 m.
Met: report it, build nothing. Missed: list by cause; no second variant.

METHOD
  Worlds  baked with the flags of the step 1 run that gave the old places (--km 24 --list thin --ice --under --weather --no-creek
          --no-order, RAYLIBGAME_STACK_LEVEL=1 for that bake only; no default changes). Step 2 and the land switch off.
  Ground  the stored slopes10.height at 10 m. Nothing is cut on it. course10 only prints its river nodes (spot, anchor, width).
  Rivers  25 m nodes of 1 km2 up that drain on, as course10 takes them.
  Anchors course10's anchors, plus (forced run length) the lower node of every link that crosses an 800 m world grid line, plus the
          first and last node of the river in a held lake (lake ends). Held lake: as item 1, on slopes10: 25 m lake at its median
          level, min(level, fill of the 10 m ground) over 0.5 m above the ground somewhere on the lake.
  Pin     an anchor's 10 m node: the lowest within 30 m of its laid place (course10's smoothed and noise-bent spot); ties: lowest
          y, then x. It reads that node alone, so all arms meet.
  Path    per run (anchor to anchor), 8 sides, in the nodes within 100 m of the polyline through the run's laid places (no meander
          loops). The way in the minimum spanning tree with edge order (higher end, lower end, y/x of the two nodes): a lowest
          highest way whose every piece is one too, ties on world coordinates only. Runs inside a held lake get no path.
  Rise    going downstream over the whole tree of path nodes, F = lowest ground so far (a held lake restarts it at min(level,
          fill) where that is over the ground); excess = ground - F; 0 at the sea. A rise: a connected stretch over 0.10 m,
          its depth the largest excess.
  Old     the 30 places and cuts of the corridor check. The river node within 60 m whose area is nearest the place's; the runs
          of 8 nodes up and down from it; the largest excess on their path nodes within 100 m of the place. No node: a fault.
  Length  sum of the lattice steps (and the same after 1-2-1 smoothing, 3 times), against the pieces course10 draws today.
  Banks   at each path node outside held lakes and the sea: water = F + course10's depth there; the ground max(10 m, half width)
          to both sides of the path must reach it. Count the nodes where one side or both do not.
  Halo    a run fits if the larger side of its corridor's box + 100 m (reach) + 210 m (6 nodes read for a place) <= 1500 m.
CONTROL (not part of the pass line): the same rise on the laid places' polyline on slopes10, i.e. today's course without loops.
CAUSES (only read if missed), in this order, for each old fault and each new rise over 8.54 m:
  1. slopes10 raised it: the same path on slopes10's own input ground (height - scree) rises at most half as much.
  2. the pins: one path with no pins between, 500 m up to 500 m down, same corridor, rises at most half as much.
  3. neither: no way within 100 m.
Usage: path6809.py <folder: .fld files> <folder: course10 dump> <seed>
"""
import array
import glob
import heapq
import math
import os
import struct
import sys

GRID, PIN, WIDE, OVER, HALO = 800, 30, 100, 100, 1500
MEDIAN = 8.54
OLD = {  # seed: (x, y, cut m, km2)
    42: [(16323, 6409, 17.04, 2.8), (22488, 5239, 14.13, 3.8), (18958, 2023, 12.06, 1.2), (17384, 17010, 11.70, 1.3), (15653, 6286, 11.13, 2.3),
         (7547, 6964, 10.97, 2.6), (15768, 12300, 8.61, 1.7), (22330, 10763, 8.47, 2.5), (8696, 4322, 8.44, 1.4), (17900, 23290, 8.19, 3.6)],
    7: [(4913, 13287, 23.07, 1.7), (10901, 7471, 15.91, 1.6), (5167, 13881, 12.01, 2.7), (10493, 1820, 9.92, 2.0), (5347, 15489, 9.51, 1.0),
        (10511, 5764, 9.26, 54.0), (5149, 13890, 8.93, 2.7), (9528, 15780, 8.70, 94.7), (4862, 13256, 8.41, 1.6), (5117, 13325, 8.40, 3.4)],
    1234: [(15681, 18361, 7.48, 2.5), (22608, 13333, 3.44, 3.4), (22570, 19850, 3.40, 7.2), (16420, 16280, 3.38, 2.2), (11584, 18576, 3.37, 43.6),
           (10534, 22550, 3.31, 1.4), (13696, 21200, 3.28, 22.5), (14780, 5950, 3.28, 1.5), (23794, 6616, 3.19, 40.3), (12295, 17852, 3.10, 41.5)],
}


class Fld:
    def __init__(self, folder, name):
        with open(os.path.join(folder, name + '.fld'), 'rb') as f:
            b = f.read()
        _, _, _, self.i0, self.j0, self.w, self.h, self.cell, _ = struct.unpack('<8sQQqqiiii', b[:56])
        self.v = array.array('i')
        self.v.frombytes(b[56:])

    def at(self, i, j):
        i, j = min(max(i - self.i0, 0), self.w - 1), min(max(j - self.j0, 0), self.h - 1)
        return self.v[j * self.w + i]

    def lin(self, x, y):
        i, j = math.floor(x / self.cell), math.floor(y / self.cell)
        u, v = x / self.cell - i, y / self.cell - j
        return (self.at(i, j) * (1 - u) + self.at(i + 1, j) * u) * (1 - v) + (self.at(i, j + 1) * (1 - u) + self.at(i + 1, j + 1) * u) * v


def held_lakes(folder):  # 25 m node -> min(level, fill) mm, for the nodes of held lakes
    high, lake, ground = Fld(folder, 'rivers25.height'), Fld(folder, 'rivers25.lake'), Fld(folder, 'slopes10.height')
    assert ground.cell == 10 and not ground.i0 and not ground.j0 and not lake.i0 and not lake.j0
    W, H = lake.w, lake.h
    n = (W - 1) * 25 // 10 + 1
    g = array.array('i', (ground.at(i, j) for j in range(n) for i in range(n)))
    NONE = -2147483648
    fill = array.array('i', [NONE]) * (n * n)
    heap = []
    for j in range(n):
        for i in range(n):
            k = j * n + i
            if i in (0, n - 1) or j in (0, n - 1) or g[k] <= 0:
                fill[k] = max(g[k], 0)
                heap.append((fill[k], k))
    heapq.heapify(heap)
    around = (-n - 1, -n, -n + 1, -1, 1, n - 1, n, n + 1)
    while heap:
        top, k = heapq.heappop(heap)
        i = k % n
        for d in around:
            m = k + d
            if 0 <= m < n * n and abs(m % n - i) <= 1 and fill[m] == NONE:
                fill[m] = v = g[m] if g[m] > top else top
                heapq.heappush(heap, (v, m))
    out, seen, count = {}, set(), [0, 0]
    for k in range(W * H):
        a = (k % W, k // W)
        if lake.v[k] <= 500 or a in seen:
            continue
        q = [a]
        seen.add(a)
        for i, j in q:
            for b in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1)):
                if 0 <= b[0] < W and 0 <= b[1] < H and b not in seen and lake.v[b[1] * W + b[0]] > 500:
                    seen.add(b)
                    q.append(b)
        level = sorted(high.v[j * W + i] + lake.v[j * W + i] for i, j in q)[len(q) // 2]
        best, sill = 0, None
        for i, j in q:
            x, y = i * 25, j * 25
            for a_ in range(max(0, (x - 12 + 9) // 10), min(n - 1, (x + 12) // 10) + 1):
                for b in range(max(0, (y - 12 + 9) // 10), min(n - 1, (y + 12) // 10) + 1):
                    d = min(level, fill[b * n + a_]) - g[b * n + a_]
                    if d > best:
                        best, sill = d, fill[b * n + a_]
        count[best > 500] += 1
        if best > 500:
            for node in q:
                out[node] = min(level, sill)
    print('lakes: %d held, %d not held' % (count[1], count[0]))
    return out


def load_dump(folder):
    nodes, pieces, grid = {}, [], {}
    for path in sorted(glob.glob(os.path.join(folder, 't_*.txt'))):
        for line in open(path):
            f = line.split()
            v = [int(x) for x in f[1:]]
            if f[0] == 'N':
                I, J, ni, nj, area, sx, sy, anchor, lake, half, deep, z, nz, looped = v
                nodes[(I, J)] = dict(next=(ni, nj), area=area, x=sx / 10, y=sy / 10, anchor=anchor, lake=lake, half=half / 10, deep=deep, z=z, nz=nz, looped=looped)
            elif f[0] == 'P':
                pieces.append((v[0], v[1] / 10, v[2] / 10, v[3] / 10, v[4] / 10, v[5] / 10))
            elif f[0] == 'G':
                grid[(v[0], v[1])] = v[2:]
    return nodes, pieces, grid


def seg_dist(px, py, a, b):
    vx, vy = b[0] - a[0], b[1] - a[1]
    u = max(0.0, min(1.0, ((px - a[0]) * vx + (py - a[1]) * vy) / (vx * vx + vy * vy or 1.0)))
    return math.hypot(px - a[0] - vx * u, py - a[1] - vy * u)


def corridor(line):
    out = set()
    for a, b in zip(line, line[1:]):
        for i in range(int(math.floor((min(a[0], b[0]) - WIDE) / 10)), int((max(a[0], b[0]) + WIDE) / 10) + 1):
            for j in range(int(math.floor((min(a[1], b[1]) - WIDE) / 10)), int((max(a[1], b[1]) + WIDE) / 10) + 1):
                if (i, j) not in out and seg_dist(i * 10, j * 10, a, b) <= WIDE:
                    out.add((i, j))
    return out


def mst_path(ground, allowed, s, t):  # s, t: (i, j)
    h = lambda n: ground.at(*n)

    def key(a, b):
        ha, hb = h(a), h(b)
        ca, cb = (a[1], a[0]), (b[1], b[0])
        return (max(ha, hb), min(ha, hb), min(ca, cb), max(ca, cb))

    back, heap = {s: None}, []

    def grow(n):
        for u in (-1, 0, 1):
            for v in (-1, 0, 1):
                m = n[0] + u, n[1] + v
                if (u or v) and m in allowed and m not in back:
                    heapq.heappush(heap, (key(n, m), m, n))
    grow(s)
    while t not in back:
        _, m, n = heapq.heappop(heap)
        if m in back:
            continue
        back[m] = n
        grow(m)
    way = [t]
    while way[-1] != s:
        way.append(back[way[-1]])
    return way[::-1]


class River:
    def __init__(self, nodes, held):
        self.n = nodes
        self.held = held
        self.next = {k: (v['next'] if v['next'] in nodes else None) for k, v in nodes.items()}
        self.donors = {k: [] for k in nodes}
        for k, r in self.next.items():
            if r is not None:
                self.donors[r].append(k)
        anchors = {k for k, v in nodes.items() if v['anchor'] or self.next[k] is None or not self.donors[k]}
        for k, r in self.next.items():
            if r is not None and (k[0] * 25 // GRID != r[0] * 25 // GRID or k[1] * 25 // GRID != r[1] * 25 // GRID):
                anchors.add(r)
        for k in nodes:
            if k in held and (not self.donors[k] or any(d not in held for d in self.donors[k]) or self.next[k] is None or self.next[k] not in held):
                anchors.add(k)
        self.anchors = anchors
        self.runs = []
        for a in sorted(anchors):
            if self.next[a] is None:
                continue
            run = [a]
            while True:
                r = self.next[run[-1]]
                run.append(r)
                if r in anchors:
                    break
            self.runs.append(run)
        self.lake = [all(k in held for k in r) for r in self.runs]
        # upstream first
        into = {}
        for i, r in enumerate(self.runs):
            into.setdefault(r[-1], []).append(i)
        self.order, done = [], set()
        for i in range(len(self.runs)):
            stack = [i]
            while stack:
                q = stack[-1]
                if q in done:
                    stack.pop()
                    continue
                need = [u for u in into.get(self.runs[q][0], ()) if u not in done]
                if need:
                    stack += need
                else:
                    done.add(q)
                    self.order.append(q)
                    stack.pop()
        assert len(self.order) == len(self.runs)

    def spot(self, k):
        return self.n[k]['x'], self.n[k]['y']

    def walk(self, k, count, up):
        out = []
        for _ in range(count):
            k = max(self.donors[k], key=lambda d: (self.n[d]['area'], d), default=None) if up else self.next[k]
            if k is None:
                break
            out.append(k)
        return out


def evaluate(rv, paths, height):
    """paths: run -> [(x, y)] from pin to pin. Records of path nodes with F and excess, and the edges between them."""
    recs, edges, atpin, fin = [], [], {}, {}

    def record(x, y, F, run, node):
        z = height(x, y)
        low = rv.held.get(node) if node is not None else None
        if low is not None and low > z:
            F, exc = low, 0
        else:
            F = z if F is None else min(F, z)
            exc = 0 if z <= 0 else z - F
        recs.append(dict(x=x, y=y, z=z, F=F, exc=exc, run=run))
        return len(recs) - 1

    for q in rv.order:
        run, path = rv.runs[q], paths[q]
        a, b = run[0], run[-1]
        if a not in atpin:
            atpin[a] = record(*path[0], fin.get(a), q, a)
        last, F = atpin[a], recs[atpin[a]]['F']
        for x, y in path[1:-1]:
            i = record(x, y, F, q, None)
            edges.append((last, i))
            last, F = i, recs[i]['F']
        x, y = path[-1]
        z = height(x, y)
        F = min(F, z)
        fin[b] = min(F, fin.get(b, F))
        low = rv.held.get(b)
        if low is not None and low > z:  # a held lake restarts F
            fin[b] = low
        if b not in atpin:
            atpin[b] = len(recs)
            recs.append(dict(x=x, y=y, z=z, F=fin[b], exc=0 if z <= 0 else max(0, z - fin[b]), run=q))
        else:
            r = recs[atpin[b]]
            r['F'], r['exc'] = fin[b], 0 if r['z'] <= 0 else max(0, r['z'] - fin[b])
        edges.append((last, atpin[b]))
    return recs, edges, atpin


def rises(recs, edges):  # [(depth mm, crest record, nodes)], deepest first
    root = list(range(len(recs)))

    def find(p):
        while root[p] != p:
            root[p] = root[root[p]]
            p = root[p]
        return p
    for a, b in edges:
        if recs[a]['exc'] > OVER and recs[b]['exc'] > OVER:
            root[find(a)] = find(b)
    got = {}
    for p, r in enumerate(recs):
        if r['exc'] > OVER:
            got.setdefault(find(p), []).append(p)
    return sorted(((recs[c]['exc'], c, len(v)) for v in got.values() for c in [max(v, key=lambda p: recs[p]['exc'])]), reverse=True)


def sample(line, gap=10.0):
    out, left = [line[0]], gap
    for a, b in zip(line, line[1:]):
        d = math.dist(a, b)
        at = left
        while at <= d and d:
            out.append((a[0] + (b[0] - a[0]) * at / d, a[1] + (b[1] - a[1]) * at / d))
            at += gap
        left = at - d
    out.append(line[-1])
    return out


def length(p):
    return sum(math.dist(a, b) for a, b in zip(p, p[1:]))


def smooth(p):
    for _ in range(3):
        p = [p[0]] + [((p[i - 1][0] + 2 * p[i][0] + p[i + 1][0]) / 4, (p[i - 1][1] + 2 * p[i][1] + p[i + 1][1]) / 4) for i in range(1, len(p) - 1)] + [p[-1]]
    return p


def main():
    folder, dump, seed = sys.argv[1], sys.argv[2], int(sys.argv[3])
    sys.stdout.reconfigure(line_buffering=True)
    nodes, pieces, grid = load_dump(dump)
    ground = Fld(folder, 'slopes10.height')
    scree = Fld(folder, 'slopes10.scree')
    held = held_lakes(folder)
    rv = River(nodes, {k: v for k, v in held.items() if k in nodes})
    live = [q for q in range(len(rv.runs)) if not rv.lake[q]]
    print('seed %d: %d river nodes, %d anchors, %d runs (%d in held lakes)' % (seed, len(nodes), len(rv.anchors), len(rv.runs), len(rv.runs) - len(live)))

    pin = {}
    for a in rv.anchors:
        x, y = rv.spot(a)
        near = [(i, j) for i in range(int(x // 10) - 3, int(x // 10) + 5) for j in range(int(y // 10) - 3, int(y // 10) + 5) if math.hypot(i * 10 - x, j * 10 - y) <= PIN]
        pin[a] = min(near, key=lambda n: (ground.at(*n), n[1], n[0]))

    paths, unfit, widest = {}, 0, 0
    for q in range(len(rv.runs)):  # a run inside a held lake: its two pins only, so that F passes
        if rv.lake[q]:
            paths[q] = [tuple(10.0 * c for c in pin[k]) for k in (rv.runs[q][0], rv.runs[q][-1])]
    for q in live:
        run = rv.runs[q]
        s, t = pin[run[0]], pin[run[-1]]
        allowed = corridor([rv.spot(k) for k in run])
        assert s in allowed and t in allowed
        side = max(max(n[d] for n in allowed) - min(n[d] for n in allowed) for d in (0, 1)) * 10
        widest = max(widest, side + 100 + 210)
        unfit += side + 100 + 210 > HALO
        paths[q] = [(i * 10.0, j * 10.0) for i, j in mst_path(ground, allowed, s, t)]
        if len(paths[q]) == 1:
            paths[q] *= 2
    print('HALO seed %d: %d runs did not fit (largest need %.0f of %d m)' % (seed, unfit, widest, HALO))

    slopes = lambda x, y: ground.lin(x, y)
    before = lambda x, y: ground.lin(x, y) - scree.lin(x, y)
    new = evaluate(rv, paths, slopes)
    inp = evaluate(rv, paths, before)
    laid = {q: sample([rv.spot(k) for k in rv.runs[q]]) for q in range(len(rv.runs))}
    ctl = evaluate(rv, laid, slopes)
    assert len(inp[0]) == len(new[0])

    today = sum(math.hypot(p[3] - p[1], p[4] - p[2]) for p in pieces)
    lakekm = sum(length([rv.spot(k) for k in rv.runs[q]]) for q in range(len(rv.runs)) if rv.lake[q])
    raw = sum(length(paths[q]) for q in live) + lakekm
    soft = sum(length(smooth(paths[q])) for q in live) + lakekm
    print('LEN seed %d: today %.1f km, new %.1f km (%+.1f %%), new smoothed %.1f km (%+.1f %%)' % (
        seed, today / 1000, raw / 1000, 100 * (raw / today - 1), soft / 1000, 100 * (soft / today - 1)))

    def near_runs(x, y, km2):
        close = [k for k in nodes if math.hypot(rv.n[k]['x'] - x, rv.n[k]['y'] - y) <= 60]
        if not close:
            return None, set()
        k = min(close, key=lambda k: (abs(math.log(rv.n[k]['area'] / (km2 * 1000))), math.hypot(rv.n[k]['x'] - x, rv.n[k]['y'] - y)))
        chain = set([k] + rv.walk(k, 8, True) + rv.walk(k, 8, False))
        return k, {q for q in range(len(rv.runs)) if chain & set(rv.runs[q])}

    def at_place(recs, runs, atpin, x, y):  # records of these runs (their pins too) within 100 m
        ids = {i for i, r in enumerate(recs) if r['run'] in runs} | {atpin[a] for q in runs for a in (rv.runs[q][0], rv.runs[q][-1])}
        return [i for i in ids if math.hypot(recs[i]['x'] - x, recs[i]['y'] - y) <= 100]

    def unpinned(k, x, y):
        chain = rv.walk(k, 20, True)[::-1] + [k] + rv.walk(k, 20, False)
        line = [rv.spot(c) for c in chain]
        allowed = corridor(line)
        ends = []
        for p in (line[0], line[-1]):
            ends.append(min((n for n in allowed if math.hypot(n[0] * 10 - p[0], n[1] * 10 - p[1]) <= PIN), key=lambda n: (ground.at(*n), n[1], n[0])))
        recs, atpin = new[0], new[2]
        F = next((recs[atpin[c]]['F'] for c in chain if c in atpin), None)
        worst = 0
        for i, j in mst_path(ground, allowed, *ends):
            z = ground.at(i, j)
            F = z if F is None else min(F, z)
            if math.hypot(i * 10 - x, j * 10 - y) <= 100 and z > 0:
                worst = max(worst, z - F)
        return worst

    def cause(k, ids, x, y, rise):
        was = max((inp[0][i]['exc'] for i in ids), default=0)
        free = unpinned(k, x, y)
        what = 'slopes10 raised it' if was <= rise / 2 else 'the pins' if free <= rise / 2 else 'no way within 100 m'
        return '%s (input ground %.2f, no pins %.2f)' % (what, was / 1000, free / 1000)

    faults = 0
    for r, (x, y, cut, km2) in enumerate(OLD[seed]):
        k, runs = near_runs(x, y, km2)
        ids = at_place(new[0], runs, new[2], x, y) if runs else []
        cids = at_place(ctl[0], runs, ctl[2], x, y) if runs else []
        rise = max((new[0][i]['exc'] for i in ids), default=None)
        control = max((ctl[0][i]['exc'] for i in cids), default=None)
        bad = rise is None or rise > cut * 500
        faults += bad
        why = cause(k, ids, x, y, rise) if bad and rise is not None else ''
        low = min((new[0][i] for i in ids), key=lambda s: -s['exc'], default=None)
        print('OLD seed %d #%d: cut %.2f at %d %d, new path rise %s (ground %s over F %s), today line on slopes10 %s: %s %s' % (
            seed, r + 1, cut, x, y, 'none' if rise is None else '%.2f' % (rise / 1000), low and '%.2f' % (low['z'] / 1000), low and '%.2f' % (low['F'] / 1000),
            'none' if control is None else '%.2f' % (control / 1000), 'FAULT' if bad else 'ok', why))
    print('FAULTS seed %d: %d of %d' % (seed, faults, len(OLD[seed])))

    for what, set_ in (('new path', new), ('control: today line', ctl)):
        all_ = rises(set_[0], set_[1])
        print('RISES seed %d %s: %d rises, over %.2f m: %d; over 5 m: %d' % (seed, what, len(all_), MEDIAN, sum(d > MEDIAN * 1000 for d, _, _ in all_), sum(d > 5000 for d, _, _ in all_)))
    every = rises(new[0], new[1])
    over = [e for e in every if e[0] > MEDIAN * 1000]
    tally = {}
    for rank, (depth, c, count) in enumerate(every):
        if rank >= 10 and depth <= MEDIAN * 1000:
            break
        rec = new[0][c]
        run = rv.runs[rec['run']]
        k = min(run, key=lambda n: math.hypot(rv.n[n]['x'] - rec['x'], rv.n[n]['y'] - rec['y']))
        ids = at_place(new[0], near_runs(rec['x'], rec['y'], rv.n[k]['area'] / 1000)[1] | {rec['run']}, new[2], rec['x'], rec['y'])
        why = cause(k, [c], rec['x'], rec['y'], depth)
        if depth > MEDIAN * 1000:
            name = why.split(' (')[0]
            tally[name] = tally.get(name, 0) + 1
        print('NEW seed %d #%d: rise %.2f m at %.0f %.0f, %d nodes, %.1f km2, ground %.2f: %s' % (seed, rank + 1, depth / 1000, rec['x'], rec['y'], count, rv.n[k]['area'] / 1000, rec['z'] / 1000, why))
    print('OVER seed %d: %d new rises over %.2f m, by cause %s' % (seed, len(over), MEDIAN, tally))

    # (added after the run that missed, print only; the method and the pass line above are unchanged) where each crest over
    # MEDIAN stands against its own run's pins
    def shape(c):
        rec = new[0][c]
        q = rec['run']
        path = paths[q]
        at = min(range(len(path)), key=lambda i: math.hypot(path[i][0] - rec['x'], path[i][1] - rec['y']))
        a, b = ground.lin(*path[0]), ground.lin(*path[-1])
        low = min(ground.lin(*p) for p in path[:at + 1])
        what = 'under the run start' if rec['z'] <= a else 'over the run start, under the lower pin' if rec['z'] <= b else 'over both pins'
        return what, 'upper pin %.2f, lowest on the run before it %.2f, crest %.2f, F %.2f, lower pin %.2f, %d path nodes' % (a / 1000, low / 1000, rec['z'] / 1000, rec['F'] / 1000, b / 1000, len(path))
    tally = {}
    for rank, (depth, c, count) in enumerate(over):
        what, text = shape(c)
        tally[what] = tally.get(what, 0) + 1
        if rank < 3:
            print('WHY seed %d rise %.2f: %s; %s' % (seed, depth / 1000, what, text))
            q = new[0][c]['run']
            print('WHY   path ground: ' + ' '.join('%.0f' % (ground.lin(*p) / 1000) for p in paths[q]))
    print('WHYSUM seed %d: crests over %.2f m: %s' % (seed, MEDIAN, tally))
    for r, (x, y, cut, km2) in enumerate(OLD[seed]):
        k, runs = near_runs(x, y, km2)
        ids = at_place(new[0], runs, new[2], x, y) if runs else []
        c = max(ids, key=lambda i: new[0][i]['exc'], default=None)
        if c is None:
            print('WHYOLD seed %d #%d: nearest river node %.0f m from the place' % (seed, r + 1, min(math.hypot(v['x'] - x, v['y'] - y) for v in nodes.values())))
        elif new[0][c]['exc'] > cut * 500:
            print('WHYOLD seed %d #%d: %s; %s' % ((seed, r + 1) + shape(c)))

    # banks
    chains = {}
    for q in live:
        run, path = rv.runs[q], paths[q]
        F = new[0][new[2][run[0]]]['F']
        total = one = both = 0
        for i, (x, y) in enumerate(path):
            z = ground.lin(x, y)
            F = min(F, z)
            if i == len(path) - 1:
                break  # the end pin belongs to the next run
            k = min(run, key=lambda n: math.hypot(rv.n[n]['x'] - x, rv.n[n]['y'] - y))
            if k in rv.held or z <= 0:
                continue
            a, b = path[max(0, i - 2)], path[min(len(path) - 1, i + 2)]
            d = math.dist(a, b)
            if not d:
                continue
            ux, uy = (b[0] - a[0]) / d, (b[1] - a[1]) / d
            off = max(10.0, rv.n[k]['half'])
            water = F + rv.n[k]['deep']
            low = sum(ground.lin(x - uy * s * off, y + ux * s * off) < water for s in (1, -1))
            total += 1
            one += low == 1
            both += low == 2
        chains[q] = (total, one, both)
    total, one, both = (sum(v[i] for v in chains.values()) for i in range(3))
    print('BANKS seed %d: %d of %d path nodes without ground on both sides at water level (%.1f %%): one side %d, both %d' % (
        seed, one + both, total, 100 * (one + both) / max(1, total), one, both))

    if seed == 42:
        points(folder, pieces, grid)


def points(folder, pieces, grid):  # part 2: course10 at the three point cuts
    final, course = Fld(folder, 'weather5.height'), Fld(folder, 'course10.height')

    def node(x, y):
        return (int(math.floor(x / 10 + .5)) * 10, int(math.floor(y / 10 + .5)) * 10)

    def show(x, y):
        k = node(x, y)
        g = grid.get(k)
        if g is None:
            return 'no print'
        h, out, lake, water, sink, cap, bed, z, half, depth, d = g
        big = 2147483647
        return '%d %d: in %.2f out %.2f cut %.2f lake %.2f to-edge %.2f sink %.2f cap %s bed %s%s final %.2f' % (
            k[0], k[1], h / 1000, out / 1000, (h - out) / 1000, lake / 1000, water / 1000, sink / 1000,
            '-' if cap == big else '%.2f' % (cap / 1000), '-' if bed == big else '%.2f' % (bed / 1000),
            '' if bed == big else ' (level %.2f half %.1f depth %.2f dist %.1f)' % (z / 1000, half / 10, depth / 1000, d / 10), final.lin(*k) / 1000)

    for x, y in ((15768, 12300), (22330, 10763), (17900, 23290)):
        near = [p for p in pieces if min(math.hypot(p[1] - x, p[2] - y), math.hypot(p[3] - x, p[4] - y)) <= 90]
        starts = {(p[1], p[2]): p for p in near}
        ends = {(p[3], p[4]) for p in near}
        heads = sorted(k for k in starts if k not in ends) or sorted(starts)[:1]
        for head in heads:
            line, half, at = [head], [], head
            while at in starts and len(half) < 200:
                p = starts[at]
                at = (p[3], p[4])
                line.append(at)
                half.append(p[5])
            if min(math.hypot(a - x, b - y) for a, b in line) > 40:
                continue
            pts = [p for p in sample(line) if math.hypot(p[0] - x, p[1] - y) <= 70]
            print('POINT %d %d: drawn line, upstream first, every 10 m; half width %.1f m' % (x, y, max(half)))
            for i, (a, b) in enumerate(pts):
                p, q = pts[max(0, i - 1)], pts[min(len(pts) - 1, i + 1)]
                d = math.dist(p, q) or 1
                ux, uy = (q[0] - p[0]) / d, (q[1] - p[1]) / d
                off = max(half) + 8
                print('POINT   %s%2d middle %s' % ('*' if math.hypot(a - x, b - y) < 8 else ' ', i, show(a, b)))
                for side, s in (('L', 1), ('R', -1)):
                    print('POINT        bank %s %s' % (side, show(a - uy * s * off, b + ux * s * off)))
        print('POINT %d %d: the 10 m nodes within 15 m' % (x, y))
        for i in range((x - 20) // 10 * 10, x + 30, 10):
            for j in range((y - 20) // 10 * 10, y + 30, 10):
                if math.hypot(i - x, j - y) <= 15:
                    print('POINT      %s' % show(i, j))


if __name__ == '__main__':
    main()
