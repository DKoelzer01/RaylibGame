#!/usr/bin/env python3
"""#6809 half page (board 18860 / 18867). PROBE, NEVER MERGED. Print only: reads the worlds and paths of test 2, changes nothing.

SPLIT  rise of the ground over the running minimum along a line, for lines x grounds, all with ONE run set (confluence to
       confluence) and one lake rule (a point whose nearest river node is in a held lake lifts F to the lake's level).
       Lines: A raw 25 m chain; B smoothed (6 nodes each way); C B + noise bends (the laid places); D the drawn pieces (loops).
       Grounds: H rivers25 height + lake depth (the 25 m solve's own surface, line A only); G0 slopes10's input; G1 slopes10.
CLASSES of that rise on the new path (test 2, paths_100), on today's line, and what course10 really cuts along its own line.
LIFT   the river entries below a held lake's level: covered by the 25 m pond nodes, reached at that level, held or spilling.
Usage: path6809c.py <folder: .fld files> <folder: dump with paths_100> <seed>
"""
import array
import heapq
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import path6809 as t1
import path6809b as t2


def smoothed(rv, k):  # layers_course.h place() before the noise, m
    up, dn, q = [], [], k
    best = lambda n: max(rv.donors[n], key=lambda d: (rv.n[d]['area'], -d[1], -d[0]), default=None)
    while len(up) < 6 and (q := best(q)) is not None:
        up.append(q)
    q = k
    while len(dn) < 6 and (q := rv.next[q]) is not None:
        dn.append(q)
    r = min(len(up), len(dn))
    items = [(k, 7)] + [(up[i], 6 - i) for i in range(r)] + [(dn[i], 6 - i) for i in range(r)]
    w = sum(v for _, v in items)
    return tuple(sum(n[d] * 250 * v for n, v in items) // w / 10 for d in (0, 1))


def flood(g, n):  # priority flood: the level a node's water spills at (as path6809.held_lakes)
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
    return fill


def main():
    folder, dump, seed = sys.argv[1], sys.argv[2], int(sys.argv[3])
    sys.stdout.reconfigure(line_buffering=True)
    nodes, pieces, _ = t1.load_dump(dump)
    ground, scree = t1.Fld(folder, 'slopes10.height'), t1.Fld(folder, 'slopes10.scree')
    high, lake = t1.Fld(folder, 'rivers25.height'), t1.Fld(folder, 'rivers25.lake')
    held = {k: v for k, v in t1.held_lakes(folder).items() if k in nodes}

    # ---- SPLIT
    plain = t2.River(nodes, {})
    sm = {k: smoothed(plain, k) for k in nodes}
    moved = sorted(math.dist(sm[k], plain.spot(k)) for k in nodes)
    print('CHECK seed %d noise move m: median %.1f, 99%% %.1f, max %.1f' % (seed, moved[len(moved) // 2], moved[int(len(moved) * .99)], moved[-1]))
    follow = {}
    for p in pieces:
        follow.setdefault((p[1], p[2]), (p[3], p[4]))
    broken = [0]

    def drawn(run):
        at, end = plain.spot(run[0]), plain.spot(run[-1])
        out, tries = [at], 0
        while math.dist(at, end) > .05 and at in follow and tries < 2000:
            at = follow[at]
            out.append(at)
            tries += 1
        if math.dist(at, end) > 1:
            broken[0] += 1
            return [plain.spot(k) for k in run]
        return out

    lines = {'A': {}, 'B': {}, 'C': {}, 'D': {}}
    for q, run in enumerate(plain.runs):
        lines['A'][q] = t1.sample([(k[0] * 25.0, k[1] * 25.0) for k in run])
        lines['B'][q] = t1.sample([sm[k] for k in run])
        lines['C'][q] = t1.sample([plain.spot(k) for k in run])
        lines['D'][q] = t1.sample(drawn(run))
    print('CHECK seed %d drawn chains not closed: %d of %d runs' % (seed, broken[0], len(plain.runs)))

    def nearest(run, pts, x, y):
        return min(run, key=lambda n: (pts(n)[0] - x) ** 2 + (pts(n)[1] - y) ** 2)

    def measure(line, height, pond):
        fin, vol, km, rec, edges = {}, 0.0, [0.0, 0.0, 0.0], [], []
        pts = (lambda n: (n[0] * 25, n[1] * 25)) if line == 'A' else (lambda n: sm[n]) if line == 'B' else plain.spot
        atend = {}
        for q in plain.order:
            run, path = plain.runs[q], lines[line][q]
            F, prev, last = fin.get(run[0]), None, atend.get(run[0])
            for x, y in path:
                z = height(x, y)
                k = nearest(run, pts, x, y)
                L = held.get(k) if pond else None
                if L is not None and L > z:
                    F, exc = L, 0
                else:
                    F = z if F is None else min(F, z)
                    exc = 0 if z <= 0 else z - F
                rec.append(dict(exc=exc))
                if last is not None:
                    edges.append((last, len(rec) - 1))
                last = len(rec) - 1
                if prev is not None:
                    step = math.dist(prev, (x, y))
                    vol += exc * step * max(10.0, 2 * nodes[k]['half']) / 1000
                    for i, t in enumerate((500, 2000, 8540)):
                        km[i] += step * (exc > t)
                prev = (x, y)
            b = run[-1]
            fin[b] = min(F, fin.get(b, F))
            atend.setdefault(b, last)
        r = t1.rises(rec, edges)
        return vol, [v / 1000 for v in km], len(r), r[0][0] / 1000 if r else 0

    surface = lambda x, y: high.lin(x, y) + lake.lin(x, y)
    g0 = lambda x, y: ground.lin(x, y) - scree.lin(x, y)
    g1 = lambda x, y: ground.lin(x, y)
    for line, gname, f, pond in [('A', 'H', surface, False)] + [(l, g, f, True) for l in 'ABCD' for g, f in (('G0', g0), ('G1', g1))]:
        vol, km, count, deep = measure(line, f, pond)
        print('SPLIT seed %d line %s ground %s: volume %.0f m3; km over 0.5/2/8.54 m: %.2f %.2f %.2f; rises over 0.1 m %d, deepest %.2f' % (seed, line, gname, vol, *km, count, deep))

    # the raw chain read at its 25 m nodes only (nothing between nodes, so no resample bumps)
    keep = dict(lines['A'])
    lines['A'] = {q: [(k[0] * 25.0, k[1] * 25.0) for k in run] for q, run in enumerate(plain.runs)}
    for gname, f in (('H', surface), ('G0', g0), ('G1', g1)):
        vol, km, count, deep = measure('A', f, gname != 'H')
        print('NODES seed %d line A at nodes ground %s: volume %.0f m3; km over 0.5/2/8.54 m: %.2f %.2f %.2f; deepest %.2f' % (seed, gname, vol, *km, deep))

    # ---- CLASSES
    rv = t2.River(nodes, held)
    pin, _, _ = t2.pins(rv, ground)
    paths = {}
    for s in open(os.path.join(dump, 'paths_100')):
        v = [int(x) for x in s.split()]
        q = rv.order[v[0]]
        paths[q] = [(v[i] * 10.0, v[i + 1] * 10.0) for i in range(6, 6 + 2 * v[5], 2)]
        if len(paths[q]) == 1:
            paths[q] *= 2
    laid = {q: t1.sample([rv.spot(k) for k in rv.runs[q]]) for q in range(len(rv.runs))}
    c10 = t1.Fld(folder, 'course10.height')

    def classes(name, set_, depth_of):
        km, count = [0.0] * 5, [0] * 5
        for q in range(len(rv.runs)):
            if rv.lake[q]:
                continue
            run, path = rv.runs[q], set_[q]
            for i in range(1, len(path)):
                x, y = path[i]
                k = nearest(run, rv.spot, x, y)
                d, deep = depth_of(q, i, x, y), rv.n[k]['deep']
                c = 0 if d <= 50 else 1 if d <= deep else 2 if d <= max(deep, 2000) else 3 if d <= 8540 else 4
                count[c] += 1
                km[c] += math.dist(path[i - 1], (x, y)) / 1000
        print('CLASS seed %d %s: none(<=0.05) | to channel depth | to 2 m | 2-8.54 m | over 8.54 m: km %s; nodes %s' % (seed, name, ' '.join('%.2f' % v for v in km), ' '.join(map(str, count))))

    def model(set_):  # ground - F per (run, point), test 2's evaluate
        recs, edges, atpin = t1.evaluate(rv, set_, g1)
        per, inner, done = {}, {}, set()
        for r in recs:
            inner.setdefault(r['run'], []).append(r)
        # a run's records in order: its own inner points, then its two pins
        def depth(q, i, x, y):
            if q not in done:
                done.add(q)
                for r in inner.get(q, []):
                    per[(q, round(r['x'], 2), round(r['y'], 2))] = r['exc']
                for a in (rv.runs[q][0], rv.runs[q][-1]):
                    r = recs[atpin[a]]
                    per.setdefault((q, round(r['x'], 2), round(r['y'], 2)), r['exc'])
            return per.get((q, round(x, 2), round(y, 2)), 0)
        return depth, t1.rises(recs, edges)

    for name, set_ in (('new path', paths), ('today line, same model', laid)):
        depth, r = model(set_)
        classes(name, set_, depth)
        print('CHECK seed %d %s: rises over 8.54 m %d, deepest %.2f' % (seed, name, sum(d > 8540 for d, _, _ in r), r[0][0] / 1000 if r else 0))
    classes('course10 real cut on its drawn line', {q: lines_drawn(rv.runs[q], nodes, follow) for q in range(len(rv.runs))}, lambda q, i, x, y: g1(x, y) - c10.lin(x, y))

    # ---- BANKS: test 2 took water = F + channel depth; with the level at F itself (bed = F - depth)
    for name, set_ in (('new path', paths), ('today line', laid)):
        recs, _, atpin = t1.evaluate(rv, set_, g1)
        for label, add in (('water F+depth', 1), ('water F', 0)):
            total = one = both = 0
            for q in range(len(rv.runs)):
                if rv.lake[q]:
                    continue
                run, path = rv.runs[q], set_[q]
                F = recs[atpin[run[0]]]['F']
                for i, (x, y) in enumerate(path[:-1]):
                    z = ground.lin(x, y)
                    F = min(F, z)
                    k = nearest(run, rv.spot, x, y)
                    if k in rv.held or z <= 0:
                        continue
                    a, b = path[max(0, i - 2)], path[min(len(path) - 1, i + 2)]
                    d = math.dist(a, b)
                    if not d:
                        continue
                    ux, uy = (b[0] - a[0]) / d, (b[1] - a[1]) / d
                    off = max(10.0, rv.n[k]['half'])
                    water = F + add * rv.n[k]['deep']
                    low = sum(ground.lin(x - uy * s * off, y + ux * s * off) < water for s in (1, -1))
                    total += 1
                    one += low == 1
                    both += low == 2
            print('BANKS seed %d %s %s: nodes %d, one side missing %d, both %d' % (seed, name, label, total, one, both))

    # ---- LIFT
    n = (lake.w - 1) * 25 // 10 + 1
    fill = flood(array.array('i', (ground.at(i, j) for j in range(n) for i in range(n))), n)
    newF = t1.evaluate(rv, paths, g1)
    # as export.h SampleGrid: a lake node among the 3 x 3 25 m nodes round the point (its level is over the point by choice of `under`)
    pond = lambda x, y: any(lake.at(int(x / 25 + .5) + u, int(y / 25 + .5) + v) > 500 for u in (-1, 0, 1) for v in (-1, 0, 1))
    rows = []
    for a in rv.lakepins:
        L = rv.held[a]
        if L <= ground.lin(*pin[a][0]):
            continue
        arrive = []
        for q in range(len(rv.runs)):
            if rv.runs[q][-1] == a and not rv.lake[q]:
                F = newF[0][newF[2][rv.runs[q][0]]]['F']
                arrive.append((min([F] + [ground.lin(*p) for p in paths[q][1:]]), q))
        if not arrive or L - min(arrive)[0] <= 500:
            continue
        low, q = min(arrive)
        back = paths[q][::-1]
        zs = [ground.lin(*p) for p in back]
        reach = 0  # points from the lake end until the ground first stands at the level
        while reach < len(zs) and zs[reach] < L:
            reach += 1
        under = [p for p, z in zip(back, zs) if z < L]
        deepest = min(range(len(zs)), key=lambda i: zs[i])
        x, y = back[deepest]
        spill = fill[int(y / 10 + .5) * n + int(x / 10 + .5)]
        rows.append(dict(lake=L, lift=L - low, here=L - zs[deepest] > 500, behind=deepest >= reach, holds=spill >= L, under=len(under),
                         inpond=sum(pond(*p) for p in under), pondlow=pond(x, y), reach=reach, barrier=max(zs[:deepest + 1]) - L))
    lakes = {}
    for r in rows:
        lakes.setdefault(r['lake'], []).append(r)
    med = lambda v: sorted(v)[len(v) // 2] if v else 0
    print('LIFT seed %d: entries over 0.5 m %d into %d lake levels; largest 3 lakes hold %s; median lift %.2f m, max %.2f' % (
        seed, len(rows), len(lakes), [len(v) for v in sorted(lakes.values(), key=len, reverse=True)[:3]], med([r['lift'] for r in rows]) / 1000, max([r['lift'] for r in rows], default=0) / 1000))
    here = [r for r in rows if r['here']]
    print('LIFT seed %d: the arriving run itself goes over 0.5 m under the level: %d (else the low lies upstream of its upper pin: %d)' % (seed, len(here), len(rows) - len(here)))
    for name, sel in (('open to the lake along the path', [r for r in here if not r['behind']]), ('behind ground at or over the level', [r for r in here if r['behind']])):
        print('LIFT seed %d %s: %d; 10 m ground holds the level at the low point %d; low point on a 25 m pond node %d; path points under level %d of which on pond nodes %d; median barrier over level %.2f m' % (
            seed, name, len(sel), sum(r['holds'] for r in sel), sum(r['pondlow'] for r in sel), sum(r['under'] for r in sel), sum(r['inpond'] for r in sel), med([r['barrier'] for r in sel]) / 1000))
    big = sorted(lakes.items(), key=lambda kv: -len(kv[1]))[:3]
    for L, v in big:
        print('LAKE seed %d level %.2f: %d entries, %d held 25 m nodes at this level' % (seed, L / 1000, len(v), sum(1 for x in rv.held.values() if x == L)))
    pins_ = [(rv.held[a] - ground.lin(*pin[a][0])) / 1000 for a in rv.lakepins]
    print('PINS seed %d: lake pins %d: dry (ground over level) %d, wet %d; held 25 m nodes %d' % (seed, len(pins_), sum(v < 0 for v in pins_), sum(v >= 0 for v in pins_), len(rv.held)))


def lines_drawn(run, nodes, follow):
    spot = lambda k: (nodes[k]['x'], nodes[k]['y'])
    at, end = spot(run[0]), spot(run[-1])
    out, tries = [at], 0
    while math.dist(at, end) > .05 and at in follow and tries < 2000:
        at = follow[at]
        out.append(at)
        tries += 1
    return t1.sample(out if math.dist(at, end) <= 1 else [spot(k) for k in run])


if __name__ == '__main__':
    main()
