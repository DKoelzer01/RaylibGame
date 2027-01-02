#!/usr/bin/env python3
"""#6809 (board 18925). PROBE, NEVER MERGED. Test 2's path with WET lake pins only, level = running minimum.

Wet pin: a 10 m node within 30 m of a held lake's 25 m river node whose ground is at or below the lake's level and connected to the
lake through such nodes. A held node with none is not held (no pin, no restart, not a lake run).
Lines (as test 2): old places <= 10 faults of 30; rises over 8.54 m <= 5 in all; deepest <= 12 m.
Usage: path6809d.py <folder: .fld files> <folder: course10 dump> <seed> <built path6809b> <out folder>
"""
import math
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import path6809 as t1
import path6809b as t2
from path6809c import flood
import array


def wet_lakes(rv_spot, held, ground):  # -> {25 m node: level} of the wet ones, {node: its wet 10 m nodes}
    levels = {}
    for k, v in held.items():
        levels.setdefault(v, []).append(k)
    out, pins = {}, {}
    for L, ks in levels.items():
        xs, ys = [k[0] * 25 for k in ks], [k[1] * 25 for k in ks]
        box = ((min(xs) - 300) // 10, (min(ys) - 300) // 10, (max(xs) + 300) // 10, (max(ys) + 300) // 10)
        wet = {n for k in ks for n in t2.within(k[0] * 25, k[1] * 25, 12) if ground.at(*n) < L}
        todo = list(wet)
        while todo:
            i, j = todo.pop()
            for u in (-1, 0, 1):
                for v in (-1, 0, 1):
                    m = (i + u, j + v)
                    if m not in wet and box[0] <= m[0] <= box[2] and box[1] <= m[1] <= box[3] and ground.at(*m) <= L:
                        wet.add(m)
                        todo.append(m)
        for k in ks:
            near = [n for n in t2.within(*rv_spot(k), 30) if n in wet]
            if near:
                out[k], pins[k] = L, near
    return out, pins


def solve(folder, dump, binary, outdir, quiet=False):  # -> everything the evaluation and the pictures read
    nodes, pieces, _ = t1.load_dump(dump)
    ground, scree = t1.Fld(folder, 'slopes10.height'), t1.Fld(folder, 'slopes10.scree')
    all_held = {k: v for k, v in t1.held_lakes(folder).items() if k in nodes}
    plain = t2.River(nodes, {})
    held, wet = wet_lakes(plain.spot, all_held, ground)
    rv = t2.River(nodes, held)
    pin, above, _ = t2.pins(rv, ground)
    for a in rv.held:
        pin[a] = [min(wet[a], key=lambda n: (ground.at(*n), n[1], n[0]))]
    os.makedirs(outdir, exist_ok=True)
    tasks, out = os.path.join(outdir, 'tasks'), os.path.join(outdir, 'paths_100')
    with open(tasks, 'w') as f:
        ids = {a: i for i, a in enumerate(sorted(rv.anchors))}
        for q in rv.order:
            run = rv.runs[q]
            a, b = run[0], run[-1]
            line = [rv.spot(k) for k in run]
            v = [ids[a], ids[b], int(rv.lake[q]), rv.held.get(a, t2.NOF), rv.held.get(b, t2.NOF), len(pin[a]), len(pin[b]), len(line)]
            v += [c for n in pin[a] + pin[b] for c in n] + [c for p in line for c in p]
            f.write(' '.join(map(str, v)) + '\n')
    subprocess.run([binary, os.path.join(folder, 'slopes10.height.fld'), tasks, out, '100'], check=True)
    paths = {}
    for s in open(out):
        v = [int(x) for x in s.split()]
        q = rv.order[v[0]]
        paths[q] = [(v[i] * 10.0, v[i + 1] * 10.0) for i in range(6, 6 + 2 * v[5], 2)]
        if len(paths[q]) == 1:
            paths[q] *= 2
    return dict(nodes=nodes, pieces=pieces, ground=ground, scree=scree, all_held=all_held, rv=rv, pin=pin, paths=paths, above=above)


def nearest(rv, run, x, y):
    return min(run, key=lambda n: (rv.n[n]['x'] - x) ** 2 + (rv.n[n]['y'] - y) ** 2)


def lattice(rv, paths):  # km of the path in straight 8-direction pieces of 100 m and more; zigzags (two opposite turns in 2 steps)
    straight = total = 0.0
    zig = 0
    for q, p in paths.items():
        if rv.lake[q]:
            continue
        d = [((b[0] - a[0]) // 10, (b[1] - a[1]) // 10) for a, b in zip(p, p[1:]) if a != b]
        i = 0
        while i < len(d):
            j = i
            while j < len(d) and d[j] == d[i]:
                j += 1
            n = (j - i) * math.hypot(*d[i]) * 10
            total += n
            straight += n * (n >= 100)
            i = j
        turn = [a[0] * b[1] - a[1] * b[0] for a, b in zip(d, d[1:])]
        zig += sum(1 for a, b in zip(turn, turn[1:]) if a * b < 0)
    return straight / 1000, total / 1000, zig


def main():
    folder, dump, seed, binary, outdir = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5]
    sys.stdout.reconfigure(line_buffering=True)
    w = solve(folder, dump, binary, outdir)
    rv, ground, scree, paths, nodes, pin = w['rv'], w['ground'], w['scree'], w['paths'], w['nodes'], w['pin']
    g1 = lambda x, y: ground.lin(x, y)
    g0 = lambda x, y: ground.lin(x, y) - scree.lin(x, y)
    laid = {q: t1.sample([rv.spot(k) for k in rv.runs[q]]) for q in range(len(rv.runs))}
    new, ctl = t1.evaluate(rv, paths, g1), t1.evaluate(rv, laid, g1)
    print('WET seed %d: held 25 m river nodes %d of %d; lake pins %d; confluence exceptions %d' % (seed, len(rv.held), len(w['all_held']), len(rv.lakepins), w['above']))

    every = t1.rises(new[0], new[1])
    print('LINES seed %d: rises over 8.54 m %d, deepest %.2f' % (seed, sum(d > 8540 for d, _, _ in every), every[0][0] / 1000 if every else 0))
    for depth, c, _ in every:
        if depth <= 8540:
            break
        r = new[0][c]
        inp = t1.evaluate(rv, paths, g0)[0][c]['exc']
        print('RISE seed %d: %.2f m at %.0f %.0f, %s, on the ground before slopes10 %.2f' % (seed, depth / 1000, r['x'], r['y'], 'a pin' if c in new[2].values() else 'inside a run', inp / 1000))

    def near_runs(x, y, km2):
        close = [k for k in nodes if math.hypot(rv.n[k]['x'] - x, rv.n[k]['y'] - y) <= 60]
        if not close:
            return set()
        k = min(close, key=lambda k: (abs(math.log(rv.n[k]['area'] / (km2 * 1000))), math.hypot(rv.n[k]['x'] - x, rv.n[k]['y'] - y)))
        chain = set([k] + rv.walk(k, 8, True) + rv.walk(k, 8, False))
        return {q for q in range(len(rv.runs)) if chain & set(rv.runs[q])}

    faults = 0
    for r, (x, y, cut, km2) in enumerate(t1.OLD[seed]):
        runs = near_runs(x, y, km2)
        ids = {i for i, rec in enumerate(new[0]) if rec['run'] in runs} | {new[2][a] for q in runs for a in (rv.runs[q][0], rv.runs[q][-1])}
        ids = [i for i in ids if math.hypot(new[0][i]['x'] - x, new[0][i]['y'] - y) <= 100]
        rise = max((new[0][i]['exc'] for i in ids), default=None)
        bad = rise is None or rise > cut * 500
        faults += bad
        print('OLD seed %d #%d: cut %.2f at %d %d, rise %s %s' % (seed, r + 1, cut, x, y, 'none' if rise is None else '%.2f' % (rise / 1000), 'FAULT' if bad else 'ok'))
    print('LINES seed %d: old places %d faults of %d' % (seed, faults, len(t1.OLD[seed])))

    def classes(name, set_, height):
        recs, edges, atpin = t1.evaluate(rv, set_, height)
        km = [0.0] * 5
        for q in range(len(rv.runs)):
            if rv.lake[q]:
                continue
            run, path = rv.runs[q], set_[q]
            exc = {}
            for r in byrun(recs).get(q, []):
                exc[(round(r['x'], 2), round(r['y'], 2))] = r['exc']
            for a in (run[0], run[-1]):
                r = recs[atpin[a]]
                exc.setdefault((round(r['x'], 2), round(r['y'], 2)), r['exc'])
            for i in range(1, len(path)):
                x, y = path[i]
                d, deep = exc.get((round(x, 2), round(y, 2)), 0), rv.n[nearest(rv, run, x, y)]['deep']
                c = 0 if d <= 50 else 1 if d <= deep else 2 if d <= max(deep, 2000) else 3 if d <= 8540 else 4
                km[c] += math.dist(path[i - 1], (x, y)) / 1000
        print('CLASS seed %d | %s | %s | deeper than channel %.3f' % (seed, name, ' | '.join('%.3f' % v for v in km), sum(km[2:])))

    cache = {}

    def byrun(recs):
        if id(recs) not in cache:
            d = {}
            for r in recs:
                d.setdefault(r['run'], []).append(r)
            cache[id(recs)] = (recs, d)
        return cache[id(recs)][1]

    classes('new path', paths, g1)
    classes('new path, ground before slopes10', paths, g0)
    classes('today line, same model', laid, g1)

    # entries below a lake's level: covered by the export's lake water (a pond node in the 3 x 3 round the point) or not
    lake = t1.Fld(folder, 'rivers25.lake')
    n = (lake.w - 1) * 25 // 10 + 1
    fill = flood(array.array('i', (ground.at(i, j) for j in range(n) for i in range(n))), n)
    pond = lambda x, y: any(lake.at(int(x / 25 + .5) + u, int(y / 25 + .5) + v) > 500 for u in (-1, 0, 1) for v in (-1, 0, 1))
    tally = dict(entries=0, covered=0, spill=0, outside=0, under=0, inpond=0, over5=0)
    worst = 0
    for a in rv.lakepins:
        L = rv.held[a]
        arrive = []
        for q in range(len(rv.runs)):
            if rv.runs[q][-1] == a and not rv.lake[q]:
                F = new[0][new[2][rv.runs[q][0]]]['F']
                arrive.append((min([F] + [ground.lin(*p) for p in paths[q][1:]]), q))
        if not arrive or L - min(arrive)[0] <= 500:
            continue
        low, q = min(arrive)
        back = paths[q][::-1]
        under = [p for p in back if ground.lin(*p) < L]
        deep = min(back, key=lambda p: ground.lin(*p))
        holds = fill[int(deep[1] / 10 + .5) * n + int(deep[0] / 10 + .5)] >= L
        ins = sum(pond(*p) for p in under)
        tally['entries'] += 1
        tally['spill'] += not holds
        tally['outside'] += holds and ins < len(under)
        tally['covered'] += holds and ins == len(under)
        tally['under'] += len(under)
        tally['inpond'] += ins
        tally['over5'] += L - low > 5000
        worst = max(worst, L - low)
    # the half page's dry-pin count read the ground at the pin's 10 m INDEX as metres (path6809c.py: ground.lin(*pin[a][0])); recount
    rv0 = t2.River(nodes, w['all_held'])
    pin0 = t2.pins(rv0, ground)[0]
    print('PINS seed %d: test 2 lake pins %d: dry by the 10 m node %d (the half page\'s wrong read gives %d)' % (
        seed, len(rv0.lakepins), sum(ground.at(*pin0[a][0]) > rv0.held[a] for a in rv0.lakepins), sum(ground.lin(*pin0[a][0]) > rv0.held[a] for a in rv0.lakepins)))
    print('LIFT seed %d: entries over 0.5 m %d (over 5 m %d, largest %.2f): covered by the lake water %d, not %d (spills: %d, path partly outside it: %d); path points under level %d, on pond nodes %d' % (
        seed, tally['entries'], tally['over5'], worst / 1000, tally['covered'], tally['entries'] - tally['covered'], tally['spill'], tally['outside'], tally['under'], tally['inpond']))
    # "level no higher than the lower bank": where the lower bank (10 m ground max(10 m, half) to the side) is under the bed, no water
    for name, set_, ev in (('new path', paths, new), ('today line, same rule', laid, ctl)):
        total = capped = dry = 0
        for q in range(len(rv.runs)):
            if rv.lake[q]:
                continue
            path = set_[q]
            F = ev[0][ev[2][rv.runs[q][0]]]['F']
            for i, (x, y) in enumerate(path[:-1]):
                F = min(F, ground.lin(x, y))
                k = nearest(rv, rv.runs[q], x, y)
                a, b = path[max(0, i - 2)], path[min(len(path) - 1, i + 2)]
                dd = math.dist(a, b)
                if k in rv.held or F <= 0 or not dd:
                    continue
                ux, uy = (b[0] - a[0]) / dd, (b[1] - a[1]) / dd
                off = max(10.0, rv.n[k]['half'])
                bank = min(ground.lin(x - uy * t * off, y + ux * t * off) for t in (1, -1))
                total += 1
                capped += bank < F
                dry += bank <= F - rv.n[k]['deep']
        print('DRY seed %d %s: points %d, lower bank under the level %d, under the bed (no water) %d (%.1f %%)' % (seed, name, total, capped, dry, 100 * dry / max(1, total)))
    s, total, zig = lattice(rv, paths)
    print('SHAPE seed %d: path %.1f km, in straight 0/45 degree pieces of 100 m and more %.1f km (%.1f %%), zigzags %d' % (seed, total, s, 100 * s / total, zig))


if __name__ == '__main__':
    main()
