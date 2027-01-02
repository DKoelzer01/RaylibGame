#!/usr/bin/env python3
"""#6809 paper test 2 of the river path (order: board 18780). PROBE, NEVER MERGED. Written and pushed BEFORE the run.

PASS LINES (seeds 42 / 7 / 1234 together, corridor 100 m):
  A. at most 10 of the 30 old places are faults (rise on the new path still over half the old cut), AND
  B. at most 5 rises over 8.54 m in all, AND
  C. the deepest rise is at most 12 m.
Met: report only, build nothing. Missed: list by cause; no third variant.
Also reported: total cut volume new against today's, length, the share of path nodes without ground on both sides at water level
for the new line AND today's line (control), the time of the pass over one world.

METHOD (as test 1, path6809.py, except what is said here)
  Worlds  the same bake and the same course10 print. Ground: stored slopes10.height. Step 2 and the land switch off.
  Line    whole river, head to its end at the sea or map edge. No run length, no anchors every 800 m, course10's anchors ignored.
  Pins    confluences (a river node with two or more river donors) and the in and out of HELD lakes (10 m, over 0.5 m; as test 1).
          Confluence pin: lowest 10 m node within 100 m of its laid place (ties: lowest y, then x). The rule "lowest within 100 m
          not above any pin upstream; none: take the lowest and count it" always takes the lowest; what is counted is the
          confluences whose lowest node is above some pin upstream.
  Path    per run (pin to pin), upstream first, 8 sides, 10 m nodes within 100 m of the polyline through the run's laid places (no
          meander loops). F = running minimum from the source, carried through the pins (a confluence: the lowest of the arms; out
          of a held lake: its level). Smallest sum over the path's nodes of ground - F; then shortest; then lowest y, x.
  200 m   "no way" is read as: no disconnected corridor exists on a grid, so a run with no way is one whose 100 m path still has a
          rise over 8.54 m. Second pass ("fall"): those runs get 200 m. The verdict is on 100 m; both are reported.
  Rise    as test 1. Old places as test 1; 17900 23290 stays, marked as a measuring error, no other swapped in.
  Volume  sum along the line of (ground - F) x step x the river's width there (2 x course10's half width, at least 10 m), the
          same for the new line and today's laid polyline. Also printed: what course10 really cuts now (slopes10 - course10).
  Banks   test 1's count, on both lines.
CHOICES left open by the order: the sum is per node, not per metre. A held lake's pins are the lowest node within 30 m (test 1);
  a confluence inside a held lake is pinned that way too. A river's head and end are not pins: any node within 30 m of the laid
  place. Each run is optimised alone, upstream first (not the whole tree jointly). Upstream pins are compared by ground height.
CAUSES (read only if missed), for each old fault and each rise over 8.54 m, first that holds:
  1. slopes10 raised it: the same path on slopes10's input ground (height - scree) rises at most half as much.
  2. the pin: the run's lower pin stands more than half the rise over F at the run's start (any path climbs).
  3. the order (sum, not the deepest): a lowest-deepest path on the same run, same start F, has at most half as much anywhere.
  4. the corridor: the same search within 200 m has at most half as much anywhere on the run.
  5. none of these.
TIME  the C++ pass (path6809b.cpp, g++ -O2 -std=c++17, one thread): searches and F, pins given; the Python pin step is printed
      beside it. Held lakes' fill, reading files and the evaluation are not in it.
Usage: path6809b.py <folder: .fld files> <folder: course10 dump> <seed> <built path6809b>
"""
import math
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import path6809 as t1

NOF = -(1 << 63)  # C++ LLONG_MIN: not held
OVER = 8540
MISMARK = (17900, 23290)


class River(t1.River):
    def __init__(self, nodes, held):
        self.n, self.held = nodes, held
        self.next = {k: (v['next'] if v['next'] in nodes else None) for k, v in nodes.items()}
        self.donors = {k: [] for k in nodes}
        for k, r in self.next.items():
            if r is not None:
                self.donors[r].append(k)
        self.conf = {k for k in nodes if len(self.donors[k]) >= 2}
        self.ends = {k for k in nodes if self.next[k] is None or not self.donors[k]}
        self.lakepins = {k for k in held if k in nodes and (any(d not in held for d in self.donors[k]) or (self.next[k] is not None and self.next[k] not in held))}
        self.anchors = self.conf | self.ends | self.lakepins
        self.runs = []
        for a in sorted(self.anchors):
            if self.next[a] is None:
                continue
            run = [a]
            while True:
                run.append(self.next[run[-1]])
                if run[-1] in self.anchors:
                    break
            self.runs.append(run)
        self.lake = [all(k in held for k in r) for r in self.runs]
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


def within(x, y, radius):
    return [(i, j) for i in range(int((x - radius) // 10), int((x + radius) // 10) + 2) for j in range(int((y - radius) // 10), int((y + radius) // 10) + 2)
            if i >= 0 and j >= 0 and math.hypot(i * 10 - x, j * 10 - y) <= radius]


def pins(rv, ground):  # anchor -> [10 m nodes]: one for a pin, several for a free head or end
    low = lambda ns: min(ns, key=lambda n: (ground.at(*n), n[1], n[0]))
    out = {}
    for a in rv.anchors:
        x, y = rv.spot(a)
        if a in rv.held or a in rv.lakepins:
            out[a] = [low(within(x, y, 30))]
        elif a in rv.conf:
            out[a] = [low(within(x, y, 100))]
        else:
            out[a] = within(x, y, 30)
    # the order's rule: how many confluence pins stand above some pin upstream
    upmin, over, worst = {}, 0, 0
    for q in rv.order:
        a, b = rv.runs[q][0], rv.runs[q][-1]
        here = upmin.get(a, math.inf)
        if len(out[a]) == 1:
            here = min(here, ground.at(*out[a][0]))
        upmin[b] = min(upmin.get(b, math.inf), here)
    for a in rv.conf - set(rv.held):
        d = ground.at(*out[a][0]) - upmin.get(a, math.inf)
        over += d > 0
        worst = max(worst, d)
    return out, over, worst


def main():
    folder, dump, seed, binary = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    sys.stdout.reconfigure(line_buffering=True)
    nodes, pieces, _ = t1.load_dump(dump)
    ground = t1.Fld(folder, 'slopes10.height')
    scree = t1.Fld(folder, 'slopes10.scree')
    held = t1.held_lakes(folder)
    rv = River(nodes, {k: v for k, v in held.items() if k in nodes})
    t0 = time.time()
    pin, above, worstabove = pins(rv, ground)
    pintime = time.time() - t0
    print('RIVER seed %d: %d river nodes, %d runs (%d in held lakes), %d confluence pins, %d lake pins' % (
        seed, len(nodes), len(rv.runs), sum(rv.lake), len(rv.conf - set(rv.held)), len(rv.lakepins)))
    print('PINEXC seed %d: %d confluence pins above a pin upstream (worst %.2f m); pin step %.2f s (python)' % (seed, above, worstabove / 1000, pintime))

    tasks = os.path.join(dump, 'tasks')
    with open(tasks, 'w') as f:
        ids = {a: i for i, a in enumerate(sorted(rv.anchors))}
        for q in rv.order:
            run = rv.runs[q]
            a, b = run[0], run[-1]
            line = [rv.spot(k) for k in run]
            v = [ids[a], ids[b], int(rv.lake[q]), rv.held.get(a, NOF), rv.held.get(b, NOF), len(pin[a]), len(pin[b]), len(line)]
            v += [c for n in pin[a] + pin[b] for c in n] + [c for p in line for c in p]
            f.write(' '.join(map(str, v)) + '\n')

    slopes = lambda x, y: ground.lin(x, y)
    before = lambda x, y: ground.lin(x, y) - scree.lin(x, y)
    laid = {q: t1.sample([rv.spot(k) for k in rv.runs[q]]) for q in range(len(rv.runs))}
    ctl = t1.evaluate(rv, laid, slopes)

    def volume(ev, lines):
        recs, edges = ev[0], ev[1]
        total = 0.0
        for a, b in edges:
            if rv.lake[recs[b]['run']]:
                continue
            run = rv.runs[recs[b]['run']]
            x, y = recs[b]['x'], recs[b]['y']
            k = min(run, key=lambda n: (rv.n[n]['x'] - x) ** 2 + (rv.n[n]['y'] - y) ** 2)
            step = math.hypot(x - recs[a]['x'], y - recs[a]['y'])
            total += (recs[a]['exc'] + recs[b]['exc']) / 2000 * step * max(10.0, 2 * rv.n[k]['half'])
        return total

    def banks(ev, lines):
        total = one = both = 0
        for q in range(len(rv.runs)):
            if rv.lake[q]:
                continue
            run, path = rv.runs[q], lines[q]
            F = ev[0][ev[2][run[0]]]['F']
            for i, (x, y) in enumerate(path[:-1]):
                z = ground.lin(x, y)
                F = min(F, z)
                k = min(run, key=lambda n: (rv.n[n]['x'] - x) ** 2 + (rv.n[n]['y'] - y) ** 2)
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
        return total, one, both

    def near_runs(x, y, km2):
        close = [k for k in nodes if math.hypot(rv.n[k]['x'] - x, rv.n[k]['y'] - y) <= 60]
        if not close:
            return set()
        k = min(close, key=lambda k: (abs(math.log(rv.n[k]['area'] / (km2 * 1000))), math.hypot(rv.n[k]['x'] - x, rv.n[k]['y'] - y)))
        chain = set([k] + rv.walk(k, 8, True) + rv.walk(k, 8, False))
        return {q for q in range(len(rv.runs)) if chain & set(rv.runs[q])}

    def at_place(ev, runs, x, y):
        recs, atpin = ev[0], ev[2]
        ids = {i for i, r in enumerate(recs) if r['run'] in runs} | {atpin[a] for q in runs for a in (rv.runs[q][0], rv.runs[q][-1])}
        return [i for i in ids if math.hypot(recs[i]['x'] - x, recs[i]['y'] - y) <= 100]

    c10 = t1.Fld(folder, 'course10.height')
    real = sum(max(0, a - b) for a, b in zip(ground.v, c10.v)) / 1000 * 100 if (ground.w, ground.h) == (c10.w, c10.h) else float('nan')
    today = sum(math.hypot(p[3] - p[1], p[4] - p[2]) for p in pieces)
    lakekm = sum(t1.length([rv.spot(k) for k in rv.runs[q]]) for q in range(len(rv.runs)) if rv.lake[q])

    ctlvol, (ct, co, cb) = volume(ctl, laid), banks(ctl, laid)
    ctlr = t1.rises(ctl[0], ctl[1])
    print('CONTROL seed %d today line: %d rises over 8.54 m, deepest %.2f; volume %.0f m3 (course10 really cuts %.0f m3); banks %d of %d (%.1f %%: one %d, both %d)' % (
        seed, sum(d > OVER for d, _, _ in ctlr), ctlr[0][0] / 1000 if ctlr else 0, ctlvol, real, co + cb, ct, 100 * (co + cb) / max(1, ct), co, cb))

    for mode in ('100', 'fall'):
        out = os.path.join(dump, 'paths_' + mode)
        subprocess.run([binary, os.path.join(folder, 'slopes10.height.fld'), tasks, out, mode], check=True)
        paths, info = {}, {}
        for line in open(out):
            v = [int(x) for x in line.split()]
            q = rv.order[v[0]]
            info[q] = dict(wide=v[1], worst=v[2], wider=v[3], mini=v[4])
            paths[q] = [(v[i] * 10.0, v[i + 1] * 10.0) for i in range(6, 6 + 2 * v[5], 2)]
            if len(paths[q]) == 1:
                paths[q] *= 2
        new = t1.evaluate(rv, paths, slopes)
        inp = t1.evaluate(rv, paths, before)
        assert len(inp[0]) == len(new[0])
        every = t1.rises(new[0], new[1])
        over = [e for e in every if e[0] > OVER]

        def cause(i, rise):
            q = new[0][i]['run']
            if inp[0][i]['exc'] <= rise / 2:
                return 'slopes10 raised it'
            start, end = new[0][new[2][rv.runs[q][0]]]['F'], ground.lin(*paths[q][-1])
            if end - start > rise / 2:
                return 'the pin'
            if mode == '100':
                if 0 <= info[q]['mini'] <= rise / 2:
                    return 'the order'
                if 0 <= info[q]['wider'] <= rise / 2:
                    return 'the corridor'
            return 'none of these'

        tag = 'seed %d corridor %s' % (seed, mode)
        raw = sum(t1.length(paths[q]) for q in paths if not rv.lake[q]) + lakekm
        soft = sum(t1.length(t1.smooth(paths[q])) for q in paths if not rv.lake[q]) + lakekm
        vol, (bt, bo, bb) = volume(new, paths), banks(new, paths)
        print('SUM %s: %d rises over 8.54 m, over 5 m %d, deepest %.2f' % (tag, len(over), sum(d > 5000 for d, _, _ in every), every[0][0] / 1000 if every else 0))
        print('LEN %s: today %.1f km, new %.1f km (%+.1f %%), smoothed %.1f km (%+.1f %%)' % (tag, today / 1000, raw / 1000, 100 * (raw / today - 1), soft / 1000, 100 * (soft / today - 1)))
        print('VOL %s: new %.0f m3, today line %.0f m3 (%+.1f %%)' % (tag, vol, ctlvol, 100 * (vol / ctlvol - 1)))
        print('BANKS %s: %d of %d path nodes without ground on both sides (%.1f %%: one %d, both %d)' % (tag, bo + bb, bt, 100 * (bo + bb) / max(1, bt), bo, bb))
        tally = {}
        for rank, (depth, c, count) in enumerate(every):
            if rank >= 10 and depth <= OVER:
                break
            rec = new[0][c]
            why = cause(c, depth)
            if depth > OVER:
                tally[why] = tally.get(why, 0) + 1
            q = rec['run']
            print('NEW %s #%d: rise %.2f m at %.0f %.0f, %d nodes, ground %.2f F %.2f, F at run start %.2f lower pin %.2f, run %d m wide %d: %s (input %.2f, run: minimax %s, 200 m %s)' % (
                tag, rank + 1, depth / 1000, rec['x'], rec['y'], count, rec['z'] / 1000, rec['F'] / 1000, new[0][new[2][rv.runs[q][0]]]['F'] / 1000, ground.lin(*paths[q][-1]) / 1000,
                t1.length(paths[q]), info[q]['wide'], why, inp[0][c]['exc'] / 1000, '-' if info[q]['mini'] < 0 else '%.2f' % (info[q]['mini'] / 1000), '-' if info[q]['wider'] < 0 else '%.2f' % (info[q]['wider'] / 1000)))
        print('CAUSES %s rises over 8.54 m: %s' % (tag, tally))
        # (added after the run that missed, print only; method and pass lines unchanged) what stands at each crest over 8.54 m,
        # and how often a held lake lifts F above what arrives
        if mode == '100':
            for depth, c, _ in over:
                x, y = new[0][c]['x'], new[0][c]['y']
                here = [a for a, i in new[2].items() if i == c]
                arms = [q for q in range(len(rv.runs)) if (here and (rv.runs[q][0] in here or rv.runs[q][-1] in here)) or (not here and q == new[0][c]['run'])]
                print('WHY %s rise %.2f at %.0f %.0f: %s' % (tag, depth / 1000, x, y, 'a pin' if here else 'inside a run'))
                for a in here:
                    print('WHY   pin: held lake node %s, level %s, confluence %s, ground %.2f' % (a in rv.held, '%.2f' % (rv.held[a] / 1000) if a in rv.held else '-', a in rv.conf, ground.lin(x, y) / 1000))
                for q in arms:
                    a, b = rv.runs[q][0], rv.runs[q][-1]
                    print('WHY   run %s: lake run %s, %d river nodes, F at start %.2f, upper pin ground %.2f, lower pin ground %.2f, deepest in C++ %.2f' % (
                        'into the pin' if b in here else 'from the pin' if a in here else 'of the crest', rv.lake[q], len(rv.runs[q]), new[0][new[2][a]]['F'] / 1000,
                        ground.lin(*paths[q][0]) / 1000, ground.lin(*paths[q][-1]) / 1000, info[q]['worst'] / 1000))
            lift = []
            for a in rv.lakepins:
                low = rv.held[a]
                arrive = []
                for q in range(len(rv.runs)):
                    if rv.runs[q][-1] == a and not rv.lake[q]:
                        F = new[0][new[2][rv.runs[q][0]]]['F']
                        arrive.append(min([F] + [ground.lin(*p) for p in paths[q][1:]]))
                if arrive and low > ground.lin(*pin[a][0]) and low - min(arrive) > 0:
                    lift.append(low - min(arrive))
            print('LIFT %s: held lakes lift F at %d river entries (over 0.5 m: %d, over 5 m: %d, largest %.2f m)' % (
                tag, len(lift), sum(v > 500 for v in lift), sum(v > 5000 for v in lift), max(lift, default=0) / 1000))
        faults, tally = 0, {}
        for r, (x, y, cut, km2) in enumerate(t1.OLD[seed]):
            runs = near_runs(x, y, km2)
            ids = at_place(new, runs, x, y) if runs else []
            c = max(ids, key=lambda i: new[0][i]['exc'], default=None)
            cids = at_place(ctl, runs, x, y) if runs else []
            rise = None if c is None else new[0][c]['exc']
            bad = rise is None or rise > cut * 500
            faults += bad
            why = ''
            if bad:
                why = 'no river node within 60 m' if c is None else cause(c, rise)
                tally[why] = tally.get(why, 0) + 1
            print('OLD %s #%d: cut %.2f at %d %d, rise %s, today line %s: %s %s%s' % (
                tag, r + 1, cut, x, y, 'none' if rise is None else '%.2f' % (rise / 1000), '%.2f' % (max(ctl[0][i]['exc'] for i in cids) / 1000) if cids else 'none',
                'FAULT' if bad else 'ok', why, ' [marked: measuring error]' if (x, y) == MISMARK and seed == 42 else ''))
        print('FAULTS %s: %d of %d; causes %s' % (tag, faults, len(t1.OLD[seed]), tally))


if __name__ == '__main__':
    main()
