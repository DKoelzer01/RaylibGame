#!/usr/bin/env python3
"""#6809 (board 19016). PROBE, NEVER MERGED. One round. Written and pushed BEFORE the run.

LINES (seeds 42 / 7 / 1234 together), all on the SMOOTHED path:
  L1  at most 10 of the 30 old places are faults;
  L2  at most 5 rises over 8.54 m, and the deepest rise at most 12 m;
  L3  dry points at most 1 %;
  L4  hillside points at most 2 %;
  L5  straight pieces of 100 m and more along 0 / 45 degrees at most 2 % of the length.
Missed: list by cause; no second round.

METHOD
  Ground   stored slopes10.height at 10 m, the cached worlds of test 2. Nothing is cut on it.
  Chain    the raw 25 m river nodes. course10's bent places are not read for the path, its pins, its corridor or its widths lookup.
  Pins     confluence: lowest 10 m node within 100 m of the raw node; head / end: any node within 30 m; held lake: a wet 10 m node
           within 30 m of the raw node (path6809d's rule, unchanged). Ties: lowest y, then x.
  Search   path6809f.cpp: per run, upstream first, 32 directions (steps up to (3, 2)), nodes within 100 m of the raw chain.
           Level F = running minimum of the LOWER bank (10 m ground max(10 m, half width) to each side, sampled every <= 5 m; the
           run's median half width in the search, the node's own in the measure; a side in lake water reads the lake's level). Smallest sum of (ground - F) x metres, then
           shortest, then lowest y, x.
  Lake     a point is in a held lake when its 10 m node is wet, under the level and the 10 m fill there reaches the level: F is
           then at most the lake's level, its bank is not read. A held lake's pin restarts F at the lake's level (as before).
  Smooth   the path resampled at 5 m; 30 rounds of 1-2-1 moves, ends fixed; a move is taken when at the new spot the ground is at
           most 0.3 m over the point's level AND the lower bank at most 0.3 m under it (in a lake: the first alone). No noise.
           Then resampled at 5 m again, and the level taken anew from its own lower banks. The bed is F - channel depth.
  Rise     ground - F at a path point (0 in a lake and at sea, ground <= 0). A rise: a connected stretch over 0.10 m.
  Old      the 30 places and cuts as before: river node within 60 m (course10's spot, that is where the place was measured), its
           runs 8 up and down, the largest rise of their path points within 100 m of the place; over half the old cut, or no path
           point within 100 m: a fault (the second kind is also counted apart).
  Dry      a point (not lake, not sea) whose lower bank is at or under F - channel depth. NOTE: F is the running minimum of that
           same lower bank, so this is 0 by construction; it is reported, it is no evidence about the built 10 m nodes.
  Hillside every 10 m (not lake, not sea): on a side, across the path, ground 5, 10 .. 50 m out (lake water samples skipped) lies
           more than 2 m under F. Either side counts. Split: drainage area under / from 10 km2 (my threshold).
           Today beside it: (a) as built: course10's drawn pieces, level = the node's mean; (b) course10's laid line, this level rule.
  Straight segments of the smoothed path within 1 degree of the same multiple of 45, chained; pieces of 100 m and more, as a
           share of the length outside lake runs. 3 degrees printed beside it.
  Volume   per metre of line, d = ground - F, w = max(10 m, 2 half): beyond-channel d w (comparable with the earlier rounds), and
           all = d w + d d (1:1 sides) + 2/3 depth w. The same two for today's lines; course10's real cut (slopes10 - course10) too.

CAUSES (print only, for misses)
  rises and old faults: "lower bank" when on the same points ground - (running minimum of the ground itself) is at most half the
  rise; else "the ground climbs along the path".
  hillside points: "smoothing" (the unsmoothed search path is not hillside within 10 m of it), else "a pin" (within 50 m of a run's
  end), else "corridor" (the low ground is more than 100 m from the raw chain), else "low ground inside the corridor, not taken".
  straight pieces: length where the raw 25 m chain within 100 m runs the same way (along the same multiple of 45 over 100 m).

Usage: path6809f.py run <folder: .fld> <folder: dump> <seed> <built path6809f> <out folder>
       path6809f.py pics <folder> <dump> <seed> <built> <out folder> <pic folder> <site> [name]
         site: fixed:<valley7|loops7|loops42|lake42> | lake:<x>:<y>:<half window m>
"""
import array
import math
import os
import pickle
import struct
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import path6809 as t1
import path6809b as t2
import path6809d as d
import path6809e as e
from path6809c import flood

NONE32 = -2147483648
GAP = 5.0


class Raw(t2.River):
    def spot(self, k):
        return k[0] * 25.0, k[1] * 25.0


def setup(folder, dump):
    nodes, pieces, _ = t1.load_dump(dump)
    ground = t1.Fld(folder, 'slopes10.height')
    all_held = {k: v for k, v in t1.held_lakes(folder).items() if k in nodes}
    plain = Raw(nodes, {})
    held, wetpins = d.wet_lakes(plain.spot, all_held, ground)
    rv = Raw(nodes, held)
    n = ground.w
    g = ground.v
    fill = flood(g, n)
    mask = array.array('i', [NONE32]) * (n * n)
    levels = {}
    for k, v in held.items():
        levels.setdefault(v, []).append(k)
    for L, ks in levels.items():  # the lake's own water: under the level, the fill reaches it, connected to the wet pins
        todo = [p for k in ks for p in wetpins[k]]
        seen = set(todo)
        xs, ys = [k[0] * 25 for k in ks], [k[1] * 25 for k in ks]
        box = ((min(xs) - 300) // 10, (min(ys) - 300) // 10, (max(xs) + 300) // 10, (max(ys) + 300) // 10)
        while todo:
            i, j = todo.pop()
            if not (0 <= i < n and 0 <= j < n) or g[j * n + i] >= L or fill[j * n + i] < L - 1:
                continue
            mask[j * n + i] = L
            for u in (-1, 0, 1):
                for v in (-1, 0, 1):
                    m = (i + u, j + v)
                    if m not in seen and box[0] <= m[0] <= box[2] and box[1] <= m[1] <= box[3]:
                        seen.add(m)
                        todo.append(m)
    pin, _, _ = t2.pins(rv, ground)
    for a in rv.held:
        pin[a] = [min(wetpins[a], key=lambda p: (ground.at(*p), p[1], p[0]))]
    cells = {}
    for k in nodes:
        cells.setdefault((k[0] * 25 // 100, k[1] * 25 // 100), []).append(k)
    return dict(nodes=nodes, pieces=pieces, ground=ground, all_held=all_held, rv=rv, mask=mask, n=n, pin=pin, fill=fill)


def search(w, folder, binary, outdir):  # -> run -> [(x, y)] of the search's own path
    rv, pin = w['rv'], w['pin']
    os.makedirs(outdir, exist_ok=True)
    tasks, out, mk = (os.path.join(outdir, f) for f in ('tasks', 'paths', 'mask'))
    with open(mk, 'wb') as f:
        f.write(w['mask'].tobytes())
    with open(tasks, 'w') as f:
        ids = {a: i for i, a in enumerate(sorted(rv.anchors))}
        for q in rv.order:
            run = rv.runs[q]
            a, b = run[0], run[-1]
            halves = sorted(w['nodes'][k]['half'] for k in run)
            v = [ids[a], ids[b], int(rv.lake[q]), rv.held.get(a, t2.NOF), rv.held.get(b, t2.NOF), max(10.0, halves[len(halves) // 2]), len(pin[a]), len(pin[b]), len(run)]
            v += [c for p in pin[a] + pin[b] for c in p] + [c for k in run for c in rv.spot(k)]
            f.write(' '.join(map(str, v)) + '\n')
    subprocess.run([binary, os.path.join(folder, 'slopes10.height.fld'), mk, tasks, out], check=True)
    paths = {}
    for s in open(out):
        v = [int(x) for x in s.split()]
        q = rv.order[v[0]]
        paths[q] = [(v[i] * 10.0, v[i + 1] * 10.0) for i in range(2, 2 + 2 * v[1], 2)]
        if len(paths[q]) == 1:
            paths[q] *= 2
    return paths


def in_lake(w, x, y):
    i, j, n = int(x / 10 + .5), int(y / 10 + .5), w['n']
    L = w['mask'][j * n + i] if 0 <= i < n and 0 <= j < n else NONE32
    return None if L == NONE32 else L


def across(pts, i):  # unit vector across the path at point i (chord of 4 points each way)
    a, b = pts[max(0, i - 4)], pts[min(len(pts) - 1, i + 4)]
    dd = math.dist(a, b)
    if not dd:
        return 1.0, 0.0
    return -(b[1] - a[1]) / dd, (b[0] - a[0]) / dd


def nearest(spot, run, x, y):
    return min(run, key=lambda k: (spot(k)[0] - x) ** 2 + (spot(k)[1] - y) ** 2)


def bank_at(w, x, y, ux, uy, off):
    def side(px, py):  # a side in lake water holds the lake's level
        L = in_lake(w, px, py)
        return w['ground'].lin(px, py) if L is None else L
    return min(side(x + ux * off, y + uy * off), side(x - ux * off, y - uy * off))


def carry(w, rv, spot, q, pts, Fin):  # -> per point (F, node, lake level or None, lower bank)
    F, out = Fin, []
    run = rv.runs[q]
    for i, (x, y) in enumerate(pts):
        k = nearest(spot, run, x, y)
        ux, uy = across(pts, i)
        L = in_lake(w, x, y)
        bank = bank_at(w, x, y, ux, uy, max(10.0, w['nodes'][k]['half']))
        here = L if L is not None else bank
        F = here if F is None else min(F, here)
        out.append((F, k, L, bank))
    return out


def smooth(w, q, pts, lev):
    lin = w['ground'].lin
    rv = w['rv']
    pts = [list(p) for p in pts]
    for _ in range(30):
        for i in range(1, len(pts) - 1):
            x = (pts[i - 1][0] + 2 * pts[i][0] + pts[i + 1][0]) / 4
            y = (pts[i - 1][1] + 2 * pts[i][1] + pts[i + 1][1]) / 4
            F, k = lev[i][0], lev[i][1]
            if lin(x, y) > F + 300:
                continue
            if in_lake(w, x, y) is None:
                ux, uy = across(pts, i)
                if bank_at(w, x, y, ux, uy, max(10.0, w['nodes'][k]['half'])) < F - 300:
                    continue
            pts[i][0], pts[i][1] = x, y
    return [tuple(p) for p in pts]


def build(w, rv, spot, lines, smoothing):  # lines: run -> polyline. -> run -> (points at 5 m, [(F, node, lake, bank)])
    fin, out = {}, {}
    for q in rv.order:
        run = rv.runs[q]
        a, b = run[0], run[-1]
        Fin = rv.held.get(a, fin.get(a))
        if rv.lake[q]:
            pts = [lines[q][0], lines[q][-1]]
            F = rv.held.get(b, Fin)
            out[q] = (pts, [(F, a, F, F), (F, b, F, F)])
        else:
            pts = t1.sample(lines[q], GAP)
            pts = [p for i, p in enumerate(pts) if not i or math.dist(p, pts[i - 1]) > .01] or pts[:1]
            if len(pts) == 1:
                pts = pts * 2
            if smoothing:
                pts = smooth(w, q, pts, carry(w, rv, spot, q, pts, Fin))
                pts = t1.sample(pts, GAP)
                pts = [p for i, p in enumerate(pts) if not i or math.dist(p, pts[i - 1]) > .01] or pts[:1]
                if len(pts) == 1:
                    pts = pts * 2
            out[q] = (pts, carry(w, rv, spot, q, pts, Fin))
        F = out[q][1][-1][0]
        F = min(F, fin.get(b, F))
        fin[b] = rv.held.get(b, F)
    return out


def rise_of(w, p, lv):
    z = w['ground'].lin(*p)
    return 0 if z <= 0 or lv[2] is not None else max(0, z - lv[0])


def graph(w, rv, built, value):  # records and edges for t1.rises; pins shared between runs
    recs, edges, atpin = [], [], {}
    index = {}
    for q in rv.order:
        pts, lv = built[q]
        run = rv.runs[q]
        ids = []
        for i, p in enumerate(pts):
            anchor = run[0] if i == 0 else run[-1] if i == len(pts) - 1 else None
            if anchor is not None and anchor in atpin:
                r = atpin[anchor]
                recs[r]['exc'] = max(recs[r]['exc'], value(q, i))
            else:
                r = len(recs)
                recs.append(dict(x=p[0], y=p[1], exc=value(q, i), run=q))
                if anchor is not None:
                    atpin[anchor] = r
            ids.append(r)
        edges += zip(ids, ids[1:])
        index[q] = ids
    return recs, edges, index


def centre_rise(w, rv, built):  # ground - running minimum of the ground itself, on the same points (for the causes)
    fin, out = {}, {}
    lin = w['ground'].lin
    for q in rv.order:
        a, b = rv.runs[q][0], rv.runs[q][-1]
        F = rv.held.get(a, fin.get(a))
        got = []
        for p, lv in zip(*built[q]):
            z = lin(*p)
            here = lv[2] if lv[2] is not None else z
            F = here if F is None else min(F, here)
            got.append(0 if z <= 0 or lv[2] is not None else max(0, z - F))
        out[q] = got
        F = min(F, fin.get(b, F))
        fin[b] = rv.held.get(b, F)
    return out


def volumes(w, rows):  # rows: (d mm, node, metres) -> beyond channel m3, all m3
    a = b = 0.0
    for dd, k, step in rows:
        node = w['nodes'][k]
        width = max(10.0, 2 * node['half'])
        m = dd / 1000
        a += m * width * step
        b += (m * width + m * m + 2 / 3 * node['deep'] / 1000 * width) * step
    return a, b


def path_rows(w, rv, built):
    lin = w['ground'].lin
    for q in rv.order:
        if rv.lake[q]:
            continue
        pts, lv = built[q]
        for i in range(1, len(pts)):
            if lv[i][2] is None and lin(*pts[i]) > 0:
                yield rise_of(w, pts[i], lv[i]), lv[i][1], math.dist(pts[i - 1], pts[i])


def hill(w, x, y, ux, uy, F):  # -> the low sample (x, y) or None
    lin = w['ground'].lin
    for s in (1, -1):
        low = None
        for m in range(5, 51, 5):
            px, py = x + ux * s * m, y + uy * s * m
            if in_lake(w, px, py) is not None:
                continue
            z = lin(px, py)
            if z < F - 2000 and (low is None or z < low[0]):
                low = (z, px, py)
        if low:
            return low[1], low[2]
    return None


def straight(pts, tol):  # -> [(metres, multiple of 45, first point, last point)] of 100 m and more
    out, i = [], 0
    ks = []
    for a, b in zip(pts, pts[1:]):
        ang = math.degrees(math.atan2(b[1] - a[1], b[0] - a[0]))
        k = round(ang / 45)
        ks.append(k % 8 if abs(ang - 45 * k) <= tol else None)
    while i < len(ks):
        j = i
        while j < len(ks) and ks[j] == ks[i]:
            j += 1
        if ks[i] is not None:
            m = t1.length(pts[i:j + 1])
            if m >= 99.9:
                out.append((m, ks[i], pts[i], pts[j]))
        i = j
    return out


def main_run(folder, dump, seed, binary, outdir):
    w = setup(folder, dump)
    rv, ground, nodes = w['rv'], w['ground'], w['nodes']
    lin = ground.lin
    raw = search(w, folder, binary, outdir)
    built = build(w, rv, rv.spot, raw, True)
    rough = build(w, rv, rv.spot, raw, False)
    with open(os.path.join(outdir, 'built.pkl'), 'wb') as f:
        pickle.dump(built, f)
    bent = t2.River(nodes, rv.held)  # course10's laid places
    assert bent.runs == rv.runs
    laidlines = {q: t1.sample([bent.spot(k) for k in bent.runs[q]]) for q in range(len(bent.runs))}
    laid = build(w, bent, bent.spot, laidlines, False)
    print('WET seed %d: held 25 m river nodes %d of %d, lake pins %d, runs %d' % (seed, len(rv.held), len(w['all_held']), len(rv.lakepins), len(rv.runs)))

    # L2
    recs, edges, index = graph(w, rv, built, lambda q, i: rise_of(w, built[q][0][i], built[q][1][i]))
    every = t1.rises(recs, edges)
    centre = centre_rise(w, rv, built)
    print('L2 seed %d: rises over 8.54 m %d, over 5 m %d, deepest %.2f' % (seed, sum(v > 8540 for v, _, _ in every), sum(v > 5000 for v, _, _ in every), every[0][0] / 1000 if every else 0))
    where = {}
    for q, ids in index.items():
        for i, r in enumerate(ids):
            where.setdefault(r, (q, i))
    tally = {}
    for rank, (depth, c, _) in enumerate(every):
        if depth <= 8540 and rank >= 5:
            break
        q, i = where[c]
        why = 'lower bank' if centre[q][i] <= depth / 2 else 'the ground climbs along the path'
        if depth > 8540:
            tally[why] = tally.get(why, 0) + 1
        print('RISE seed %d: %.2f m at %.0f %.0f: %s (over the ground\'s own minimum %.2f)' % (seed, depth / 1000, recs[c]['x'], recs[c]['y'], why, centre[q][i] / 1000))
    print('L2CAUSE seed %d: %s' % (seed, tally))

    # L1
    def near_runs(x, y, km2):
        close = [k for k in nodes if math.hypot(bent.n[k]['x'] - x, bent.n[k]['y'] - y) <= 60]
        if not close:
            return set()
        k = min(close, key=lambda k: (abs(math.log(bent.n[k]['area'] / (km2 * 1000))), math.hypot(bent.n[k]['x'] - x, bent.n[k]['y'] - y)))
        chain = set([k] + rv.walk(k, 8, True) + rv.walk(k, 8, False))
        return {q for q in range(len(rv.runs)) if chain & set(rv.runs[q])}

    faults = nopath = 0
    tally = {}
    for r, (x, y, cut, km2) in enumerate(t1.OLD[seed]):
        best = None
        for q in near_runs(x, y, km2):
            for i, p in enumerate(built[q][0]):
                if math.hypot(p[0] - x, p[1] - y) <= 100:
                    v = rise_of(w, p, built[q][1][i])
                    if best is None or v > best[0]:
                        best = (v, q, i)
        bad = best is None or best[0] > cut * 500
        faults += bad
        why = ''
        if best is None:
            nopath += 1
            why = 'no path within 100 m'
        elif bad:
            why = 'lower bank' if centre[best[1]][best[2]] <= best[0] / 2 else 'the ground climbs along the path'
        if bad:
            tally[why] = tally.get(why, 0) + 1
        print('OLD seed %d #%d: cut %.2f at %d %d, rise %s %s %s' % (seed, r + 1, cut, x, y, 'none' if best is None else '%.2f' % (best[0] / 1000), 'FAULT' if bad else 'ok', why))
    print('L1 seed %d: old places %d faults of %d (no path within 100 m %d); causes %s' % (seed, faults, len(t1.OLD[seed]), nopath, tally))

    # L3, L4
    def dryhill(name, points):  # points: (x, y, ux, uy, F, node, extra)
        total, dry, hills = [0, 0], [0, 0], [0, 0]
        got = []
        for x, y, ux, uy, F, k, extra in points:
            node = nodes[k]
            big = node['area'] >= 10000
            total[big] += 1
            dry[big] += bank_at(w, x, y, ux, uy, max(10.0, node['half'])) <= F - node['deep']
            low = hill(w, x, y, ux, uy, F)
            hills[big] += low is not None
            if low:
                got.append((x, y, low, k, extra))
        print('L34 seed %d | %s | small: points %d dry %d hillside %d | large: points %d dry %d hillside %d' % (seed, name, total[0], dry[0], hills[0], total[1], dry[1], hills[1]))
        return got

    def along(rv_, b):
        for q in rv_.order:
            if rv_.lake[q]:
                continue
            pts, lv = b[q]
            for i in range(0, len(pts) - 1, 2):
                F, k, L, _ = lv[i]
                x, y = pts[i]
                if L is None and k not in rv_.held and lin(x, y) > 0:
                    yield (x, y, *across(pts, i), F, k, (q, i))

    hills = dryhill('new path', along(rv, built))

    cells = {}
    for k in nodes:
        cells.setdefault((int(bent.n[k]['x'] // 100), int(bent.n[k]['y'] // 100)), []).append(k)

    def near_node(x, y):
        for r in (1, 2, 4, 8):
            got = [k for a in range(int(x // 100) - r, int(x // 100) + r + 1) for b in range(int(y // 100) - r, int(y // 100) + r + 1) for k in cells.get((a, b), ())]
            if got:
                return min(got, key=lambda k: (bent.n[k]['x'] - x) ** 2 + (bent.n[k]['y'] - y) ** 2)

    asbuilt, rows = [], []
    for _, ax, ay, bx, by, half in w['pieces']:
        dd = math.hypot(bx - ax, by - ay)
        if not dd:
            continue
        ka, kb = near_node(ax, ay), near_node(bx, by)
        za, zb = nodes[ka]['z'], nodes[kb]['z']
        m = max(1, int(round(dd / 10)))
        for s in range(m):
            u = (s + .5) / m
            x, y, F = ax + (bx - ax) * u, ay + (by - ay) * u, za + (zb - za) * u
            k = ka if u < .5 else kb
            z = lin(x, y)
            if in_lake(w, x, y) is None and k not in rv.held and z > 0:
                asbuilt.append((x, y, -(by - ay) / dd, (bx - ax) / dd, F, k, None))
                rows.append((max(0, z - F), k, dd / m))
    dryhill('today as built', asbuilt)
    dryhill('today laid line, this level rule', along(bent, laid))

    tally = {}
    pinsat = {q: (built[q][0][0], built[q][0][-1]) for q in built}
    for x, y, low, k, (q, i) in hills:
        rpts, rlv = rough[q]
        near = [j for j, p in enumerate(rpts) if math.dist(p, (x, y)) <= 10]
        if near and not any(hill(w, *rpts[j], *across(rpts, j), rlv[j][0]) for j in near):
            why = 'smoothing'
        elif min(math.dist((x, y), p) for p in pinsat[q]) <= 50:
            why = 'a pin'
        elif min(t1.seg_dist(low[0], low[1], rv.spot(a), rv.spot(b)) for a, b in zip(rv.runs[q], rv.runs[q][1:])) > 100:
            why = 'corridor: the low ground is over 100 m from the raw chain'
        else:
            why = 'low ground inside the corridor, not taken'
        tally[why] = tally.get(why, 0) + 1
    print('L4CAUSE seed %d: %s' % (seed, tally))
    for x, y, low, k, _ in hills[::max(1, len(hills) // 8)]:
        print('HILLCHECK seed %d: at %.0f %.0f ground %.2f, low side %.0f %.0f ground %.2f' % (seed, x, y, lin(x, y) / 1000, low[0], low[1], lin(*low) / 1000))

    # L5
    for name, rv_, b in (('new path smoothed', rv, built), ('new path before smoothing', rv, rough), ('today laid line', bent, laid)):
        total = s1 = s3 = rawm = 0.0
        for q in rv_.order:
            if rv_.lake[q]:
                continue
            pts = b[q][0]
            total += t1.length(pts)
            got = straight(pts, 1.0)
            s1 += sum(m for m, _, _, _ in got)
            s3 += sum(m for m, _, _, _ in straight(pts, 3.0))
            if name == 'new path smoothed' and got:
                chain = t1.sample([rv.spot(k) for k in rv.runs[q]], 5.0)
                long_ = straight(chain, 1.0)
                rawm += sum(m for m, k, a, z in got if any(k % 4 == k2 % 4 and t1.seg_dist((a[0] + z[0]) / 2, (a[1] + z[1]) / 2, a2, z2) <= 100 for _, k2, a2, z2 in long_))
        print('L5 seed %d | %s | km %.3f straight1 %.3f straight3 %.3f raw-chain-too %.3f' % (seed, name, total / 1000, s1 / 1000, s3 / 1000, rawm / 1000))

    # volume
    c10 = t1.Fld(folder, 'course10.height')
    real = sum(max(0, a - b) for a, b in zip(ground.v, c10.v)) / 1000 * 100
    for name, rr in (('new path', path_rows(w, rv, built)), ('today as built', rows), ('today laid line, this level rule', path_rows(w, bent, laid))):
        a, b = volumes(w, rr)
        print('VOL seed %d | %s | beyond channel %.0f | all %.0f' % (seed, name, a, b))
    print('VOL seed %d | course10 real cut | %.0f' % (seed, real))

    # arriving below a lake's level (information)
    over = 0
    worst = 0
    for a in rv.lakepins:
        for q in range(len(rv.runs)):
            if rv.runs[q][-1] == a and not rv.lake[q]:
                low = rv.held[a] - built[q][1][-1][0]
                over += low > 500
                worst = max(worst, low)
    print('ENTRY seed %d: arriving runs more than 0.5 m under the lake level: %d, largest %.2f' % (seed, over, worst / 1000))

    # pins checked apart from the Fld class: the file's own bytes at the pin, and the lowest node in the pin's radius found anew
    with open(os.path.join(folder, 'slopes10.height.fld'), 'rb') as f:
        blob = f.read()
    byte = lambda i, j: struct.unpack_from('<i', blob, 56 + 4 * (j * ground.w + i))[0]
    for a in sorted(rv.anchors)[::max(1, len(rv.anchors) // 6)][:6]:
        p = w['pin'][a][0]
        x, y = rv.spot(a)
        radius = 30 if a in rv.held or a in rv.lakepins or a not in rv.conf else 100
        brute = min((byte(i, j), j, i) for i in range(int(x - radius) // 10 - 1, int(x + radius) // 10 + 2) for j in range(int(y - radius) // 10 - 1, int(y + radius) // 10 + 2)
                    if 0 <= i < ground.w and 0 <= j < ground.h and math.hypot(i * 10 - x, j * 10 - y) <= radius)
        print('PINCHECK seed %d: raw node %s at %.0f %.0f: pin at %.0f %.0f m (%.1f m off), file bytes %.3f, lin at its metres %.3f; lowest of all nodes within %d m: %.3f at %d %d; %s, held level %s' % (
            seed, a, x, y, p[0] * 10, p[1] * 10, math.hypot(p[0] * 10 - x, p[1] * 10 - y), byte(*p) / 1000, lin(p[0] * 10, p[1] * 10) / 1000,
            radius, brute[0] / 1000, brute[2] * 10, brute[1] * 10, 'confluence' if a in rv.conf else 'head/end' if a in rv.ends else 'lake pin', '%.3f' % (rv.held[a] / 1000) if a in rv.held else '-'))
    lakes(w, folder, seed)


def lakes(w, folder, seed):  # held lakes with a river in and out, widest first
    lake = t1.Fld(folder, 'rivers25.lake')
    rv, nodes = w['rv'], w['nodes']
    seen, out = set(), []
    for c in range(lake.w * lake.h):
        a = (c % lake.w, c // lake.w)
        if lake.v[c] <= 500 or a in seen:
            continue
        comp = [a]
        seen.add(a)
        for i, j in comp:
            for b in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1)):
                if 0 <= b[0] < lake.w and 0 <= b[1] < lake.h and b not in seen and lake.v[b[1] * lake.w + b[0]] > 500:
                    seen.add(b)
                    comp.append(b)
        if len(comp) < 40:
            continue
        cs = set(comp)
        xs, ys = [p[0] for p in comp], [p[1] for p in comp]
        wx, wy = (max(xs) - min(xs) + 1) * 25, (max(ys) - min(ys) + 1) * 25
        ins = [k for k in nodes if k not in cs and rv.next[k] in cs]
        outs = [k for k in cs if k in nodes and rv.next[k] is not None and rv.next[k] not in cs]
        if min(wx, wy) >= 150 and max(wx, wy) >= 300 and ins and outs:
            held = sum(k in rv.held for k in cs if k in nodes) / max(1, sum(k in nodes for k in cs))
            wet = sum(in_lake(w, p[0] * 25, p[1] * 25) is not None for p in comp) / len(comp)
            area = max(nodes[k]['area'] for k in ins) / 1000
            out.append((held > .5 and wet > .5, min(wx, wy), len(comp), area, held, wet, wx, wy, (max(xs) + min(xs)) * 12.5, (max(ys) + min(ys)) * 12.5))
    for ok, _, count, area, held, wet, wx, wy, cx, cy in sorted(out, reverse=True)[:6]:
        print('LAKE seed %d: %.0f %.0f, %d x %d m, %d nodes of 25 m, inflow %.1f km2, river nodes held %.0f %%, 10 m water %.0f %%' % (seed, cx, cy, wx, wy, count, area, 100 * held, 100 * wet))


CAMERAS = {  # the round before (run6809e logs): centre, camera, eye, aim
    'valley7': ((4913, 13287), (5037, 13359), 60.5, (4907, 13284)),
    'loops7': ((13800, 12600), (13778, 12460), 22.5, (13817, 12605)),
    'loops42': ((1000, 3800), (1140, 3716), 21.3, (1085, 3693)),
    'lake42': ((4260, 4130), (4410, 4112), 60.3, (4260, 4112)),
}


def main_pics(folder, dump, seed, binary, outdir, picdir, site, name):
    os.makedirs(picdir, exist_ok=True)
    w = setup(folder, dump)
    rv, ground, nodes, pieces = w['rv'], w['ground'], w['nodes'], w['pieces']
    with open(os.path.join(outdir, 'built.pkl'), 'rb') as f:
        built = pickle.load(f)
    kind, *rest = site.split(':')
    half_window, cam = 500, None
    if kind == 'fixed':
        (cx, cy), cam, eye, aim = CAMERAS[rest[0]]
    else:
        cx, cy, half_window = float(rest[0]), float(rest[1]), int(rest[2])
    x0, y0 = cx - half_window, cy - half_window
    n = int(2 * half_window / e.STEP) + 1
    base = [ground.lin(x0 + i * e.STEP, y0 + j * e.STEP) / 1000 for j in range(n) for i in range(n)]
    lake25 = t1.Fld(folder, 'rivers25.lake')
    levels = e.ponds(folder)
    pond, deep25 = [None] * (n * n), [False] * (n * n)
    for j in range(n):
        for i in range(n):
            x, y = x0 + i * e.STEP, y0 + j * e.STEP
            ci, cj = int((x + 12) // 25), int((y + 12) // 25)
            got = [levels[(ci + u, cj + v)] for u in (-1, 0, 1) for v in (-1, 0, 1) if (ci + u, cj + v) in levels]
            if got:
                pond[j * n + i] = max(got)
            deep25[j * n + i] = lake25.at(int(x / 25 + .5), int(y / 25 + .5)) >= 500

    def close(ax, ay, bx, by):
        far = 2 * half_window + 100
        return max(ax, bx) > x0 - 100 and min(ax, bx) < x0 + far and max(ay, by) > y0 - 100 and min(ay, by) < y0 + far

    cells = {}
    for k, v in nodes.items():
        cells.setdefault((int(v['x'] // 100), int(v['y'] // 100)), []).append(k)

    def near_node(x, y):
        for r in (1, 2, 4, 8):
            got = [k for a in range(int(x // 100) - r, int(x // 100) + r + 1) for b in range(int(y // 100) - r, int(y // 100) + r + 1) for k in cells.get((a, b), ())]
            if got:
                return min(got, key=lambda k: (nodes[k]['x'] - x) ** 2 + (nodes[k]['y'] - y) ** 2)

    today = []
    for p in pieces:
        _, ax, ay, bx, by, half = p
        if close(ax, ay, bx, by):
            a, b = nodes[near_node(ax, ay)], nodes[near_node(bx, by)]
            today.append((ax, ay, bx, by, a['z'] / 1000, b['z'] / 1000, a['z'] / 1000, b['z'] / 1000, half, (a['deep'] + b['deep']) / 2000))
    new = []
    for q in rv.order:
        if rv.lake[q]:
            continue
        pts, lv = built[q]
        for i in range(len(pts) - 1):
            a, b = pts[i], pts[i + 1]
            if close(a[0], a[1], b[0], b[1]):
                node = nodes[lv[i][1]]
                za, zb = lv[i][0] / 1000, lv[i + 1][0] / 1000
                new.append((a[0], a[1], b[0], b[1], za, zb, za, zb, node['half'], node['deep'] / 1000))
    gt, wt = e.cut(base, pond, n, x0, y0, today, lambda g: deep25[g])
    gn, wn = e.cut(base, pond, n, x0, y0, new, lambda g: pond[g] is not None and pond[g] > base[g])
    m = int((2 * half_window - 300) / e.STEP)
    i0 = (n - m) // 2
    mid = sorted(base[(j + i0) * n + i + i0] for j in range(0, m, 5) for i in range(0, m, 5))
    lo, hi = mid[len(mid) // 50], mid[-len(mid) // 50]
    every = 1 if hi - lo < 15 else 2 if hi - lo < 40 else 5
    a, b = e.above(gt, wt, n, i0, m, lo, hi, every), e.above(gn, wn, n, i0, m, lo, hi, every)
    c = e.above(base, e.pond_water(pond, base), n, i0, m, lo, hi, every)
    for segs, col in ((today, (220, 30, 30)), (new, (255, 225, 0))):
        for s in segs:
            steps = int(math.dist(s[0:2], s[2:4]) * 1.5) + 1
            for k in range(steps + 1):
                px = int((s[0] + (s[2] - s[0]) * k / steps - x0 - i0 * e.STEP))
                py = int((s[1] + (s[3] - s[1]) * k / steps - y0 - i0 * e.STEP))
                for uu, vv in ((0, 0), (1, 0), (0, 1), (1, 1)):
                    if 0 <= px + uu < 2 * m and 0 <= py + vv < 2 * m:
                        o = ((py + vv) * 2 * m + px + uu) * 3
                        c[o:o + 3] = bytes(col)
    W, img = e.join([a, b, c], 2 * m, 2 * m)
    e.png(os.path.join(picdir, name + '-above.png'), W, 2 * m, img)

    def zat(x, y):
        i, j = int((x - x0) / e.STEP), int((y - y0) / e.STEP)
        if not (0 <= i < n and 0 <= j < n):
            return ground.lin(x, y) / 1000
        g = i + n * j
        return max(gt[g], gn[g], wt[g] or -1e9, wn[g] or -1e9)

    if cam is None:  # a bank camera for the new lake: the most visible water of both, as the round before
        wetpts = [(x0 + i * e.STEP, y0 + j * e.STEP) for j in range(i0, i0 + m, 12) for i in range(i0, i0 + m, 12) if wn[j * n + i] is not None]
        ponded = [(x0 + i * e.STEP, y0 + j * e.STEP) for j in range(i0, i0 + m, 8) for i in range(i0, i0 + m, 8) if pond[j * n + i] is not None and pond[j * n + i] > base[j * n + i]]
        aim = (sum(p[0] for p in ponded) / len(ponded), sum(p[1] for p in ponded) / len(ponded)) if ponded else (cx, cy)
        best = None
        for r in (150, 220, 300, 380):
            for k in range(24):
                c_ = (aim[0] + r * math.cos(k * math.pi / 12), aim[1] + r * math.sin(k * math.pi / 12))
                if not (x0 < c_[0] < x0 + 2 * half_window and y0 < c_[1] < y0 + 2 * half_window):
                    continue
                height = zat(*c_) + 30
                head = math.atan2(aim[1] - c_[1], aim[0] - c_[0])
                score = 0
                for p in wetpts:
                    dist = math.dist(c_, p)
                    z = zat(*p) + .3
                    if dist < 25 or abs(math.remainder(math.atan2(p[1] - c_[1], p[0] - c_[0]) - head, 2 * math.pi)) > math.radians(32):
                        continue
                    score += all(zat(c_[0] + (p[0] - c_[0]) * s * 6 / dist, c_[1] + (p[1] - c_[1]) * s * 6 / dist) <= height + (z - height) * s * 6 / dist + .3 for s in range(1, int(dist / 6)))
                if best is None or score > best[0]:
                    best = (score, c_, height)
        _, cam, eye = best
    far = lambda x, y: ground.lin(x, y) / 1000
    a = e.view(gt, wt, n, x0, y0, far, cam, aim, eye, lo, hi)
    b = e.view(gn, wn, n, x0, y0, far, cam, aim, eye, lo, hi)
    W, img = e.join([a, b], 960, 540)
    e.png(os.path.join(picdir, name + '-bank.png'), W, 540, img)
    print('PICS %s: %d today pieces, %d new; camera %.0f %.0f eye %.1f aim %.0f %.0f; shade %.1f to %.1f m, contour %d m; view %d m' % (
        name, len(today), len(new), cam[0], cam[1], eye, aim[0], aim[1], lo, hi, every, int(m * e.STEP)))


def main():
    sys.stdout.reconfigure(line_buffering=True)
    a = sys.argv[1:]
    if a[0] == 'run':
        main_run(a[1], a[2], int(a[3]), a[4], a[5])
    else:
        main_pics(a[1], a[2], int(a[3]), a[4], a[5], a[6], a[7], a[8])


if __name__ == '__main__':
    main()
