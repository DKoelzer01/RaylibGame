#!/usr/bin/env python3
"""#6809 (board 19052). PROBE, NEVER MERGED. One LEVEL-only rerun and one confluence-pin try. Written and pushed BEFORE the run.

Path and smoothing are path6809f's, untouched (search and smoothing still read the lower-bank level). Only the level written
along the finished path changes:
  level = running minimum of the lower of (lower bank, natural floor at the path point); lake points and held lakes as before;
  bed = level - channel depth.
Confluence try (same run): confluence pin = lowest 10 m node within 30 m of the raw confluence node instead of 100 m
(my reading of "the node where the two raw chains meet, moved at most 30 m"). Held-lake pins unchanged.

LINES (seeds 42 / 7 / 1234 together, points every 10 m, lakes and sea left out):
  A  at most 10 of the 30 old places are faults;
  B  at most 5 rises over 8.54 m;
  C  deepest rise at most 12 m;
  D  (as ordered) level over the floor AT THE PATH POINT: over 0.5 m at most 2 % of points, over 2 m at most 0.2 %.
     NOTE: 0 by construction under the new level rule. Reported, no evidence.
  E  (mine, the one that can fail) the same two limits for level over the LOWEST 10 m ground across the channel, out to the
     node's half width, every 1 m.
  KEEP the 30 m pin only if every line met with 100 m is also met with 30 m.
Missed: list by cause; no second round.
Information: E out to max(10 m, half); hillside points with low ground beyond a bank; straight 0/45; cut volume (lower-bank
rule in the same run, today from the r5 logs); runs arriving under a lake's level; confluences with a turn over 60 degrees.
'Dry' (water missing on the 10 m nodes at the half width) is NOT measured: which 10 m nodes the real layer writes water to
is not designed yet and needs the export; a test on this probe's own level and bed is wet by construction. Build plan.

Usage: path6809g.py run <folder> <dump> <seed> <built path6809f> <out folder>
       path6809g.py pics <folder> <dump> <seed> <built> <out folder> <pic folder> <keep 100|30>
       path6809g.py conf <folder> <dump> <seed> <out folder> <pic folder> <x> <y> <name>
"""
import math
import os
import pickle
import struct
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import path6809 as t1
import path6809b as t2
import path6809e as e
import path6809f as f


def repin(w, radius):
    rv, ground = w['rv'], w['ground']
    pin = dict(w['pin'])
    for a in rv.conf - set(rv.held) - rv.lakepins:
        pin[a] = [min(t2.within(*rv.spot(a), radius), key=lambda p: (ground.at(*p), p[1], p[0]))]
    return dict(w, pin=pin)


def relevel(w, built):  # the same points; F = running minimum of min(lower bank, floor)
    rv, lin = w['rv'], w['ground'].lin
    fin, out = {}, {}
    for q in rv.order:
        a, b = rv.runs[q][0], rv.runs[q][-1]
        Fin = rv.held.get(a, fin.get(a))
        pts, lv = built[q]
        if rv.lake[q]:
            F = rv.held.get(b, Fin)
            new = [(F, a, F, F), (F, b, F, F)]
        else:
            F, new = Fin, []
            for p, (_, k, L, bank) in zip(pts, lv):
                here = L if L is not None else min(bank, lin(*p))
                F = here if F is None else min(F, here)
                new.append((F, k, L, bank))
        out[q] = (pts, new)
        F = new[-1][0]
        F = min(F, fin.get(b, F))
        fin[b] = rv.held.get(b, F)
    return out


def dry_points(w, built):  # (q, i, x, y, ux, uy, F, node key): every 10 m, lakes and sea left out
    rv, lin = w['rv'], w['ground'].lin
    for q in rv.order:
        if rv.lake[q]:
            continue
        pts, lv = built[q]
        for i in range(0, len(pts) - 1, 2):
            F, k, L, _ = lv[i]
            x, y = pts[i]
            if L is None and k not in rv.held and lin(x, y) > 0:
                yield (q, i, x, y, *f.across(pts, i), F, k)


def over_cross(w, x, y, ux, uy, F, reach):  # mm the level stands over the lowest ground within `reach` across the path
    lin = w['ground'].lin
    n = int(reach)
    low = lin(x, y)
    for s in range(-n, n + 1):
        px, py = x + ux * s, y + uy * s
        if f.in_lake(w, px, py) is None:
            low = min(low, lin(px, py))
    return F - low


def sharp(w, built):  # confluences with a turn over 60 degrees (15 m chords) within 60 m of the pin
    rv = w['rv']
    conf = rv.conf - set(rv.held) - rv.lakepins
    at = {a: (w['pin'][a][0][0] * 10, w['pin'][a][0][1] * 10) for a in conf}
    bad = set()
    for q in rv.order:
        pts = built[q][0]
        for a in (rv.runs[q][0], rv.runs[q][-1]):
            if a not in conf:
                continue
            for i in range(3, len(pts) - 3):
                if math.dist(pts[i], at[a]) > 60:
                    continue
                h1 = math.atan2(pts[i][1] - pts[i - 3][1], pts[i][0] - pts[i - 3][0])
                h2 = math.atan2(pts[i + 3][1] - pts[i][1], pts[i + 3][0] - pts[i][0])
                if abs(math.remainder(h2 - h1, 2 * math.pi)) > math.radians(60):
                    bad.add(a)
                    break
    return len(bad), len(conf)


def measure(tag, w, built, rough, seed):
    rv, nodes, lin = w['rv'], w['nodes'], w['ground'].lin
    head = '%s seed %d' % (tag, seed)
    # B, C
    recs, edges, index = f.graph(w, rv, built, lambda q, i: f.rise_of(w, built[q][0][i], built[q][1][i]))
    every = t1.rises(recs, edges)
    centre = f.centre_rise(w, rv, built)
    where = {}
    for q, ids in index.items():
        for i, r in enumerate(ids):
            where.setdefault(r, (q, i))
    print('BC %s: rises over 8.54 m %d, over 5 m %d, deepest %.2f' % (head, sum(v > 8540 for v, _, _ in every), sum(v > 5000 for v, _, _ in every), every[0][0] / 1000 if every else 0))
    for rank, (depth, c, _) in enumerate(every):
        if depth <= 8540 and rank >= 3:
            break
        q, i = where[c]
        why = 'lower bank' if centre[q][i] <= depth / 2 else 'the ground climbs along the path'
        print('RISE %s: %.2f m at %.0f %.0f: %s' % (head, depth / 1000, recs[c]['x'], recs[c]['y'], why))
    # A
    bent = t2.River(nodes, rv.held)

    def near_runs(x, y, km2):
        close = [k for k in nodes if math.hypot(bent.n[k]['x'] - x, bent.n[k]['y'] - y) <= 60]
        if not close:
            return set()
        k = min(close, key=lambda k: (abs(math.log(bent.n[k]['area'] / (km2 * 1000))), math.hypot(bent.n[k]['x'] - x, bent.n[k]['y'] - y)))
        chain = set([k] + rv.walk(k, 8, True) + rv.walk(k, 8, False))
        return {q for q in range(len(rv.runs)) if chain & set(rv.runs[q])}

    faults, tally = 0, {}
    for r, (x, y, cut, km2) in enumerate(t1.OLD[seed]):
        best = None
        for q in near_runs(x, y, km2):
            for i, p in enumerate(built[q][0]):
                if math.hypot(p[0] - x, p[1] - y) <= 100:
                    v = f.rise_of(w, p, built[q][1][i])
                    if best is None or v > best[0]:
                        best = (v, q, i)
        bad = best is None or best[0] > cut * 500
        faults += bad
        if bad:
            why = 'no path within 100 m' if best is None else 'lower bank' if centre[best[1]][best[2]] <= best[0] / 2 else 'the ground climbs along the path'
            tally[why] = tally.get(why, 0) + 1
            print('OLD %s #%d: cut %.2f at %d %d, rise %s FAULT %s' % (head, r + 1, cut, x, y, 'none' if best is None else '%.2f' % (best[0] / 1000), why))
    print('A %s: faults %d of %d; causes %s' % (head, faults, len(t1.OLD[seed]), tally))
    # D, E, hillside
    total = d05 = d2 = e05 = e2 = w05 = w2 = hill = beyond = 0
    causes = {}
    worst = []
    for q, i, x, y, ux, uy, F, k in dry_points(w, built):
        half = nodes[k]['half']
        off = max(10.0, half)
        total += 1
        at = F - lin(x, y)
        d05 += at > 500
        d2 += at > 2000
        inch = over_cross(w, x, y, ux, uy, F, half)
        e05 += inch > 500
        e2 += inch > 2000
        inbank = over_cross(w, x, y, ux, uy, F, off)
        w05 += inbank > 500
        w2 += inbank > 2000
        if inch > 500:
            rpts, rlv = rough[q]
            near = [j for j, p in enumerate(rpts) if math.dist(p, (x, y)) <= 10]
            if near and not any(over_cross(w, *rpts[j], *f.across(rpts, j), rlv[j][0], half) > 500 for j in near):
                why = 'smoothing'
            elif min(math.dist((x, y), built[q][0][0]), math.dist((x, y), built[q][0][-1])) <= 50:
                why = 'within 50 m of a pin'
            else:
                why = 'ground beside the path point, inside the channel, lies lower'
            causes[why] = causes.get(why, 0) + 1
            worst.append((inch, round(x), round(y)))
        if f.hill(w, x, y, ux, uy, F) is not None:
            hill += 1
            beyond += any(f.in_lake(w, x + ux * s * m, y + uy * s * m) is None and lin(x + ux * s * m, y + uy * s * m) < F - 2000
                          for s in (1, -1) for m in range(5, 51, 5) if m > off)
    print('DE %s: points %d | D over05 %d over2 %d | E over05 %d over2 %d | to-bank over05 %d over2 %d | hillside %d beyond-bank %d' % (head, total, d05, d2, e05, e2, w05, w2, hill, beyond))
    print('ECAUSE %s: %s; worst %s' % (head, causes, ['%.2f at %d %d' % (v / 1000, x, y) for v, x, y in sorted(worst, reverse=True)[:3]]))
    # straight, volume, lake entries, hooks
    km = s1 = 0.0
    for q in rv.order:
        if not rv.lake[q]:
            km += t1.length(built[q][0])
            s1 += sum(m for m, _, _, _ in f.straight(built[q][0], 1.0))
    a, b = f.volumes(w, f.path_rows(w, rv, built))
    over = worstin = 0
    for a_ in rv.lakepins:
        for q in range(len(rv.runs)):
            if rv.runs[q][-1] == a_ and not rv.lake[q]:
                low = rv.held[a_] - built[q][1][-1][0]
                over += low > 500
                worstin = max(worstin, low)
    n, nc = sharp(w, built)
    print('INFO %s: km %.3f straight %.3f | vol beyond %.0f all %.0f | lake entries over 0.5 m %d worst %.2f | confluences with a sharp turn %d of %d' % (head, km / 1000, s1 / 1000, a, b, over, worstin / 1000, n, nc))


def make(folder, dump, binary, outdir, radius):
    w = f.setup(folder, dump)
    if radius != 100:
        w = repin(w, radius)
    rv = w['rv']
    raw = f.search(w, folder, binary, os.path.join(outdir, str(radius)))
    old = f.build(w, rv, rv.spot, raw, True)
    rough = f.build(w, rv, rv.spot, raw, False)
    return w, old, rough


def pincheck(w, folder, seed):  # the file's own bytes around two confluence pins of the 30 m try, as a grid to read by eye
    rv, ground = w['rv'], w['ground']
    with open(os.path.join(folder, 'slopes10.height.fld'), 'rb') as h:
        blob = h.read()
    conf = sorted(rv.conf - set(rv.held) - rv.lakepins)
    for a in (conf[len(conf) // 3], conf[2 * len(conf) // 3]):
        x, y = rv.spot(a)
        p = w['pin'][a][0]
        print('PINCHECK seed %d: raw node at %.0f %.0f m, pin at %d %d m (%.1f m off); metres of height, * = within 30 m, P = pin' % (seed, x, y, p[0] * 10, p[1] * 10, math.hypot(p[0] * 10 - x, p[1] * 10 - y)))
        for j in range(int(y // 10) - 3, int(y // 10) + 5):
            row = []
            for i in range(int(x // 10) - 3, int(x // 10) + 5):
                v = struct.unpack_from('<i', blob, 56 + 4 * (j * ground.w + i))[0] / 1000
                row.append('%8.3f%s' % (v, 'P' if (i, j) == p else '*' if math.hypot(i * 10 - x, j * 10 - y) <= 30 else ' '))
            print('   y %5d | %s' % (j * 10, ' '.join(row)))
        print('   x %d .. %d' % (int(x // 10 - 3) * 10, int(x // 10 + 4) * 10))


def main_run(folder, dump, seed, binary, outdir):
    for radius in (100, 30):
        w, old, rough = make(folder, dump, binary, outdir, radius)
        rv = w['rv']
        new = relevel(w, old)
        for name, b in (('old', old), ('new', new)):
            with open(os.path.join(outdir, '%s%d.pkl' % (name, radius)), 'wb') as h:
                pickle.dump(b, h)
        measure('bank%d' % radius, w, old, rough, seed)  # the lower-bank rule: at 100 m it must repeat r5
        measure('floor%d' % radius, w, new, relevel(w, rough), seed)
    pincheck(w, folder, seed)
    lin = w['ground']
    conf = rv.conf - set(rv.held) - rv.lakepins
    wide = f.setup(folder, dump)['pin']
    nodes = w['nodes']
    for cx, cy, half in ((4913, 13287, 350), (5075, 13237, 500)) if seed == 7 else ():
        cand = []
        for a in conf:
            x, y = rv.spot(a)
            arms = sorted((nodes[d]['area'] for d in rv.donors[a]), reverse=True)
            if abs(x - cx) <= half and abs(y - cy) <= half and len(arms) > 1:
                p, q = wide[a][0], w['pin'][a][0]
                cand.append((math.dist(p, q) * 10, arms[1] / 1000, round(x), round(y)))
        for shift, km2, x, y in sorted(cand, reverse=True)[:4]:
            print('CONF seed %d window %d %d: at %d %d, pin shift 100 vs 30 %.0f m, smaller arm %.1f km2' % (seed, cx, cy, x, y, shift, km2))


def main_pics(folder, dump, seed, binary, outdir, picdir, keep):  # today | new, with the kept variant
    sub = os.path.join(outdir, 'pic')
    os.makedirs(sub, exist_ok=True)
    with open(os.path.join(outdir, 'new%s.pkl' % keep), 'rb') as h:
        built = pickle.load(h)
    with open(os.path.join(sub, 'built.pkl'), 'wb') as h:
        pickle.dump(built, h)
    for site, name in ((('fixed:valley7', 'valley-seed7'), ('lake:4913:13287:500', 'valley-extracamera-seed7')) if seed == 7 else (('fixed:loops42', 'loops-seed42'),)):
        f.main_pics(folder, dump, seed, binary, sub, picdir, site, name)


def main_conf(folder, dump, seed, outdir, picdir, cx, cy, name):  # pin 100 m | pin 30 m | both lines (100 red, 30 yellow)
    os.makedirs(picdir, exist_ok=True)
    w = f.setup(folder, dump)
    rv, ground, nodes = w['rv'], w['ground'], w['nodes']
    half_window = 300
    x0, y0 = cx - half_window, cy - half_window
    n = int(2 * half_window / e.STEP) + 1
    base = [ground.lin(x0 + i * e.STEP, y0 + j * e.STEP) / 1000 for j in range(n) for i in range(n)]
    levels = e.ponds(folder)
    pond = [None] * (n * n)
    for j in range(n):
        for i in range(n):
            ci, cj = int((x0 + i * e.STEP + 12) // 25), int((y0 + j * e.STEP + 12) // 25)
            got = [levels[(ci + u, cj + v)] for u in (-1, 0, 1) for v in (-1, 0, 1) if (ci + u, cj + v) in levels]
            if got:
                pond[j * n + i] = max(got)

    def segments(radius):
        with open(os.path.join(outdir, 'new%d.pkl' % radius), 'rb') as h:
            built = pickle.load(h)
        out = []
        for q in rv.order:
            if rv.lake[q]:
                continue
            pts, lv = built[q]
            for i in range(len(pts) - 1):
                a, b = pts[i], pts[i + 1]
                if abs(a[0] - cx) < half_window + 100 and abs(a[1] - cy) < half_window + 100:
                    node = nodes[lv[i][1]]
                    za, zb = lv[i][0] / 1000, lv[i + 1][0] / 1000
                    out.append((a[0], a[1], b[0], b[1], za, zb, za, zb, node['half'], node['deep'] / 1000))
        return out

    segs = [segments(100), segments(30)]
    cuts = [e.cut(base, pond, n, x0, y0, s, lambda g: pond[g] is not None and pond[g] > base[g]) for s in segs]
    m = int((2 * half_window - 300) / e.STEP)
    i0 = (n - m) // 2
    mid = sorted(base[(j + i0) * n + i + i0] for j in range(0, m, 5) for i in range(0, m, 5))
    lo, hi = mid[len(mid) // 50], mid[-len(mid) // 50]
    every = 1 if hi - lo < 15 else 2 if hi - lo < 40 else 5
    imgs = [e.above(g, wt, n, i0, m, lo, hi, every) for g, wt in cuts]
    c = e.above(base, e.pond_water(pond, base), n, i0, m, lo, hi, every)
    for s_, col in zip(segs, ((220, 30, 30), (255, 225, 0))):
        for s in s_:
            steps = int(math.dist(s[0:2], s[2:4]) * 1.5) + 1
            for k in range(steps + 1):
                px = int(s[0] + (s[2] - s[0]) * k / steps - x0 - i0 * e.STEP)
                py = int(s[1] + (s[3] - s[1]) * k / steps - y0 - i0 * e.STEP)
                for uu, vv in ((0, 0), (1, 0), (0, 1), (1, 1)):
                    if 0 <= px + uu < 2 * m and 0 <= py + vv < 2 * m:
                        o = ((py + vv) * 2 * m + px + uu) * 3
                        c[o:o + 3] = bytes(col)
    W, img = e.join(imgs + [c], 2 * m, 2 * m)
    e.png(os.path.join(picdir, name + '-above.png'), W, 2 * m, img)

    def zat(x, y):
        i, j = int((x - x0) / e.STEP), int((y - y0) / e.STEP)
        if not (0 <= i < n and 0 <= j < n):
            return ground.lin(x, y) / 1000
        g = i + n * j
        return max(cuts[0][0][g], cuts[1][0][g], cuts[0][1][g] or -1e9, cuts[1][1][g] or -1e9)

    wet = [(x0 + i * e.STEP, y0 + j * e.STEP) for j in range(i0, i0 + m, 8) for i in range(i0, i0 + m, 8) if cuts[1][1][j * n + i] is not None]
    aim = (cx, cy)
    best = None
    for r in (90, 130, 180, 250):
        for k in range(24):
            c_ = (aim[0] + r * math.cos(k * math.pi / 12), aim[1] + r * math.sin(k * math.pi / 12))
            height = zat(*c_) + 25
            head = math.atan2(aim[1] - c_[1], aim[0] - c_[0])
            score = 0
            for p in wet:
                dist = math.dist(c_, p)
                z = zat(*p) + .3
                if dist < 20 or abs(math.remainder(math.atan2(p[1] - c_[1], p[0] - c_[0]) - head, 2 * math.pi)) > math.radians(32):
                    continue
                score += all(zat(c_[0] + (p[0] - c_[0]) * s * 6 / dist, c_[1] + (p[1] - c_[1]) * s * 6 / dist) <= height + (z - height) * s * 6 / dist + .3 for s in range(1, int(dist / 6)))
            if best is None or score > best[0]:
                best = (score, c_, height)
    _, cam, eye = best
    far = lambda x, y: ground.lin(x, y) / 1000
    W, img = e.join([e.view(g, wt, n, x0, y0, far, cam, aim, eye, lo, hi) for g, wt in cuts], 960, 540)
    e.png(os.path.join(picdir, name + '-bank.png'), W, 540, img)
    print('CONFPIC %s: at %.0f %.0f, camera %.0f %.0f eye %.1f; view %d m, contour %d m' % (name, cx, cy, cam[0], cam[1], eye, int(m * e.STEP), every))


def main_sites(folder, dump, seed, outdir, picdir):  # added after the run: two confluences for the pictures, by largest pin shift
    w = f.setup(folder, dump)
    rv, nodes = w['rv'], w['nodes']
    near, done = repin(w, 30)['pin'], []
    for cx, cy, half, name in (((4913, 13287, 350, 'conf1'),) if seed == 7 else ((1000, 3800, 500, 'conf2'),)):
        cand = []
        for a in rv.conf - set(rv.held) - rv.lakepins:
            x, y = rv.spot(a)
            arms = sorted((nodes[d]['area'] for d in rv.donors[a]), reverse=True)
            if abs(x - cx) <= half and abs(y - cy) <= half and len(arms) > 1 and all(math.dist((x, y), d) > 200 for d in done):
                cand.append((math.dist(w['pin'][a][0], near[a][0]) * 10, arms[1] / 1000, x, y))
        shift, km2, x, y = max(cand)
        done.append((x, y))
        print('CONF %s seed %d: at %.0f %.0f, pin shift 100 vs 30 %.0f m, smaller arm %.1f km2' % (name, seed, x, y, shift, km2))
        main_conf(folder, dump, seed, outdir, picdir, x, y, '%s-seed%d' % (name, seed))


def main():
    sys.stdout.reconfigure(line_buffering=True)
    a = sys.argv[1:]
    if a[0] == 'run':
        main_run(a[1], a[2], int(a[3]), a[4], a[5])
    elif a[0] == 'pics':
        main_pics(a[1], a[2], int(a[3]), a[4], a[5], a[6], int(a[7]))
    elif a[0] == 'sites':
        main_sites(a[1], a[2], int(a[3]), a[4], a[5])
    else:
        main_conf(a[1], a[2], int(a[3]), a[4], a[5], float(a[6]), float(a[7]), a[8])


if __name__ == '__main__':
    main()
