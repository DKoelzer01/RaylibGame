#!/usr/bin/env python3
"""#6809 (board 18925 point 3). PROBE, NEVER MERGED. Offline pictures: today's line and the new path cut into slopes10 with
course10's own channel rule, at 2 m, from the same camera. No weathering, no rock, no voxels, no game water drawing.

today  course10's drawn pieces (loops in), level = its +-6 node mean (the N records), width and depth of the node.
new    the wet-pins path (path6809d), level = running minimum, water no higher than the lower bank, width and depth of the node.
Bank slope 1.0 for both (course10 takes the rock's, 0.61 to 2.3). Lakes: the export's rule (3 x 3 pond nodes).
Usage: path6809e.py <folder> <dump> <seed> <built path6809b> <out folder> <pic folder> <site: valley:x:y | loops | lake> [smooth]
"""
import math
import os
import struct
import sys
import zlib

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import path6809 as t1
import path6809d as d

STEP = 2.0


def png(path, w, h, rgb):
    def chunk(k, b):
        return struct.pack('>I', len(b)) + k + b + struct.pack('>I', zlib.crc32(k + b))
    raw = b''.join(b'\0' + bytes(rgb[y * w * 3:(y + 1) * w * 3]) for y in range(h))
    with open(path, 'wb') as f:
        f.write(b'\x89PNG\r\n\x1a\n' + chunk(b'IHDR', struct.pack('>IIBBBBB', w, h, 8, 2, 0, 0, 0)) + chunk(b'IDAT', zlib.compress(raw, 6)) + chunk(b'IEND', b''))


class Side:
    def __init__(self, n, x0, y0):
        self.n, self.x0, self.y0 = n, x0, y0


def ponds(folder):  # 25 m node -> lake level m, as export.h
    high, lake = t1.Fld(folder, 'rivers25.height'), t1.Fld(folder, 'rivers25.lake')
    out, seen = {}, set()
    for k in range(lake.w * lake.h):
        a = (k % lake.w, k // lake.w)
        if lake.v[k] <= 500 or a in seen:
            continue
        q = [a]
        seen.add(a)
        for i, j in q:
            for b in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1)):
                if 0 <= b[0] < lake.w and 0 <= b[1] < lake.h and b not in seen and lake.v[b[1] * lake.w + b[0]] > 500:
                    seen.add(b)
                    q.append(b)
        level = sorted(high.v[j * lake.w + i] + lake.v[j * lake.w + i] for i, j in q)[len(q) // 2] / 1000
        for node in q:
            out[node] = level
    return out


def cut(base, pond, n, x0, y0, segs, uncut):  # segs: (ax, ay, bx, by, za, zb, wa, wb, half, deep) m; -> ground, water level or None
    INF = 1e18
    cap, bed, sink = [INF] * (n * n), [INF] * (n * n), [0.0] * (n * n)
    near, level = [INF] * (n * n), [0.0] * (n * n)
    for ax, ay, bx, by, za, zb, wa, wb, half, deep in segs:
        vx, vy = bx - ax, by - ay
        len2 = vx * vx + vy * vy or 1.0
        far = 100.0
        i1, i2 = max(0, int((min(ax, bx) - far - x0) / STEP)), min(n - 1, int((max(ax, bx) + far - x0) / STEP) + 1)
        j1, j2 = max(0, int((min(ay, by) - far - y0) / STEP)), min(n - 1, int((max(ay, by) + far - y0) / STEP) + 1)
        zlo = min(za, zb)
        for j in range(j1, j2 + 1):
            py = y0 + j * STEP - ay
            for i in range(i1, i2 + 1):
                px = x0 + i * STEP - ax
                u = (px * vx + py * vy) / len2
                u = 0.0 if u < 0 else 1.0 if u > 1 else u
                qx, qy = px - vx * u, py - vy * u
                r2 = qx * qx + qy * qy
                if r2 > far * far:
                    continue
                g = j * n + i
                r = math.sqrt(r2)
                if r - half < near[g]:
                    near[g], level[g] = r - half, wa + (wb - wa) * u
                if r < half:
                    under = deep * (1 - r2 / (half * half))
                    z = za + (zb - za) * u
                    if z - under < bed[g]:
                        bed[g] = z - under
                    if under > sink[g]:
                        sink[g] = under
                elif zlo + r - half < base[g]:
                    o = max(0.0, r - 60)
                    c = za + (zb - za) * u + o * o / 800 + (r - half)
                    if c < cap[g]:
                        cap[g] = c
    ground, water = list(base), [None] * (n * n)
    for g in range(n * n):
        if not uncut(g):
            ground[g] = min(base[g] - sink[g], cap[g], bed[g])
        if near[g] < 0 and level[g] > ground[g]:
            water[g] = level[g]
        if pond[g] is not None and pond[g] > ground[g] and (water[g] is None or pond[g] > water[g]):
            water[g] = pond[g]
    return ground, water


LOW, HIGH = (92, 118, 70), (170, 150, 112)


def colour(ground, water, n, g, lo, hi):
    i, j = g % n, g // n
    gx = (ground[g + (i < n - 1)] - ground[g - (i > 0)]) / (2 * STEP)
    gy = (ground[g + n * (j < n - 1)] - ground[g - n * (j > 0)]) / (2 * STEP)
    light = (gx * .6 + gy * .6 + .55) / math.sqrt(gx * gx + gy * gy + 1) / math.sqrt(.6 * .6 * 2 + .55 * .55)
    shade = .25 + .85 * max(0.0, light)
    if water[g] is not None:
        deep = min(1.0, (water[g] - ground[g]) / 3)
        return (int(60 - 30 * deep), int(150 - 60 * deep), int(225 - 50 * deep))
    t = (ground[g] - lo) / max(1.0, hi - lo)
    t = 0.0 if t < 0 else 1.0 if t > 1 else t
    return tuple(min(255, int((a + (b - a) * t) * shade)) for a, b in zip(LOW, HIGH))


def above(ground, water, n, i0, m, lo, hi, every):  # m x m cells from (i0, i0), 2 px a cell, a contour line every `every` m
    img = bytearray(3 * 4 * m * m)
    for j in range(m):
        for i in range(m):
            g = (j + i0) * n + i + i0
            c = colour(ground, water, n, g, lo, hi)
            if water[g] is None and (int(ground[g] // every) != int(ground[g + 1] // every) or int(ground[g] // every) != int(ground[g + n] // every)):
                c = tuple(int(v * .65) for v in c)
            for v in (0, 1):
                for u in (0, 1):
                    o = ((2 * j + v) * 2 * m + 2 * i + u) * 3
                    img[o:o + 3] = bytes(c)
    return img


def view(ground, water, n, x0, y0, far_ground, cam, aim, eye, lo, hi, W=960, H=540):  # from the bank: a ray march a column
    img = bytearray(W * H * 3)
    for y in range(H):
        s = y / H
        row = bytes((int(150 + 60 * s), int(185 + 45 * s), int(225 + 20 * s))) * W
        img[y * W * 3:(y + 1) * W * 3] = row
    head = math.atan2(aim[1] - cam[1], aim[0] - cam[0])
    f = (W / 2) / math.tan(math.radians(35))
    horizon = H * .32
    cache = {}
    dist_to_aim = math.dist(cam, aim)
    for col in range(W):
        side = (col - W / 2) / f
        dx, dy = math.cos(head) - math.sin(head) * side, math.sin(head) + math.cos(head) * side  # per m of depth
        top, dist = H, 3.0
        while dist < 1200 and top > 0:
            x, y = cam[0] + dx * dist, cam[1] + dy * dist
            u, v = (x - x0) / STEP, (y - y0) / STEP
            i, j = int(u), int(v)
            if 0 <= i < n - 1 and 0 <= j < n - 1:
                u, v = u - i, v - j
                g = j * n + i
                z = (ground[g] * (1 - u) + ground[g + 1] * u) * (1 - v) + (ground[g + n] * (1 - u) + ground[g + n + 1] * u) * v
                k = g + (u > .5) + n * (v > .5)
                wl = water[k]
                wet = wl is not None and wl > z
                if wet:
                    z = wl
                c = cache.get(k)
                if c is None:
                    c = cache[k] = colour(ground, water, n, k, lo, hi)
                if not wet and water[k] is not None:
                    c = (110, 110, 90)
            else:
                z = far_ground(x, y)
                c = (120, 135, 100)
            sy = int(horizon - (z - eye) / dist * f)
            if sy < top:
                fog = min(.7, dist / 1600)
                px = bytes(int(a + (b - a) * fog) for a, b in zip(c, (190, 210, 232)))
                for yy in range(max(0, sy), top):
                    o = (yy * W + col) * 3
                    img[o:o + 3] = px
                top = max(0, sy)
            dist += .5 + dist * .004
    return img


def join(images, w, h, gap=8):
    W = len(images) * w + (len(images) - 1) * gap
    out = bytearray([255]) * (W * h * 3)
    for k, img in enumerate(images):
        for y in range(h):
            o = (y * W + k * (w + gap)) * 3
            out[o:o + w * 3] = img[y * w * 3:(y + 1) * w * 3]
    return W, out


def main():
    folder, dump, seed, binary, outdir, picdir, site = sys.argv[1:8]
    smooth = 'smooth' in sys.argv[8:]
    sys.stdout.reconfigure(line_buffering=True)
    os.makedirs(picdir, exist_ok=True)
    w = d.solve(folder, dump, binary, outdir)
    rv, ground, paths, nodes, pieces = w['rv'], w['ground'], w['paths'], w['nodes'], w['pieces']
    nspot = [(v['x'], v['y'], k) for k, v in nodes.items()]
    cells = {}
    for x, y, k in nspot:
        cells.setdefault((int(x // 100), int(y // 100)), []).append(k)

    def near_node(x, y):
        for r in (1, 2, 4, 8):
            got = [k for a in range(int(x // 100) - r, int(x // 100) + r + 1) for b in range(int(y // 100) - r, int(y // 100) + r + 1) for k in cells.get((a, b), ())]
            if got:
                return min(got, key=lambda k: (nodes[k]['x'] - x) ** 2 + (nodes[k]['y'] - y) ** 2)

    L = {q: t1.length(paths[q]) for q in paths}
    # the site
    if site.startswith('valley'):
        _, cx, cy = site.split(':')
        cx, cy = float(cx), float(cy)
    elif site == 'loops':
        bins = {}
        for p in pieces:
            if p[0] == 1:
                k = (int(p[1] // 400), int(p[2] // 400))
                bins[k] = bins.get(k, 0) + math.dist(p[1:3], p[3:5])

        def relief(k):
            z = sorted(ground.lin((k[0] + a / 10) * 400, (k[1] + b / 10) * 400) / 1000 for a in range(11) for b in range(11))
            return z[int(len(z) * .9)] - z[int(len(z) * .1)]
        cand = [(v, relief(k), k) for k, v in bins.items() if v >= 500]
        for limit in (3, 5, 8, 12, 20, 40, 1e9):
            low = [c for c in cand if c[1] < limit]
            if low:
                break
        v, rel, k = max(low)
        cx, cy = (k[0] + .5) * 400, (k[1] + .5) * 400
        print('SITE loops seed %s: %.0f %.0f, relief (10-90 %%) %.1f m, loop-drawn line %.0f m in the 400 m cell (cells under %g m: %d)' % (seed, cx, cy, rel, v, limit, len(low)))
    else:
        level25 = ponds(folder)
        size = {}
        for v in level25.values():
            size[v] = size.get(v, 0) + 1

        def lake_of(a):
            i, j = a
            got = [level25[(i + u, j + v)] for u in (-2, -1, 0, 1, 2) for v in (-2, -1, 0, 1, 2) if (i + u, j + v) in level25]
            return max(got, key=lambda v: size[v]) if got else None
        ends = [q for q in range(len(rv.runs)) if rv.runs[q][-1] in rv.lakepins and not rv.lake[q]]
        print('LAKEPICK: arriving runs %d, of 100 m and more %d, lake sizes of their ends: %s' % (len(ends), sum(L[q] >= 100 for q in ends),
              sorted((size.get(lake_of(rv.runs[q][-1]), 0) for q in ends if L[q] >= 100), reverse=True)[:8]))
        best = None
        for q in range(len(rv.runs)):
            a = rv.runs[q][-1]
            if a not in rv.lakepins or rv.lake[q] or L[q] < 100:
                continue
            lv = lake_of(a)
            if lv is None or size[lv] < 4:
                continue
            score = (nodes[a]['area'] >= 3000, size[lv], nodes[a]['area'])
            if best is None or score > best[0]:
                best = (score, q, lv)
        cx, cy = paths[best[1]][-1]
        print('SITE lake seed %s: %.0f %.0f, river %.0f km2, lake %d nodes of 25 m, level %.2f' % (seed, cx, cy, best[0][2] / 1000, best[0][1], best[2]))

    half_window = 500
    x0, y0 = cx - half_window, cy - half_window
    n = int(2 * half_window / STEP) + 1
    base = [ground.lin(x0 + i * STEP, y0 + j * STEP) / 1000 for j in range(n) for i in range(n)]
    lake25 = t1.Fld(folder, 'rivers25.lake')
    levels = ponds(folder)
    pond, deep25 = [None] * (n * n), [False] * (n * n)
    for j in range(n):
        for i in range(n):
            x, y = x0 + i * STEP, y0 + j * STEP
            ci, cj = int((x + 12) // 25), int((y + 12) // 25)
            got = [levels[(ci + u, cj + v)] for u in (-1, 0, 1) for v in (-1, 0, 1) if (ci + u, cj + v) in levels]
            if got:
                pond[j * n + i] = max(got)
            deep25[j * n + i] = lake25.at(int(x / 25 + .5), int(y / 25 + .5)) >= 500

    def close(ax, ay, bx, by):
        return max(ax, bx) > x0 - 100 and min(ax, bx) < x0 + 1100 and max(ay, by) > y0 - 100 and min(ay, by) < y0 + 1100

    today = []
    for p in pieces:
        _, ax, ay, bx, by, half = p
        if close(ax, ay, bx, by):
            a, b = nodes[near_node(ax, ay)], nodes[near_node(bx, by)]
            today.append((ax, ay, bx, by, a['z'] / 1000, b['z'] / 1000, a['z'] / 1000, b['z'] / 1000, half, (a['deep'] + b['deep']) / 2000))

    # the new path with its level (running minimum, a lake restarts it) and the water under the lower bank
    new_eval = t1.evaluate(rv, paths, lambda x, y: ground.lin(x, y))
    new, newlines, counts = [], [], [0, 0, 0]
    counts_moved = [0, 0]
    for q in range(len(rv.runs)):
        if rv.lake[q]:
            continue
        path = paths[q]
        if not any(x0 - 150 < x < x0 + 1150 and y0 - 150 < y < y0 + 1150 for x, y in path):
            continue
        F = new_eval[0][new_eval[2][rv.runs[q][0]]]['F']
        pts = []
        for i, (x, y) in enumerate(path):
            F = min(F, ground.lin(x, y)) if i else F
            pts.append((x, y, F / 1000, nodes[d.nearest(rv, rv.runs[q], x, y)]))
        if smooth:
            pts = [list(p) for p in pts]
            moved = 0
            for _ in range(20):
                for i in range(1, len(pts) - 1):
                    x = (pts[i - 1][0] + 2 * pts[i][0] + pts[i + 1][0]) / 4
                    y = (pts[i - 1][1] + 2 * pts[i][1] + pts[i + 1][1]) / 4
                    if ground.lin(x, y) / 1000 <= pts[i][2] + 1e-6:
                        pts[i][0], pts[i][1] = x, y
                        moved += 1
            counts_moved[0] += moved
            counts_moved[1] += 20 * max(0, len(pts) - 2)
        water = []
        for i, (x, y, z, node) in enumerate(pts):
            a, b = pts[max(0, i - 2)], pts[min(len(pts) - 1, i + 2)]
            dd = math.dist(a[:2], b[:2]) or 1
            ux, uy = (b[0] - a[0]) / dd, (b[1] - a[1]) / dd
            off = max(10.0, node['half'])
            bank = min(ground.lin(x - uy * s * off, y + ux * s * off) for s in (1, -1)) / 1000
            water.append(min(z, bank))
            counts[0] += 1
            counts[1] += bank < z
            counts[2] += bank <= z - node['deep'] / 1000
        for i in range(len(pts) - 1):
            a, b = pts[i], pts[i + 1]
            newlines.append((a[0], a[1], b[0], b[1]))
            if close(a[0], a[1], b[0], b[1]):
                new.append((a[0], a[1], b[0], b[1], a[2], b[2], water[i], water[i + 1], a[3]['half'], a[3]['deep'] / 1000))
    if smooth:
        print('SMOOTH site %s seed %s: node moves taken %d of %d tried' % (site, seed, *counts_moved))
    print('WATER site %s seed %s: new path points %d, lower bank under the level %d, under the bed (dry) %d' % (site, seed, *counts))

    gt, wt = cut(base, pond, n, x0, y0, today, lambda g: deep25[g])
    gn, wn = cut(base, pond, n, x0, y0, new, lambda g: pond[g] is not None and pond[g] > base[g])
    m = 350  # 700 m
    i0 = (n - m) // 2
    mid = sorted(base[(j + i0) * n + i + i0] for j in range(0, m, 5) for i in range(0, m, 5))
    lo, hi = mid[len(mid) // 50], mid[-len(mid) // 50]
    every = 1 if hi - lo < 15 else 2 if hi - lo < 40 else 5
    a, b = above(gt, wt, n, i0, m, lo, hi, every), above(gn, wn, n, i0, m, lo, hi, every)
    c = above(base, pond_water(pond, base), n, i0, m, lo, hi, every)
    for segs, col in ((today, (220, 30, 30)), (new, (255, 225, 0))):
        for s in segs:
            steps = int(math.dist(s[0:2], s[2:4]) * 1.5) + 1
            for k in range(steps + 1):
                px = int((s[0] + (s[2] - s[0]) * k / steps - x0 - i0 * STEP))
                py = int((s[1] + (s[3] - s[1]) * k / steps - y0 - i0 * STEP))
                for uu, vv in ((0, 0), (1, 0), (0, 1), (1, 1)):
                    if 0 <= px + uu < 2 * m and 0 <= py + vv < 2 * m:
                        o = ((py + vv) * 2 * m + px + uu) * 3
                        c[o:o + 3] = bytes(col)
    tag = '%s-seed%s%s' % (site.split(':')[0], seed, '-smooth' if smooth else '')
    W, img = join([a, b, c], 2 * m, 2 * m)
    png(os.path.join(picdir, tag + '-above.png'), W, 2 * m, img)

    # the camera: on a bank. One camera for both: of 48 places round the middle (60 to 140 m off, 8 m over the ground) the one whose
    # two small views show the most water (today + new)
    far = lambda x, y: ground.lin(x, y) / 1000

    def zat(x, y):
        g = int((x - x0) / STEP) + n * int((y - y0) / STEP)
        return max(gt[g], gn[g], wt[g] or -1e9, wn[g] or -1e9)
    mids = [((s[0] + s[2]) / 2, (s[1] + s[3]) / 2) for s in today]
    aim = min(mids, key=lambda p: math.dist(p, (cx, cy)))
    targets = [(x, y, zat(x, y) + .5) for x, y in [p for p in mids if math.dist(p, aim) < 150][::3]
               + [p for p in [((s[0] + s[2]) / 2, (s[1] + s[3]) / 2) for s in new] if math.dist(p, aim) < 150]]

    def seen(c, e, t):  # is the point in the picture's angle and not behind ground
        head = math.atan2(aim[1] - c[1], aim[0] - c[0])
        turn = math.remainder(math.atan2(t[1] - c[1], t[0] - c[0]) - head, 2 * math.pi)
        dist = math.dist(c, t[:2])
        if abs(turn) > math.radians(32) or dist < 25 or not -.75 < (t[2] - e) / dist < .3:
            return False
        for k in range(1, int(dist / 4)):
            u = k * 4 / dist
            if zat(c[0] + (t[0] - c[0]) * u, c[1] + (t[1] - c[1]) * u) > e + (t[2] - e) * u + .3:
                return False
        return True
    best = None
    for r in (70, 110, 150):
        for k in range(24):
            c = (aim[0] + r * math.cos(k * math.pi / 12), aim[1] + r * math.sin(k * math.pi / 12))
            e = zat(*c) + 9
            score = sum(seen(c, e, t) for t in targets)
            if best is None or score > best[0]:
                best = (score, c, e)
    _, cam, eye = best
    at = int((cam[0] - x0) / STEP) + n * int((cam[1] - y0) / STEP)
    print('CAMERA %s seed %s: at %.0f %.0f eye %.1f m (ground %.1f), looking at %.0f %.0f' % (site, seed, cam[0], cam[1], eye, base[at], aim[0], aim[1]))
    a = view(gt, wt, n, x0, y0, far, cam, aim, eye, lo, hi)
    b = view(gn, wn, n, x0, y0, far, cam, aim, eye, lo, hi)
    W, img = join([a, b], 960, 540)
    png(os.path.join(picdir, tag + '-bank.png'), W, 540, img)
    print('PICS %s: %s, %d today pieces, %d new; shade %.1f to %.1f m, contour every %d m; centre %.0f %.0f' % (site, tag, len(today), len(new), lo, hi, every, cx, cy))


def pond_water(pond, base):
    return [p if p is not None and p > z else None for p, z in zip(pond, base)]


if __name__ == '__main__':
    main()
