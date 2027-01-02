#!/usr/bin/env python3
"""#6809 (19016). PROBE, NEVER MERGED. ADDED AFTER THE RUN, print only; path, method and lines unchanged. Reads built.pkl.

DEPTH  water over the natural ground at the path (level - ground), every 10 m, lakes and sea left out.
SPLIT  the hillside points: low ground only within the banks (max(10 m, half): water stands deep there) or also beyond them.
LAKES  every 25 m lake of 40 nodes and more with river nodes flowing in and out.
Usage: path6809f_post.py <folder> <dump> <seed> <built path6809f> <out folder>
"""
import math
import os
import pickle
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import path6809 as t1
import path6809f as f

folder, dump, seed, _, outdir = sys.argv[1:6]
seed = int(seed)
sys.stdout.reconfigure(line_buffering=True)
w = f.setup(folder, dump)
rv, nodes, lin = w['rv'], w['nodes'], w['ground'].lin
with open(os.path.join(outdir, 'built.pkl'), 'rb') as h:
    built = pickle.load(h)
depth, split, total = [[0] * 5, [0] * 5], [[0, 0], [0, 0]], [0, 0]
for q in rv.order:
    if rv.lake[q]:
        continue
    pts, lv = built[q]
    for i in range(0, len(pts) - 1, 2):
        F, k, L, _ = lv[i]
        x, y = pts[i]
        if L is not None or k in rv.held or lin(x, y) <= 0:
            continue
        node = nodes[k]
        big = node['area'] >= 10000
        total[big] += 1
        over = F - lin(x, y)
        depth[big][0 if over <= 0 else 1 if over <= 500 else 2 if over <= 2000 else 3 if over <= 5000 else 4] += 1
        ux, uy = f.across(pts, i)
        if f.hill(w, x, y, ux, uy, F) is None:
            continue
        off = max(10.0, node['half'])
        beyond = any(f.in_lake(w, x + ux * s * m, y + uy * s * m) is None and lin(x + ux * s * m, y + uy * s * m) < F - 2000
                     for s in (1, -1) for m in range(5, 51, 5) if m > off)
        split[big][beyond] += 1
for big, name in enumerate(('small', 'large')):
    print('DEPTH seed %d %s: points %d, level over the ground: none %d, to 0.5 m %d, 0.5-2 m %d, 2-5 m %d, over 5 m %d' % (seed, name, total[big], *depth[big]))
    print('SPLIT seed %d %s: hillside with low ground within the banks only %d, also beyond them %d' % (seed, name, *split[big]))

lake = t1.Fld(folder, 'rivers25.lake')
seen, out = set(), []
for c in range(lake.w * lake.h):
    a = (c % lake.w, c // lake.w)
    if lake.v[c] <= 500 or a in seen:
        continue
    comp = [a]
    seen.add(a)
    for i, j in comp:
        for b in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1), (i - 1, j - 1), (i + 1, j + 1), (i - 1, j + 1), (i + 1, j - 1)):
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
    wet = sum(f.in_lake(w, p[0] * 25, p[1] * 25) is not None for p in comp) / len(comp)
    held = sum(k in rv.held for k in cs if k in nodes) / max(1, sum(k in nodes for k in cs))
    out.append((bool(ins and outs), wet > .5, min(wx, wy), len(comp), wet, held, wx, wy, (max(xs) + min(xs)) * 12.5, (max(ys) + min(ys)) * 12.5,
                max((nodes[k]['area'] for k in ins), default=0) / 1000, len(ins), len(outs)))
print('LAKES seed %d: %d lakes of 40 nodes and more, %d with river in and out' % (seed, len(out), sum(o[0] for o in out)))
for inout, _, _, count, wet, held, wx, wy, cx, cy, area, ni, no in sorted(out, reverse=True)[:8]:
    print('LAKE seed %d: %.0f %.0f, %d x %d m, %d nodes of 25 m, in %d out %d, inflow %.1f km2, 10 m water %.0f %%, river nodes held %.0f %%' % (seed, cx, cy, wx, wy, count, ni, no, area, 100 * wet, 100 * held))
