#!/usr/bin/env python3
"""#6809 (19016). PROBE, NEVER MERGED. Print only: the widest standing water of a cached world, by the 25 m lake and by the 10 m fill,
with the river nodes flowing in and out (for the lake picture). Usage: path6809f_lakes.py <folder> <dump> <seed>
"""
import array
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import path6809 as t1
from path6809c import flood

folder, dump, seed = sys.argv[1], sys.argv[2], int(sys.argv[3])
nodes = t1.load_dump(dump)[0]
ground, lake = t1.Fld(folder, 'slopes10.height'), t1.Fld(folder, 'rivers25.lake')
n = ground.w
fill = flood(ground.v, n)


def survey(name, w, h, cell, wet, least):
    seen, out = set(), []
    for c in range(w * h):
        a = (c % w, c // w)
        if a in seen or not wet(*a):
            continue
        comp = [a]
        seen.add(a)
        for i, j in comp:
            for u in (-1, 0, 1):
                for v in (-1, 0, 1):
                    b = (i + u, j + v)
                    if 0 <= b[0] < w and 0 <= b[1] < h and b not in seen and wet(*b):
                        seen.add(b)
                        comp.append(b)
        if len(comp) * cell * cell < least:
            continue
        xs, ys = [p[0] * cell for p in comp], [p[1] * cell for p in comp]
        cs = {(x // 25, y // 25) for x, y in zip(xs, ys)}
        ins = [k for k in nodes if k not in cs and nodes[k]['next'] in cs]
        outs = [k for k in cs if k in nodes and nodes[k]['next'] in nodes and nodes[k]['next'] not in cs]
        out.append((min(max(xs) - min(xs), max(ys) - min(ys)), len(comp) * cell * cell, max(xs) - min(xs), max(ys) - min(ys), (max(xs) + min(xs)) // 2, (max(ys) + min(ys)) // 2,
                    len(ins), len(outs), max((nodes[k]['area'] for k in ins), default=0) / 1000))
    print('SURVEY seed %d %s: %d bodies over %d m2' % (seed, name, len(out), least))
    for wide, area, wx, wy, cx, cy, ni, no, km2 in sorted(out, reverse=True)[:5]:
        print('BODY seed %d %s: at %d %d, %d x %d m, %d m2, river in %d out %d, inflow %.1f km2' % (seed, name, cx, cy, wx, wy, area, ni, no, km2))


survey('25 m lake over 0.5 m', lake.w, lake.h, 25, lambda i, j: lake.v[j * lake.w + i] > 500, 5000)
survey('10 m fill over 0.5 m', n, n, 10, lambda i, j: ground.v[j * n + i] > 0 and fill[j * n + i] - ground.v[j * n + i] > 500, 20000)
