#!/usr/bin/env python3
# (#6809 item 1, print only) which 25 m lakes the 10 m ground holds. A lake: 25 m nodes over 0.5 m deep, joined by sides, one level (the
# median), as export.h SampleGrid makes it. The 10 m ground: weather5.height at every 10 m. Its fill: the lowest highest point of a way
# (8 sides) from a node to the sea or the world's edge. Held water at a node: min(lake level, fill) - ground. A lake is held when that is
# over HELD somewhere on the 10 m nodes nearest to its 25 m nodes. Standard library only.
#   rock3d_held.py <folder of .fld files> <name> [<export .rgbp of the same world>]
import array
import heapq
import os
import struct
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rock3d_contacts import Fld, NONE  # noqa: E402

HELD = 500  # mm: as deep as a 25 m node must be to count as lake


class Held:
    def __init__(self, folder):
        high, lake = Fld(folder, 'rivers25.height'), Fld(folder, 'rivers25.lake')
        ground = Fld(folder, 'weather5.height')
        W, H = lake.w, lake.h
        n = self.n = (W - 1) * 25 // 10 + 1
        print('HELD grid: 25 m %d x %d, 10 m %d, weather5 cell %d' % (W, H, n, ground.cell), file=sys.stderr)
        if ground.cell in (5, 10) and not ground.i0 and not ground.j0:
            s = 10 // ground.cell
            g = array.array('i', (ground.at(i * s, j * s) for j in range(n) for i in range(n)))
        else:
            g = array.array('i', (int(ground.lin(i * 10, j * 10)) for j in range(n) for i in range(n)))
        self.g = g
        # fill
        fill = array.array('i', [NONE]) * (n * n)
        heap = []
        for j in range(n):
            for i in range(n):
                k = j * n + i
                if i in (0, n - 1) or j in (0, n - 1) or g[k] <= 0:
                    fill[k] = max(g[k], 0) if g[k] <= 0 else g[k]
                    heap.append((fill[k], k))
        heapq.heapify(heap)
        around = (-n - 1, -n, -n + 1, -1, 1, n - 1, n, n + 1)
        push, pop = heapq.heappush, heapq.heappop
        while heap:
            top, k = pop(heap)
            i = k % n
            for d in around:
                m = k + d
                if 0 <= m < n * n and abs(m % n - i) <= 1 and fill[m] == NONE:
                    fill[m] = v = g[m] if g[m] > top else top
                    push(heap, (v, m))
        self.fill = fill
        # lakes
        self.id = {}  # 25 m node -> lake
        self.lakes = []
        for k in range(W * H):
            a = (k % W, k // W)
            if lake.v[k] <= 500 or a in self.id:
                continue
            g_ = len(self.lakes)
            q, self.id[a] = [a], g_
            for i, j in q:
                for b in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1)):
                    if 0 <= b[0] < W and 0 <= b[1] < H and b not in self.id and lake.v[b[1] * W + b[0]] > 500:
                        self.id[b] = g_
                        q.append(b)
            level = sorted(high.v[j * W + i] + lake.v[j * W + i] for i, j in q)[len(q) // 2]
            deep = [lake.v[j * W + i] for i, j in q]
            self.lakes.append({'nodes': q, 'level': level, 'deep': max(deep) / 1000, 'mean': sum(deep) / len(deep) / 1000,
                               'x': sum(i for i, _ in q) / len(q) * 25, 'y': sum(j for _, j in q) / len(q) * 25})
        for L in self.lakes:
            held = below = wet = 0
            sill = None
            cells = 0
            for i, j in L['nodes']:
                x, y = i * 25, j * 25
                for a in range(max(0, (x - 12 + 9) // 10), min(n - 1, (x + 12) // 10) + 1):
                    for b in range(max(0, (y - 12 + 9) // 10), min(n - 1, (y + 12) // 10) + 1):
                        k = b * n + a
                        cells += 1
                        d = min(L['level'], fill[k]) - g[k]
                        below += g[k] < L['level']
                        wet += d > 0
                        if d > held:
                            held, sill = d, fill[k]
            L['held'], L['sill'], L['below'], L['wet'] = held, sill, below / max(1, cells), wet / max(1, cells)

    def holds(self, lake):
        return self.lakes[lake]['held'] > HELD

    def at(self, x, y):  # the fill at the nearest 10 m node
        n = self.n
        return self.fill[min(max(int(y / 10 + .5), 0), n - 1) * n + min(max(int(x / 10 + .5), 0), n - 1)]


def grid25(path):  # the world grid of a preview file (bakedpreview_format.h, version 2): (w, h, ground, water)
    head = struct.Struct('<IIQ9i4x')
    with open(path, 'rb') as f:
        _, version, _, _, _, steps, tall, grids = head.unpack(f.read(head.size))[:8]
        f.read(steps * tall)
        x0, y0, cell, w, h = struct.unpack('<5i', f.read(20))
        assert version == 2 and cell == 25 and not x0 and not y0
        out = []
        for _ in range(2):
            a = array.array('i')
            a.frombytes(f.read(w * h * 4))
            out.append(a)
    return w, h, out[0], out[1]


def sizes(name, what, lakes):
    def q(v, s):
        v = sorted(v)
        return v[int((len(v) - 1) * s)] if v else 0
    area = [len(L['nodes']) * 625 / 1e4 for L in lakes]
    print('HELD %s %s: %d lakes, %.1f ha; area ha median %.3f, 90 %% %.2f, max %.2f; deepest node m median %.2f, 90 %% %.2f, max %.2f; lakes of 1 node %d, up to 10 nodes %d, over 1 ha %d, over 10 ha %d' % (
        name, what, len(lakes), sum(area), q(area, .5), q(area, .9), q(area, 1), q([L['deep'] for L in lakes], .5), q([L['deep'] for L in lakes], .9), q([L['deep'] for L in lakes], 1),
        sum(len(L['nodes']) == 1 for L in lakes), sum(len(L['nodes']) <= 10 for L in lakes), sum(a > 1 for a in area), sum(a > 10 for a in area)))


def main():
    folder, name = sys.argv[1:3]
    h = Held(folder)
    lakes = h.lakes
    unheld = [L for L in lakes if L['held'] <= HELD]
    sizes(name, 'all', lakes)
    sizes(name, 'NOT held', unheld)
    sizes(name, 'NOT held, 10 m ground nowhere under the level', [L for L in unheld if not L['below']])
    sizes(name, 'NOT held, ground under the level but it drains', [L for L in unheld if L['below']])
    held = [L for L in lakes if L['held'] > HELD]
    sizes(name, 'held', held)
    sizes(name, 'held, sill over 0.5 m under the 25 m level', [L for L in held if L['level'] - L['sill'] > 500])
    sizes(name, 'held on under a tenth of the area', [L for L in held if L['wet'] < .1])
    for t in (0, 100, 1000):
        print('HELD %s threshold %.1f m: %d not held' % (name, t / 1000, sum(L['held'] <= t for L in lakes)))
    if len(sys.argv) < 4:
        return
    w, hh, z, water = grid25(sys.argv[3])
    for L in lakes:
        L['drawn'], L['dmax'] = 0, 0
    for j in range(hh):
        for i in range(w):
            k = j * w + i
            if water[k] == NONE or water[k] <= z[k] or z[k] <= 0:
                continue
            near = [h.id[(i + u, j + v)] for u in (-1, 0, 1) for v in (-1, 0, 1) if (i + u, j + v) in h.id]
            if not near:
                continue
            L = lakes[max(near, key=lambda n: lakes[n]['level'])]
            if water[k] == L['level']:
                L['drawn'] += 1
                L['dmax'] = max(L['dmax'], (water[k] - z[k]) / 1000)
    drawn = [L for L in unheld if L['drawn']]
    sizes(name, 'NOT held and drawn in the export (25 m size)', drawn)
    print('HELD %s drawn: %d of %d not-held lakes, %.1f ha of water at 25 m nodes, deepest %.2f m; held lakes drawn %.1f ha' % (
        name, len(drawn), len(unheld), sum(L['drawn'] for L in drawn) * 625 / 1e4, max((L['dmax'] for L in drawn), default=0), sum(L['drawn'] for L in held) * 625 / 1e4))
    for L in sorted(drawn, key=lambda L: -L['drawn'])[:6]:
        print('HELD %s PLACE %.0f %.0f: %.2f ha drawn (lake %.2f ha), level %.2f, deepest drawn %.2f m, 10 m ground under the level on %.0f %% of it, most held %.2f m' % (
            name, L['x'], L['y'], L['drawn'] * 625 / 1e4, len(L['nodes']) * 625 / 1e4, L['level'] / 1000, L['dmax'], 100 * L['below'], L['held'] / 1000))


if __name__ == '__main__':
    main()
