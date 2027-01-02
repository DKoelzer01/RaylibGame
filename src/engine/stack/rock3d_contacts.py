#!/usr/bin/env python3
# (#2516, plan A3, docs/notes/terrain-a3-rock.md) Before any wear is run: where shale tops stand over the water on the ground an
# export ends with, and the bend factor B, along a stretch of river. Reads a dump of rock3d_dump.py and the stack's stored
# fields (stacksim --out: rivers25.*, course10.water). Nothing here changes ground. Standard library only.
#   rock3d_contacts.py <log> <name> <folder of .fld files> <x0> <y0> <x1> <y1> [all]     the river from (x0, y0) down to (x1, y1), m
import array
import heapq
import math
import os
import struct
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rock3d_dump import load  # noqa: E402

NONE = -2147483648
HARD = {1: 1000, 2: 900, 3: 650, 4: 550, 5: 850, 6: 150}  # the game's rock numbers (the stack's + 1), rock.h
NAME = {1: 'granite', 2: 'basalt', 3: 'sandstone', 4: 'limestone', 5: 'marble', 6: 'shale'}
FLOOD = 10  # x bankfull: chosen, not measured
CLEAR = 1.0  # m: the least clear height the river sites ask for
RISE = FLOOD ** 0.6 - 1  # the flood's height over the water, in depths
MASK = (1 << 64) - 1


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


def hash32(x):
    x = (x + 0x9e3779b97f4a7c15) & MASK
    x = ((x ^ (x >> 30)) * 0xbf58476d1ce4e5b9) & MASK
    x = ((x ^ (x >> 27)) * 0x94d049bb133111eb) & MASK
    return ((x ^ (x >> 31)) & MASK) >> 32


def weak_beds(beds, steps, tall):  # hardness per step and metre: rock.h's weak half of the hard members (350)
    slot_of = []
    table = [[40, 13, 9, 9, 8], [27, 16, 16, 9, 12], [9, 15, 40, 8, 8], [7, 4, 4, 5, 60]]
    for s in range(steps):
        at = s * 3 * 256 // (steps - 1)
        a = min(2, at // 256)
        w = at - a * 256
        row = []
        for c in range(tall // 80):
            th = []
            for k in range(5):
                u = hash32(0x5ED5 + c * 8 + k) >> 22
                th.append(((table[a][k] * (256 - w) + table[a + 1][k] * w) * (461 + ((u * u * u * 2253) >> 30))) >> 8)
            y = run = 0
            for k in range(5):
                run += th[k]
                top = 80 if k == 4 else run * 80 // max(1, sum(th))
                while y < top:
                    row.append(350 if k in (2, 4) and hash32(0xCE3 + c * 8 + k) & 1 else HARD[beds[s * tall + c * 80 + y]])
                    y += 1
        slot_of.append(row)
    return slot_of


class Ground:
    def __init__(self, log, name):
        self.beds, grids = load(log, name)
        self.g = grids[-1]
        self.tall = 640
        self.hard = weak_beds(self.beds, len(self.beds) // self.tall, self.tall)

    def height(self, x, y):  # BakedPreview::heightIn on the last grid, m (inside its 50 m rim heightAt is this)
        g = self.g
        fx, fy = (x - g['x0']) / g['cell'], (y - g['y0']) / g['cell']
        i, j = math.floor(fx), math.floor(fy)

        def cr(a, b, c, d, t):
            return b + 0.5 * t * (c - a + t * (2 * a - 5 * b + 4 * c - d + t * (3 * (b - c) + d - a)))
        rows = []
        for q in range(-1, 3):
            r = min(max(j + q, 0), g['hh'] - 1) * g['w']
            rows.append(cr(*[g['h'][r + min(max(i + p, 0), g['w'] - 1)] for p in range(-1, 3)], fx - i))
        return cr(*rows, fy - j) / 1000

    def node(self, x, y):
        g = self.g
        return round((y - g['y0']) / g['cell']) * g['w'] + round((x - g['x0']) / g['cell'])

    def level(self, x, y):
        v = self.g['water'][self.node(x, y)]
        return None if v == NONE else v / 1000

    def rock(self, x, y, z):  # (number, hardness); faults and the soft edges of provinces left out
        g = self.g
        k = self.node(x, y)
        if g['massive'][k] >= 0:
            return g['massive'][k], HARD[g['massive'][k]]
        m = math.floor((z * 1000 - g['bed'][k]) / 1000) % self.tall
        s = g['seq'][k]
        return self.beds[s * self.tall + m], self.hard[s][m]


class River:
    def __init__(self, folder, a, b):
        self.area, self.down, self.wet = Fld(folder, 'rivers25.area'), Fld(folder, 'rivers25.down'), Fld(folder, 'course10.water')
        self.z = Fld(folder, 'rivers25.height')
        w = self.area.w
        k, end = a[1] // 25 * w + a[0] // 25, b[1] // 25 * w + b[0] // 25
        chain = [k]
        while chain[-1] != end:
            n = self.next(chain[-1])
            if n < 0 or len(chain) > 400:
                sys.exit('rock3d_contacts: the river does not run from one end to the other')
            chain.append(n)
        self.first, self.last = chain[0], chain[-1]
        for _ in range(10):
            u = self.upper(chain[0])
            if u >= 0:
                chain.insert(0, u)
            n = self.next(chain[-1])
            if n >= 0:
                chain.append(n)
        self.chain = chain
        line = [(n % w * 25.0, n // w * 25.0) for n in chain]
        self.marks = [line[chain.index(self.first)], line[chain.index(self.last)]]
        line = self.channel(line)
        for turn in range(4):  # onto the middle of the drawn channel
            line = self.spread(self.smooth(line, 3 if turn < 3 else 1), 10.0)
            if turn < 3:
                line = [self.middle(line, i) for i in range(len(line))]
        self.line = line

    def channel(self, chain):  # the cheapest way through course10's channel nodes (its loops lie up to 35 m off the 25 m chain)
        def wettest(p):
            return min(((round(p[0] / 10) + u, round(p[1] / 10) + v) for u in range(-3, 4) for v in range(-3, 4)), key=lambda n: (self.wet.at(*n) + 300 * math.dist((n[0] * 10, n[1] * 10), p)))
        a, b = wettest(chain[0]), wettest(chain[-1])
        lo = min(p[0] for p in chain) / 10 - 12, min(p[1] for p in chain) / 10 - 12
        hi = max(p[0] for p in chain) / 10 + 12, max(p[1] for p in chain) / 10 + 12
        cost, back, heap = {a: 0.0}, {}, [(0.0, a)]
        while heap:
            c, n = heapq.heappop(heap)
            if n == b:
                break
            if c > cost[n]:
                continue
            for u in (-1, 0, 1):
                for v in (-1, 0, 1):
                    m = n[0] + u, n[1] + v
                    if not (u or v) or not (lo[0] <= m[0] <= hi[0] and lo[1] <= m[1] <= hi[1]):
                        continue
                    wet = self.wet.at(*m)
                    t = c + math.hypot(u, v) * (1 + (8 + wet / 1000 if wet >= 0 else (7000 + max(-7000, wet)) / 7000))
                    if t < cost.get(m, 1e18):
                        cost[m], back[m] = t, n
                        heapq.heappush(heap, (t, m))
        way = [b]
        while way[-1] != a:
            way.append(back[way[-1]])
        return [(x * 10.0, y * 10.0) for x, y in reversed(way)]

    def next(self, k):
        d = self.down.v[k]
        return -1 if d < 0 else k + (d // 3 - 1) * self.area.w + d % 3 - 1

    def upper(self, k):
        w = self.area.w
        c = [k + q * w + p for q in (-1, 0, 1) for p in (-1, 0, 1) if (p or q) and self.next(k + q * w + p) == k]
        return max(c, key=lambda n: self.area.v[n], default=-1)

    @staticmethod
    def smooth(p, times):
        for _ in range(times):
            p = [p[0]] + [((p[i - 1][0] + 2 * p[i][0] + p[i + 1][0]) / 4, (p[i - 1][1] + 2 * p[i][1] + p[i + 1][1]) / 4) for i in range(1, len(p) - 1)] + [p[-1]]
        return p

    @staticmethod
    def spread(p, gap):
        out, left = [p[0]], gap
        for a, b in zip(p, p[1:]):
            d = math.dist(a, b)
            at = left
            while at <= d and d:
                out.append((a[0] + (b[0] - a[0]) * at / d, a[1] + (b[1] - a[1]) * at / d))
                at += gap
            left = at - d
        return out

    @staticmethod
    def along(p, i):
        a, b = p[max(0, i - 1)], p[min(len(p) - 1, i + 1)]
        d = math.dist(a, b) or 1
        return (b[0] - a[0]) / d, (b[1] - a[1]) / d

    def middle(self, p, i):  # halfway between the channel's two edges across the line
        ux, uy = self.along(p, i)
        x, y = p[i]
        s = [q for q in range(-15, 16) if self.wet.lin(x - uy * q, y + ux * q) < 0]
        if not s:
            return p[i]
        near = min(s, key=abs)
        lo = hi = near
        while lo - 1 in s:
            lo -= 1
        while hi + 1 in s:
            hi += 1
        return x - uy * (lo + hi) / 2, y + ux * (lo + hi) / 2

    def shape(self, x, y):  # RiverShape at the chain node beside: area km2, fall permille, half width m, depth m
        w = self.area.w
        n = min(range(len(self.chain)), key=lambda q: math.dist((self.chain[q] % w * 25, self.chain[q] // w * 25), (x, y)))
        a, b = max(0, n - 4), min(len(self.chain) - 1, n + 4)
        run = sum(math.dist((self.chain[q] % w, self.chain[q] // w), (self.chain[q + 1] % w, self.chain[q + 1] // w)) * 25 for q in range(a, b))
        fall = min(50000, max(300, (self.z.v[self.chain[a]] - self.z.v[self.chain[b]]) * 1000 / max(1, run)))
        area = self.area.v[self.chain[n]]
        asks = area ** .375 * fall ** -.1875 * 125 / (45000 ** .375 * 6000 ** -.1875)
        half = max(70.0, asks)
        return area / 1000, fall / 1000, half / 10, max(300.0, asks * 1060 * min(4.0, max(1 / 64, asks / half)) ** .6 / 100) / 1000

    def rates(self):  # MovingRiver::sideways' sum over the bends upstream, WITHOUT its noise; > 0: against the bank right of the flow
        p = self.line
        out = [0.0] * len(p)
        total = norm = 0.0
        for i in range(1, len(p) - 1):
            ax, ay, bx, by = p[i][0] - p[i - 1][0], p[i][1] - p[i - 1][1], p[i + 1][0] - p[i][0], p[i + 1][1] - p[i][1]
            la, lb = math.hypot(ax, ay), math.hypot(bx, by)
            _, _, half, depth = self.shape(*p[i])
            bend = (ax * by - ay * bx) / la / lb * 2 * half * 2 / (la + lb)
            keep = math.exp(-2 * 0.015 * la / depth)
            total, norm = bend + total * keep, 1 + norm * keep
            out[i] = -bend + 2.5 * total / norm
        return out


def contact(gr, x, y, water, top):  # lowest hard bed (2 m of it) on 1.5 m of soft rock, from the water up; m over the water
    for t in range(1, int(top * 10) + 1):
        z = water + t / 10
        if gr.rock(x, y, z)[1] >= 500 and gr.rock(x, y, z + 1.9)[1] >= 500 and gr.rock(x, y, z - .1)[1] <= 350 and gr.rock(x, y, max(water, z - 1.5))[1] <= 350:
            return t / 10, NAME[gr.rock(x, y, z)[0]], NAME[gr.rock(x, y, z - .1)[0]]
    return None


def bank(gr, x, y, ux, uy, water):  # outward: the water's edge, then the first place within 60 m whose shale top crops out
    edge = None
    for q in range(0, 121):
        px, py = x + ux * q / 2, y + uy * q / 2
        z = gr.height(px, py)
        if edge is None:
            if z <= water:
                continue
            edge = q / 2
        c = contact(gr, px, py, water, 12)
        if c and z >= water + c[0]:
            return edge, q / 2, c, [round(gr.height(x + ux * (edge + d), y + uy * (edge + d)) - water, 1) for d in (2, 5, 10, 20, 40)]
    return edge, None, contact(gr, x + ux * ((edge or 0) + 5), y + uy * ((edge or 0) + 5), water, 12), \
        [round(gr.height(x + ux * ((edge or 0) + d), y + uy * ((edge or 0) + d)) - water, 1) for d in (2, 5, 10, 20, 40)]


def main():
    log, name, folder = sys.argv[1:4]
    a, b = (int(sys.argv[4]), int(sys.argv[5])), (int(sys.argv[6]), int(sys.argv[7]))
    gr, rv = Ground(log, name), River(folder, a, b)
    rate = rv.rates()
    near = [min(range(len(rv.line)), key=lambda i: math.dist(rv.line[i], m)) for m in rv.marks]
    hits = {'L': [], 'R': []}
    print('%s: flood = %d x bankfull, chosen, not measured; heights over the water the file has, m' % (name, FLOOD))
    for i in range(near[0], near[1] + 1):
        x, y = rv.line[i]
        ux, uy = rv.along(rv.line, i)
        area, fall, half, depth = rv.shape(x, y)
        level = max((v for v in (gr.level(x - uy * q, y + ux * q) for q in range(-6, 7)) if v is not None), default=None)
        if level is None:
            print('%6.0f %6.0f no water in the file' % (x, y))
            continue
        flood = depth * RISE
        text = '%6.0f %6.0f area %4.1f fall %4.1f half %4.1f water %.2f bed %.2f depth %.2f flood +%.2f rate %+.2f' % (x, y, area, fall, half, level, gr.height(x, y), depth, flood, rate[i])
        for side, s in (('L', 1), ('R', -1)):
            factor = min(2.0, max(.25, 1 + (rate[i] if side == 'R' else -rate[i])))
            edge, at, c, prof = bank(gr, x, y, -uy * s, ux * s, level)
            ok = at is not None and CLEAR <= c[0] <= flood
            hits[side].append(ok)
            text += ' | %s B %.2f edge %s top %s at %s %s %s' % (side, factor, edge, c and '+%.1f %s on %s' % c, at, 'HIT' if ok else '-', prof)
        print(text)
    n = len(hits['L'])
    print('%s: %d places 10 m apart; shale top from %.0f m over the water to the flood: left %d, right %d, both %d' % (name, n, CLEAR, sum(hits['L']), sum(hits['R']), sum(p and q for p, q in zip(hits['L'], hits['R']))))


if __name__ == '__main__':
    main()
