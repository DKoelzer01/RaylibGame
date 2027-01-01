#!/usr/bin/env python3
# (#2516, plan A3, docs/notes/terrain-a3-rock.md) The page's wear rule on ONE cross-section, before a set is run in 3D: attack, wear,
# support and fall of rock3d_bricks.h with the river's direction left out (every section is taken as going on for ever), read with the
# overhang measure of rock3d_look.h. Fallen rock is all carried off. Standard library only.
#   rock3d_slice.py <log> <name> <folder of .fld files> <x0> <y0> <x1> <y1> <river metre> <left|right> [picture]
# prints set 1 (the same power at every height), set 2 (power x g, 7/4 at the water to 1/4 at flood level) and, for
# comparison only, the cap at every height (not a set). That is no strict bound on the depth: the roof's own edge wears more too.
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rock3d_contacts import RISE, Ground, River  # noqa: E402

CELL, HALF = 500, 90  # mm; cells on either side of the middle line


def shade(n, cell=CELL):  # halved every 2 m; at 0.5 m the page's 1024, 861, 724, 609
    per = 2000 // cell
    return round(1024 * 2 ** (-(n % per) / per)) >> min(n // per, 12)


def quant(mm):  # rock3d_bricks.h Quant, 1/16 m
    return min(7, (mm * 2 + 124) // 125) if mm > 0 else max(-8, -((-mm * 2) // 125))


class Slice:
    def __init__(self, gr, rv, metre, right, wide=HALF, over=12000, cell=CELL, shift=(0, 0)):  # wide: half metres outwards; over: mm above flood level; cell mm, the grid moved by `shift` mm out and up: for the check of the steps only
        first = min(range(len(rv.line)), key=lambda i: math.dist(rv.line[i], rv.marks[0]))
        i, t = first + metre // 10, metre % 10 / 10
        rates = rv.rates()

        def at(k):  # what the 3D run knows every 10 m; between them a straight line
            x, y = rv.line[k]
            ux, uy = rv.along(rv.line, k)
            area, fall, half, depth = rv.shape(x, y)
            level = max(v for v in (gr.level(x - uy * q, y + ux * q) for q in range(-6, 7)) if v is not None)
            return x, y, ux, uy, area, fall, half, depth, level, rates[k]
        x, y, ux, uy, area, fall, half, depth, level, rate = (a + (b - a) * t for a, b in zip(at(i), at(i + 1)))
        s = 1 if right else -1
        self.cell, self.per, self.mid, self.shift = cell, 1000 / cell, 5000 // cell, shift  # mid: the middle line's column
        self.level, self.flood = int(level * 1000), int((level + depth * RISE) * 1000)
        self.power = int(6.5 * 10 * area * fall / (2 * half) * min(2, max(.25, 1 + s * rate)))  # K P B, mm a round, before the cap
        self.high, self.water, col = [], [], []
        for q in range(-self.mid, wide * 500 // cell):
            m = (q * cell + shift[0]) / 1000
            px, py = x + uy * s * m, y - ux * s * m
            self.high.append(math.floor(gr.height(px, py) * 1000))
            own = gr.level(px, py)
            self.water.append(max(self.level, -10**9 if own is None else int(own * 1000)))
            col.append((px, py))
        self.n, self.at = len(self.high), col
        self.z0 = min(self.high) // cell - 2000 // cell
        self.nz = (self.flood + over) // cell - self.z0
        self.code = [[gr.rock(px, py, self.mm(z) / 1000) for px, py in col] for z in range(self.nz)]
        self.hard = [[c[1] for c in row] for row in self.code]

    def mm(self, z):  # height of a row's points
        return (self.z0 + z) * self.cell + self.shift[1]

    def row(self, v):  # the first row over a height
        return (v - self.shift[1]) // self.cell + 1 - self.z0

    def attack(self, c, z, weighted):
        v = self.mm(z)
        if (c - self.mid) * self.cell > 40000 or not self.water[c] < v <= self.flood:
            return 0
        if weighted == 2:
            return 1000
        g = 1792 - 1536 * (v - self.level) // (self.flood - self.level) if weighted else 1024
        return min(1000, self.power * g // 1024)

    def run(self, weighted, rounds=8):
        start = [[self.high[c] > self.mm(z) for c in range(self.n)] for z in range(self.nz)]
        rock = [row[:] for row in start]
        lost = [[0] * self.n for _ in range(self.nz)]
        deep = self.depths(start)
        self.fell = 0
        for _ in range(rounds):
            self.wear(rock, rock, lost, deep, lambda c, z: self.attack(c, z, weighted))
            self.drop(rock, lost)
        return self.stored(start, rock, lost)

    def depths(self, start):  # steps through side faces to the starting air
        deep = []
        for row in start:
            d = [99 if v else 0 for v in row]
            for c in range(1, self.n):
                d[c] = min(d[c], d[c - 1] + 1)
            for c in range(self.n - 2, -1, -1):
                d[c] = min(d[c], d[c + 1] + 1)
            deep.append(d)
        return deep

    def wear(self, rock, full, lost, deep, attack):  # one round; `full`: cells that are not open air (rock, and scree where there is any)
        n, worn = self.n, []
        for z in range(self.nz):
            offers = {}
            for c in range(1, n - 1):
                a = 0 if full[z][c] else attack(c, z)
                for d in (1, -1):
                    if a and rock[z][c + d]:
                        offers[c + d] = max(offers.get(c + d, (0, 0)), (a, d))
            done, gone = set(), []
            while offers:
                self.tally(z, len(offers))
                after = {}
                for c, (a, d) in offers.items():
                    if c in done:
                        continue
                    done.add(c)
                    wf = (1100 - self.hard[z][c]) ** 3 * 1024 // 857375000 * shade(max(0, deep[z][c] - 1), self.cell)
                    need = self.cell - lost[z][c]
                    if a * wf >> 20 < need:
                        lost[z][c] += a * wf >> 20
                        continue
                    gone.append(c)
                    left = a - ((need << 20) + wf - 1) // wf
                    if left > 0 and 0 < c + d < n - 1 and rock[z][c + d]:
                        after[c + d] = max(after.get(c + d, (0, 0)), (left, d))
                offers = after
            for c in gone:
                rock[z][c], lost[z][c] = False, 0
            worn += [(z, c) for c in gone]
        return worn

    def tally(self, z, sides):  # for rock3d_ribs.py's counts
        pass

    def span(self, rock, z, c):
        h, t = self.hard[z][c], 1
        for d in (1, -1):
            q = z + d
            while 0 <= q < self.nz and rock[q][c] and self.code[q][c] == self.code[z][c] and t * self.cell < 4000:
                t += 1
                q += d
        return math.isqrt(7 * h * h * t * self.cell * 1000 // 422500)

    def drop(self, rock, lost):
        n, no = self.n, 10**9
        ground = [next((z for z in range(self.nz) if not rock[z][c]), self.nz) for c in range(n)]
        under = [no] * n
        for z in range(1, self.nz):
            over = [c for c in range(n) if rock[z][c] and ground[c] <= z]
            dist = [no] * n
            most = {c: self.span(rock, z, c) for c in over}
            more = True
            while more:
                more = False
                for c in over:
                    d = 0 if c in (0, n - 1) else under[c]
                    rests = d < no
                    for e in (c - 1, c + 1):
                        if 0 <= e < n:
                            d = min(d, (0 if rock[z][e] and ground[e] > z else dist[e]) + self.cell)
                    if d < dist[c] and (rests or d <= most[c]):
                        dist[c], more = d, True
            for c in over:
                if dist[c] >= no:
                    rock[z][c], lost[z][c] = False, 0
                    self.fell += 1
            under = dist

    def stored(self, start, rock, lost, scree=None):  # the bricks' distances (rock3d_bricks.h store), the section going on for ever
        n, nz = self.n, self.nz
        CELL = self.cell
        d = [[(CELL - lost[z][c] if rock[z][c] else scree[z][c] if scree else 0) - (CELL if start[z][c] else 0) for c in range(n)] for z in range(nz)]
        out = []
        for z in range(nz):
            row = []
            for c in range(n):
                m = sum(4 * d[z + w][c + u] * (2 - abs(u)) * (2 - abs(w)) for w in (-1, 0, 1) for u in (-1, 0, 1) if 0 <= z + w < nz and 0 <= c + u < n)
                row.append(quant(max(-CELL, min(CELL, self.high[c] - self.mm(z))) + m // 32))
            out.append(row)
        return out


def measure(sl, f, clear, cut=False):  # rock3d_look.h overhangs: deepest (depth, clear height at its lip, roof over the water)
    gaps = {}
    for c in range(1, sl.n - 1):
        air, floor = False, 0
        for z in range(1, sl.nz):
            a, b = f[z - 1][c], f[z][c]
            if b <= 0 < a:
                air, floor = True, (sl.mm(z - 1) + sl.cell * a / (a - b)) / 1000
            elif b > 0 >= a and air:
                air = False
                hi, lo = (sl.mm(z - 1) + sl.cell * a / (a - b)) / 1000, max(floor, sl.level / 1000)
                if hi - lo >= clear if cut else hi > lo:
                    gaps[c] = gaps.get(c, []) + [(lo, hi, z - 1)]
    best = (0, 0, 0)
    flat = [(c, *g) for c in gaps for g in gaps[c]]
    lips = {g for g in flat for e in (-1, 1) if all(f[z][g[0] + e] <= 0 for z in range(g[3], sl.nz))}
    seen = set()
    for g in flat:
        if g in seen:
            continue
        part = [g]
        seen.add(g)
        for a in part:
            for b in flat:
                if b not in seen and abs(a[0] - b[0]) == 1 and min(a[2], b[2]) - max(a[1], b[1]) > .25:
                    seen.add(b)
                    part.append(b)
        own = [b for b in part if b in lips]
        for a in part if own else []:
            lip = min(own, key=lambda b: (abs(b[0] - a[0]), b[1] - b[2]))
            if lip[2] - lip[1] >= clear:
                best = max(best, ((abs(lip[0] - a[0]) + 1) / sl.per, lip[2] - lip[1], a[2] - sl.level / 1000))
    return best


def faces(sl, f):  # the first rock on the way out, per height from water to flood
    out = []
    for z in range(sl.row(sl.level), sl.row(sl.flood)):
        was = next((c for c in range(sl.mid, sl.n) if sl.high[c] > sl.mm(z)), None)
        now = next((c for c in range(sl.mid, sl.n) if f[z][c] > 0), None)
        if was is not None and now is not None:
            out.append(((sl.mm(z) - sl.level) / 1000, (was - sl.mid) / sl.per, (now - sl.mid) / sl.per, sl.hard[z][was]))
    return out


def main():
    log, name, folder = sys.argv[1:4]
    a, b = (int(sys.argv[4]), int(sys.argv[5])), (int(sys.argv[6]), int(sys.argv[7]))
    sl = Slice(Ground(log, name), River(folder, a, b), int(sys.argv[8]), sys.argv[9] == 'right')
    print('%s metre %s %s bank: water %.2f, flood +%.2f m, K P B %d mm a round before the cap' % (name, sys.argv[8], sys.argv[9], sl.level / 1000, (sl.flood - sl.level) / 1000, sl.power))
    for weighted in (0, 1, 2):
        f = sl.run(weighted)
        d, c = measure(sl, f, 1), measure(sl, f, 1, True)
        low = measure(sl, f, .5)
        print(' %s: deepest roof %.1f m (clear %.1f m at the lip, roof %.1f m over the water); first measure %.1f m; with 0.5 m clear %.1f m; cells fallen %d' % (('set 1', 'set 2', 'comparison, cap at every height')[weighted], *d, c[0], low[0], sl.fell))
        print('  height over water: went back (hardness of the first face):', ' '.join('%.1f: %.1f (%d)' % (h, q - p, r) for h, p, q, r in faces(sl, f)))
        if len(sys.argv) > 10:
            for z in range(sl.flood // CELL + 6 - sl.z0, sl.level // CELL - 2 - sl.z0, -1):
                print('  ' + ''.join(('s' if sl.hard[z][c] <= 150 else 'w' if sl.hard[z][c] < 500 else 'S') if f[z][c] > 0 else '.' if sl.high[c] > (sl.z0 + z) * CELL else '~' if (sl.z0 + z) * CELL <= sl.level else ' ' for c in range(10, sl.n)))


if __name__ == '__main__':
    main()
