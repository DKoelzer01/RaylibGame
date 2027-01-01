#!/usr/bin/env python3
# (#6802, docs/notes/terrain-6802-overhangs.md section g) Seepage under a hard bed on ONE cross-section per site, 2D only, away from water: the soft
# bed's wet face goes back, the roof breaks by the local support rule, broken rock becomes scree. On rock3d_wall.py's section code. Standard library only.
#   rock3d_seep.py <log of rock3d_dump.py pack> <name> <x> <y> <m to the nearest water, from the count> <picture, or ->
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rock3d_contacts import Ground  # noqa: E402
from rock3d_slice import CELL, measure  # noqa: E402
from rock3d_wall import Wall, panel, save  # noqa: E402

# Fixed before the first sum; reasons in section g
SEEP, ROUNDS = 1125, 8  # mm a round on shale at whole strength, the same at every depth: 9 m in 8 rounds
THICK = (3000, 5000, 6000, 8000)  # mm of soft bed: 0, whole, whole, 0
DIP = (10, 20)  # permille out of the hill: 0, whole
SLOPE = (1000, 1200)  # permille, the steepest 10 m with the contact in it: 0, whole
WATER = (50, 100)  # m to a river, lake or the sea: 0, whole
LINE, CLEAR = 5.0, 3.0  # m: depth of the roof, clear height at its lip
DOWN, UP = 80000, 50000  # mm of section down and up the hill from the site


def ramp(v, none, whole):  # of 1024
    return max(0, min(1024, int((v - none) * 1024 / (whole - none))))


class Seep(Wall):  # column 0 is the lowest, the hill rises with the column
    def __init__(self, gr, x, y, water, cell=CELL):
        self.cell, self.per, self.shift, self.part, self.bit, self.bare = cell, 1000 / cell, (0, 0), 1, cell, False
        self.run = 2000 // cell  # scree looks 2 m ahead, as in the wall step
        a, b = gr.height(x + 5, y) - gr.height(x - 5, y), gr.height(x, y + 5) - gr.height(x, y - 5)
        d = math.hypot(a, b)
        a, b = a / d, b / d
        # one hillside only, from the valley's floor to the crest (corrected after the first run: the far side of the valley had been worn and read as well)
        line = [gr.height(x + a * m / 2, y + b * m / 2) for m in range(-DOWN // 500, UP // 500)]
        here = DOWN // 500
        low = min(range(here), key=lambda k: (line[k], -k))
        up = max(range(here, len(line)), key=lambda k: (line[k], -k))
        self.zero, self.n = (here - low) * 500 // cell, (up - low) * 500 // cell
        self.at = [(x + a * (c - self.zero) * cell / 1000, y + b * (c - self.zero) * cell / 1000) for c in range(self.n)]
        self.high = [math.floor(gr.height(*p) * 1000) for p in self.at]
        self.bed = [gr.g['bed'][gr.node(*p)] for p in self.at]
        self.mid, self.end = 1, self.n - 8
        self.level, self.flood = min(self.high), -10**9
        self.z0 = self.level // cell - 2000 // cell
        self.nz = (max(self.high) + 4000) // cell - self.z0
        self.code = [[gr.rock(*p, self.mm(z) / 1000) for p in self.at] for z in range(self.nz)]
        self.hard = [[c[1] for c in row] for row in self.code]
        self.start = [[self.high[c] > self.mm(z) for c in range(self.n)] for z in range(self.nz)]
        row = gr.hard[gr.g['seq'][gr.node(x, y)]]

        def hard(m):
            return row[m % gr.tall] >= 500
        found = []  # bare contacts, hard over soft over hard
        for c in range(1, self.n):
            for m in range((min(self.high[c - 1:c + 1]) - self.bed[c]) // 1000, (max(self.high[c - 1:c + 1]) - self.bed[c]) // 1000 + 1):
                if hard(m) and not hard(m - 1) and min(self.high[c - 1:c + 1]) < self.bed[c] + m * 1000 <= max(self.high[c - 1:c + 1]):
                    found.append((abs(c - self.zero), c, m))
        _, self.lip, self.top = min(found)
        self.soft = next(k for k in range(1, 80) if hard(self.top - 1 - k))
        self.thick = next(k for k in range(1, 80) if not hard(self.top + k))
        fifty = [gr.g['bed'][gr.node(x + a * s, y + b * s)] for s in (-50, 50)]
        self.dip = (fifty[1] - fifty[0]) / 100
        ten = 10000 // cell
        self.slope = max((self.high[c + ten] - self.high[c]) / 10 for c in range(self.lip - ten, self.lip + 1))
        self.part4 = ramp(self.soft * 1000, *THICK[:2]), ramp(self.soft * 1000, THICK[3], THICK[2]), ramp(self.dip, *DIP), ramp(self.slope, *SLOPE), ramp(water, *WATER)
        k = 1024
        for v in self.part4:
            k = k * v >> 10
        self.strength = k
        self.wet = [[self.top - self.soft <= (self.mm(z) - self.bed[c]) // 1000 < self.top for c in range(self.n)] for z in range(self.nz)]
        self.holds = self.keep = False

    def span(self, rock, z, c):  # the bed's rock that stands in this column now, without a limit for hard rock; no scree
        if self.scree[z][c]:
            return 0
        if self.holds:  # check: nothing breaks
            return 10**8
        h, t = self.hard[z][c], 1
        for d in (1, -1):
            q = z + d
            while 0 <= q < self.nz and self.rock[q][c] and self.code[q][c] == self.code[z][c] and (h >= 500 or t * self.cell < 4000):
                t += 1
                q += d
        return math.isqrt(7 * h * h * t * self.cell * 1000 // 422500)

    def lay(self, bits):
        for z, c, k in sorted(bits):
            for _ in range(k):
                p, q = self.settle(c, z)
                if p * self.cell <= 3000:  # out of the section, downhill
                    self.carried += self.bit
                else:
                    self.put(q, p, self.bit)

    def seep(self, strength=None, rounds=ROUNDS, holds=False, keep=False):  # keep, check: worn soft rock stays as scree
        self.holds = holds
        power = SEEP * (self.strength if strength is None else strength) >> 10
        self.rock, self.full = [r[:] for r in self.start], [r[:] for r in self.start]
        self.scree, self.lost = ([[0] * self.n for _ in range(self.nz)] for _ in range(2))
        self.fell = self.carried = self.broke = self.worn = 0
        none = [[0] * self.n for _ in range(self.nz)]
        for _ in range(rounds if power else 0):
            bed = [[r and w for r, w in zip(a, b)] for a, b in zip(self.rock, self.wet)]
            gone = self.wear(bed, self.full, self.lost, none, lambda c, z: power)
            for z, c in gone:
                self.rock[z][c] = self.full[z][c] = False
            self.worn += len(gone)
            if keep:
                self.lay([(z, c, 1) for z, c in gone])
            self.calm()
        return self.stored(self.start, self.rock, self.lost, self.scree)

    def back(self):  # m the soft bed went back, in the middle of its rows
        out = sorted(sum(self.start[z][c] and not self.rock[z][c] and self.wet[z][c] for c in range(self.n)) for z in range(self.nz) if any(self.wet[z][c] and self.start[z][c] and not self.rock[z][c] for c in range(self.n)))
        return out[len(out) // 2] / self.per if out else 0

    def floor(self, f):  # under the roof: (m wide, steepest permille over 2 m, highest step between cells m)
        got = []
        for c in range(1, self.n - 1):
            z = next((z for z in range(1, self.nz) if f[z][c] <= 0 < f[z - 1][c]), None)
            if z and any(v[c] > 0 for v in f[z:]):
                a, b = f[z - 1][c], f[z][c]
                got.append((c, (self.mm(z - 1) + self.cell * a / (a - b)) / 1000))
        best = run = []
        for g in got:
            run = run + [g] if run and run[-1][0] + 1 == g[0] else [g]
            best = max(best, run, key=len)
        if len(best) <= self.run:
            return len(best) / self.per, 0, 0
        h = [v for _, v in best]
        return len(h) / self.per, max(abs(h[k + self.run] - h[k]) * 500 for k in range(len(h) - self.run)), max(abs(p - q) for p, q in zip(h, h[1:]))


def along(gr, x, y, sl):  # the dip at the bare contact's places within 40 m, each against its own way uphill, as the count has it
    got = []
    for v in range(-40, 41, 5):
        for u in range(-40, 41, 5):
            p, q = x + u, y + v
            k = gr.g['bed'][gr.node(p, q)] + sl.top * 1000
            h = [gr.height(p + i, q + j) * 1000 for i, j in ((5, 0), (-5, 0), (0, 5), (0, -5))]
            if min(h) < k <= gr.height(p, q) * 1000:
                g = math.hypot(h[0] - h[1], h[2] - h[3])
                bx, by = ((gr.g['bed'][gr.node(p + 50 * i, q + 50 * j)] - gr.g['bed'][gr.node(p - 50 * i, q - 50 * j)]) / 100 for i, j in ((1, 0), (0, 1)))
                got.append((u, v, round((bx * (h[0] - h[1]) + by * (h[2] - h[3])) / g), round(g / 10)))
    d = sorted(g[2] for g in got)
    return 'dip along the contact within 40 m: %d places, %d to %d, mean %d; x y dip slope: %s' % (len(d), d[0], d[-1], sum(d) / len(d), ' '.join('%d,%d:%d,%d' % g for g in got)) if d else 'no place'


def tell(sl, f, what):
    d, low = measure(sl, f, CLEAR), measure(sl, f, 1)
    up, fl = (sl.upright(f, 'hard', True)[:1] or [(0, 0)])[0], sl.floor(f)
    a = sl.per ** 2
    lying = [c for c in range(sl.n) if any(sl.scree[z][c] for z in range(sl.nz))]
    print('  %-34s roof %.1f m deep (clear %.1f at the lip); at 1 m clear %.1f (%.1f) | soft bed back %.1f m | upright hard %.1f m | floor %.1f m, %.0f permille, step %.2f | worn %.1f, broken %.1f, scree lying %.1f%s, out below %.1f m2 | floating %d' % (
        what, *d[:2], *low[:2], sl.back(), up[0], *fl, sl.worn / a, sl.broke / a, sum(map(sum, sl.scree)) / sl.cell / a,
        ' (%.0f to %.0f m from the site)' % ((lying[0] - sl.zero) / sl.per, (lying[-1] - sl.zero) / sl.per) if lying else '', sl.carried / sl.cell / a, sl.floating()))
    sys.stdout.flush()
    return d[0]


def main():
    log, name, x, y, water, picture = sys.argv[1:7]
    gr = Ground(log, name)
    sl = Seep(gr, float(x), float(y), float(water))
    print('%s: contact %.1f m from the site, at %.1f m; roof bed %d m, soft bed %d m, dips out %.0f permille, slope %.0f permille; strength %.2f = thickness %.2f x dip %.2f x slope %.2f x water %.2f' % (
        name, (sl.lip - sl.zero) / sl.per, sl.high[sl.lip] / 1000, sl.thick, sl.soft, sl.dip, sl.slope, sl.strength / 1024, min(sl.part4[:2]) / 1024, *(v / 1024 for v in sl.part4[2:])))
    print('  hillside from %.0f to %.0f m; %s' % (-sl.zero / sl.per, (sl.n - sl.zero) / sl.per, along(gr, float(x), float(y), sl)))
    f = sl.seep(0)
    tell(sl, f, 'before = no seepage')
    was, shots = f, []

    def shot(f, title):
        px = 12
        img = panel(sl, f, sl.scree, was, title, px)
        a, top = (sl.lip / sl.per - 22) * px, ((sl.high[sl.end] - sl.high[sl.lip]) / 1000 + 2.5) * px + 24  # 22 m either way, 20 m up, 24 m down
        shots.append(img[:24] + [r for r in img[max(24, int(top - 20 * px)):int(top + 24 * px)]])
        shots[-1] = [r[:3 * 44 * px] if k < 24 else r[3 * int(a):3 * int(a + 44 * px)] for k, r in enumerate(shots[-1])]
    shot(f, name + ': before')
    f = sl.seep()
    depth = tell(sl, f, 'THE RULE')
    shot(f, 'the rule, 8 rounds')
    own = tell(sl, sl.seep(holds=True), 'check: nothing breaks')
    f = sl.seep(rounds=2 * ROUNDS)
    twice = tell(sl, f, 'check: 16 rounds')
    shot(f, 'check: 16 rounds')
    print('  line of %.0f m: %s; set by %s (twice the water gives %+.1f m, a roof that never breaks %+.1f m)' % (
        LINE, 'MET' if depth >= LINE else 'MISSED', 'nothing, no cut' if not sl.strength else 'SEEPAGE' if twice - depth >= 1 else 'SUPPORT', twice - depth, own - depth))
    tell(sl, sl.seep(keep=True), 'check: worn shale stays as scree')
    if sl.strength:
        tell(sl, sl.seep(1024), 'check: whole strength')
    fine = Seep(gr, float(x), float(y), float(water), 250)
    tell(fine, fine.seep(), 'check: cells of 0.25 m')
    sl.hard = [[650] * sl.n for _ in range(sl.nz)]
    sl.code = [[(3, 650)] * sl.n for _ in range(sl.nz)]
    tell(sl, sl.seep(), 'control: all rock 650')
    if picture != '-':
        save(picture, [shots], ['Lines 1 m up, 5 m across. Grey shale, tan sandstone, pale limestone, brown scree. Pink hatch: rock that went.', '#6802 seepage, 2D sum, no 3D run. The hill rises to the right.'])


if __name__ == '__main__':
    main()
