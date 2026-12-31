#!/usr/bin/env python3
# (#2516, plan A3, docs/notes/terrain-a3-rock.md section 8) The wall step on cross-sections, 2D only: dry weathering of steep ground
# with its scree, then the river of set 1, both on rock3d_slice.py's section and with its support code. Standard library only.
#   rock3d_wall.py <folder with the logs> <folder of .fld files> <folder for the pictures | steps | chute | shade | banks | stripes | section>
# chute: the third site, both banks; shade: the depth with f counted from the old face beside it. Both with scree as section 8 has it (board 16588).
# section: gorge, metre 0, right, height by height, for rock3d_test.cpp's section run beside it.
# banks: how much soft bank at the three sites lies near scree's rest slope; stripes: the page's number for even stripes, old and true reading.
import os
import struct
import sys
import zlib

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rock3d_contacts import Ground, River  # noqa: E402
from rock3d_slice import CELL, Slice, faces, measure  # noqa: E402

DRY = 886           # mm a round, before w and f: 3.75 m of shale in 8 rounds (one to two joint blocks of 2.5 m), fixed before the first sum
STEEP = 6900        # mm over 10 m: 450 + 1.6 x 150 permille, what layers_valley.h lets shale stand
FADE = 5000         # mm: half a 10 m cell, before the upper end of the steep ground
REST, AHEAD = 700, 2000  # permille over the next 2 m (four cells): steeper than that scree goes on
REACH = 40000       # mm from the middle line the river clears
SITES = (('gorge-0-right', 'alt.log', 'gorge3', (8500, 13350), (8450, 13425), 0, True),
         ('gorge-57-left', 'alt.log', 'gorge3', (8500, 13350), (8450, 13425), 57, False),
         ('bend-15-right', 'alt.log', 'bends2', (4000, 11050), (3950, 10925), 15, True),
         ('thick-bed-gorge-minus-80-right', 'alt.log', 'gorge3', (8500, 13350), (8450, 13425), -80, True),
         ('all-shale-120-left', 'alt3.log', 'fall5', (9275, 1600), (9075, 1550), 120, False))
CHUTE = ('alt4.log', 'fall6', (16525, 18250), (16525, 18175))
PLACES = (('gorge', 'alt.log', 'gorge3', (8500, 13350), (8450, 13425)), ('bend', 'alt.log', 'bends2', (4000, 11050), (3950, 10925)), ('chute', *CHUTE))
UNEVEN, REPEATS, LEAST = .15, .20, 20
NEAR, STRONG = .10, .40  # board 16588: between NEAR and UNEVEN with more than STRONG coming back is "near, look at the picture", never "met"
# the page's limits: m, mean square; share of the unevenness that comes back at one spacing; m of profile, less says nothing
LIP, FOOT = (16520, 18250), (16540, 18180)  # both read at the middle of the channel, as in rock3d_test.cpp


class Wall(Slice):
    def __init__(self, gr, rv, metre, right, cell=CELL, shift=(0, 0), part=1, ahead=AHEAD, bare=False):
        # Only for the check of the steps: `part` over 1: scree in that many bits a cell, its way down read off the true surface, and it covers
        # its share of a face; `ahead`: mm the scree looks; `bare`: no scree at all
        super().__init__(gr, rv, metre, right, 240, cell=cell, shift=shift)  # once for the heights alone
        self.steep = [False] * self.n
        ten = 10000 // cell
        self.part, self.bit, self.run = part, cell // part, ahead // cell
        self.bare = bare
        for c in range(self.n - ten):
            if self.high[c + ten] - self.high[c] > STEEP:
                self.steep[c:c + ten + 1] = [True] * (ten + 1)
        first = self.steep.index(True) if any(self.steep) else self.mid  # none: no dry weathering
        self.end = next(c for c in range(first, self.n) if not self.steep[c] or not any(self.steep)) - (1 if any(self.steep) else 0)  # its upper end; the first steep ground from the river
        self.foot = first
        over = max(12000, self.high[self.end] - self.flood + 6000)
        steep, end = self.steep, self.end
        self.later = any(steep[end + 1:])
        super().__init__(gr, rv, metre, right, max(90, (end - self.mid) * cell // 500 + 40), over, cell, shift)
        self.steep = [c <= end and steep[c] for c in range(self.n)]
        self.start = [[self.high[c] > self.mm(z) for c in range(self.n)] for z in range(self.nz)]

    def one(self):  # all rock 650
        self.hard = [[650] * self.n for _ in range(self.nz)]
        self.code = [[(3, 650)] * self.n for _ in range(self.nz)]

    def dry(self, c, z):
        if not self.steep[c] or self.mm(z) <= self.water[c]:
            return 0
        return DRY * min(FADE, (self.end - c) * self.cell) // FADE * (self.cell - self.scree[z][c]) // self.cell  # scree covers its share of the face behind

    def span(self, rock, z, c):  # scree holds nothing over air and adds nothing to a bed
        if self.scree[z][c]:
            return 0
        return super().span(self.rock, z, c)

    def surface(self, c, z, d):  # the true ground under a loose bit that lies in cell (c, z), mm; `d` the way it looks
        if self.part == 1:
            return self.mm(z)
        return self.mm(z) + self.scree[z][c] + self.rest(c, z, d)

    def rest(self, c, z, d):  # what whole cells leave out: the true surface over the top rock point of column c, mm, on a straight line between
        rock, lost, cell = self.rock, self.lost, self.cell  # the side faces of the rows under and over it, each where its wear has come to
        while z > 0 and self.scree[z - 1][c]:  # scree lies on it
            z -= 1
        if not z or z >= self.nz:
            return 0

        def edge(row, c):
            return cell - lost[row][c] - self.first[row][c]
        out = back = self.run * cell
        for e in range(self.run):  # the row under: out to its face
            if not 0 <= c + d * (e + 1) < self.n or not rock[z - 1][c + d * (e + 1)]:
                out = e * cell + edge(z - 1, c + d * e)
                break
        for e in range(1, self.run + 1):  # the row over it: in to its face
            if 0 <= c - d * e < self.n and rock[z][c - d * e]:
                back = e * cell - edge(z, c - d * e)
                break
        return max(-cell, min(cell, cell * out // max(1, out + back)))

    def settle(self, c, z):  # where a loose cell comes to rest
        full = self.full

        def fall(c, z):
            while z > 0 and not full[z - 1][c]:
                z -= 1
            return z
        z = fall(c, z)
        while True:
            best = None
            for d in (-1, 1):
                p, q = c, z
                for _ in range(self.run):
                    if not 0 <= p + d < self.n or full[q][p + d]:
                        break
                    p += d
                    q = fall(p, q)
                else:
                    if q < z and (self.surface(c, z, d) - self.surface(p, q, d)) * 1000 > REST * self.run * self.cell and (best is None or q < best[1]):
                        best = p, q
            if best is None:
                return c, z
            c, z = best

    def lay(self, bits):  # (row, column, how many bits)
        for z, c, k in sorted(bits):
            for _ in range(k):
                p, q = (c, z) if self.bare else self.settle(c, z)
                if self.bare or self.mm(q) <= self.flood and (p - self.mid) * self.cell <= REACH:
                    self.carried += self.bit
                else:
                    self.put(q, p, self.bit)

    def put(self, z, c, mm):
        self.scree[z][c] += mm
        self.full[z][c] = self.scree[z][c] == self.cell

    def calm(self):  # support and scree until nothing moves
        while True:
            fell = [(z, c) for z in range(self.nz) for c in range(self.n) if self.full[z][c]]
            self.drop(self.full, self.lost)
            fell = [(z, c) for z, c in fell if not self.full[z][c]]
            fell += [(z, c) for z in range(1, self.nz) for c in range(self.n) if self.scree[z][c] and not self.full[z][c] and not self.full[z - 1][c]]
            bits = []
            for z, c in sorted(set(fell)):
                self.broke += self.rock[z][c]
                bits.append((z, c, self.scree[z][c] // self.bit or self.part))
                self.rock[z][c], self.scree[z][c] = False, 0
            self.lay(bits)
            moved = False
            for z in range(self.nz):
                for c in range(self.n):
                    while self.scree[z][c] and not (z + 1 < self.nz and self.scree[z + 1][c]):  # the top bit of a pile
                        self.put(z, c, -self.bit)
                        if self.settle(c, z) == (c, z):
                            self.put(z, c, self.bit)
                            break
                        moved = True
                        self.lay([(z, c, 1)])
            if not fell and not moved:
                return

    def phase(self):  # how much of a row's outermost cell the ground leaves empty at the start, mm; the cells behind take it over from the nearest face
        out = []
        for z, row in enumerate(self.start):
            v = [0] * self.n
            face = [c for c in range(self.n) if row[c] and not (row[max(0, c - 1)] and row[min(self.n - 1, c + 1)])]
            for c in face:
                v[c] = max(self.cell - self.cell * (self.high[c] - self.mm(z)) // (self.high[c] - self.high[e]) for e in (c - 1, c + 1) if 0 <= e < self.n and not row[e])
            out.append([v[min(face, key=lambda f: abs(f - c))] if face else 0 for c in range(self.n)])
        return out

    def go(self, wall, river, rounds=8, old=False):  # old: f of the river's rounds counted from the ground before the wall step
        self.rock = [r[:] for r in self.start]
        self.full = [r[:] for r in self.start]
        self.scree = [[0] * self.n for _ in range(self.nz)]
        self.lost = [[0] * self.n for _ in range(self.nz)]
        self.fell = self.carried = self.broke = self.dryworn = self.riverworn = 0
        self.first = self.phase()
        for step, attack in ((wall, self.dry), (river, lambda c, z: self.attack(c, z, 0) * (self.cell - self.scree[z][c]) // self.cell)):
            deep = self.depths(self.start if old else self.rock)
            for _ in range(rounds if step else 0):
                worn = self.wear(self.rock, self.full, self.lost, deep, attack)
                for z, c in worn:
                    self.full[z][c] = False
                if attack == self.dry:
                    self.dryworn += len(worn)
                    self.lay([(z, c, self.part) for z, c in worn])
                else:
                    self.riverworn += len(worn)
                self.calm()
        return self.stored(self.start, self.rock, self.lost, self.scree)

    def floating(self):  # cells with no way through cells to the bottom, by a flood fill of its own
        seen = {(0, c) for c in range(self.n) if self.full[0][c]}
        todo = list(seen)
        while todo:
            z, c = todo.pop()
            for q in ((z + 1, c), (z - 1, c), (z, c + 1), (z, c - 1)):
                if 0 <= q[0] < self.nz and 0 <= q[1] < self.n and self.full[q[0]][q[1]] and q not in seen:
                    seen.add(q)
                    todo.append(q)
        return sum(map(sum, self.full)) - len(seen)

    def outline(self, f):  # per height over the water: (level, column, cells from the middle line), None where scree comes first
        out = []
        for z in range(self.row(self.level), self.nz - 1):
            c = next((c for c in range(self.mid, self.n) if f[z][c] > 0), None)
            if c is None or c >= self.end + 10000 // self.cell:
                break
            a, b = f[z][c - 1], f[z][c]
            out.append(None if self.scree[z][c] * 2 >= self.cell else (z, c, c - (b / (b - a) if a < 0 or b > 0 > a else 1)))
        return out

    def upright(self, f, what, strict=False):  # all faces over 60 degrees: (height m, top edge over the water m, level, column); what: 'hard', 'soft' or any
        # as the page words it, a stretch may start at the back of a notch, and the lip in front pays for a flat slope above it. `strict`,
        # ADDED AFTER THE FIRST RESULT: every metre of the height moves less than 1 / tan 60, back or forward.
        o, out = self.outline(f), []
        for i, a in enumerate(o):
            best = None
            for k in range(i, len(o)):
                p = o[k]
                if p is None or a is None or (what == 'hard') > (self.hard[p[0]][p[1]] >= 500) or (what == 'soft' and self.hard[p[0]][p[1]] >= 500):
                    break
                if strict and any(abs(p[2] - o[q][2]) > self.per / 1.732 for q in range(max(i, k - int(self.per)), k)):
                    break
                if k > i and p[2] - a[2] <= (k - i) / 1.732:
                    best = ((k - i + 1) / self.per, (self.mm(p[0]) + self.cell / 2 - self.level) / 1000, p[0], p[1])
            if best:
                out.append(best)
        return sorted(out, reverse=True)

    def flooded(self, f, strict=False):  # a soft face drawn by the flood's level
        flood = (self.flood - self.level) / 1000
        for h, top, z, c in self.upright(f, 'soft', strict):
            if h >= 2 and -.5 <= top - flood <= 2 and all(self.hard[q][c] < 500 for q in range(max(0, z - int(self.per)), min(self.nz, z + int(self.per) + 1))):
                return 'yes, %+.1f' % (top - flood)
        return 'no'

    def tops(self, f):
        out = []
        for c in range(self.n):
            z = next((z for z in range(self.nz - 1, 0, -1) if f[z][c] > 0), 0)
            out.append((self.mm(z) + (0 if z >= self.nz - 1 else self.cell * f[z][c] / (f[z][c] - f[z + 1][c]))) / 1000)
        return out


class Chute(Wall):  # the fall's own attack beside the river's, as rock3d_bricks.h has it; the larger counts
    def __init__(self, gr, rv, metre, right, part=1):
        super().__init__(gr, rv, metre, right, part=part)
        self.footlevel = int(gr.level(*FOOT) * 1000)
        self.drop_mm = int(gr.level(*LIP) * 1000) - self.footlevel
        near = [min(range(len(rv.line)), key=lambda i: (rv.line[i][0] - p[0]) ** 2 + (rv.line[i][1] - p[1]) ** 2) for p in (rv.marks[0], FOOT)]
        inside = 0 <= metre <= (near[1] - near[0]) * 10 + 14
        area, _, half, _ = rv.shape(*rv.line[near[0] + metre // 10])
        self.fallpower = int(area * 1000 * 10 * 5 * .25 * 6.5 / (half * 10)) if inside else 0

    def attack(self, c, z, weighted):
        v, a = self.mm(z), super().attack(c, z, weighted)
        up, whole, none = v - self.footlevel, self.drop_mm // 4, self.drop_mm // 2
        if self.fallpower and v > self.water[c] and 0 < up < none:
            side = min(1, max(0, (14000 - abs(c - self.mid) * self.cell) / 7000))
            a = max(a, min(1000, int(self.fallpower * side * min(1, (none - up) / (none - whole)))))
        return a


FONT = dict(zip('0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ.,:-+/()=', (
    '3E5149453E 00427F4000 4261514946 2141454B31 1814127F10 2745454539 3C4A494930 0171090503 3649494936 064949291E 7E1111117E 7F49494936 '
    '3E41414122 7F4141221C 7F49494941 7F09090901 3E4149497A 7F0808087F 00417F4100 2040413F01 7F08142241 7F40404040 7F020C027F 7F0408107F '
    '3E4141413E 7F09090906 3E4151215E 7F09192946 4649494931 01017F0101 3F4040403F 1F2040201F 3F4038403F 6314081463 0708700807 6151494543 '
    '0060600000 0050300000 0036360000 0808080808 08083E0808 2010080402 001C224100 0041221C00 1414141414').split()))


def text(img, x, y, s, size=2):
    for ch in s.upper():
        for i, b in enumerate(bytes.fromhex(FONT.get(ch, '0000000000'))):
            for j in range(7):
                if b >> j & 1:
                    for v in range(size):
                        for u in range(size):
                            if y + j * size + v < len(img) and 3 * (x + i * size + u) + 2 < len(img[0]):
                                img[y + j * size + v][3 * (x + i * size + u):3 * (x + i * size + u) + 3] = b'\xf0\xf0\xf0'
        x += 6 * size


def panel(sl, f, scree, was, title, px=20):  # px: pixels a metre; 1 m up, 5 m across
    lo, hi = sl.level / 1000 - 1.5, sl.high[sl.end] / 1000 + 2.5
    w, h = int((sl.end + 4 + sl.mid) / sl.per * px), int((hi - lo) * px)
    img = [bytearray(b'\x18\x18\x18' * w) for _ in range(h + 24)]
    text(img, 6, 5, title)

    def at(g, z, c, u, v):
        return (g[z][c] * (1 - u) + g[z][c + 1] * u) * (1 - v) + (g[z + 1][c] * (1 - u) + g[z + 1][c + 1] * u) * v
    for y in range(h):
        m = hi - (y + .5) / px
        t = (m * 1000 - sl.shift[1]) / sl.cell - sl.z0
        z = int(t)
        row = img[y + 24]
        line = y and int(m) != int(hi - (y - .5) / px)
        for x in range(w):
            t2 = (x + .5) / px * sl.per
            c = int(t2)
            zn, cn = min(sl.nz - 1, int(t + .5)), min(sl.n - 1, int(t2 + .5))
            if at(f, z, c, t2 - c, t - z) > 0:
                k = sl.hard[zn][cn]
                col = (150, 112, 70) if scree and scree[zn][cn] * 2 >= sl.cell else (104, 108, 120) if k <= 150 else (222, 214, 190) if k in (350, 550) else (206, 163, 108)
                if scree and scree[zn][cn] * 2 >= sl.cell and (x + 2 * y) % 7 == 0:
                    col = (90, 62, 36)
            elif at(was, z, c, t2 - c, t - z) > 0:
                col = (222, 120, 110) if (x + y) % 8 < 2 else (250, 218, 212)
            elif m <= sl.level / 1000:
                col = (122, 171, 212)
            else:
                col = (236, 240, 245)
            if line or x % (5 * px) == 0:
                col = tuple(v * 9 // 10 for v in col)
            if abs(m - sl.flood / 1000) < .05 and x % 14 < 9:
                col = (200, 30, 40)
            row[3 * x:3 * x + 3] = bytes(col)
    return img


def save(path, rows, foot):  # rows of panels of one size, a caption below
    out = []
    for r in rows:
        for y in range(len(r[0])):
            out.append(bytearray(b'\0' * 24).join(p[y] for p in r))
        out += [bytearray(len(out[0])) for _ in range(6)]
    strip = [bytearray(b'\x18' * len(out[0])) for _ in range(18 * len(foot) + 8)]
    for k, s in enumerate(foot):
        text(strip, 6, 5 + 18 * k, s)
    out += strip

    def chunk(kind, data):
        return struct.pack('>I', len(data)) + kind + data + struct.pack('>I', zlib.crc32(kind + data))
    with open(path, 'wb') as f:
        f.write(b'\x89PNG\r\n\x1a\n' + chunk(b'IHDR', struct.pack('>IIBBBBB', len(out[0]) // 3, len(out), 8, 2, 0, 0, 0))
                + chunk(b'IDAT', zlib.compress(b''.join(b'\0' + bytes(r) for r in out), 9)) + chunk(b'IEND', b''))


def tell(sl, f, name, before):
    d = measure(sl, f, 1)
    hard, anyrock = (sl.upright(f, w)[:1] or [(0, 0)] for w in ('hard', 'any'))
    hard2, any2 = (sl.upright(f, w, True)[:1] or [(0, 0)] for w in ('hard', 'any'))
    now = sl.tops(f)
    seam = max(abs(a - b) for a, b in zip(now[sl.end + 1:-1], before[sl.end + 1:-1]))
    bed = max([abs(a - b) for c, (a, b) in enumerate(zip(now, before)) if sl.high[c] <= sl.water[c]] or [0])
    lying = sum(map(sum, sl.scree)) / sl.cell
    sl.carried /= sl.cell
    per2 = sl.per ** 2
    lost = sl.dryworn + sl.riverworn + sl.broke
    foot = max([a - b for c, (a, b) in enumerate(zip(now, before)) if c < sl.foot] or [0])
    print('  %-12s roof %.1f m deep (clear %.1f, %.1f over water) | upright in hard rock %.1f m (top %.1f), any rock %.1f m (top %.1f) | flood-level face: %s' % (
        name, *d, *hard[0][:2], *anyrock[0][:2], sl.flooded(f)))
    print('  %-12s strict, added after the result: upright in hard rock %.1f m (top %.1f), any rock %.1f m (top %.1f) | flood-level face: %s' % ('', *hard2[0][:2], *any2[0][:2], sl.flooded(f, True)))
    print('  %-12s rock lost %.2f m2 (dry %.2f, river %.2f, broken %.2f), partly worn cells %.2f; scree lying %.2f, scree carried %.2f; floating %d; seam %.2f m, bed %.2f m, foot raised %.2f m' % (
        '', lost / per2, sl.dryworn / per2, sl.riverworn / per2, sl.broke / per2, sum(map(sum, sl.lost)) / sl.cell / per2, lying / per2, sl.carried / per2, sl.floating(), seam, bed, foot))
    if abs(lost - lying - sl.carried - sl.riverworn) > .001:
        print('  !! rock lost is not scree + carried')


def steps(logs, fields):  # where the all-shale bank's steps come from, wall only: the drawn surface against its own mean over 4 m
    _, log, box, a, b, metre, right = SITES[4]
    gr, rv = Ground(os.path.join(logs, log), box), River(fields, a, b)
    small, half, both = (0, 0), (250, 250), (125, 125)
    for what, cell, shift, part, ahead, bare in (
            ('as reported', 500, small, 1, 2000, False), ('grid moved out', 500, (250, 0), 1, 2000, False), ('grid moved up', 500, (0, 250), 1, 2000, False),
            ('grid moved both', 500, half, 1, 2000, False), ('0.25 m, looks 2 m', 250, small, 1, 2000, False), ('0.25 m, moved', 250, both, 1, 2000, False),
            ('0.25 m, looks four cells', 250, small, 1, 1000, False), ('looks 1 m', 500, small, 1, 1000, False), ('looks 3 m', 500, small, 1, 3000, False),
            ('looks 4 m', 500, small, 1, 4000, False), ('0.25 m, looks 4 m', 250, small, 1, 4000, False), ('no scree', 500, small, 1, 2000, True),
            ('true slope', 500, small, 10, 2000, False), ('true slope, moved out', 500, (250, 0), 10, 2000, False), ('true slope, moved up', 500, (0, 250), 10, 2000, False),
            ('true slope, moved both', 500, half, 10, 2000, False), ('true slope, 0.25 m', 250, small, 10, 2000, False),
            ('true slope, next cell', 500, small, 10, 500, False), ('same, moved out', 500, (250, 0), 10, 500, False), ('same, moved both', 500, half, 10, 500, False)):
        sl = Wall(gr, rv, metre, right, cell, shift, part, ahead, bare)
        was = sl.tops(sl.go(False, False))
        now = sl.tops(sl.go(True, False))
        d = [was[c] - now[c] for c in range(sl.foot, sl.end - 10000 // cell)]
        w = 2000 // cell
        off = [d[i] - sum(d[i - w:i + w + 1]) / (2 * w + 1) for i in range(w, len(d) - w)]
        up = [i for i in range(1, len(off)) if off[i - 1] < 0 <= off[i]]
        apart = sorted((q - p) * cell / 1000 for p, q in zip(up, up[1:])) or [0]
        print('%-26s uneven by %.2f m (mean square), %.2f most; %2d steps, %.1f m apart (middle; %.1f to %.1f); scree lying %.2f m2' % (
            what, (sum(v * v for v in off) / len(off)) ** .5, max(map(abs, off)), len(up), apart[len(apart) // 2], apart[0], apart[-1], sum(map(sum, sl.scree)) * cell / 1e6))
        sys.stdout.flush()


def chute(logs, fields):
    log, box, a, b = CHUTE
    gr, rv = Ground(os.path.join(logs, log), box), River(fields, a, b)
    print('roof depth, m (clear at the lip, m), at 2 m clear | at 1 m | at 0.5 m; faces strict')
    for metre in (*range(0, 50, 5), *range(50, 86)):  # the site ends at the foot, metre 70
        for right in (False, True):
            sl = Chute(gr, rv, metre, right)
            up = [(sl.mm(z) - sl.footlevel) / 1000 for z in range(sl.nz - 1) for c in range(sl.mid, sl.end + 1)
                  if sl.start[z][c] and not sl.start[z][c - 1] and sl.hard[z][c] <= 150 and sl.hard[z + 1][c] >= 500 and sl.mm(z) > sl.water[c]]
            print('metre %d %s: water %+.2f over the foot, shale top at the surface %s over the foot, steep ground %d cells%s' % (
                metre, 'right' if right else 'left', (sl.level - sl.footlevel) / 1000, ' '.join('%.1f' % v for v in up) or 'none', sum(sl.steep), (', from %.0f m off the middle line' % ((sl.foot - sl.mid) / sl.per) if any(sl.steep) else '') + ('' if sl.fallpower else ', no fall attack')))
            for what, wall, river in (('wall only', True, False), ('river only', False, True), ('both', True, True)):
                f = sl.go(wall, river)
                print('  %-10s %s | upright in hard rock %.1f m; floating %d' % (
                    what, ' | '.join('%.1f (%.1f)' % measure(sl, f, clear)[:2] for clear in (2, 1, .5)), (sl.upright(f, 'hard', True)[:1] or [(0,)])[0][0], sl.floating()))
            sys.stdout.flush()


def shades(logs, fields):
    print('both steps; roof depth, m (clear at the lip, m): f from the weathered face | f from the old face')
    for name, log, box, a, b, metre, right in SITES:
        sl = Wall(Ground(os.path.join(logs, log), box), River(fields, a, b), metre, right)
        print('%s: %s' % (name, ' | '.join('%.1f (%.1f), upright in hard rock %.1f m' % (*measure(sl, f, 1)[:2], (sl.upright(f, 'hard', True)[:1] or [(0,)])[0][0])
                                           for f in (sl.go(True, True), sl.go(True, True, old=True)))))
        sys.stdout.flush()


def length(rv):  # metres of river between a site's ends, as River::find has them
    first, last = (min(range(len(rv.line)), key=lambda i: (rv.line[i][0] - p[0]) ** 2 + (rv.line[i][1] - p[1]) ** 2) for p in rv.marks)
    return (last - first) * 10


def banks(logs, fields):  # every metre of river, both banks, every half metre out to 40 m, over the water, by the slope straight out from the river
    print('soft = hardness under 500 at the surface; slope over the 2 m scree looks ahead | over the 10 m of the steep-ground rule')
    for name, log, box, a, b in PLACES:
        gr, rv = Ground(os.path.join(logs, log), box), River(fields, a, b)
        n = {}
        for metre in range(0, length(rv) + 1):
            for right in (False, True):
                sl = Slice(gr, rv, metre, right, 104, 0)
                wet = max([c for c in range(sl.mid, sl.mid + 80) if sl.high[c] <= sl.water[c]] or [sl.mid])
                for c in range(wet + 1, sl.mid + 80):
                    soft = gr.rock(*sl.at[c], sl.high[c] / 1000 - .05)[1] < 500
                    two = (sl.high[c + 4] - sl.high[c]) / 2
                    ten = max((sl.high[e + 20] - sl.high[e]) / 10 for e in range(max(0, c - 20), c + 1))  # the steepest 10 m it lies in
                    steep = ten * 10 > STEEP
                    for key, yes in (('all', True), ('soft', soft), ('near', soft and 650 <= two <= 800), ('near10', soft and 650 <= ten <= 800), ('steep', steep), ('softsteep', soft and steep),
                                     ('nearsteep', soft and steep and 650 <= two <= 800)):
                        n[key, right] = n.get((key, right), 0) + yes
        for right in (False, True):
            t = {k: n[k, right] for k in ('all', 'soft', 'near', 'near10', 'steep', 'softsteep', 'nearsteep')}
            print('%-6s %-5s: soft %.0f %% of the bank; soft at 650 to 800 permille %.0f %% | %.0f %% of the bank; steep ground %.0f %%, soft steep ground %.0f %%, that at 650 to 800 %.0f %%' % (
                name, 'right' if right else 'left', *(100 * t[k] / t['all'] for k in ('soft', 'near', 'near10', 'steep', 'softsteep', 'nearsteep'))))
        t = {k: n[k, False] + n[k, True] for k in ('all', 'near', 'near10', 'nearsteep')}
        print('%-6s both : soft at 650 to 800 permille %.0f %% | %.0f %% of the bank, %.0f %% of it soft steep ground' % (name, *(100 * t[k] / t['all'] for k in ('near', 'near10', 'nearsteep'))))
        sys.stdout.flush()


def uneven(parts):  # lists of the drop of the surface, one value every half metre out: (mean square against the own mean over 4 m, the spacing of 1.5 to 5 m that comes back most, how much, metres read)
    rest = [[d[i] - sum(d[i - 4:i + 5]) / 9 for i in range(4, len(d) - 4)] for d in parts if len(d) >= 16]
    n = sum(map(len, rest))
    if not n:
        return 0, 0, 0, 0
    power = sum(v * v for r in rest for v in r) / n
    back = [(sum(r[i] * r[i + k] for r in rest for i in range(len(r) - k)) / max(1, sum(max(0, len(r) - k) for r in rest)) / max(power, 1e-9), k / 2) for k in range(3, 11)]
    return power ** .5, max(back)[1], max(back)[0], sum(len(d) for d in parts if len(d) >= 16) / 2


def drops(sl, f, before, soft):  # stretches of steep ground over flood level, 5 m short of its upper end: soft rock at the surface, or any
    now, out, d = sl.tops(f), [], []
    for c in range(sl.mid, sl.end - FADE // sl.cell + 1):
        z = min(sl.nz - 1, max(0, sl.row(sl.high[c]) - 1))
        if sl.steep[c] and sl.high[c] > sl.flood and (not soft or sl.hard[z][c] < 500):
            d.append(before[c] - now[c])
        else:
            out.append(d)
            d = []
    return out + [d]


def stripes(logs, fields):
    print('both steps; limits: MISSED where uneven over %.2f m AND over %.2f of it comes back at one spacing of 1.5 to 5 m' % (UNEVEN, REPEATS))
    todo = [(name, log, box, a, b, None) for name, log, box, a, b in PLACES] + [('all shale', *SITES[4][1:5], range(100, 141, 5))]
    for name, log, box, a, b, metres in todo:
        gr, rv = Ground(os.path.join(logs, log), box), River(fields, a, b)
        for right in (False,) if metres else (False, True):
            for reading, part in (('old', 1), ('true slope', 10)):
                got = {True: [], False: []}
                for metre in metres or range(0, length(rv) + 1, 5):
                    sl = Chute(gr, rv, metre, right, part) if name == 'chute' else Wall(gr, rv, metre, right, part=part)
                    if (sl.foot - sl.mid) * sl.cell > REACH:  # not the river's bank
                        continue
                    before, f = sl.tops(sl.go(False, False)), sl.go(True, True)
                    for soft in got:
                        got[soft] += drops(sl, f, before, soft)
                for soft in (True, False):
                    u, apart, back, read = uneven(got[soft])
                    print('%-9s %-5s %-10s %-8s: uneven %.3f m, %.2f of it comes back every %.1f m, %.0f m of profile read%s' % (
                        name, 'right' if right else 'left', reading, 'soft' if soft else 'any rock', u, back, apart, read, ': too little to say' if read < LEAST else '; no limit' if not soft else ': MISSED' if u > UNEVEN and back > REPEATS else ': near, look at the picture' if NEAR <= u <= UNEVEN and back > STRONG else ': met'))
                sys.stdout.flush()


def section(logs, fields):  # the one section the 3D port is held against: the first rock on the way out, per height, m from the middle line
    name, log, box, a, b, metre, right = SITES[0]
    sl = Wall(Ground(os.path.join(logs, log), box), River(fields, a, b), metre, right)
    print('2D %s: water %.2f, flood %.2f, K P B %d; steep ground %.1f to %.1f m from the middle line' % (name, sl.level / 1000, sl.flood / 1000, sl.power, (sl.foot - sl.mid) / sl.per, (sl.end - sl.mid) / sl.per))
    got = [sl.go(False, False), sl.go(True, False)]
    print('2D wall only: roof %.1f m (clear %.1f) | upright in hard rock %.1f, any %.1f m; dry %.2f, broken %.2f, scree lying %.2f, carried %.2f m2' % (
        *measure(sl, got[1], 1)[:2], *((sl.upright(got[1], w, True)[:1] or [(0,)])[0][0] for w in ('hard', 'any')), sl.dryworn / 4, sl.broke / 4, sum(map(sum, sl.scree)) / 2000, sl.carried / 2000))
    got.append(sl.go(True, True))
    print('2D both: roof %.1f m (clear %.1f) | upright in hard rock %.1f, any %.1f m; dry %.2f, river %.2f, broken %.2f, scree lying %.2f, carried %.2f m2' % (
        *measure(sl, got[2], 1)[:2], *((sl.upright(got[2], w, True)[:1] or [(0,)])[0][0] for w in ('hard', 'any')), sl.dryworn / 4, sl.riverworn / 4, sl.broke / 4, sum(map(sum, sl.scree)) / 2000, sl.carried / 2000))
    for z in range(sl.row(sl.level), sl.row(sl.high[sl.end])):
        out = []
        for f in got:
            c = next((c for c in range(sl.mid, sl.n) if f[z][c] > 0), None)
            out.append('none' if c is None else '%.2f' % ((c - sl.mid - f[z][c] / (f[z][c] - f[z][c - 1])) / 2))
        print('2D z %.1f: %s' % (sl.mm(z) / 1000, ' '.join(out)))


def main():
    logs, fields, folder = sys.argv[1:4]
    if folder == 'steps':
        return steps(logs, fields)
    if folder in ('chute', 'shade', 'banks', 'stripes', 'section'):
        return {'chute': chute, 'shade': shades, 'banks': banks, 'stripes': stripes, 'section': section}[folder](logs, fields)
    os.makedirs(folder, exist_ok=True)
    for name, log, box, a, b, metre, right in SITES:
        sl = Wall(Ground(os.path.join(logs, log), box), River(fields, a, b), metre, right)
        print('%s: flood +%.2f m, K P B %d; steep ground %.1f to %.1f m from the middle line, %.1f to %.1f m over the water%s' % (
            name, (sl.flood - sl.level) / 1000, sl.power, (sl.foot - sl.mid) / sl.per, (sl.end - sl.mid) / sl.per, (sl.high[sl.foot] - sl.level) / 1000,
            (sl.high[sl.end] - sl.level) / 1000, '; more steep ground further out, left alone' if sl.later else ''))
        f = {}
        shots = []
        f['before'] = sl.go(False, False)
        before = sl.tops(f['before'])
        tell(sl, f['before'], 'before', before)
        shots.append(panel(sl, f['before'], None, f['before'], name.replace('minus-', 'minus ') + ': before'))
        for what, wall, river in (('wall only', True, False), ('river only', False, True), ('both', True, True)):
            f[what] = sl.go(wall, river)
            tell(sl, f[what], what, before)
            print('    height over water: went back (hardness of the first face):', ' '.join('%.1f: %.1f (%d)' % (h, q - p, r) for h, p, q, r in faces(sl, f[what])))
            shots.append(panel(sl, f[what], sl.scree, f['before'], what))
        foot = ['Lines 1 m up, 5 m across. Blue: water. Red dashes: flood = 10 x bankfull, chosen, not measured. Pink hatch: rock that went.',
                'Grey shale, tan sandstone, pale limestone, brown scree. A3 wall step, 2D sum, no 3D run. River at the left.']
        save(os.path.join(folder, name + '.png'), [shots[:2], shots[2:]], foot)
        sl.one()
        g = sl.go(True, True)
        tell(sl, g, 'one hardness', before)
        save(os.path.join(folder, name + '-onehard.png'), [[panel(sl, g, sl.scree, f['before'], 'all rock 650, both')]],
             ['Lines 1 m up, 5 m across. Red dashes: flood.', 'Flood = 10 x bankfull, chosen, not measured.', 'Pink hatch: rock that went. Brown: scree.'])
        sys.stdout.flush()


if __name__ == '__main__':
    main()
