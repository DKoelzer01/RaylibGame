#!/usr/bin/env python3
# (#2516, plan A3, docs/notes/terrain-a3-rock.md section 8) The wall step on cross-sections, 2D only: dry weathering of steep ground
# with its scree, then the river of set 1, both on rock3d_slice.py's section and with its support code. Standard library only.
#   rock3d_wall.py <folder with the logs> <folder of .fld files> <folder for the pictures>
import os
import struct
import sys
import zlib

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rock3d_contacts import Ground, River  # noqa: E402
from rock3d_slice import CELL, Slice, faces, measure  # noqa: E402

DRY = 886           # mm a round, before w and f: 3.75 m of shale in 8 rounds (one to two joint blocks of 2.5 m), fixed before the first sum
STEEP = 6900        # mm over 10 m: 450 + 1.6 x 150 permille, what layers_valley.h lets shale stand
FADE = 10           # cells: half a 10 m cell, before the upper end of the steep ground
REST = 3            # cells down over the next four: the least that is over 700 permille
REACH = 80          # cells from the middle line the river clears
SITES = (('gorge-0-right', 'alt.log', 'gorge3', (8500, 13350), (8450, 13425), 0, True),
         ('gorge-57-left', 'alt.log', 'gorge3', (8500, 13350), (8450, 13425), 57, False),
         ('bend-15-right', 'alt.log', 'bends2', (4000, 11050), (3950, 10925), 15, True),
         ('thick-bed-gorge-minus-80-right', 'alt.log', 'gorge3', (8500, 13350), (8450, 13425), -80, True),
         ('all-shale-120-left', 'alt3.log', 'fall5', (9275, 1600), (9075, 1550), 120, False))


class Wall(Slice):
    def __init__(self, gr, rv, metre, right):
        super().__init__(gr, rv, metre, right, 240)  # once for the heights alone
        self.steep = [False] * self.n
        for c in range(self.n - 20):
            if self.high[c + 20] - self.high[c] > STEEP:
                self.steep[c:c + 21] = [True] * 21
        first = self.steep.index(True)
        self.end = next(c for c in range(first, self.n) if not self.steep[c]) - 1  # its upper end; the first steep ground from the river
        self.foot = first
        over = max(12000, self.high[self.end] - self.flood + 6000)
        steep, end = self.steep, self.end
        self.later = any(steep[end + 1:])
        super().__init__(gr, rv, metre, right, max(90, end - 10 + 40), over)
        self.steep = [s and c <= end for c, s in enumerate(steep[:self.n])]
        self.start = [[self.high[c] > (self.z0 + z) * CELL for c in range(self.n)] for z in range(self.nz)]

    def one(self):  # all rock 650
        self.hard = [[650] * self.n for _ in range(self.nz)]
        self.code = [[(3, 650)] * self.n for _ in range(self.nz)]

    def dry(self, c, z):
        if not self.steep[c] or (self.z0 + z) * CELL <= self.water[c]:
            return 0
        return DRY * min(FADE, self.end - c) // FADE

    def span(self, rock, z, c):  # scree holds nothing over air and adds nothing to a bed
        if self.scree[z][c]:
            return 0
        return super().span(self.rock, z, c)

    def settle(self, c, z):  # where a loose cell comes to rest
        full = self.full

        def down(c, z):
            while z > 0 and not full[z - 1][c]:
                z -= 1
            return z
        z = down(c, z)
        while True:
            best = None
            for d in (-1, 1):
                p, q = c, z
                for _ in range(4):
                    if not 0 <= p + d < self.n or full[q][p + d]:
                        break
                    p += d
                    q = down(p, q)
                else:
                    if z - q >= REST and (best is None or q < best[1]):
                        best = p, q
            if best is None:
                return c, z
            c, z = best

    def lay(self, cells):
        for z, c in sorted(cells):
            c, z = self.settle(c, z)
            if (self.z0 + z) * CELL <= self.flood and c - 10 <= REACH:
                self.carried += 1
            else:
                self.scree[z][c] = self.full[z][c] = True

    def calm(self):  # support and scree until nothing moves
        while True:
            fell = [(z, c) for z in range(self.nz) for c in range(self.n) if self.full[z][c]]
            self.drop(self.full, self.lost)
            fell = [(z, c) for z, c in fell if not self.full[z][c]]
            for z, c in fell:
                self.broke += not self.scree[z][c]
                self.rock[z][c] = self.scree[z][c] = False
            self.lay(fell)
            moved = False
            for z in range(self.nz):
                for c in range(self.n):
                    if self.scree[z][c]:
                        self.scree[z][c] = self.full[z][c] = False
                        if self.settle(c, z) != (c, z):
                            moved = True
                            self.lay([(z, c)])
                        else:
                            self.scree[z][c] = self.full[z][c] = True
            if not fell and not moved:
                return

    def go(self, wall, river, rounds=8):
        self.rock = [r[:] for r in self.start]
        self.full = [r[:] for r in self.start]
        self.scree = [[False] * self.n for _ in range(self.nz)]
        self.lost = [[0] * self.n for _ in range(self.nz)]
        self.fell = self.carried = self.broke = self.dryworn = self.riverworn = 0
        for step, attack in ((wall, self.dry), (river, lambda c, z: self.attack(c, z, 0))):
            deep = self.depths(self.rock)
            for _ in range(rounds if step else 0):
                worn = self.wear(self.rock, self.full, self.lost, deep, attack)
                for z, c in worn:
                    self.full[z][c] = False
                if attack == self.dry:
                    self.dryworn += len(worn)
                    self.lay(worn)
                else:
                    self.riverworn += len(worn)
                self.calm()
        return self.stored(self.start, self.full, self.lost)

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
        for z in range(self.level // CELL + 1 - self.z0, self.nz - 1):
            c = next((c for c in range(10, self.n) if f[z][c] > 0), None)
            if c is None or c >= self.end + 20:
                break
            a, b = f[z][c - 1], f[z][c]
            out.append(None if self.scree[z][c] else (z, c, c - (b / (b - a) if a < 0 or b > 0 > a else 1)))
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
                if strict and any(abs(p[2] - o[q][2]) > 2 / 1.732 for q in range(max(i, k - 2), k)):
                    break
                if k > i and p[2] - a[2] <= (k - i) / 1.732:
                    best = ((k - i + 1) / 2, (self.z0 + p[0]) / 2 + .25 - self.level / 1000, p[0], p[1])
            if best:
                out.append(best)
        return sorted(out, reverse=True)

    def flooded(self, f, strict=False):  # a soft face drawn by the flood's level
        flood = (self.flood - self.level) / 1000
        for h, top, z, c in self.upright(f, 'soft', strict):
            if h >= 2 and -.5 <= top - flood <= 2 and all(self.hard[q][c] < 500 for q in range(max(0, z - 2), min(self.nz, z + 3))):
                return 'yes, %+.1f' % (top - flood)
        return 'no'

    def tops(self, f):
        out = []
        for c in range(self.n):
            z = next((z for z in range(self.nz - 1, 0, -1) if f[z][c] > 0), 0)
            out.append((self.z0 + z) / 2 if z >= self.nz - 1 else (self.z0 + z + f[z][c] / (f[z][c] - f[z + 1][c])) / 2)
        return out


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
    w, h = int((sl.end + 14) / 2 * px), int((hi - lo) * px)
    img = [bytearray(b'\x18\x18\x18' * w) for _ in range(h + 24)]
    text(img, 6, 5, title)

    def at(g, z, c, u, v):
        return (g[z][c] * (1 - u) + g[z][c + 1] * u) * (1 - v) + (g[z + 1][c] * (1 - u) + g[z + 1][c + 1] * u) * v
    for y in range(h):
        m = hi - (y + .5) / px
        t = m * 2 - sl.z0
        z = int(t)
        row = img[y + 24]
        line = y and int(m) != int(hi - (y - .5) / px)
        for x in range(w):
            t2 = (x + .5) / px * 2
            c = int(t2)
            zn, cn = min(sl.nz - 1, int(t + .5)), min(sl.n - 1, int(t2 + .5))
            if at(f, z, c, t2 - c, t - z) > 0:
                k = sl.hard[zn][cn]
                col = (150, 112, 70) if scree and scree[zn][cn] else (104, 108, 120) if k <= 150 else (222, 214, 190) if k in (350, 550) else (206, 163, 108)
                if scree and scree[zn][cn] and (x + 2 * y) % 7 == 0:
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
    lying = sum(map(sum, sl.scree))
    lost = sl.dryworn + sl.riverworn + sl.broke
    foot = max([a - b for c, (a, b) in enumerate(zip(now, before)) if c < sl.foot] or [0])
    print('  %-12s roof %.1f m deep (clear %.1f, %.1f over water) | upright in hard rock %.1f m (top %.1f), any rock %.1f m (top %.1f) | flood-level face: %s' % (
        name, *d, *hard[0][:2], *anyrock[0][:2], sl.flooded(f)))
    print('  %-12s strict, added after the result: upright in hard rock %.1f m (top %.1f), any rock %.1f m (top %.1f) | flood-level face: %s' % ('', *hard2[0][:2], *any2[0][:2], sl.flooded(f, True)))
    print('  %-12s rock lost %.2f m2 (dry %.2f, river %.2f, broken %.2f), partly worn cells %.2f; scree lying %.2f, scree carried %.2f; floating %d; seam %.2f m, bed %.2f m, foot raised %.2f m' % (
        '', lost / 4, sl.dryworn / 4, sl.riverworn / 4, sl.broke / 4, sum(map(sum, sl.lost)) / 2000, lying / 4, sl.carried / 4, sl.floating(), seam, bed, foot))
    if lost != lying + sl.carried + sl.riverworn:
        print('  !! rock lost is not scree + carried')


def main():
    logs, fields, folder = sys.argv[1:4]
    os.makedirs(folder, exist_ok=True)
    for name, log, box, a, b, metre, right in SITES:
        sl = Wall(Ground(os.path.join(logs, log), box), River(fields, a, b), metre, right)
        print('%s: flood +%.2f m, K P B %d; steep ground %.1f to %.1f m from the middle line, %.1f to %.1f m over the water%s' % (
            name, (sl.flood - sl.level) / 1000, sl.power, (sl.foot - 10) / 2, (sl.end - 10) / 2, (sl.high[sl.foot] - sl.level) / 1000,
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
