#!/usr/bin/env python3
# (#6802, docs/notes/terrain-6802-overhangs.md section h) The seepage sum of rock3d_seep.py, rule and constants untouched, on PAPER ground: the soft bed
# laid back by hand, the hard bed over it at its own slope or upright. Changes no stored ground, 2D only. Standard library only.
#   rock3d_bench.py look <log of rock3d_dump.py pack> <name> <water m> <x,y>...   what the sections are like, nothing worn
#   rock3d_bench.py run <log> <name> <water m> <x,y> <picture>
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rock3d_contacts import Ground  # noqa: E402
from rock3d_seep import CLEAR, DIP, SLOPE, THICK, WATER, Seep, along, ramp, tell  # noqa: E402
from rock3d_slice import CELL, measure  # noqa: E402
from rock3d_wall import panel, save  # noqa: E402

FIT, STEP = 100, .25  # the page's floor line: permille over 2 m, m from cell to cell
GROUNDS = ('smooth', 'benched', 'upright')


def stands(hard):  # permille: what the 10 m passes let a bed stand (layers_course.h `holds`, moving_river.h `stand`)
    return 450 + 1.6 * hard


class Bench(Seep):
    def __init__(self, gr, x, y, water, ground, cell=CELL):
        super().__init__(gr, x, y, water, cell)
        self.face = self.left = self.cut = self.shale = 0
        if ground != 'smooth':
            self.shape(ground == 'upright')
            ten = 10000 // cell  # the rule reads the ground it is given: slope and strength again, by Seep's own lines
            self.slope = max((self.high[c + ten] - self.high[c]) / 10 for c in range(self.lip - ten, self.lip + 1))
            self.part4 = ramp(self.soft * 1000, *THICK[:2]), ramp(self.soft * 1000, THICK[3], THICK[2]), ramp(self.dip, *DIP), ramp(self.slope, *SLOPE), ramp(water, *WATER)
            self.strength = 1024
            for v in self.part4:
                self.strength = self.strength * v >> 10

    def shape(self, upright):  # the soft bed's foot stays; only cut, never filled; over the hard bed's top and below the foot nothing moves
        old = self.high[:]
        foot = max(c for c in range(self.lip + 1) if old[c] <= self.bed[c] + (self.top - self.soft) * 1000)
        p, contact = old[foot], None
        for c in range(foot + 1, self.n):
            top, run = self.bed[c] + self.top * 1000, self.cell
            if contact is None:
                soft = stands(gr_hard(self, c, p)) / 1000
                need = max(0, top - p) / soft
                if need >= run:
                    p = self.high[c] = min(old[c], int(p + run * soft))
                    continue
                contact, run, p = c, run - need, top
                self.face = (old[c] - top) / 1000  # how high the hard rock stands over the contact when upright
                self.shale = (c - foot) / self.per
            if upright:
                break
            if p >= top + self.thick * 1000:  # the bed's top before the old ground is met: that stays, a step is left
                self.left = (old[c] - p) / 1000
                break
            p = int(p + run * stands(gr_hard(self, c, p)) / 1000)
            if p >= old[c]:
                break
            self.high[c] = p
        self.lip = contact
        self.cut = sum(a - b for a, b in zip(old, self.high)) * self.cell / 1e6
        self.start = [[self.high[c] > self.mm(z) for c in range(self.n)] for z in range(self.nz)]


def gr_hard(sl, c, mm):  # hardness just over this height in this column
    return sl.hard[min(sl.nz - 1, sl.row(mm))][c]


def read(sl, f):  # under the roof: the floor with the fallen lip taken away, and how much of it lies there
    bare = sl.stored(sl.start, sl.rock, sl.lost)
    wide, most, step = sl.floor(bare)
    got = []
    for c in range(1, sl.n - 1):
        z = next((z for z in range(1, sl.nz) if bare[z][c] <= 0 < bare[z - 1][c]), None)
        if z and any(v[c] > 0 for v in bare[z:]):
            a, b = bare[z - 1][c], bare[z][c]
            got.append((c, (sl.mm(z - 1) + sl.cell * a / (a - b)) / 1000))
    fit = 0
    for i in range(len(got)):
        for j in range(i, len(got)):
            if j > i and (got[j][0] != got[j - 1][0] + 1 or abs(got[j][1] - got[j - 1][1]) > STEP):
                break
            if j - i >= sl.run and abs(got[j][1] - got[j - sl.run][1]) * 500 > FIT:
                break
            fit = max(fit, (j - i + 1) / sl.per)
    under = {c for c, _ in got}
    pile = [sum(sl.scree[z][c] for z in range(sl.nz)) / 1000 for c in range(sl.n)]
    print('  %-34s without the fallen lip: roof %.1f m at 3 m clear (clear %.1f) | floor %.1f m, steepest %.0f permille over 2 m, step %.2f | longest piece fit to build on %.1f m | fallen rock lying: %.1f m2, %.1f of it under the roof, up to %.1f m high' % (
        '', *measure(sl, bare, CLEAR)[:2], wide, most, step, fit, sum(pile) / sl.per, sum(pile[c] for c in under) / sl.per, max(pile)))
    sys.stdout.flush()


def about(sl, name, ground):
    print('%s %s: contact %.1f m from the site; roof bed %d m, soft bed %d m; dips out %.0f permille, slope %.0f; strength %.2f | soft bed runs %.1f m, ground over the contact %.1f m high if upright, step left at the hard bed\'s top %.1f m, %.0f m2 cut by hand' % (
        name, ground, (sl.lip - sl.zero) / sl.per, sl.thick, sl.soft, sl.dip, sl.slope, sl.strength / 1024, sl.shale, sl.face, sl.left, sl.cut))


def main():
    what, log, name, water = sys.argv[1:5]
    gr = Ground(log, name)
    places = [tuple(map(float, s.split(','))) for s in sys.argv[5:] if ',' in s]
    if what == 'look':
        for x, y in places:
            for ground in GROUNDS:
                sl = Bench(gr, x, y, float(water), ground)
                about(sl, '%s %.0f %.0f' % (name, x, y), ground)
                print('   heights every 2 m from -14 m to 24 m off the contact, over it:', ' '.join('%.1f' % ((sl.high[c] - sl.bed[sl.lip]) / 1000 - sl.top) for c in range(max(0, sl.lip - 28), min(sl.n, sl.lip + 49), 4)))
        return
    (x, y), shots, usual = places[0], [], 0
    for ground in GROUNDS:
        for cell in (CELL, 250):
            sl = Bench(gr, x, y, float(water), ground, cell)
            about(sl, name, '%s, cells of %.2f m' % (ground, cell / 1000))
            usual = usual or sl.strength
            was = sl.seep(0)
            if cell == CELL:
                tell(sl, was, 'before = no seepage')
            f = sl.seep()
            tell(sl, f, 'THE RULE')
            read(sl, f)
            if cell == CELL and ground != 'smooth':
                for g, title in ((was, name + ': ' + ground), (f, 'the rule, 8 rounds')):
                    px = 12
                    img = panel(sl, g, sl.scree if g is f else None, was, title, px)
                    a, top = int((sl.lip / sl.per - 22) * px), ((sl.high[sl.end] - sl.high[sl.lip - 1]) / 1000 + 2.5) * px + 24
                    rows = img[:24] + img[max(24, int(top - 20 * px)):int(top + 14 * px)]
                    shots.append([r[:3 * 44 * px] if k < 24 else r[3 * a:3 * (a + 44 * px)] for k, r in enumerate(rows)])
            if cell == CELL:
                tell(sl, sl.seep(holds=True), 'check: nothing breaks')
            if sl.strength < usual:  # the slope's part reads the shaped ground: what it costs
                tell(sl, sl.seep(usual), 'check: strength as on smooth ground')
                read(sl, sl.seep(usual))
            if not usual and cell == CELL:
                tell(sl, sl.seep(1024), 'check: whole strength all the same')
    save(sys.argv[6], [shots[:2], shots[2:]], ['Lines 1 m up, 5 m across. Grey shale, tan sandstone, pale limestone, brown scree. Pink hatch: rock that went.',
                                             '#6802 seepage on ground shaped by hand, 2D sum, no 3D run. The hill rises to the right.'])


if __name__ == '__main__':
    main()
