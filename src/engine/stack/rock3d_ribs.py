#!/usr/bin/env python3
# (#2516, plan A3, docs/notes/terrain-a3-river.md section 15) The ribs' 2D test: today's rule (whole cells) against one that stores how high the
# rock stands in its cell, on made even slopes of shale alone. Lines and readings are in the page, written before the first run. Offline, changes
# no stored ground. Standard library only.
#   rock3d_ribs.py [processes]
import os
import sys
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rock3d_slice import CELL, Slice, quant, shade  # noqa: E402
from rock3d_wall import DRY, FADE, REACH, STEEP, Wall  # noqa: E402

SHALE, ROUNDS, RIVER = 150, 8, 1000  # hardness; rounds of a step; mm a round: what the made river of section 13 has (its cap)
SLOPES, CUTS = (250, 750, 1500), (100, 300, 1000, 3000)
OFFBEAT = (263, 737, 1471)  # steps between columns that are no whole 1/16 m: a reading beside the lines
PLACES = ((0, 0), (250, 0), (0, 250), (250, 250))  # the grid moved out and up, mm
CREST = {250: 60000, 750: 75000, 1500: 50000}  # where the made valley side ends, mm from the middle line
WEAK = (1100 - SHALE) ** 3 * 1024 // 857375000
LINE, SEEN, EDGE, GREEN, FLAT = 30, 60, 50, 200, 483  # mm; FLAT: 44 degrees over half a metre


def inwards(a, rounds=ROUNDS):  # one row of cells, the rule's own whole numbers: mm inwards
    k = lost = 0
    for _ in range(rounds):
        left = a
        while left > 0:
            wf, need = WEAK * shade(k), CELL - lost
            if left * wf >> 20 < need:
                lost += left * wf >> 20
                break
            left -= ((need << 20) + wf - 1) // wf
            k, lost = k + 1, 0
    return k * CELL + lost


def power(cut):  # the least attack that goes `cut` mm in
    return next(a for a in range(1, 1001) if inwards(a) >= cut)


class Even(Wall):
    def __init__(self, kind, slope=0, shift=(0, 0), bare=True, a=0, flood=16000):
        # kind: 'all' the same attack everywhere; 'edge' the same, ending at one height; 'valley' river bed, slope, flat top; 'cliff' upright, whole cells
        self.cell, self.per, self.shift, self.part, self.bit, self.run, self.bare = CELL, 2, shift, 1, CELL, 4, bare
        self.kind, self.a, self.slope = kind, a, slope
        self.mid = 0 if kind in ('all', 'edge') else 10
        self.n = {'all': 88, 'edge': 88, 'cliff': 80}.get(kind) or CREST[slope] // CELL + 30
        xs = [self.x(c) for c in range(self.n)]
        if kind == 'valley':
            self.high = [98000 + max(0, min(x, CREST[slope]) - 4500) * slope // 1000 for x in xs]
            self.level, self.flood = 100000, 100000 + flood
        elif kind == 'cliff':
            self.high = [100250 + shift[1] + (12000 if c >= 40 else 0) for c in range(self.n)]
            self.level, self.flood = 99000, 100000 + flood
        else:
            self.high = [x * slope // 1000 for x in xs]
            self.level = self.flood = -10**9
        self.water = [self.level] * self.n
        self.z0 = min(self.high) // CELL - 4
        self.nz = max(self.high) // CELL + 6 - self.z0
        self.hard = [[SHALE] * self.n for _ in range(self.nz)]
        self.code = [[(1, SHALE)] * self.n for _ in range(self.nz)]
        self.start = [[h > self.mm(z) for h in self.high] for z in range(self.nz)]
        self.ends = self.high[self.n // 2]  # 'edge': the attack's last height
        steep = [False] * self.n
        for c in range(self.n - 20):
            if self.high[c + 20] - self.high[c] > STEEP:
                steep[c:c + 21] = [True] * 21
        self.steep, self.end = steep, max((c for c in range(self.n) if steep[c]), default=0)
        self.rounds = []  # per round: {pass: sides worked}

    def x(self, c):
        return (c - self.mid) * CELL + self.shift[0]

    def dry(self, c, z):
        if self.kind in ('all', 'edge'):
            return self.a if self.kind == 'all' or self.mm(z) <= self.ends else 0
        if not self.steep[c] or self.mm(z) <= self.water[c] or self.scree[z][c]:
            return 0
        return DRY * min(FADE, (self.end - c) * CELL) // FADE

    def attack(self, c, z, weighted=0):
        return RIVER if (c - self.mid) * CELL <= REACH and self.water[c] < self.mm(z) <= self.flood else 0

    # ---- today's rule, counted ----
    def tally(self, z, sides):
        self.nth[z] = self.nth.get(z, 0) + 1
        self.rounds[-1][self.nth[z]] = self.rounds[-1].get(self.nth[z], 0) + sides

    def wear(self, rock, full, lost, deep, attack):
        self.nth = {}
        self.rounds.append({})
        return super().wear(rock, full, lost, deep, attack)

    def today(self, wall, river):
        self.rounds = []
        f = self.go(wall, river, ROUNDS)
        self.gone = sum(CELL * (self.start[z][c] - self.rock[z][c]) + self.lost[z][c] for z in range(self.nz) for c in range(self.n)) / CELL
        return f

    # ---- the new rule: self.top[z][c], mm of rock standing in the cell ----
    def lower(self, to):  # {(z, c): new top}; what is left of a strip that grows keeps its volume
        was = {}
        for z, c in to:
            for e in (c - 1, c + 1):
                if 0 <= e < self.n and (z, e) not in to and self.lost[z][e]:
                    was[z, e] = self.strip(z, e)
        for (z, c), t in to.items():
            self.top[z][c], self.lost[z][c] = t, 0
            self.rock[z][c] = 2 * t > CELL
            self.full[z][c] = self.rock[z][c] or self.scree[z][c] == CELL
        for (z, e), old in was.items():
            now = self.strip(z, e)
            if 0 < old < now:
                self.lost[z][e] = self.lost[z][e] * old // now

    def strip(self, z, c):  # how high the open side is, against the lower neighbour
        return max(0, self.top[z][c] - min(self.top[z][e] for e in (c - 1, c + 1) if 0 <= e < self.n))

    def loose(self, took):  # [(z, c, mm)] -> whole cells of scree; what is short of one waits in its column
        bits = []
        for z, c, v in sorted(took):
            self.wait[c] += v
            if self.wait[c] >= CELL:
                self.wait[c] -= CELL
                bits.append((z, c, 1))
        return bits

    def far(self, z, c, off):  # steps to the air of the face this step began with, at the strip's own height
        row = self.top0[z]
        for k in range(1, self.n):
            if c - k >= 0 and row[c - k] <= off or c + k < self.n and row[c + k] <= off:
                return k
        return 99

    def wear2(self, attack, back):  # one round; back: the cells worked in the other order
        n, offers, done, took = self.n, {}, set(), []

        def offer(z, c, a, low, d):
            if self.top[z][c] > low and not self.scree[z][c]:
                offers[z, c] = max(offers.get((z, c), (0, 0, 0)), (a, -low, d))
        for z in range(self.nz - 1, -1, -1) if back else range(self.nz):
            for c in range(n - 2, 0, -1) if back else range(1, n - 1):
                if self.top[z][c] == CELL or self.scree[z][c]:
                    continue
                if self.top[z][c - 1] <= self.top[z][c] >= self.top[z][c + 1]:
                    continue
                a = attack(c, z)
                for d in (1, -1):
                    if a:
                        offer(z, c + d, a, self.top[z][c], d)
        self.rounds.append({})
        while offers:
            self.rounds[-1][len(self.rounds[-1]) + 1] = len(offers)
            to, on = {}, []
            for (z, c), (a, low, d) in offers.items():  # reads only the state before this pass
                if (z, c) in done:
                    continue
                t = self.top[z][c]
                wf = WEAK * shade(max(0, self.far(z, c, (t - low) // 2) - 1))
                need = CELL - self.lost[z][c]
                if a * wf >> 20 < need:
                    self.lost[z][c] += a * wf >> 20
                    done.add((z, c))  # once a round, unless its strip is used up and the next one lies open
                    continue
                to[z, c] = -low
                took.append((z, c, t + low))
                left = a - ((need << 20) + wf - 1) // wf
                if left > 0 and 0 < c + d < n - 1:
                    on.append((z, c + d, left, -low, d))
            self.lower(to)
            offers = {}
            for o in on:
                offer(*o)
        return took

    def calm2(self):  # Wall.calm; a cell counts as rock from over half full, a thinner rest without whole rock under it goes too
        while True:
            fell = [(z, c) for z in range(self.nz) for c in range(self.n) if self.full[z][c]]
            lost = [r[:] for r in self.lost]
            self.drop(self.full, lost)
            fell = [(z, c) for z, c in fell if not self.full[z][c]]
            fell += [(z, c) for z in range(1, self.nz) for c in range(self.n) if self.scree[z][c] and not self.full[z][c] and not self.full[z - 1][c]]
            bits, took, to = [], [], {}
            for z, c in sorted(set(fell)):
                if self.scree[z][c]:
                    bits.append((z, c, 1))
                    self.scree[z][c] = 0
                else:
                    took.append((z, c, self.top[z][c]))
                    to[z, c] = 0
            for z in range(1, self.nz):
                for c in range(self.n):
                    if 0 < 2 * self.top[z][c] <= CELL and to.get((z - 1, c), self.top[z - 1][c]) < CELL and not self.scree[z - 1][c] and not self.scree[z][c]:
                        took.append((z, c, self.top[z][c]))
                        to[z, c] = 0
            self.lower(to)
            self.lay(bits + self.loose(took))
            moved = False
            for z in range(self.nz):
                for c in range(self.n):
                    if self.scree[z][c] and not (z + 1 < self.nz and self.scree[z + 1][c]):
                        self.put(z, c, -CELL)
                        if self.settle(c, z) == (c, z):
                            self.put(z, c, CELL)
                            continue
                        moved = True
                        self.lay([(z, c, 1)])
            if not to and not fell and not moved:
                return

    def new(self, wall, river, back=False):
        self.rounds = []
        self.top = [[max(0, min(CELL, h - self.mm(z) + CELL // 2)) for h in self.high] for z in range(self.nz)]
        begin = [r[:] for r in self.top]
        self.rock = [r[:] for r in self.start]
        self.full = [r[:] for r in self.start]
        self.scree = [[0] * self.n for _ in range(self.nz)]
        self.lost = [[0] * self.n for _ in range(self.nz)]
        self.wait = [0] * self.n
        self.fell = self.carried = 0
        for step, attack in ((wall, self.dry), (river, self.attack)):
            self.top0 = [r[:] for r in self.top]
            for _ in range(ROUNDS if step else 0):
                took = self.wear2(attack, back)
                if attack == self.dry:
                    self.lay(self.loose(took))
                self.calm2()
        return self.store2(begin)

    def store2(self, begin):
        n, nz = self.n, self.nz
        now = [[self.top[z][c] - self.strip(z, c) * self.lost[z][c] // CELL for c in range(n)] for z in range(nz)]
        self.gone = sum(begin[z][c] - now[z][c] for z in range(nz) for c in range(n)) / CELL
        d = [[(self.scree[z][c] or now[z][c]) - begin[z][c] for c in range(n)] for z in range(nz)]
        tall = [sum(self.top[z][c] for z in range(nz)) for c in range(n)]
        was = [sum(begin[z][c] for z in range(nz)) for c in range(n)]  # at an old wall's foot the new tops are level, and today's spreading still reaches there
        high = [sum(now[z][c] for z in range(nz)) + self.mm(0) - CELL // 2 for c in range(n)]
        odd = [any(self.scree[z][c] for z in range(nz)) or any(self.top[z][c] and self.top[z - 1][c] < CELL for z in range(1, nz)) for c in range(n)]  # scree, or a hollow under the top
        self.mix = []  # of CELL: 0 the top written directly, CELL as today
        for c in range(n):
            most = max(max(abs(tall[e + 1] - tall[e]), abs(was[e + 1] - was[e])) for e in range(max(0, c - 2), min(n - 1, c + 2)))
            self.mix.append(CELL if any(odd[max(0, c - 1):c + 2]) else max(0, min(CELL, most - CELL)))
        out = []
        for z in range(nz):
            row = []
            for c in range(n):
                m = sum(4 * d[z + w][c + u] * (2 - abs(u)) * (2 - abs(w)) for w in (-1, 0, 1) for u in (-1, 0, 1) if 0 <= z + w < nz and 0 <= c + u < n)
                old, direct = max(-CELL, min(CELL, self.high[c] - self.mm(z))) + m // 32, max(-CELL, min(CELL, high[c] - self.mm(z)))
                row.append(quant((old * self.mix[c] + direct * (CELL - self.mix[c])) // CELL))
            out.append(row)
        return out

    # ---- reading ----
    def mms(self, f):  # the stored surface, mm
        return [v * 1000 for v in self.tops(f)]

    def sides(self):  # per round: open at its start, worked in all, passes
        r = self.rounds
        return sum(v.get(1, 0) for v in r) / len(r), sum(sum(v.values()) for v in r) / max(.001, self.gone), sum(map(len, r)) / len(r), max(map(len, r))


def ripple(off, lo, hi, pick=None):  # {column: mm} or list; root mean square less the own mean over 4 m (9 columns, all inside lo..hi)
    v = [(off[c] - sum(off[c - 4:c + 5]) / 9) ** 2 for c in range(lo + 4, hi - 3) if pick is None or pick(c)]
    return (sum(v) / len(v)) ** .5 if v else None


def num(v):
    return '-' if v is None else '%.1f' % v


def same(job):  # line 5
    what, args, wall, river = job
    a, b, c = Even(*args), Even(*args), Even(*args)
    f, back = b.new(wall, river), c.new(wall, river, True)
    turned = f == back and b.top == c.top and b.lost == c.lost and b.scree == c.scree
    old, more = None, ''
    if args[0] == 'cliff':
        g = a.today(wall, river)
        old = g == f
        if not args[3]:  # the line is the wall's alone. Scree can leave a one-cell step at its top, where the design writes the top directly: the wear must be the same, the samples are counted
            old = a.lost == b.lost and a.scree == b.scree and [[v * CELL for v in row] for row in a.rock] == b.top
            more = ', wear only; %d stored samples differ' % sum(p != q for u, v in zip(f, g) for p, q in zip(u, v))
    return '%-44s %s| forwards and backwards %s (worn %.0f cells, scree lying %d)' % (
        what, '' if old is None else 'as today\'s rule: %s%s ' % ('same' if old else 'DIFFERENT', more), 'same' if turned else 'DIFFERENT', b.gone, sum(map(sum, b.scree)) // CELL), old is not False and turned


def plain(job):  # lines 0 and 1, and the counts
    slope, cut, place = job
    a = power(cut)
    deep, out = inwards(a), [job, a, inwards(a)]
    for rule in ('today', 'new'):
        sl = Even('all', slope, place, True, a)
        t = sl.mms(getattr(sl, rule)(True, False))
        off = [t[c] - sl.high[c] + slope * deep / 1000 for c in range(sl.n)]
        lo, hi = 20, sl.n - 21
        parts = [ripple(off, lo, hi, p) for p in ((lambda c: sl.mix[c] == 0), (lambda c: 0 < sl.mix[c] < CELL), (lambda c: sl.mix[c] == CELL))] if rule == 'new' else None
        out.append((ripple(off, lo, hi), sum(off[lo:hi + 1]) / (hi - lo + 1), sl.sides(), parts))
    return out


def edge(job):  # line 4
    slope, cut, place = job
    a = power(cut)
    deep, out = inwards(a), [job]
    for rule in ('today', 'new'):
        sl = Even('edge', slope, place, True, a)
        t = sl.mms(getattr(sl, rule)(True, False))
        mid = sl.n // 2
        out.append(max(t[c + 1] - t[c] for c in range(mid - 4, mid + deep // CELL + 6)) - slope * CELL / 1000 - slope * deep / 1000)
    return out


def valley(job):  # line 2, and by part: (wall, river) steps
    slope, place, wall, river, rule = job
    dry, wet = inwards(DRY) if wall else 0, inwards(RIVER) if river else 0
    t, got = [], {}
    for bare in (False, True):
        sl = Even('valley', slope, place, bare)
        t.append(sl.mms(getattr(sl, rule)(wall, river)))
        if not bare:
            lying = [any(sl.scree[z][c] for z in range(sl.nz)) for c in range(sl.n)]
    x1, x2 = (4500 + (v - 98000) * 1000 // slope for v in (sl.level, sl.flood))

    def cols(lo, hi):
        return -(-(lo - sl.shift[0]) // CELL) + sl.mid, (hi - sl.shift[0]) // CELL + sl.mid
    deep = dry + wet
    if river:
        got['foot'] = (*cols(x1 + deep + 1000, min(x2, REACH) + deep - 1000), deep)
    if wall:
        got['slope'] = (*cols(x2 + deep + 2000, sl.x(sl.end) - FADE - 1000), dry)
    out = {}
    for part, (lo, hi, d) in got.items():
        off = [[v - h + slope * d / 1000 for v, h in zip(s, sl.high)] for s in t]
        out[part] = (ripple(off[0], lo, hi), ripple(off[1], lo, hi), ripple([p - q for p, q in zip(*off)], lo, hi), sum(lying[lo:hi + 1]), hi - lo + 1)
    return job, out


def fringe(job):  # line 3: the wall step's upper end
    slope, place, bare, rule = job
    sl = Even('valley', slope, place, bare)
    was = sl.mms(sl.stored(sl.start, sl.start, [[0] * sl.n for _ in range(sl.nz)]))
    now = sl.mms(getattr(sl, rule)(True, False))
    loss = [p - q for p, q in zip(was, now)]
    over = [loss[c] > GREEN for c in range(sl.end - 20, min(sl.n, sl.end + 7))]
    crest = next(c for c in range(sl.n) if sl.x(c) >= CREST[slope]) - 1
    foot = next(c for c in range(sl.n) if sl.high[c] > sl.flood) + inwards(DRY) // CELL + 4
    flat = [c for c in range(foot if bare else sl.end - 20, crest) if (loss[c] > 0 or loss[c + 1] > 0) and now[c + 1] - now[c] < FLAT]
    return job, over[0], sum(p != q for p, q in zip(over, over[1:])), len(flat)


def main():
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 6) as pool:
        def go(work, jobs):
            return pool.imap(work, jobs, 1)
        met = {}
        jobs = [('cliff, %s, %s, moved up %d' % ('no scree' if b else 'scree', 'wall and river' if w and fl > 0 else 'wall' if w else 'river', p[1]), ('cliff', 0, p, b, 0, fl), w, fl > 0)
                for b in (True, False) for fl in (5000, -500) for p, w in (((0, 0), True), ((0, 250), True), ((0, 0), False)) if w or fl > 0]
        jobs += [('valley %.2f, wall and river, scree' % (s / 1000), ('valley', s, (250, 250), False), True, True) for s in SLOPES]
        jobs += [('even %.2f' % (s / 1000), ('all', s, (250, 0), True, power(1000)), True, False) for s in SLOPES]
        print('LINE 5: same bytes')
        rows = list(go(same, jobs))
        for text, ok in rows:
            print('  ' + text)
        met[5] = all(ok for _, ok in rows)
        print('LINE 5 %s' % ('met' if met[5] else 'MISSED: a fault in the code, nothing else is read'), flush=True)
        if not met[5]:
            return 1

        print('\nLINES 0 AND 1: even slope, no scree, mm. Ripple at the four places of the grid; off the exact slope in the mean; new rule by part: written directly | blend | as today')
        rows = list(go(plain, [(s, c, p) for s in SLOPES for c in CUTS for p in PLACES]))
        for k in range(0, len(rows), 4):
            four = rows[k:k + 4]
            (slope, cut, _), a, deep = four[0][:3]
            for i, rule in ((3, 'today'), (4, 'new')):
                print('  %.2f cut %4d (attack %3d, %4d in) %-5s ripple %s | worst %s | mean off %s%s' % (
                    slope / 1000, cut, a, deep, rule, ' '.join(num(r[i][0]) for r in four), num(max(r[i][0] for r in four)), ' '.join('%+.0f' % r[i][1] for r in four),
                    '' if i == 3 else ' | parts ' + '; '.join(' | '.join(num(v) for v in r[i][3]) for r in four)))
            if (slope, cut) == (250, 1000):
                mid = sorted(r[3][0] for r in four)
                met[0] = (mid[1] + mid[2]) / 2 >= SEEN
                print('  LINE 0: today\'s rule %.1f mm in the middle: %s' % ((mid[1] + mid[2]) / 2, 'met' if met[0] else 'MISSED, the test says nothing'))
        met[1] = all(r[4][0] <= LINE for r in rows)
        print('LINE 1 %s: worst %.1f mm; %d of %d cases over' % ('met' if met[1] else 'MISSED', max(r[4][0] for r in rows), sum(r[4][0] > LINE for r in rows), len(rows)), flush=True)
        print('\nCOUNTS (place 0 0): open sides at a round\'s start | sides worked per cell of rock worn | passes a round, mean and most')
        for r in rows:
            if r[0][2] == (0, 0):
                print('  %.2f cut %4d  ' % (r[0][0] / 1000, r[0][1]) + '   '.join('%s %.0f | %.1f | %.1f, %d' % (rule, *r[i][2]) for i, rule in ((3, 'today'), (4, 'new'))))
        print('\nBESIDE THE LINES: slopes whose steps are no whole 1/16 m, worst of the four places, mm')
        beat = list(go(plain, [(s, c, p) for s in OFFBEAT for c in CUTS for p in PLACES]))
        for k in range(0, len(beat), 4):
            print('  %.3f cut %4d: today %s, new %s' % (beat[k][0][0] / 1000, beat[k][0][1], *(num(max(r[i][0] for r in beat[k:k + 4])) for i in (3, 4))), flush=True)

        print('\nLINE 2 AND BY PART: made valley, mm. Ripple with scree | without | of the difference | columns with scree, of | share of the ripple\'s square that is scree')
        jobs = [(s, p, w, r, rule) for s, w, r in ((750, True, False), (1500, True, False), (250, False, True), (750, True, True), (1500, True, True)) for rule in ('today', 'new') for p in PLACES]
        worst = []
        for (slope, place, wall, river, rule), parts in go(valley, jobs):
            for part, (a, b, d, lies, cols) in parts.items():
                print('  %.2f %-14s %-5s %-9s %-5s %s | %s | %s | %d of %d | %s' % (
                    slope / 1000, 'wall and river' if wall and river else 'wall' if wall else 'river', rule, '%d %d' % place, part, num(a), num(b), num(d), lies, cols, '%.0f %%' % (100 * (1 - b * b / a / a)) if a else '-'), flush=True)
                if (slope, wall, river, rule, part) == (750, True, False, 'new', 'slope'):
                    worst.append(d)
        met[2] = max(worst) <= LINE
        print('LINE 2 %s: worst %.1f mm' % ('met' if met[2] else 'MISSED', max(worst)), flush=True)

        print('\nLINE 3: dry wear fading out. Times the loss passes 0.2 m; spots under 44 degrees (1.5 only)')
        ok = []
        for (slope, place, bare, rule), first, times, flat in go(fringe, [(s, p, b, rule) for s in (750, 1500) for b in (True, False) for rule in ('today', 'new') for p in PLACES]):
            print('  %.2f %-8s %-5s %-9s passes %d%s%s' % (slope / 1000, 'no scree' if bare else 'scree', rule, '%d %d' % place, times, '' if first else ' (starts under 0.2 m)', ', flat spots %d' % flat if slope == 1500 else ''))
            if rule == 'new':
                ok.append(first and times == 1 and (slope != 1500 or not flat))
        met[3] = all(ok)
        print('LINE 3 %s: %d of %d cases' % ('met' if met[3] else 'MISSED', sum(ok), len(ok)), flush=True)

        print('\nLINE 4: the attack ends at one height. Step over the exact shape\'s, mm, at the four places')
        rows = list(go(edge, [(s, c, p) for s in SLOPES for c in CUTS for p in PLACES]))
        for k in range(0, len(rows), 4):
            print('  %.2f cut %4d: today %s | new %s' % (rows[k][0][0] / 1000, rows[k][0][1], *(' '.join('%+.0f' % r[i] for r in rows[k:k + 4]) for i in (1, 2))))
        met[4] = all(r[2] <= EDGE for r in rows)
        print('LINE 4 %s: worst %+.0f mm' % ('met' if met[4] else 'MISSED', max(r[2] for r in rows)))
        print('\n' + ', '.join('%d %s' % (k, 'met' if met[k] else 'MISSED') for k in sorted(met)))
    return 0


if __name__ == '__main__':
    sys.exit(main())
