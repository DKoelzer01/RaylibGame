#!/usr/bin/env python3
# (#2516, plan A3, docs/notes/terrain-a3-river.md) The rises of the still river's bed, sorted into pools and sills, which layer makes
# the sills, and the cure by cutting them. Read from stored fields only; nothing here changes ground. Called by rock3d_levels.py.
# The bed is the lowest ground on 13 points across, every 10 m. Going downstream, over the whole river tree, the bed's excess is its
# height over the lowest bed upstream (a lake starts anew at its level). A rise is a connected stretch with an excess over 0.10 m, its
# height the largest excess, its crest the place of that. Pool: height up to the water depth at the crest (course10.deep); sill: more.
import heapq
import math

from rock3d_contacts import Fld, River
from rock3d_held import Held

OVER = 100  # mm: less is no rise


def sills(folder, name, places, spans, pond, lake, wet, ground, flood, dry):
    deep = Fld(folder, 'course10.deep')
    stages = [('slopes10 (ground before the channel)', Fld(folder, 'slopes10.height')), ('course10', Fld(folder, 'course10.height')),
              ('fine10 (fine erosion)', Fld(folder, 'fine10.height')), ('weather5 (weathering cut)', ground)]
    n = len(places)
    after = [None] * n
    order = []  # upstream first: the stems that join stand behind the one they join
    for first, end, join in reversed(spans):
        order += range(first, end)
        for p in range(first, end - 1):
            after[p] = p + 1
        after[end - 1] = join

    across, depth, width = [None] * n, [0] * n, [0] * n
    for first, end, _ in spans:
        line = [(p[0], p[1]) for p in places[first:end]]
        for i, (x, y) in enumerate(line):
            ux, uy = River.along(line, i) if len(line) > 1 else (1.0, 0.0)
            pts = across[first + i] = [(x - uy * q, y + ux * q) for q in range(-6, 7)]
            depth[first + i] = max(deep.lin(a, b) for a, b in pts)
            width[first + i] = 2 * max(max(0, -wet.lin(a, b)) for a, b in pts) / 1000
        for p in range(first + 1, end):  # where the traced line misses the channel: as the place above
            depth[p] = depth[p] or depth[p - 1]
            width[p] = width[p] or width[p - 1]

    held = Held(folder)

    def lows(new):  # lowest bed upstream and where it lies; new: a lake restarts it only where the 10 m ground holds it
        low, below, excess = [None] * n, [None] * n, [0] * n
        for p in order:
            x, y = places[p][0], places[p][1]
            z = places[p][9]
            wetlake = lake.at(round(x / 25), round(y / 25)) > 500
            ci, cj = math.floor((x + 12) / 25), math.floor((y + 12) / 25)
            near = [(ci + u, cj + v) for u in (-1, 0, 1) for v in (-1, 0, 1) if (ci + u, cj + v) in pond]
            top = max(near, key=pond.__getitem__, default=None)
            at = None if top is None else pond[top]
            if new and wetlake:  # the lowest ground across, and what the 10 m ground holds there
                q = min(across[p], key=lambda a: ground.lin(*a))
                g = held.id.get(top)
                wetlake = g is not None and held.holds(g) and min(at, held.at(*q)) > z
                at = min(at, held.at(*q)) if wetlake else at
            here = (z, p)
            if wetlake:
                here = (z if at is None else at, p)
                low[p], below[p] = here
            elif low[p] is None or z <= low[p]:
                low[p], below[p] = here
            excess[p] = 0 if wetlake or z <= 0 else z - low[p]
            a = after[p]
            if a is not None and (low[a] is None or low[p] < low[a]):
                low[a], below[a] = low[p], below[p]
        return low, below, excess

    low, below, excess = lows(True)
    was = lows(False)[2]
    print('R3 %s LAKEPLACES: %.2f km of the traced line restart at a lake before, %.2f km now' % (name, sum(lake.at(round(p[0] / 25), round(p[1] / 25)) > 500 for p in places) * 0.01,
          sum(lake.at(round(p[0] / 25), round(p[1] / 25)) > 500 and excess[i] == 0 and below[i] == i for i, p in enumerate(places)) * 0.01))
    old30(name, places, after, was, excess, depth)

    root = list(range(n))

    def find(p):
        while root[p] != p:
            root[p] = root[root[p]]
            p = root[p]
        return p

    for p in range(n):
        a = after[p]
        if a is not None and excess[p] > OVER and excess[a] > OVER:
            root[find(p)] = find(a)
    rises = {}
    for p in range(n):
        if excess[p] > OVER:
            rises.setdefault(find(p), []).append(p)

    def q(v, s):
        v = sorted(v)
        return v[int((len(v) - 1) * s)] if v else 0.0

    total = sum(map(len, rises.values())) * 0.01
    print('R3 %s sills: %d rises on %.1f km of %.1f (bed over the lowest bed upstream by more than 0.10 m); water depth at a crest median %.2f m' % (
        name, len(rises), total, n * 0.01, q([depth[max(v, key=excess.__getitem__)] / 1000 for v in rises.values()], 0.5)))

    def bed(field, p):
        return min(field.lin(a, b) for a, b in across[p])

    def sampled(x, y):  # the export's 2 m nodes of the last ground, and between them
        i, j = math.floor(x / 2), math.floor(y / 2)
        u, v = x / 2 - i, y / 2 - j
        g = lambda a, b: ground.lin(a * 2, b * 2)
        return (g(i, j) * (1 - u) + g(i + 1, j) * u) * (1 - v) + (g(i, j + 1) * (1 - u) + g(i + 1, j + 1) * u) * v

    for times in (0.5, 1, 2):  # the Planner's "about the depth", and how much hangs on it
        big = [v for v in rises.values() if max(excess[p] for p in v) > times * max(depth[p] for p in [max(v, key=excess.__getitem__)])]
        heights = [max(excess[p] for p in v) / 1000 for v in big]
        print('R3 %s sills, pool up to %g x depth: %d pools on %.1f km; %d sills on %.1f km, height median %.2f, 95 %% %.2f, worst %.2f m' % (
            name, times, len(rises) - len(big), total - sum(map(len, big)) * 0.01, len(big), sum(map(len, big)) * 0.01, q(heights, 0.5), q(heights, 0.95), q(heights, 1.0)))

    big = [v for v in rises.values() if max(excess[p] for p in v) > depth[max(v, key=excess.__getitem__)]]
    names = [s[0] for s in stages] + ['export sampling (2 m)']
    deepest(folder, name, places, after, big, excess, below, depth, stages, bed, sampled, across, names)
    makers, length, gain, first = [0] * 5, [0] * 5, [[] for _ in range(5)], [0] * 5
    for v in big:
        c = max(v, key=excess.__getitem__)
        b = below[c]
        h = [bed(f, c) - bed(f, b) for _, f in stages]
        h.append(min(sampled(*a) for a in across[c]) - min(sampled(*a) for a in across[b]))
        add = [h[0]] + [h[i] - h[i - 1] for i in range(1, 5)]
        m = max(range(5), key=add.__getitem__)
        makers[m] += 1
        length[m] += len(v)
        for i in range(5):
            gain[i].append(add[i] / 1000)
        at = next((i for i in range(5) if h[i] > depth[c]), None)
        if at is not None:
            first[at] += 1
    for i, what in enumerate(names):
        print('R3 %s sill maker %s: largest part in %d sills (%.1f km); first over the depth here in %d; adds median %.2f, mean %.2f m' % (
            name, what, makers[i], length[i] * 0.01, first[i], q(gain[i], 0.5), sum(gain[i]) / max(1, len(gain[i]))))

    def rising(value):  # the never-rising level of section 9, from values by place
        flat = [None] * n
        for start, end, join in spans:
            top = None if join is None else flat[join]
            for p in range(end - 1, start - 1, -1):
                if value[p] is not None and (top is None or value[p] > top):
                    top = value[p]
                flat[p] = top
        return flat

    # A third reading without the export's own level (ground plus half the weathering cut, which rises and falls by itself): the water
    # stands one depth over the bed, so only the bed's rises move it. Raising is counted by it too.
    readings = (('levels read as the rule reads them', 2, [p[2] for p in places]), ('levels at the lowest ground across', 7, [p[7] for p in places]),
                ('bed plus one water depth', 7, [p[9] + depth[i] if p[9] > 0 else None for i, p in enumerate(places)]))

    def flooded(slot, values):
        at, under = flood_of(places, flood, slot, values)
        return {c for c in at if under(c, at[c]) and dry(c)}

    was = [flooded(a, values) for _, a, values in readings]
    what, a, values = readings[2]
    now = flooded(a, rising(values))
    print('R3 %s RAISE the water, %s: %.1f ha more dry land under water than with that level as it stands' % (name, what, len(now - was[2]) * 25 / 1e4))
    channel_of = {p for v in big for p in v}
    for what, allow in (('to a falling bed', 0), ('down to one water depth over the pool', 1)):
        cut = [0] * n
        for v in big:
            c = max(v, key=excess.__getitem__)
            for p in v:
                cut[p] = max(0, excess[p] - allow * depth[c])
        done = [p for p in channel_of if cut[p] > OVER]
        print('R3 %s CUT sills %s: %.1f km touched; cut depth median %.2f, 95 %% %.2f, max %.2f m; %.0f thousand m3 (channel width only)' % (
            name, what, len(done) * 0.01, q([cut[p] / 1000 for p in done], 0.5), q([cut[p] / 1000 for p in done], 0.95), q([cut[p] / 1000 for p in done], 1.0),
            sum(cut[p] / 1000 * width[p] * 10 for p in done) / 1000))
        for (reading, a, values), before in zip(readings, was):
            now = flooded(a, rising([None if v is None else v - cut[i] for i, v in enumerate(values)]))
            print('R3 %s CUT %s, pools left to the never-rising level, %s: %.1f ha more dry land under water than today, %.1f ha under today only' % (
                name, what, reading, len(now - before) * 25 / 1e4, len(before - now) * 25 / 1e4))


def old30(name, places, after, was, excess, depth):  # the ten deepest sills of the old rule, and their cut under the new one
    root = list(range(len(places)))

    def find(p):
        while root[p] != p:
            root[p] = root[root[p]]
            p = root[p]
        return p

    for p in range(len(places)):
        a = after[p]
        if a is not None and was[p] > OVER and was[a] > OVER:
            root[find(p)] = find(a)
    rises = {}
    for p in range(len(places)):
        if was[p] > OVER:
            rises.setdefault(find(p), []).append(p)
    big = [v for v in rises.values() if max(was[p] for p in v) > depth[max(v, key=was.__getitem__)]]
    for rank, v in enumerate(sorted(big, key=lambda v: -max(was[p] for p in v))[:10]):
        c = max(v, key=was.__getitem__)
        print('R3 %s OLD %d: at %.0f %.0f: was %.2f m, now %.2f m there; most on the old stretch now %.2f m; depth %.2f' % (
            name, rank + 1, places[c][0], places[c][1], was[c] / 1000, excess[c] / 1000, max(excess[p] for p in v) / 1000, depth[c] / 1000))


def deepest(folder, name, places, after, big, excess, below, depth, stages, bed, sampled, across, names):
    # (#6809 step 1, print only) the ten deepest cuts to a falling bed: place, layer, 25 m heights, a mechanical gorge/fault label
    area, high, lake = (Fld(folder, 'rivers25.' + f) for f in ('area', 'height', 'lake'))

    def node(x, y):  # the nearest 25 m node drawn as a river within 150 m: (distance m, i, j), else the node of the place
        ci, cj = round(x / 25), round(y / 25)
        near = [(math.hypot(i * 25 - x, j * 25 - y), i, j) for i in range(ci - 6, ci + 7) for j in range(cj - 6, cj + 7) if area.at(i, j) >= 1000]
        return min(near) if near else (999.0, ci, cj)

    def h25(i, j):  # the 25 m drainage height (ground plus lake), m
        return (high.at(i, j) + max(0, lake.at(i, j))) / 1000

    for rank, v in enumerate(sorted(big, key=lambda v: -max(excess[p] for p in v))[:10]):
        c = max(v, key=excess.__getitem__)
        b = below[c]
        h = [bed(f, c) - bed(f, b) for _, f in stages]
        h.append(min(sampled(*a) for a in across[c]) - min(sampled(*a) for a in across[b]))
        add = [h[0]] + [h[i] - h[i - 1] for i in range(1, 5)]
        m = max(range(5), key=add.__getitem__)
        x, y = places[c][0], places[c][1]
        d, i, j = node(x, y)
        _, bi, bj = node(places[b][0], places[b][1])
        down = c
        for _ in range(10):
            down = after[down] if after[down] is not None else down
        _, di, dj = node(places[down][0], places[down][1])
        # across the flow: the 25 m heights 100 m to each side
        ux, uy = places[down][0] - x, places[down][1] - y
        ln = math.hypot(ux, uy) or 1.0
        sides = [h25(round((x - s * uy / ln * 100) / 25), round((y + s * ux / ln * 100) / 25)) for s in (1, -1)]
        cut = excess[c] / 1000
        if m != 0:
            label = 'fault: ' + names[m].split(' ')[0]
        elif d > 37:
            label = 'fault: laid course %.0f m off the 25 m line' % d
        elif h25(i, j) - h25(bi, bj) > 0.1:
            label = 'fault: the 25 m drainage heights rise here too'
        elif min(sides) - h25(i, j) >= cut / 2:
            label = 'gorge candidate'
        else:
            label = 'fault: slopes10 ridge the 25 m heights do not show'
        print('R3 %s DEEP %d: %.2f m at %.0f %.0f, %.0f m long, %.1f km2, layer %s (adds %.2f m); 10 m bed upstream low %.2f, here %.2f; 25 m heights upstream low %.2f, here %.2f, 100 m down %.2f, sides at 100 m %.2f / %.2f; %.0f m from the 25 m line; %s' % (
            name, rank + 1, cut, x, y, len(v) * 10, area.at(i, j) / 1000, names[m].split(' ')[0], add[m] / 1000,
            places[b][9] / 1000, places[c][9] / 1000, h25(bi, bj), h25(i, j), h25(di, dj), sides[0], sides[1], d, label))
        corridor(name, rank + 1, places, after, c, b, cut, stages, bed, across, d, lake)


def flood_of(places, flood, slot, values):  # flood() reads its levels from the places: lend it these
    kept = [p[slot] for p in places]
    for p, v in zip(places, values):
        p[slot] = v
    at = flood(slot)
    for p, v in zip(places, kept):
        p[slot] = v
    return at, flood.under


def corridor(name, rank, places, after, c, b, cut, stages, bed, across, off25, lake):
    # (#6809 corridor check, print only) the lowest possible highest point of a path through the 10 m lattice near the laid line
    ground, slopes = stages[-1][1], stages[0][1]
    donor = {}
    for p, a in enumerate(after):
        if a is not None and (a not in donor or p == a - 1):
            donor[a] = p

    def walk(p, step, count):
        out = []
        for _ in range(count):
            p = step(p)
            if p is None:
                break
            out.append(p)
        return out

    def path(field, reach, wide, fromlow=False, snap=30):
        up, down = walk(c, donor.get, reach // 10), walk(c, lambda p: after[p], reach // 10)
        line = up[::-1] + [c] + down
        nodes = {}
        for p in line:
            x, y = places[p][0], places[p][1]
            for i in range(int((x - wide) // 10), int((x + wide) // 10) + 2):
                for j in range(int((y - wide) // 10), int((y + wide) // 10) + 2):
                    d = math.hypot(i * 10 - x, j * 10 - y)
                    if d <= wide and d < nodes.get((i, j), 1e9):
                        nodes[(i, j)] = d
        h = {n: field.lin(n[0] * 10, n[1] * 10) for n in nodes}

        def end(p):  # the lowest node within 30 m of the line's end
            x, y = places[p][0], places[p][1]
            return min((n for n in nodes if math.hypot(n[0] * 10 - x, n[1] * 10 - y) <= snap), key=h.__getitem__)

        first = min(up + [c], key=lambda p: bed(field, p)) if fromlow else line[0]  # from the line's lowest bed upstream
        s, t = end(first), end(line[-1])
        best, back, heap = {s: h[s]}, {}, [(h[s], 0, s)]
        while heap:
            top, steps, n = heapq.heappop(heap)
            if n == t:
                break
            for u in (-1, 0, 1):
                for w in (-1, 0, 1):
                    m = n[0] + u, n[1] + w
                    if (u or w) and m in h and max(top, h[m]) < best.get(m, 1e18):
                        best[m], back[m] = max(top, h[m]), n
                        heapq.heappush(heap, (best[m], steps + 1, m))
        way = [t]
        while way[-1] != s:
            way.append(back[way[-1]])
        return best[t], max(nodes[n] for n in way), first, line

    here = bed(ground, c)
    out = []
    for reach, wide in ((150, 100), (150, 50), (150, 150), (300, 100), (600, 100), (1500, 100)):
        top, off, _, line = path(ground, reach, wide)
        out.append((reach, wide, top, off, (here - top) / 1000 / cut, bed(ground, line[0]), bed(ground, line[-1])))
    r = out[0]
    print('R3 %s CORR %d: %.2f m at %.0f %.0f; bed here %.2f, ends up %.2f down %.2f; lowest highest point %.2f (150/100), saves %.2f of the cut, path up to %.0f m off the line; ' % (
        name, rank, cut, places[c][0], places[c][1], here / 1000, r[5] / 1000, r[6] / 1000, r[2] / 1000, r[4], r[3]) +
        'other reach/width saves: ' + ', '.join('%d/%d %.2f' % (a, w, f) for a, w, _, _, f, _, _ in out[1:]))
    stagebed = ', '.join('%s %.2f/%.2f' % (what.split(' ')[0], bed(f, b) / 1000, bed(f, c) / 1000) for what, f in stages)
    top, off, _, line = path(slopes, 150, 100)
    print('R3 %s CAUSE %d: upstream low is %.0f m away at %.0f %.0f; bed low/here by stage: %s; slopes10 minimax %.2f vs its line bed here %.2f (path %.0f m off); line %.0f m from the 25 m line' % (
        name, rank, math.hypot(places[b][0] - places[c][0], places[b][1] - places[c][1]), places[b][0], places[b][1], stagebed, top / 1000, bed(slopes, c) / 1000, off, off25))
    prof = walk(c, donor.get, 20)[::-1] + [c] + walk(c, lambda p: after[p], 20)
    print('R3 %s PROF %d (every 40 m, here at *): ' % (name, rank) + ' '.join('%s%.1f/%.1f/%.1f' % (
        '*' if p == c else '', bed(slopes, p) / 1000, bed(stages[1][1], p) / 1000, bed(ground, p) / 1000) for k, p in enumerate(prof) if (k - prof.index(c)) % 4 == 0))

    at = lambda p: lake.at(round(places[p][0] / 25), round(places[p][1] / 25))
    low = bed(ground, c) - cut * 1000  # what the cut is measured from: the 10 m bed upstream, or a 25 m lake's level
    for reach, wide in ((150, 100), (150, 50), (150, 150), (100, 100), (300, 100), (600, 100)):
        top, off, first, _ = path(ground, reach, wide, True)
        print('R3 %s LOW %d %d/%d: saves %.2f of the cut (path top %.2f, from bed %.2f, 10 m rise from there %.2f m, path %.0f m off); cut measured from %.2f, upstream low bed %.2f, lake depth there %.2f m' % (
            name, rank, reach, wide, (here - top) / 1000 / cut, top / 1000, bed(ground, first) / 1000, (here - bed(ground, first)) / 1000, off, low / 1000, bed(ground, b) / 1000, max(0, at(b)) / 1000))

    for snap in (8, 15):  # the ends held nearer the line
        a, b_ = path(ground, 150, 100, False, snap), path(ground, 150, 100, True, snap)
        print('R3 %s SNAP %d %d m: saves %.2f of the cut from 150 m up, %.2f from the lowest bed' % (name, rank, snap, (here - a[0]) / 1000 / cut, (here - b_[0]) / 1000 / cut))
