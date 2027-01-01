#!/usr/bin/env python3
# (#2516, plan A3, docs/notes/terrain-a3-river.md) One never-rising level, counted on all still rivers of a world from its stored
# fields (stacksim --out): how much of the river "the highest stored level from here downstream" raises, by how much, and how much
# dry land that would put under water. Nothing here changes ground. Standard library only.
#   rock3d_levels.py <folder of .fld files> <name>
# The stored level of the still river, as export.h SampleGrid writes it: in the laid channel (course10.water < 0) the ground
# (weather5.height) plus half of what weathering cut there (weather5.wear), none where it cut 0.30 m or less; in and beside a lake
# the lake's level. A river's place has the highest of these on 13 points across, as rock3d_river.h reads it. Left out: the export's
# carrying of a level a few nodes out over low ground.
import heapq
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rock3d_contacts import Fld, River  # noqa: E402

CELL = 5        # m: the flood's grid
FAR = 200       # m: as far from the channel as the flood is followed
LEAST = 1000    # 1000 m2: course10's min_area, what is drawn as a river


def main():
    folder, name = sys.argv[1:3]
    area, down, high, lake = (Fld(folder, 'rivers25.' + f) for f in ('area', 'down', 'height', 'lake'))
    wet, ground, wear = Fld(folder, 'course10.water'), Fld(folder, 'weather5.height'), Fld(folder, 'weather5.wear')
    W, H = area.w, area.h

    # lakes, as the export makes them: one level (the median) for connected 25 m nodes over 0.5 m deep
    pond, seen = {}, bytearray(W * H)
    for k in range(W * H):
        if seen[k] or lake.v[k] <= 500:
            continue
        q, seen[k] = [k], 1
        for n in q:
            i, j = n % W, n // W
            for a, b in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1)):
                m = b * W + a
                if 0 <= a < W and 0 <= b < H and not seen[m] and lake.v[m] > 500:
                    seen[m] = 1
                    q.append(m)
        v = sorted(high.v[n] + lake.v[n] for n in q)[len(q) // 2]
        for n in q:
            pond[(n % W, n // W)] = v

    def level(x, y):  # mm, or None
        z = ground.lin(x, y)
        if z <= 0:
            return None
        ci, cj = math.floor((x + 12) / 25), math.floor((y + 12) / 25)
        at = max((pond[(ci + u, cj + v)] for u in (-1, 0, 1) for v in (-1, 0, 1) if (ci + u, cj + v) in pond), default=None)
        if at is not None and at > z:
            return at
        if wet.lin(x, y) < 0:
            cut = max(0, -wear.lin(x, y))
            if cut > 300:
                return z + cut / 2
        return None

    # the river tree: nodes of 25 m that are drawn as a river, cut into stems (the largest donor goes on)
    def down_of(k):
        d = down.v[k]
        return -1 if d < 0 else k + (d // 3 - 1) * W + d % 3 - 1

    river = {k for k in range(W * H) if area.v[k] >= LEAST and down.v[k] >= 0 and high.v[k] > 0}
    main_donor = {}
    for k in river:
        n = down_of(k)
        if n in river and (n not in main_donor or (area.v[k], -k) > (area.v[main_donor[n]], -main_donor[n])):
            main_donor[n] = k
    stems = []  # (nodes from the head down, the node of another stem it joins or None)
    for head in sorted(river - set(main_donor)):
        chain = [head]
        while True:
            n = down_of(chain[-1])
            if n < 0:
                stems.append((chain, None))
                break
            if n not in river:
                chain.append(n)  # into the sea or a hollow
                stems.append((chain, None))
                break
            if main_donor[n] != chain[-1]:
                stems.append((chain + [n], n))
                break
            chain.append(n)

    helper = River.__new__(River)
    helper.wet = wet

    def trace(chain):  # the middle of the drawn channel, every 10 m, from the head down
        out = []
        for a in range(0, max(1, len(chain) - 1), 30):
            part = [(n % W * 25.0, n // W * 25.0) for n in chain[a:a + 31]]
            if len(part) < 2:
                break
            try:
                line = helper.channel(part)
            except KeyError:
                line = part
            if len(line) < 3:
                line = part
            for turn in range(4):
                line = River.spread(River.smooth(line, 3 if turn < 3 else 1), 10.0)
                if turn < 3:
                    line = [helper.middle(line, i) for i in range(len(line))]
            out += line
        return out

    places = []  # [x, y, own level or None, ground, flat level, area km2, the place that holds the flat level]
    index = {}   # node of a stem -> its place
    todo, done = list(stems), set()
    while todo:
        later = []
        for chain, join in todo:
            if join is not None and join not in index:
                later.append((chain, join))
                continue
            line = trace(chain if join is None else chain)
            if not line:
                continue
            first = len(places)
            for i, (x, y) in enumerate(line):
                ux, uy = River.along(line, i)
                own = [v for v in (level(x - uy * q, y + ux * q) for q in range(-6, 7)) if v is not None]
                places.append([x, y, max(own) if own else None, ground.lin(x, y), None, 0.0, -1])
            most, who = None, -1
            if join is not None:
                most, who = places[index[join]][4], places[index[join]][6]
            for p in range(len(places) - 1, first - 1, -1):
                own = places[p][2]
                if own is not None and (most is None or own > most):
                    most, who = own, p
                places[p][4], places[p][6] = most, who
            nodes = chain if join is None else chain[:-1]
            for n in nodes:
                x, y = n % W * 25.0, n // W * 25.0
                p = min(range(first, len(places)), key=lambda q: (places[q][0] - x) ** 2 + (places[q][1] - y) ** 2)
                index[n] = p
                for q in range(first, len(places)):
                    if not places[q][5] and (places[q][0] - x) ** 2 + (places[q][1] - y) ** 2 < 400:
                        places[q][5] = area.v[n] / 1000
        if len(later) == len(todo):
            print('R3 %s levels: %d stems join a stem that is not there; left out' % (name, len(later)))
            break
        todo = later

    land = sum(v > 0 for v in high.v) * 625 / 1e6  # km2
    watered = [p for p in places if p[2] is not None]
    km = len(places) * 0.01
    print('R3 %s levels: %d stems, %.1f km of still river (area >= %.0f km2), %.1f km of it with stored water, %.1f km without; land %.0f km2' % (name, len(stems), km, LEAST / 1000, len(watered) * 0.01, km - len(watered) * 0.01, land))

    def q(v, s):
        return v[int((len(v) - 1) * s)] if v else 0.0

    for least in (10, 100, 500):  # mm
        r = sorted((p[4] - p[2]) / 1000 for p in watered if p[4] - p[2] > least)
        print('R3 %s raised by more than %.2f m: %.1f km = %.1f %% of the watered river; median %.2f, 95 %% %.2f, worst %.2f m' % (name, least / 1000, len(r) * 0.01, 100 * len(r) / max(1, len(watered)), q(r, 0.5), q(r, 0.95), q(r, 1.0)))
    for a, b in ((0, 5), (5, 20), (20, 1e9)):
        of = [p for p in watered if a <= p[5] < b]
        r = sorted((p[4] - p[2]) / 1000 for p in of if p[4] - p[2] > 100)
        print('R3 %s rivers of %g to %s km2: %.1f km, raised by more than 0.10 m on %.1f km; median %.2f, 95 %% %.2f, worst %.2f m' % (name, a, '%g' % b if b < 1e9 else 'up', len(of) * 0.01, len(r) * 0.01, q(r, 0.5), q(r, 0.95), q(r, 1.0)))
    for lim in (0.5, 2, 5, 10):
        print('R3 %s raised by more than %g m: %.2f km' % (name, lim, sum(p[4] - p[2] > lim * 1000 for p in watered) * 0.01))
    dryNow = sum(p[2] is None and p[4] is not None and p[4] > p[3] for p in places)
    print('R3 %s places without stored water that the level from downstream stands over: %.1f km' % (name, dryNow * 0.01))
    holds = {}
    for p in watered:
        if p[4] - p[2] > 100:
            h = holds.setdefault(p[6], [0, 0.0])
            h[0] += 1
            h[1] = max(h[1], (p[4] - p[2]) / 1000)
    order = sorted(holds.items(), key=lambda kv: -kv[1][0])
    print('R3 %s what holds the raised water up: %d places; the 10 that hold most km hold %.1f km of %.1f' % (name, len(holds), sum(v[0] for _, v in order[:10]) * 0.01, sum(v[0] for v in holds.values()) * 0.01))
    for w, (count, most) in order[:6]:
        x, y, own, g = places[w][:4]
        inlake = lake.at(round(x / 25), round(y / 25)) > 500
        print('R3 %s   holder at %.0f %.0f: level %.2f, ground under the middle line %.2f, weathering cut there %.2f m%s; holds %.2f km, %.2f m at most' % (name, x, y, own / 1000, g / 1000, max(0, -wear.lin(x, y)) / 1000, ', a lake' if inlake else '', count * 0.01, most))

    # dry land: flood a 5 m grid from the channel with the stored level and with the never-rising one
    near = {}  # cell of the channel -> (square of the distance, place)
    for i, p in enumerate(places):
        ci, cj = round(p[0] / CELL), round(p[1] / CELL)
        for v in range(-8, 9):
            for u in range(-8, 9):
                c = ci + u, cj + v
                d = (c[0] * CELL - p[0]) ** 2 + (c[1] * CELL - p[1]) ** 2
                if d <= 40 * 40 and (c not in near or d < near[c][0]):
                    near[c] = d, i
    channel = {c: i for c, (_, i) in near.items() if wet.lin(c[0] * CELL, c[1] * CELL) < 0}
    height = {}

    def z(c):
        v = height.get(c)
        if v is None:
            v = height[c] = ground.lin(c[0] * CELL, c[1] * CELL)
        return v

    def flood(which):
        at, heap = {}, []
        for c, i in channel.items():
            v = places[i][which]
            if v is not None:
                heap.append((-v, c, c))
        heapq.heapify(heap)
        while heap:
            v, c, src = heapq.heappop(heap)
            if c in at:
                continue
            at[c] = -v, src
            for d in ((c[0] - 1, c[1]), (c[0] + 1, c[1]), (c[0], c[1] - 1), (c[0], c[1] + 1)):
                if d not in at and 0 < z(d) < -v and (d[0] - src[0]) ** 2 + (d[1] - src[1]) ** 2 <= (FAR // CELL) ** 2:
                    heapq.heappush(heap, (v, d, src))
        return at

    def dry(c):  # land: not the laid channel, not a lake, not the sea
        x, y = c[0] * CELL, c[1] * CELL
        return wet.lin(x, y) >= 0 and lake.at(round(x / 25), round(y / 25)) <= 500 and z(c) > 0

    old, new = flood(2), flood(4)
    was = {c for c in old if z(c) < old[c][0] and dry(c)}
    now = {c for c in new if z(c) < new[c][0] and dry(c)}
    more = now - was
    deep = sorted((new[c][0] - z(c)) / 1000 for c in more)
    capped = sum((c[0] - new[c][1][0]) ** 2 + (c[1] - new[c][1][1]) ** 2 > (FAR // CELL - 2) ** 2 for c in more)
    ha = CELL * CELL / 1e4
    print('R3 %s dry land under water (outside the laid channel and lakes, followed %d m from the channel): with the stored level %.1f ha, with the never-rising one %.1f ha: %.1f ha more = %.3f %% of the land, %.0f m2 per km of river; its depth median %.2f, 95 %% %.2f, worst %.2f m; %.1f ha of it at the limit of the following' % (
        name, FAR, len(was) * ha, len(now) * ha, len(more) * ha, len(more) * ha / land, len(more) * CELL * CELL / km, q(deep, 0.5), q(deep, 0.95), q(deep, 1.0), capped * ha))
    inner = sum((c[0] - new[c][1][0]) ** 2 + (c[1] - new[c][1][1]) ** 2 <= (30 // CELL) ** 2 for c in more)
    print('R3 %s of that within 30 m of the channel cell it came from: %.1f ha' % (name, inner * ha))
    bed = sum(places[i][4] is not None and z(c) < places[i][4] and not (places[i][2] is not None and z(c) < places[i][2]) for c, i in channel.items())
    print('R3 %s laid channel dry now and under the never-rising level: %.1f ha of %.1f' % (name, bed * ha, len(channel) * ha))


if __name__ == '__main__':
    main()
