#!/usr/bin/env python3
# (#2516, plan A3, docs/notes/terrain-a3-river.md) The rises of the still river's bed, sorted into pools and sills, which layer makes
# the sills, and the cure by cutting them. Read from stored fields only; nothing here changes ground. Called by rock3d_levels.py.
# The bed is the lowest ground on 13 points across, every 10 m. Going downstream, over the whole river tree, the bed's excess is its
# height over the lowest bed upstream (a lake starts anew at its level). A rise is a connected stretch with an excess over 0.10 m, its
# height the largest excess, its crest the place of that. Pool: height up to the water depth at the crest (course10.deep); sill: more.
import math

from rock3d_contacts import Fld, River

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

    low, below, excess = [None] * n, [None] * n, [0] * n  # lowest bed upstream and where it lies
    for p in order:
        x, y = places[p][0], places[p][1]
        z = places[p][9]
        wetlake = lake.at(round(x / 25), round(y / 25)) > 500
        here = (z, p)
        if wetlake:
            ci, cj = math.floor((x + 12) / 25), math.floor((y + 12) / 25)
            at = max((pond[(ci + u, cj + v)] for u in (-1, 0, 1) for v in (-1, 0, 1) if (ci + u, cj + v) in pond), default=None)
            here = (z if at is None else at, p)
            low[p], below[p] = here
        elif low[p] is None or z <= low[p]:
            low[p], below[p] = here
        excess[p] = 0 if wetlake or z <= 0 else z - low[p]
        a = after[p]
        if a is not None and (low[a] is None or low[p] < low[a]):
            low[a], below[a] = low[p], below[p]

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


def flood_of(places, flood, slot, values):  # flood() reads its levels from the places: lend it these
    kept = [p[slot] for p in places]
    for p, v in zip(places, values):
        p[slot] = v
    at = flood(slot)
    for p, v in zip(places, kept):
        p[slot] = v
    return at, flood.under
