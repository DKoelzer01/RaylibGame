#!/usr/bin/env python3
"""(#2516) River stretches of the stack as S0 test inputs. Offline: reads what stacksim wrote, changes nothing in the game.

Input per river: moving-0.height.fld (10 m ground without a channel) and moving-0.line.txt (the stack's own river before
anything moved), from  stacksim --list thin --moving --move steps=0 --move x=.. y=..
Output per stretch: <out>/<name>/ bed.i32, level.i32 (1 m columns, j then i, int32 LE), line.txt, stretch.txt, and
<out>/<name>.png.
  s0export.py <run root> <out>        run root: one folder per run (low2024 fall7 calm601 side601)
"""
import array, collections, math, os, struct, sys, zlib

DRY = -2**31
N_MANNING = 0.035
BANK_M, BANK_MM = 10, 200  # outside the channel, this far, the ground is at least so much over the water


def ground(path):
    b = open(path, 'rb').read()
    i0, j0, w, h, cell, _ = struct.unpack_from('<qqiiii', b, 24)
    v = array.array('i'); v.frombytes(b[56:])
    def at(x, y):  # bilinear, mm
        fx, fy = x / cell - i0, y / cell - j0
        a, c = max(0, min(w - 2, int(fx))), max(0, min(h - 2, int(fy)))
        u, t = fx - a, fy - c
        q = c * w + a
        return (v[q] * (1 - u) + v[q + 1] * u) * (1 - t) + (v[q + w] * (1 - u) + v[q + w + 1] * u) * t
    return at


def river(path):  # [x m, y m, level mm, m3/s, width m, depth mm]
    out = []
    for line in open(path):
        x, y, z, a, w, d = line.split()
        out.append([float(x), float(y), float(z), int(a) / 1000, float(w), float(d)])
    return out


def way(p):
    s = [0.0]
    for a, b in zip(p, p[1:]):
        s.append(s[-1] + math.hypot(b[0] - a[0], b[1] - a[1]))
    return s


def near(p, x, y):
    return min(range(len(p)), key=lambda k: math.hypot(p[k][0] - x, p[k][1] - y))


def index_at(s, m):
    return min(range(len(s)), key=lambda k: abs(s[k] - m))


def span(p, mid, up, down):
    s = way(p)
    return index_at(s, s[mid] - up), index_at(s, s[mid] + down)


def build(name, runs, out):
    if name == 'calm':
        p, at = river(runs + '/low2024/moving-0.line.txt'), ground(runs + '/low2024/moving-0.height.fld')
        a, b = near(p, 6562, 16831), near(p, 6296, 16378)
        arms = [p[max(0, a - 15):b + 16]]
        box = axis_box(p[a:b + 1])
        seed, note = 2024, 'lowland stretch'
    elif name == 'fall':
        p, at = river(runs + '/fall7/moving-0.line.txt'), ground(runs + '/fall7/moving-0.height.fld')
        s = way(p)
        drop = lambda k: p[k][2] - p[index_at(s, s[k] + 100)][2]
        k = max(range(index_at(s, s[-1] - 400)), key=drop)
        mid = index_at(s, s[k] + 50)
        a, b = span(p, mid, 300, 300)
        arms = [p[max(0, a - 15):b + 16]]
        box = axis_box(p[a:b + 1])
        seed, note = 7, "the stack's own fall on seed 7"
    else:
        p, at = river(runs + '/calm601/moving-0.line.txt'), ground(runs + '/calm601/moving-0.height.fld')
        q = river(runs + '/side601/moving-0.line.txt')
        # the side line runs into the main one: cut it where they meet and ease its level onto the main river's there
        j = next(k for k in range(len(q)) if min(math.hypot(q[k][0] - m[0], q[k][1] - m[1]) for m in p) < 8)
        m = near(p, q[j][0], q[j][1])
        q = q[:j + 1]
        off = p[m][2] - q[-1][2]
        s = way(q)
        for k in range(len(q)):
            q[k][2] += off * max(0.0, 1 - (s[-1] - s[k]) / 150)
        q[-1][0], q[-1][1] = p[m][0], p[m][1]
        print('confluence: join at %.0f %.0f, side level moved by %.0f mm there (over 150 m)' % (p[m][0], p[m][1], off))
        cx, cy = round(p[m][0]), round(p[m][1])
        box = (cx - 250, cy - 250, cx + 250, cy + 250)
        a, b = span(p, m, 420, 420)
        arms = [p[a:b + 1], q[index_at(way(q), way(q)[-1] - 420):]]
        seed, note = 601, 'two arms joining'
    write(name, seed, note, arms, box, at, out)


def axis_box(seg, pad=60):
    """The box ends where the stretch ends along its main direction and has `pad` m of ground beside it."""
    xs, ys = [q[0] for q in seg], [q[1] for q in seg]
    if abs(seg[-1][0] - seg[0][0]) >= abs(seg[-1][1] - seg[0][1]):
        x0, x1 = sorted((seg[0][0], seg[-1][0]))
        return (math.ceil(x0), math.floor(min(ys) - pad), math.floor(x1), math.ceil(max(ys) + pad))
    y0, y1 = sorted((seg[0][1], seg[-1][1]))
    return (math.floor(min(xs) - pad), math.ceil(y0), math.ceil(max(xs) + pad), math.floor(y1))


def crossings(arm, x0, y0, nx, ny):
    """(point number, goes in?, side, x, y) of every place where the line crosses the box's edge."""
    inside = lambda q: x0 <= q[0] < x0 + nx and y0 <= q[1] < y0 + ny
    out = []
    for k, (a, b) in enumerate(zip(arm, arm[1:])):
        if inside(a) != inside(b):
            i, o = (b, a) if inside(b) else (a, b)
            d = {'W': x0 - o[0], 'E': o[0] - (x0 + nx), 'S': y0 - o[1], 'N': o[1] - (y0 + ny)}
            out.append((k, inside(b), max(d, key=d.get), (a[0] + b[0]) / 2, (a[1] + b[1]) / 2))
    return out


def write(name, seed, note, arms, box, at, out):
    x0, y0, x1, y1 = box
    nx, ny = x1 - x0, y1 - y0
    N = nx * ny
    rel = [1e9] * N                      # distance over half width, of the arm that wins
    dist = [1e9] * N                     # m beyond the water's edge
    lev = [0.0] * N; dep = [0.0] * N
    for arm in arms:
        for a, b in zip(arm, arm[1:]):
            vx, vy = b[0] - a[0], b[1] - a[1]
            l2 = max(1e-9, vx * vx + vy * vy)
            r = max(a[4], b[4]) / 2 + BANK_M + 1
            for j in range(max(0, int(min(a[1], b[1]) - r - y0)), min(ny, int(max(a[1], b[1]) + r - y0) + 2)):
                py = y0 + j + .5 - a[1]
                for i in range(max(0, int(min(a[0], b[0]) - r - x0)), min(nx, int(max(a[0], b[0]) + r - x0) + 2)):
                    px = x0 + i + .5 - a[0]
                    u = max(0.0, min(1.0, (px * vx + py * vy) / l2))
                    d = math.hypot(px - vx * u, py - vy * u)
                    half = (a[4] + (b[4] - a[4]) * u) / 2
                    c = j * nx + i
                    if d / half < rel[c]:
                        rel[c], dist[c] = d / half, d - half
                        lev[c] = a[2] + (b[2] - a[2]) * u
                        dep[c] = a[5] + (b[5] - a[5]) * u
    bed = [0.0] * N; wet = [False] * N; raised = 0; most = 0
    for c in range(N):
        g = at(x0 + c % nx + .5, y0 + c // nx + .5)
        if rel[c] < 1:
            bed[c] = lev[c] - dep[c] * (1 - rel[c] ** 2); wet[c] = True
        elif dist[c] <= BANK_M and g < lev[c] + BANK_MM:
            bed[c] = lev[c] + BANK_MM; raised += 1; most = max(most, lev[c] + BANK_MM - g)
        else:
            bed[c] = g
    datum = math.floor(min(bed) / 1000) - 5
    bi = array.array('i', (round(v) - datum * 1000 for v in bed))
    li = array.array('i', (round(lev[c]) - datum * 1000 if wet[c] else DRY for c in range(N)))
    for c in range(N):
        if wet[c] and li[c] <= bi[c]:
            li[c] = DRY; wet[c] = False

    # inlets and the outlet: the wet columns of the box's edge, each with the crossing of a line it lies nearest to
    cross = []
    for n, arm in enumerate(arms):
        for k, goes_in, side, x, y in crossings(arm, x0, y0, nx, ny):
            cross.append((n, k, goes_in, side, x, y))
    edge = {}
    for c in range(N):
        i, j = c % nx, c // nx
        if wet[c] and (i in (0, nx - 1) or j in (0, ny - 1)):
            edge[c] = min(range(len(cross)), key=lambda q: math.hypot(cross[q][4] - x0 - i, cross[q][5] - y0 - j))
    ins = [q for q, e in enumerate(cross) if e[2]]
    outs = [q for q, e in enumerate(cross) if not e[2]]
    if name == 'confluence':  # both arms leave as one river
        outs = [q for q in outs if cross[q][0] == 0]
    assert len(outs) == 1 and len(ins) == len(arms), (name, cross)
    assert set(edge.values()) == set(ins + outs), (name, cross, collections.Counter(edge.values()))
    ij = lambda c: '%d,%d' % (c % nx, c // nx)
    on_side = lambda c, s: {'W': c % nx == 0, 'E': c % nx == nx - 1, 'S': c // nx == 0, 'N': c // nx == ny - 1}[s]

    qo = outs[0]; n, k, _, side, _, _ = cross[qo]
    arm = arms[n]; s = way(arm); u = index_at(s, s[k] - 200)
    slope = (arm[u][2] - arm[k][2]) / (s[k] - s[u])  # mm per m
    ocols = [c for c, q in edge.items() if q == qo]
    assert all(on_side(c, side) for c in ocols), (name, 'outlet round a corner')
    text = ['nx %d' % nx, 'ny %d' % ny, 'step_mm 1000', 'datum_m %d' % datum, 'origin_x_m %d' % x0, 'origin_y_m %d' % y0,
            'seed %d' % seed, "run stack's own river (stacksim --list thin --moving --move steps=0)", 'what %s' % note,
            'manning_e4 350', 'inlets %d' % len(ins)]
    total = 0
    for m, q in enumerate(ins):
        n, k = cross[q][0], cross[q][1]
        flow = arms[n][k][3]; total += flow
        cols = sorted(c for c, e in edge.items() if e == q)
        w = [max(1, int(li[c]) - bi[c]) ** (5 / 3) for c in cols]
        mm3 = [int(flow * 1e9 * v / sum(w)) for v in w]
        mm3[len(mm3) // 2] += round(flow * 1e9) - sum(mm3)
        text += ['inlet%d_side %s' % (m, cross[q][3]), 'inlet%d_mm3s %d' % (m, round(flow * 1e9)),
                 'inlet%d_columns_i,j,mm3s %s' % (m, ' '.join('%s,%d' % (ij(c), v) for c, v in zip(cols, mm3)))]
    olev = round(arm[cross[qo][1]][2]) - datum * 1000
    text += ['outlet_side %s' % side, 'outlet_columns_i,j %s' % ' '.join(ij(c) for c in sorted(ocols)),
             'outlet_slope_e6 %d' % round(slope * 1000), 'outlet_reference_level_mm %d' % olev]

    d = os.path.join(out, name); os.makedirs(d, exist_ok=True)
    for f, v in (('bed.i32', bi), ('level.i32', li)):
        assert sys.byteorder == 'little' and v.itemsize == 4
        open(os.path.join(d, f), 'wb').write(v.tobytes())
    open(d + '/stretch.txt', 'w').write('\n'.join(text) + '\n')
    with open(d + '/line.txt', 'w') as f:
        f.write('# arm x_m y_m level_mm bed_mm width_m depth_mm m3s (x, y in the box; level, bed over the datum)\n')
        for n, arm in enumerate(arms):
            for p in arm:
                if x0 <= p[0] < x1 and y0 <= p[1] < y1:
                    z = round(p[2]) - datum * 1000
                    f.write('%d %.1f %.1f %d %d %.1f %d %.2f\n' % (n, p[0] - x0, p[1] - y0, z, z - p[5], p[4], p[5], p[3]))
    check(at, name, arms, box, nx, ny, bed, bi, li, lev, wet, edge, ins, outs, total, slope, datum, raised, most)
    picture(os.path.join(out, name + '.png'), name, seed, nx, ny, bi, li, edge, outs, total, datum)


def check(at, name, arms, box, nx, ny, bed, bi, li, lev, wet, edge, ins, outs, total, slope, datum, raised, most):
    N = nx * ny
    x0, y0, x1, y1 = box
    nw = sum(wet)
    bad = sum(1 for c in range(N) if wet[c] and not bi[c] < li[c])
    step_w = step_b = 0; spill = 0
    for c in range(N):
        for o in ((c + 1) if c % nx < nx - 1 else None, (c + nx) if c + nx < N else None):
            if o is None:
                continue
            if wet[c] and wet[o]:
                step_w = max(step_w, abs(li[c] - li[o])); step_b = max(step_b, abs(bi[c] - bi[o]))
            elif wet[c] != wet[o]:
                w, dry = (c, o) if wet[c] else (o, c)
                spill += bi[dry] < li[w]
    seen = set(); parts = []
    for c in range(N):
        if wet[c] and c not in seen:
            seen.add(c); stack = [c]; n = 0
            while stack:
                q = stack.pop(); n += 1
                for o in (q - 1 if q % nx else -1, q + 1 if q % nx < nx - 1 else -1, q - nx, q + nx):
                    if 0 <= o < N and wet[o] and o not in seen:
                        seen.add(o); stack.append(o)
            parts.append(n)
    rises = 0; ratio = []; fall = 0; lo = 1e18; hi = -1e18
    for arm in arms:
        arm = [p for p in arm if x0 - 20 <= p[0] < x1 + 20 and y0 - 20 <= p[1] < y1 + 20]
        s = way(arm)
        rises += sum(b[2] > a[2] + 0.5 for a, b in zip(arm, arm[1:]))
        for k, p in enumerate(arm):
            a, b = index_at(s, s[k] - 100), index_at(s, s[k] + 100)
            sl = (arm[a][2] - arm[b][2]) / 1000 / max(1, s[b] - s[a])
            w, dm = p[4], p[5] / 1000
            area = 2 / 3 * w * dm; r = area / (w + 8 * dm * dm / (3 * w))
            ratio.append(area * r ** (2 / 3) * math.sqrt(max(0, sl)) / N_MANNING / p[3])
        fall = max(fall, max(arm[k][2] - arm[index_at(s, s[k] + 100)][2] for k in range(len(arm))))
        lo = min(lo, min(p[2] for p in arm)); hi = max(hi, max(p[2] for p in arm))
    ratio.sort()
    off = sorted(at(p[0], p[1]) - p[2] for a in arms for p in a if x0 <= p[0] < x1 and y0 <= p[1] < y1)
    print('%s: 10 m ground under the line less the water level, m: min %.1f p10 %.1f med %.1f p90 %.1f max %.1f' % (name, off[0] / 1000, off[len(off) // 10] / 1000, off[len(off) // 2] / 1000, off[len(off) * 9 // 10] / 1000, off[-1] / 1000))
    box_p = [p for a in arms for p in a if x0 <= p[0] < x1 and y0 <= p[1] < y1]
    w = [p[4] for p in box_p]; dm = [p[5] / 1000 for p in box_p]
    print('%s: %d x %d m at %d %d, datum %d m, bed %.2f..%.2f m over datum; wet %d columns in %s part(s); wet with bed >= level: %d' %
          (name, nx, ny, x0, y0, datum, min(bi) / 1000, max(bi) / 1000, nw, len(parts), bad))
    print('%s: flow %.2f m3/s, width %.1f..%.1f m, depth %.2f..%.2f m, outlet slope %.0f e-6; level %.2f..%.2f m, rises %d, most fall in 100 m %.2f m' %
          (name, total, min(w), max(w), min(dm), max(dm), slope * 1000, lo / 1000 - datum, hi / 1000 - datum, rises, fall / 1000))
    print('%s: largest step between wet neighbours: level %d mm, bed %d mm; dry neighbours under the water: %d; banks raised %d columns (at most %.1f m); Manning capacity / flow p10 %.2f med %.2f p90 %.2f' %
          (name, step_w, step_b, spill, raised, most / 1000, ratio[len(ratio) // 10], ratio[len(ratio) // 2], ratio[len(ratio) * 9 // 10]))
    print('%s: edge columns inlet %s outlet %d' % (name, [sum(1 for e in edge.values() if e == q) for q in ins], sum(1 for e in edge.values() if e in outs)))


FONT = bytes.fromhex('0000000000''00005F0000''0007000700''147F147F14''242A7F2A12''2313086462''3649552250''0005030000''001C224100''0041221C00''14083E0814''08083E0808''0050300000''0808080808''0060600000''2010080402'
'3E5149453E''00427F4000''4261514946''2141454B31''1814127F10''2745454539''3C4A494930''0171090503''3649494936''064949291E''0036360000''0056360000''0814224100''1414141414''0041221408''0201510906'
'324979413E''7E1111117E''7F49494936''3E41414122''7F4141221C''7F49494941''7F09090901''3E4149497A''7F0808087F''00417F4100''2040413F01''7F08142241''7F40404040''7F020C027F''7F0408107F''3E4141413E'
'7F09090906''3E4151215E''7F09192946''4649494931''01017F0101''3F4040403F''1F2040201F''3F4038403F''6314081463''0708700807''6151494543''007F414100''0204081020''0041417F00''0402010204''4040404040'
'0001020400''2054545478''7F48444438''3844444420''384444487F''3854545418''087E090102''0C5252523E''7F08040478''00447D4000''2040443D00''7F10284400''00417F4000''7C04180478''7C08040478''3844444438'
'7C14141408''081414187C''7C08040408''4854545420''043F444020''3C4040207C''1C2040201C''3C4030403C''4428102844''0C5050503C''4464544C44')


def text(o, W, x, y, s, k):
    w = min(W - x, len(s) * 6 * k + 2 * k)
    for v in range(11 * k):
        q = ((y + v) * W + x) * 3; o[q:q + w * 3] = bytes((20, 20, 20)) * w
    for n, ch in enumerate(s):
        g = FONT[(ord(ch) - 32) * 5:(ord(ch) - 32) * 5 + 5]
        for a in range(5):
            for b in range(7):
                if g[a] >> b & 1 and x + (n * 6 + a + 2) * k < W:
                    for v in range(k):
                        q = ((y + (b + 2) * k + v) * W + x + (n * 6 + a + 1) * k) * 3; o[q:q + k * 3] = bytes((255, 255, 255)) * k


def png(path, w, h, rgb):
    raw = b''.join(b'\0' + bytes(rgb[y * w * 3:(y + 1) * w * 3]) for y in range(h))
    ch = lambda t, d: struct.pack('>I', len(d)) + t + d + struct.pack('>I', zlib.crc32(t + d))
    open(path, 'wb').write(b'\x89PNG\r\n\x1a\n' + ch(b'IHDR', struct.pack('>IIBBBBB', w, h, 8, 2, 0, 0, 0)) + ch(b'IDAT', zlib.compress(raw, 9)) + ch(b'IEND', b''))


def picture(path, name, seed, nx, ny, bi, li, edge, outs, total, datum):
    """North up. Ground: shade and 2 m contour lines; water blue, darker when deeper; inlet columns red, outlet yellow."""
    k = max(1, 1000 // max(nx, ny))
    head = 66
    W, H = max(nx * k, 760), ny * k + head
    o = bytearray([255]) * (W * H * 3)
    dmax = max(li[c] - bi[c] for c in range(nx * ny) if li[c] != DRY)
    for j in range(ny):
        for i in range(nx):
            c = j * nx + i
            e, n = bi[c + 1] if i < nx - 1 else bi[c], bi[c + nx] if j < ny - 1 else bi[c]
            if li[c] != DRY:
                t = (li[c] - bi[c]) / max(1, dmax)
                col = (int(150 - 140 * t), int(200 - 150 * t), int(245 - 100 * t))
            else:
                sh = max(60, min(245, int(185 - (e - bi[c] + n - bi[c]) / 1000 * 70)))
                if e // 2000 != bi[c] // 2000 or n // 2000 != bi[c] // 2000:
                    sh -= 50
                col = (sh, sh, max(0, sh - 20))
            if c in edge:
                col = (255, 220, 0) if edge[c] in outs else (230, 30, 30)
            m = 3 * k if c in edge else k
            for v in range(m):
                for u in range(m):
                    X = min(nx * k - 1, i * k + u); Y = head + min(ny * k - 1, (ny - 1 - j) * k + v)
                    o[(Y * W + X) * 3:(Y * W + X) * 3 + 3] = bytes(col)
    wl = [li[c] for c in range(nx * ny) if li[c] != DRY]
    text(o, W, 0, 0, '%s, seed %d: %d x %d m, %.1f m3/s, north up' % (name, seed, nx, ny, total), 2)
    text(o, W, 0, 22, 'water level %.1f..%.1f m over datum %d m, depth to %.1f m' % (min(wl) / 1000, max(wl) / 1000, datum, dmax / 1000), 2)
    text(o, W, 0, 44, 'red: inlet, yellow: outlet, grey lines: 2 m of height', 2)
    if name == 'fall':  # where the level steps most between neighbours
        c = max((c for c in range(nx * ny - nx) if li[c] != DRY and li[c + nx] != DRY), key=lambda c: abs(li[c + nx] - li[c]))
        x, y = c % nx * k + 30, head + (ny - 1 - c // nx) * k
        text(o, W, x, y, '<- the fall', 2)
    png(path, W, H, o)


if __name__ == '__main__':
    for n in ('calm', 'fall', 'confluence'):
        build(n, sys.argv[1], sys.argv[2])
