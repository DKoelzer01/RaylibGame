# #6352 diag, never merged
import sys, collections
D = sys.argv[1]
def load(n):
    d, head = {}, ''
    for l in open(D + '/' + n):
        if l[0] == '#': head = l.strip(); continue
        v = [int(x) for x in l.split()]
        d[(v[0], v[1])] = v[2:]  # um bed ground floor counted loaded parts
    print(n, head, 'columns', len(d), 'sum', sum(max(0, x[0]) for x in d.values()))
    return d
RX, RY, N = 512 + 77, 512 - 3, 6
def room(k):
    i, j = k[0] - RX, k[1] - RY
    if 0 <= i < N and 0 <= j < N: return 'wall' if i in (0, N-1) or j in (0, N-1) else 'inside'
    if -1 <= i <= N and -1 <= j <= N: return 'ring1'
    d = max(-i, i - N + 1, -j, j - N + 1)
    return 'near(<=8)' if d <= 8 else 'far'
def gen(k):
    return 2000000 if -12 <= k[1] - 512 < 12 else 0
def cmp(a, b, an, bn):
    print('=== %s -> %s' % (an, bn))
    names = ['water', 'bed', 'ground', 'floor', 'counted', 'loaded', 'parts']
    for f, nm in enumerate(names):
        diff = []
        for k in sorted(set(a) | set(b)):
            x = a.get(k); y = b.get(k)
            if f == 0:
                u = x[0] if x and x[0] >= 0 else gen(k); v = y[0] if y and y[0] >= 0 else gen(k)
            else:
                if not x or not y or (nm in ('ground', 'floor') and (x[f] < 0 or y[f] < 0)) or (nm == 'bed' and (x[f] < 0 or y[f] < 0)): continue
                u, v = x[f], y[f]
            if u != v: diff.append((k, u, v))
        if not diff: print(' %s: same' % nm); continue
        by = collections.defaultdict(list)
        for k, u, v in diff: by[room(k)].append(v - u)
        print(' %s: %d differ, net %d;' % (nm, len(diff), sum(v - u for _, u, v in diff)),
              '; '.join('%s n=%d min=%d max=%d sum=%d' % (r, len(l), min(l), max(l), sum(l)) for r, l in by.items()))
        xs = [k[0] - RX for k, _, _ in diff]; ys = [k[1] - RY for k, _, _ in diff]
        print('   box rel room x %d..%d y %d..%d' % (min(xs), max(xs), min(ys), max(ys)))
        for k, u, v in sorted(diff, key=lambda t: -abs(t[2] - t[1]))[:6]:
            print('   big  (%d,%d) %s %d -> %d' % (k[0]-RX, k[1]-RY, room(k), u, v))
        near = [t for t in diff if room(t[0]) in ('wall', 'inside', 'ring1')]
        if nm in ('bed', 'ground', 'floor', 'water'):
            for k, u, v in near[:70]:
                print('   room (%d,%d) %s %d -> %d' % (k[0]-RX, k[1]-RY, room(k), u, v))
def roomdump(d, n):
    print('--- room table', n, '(i,j: water bed ground floor counted loaded parts)')
    for j in range(N):
        for i in range(N): print('  R', i, j, d.get((RX+i, RY+j)))
names = sys.argv[2].split(',')
S = {n: load(n + '.txt') for n in names}
for a, b in zip(names, names[1:]): cmp(S[a], S[b], a, b)
cmp(S[names[0]], S[names[-1]], names[0], names[-1])
for n in names: roomdump(S[n], n)
