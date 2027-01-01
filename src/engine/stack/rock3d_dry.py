#!/usr/bin/env python3
# (#6802, docs/notes/terrain-6802-overhangs.md) A check of rock3d_dry.h by other code: the slope shares of the stored 5 m ground, read on every 7th
# row, and the ground an export writes along one line through a place, with its rock. Changes nothing. Standard library only.
#   rock3d_dry.py share <folder of .fld files>
#   rock3d_dry.py line <log of rock3d_dump.py pack> <name> <folder> <x> <y>     30 m either way down the steepest way
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rock3d_contacts import Fld, Ground, NAME  # noqa: E402

if sys.argv[1] == 'share':
    h, water = Fld(sys.argv[2], 'weather5.height'), Fld(sys.argv[2], 'course10.water')
    n, over = 0, [0] * 4
    for j in range(h.j0 + 1, h.j0 + h.h - 1, 7):
        for i in range(h.i0 + 1, h.i0 + h.w - 1):
            if h.at(i, j) <= 0 or water.at((i + 1) // 2, (j + 1) // 2) < 50000:
                continue
            s = math.hypot(h.at(i + 1, j) - h.at(i - 1, j), h.at(i, j + 1) - h.at(i, j - 1)) / 10
            n += 1
            for k, t in enumerate((690, 1000, 1490, 1732)):
                over[k] += s >= t
    print('R3 check, python, every 7th row: %d dry nodes; slope 690 or more %.2f %%, 1000 %.2f %%, 1490 %.2f %%, 1732 %.2f %%' % (n, *(100 * o / n for o in over)))
else:
    g, h, x, y = Ground(sys.argv[2], sys.argv[3]), Fld(sys.argv[4], 'weather5.height'), float(sys.argv[5]), float(sys.argv[6])
    a, b = g.height(x + 5, y) - g.height(x - 5, y), g.height(x, y + 5) - g.height(x, y - 5)
    d = math.hypot(a, b)
    for k in range(-15, 16):
        u, v = x - a / d * k * 2, y - b / d * k * 2
        z = g.height(u, v)
        rock, hard = g.rock(u, v, z - 0.3)
        print('R3 line %s %4d m: export %.2f, stored 5 m %.2f, %s %d, water %s' % (sys.argv[3], k * 2, z, h.lin(u, v) / 1000, NAME[rock], hard, g.level(u, v)))
