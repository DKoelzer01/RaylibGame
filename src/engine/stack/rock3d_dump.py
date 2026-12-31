#!/usr/bin/env python3
# (#2516, plan A3, docs/notes/terrain-a3-rock.md) The ground an export ends with, out of the sandbox: only text leaves it, so
# `pack` turns the 5 m and 2 m grids of a preview file (bakedpreview_format.h, version 2) into text lines, and `load` reads
# them back from a log. Standard library only.
#   rock3d_dump.py pack <file.rgbp> <name>     prints lines "DUMP <name> <base64>"
#   from rock3d_dump import load; load(<log>, <name>) -> (beds, [grid, ...]), coarsest grid first
import array
import base64
import lzma
import struct
import sys

HEAD = struct.Struct('<IIQ9i4x')
KEYS = (('h', 'i', 4), ('water', 'i', 4), ('bed', 'i', 4), ('seq', 'B', 1), ('massive', 'b', 1))


def pack(path, name):
    with open(path, 'rb') as f:
        _, version, _, _, _, steps, tall, grids = HEAD.unpack(f.read(HEAD.size))[:8]
        if version != 2:
            sys.exit('rock3d_dump: version %d, not 2' % version)
        out = [struct.pack('<iii', steps, tall, grids - 1), f.read(steps * tall)]
        for g in range(grids):
            box = f.read(20)
            _, _, _, w, h = struct.unpack('<5i', box)
            body = [f.read(w * h * size) for _, _, size in KEYS]
            if g == 0:
                continue  # the world at 25 m
            out.append(box)
            for (_, _, size), b in zip(KEYS, body):  # byte planes: packs far better
                out += [b[k::size] for k in range(size)]
    text = base64.b64encode(lzma.compress(b''.join(out), preset=4)).decode()
    for k in range(0, len(text), 100000):
        print('DUMP', name, text[k:k + 100000])


def load(log, name):
    start = 'DUMP ' + name + ' '
    with open(log, encoding='utf-8', errors='replace') as f:
        raw = lzma.decompress(base64.b64decode(''.join(s[len(start):].strip() for s in f if s.startswith(start))))
    steps, tall, count = struct.unpack_from('<iii', raw)
    at = 12 + steps * tall
    beds = raw[12:at]
    grids = []
    for _ in range(count):
        g = dict(zip(('x0', 'y0', 'cell', 'w', 'hh'), struct.unpack_from('<5i', raw, at)))
        at += 20
        n = g['w'] * g['hh']
        for key, code, size in KEYS:
            b = bytearray(n * size)
            for k in range(size):
                b[k::size] = raw[at:at + n]
                at += n
            g[key] = array.array(code, bytes(b))
        grids.append(g)
    return beds, grids


if __name__ == '__main__':
    if len(sys.argv) != 4 or sys.argv[1] != 'pack':
        sys.exit('usage: rock3d_dump.py pack <file.rgbp> <name>')
    pack(sys.argv[2], sys.argv[3])
