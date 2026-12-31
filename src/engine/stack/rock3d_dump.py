#!/usr/bin/env python3
# (#2516, plan A3, docs/notes/terrain-a3-rock.md) The ground an export ends with, out of the sandbox: only text leaves it, so
# `pack` turns the 5 m and 2 m grids of a preview file (bakedpreview_format.h, version 2) into text lines, and `load` reads
# them back from a log. Standard library only.
#   rock3d_dump.py pack <file.rgbp> <name>     prints lines "DUMP <name> <base64>"
#   rock3d_dump.py field <file.fld> <every>    the same for one stored field (stacksim --out), every n-th node of it
#   from rock3d_dump import field; field(<log>, <file.fld>, <new file>) writes that field again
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
    put(name, b''.join(out))


def put(name, raw):
    text = base64.b64encode(lzma.compress(raw, preset=4)).decode()
    for k in range(0, len(text), 100000):
        print('DUMP', name, text[k:k + 100000])


def get(log, name):
    start = 'DUMP ' + name + ' '
    with open(log, encoding='utf-8', errors='replace') as f:
        return lzma.decompress(base64.b64decode(''.join(s[len(start):].strip() for s in f if s.startswith(start))))


FIELD = struct.Struct('<8sQQqqiiii')  # frame.cpp


def pack_field(path, every):
    with open(path, 'rb') as f:
        head = list(FIELD.unpack(f.read(FIELD.size)))
        v = array.array('i')
        v.frombytes(f.read())
    w, h = head[5], head[6]
    if head[3] % every or head[4] % every:
        sys.exit('rock3d_dump: the field does not start on such a node')
    rows = [v[j * w:(j + 1) * w:every] for j in range(0, h, every)]
    head[3], head[4], head[5], head[6], head[7] = head[3] // every, head[4] // every, len(rows[0]), len(rows), head[7] * every
    b = b''.join(r.tobytes() for r in rows)
    put(path.rsplit('/', 1)[-1], FIELD.pack(*head) + b''.join(b[k::4] for k in range(4)))


def field(log, name, path):
    raw = get(log, name)
    n = (len(raw) - FIELD.size) // 4
    b = bytearray(4 * n)
    for k in range(4):
        b[k::4] = raw[FIELD.size + k * n:FIELD.size + (k + 1) * n]
    with open(path, 'wb') as f:
        f.write(raw[:FIELD.size] + bytes(b))


def load(log, name):
    raw = get(log, name)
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
    if len(sys.argv) != 4 or sys.argv[1] not in ('pack', 'field'):
        sys.exit('usage: rock3d_dump.py pack <file.rgbp> <name> | field <file.fld> <every>')
    if sys.argv[1] == 'pack':
        pack(sys.argv[2], sys.argv[3])
    else:
        pack_field(sys.argv[2], int(sys.argv[3]))
