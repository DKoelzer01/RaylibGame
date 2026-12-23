#!/usr/bin/env python3
"""One camera per view that passes the check in every variant: intersects the candidate files of
RAYLIBGAME_DEVPATCH_SEARCH (tools/devpatch/cameras.sh search) and prints 'view' records.

  pick_views.py search-today.txt search-step1.txt ...
"""
import sys


def load(path):
    out = {}
    for line in open(path):
        f = line.split()
        if len(f) == 15 and f[0] == "C":
            out[(int(f[1]), f[2], f[3])] = [float(x) for x in f[4:]]  # lat lon floor atLat atLon atAlt span dist lift biome
    return out


def thin(path, keep=16):
    """At most `keep` candidates per view and subject, spread over the file's order: what the other variants try."""
    groups = {}
    for line in open(path):
        f = line.split()
        if len(f) == 15 and f[0] == "C":
            groups.setdefault((f[1], f[3].split(".")[0]), []).append(line)
    for rows in groups.values():
        step = max(1.0, len(rows) / keep)
        sys.stdout.write("".join(rows[int(i * step)] for i in range(min(keep, len(rows)))))


def main():
    if sys.argv[1:2] == ["--thin"]:
        return thin(sys.argv[2])
    runs = [load(p) for p in sys.argv[1:]]
    if not runs:
        sys.exit(__doc__)
    names = sorted({(k[0], k[1]) for r in runs for k in r})
    for vi, name in names:
        eye = name.startswith("eye") and "fall" not in name
        best = None
        for k in runs[0]:
            if k[:2] != (vi, name) or not all(k in r for r in runs):
                continue
            rows = [r[k] for r in runs]
            floors = [x[2] for x in rows]
            if eye and max(floors) - min(floors) > 0.8:  # one camera at 2-3 m over every variant's ground
                continue
            alt = (max(floors) + min(floors)) / 2 + 2.5 if eye else max(floors) + rows[0][8]
            subject, dist_i = int(k[2].split(".")[0]), int(k[2].split(".")[1])
            span = min(x[6] for x in rows)
            # the file's own subject first, then a picture the river fills well, then the lower and middle camera
            score = (subject, -round(min(span, 0.7), 1), rows[0][8], abs(dist_i - 3), -span)
            if best is None or score < best[0]:
                best = (score, k, rows[0], alt, max(x[5] for x in rows), span)
        if best is None:
            print("# %s: NO camera passes in all %d variants (per variant: %s)" % (
                name, len(runs), [sum(1 for k in r if k[:2] == (vi, name)) for r in runs]))
            continue
        _, k, x, alt, at_alt, span = best
        print("view %s %.7f %.7f %.2f %.7f %.7f %.2f" % (name, x[0], x[1], alt, x[3], x[4], at_alt))
        print("#   %s candidate %s: %.0f m, river %.2f, biome %d" % (name, k[2], x[7], span, int(x[9])))


if __name__ == "__main__":
    main()
