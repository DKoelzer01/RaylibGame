#!/usr/bin/env python3
"""Replacement river network for one basin, in the dev format of src/engine/devriver.h (design:
notes/terrain/2026-12-22-steps-0-1-design.md), from the output of the world/falls-census scenario (wip/falls-census).

  make_patch.py census.log --basins                      list the candidate basins and the two the rule picks
  make_patch.py census.log --kind mountain|lowland --variant a|b --out FILE [--views FILE]
  make_patch.py census.log --demo --out FILE             one hand-made fall on a mid-sized river (milestone 1)

Census column "B on today's levels" (share 0.3, invented sub-beds): the invented per-bed hardness, sub-beds and joints of the design are stand-ins
here (seeded joint spacing, tier shares), labelled GUESS. Hanging side valleys are not tested for.
"""
import argparse
import csv
import math
import random
import sys

FALL_MIN = 5.0          # m: a fall
FALL_AREA = 4.0e6       # m^2
CONTRAST = 0.3          # hard over soft
AREA = {"mountain": (20e6, 60e6), "lowland": (50e6, 200e6)}


class Net:
    def __init__(self, path):
        self.cp, self.cf = {}, {}
        self.radius = None
        for line in open(path, errors="replace"):
            f = line.strip().split(",")
            if f[0] == "CMETA" and f[1].startswith("radius"):
                self.radius = float(f[1].split()[1])
            elif f[0] == "CP" and len(f) >= 22:
                k = int(f[1])
                v = [float(x) for x in f[3:22]]
                self.cp[k] = dict(k=k, down=int(f[2]), lat=v[0], lon=v[1], len=v[2], la=v[3], lb=v[4], wa=v[5] / 2,
                                  wb=v[6] / 2, da=v[7], fallT=v[8], q=v[9], lake=int(v[10]), hardA=v[11], hardB=v[12],
                                  faultA=v[13], faultB=v[14], canA=v[15], canB=v[16], poolR=v[17], hardFoot=v[18])
            elif f[0] == "CF" and len(f) >= 16:
                self.cf[int(f[1])] = dict(drop=float(f[4]), contrast=float(f[7]), lipRock=f[8], footRock=f[9])
        self.sites = None
        self.look = False
        if not self.cp or not self.radius:
            sys.exit("no census rows in " + path)
        self.up = {}
        for p in self.cp.values():
            if p["down"] >= 0 and p["down"] != p["k"]:
                self.up.setdefault(p["down"], []).append(p["k"])
        self.m = self.radius * math.pi / 180.0  # metres per degree of latitude

    def a(self, k):
        return self.cp[k]["lat"], self.cp[k]["lon"]

    def b(self, k):
        p = self.cp[k]
        if p["down"] >= 0 and p["down"] in self.cp:
            return self.a(p["down"])
        ups = self.up.get(k)
        if ups:  # a mouth: carry on the way it came
            u = max(ups, key=lambda i: self.cp[i]["q"])
            return 2 * p["lat"] - self.cp[u]["lat"], 2 * p["lon"] - self.cp[u]["lon"]
        return p["lat"], p["lon"] + p["len"] / self.m

    def basin(self, outlet):
        out, stack = [], [outlet]
        while stack:
            k = stack.pop()
            out.append(k)
            stack.extend(self.up.get(k, []))
        return out

    # The level s m from the start of link k (negative: up the main stem; past the end: downstream).
    def level(self, k, s):
        while s < 0 and self.up.get(k):
            k = max(self.up[k], key=lambda i: self.cp[i]["q"])
            s += self.cp[k]["len"]
        while s > self.cp[k]["len"] and self.cp[k]["down"] in self.cp:
            s -= self.cp[k]["len"]
            k = self.cp[k]["down"]
        p = self.cp[k]
        t = min(1.0, max(0.0, s / max(0.01, p["len"])))
        return p["la"] + (p["lb"] - p["la"]) * t

    def slope(self, k, s, window=500.0):
        return max(0.0, self.level(k, s - window / 2) - self.level(k, s + window / 2)) / window

    def load_profiles(self, census_dir, seed):
        """census_dir: solve.cpp's picture files (column "B on today's levels", share 0.3: B's rock on the game's own levels
        and profile step): levelsC_<limit>_seed<seed>.csv (node, level) and sites2_C_<limit>_seed<seed>.csv."""
        def levels(limit):
            lv = [float(line.split(",")[1]) for line in open("%s/levelsC_%s_seed%d.csv" % (census_dir, limit, seed))]
            if len(lv) != len(self.cp):
                sys.exit("level file and census log differ")
            return lv

        def sites(limit):
            out = {}
            for row in csv.DictReader(open("%s/sites2_C_%s_seed%d.csv" % (census_dir, limit, seed))):
                why = [w for w in ("fault", "hard_over_soft", "fracture_zone") if row[w] == "1"]
                out[int(row["link"])] = dict(why="+".join(why), drop=float(row["drop_m"]), contrast=float(row["contrast"]))
            return out

        # today's (the game's) levels, for the ground written back
        self.game = [self.cp[k]["la"] for k in range(len(self.cp))]
        self.step1, self.step12 = levels("6"), levels("12")
        self.sites6, self.sitesU = sites("6"), sites("12")

    def use(self, variant):
        """a: column C at the 6 m limit (step 1); b: at 12 m (steps 1+2; unlimited cuts up to ~90 m, not used)."""
        lv = self.step1 if variant == "a" else self.step12
        for k, p in self.cp.items():
            p["la"] = lv[k]
            p["lb"] = lv[p["down"]] if p["down"] >= 0 else min(p["lb"], lv[k])
        self.sites = self.sites6 if variant == "a" else self.sitesU

    # The counterfactual fall site on link k, if any.
    def cause(self, k):
        c = self.sites.get(k)
        return dict(c, t=0.5) if c else None


def candidates(net, kind):
    lo, hi = AREA[kind]
    out = []
    for k, p in net.cp.items():
        d = p["down"]
        if not lo <= p["q"] <= hi:
            continue
        if kind == "lowland":
            if d >= 0 or p["lb"] > 3.0:  # a sea mouth
                continue
        elif d >= 0 and d in net.cp and net.cp[d]["q"] <= hi:
            continue  # not the biggest of its river in the range
        ids = net.basin(k)
        relief = max(net.cp[i]["la"] for i in ids) - p["lb"]
        length = sum(net.cp[i]["len"] for i in ids)
        if (kind == "mountain") != (relief >= 300.0):  # GUESS: what "mountain" means
            continue
        falls = sum(1 for i in ids if net.cause(i))
        out.append(dict(outlet=k, area=p["q"] / 1e6, relief=relief, km=length / 1000.0, falls=falls))
    return out


def pick(cands):
    """The median basin by caused falls per km (then by area)."""
    c = sorted(cands, key=lambda x: (x["falls"] / max(0.1, x["km"]), x["area"]))
    return c[len(c) // 2] if c else None


class Geo:
    def __init__(self, net, lat, lon):
        self.m = net.m
        self.c = math.cos(math.radians(lat))

    def off(self, lat, lon, east, north):
        return lat + north / self.m, lon + east / (self.m * self.c)

    def vec(self, a, b):  # east, north in metres
        return (b[1] - a[1]) * self.m * self.c, (b[0] - a[0]) * self.m


def mix(a, b, t):
    return a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t


def noise(x, salt):
    """Smooth 0..1 value noise along one axis."""
    i = math.floor(x)
    t = x - i
    a, b = random.Random(salt * 7919 + i).random(), random.Random(salt * 7919 + i + 1).random()
    return a + (b - a) * t * t * (3 - 2 * t)


def clamp(x, lo=0.0, hi=1.0):
    return min(hi, max(lo, x))


def make_look_fall(net, k, t, top, drop, cause, rng, out):
    """--look: the same site with nothing picked from a list - notches, joint blocks, beds, face angle, pool and debris all
    vary continuously with the rock, the drop and the river. All values GUESSES."""
    p = net.cp[k]
    a, b = net.a(k), net.b(k)
    pos = mix(a, b, t)
    geo = Geo(net, *pos)
    fe, fn = geo.vec(a, b)
    n = math.hypot(fe, fn) or 1.0
    fe, fn = fe / n, fn / n
    re, rn = fn, -fe
    half = p["wa"] + (p["wb"] - p["wa"]) * t
    width = 2 * half * rng.uniform(1.05, 1.5)
    hard = max(p["hardA"], 0.1)
    contrast = cause.get("contrast", 0.4)
    slope = 45 + 41 * clamp((contrast - 0.12) / 0.45 + rng.gauss(0, 0.18))
    if "fault" in cause.get("why", ""):
        slope = min(slope, rng.uniform(50, 68))
    face = "undercut" if slope >= 80 and contrast >= 0.45 else "slide"
    out.append("fall %.2f %.2f %s %.0f   # link %d: %s, drop %.1f, contrast %.2f, look" % (top, top - drop, face, slope, k, cause.get("why", "demo"), drop, contrast))
    # The lip: a few notches where the water has worn in (one deepest), joint blocks that stand forward or have fallen
    # away, roughness on top; blocks standing above the water split it.
    joint = rng.uniform(1.2, 2.2) + 2.0 * hard
    depth = clamp(p["da"], 0.6, 1.4)
    notches = [(rng.uniform(-0.28, 0.28), rng.uniform(0.09, 0.17), 1.0)]
    for _ in range(int(width / rng.uniform(7.0, 14.0))):
        notches.append((rng.uniform(-0.42, 0.42), rng.uniform(0.03, 0.09), rng.uniform(0.25, 0.8)))
    salt = rng.randrange(1 << 20)
    steps = max(8, int(width / 0.55))
    skew = rng.uniform(-0.3, 0.3)
    main = notches[0][0]
    for i in range(steps + 1):
        u = -width / 2 + width * i / steps
        x = u / width
        wet = max(d * math.exp(-((x - c) / w) ** 2) for c, w, d in notches)
        block = math.floor(u / joint + noise(u / joint, salt + 1))
        br = random.Random(salt + 31 * block).uniform(-1, 1)
        crest = -depth * wet - 0.07 + 0.22 * br + 0.5 * (noise(u / 1.3, salt + 2) - 0.5) + 0.2 * (noise(u / 0.6, salt + 3) - 0.5)
        stand = noise(u / 2.1, salt + 4) - 0.68
        if stand > 0:
            crest += 3.2 * stand * (1.0 - 0.8 * wet)
        edge = clamp((abs(x) - 0.42) / 0.08)
        crest = crest + (0.6 - crest) * edge
        s = (skew * u - (1.0 - 0.6 * hard) * min(8.0, 0.3 * drop + 2.0) * wet + 0.35 * joint * br
             + 1.6 * (noise(u / 5.0, salt + 5) - 0.5))
        lat, lon = geo.off(*pos, re * u + fe * s, rn * u + fn * s)
        out.append("lip %.7f %.7f %.2f" % (lat, lon, crest))
    # Beds down the face: each contact keeps a ledge as wide as its bed is hard (most keep none).
    z, run, tiers = 0.0, 0.0, []
    while True:
        z += rng.lognormvariate(math.log(1.2 + 0.12 * drop), 0.5)
        if z > drop - 1.2:
            break
        ledge = (rng.random() - 0.45) * (2.0 + 0.25 * drop) * (0.5 + contrast)
        if ledge > 0.25 and len(tiers) < 4:
            tiers.append((z, ledge))
    done = 0.0
    for z, ledge in tiers:
        share = (z - done) / drop
        out.append("tier %.3f %.2f" % (share, ledge))
        done = z
        run += ledge
    if face == "slide":
        run += drop / math.tan(math.radians(slope))
    else:
        run += 0.6 * (len(tiers) + 1)
    size = min(1.0, math.sqrt(p["q"] / 30e6))
    fallen = clamp((slope - 45) / 30.0)  # a slide digs little
    rx = max(2.0, (0.2 * drop + 0.5 * half) * rng.uniform(0.7, 1.35) * (0.5 + 0.5 * fallen))
    out.append("pool %.1f %.1f %.1f %.1f %.2f" % (run + 0.6 * rx, main * width, rx, rx * rng.uniform(0.6, 1.5),
                                                  clamp((0.5 + 0.2 * drop * size + 0.6 * (1 - hard)) * (0.3 + 0.7 * fallen), 0.3, 4.0)))
    for _ in range(int(8 + drop * rng.uniform(0.6, 1.4))):
        side = rng.uniform(-0.65, 0.65) * width
        if abs(side / width - main) < 0.18 and rng.random() < 0.8:
            continue
        down = run + abs(rng.gauss(0, 0.35 * drop + 3.0))
        r = clamp(rng.lognormvariate(math.log(0.3 * joint), 0.55), 0.4, 4.5)
        out.append("boulder %.1f %.1f %.1f %.1f" % (down, side, r, r * rng.uniform(0.5, 1.2)))
    return pos, (fe, fn), half, run


def look_reach(net, k, la, lb, wa, wb, slope, link, rocks):
    """--look: a steep reach as uneven steps of 0.2-0.5 m (more only where the steps would be under 2 m apart) with flat
    water between, their spacing, riser length and rocks each their own."""
    rng = random.Random(k * 104729 + 11)
    a, b = net.a(k), net.b(k)
    length = max(1.0, net.cp[k]["len"])
    total = la - lb
    n = int(max(1, min(math.ceil(total / 0.35), length / 2.0)))
    hs = [rng.uniform(0.2, 0.5) for _ in range(n)]
    gaps = [h * rng.uniform(0.5, 1.6) for h in hs]
    hs = [h * total / sum(hs) for h in hs]
    gaps = [g / sum(gaps) for g in gaps]
    geo = Geo(net, *a)
    fe, fn = geo.vec(a, b)
    norm = math.hypot(fe, fn) or 1.0
    t0, level = 0.0, la
    for i in range(n):
        t1 = 1.0 if i == n - 1 else t0 + gaps[i]
        low = lb if i == n - 1 else level - hs[i]
        riser = min(0.6 * (t1 - t0), rng.uniform(0.7, 2.2) / length)
        link(t0, t0 + riser, level, low)
        link(t0 + riser, t1, low, low)
        half = wa + (wb - wa) * t0
        for _ in range(int((t1 - t0) * length * (0.1 + 2.0 * min(0.15, slope)) * rng.uniform(0.2, 1.5) + rng.random())):
            along = t0 + rng.uniform(-0.1, 1.0) * (t1 - t0)
            side = rng.uniform(-1.3, 1.3) * half
            r = clamp(rng.lognormvariate(math.log(0.45 + 4.0 * min(0.15, slope)), 0.5), 0.3, 3.5)
            q = mix(a, b, along)
            lat, lon = geo.off(*q, fn / norm * side, -fe / norm * side)
            rocks.append("rock %.7f %.7f %.1f %.1f" % (lat, lon, r, r * rng.uniform(0.4, 1.1)))
        t0, level = t1, low


def make_fall(net, k, t, top, drop, cause, rng, out, rocks=True):
    """The fall records at share t of link k. Returns (position, downstream unit (e, n), half width, foot run)."""
    if net.look:
        return make_look_fall(net, k, t, top, drop, cause, rng, out)
    p = net.cp[k]
    a, b = net.a(k), net.b(k)
    pos = mix(a, b, t)
    geo = Geo(net, *pos)
    fe, fn = geo.vec(a, b)
    n = math.hypot(fe, fn) or 1.0
    fe, fn = fe / n, fn / n
    re, rn = fn, -fe  # right of the flow
    half = p["wa"] + (p["wb"] - p["wa"]) * t
    width = 2 * half * rng.uniform(1.15, 1.6)
    hard = max(p["hardA"], 0.1)
    contrast = cause.get("contrast", 0.4)
    if "fault" in cause.get("why", ""):
        face, slope = "slide", rng.uniform(50, 68)
    elif contrast >= 0.45 and drop >= 6:
        face, slope = "undercut", 85
    elif contrast >= 0.3:
        face, slope = "vertical", 85
    else:
        face, slope = "slide", rng.uniform(40, 60)
    out.append("fall %.2f %.2f %s %.0f   # link %d: %s, drop %.1f, contrast %.2f" % (top, top - drop, face, slope, k, cause.get("why", "demo"), drop, contrast))
    # The lip: joint blocks of a seeded spacing (GUESS for the design's joints), retreated upstream where the water is
    # deepest (headward retreat ~ water x bed weakness); rocks of the crest stand out between the strands.
    joint = rng.uniform(1.6, 2.5) + 2.5 * hard
    thalweg = rng.uniform(-0.3, 0.3)
    second = -thalweg + rng.uniform(-0.15, 0.15)
    depth = max(0.6, min(1.4, p["da"]))
    u = -width / 2
    skew = rng.uniform(-0.35, 0.35)
    while True:
        x = u / width
        wet = max(math.exp(-((x - thalweg) / 0.16) ** 2), 0.55 * math.exp(-((x - second) / 0.09) ** 2))
        crest = -depth * wet - 0.04 + rng.uniform(-0.18, 0.2)
        if rng.random() < 0.18:
            crest = rng.uniform(0.3, 0.9)
        s = skew * u - (1.0 - 0.6 * hard) * min(8.0, 0.35 * drop + 2.0) * wet + rng.uniform(-0.45, 0.45) * joint
        edge = abs(x) > 0.47
        lat, lon = geo.off(*pos, re * u + fe * s, rn * u + fn * s)
        out.append("lip %.7f %.7f %.2f" % (lat, lon, 0.6 if edge else crest))
        if u >= width / 2:
            break
        u = min(width / 2, u + joint * rng.uniform(0.6, 1.3))
    run = 0.0
    tiers = 0 if drop < 9 else rng.choice([0, 1, 1, 2]) if drop < 20 else rng.choice([1, 2, 2])
    left = 1.0
    for i in range(tiers):
        share = left * rng.uniform(0.3, 0.6)
        ledge = rng.uniform(1.5, 3.0 + 0.2 * drop)
        out.append("tier %.2f %.1f" % (share, ledge))
        left -= share
        run += ledge
    if face == "slide":
        run += drop / math.tan(math.radians(slope))
    run += 0.6 * (tiers + 1)
    size = min(1.0, math.sqrt(p["q"] / 30e6))
    if not (face == "slide" and slope < 55):
        rx = max(2.0, (0.25 * drop + 0.5 * half) * rng.uniform(0.8, 1.3))
        out.append("pool %.1f %.1f %.1f %.1f %.1f" % (run + 0.6 * rx, thalweg * width, rx, rx * rng.uniform(0.6, 1.4), min(4.0, 0.6 + 0.2 * drop * size + 0.6 * (1 - hard))))
    if rocks:
        # Debris: fallen blocks of the joint spacing, thickest below the dry parts of the lip.
        for _ in range(int(6 + drop * rng.uniform(0.4, 1.0))):
            side = rng.uniform(-0.65, 0.65) * width
            if abs(side / width - thalweg) < 0.2 and rng.random() < 0.75:
                continue
            down = run + abs(rng.gauss(0, 0.35 * drop + 3.0))
            r = max(0.5, rng.lognormvariate(math.log(0.35 * joint), 0.45))
            out.append("boulder %.1f %.1f %.1f %.1f" % (down, side, min(r, 4.5), min(r, 4.5) * rng.uniform(0.6, 1.2)))
    return pos, (fe, fn), half, run


def build(net, outlet, variant, kind, seed, coastal=True):
    ids = net.basin(outlet)
    inbasin = set(ids)
    rng = random.Random(seed * 100003 + outlet)
    coast = (40.0, 1.6) if (variant == "b" and kind == "lowland" and coastal) else None

    def shore(h):
        if not coast or h <= 0 or h >= coast[0]:
            return h
        return max(coast[0] * (h / coast[0]) ** coast[1], min(h, 0.3))

    net.use(variant)
    sites = {k: c for k in ids for c in [net.cause(k)] if c}
    la = {k: shore(net.cp[k]["la"]) for k in ids}
    lb = {k: shore(min(net.cp[k]["lb"], net.cp[k]["la"])) for k in ids}
    out = ["# seed 42 %s basin, outlet link %d, variant %s: %d links, %d caused falls" % (kind, outlet, variant, len(ids), len(sites))]
    out.append("drop " + " ".join(str(k) for k in ids))
    rocks, falls = [], []
    halfAt = {k: (net.cp[k]["wa"], net.cp[k]["wb"]) for k in ids}
    for k in ids:
        jit = random.Random(k * 7 + 3)
        halfAt[k] = (net.cp[k]["wa"] * jit.uniform(0.8, 1.25), net.cp[k]["wb"])
    for k in ids:
        d = net.cp[k]["down"]
        if d in inbasin:
            halfAt[k] = (halfAt[k][0], halfAt[d][0])
    for k in sorted(ids):
        p = net.cp[k]
        a, b = net.a(k), net.b(k)
        length = max(1.0, p["len"])
        wa, wb = halfAt[k]

        def link(t0, t1, l0, l1):
            q0, q1 = mix(a, b, t0), mix(a, b, t1)
            out.append("link %.7f %.7f %.2f %.2f %.2f %.7f %.7f %.2f %.2f %.2f" % (
                q0[0], q0[1], l0, wa + (wb - wa) * t0, p["da"], q1[0], q1[1], l1, wa + (wb - wa) * t1, p["da"]))

        if k in sites:
            c = sites[k]
            drop = la[k] - lb[k]  # the profile's own drop on this link; the levels stay the profile's
            if drop >= 4.0:
                link(0.0, 0.5, la[k], la[k])
                link(0.5, 1.0, lb[k], lb[k])
                falls.append((k, 0.5, la[k], drop, c))
                continue
        slope = net.slope(k, 0.5 * length)
        if net.look and slope >= 0.025 and la[k] - lb[k] > 0.3 and not p["lake"]:
            look_reach(net, k, la[k], lb[k], wa, wb, slope, link, rocks)
        elif slope >= 0.03 and la[k] - lb[k] > 0.6 and not p["lake"]:
            # Step-pool (3-6.5 %) or cascade: flat pools and steps under 1.5 m, each pool held under the straight line.
            spacing = max(7.0, (3.0 if slope < 0.065 else 1.8) * 2 * wa)
            n = max(1, min(12, int(round(length / spacing)), ), int(math.ceil((la[k] - lb[k]) / 1.4)))
            for i in range(n):
                t0, t1 = i / n, (i + 1) / n
                hold = la[k] + (lb[k] - la[k]) * t1
                before = la[k] + (lb[k] - la[k]) * t0
                link(t0, t0 + 0.12 / n, before, hold)   # the step
                link(t0 + 0.12 / n, t1, hold, hold)     # the pool
                geo = Geo(net, *a)
                fe, fn = geo.vec(a, b)
                norm = math.hypot(fe, fn) or 1.0
                half = wa + (wb - wa) * t0
                per = 4 if slope >= 0.065 else 2
                for _ in range(per + rng.randrange(3)):
                    along = t0 + rng.uniform(-0.03, 0.12 if slope < 0.065 else 0.9) / n
                    side = rng.uniform(-1.3, 1.3) * half
                    r = rng.lognormvariate(math.log(0.6 + 4.0 * min(0.15, slope)), 0.4)
                    q = mix(a, b, along)
                    lat, lon = geo.off(*q, fn / norm * side, -fe / norm * side)
                    rocks.append("rock %.7f %.7f %.1f %.1f" % (lat, lon, min(r, 3.5), min(r, 3.5) * rng.uniform(0.5, 1.0)))
        else:
            link(0.0, 1.0, la[k], lb[k])
    info = []
    for k, t, top, drop, c in falls:
        pos, dirv, half, run = make_fall(net, k, t, top, drop, c, random.Random(seed * 31 + k), out)
        info.append(dict(k=k, pos=pos, dir=dirv, half=half, run=run, top=top, drop=drop, q=net.cp[k]["q"]))
    out.extend(rocks)
    if variant == "b":
        out.extend(grid(net, ids, la, coast))
    return out, info


def grid(net, ids, la, coast, cell=50.0, reach=300.0):
    """The 50 m ground written back: each cell takes the level change of the river nodes near it."""
    lats = [net.cp[k]["lat"] for k in ids]
    lons = [net.cp[k]["lon"] for k in ids]
    lat0, lon0 = min(lats), min(lons)
    geo = Geo(net, lat0, lon0)
    pad = reach + cell
    lat0, lon0 = geo.off(lat0, lon0, -pad, -pad)
    ex, ny_ = geo.vec((lat0, lon0), (max(lats), max(lons)))
    nx, ny = int((ex + pad) / cell) + 2, int((ny_ + pad) / cell) + 2
    acc = {}
    for k in ids:
        e, n = geo.vec((lat0, lon0), net.a(k))
        d = net.step12[k] - net.game[k]  # the 50 m ground written back
        if coast and 0 < net.game[k] < coast[0]:  # the coast map itself does the lowering there
            d = 0.0
        r = int(reach / cell) + 1
        for j in range(max(0, int(n / cell) - r), min(ny, int(n / cell) + r + 1)):
            for i in range(max(0, int(e / cell) - r), min(nx, int(e / cell) + r + 1)):
                dist = math.hypot(i * cell - e, j * cell - n)
                if dist > reach:
                    continue
                w = 1.0 / (dist + 20.0) ** 2
                c = acc.setdefault((i, j), [0.0, 0.0, 1e9])
                c[0] += w * d
                c[1] += w
                c[2] = min(c[2], dist)
    out = ["valleycut off"]
    if coast:
        out.append("coast %.0f %.2f" % coast)
    out.append("grid %.7f %.7f %.0f %d %d" % (lat0, lon0, cell, nx, ny))
    for j in range(ny):
        row = []
        for i in range(nx):
            c = acc.get((i, j))
            if not c:
                row.append("x")
            else:
                fade = min(1.0, max(0.0, (reach - c[2]) / (0.6 * reach)))
                row.append("%.2f" % (c[0] / c[1] * fade))
        out.append(" ".join(row))
    return out


def views(net, outlet, info, step1=()):
    """Cameras by a rule fixed before rendering: eye level at 1/3 and 2/3 of the trunk (from its source), at the largest
    fall, then 200 m over it and straight down on it. No fall: the last two on the trunk's middle. The scenario moves an
    eye camera round its subject until it can see it (RAYLIBGAME_DEVPATCH_PICK)."""
    trunk = [outlet]
    while net.up.get(trunk[-1]):
        trunk.append(max(net.up[trunk[-1]], key=lambda i: net.cp[i]["q"]))
    trunk.reverse()  # source to outlet
    total = sum(net.cp[k]["len"] for k in trunk)

    def site(share):
        s = 0.0
        for k in trunk:
            s += net.cp[k]["len"]
            if s >= share * total:
                break
        geo = Geo(net, *net.a(k))
        fe, fn = geo.vec(net.a(k), net.b(k))
        norm = math.hypot(fe, fn) or 1.0
        return dict(k=k, pos=net.a(k), dir=(fe / norm, fn / norm), half=net.cp[k]["wa"], run=10.0, top=net.cp[k]["la"], drop=0.0, q=net.cp[k]["q"])

    big = max(info, key=lambda f: f["drop"] * math.sqrt(f["q"])) if info else None
    spots = [("eye-third", site(1 / 3)), ("eye-twothirds", site(2 / 3))]
    if big:
        spots.append(("eye-fall", big))
    for f in step1:  # a step 1 fall elsewhere than the largest one gets its own camera
        if f["k"] != big["k"]:
            spots.append(("eye-fall-step1", f))
    out = []
    for name, f in spots:
        geo = Geo(net, *f["pos"])
        fe, fn = f["dir"]
        dist = f["run"] + max(22.0, 2.2 * f["drop"])
        eye = geo.off(*f["pos"], fe * dist, fn * dist)
        # never under today's water there: the same camera has to see its subject in the today picture too
        aim = max(f["top"] - 0.55 * f["drop"], net.game[f["k"]] + 0.5)
        out.append("view %s %.7f %.7f %.2f %.7f %.7f %.2f" % (name, eye[0], eye[1], f["top"] - f["drop"] + 2.0, f["pos"][0], f["pos"][1], aim + 0.5))
    if net.look:  # the steepest reach of some length that is no fall
        falls = {x["k"] for x in info}
        reach = [k for k in net.basin(outlet) if net.cp[k]["len"] > 30 and net.cp[k]["la"] - net.cp[k]["lb"] > 2 and k not in falls and not net.cp[k]["lake"]]
        if reach:
            k = max(reach, key=lambda i: net.cp[i]["q"] * min(0.15, (net.cp[i]["la"] - net.cp[i]["lb"]) / net.cp[i]["len"]))
            a, b = net.a(k), net.b(k)
            geo = Geo(net, *a)
            fe, fn = geo.vec(a, b)
            norm = math.hypot(fe, fn) or 1.0
            eye = geo.off(*mix(a, b, 0.9), fn / norm * 7.0, -fe / norm * 7.0)
            at = mix(a, b, 0.35)
            drop = net.cp[k]["la"] - net.cp[k]["lb"]
            out.append("view eye-cascade %.7f %.7f %.2f %.7f %.7f %.2f" % (eye[0], eye[1], net.cp[k]["lb"] + 0.3 * drop + 4.0, at[0], at[1], net.cp[k]["la"] - 0.35 * drop))
    f = big or site(0.5)
    floor = max(f["top"] - f["drop"], net.game[f["k"]] + 0.5)
    geo = Geo(net, *f["pos"])
    fe, fn = f["dir"]
    eye = geo.off(*f["pos"], fe * 230 + fn * 110, fn * 230 - fe * 110)
    out.append("view high %.7f %.7f %.2f %.7f %.7f %.2f" % (eye[0], eye[1], f["top"] + 200, f["pos"][0], f["pos"][1], floor))
    eye = geo.off(*f["pos"], 0.5, 0.0)
    out.append("view plan %.7f %.7f %.2f %.7f %.7f %.2f" % (eye[0], eye[1], f["top"] + 260, f["pos"][0], f["pos"][1], floor))
    return out


def demo(net, seed):
    """One hand-made fall: 12 m on a straight piece of a mid-sized river, with its links."""
    def good(p):
        return 6e6 < p["q"] < 15e6 and p["la"] - p["lb"] > 6 and p["down"] in net.cp and p["len"] > 45 and net.up.get(p["k"]) and not p["lake"] and p["la"] > 40
    cands = sorted((p for p in net.cp.values() if good(p)), key=lambda p: -(p["la"] - p["lb"]))
    if not cands:
        sys.exit("no demo link")
    p = cands[len(cands) // 4]
    k = p["k"]
    top, foot = p["la"], p["lb"]
    drop = min(12.0, top - foot)
    a, b = net.a(k), net.b(k)
    out = ["# hand-made fall on link %d" % k, "drop %d" % k]
    m = mix(a, b, 0.4)
    out.append("link %.7f %.7f %.2f %.2f %.2f %.7f %.7f %.2f %.2f %.2f" % (a[0], a[1], top, p["wa"], p["da"], m[0], m[1], top, p["wa"], p["da"]))
    out.append("link %.7f %.7f %.2f %.2f %.2f %.7f %.7f %.2f %.2f %.2f" % (m[0], m[1], top - drop, p["wa"], p["da"], b[0], b[1], foot, p["wb"], p["da"]))
    pos, dirv, half, run = make_fall(net, k, 0.4, top, drop, dict(why="demo", contrast=0.5), random.Random(seed), out)
    info = [dict(k=k, pos=pos, dir=dirv, half=half, run=run, top=top, drop=drop, q=p["q"])]
    return out, info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("census")
    ap.add_argument("--basins", action="store_true")
    ap.add_argument("--demo", action="store_true")
    ap.add_argument("--kind", choices=list(AREA))
    ap.add_argument("--variant", choices=["a", "b"], default="a")
    ap.add_argument("--outlet", type=int)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--census-dir", required=True, help="solve.cpp's levelsC_* and sites2_C_* files")
    ap.add_argument("--nocoast", action="store_true")
    ap.add_argument("--look", action="store_true", help="step 1 look (RAYLIBGAME_STEP1_LOOK=1 draws it): continuous lip, beds and reaches")
    ap.add_argument("--out")
    args = ap.parse_args()
    net = Net(args.census)
    net.load_profiles(args.census_dir, 2571218620)
    net.look = args.look
    net.use("b")  # basins are chosen by the step 1+2 falls
    if args.basins:
        for kind in AREA:
            c = candidates(net, kind)
            chosen = pick(c)
            rich = max(c, key=lambda x: x["falls"] / max(0.1, x["km"])) if c else None
            print("%s: %d basins; caused falls per basin %s" % (kind, len(c), sorted(x["falls"] for x in c)))
            print("  median:", chosen)
            print("  cause-rich:", rich)
        return
    if args.demo:
        out, info = demo(net, args.seed)
        out += views(net, info[0]["k"], info)
    else:
        outlet = args.outlet if args.outlet is not None else pick(candidates(net, args.kind))["outlet"]
        other = build(net, outlet, "b", args.kind, args.seed, False)[1]
        out, info = build(net, outlet, args.variant, args.kind, args.seed, not args.nocoast)
        net.use("b")
        first = build(net, outlet, "a", args.kind, args.seed, False)[1]
        net.use("b")
        out += views(net, outlet, other, first[:1])  # the same subjects in every variant: step 1+2's
        if not info:
            print("this basin has no caused fall")
    open(args.out, "w").write("\n".join(out) + "\n")
    print("wrote", args.out, "falls", len(info), [round(f["drop"], 1) for f in info])


if __name__ == "__main__":
    main()
