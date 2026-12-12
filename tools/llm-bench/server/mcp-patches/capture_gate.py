"""Pixel-stat gate and baseline diff for captures (#3716): inlined into server.py by
patch_mcp_context.py; thresholds are GUESS values."""
import os

GATE_BLACK_MEAN = 6.0     # GUESS: luma mean below = black frame
GATE_BLACK_COVER = 0.95   # GUESS: near-black share above = black frame
GATE_BLANK_STD = 1.5      # GUESS: stddev below = blank single-colour frame
GATE_MAGENTA_COVER = 0.5  # GUESS: magenta share above = saturated garbage
GATE_WHITE_COVER = 0.98   # GUESS: near-white share above = saturated garbage
GATE_FROZEN_DELTA = 0.02  # GUESS: frame change below % = frozen
GATE_FROZEN_MIN = 3       # GUESS: min deltas to call a run frozen
GATE_DIFF_STEP = 12       # GUESS: per-pixel luma change above = changed


def capture_gate(stats, deltas):
    """Return failure strings for the sampled frames; empty list = pass.

    stats: per sampled frame a dict with mean, std (0-255) and black, white,
    magenta shares (0-1). deltas: consecutive-frame change percents.
    """
    failures = []
    means = [s["mean"] for s in stats]
    stds = [s["std"] for s in stats]
    if means and all(m < GATE_BLACK_MEAN for m in means):
        failures.append("all-black frame set: mean luma below %.1f/255" % GATE_BLACK_MEAN)
    elif stds and all(s < GATE_BLANK_STD for s in stds):
        failures.append("blank frame set: nothing drawn (stddev below %.1f/255)" % GATE_BLANK_STD)
    for s in stats:
        if s["magenta"] > GATE_MAGENTA_COVER:
            failures.append("saturated frame: %d%% magenta (missing texture or shader error)"
                            % int(100 * s["magenta"]))
        elif s["white"] > GATE_WHITE_COVER or s["black"] > GATE_BLACK_COVER:
            share = max(s["white"], s["black"])
            failures.append("saturated frame: %d%% one colour" % int(100 * share))
    if len(deltas) >= GATE_FROZEN_MIN and max(deltas) < GATE_FROZEN_DELTA:
        failures.append("frozen run: max frame change %.3f%% < %.2f%%"
                        % (max(deltas), GATE_FROZEN_DELTA))
    return failures


def find_baseline(root, day, name):
    """Return root/<earlier day>/<name> for the first existing capture folder, else None."""
    days = sorted(d for d in os.listdir(root)
                  if d < day and os.path.isdir(os.path.join(root, d)))
    for d in reversed(days):
        candidate = os.path.join(root, d, name)
        if os.path.isdir(candidate):
            return candidate
    return None


def changed_fraction(dir_a, dir_b, limit=40):
    """Share (0-1) of compared pixels whose luma moved; None if either side is empty."""
    from PIL import Image as PImage, ImageChops

    def frames(d):
        return sorted(f for f in os.listdir(d) if f.startswith("frame_") and f.endswith(".png"))

    fa, fb = frames(dir_a), frames(dir_b)
    if not fa or not fb:
        return None
    # Sample ~limit pairs, so long runs stay cheap.
    step = max(1, -(-min(len(fa), len(fb)) // max(2, min(limit, 120))))
    changed = 0
    total = 0
    for a, b in zip(fa[::step], fb[::step]):
        ga = PImage.open(os.path.join(dir_a, a)).convert("L")
        gb = PImage.open(os.path.join(dir_b, b)).convert("L")
        ga.thumbnail((320, 320))
        if gb.size != ga.size:
            gb = gb.resize(ga.size)
        h = ImageChops.difference(ga, gb).point(
            lambda p: 255 if p > GATE_DIFF_STEP else 0).histogram()
        changed += h[255]
        total += sum(h) or 1
    return changed / total if total else None
