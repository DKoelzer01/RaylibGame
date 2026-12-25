#!/usr/bin/env python3
"""Makes a playtest zip of a staging commit from its green CI run (#5593).

  python3 tools/playtest_zip.py <commit> [--out DIR] [--checklist FILE] [--exe FILE]

<commit> must be on origin/staging, and its push run of "PR checks" must have passed: static checks, the Windows and
Linux builds with their unit tests, and all 8 null-GL scenario shards (skipped does not count). game.exe is that run's
artifact game-exe-windows (kept 7 days): CI's Release (-O3) w64devkit build with GNS. phonon.dll is the Steam Audio
release pinned in the commit's tools/fetch_steamaudio.sh, resources/ is the commit's without resources/ai/evals/
(only unit tests and llmrun read it). Writes
DIR/<today>/RaylibGame-playtest-<today>[b,c,...].zip; an existing file is never overwritten.
--checklist adds FILE as CHECKLIST.md. --exe takes a game.exe you supply instead of the artifact (VERSION.txt says so).
Needs git, gh (GH=path if not on PATH) and network. Runs on Linux; no build happens here.
"""
import argparse
import datetime
import hashlib
import io
import json
import os
import re
import shutil
import string
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
import zipfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GH = os.environ.get("GH") or shutil.which("gh") or os.path.expanduser("~/.local/bin/gh")
ARTIFACT = "game-exe-windows"
REQUIRED_JOBS = ["Static checks", "Windows build + unit tests (w64devkit)",
                 "Linux build (headless server, GNS)"] + [f"Windows unit tests {n}/3" for n in range(1, 4)] + [f"Linux unit tests {n}/3" for n in range(1, 4)] + [f"Null-GL scenarios {n}/8" for n in range(1, 9)]
LEFT_OUT = "resources/ai/evals/"


def run(*cmd):
    p = subprocess.run(cmd, cwd=REPO, capture_output=True)
    if p.returncode:
        sys.exit(f"{' '.join(cmd)}: {p.stderr.decode(errors='replace').strip()}")
    return p.stdout


def not_green(sha):
    """Returns (run id, None) for the commit's green push run, else (None, why not)."""
    runs = json.loads(run(GH, "run", "list", "--workflow", "pr-checks.yml", "--branch", "staging", "--event", "push",
                          "--commit", sha, "--json", "databaseId,status,conclusion"))
    if not runs:
        return None, "no push run of PR checks for this commit (only the tip of each push gets one)"
    why = []
    for r in runs:
        if r["conclusion"] != "success":
            why.append(f"run {r['databaseId']}: {r['conclusion'] or r['status']}")
            continue
        jobs = json.loads(run(GH, "run", "view", str(r["databaseId"]), "--json", "jobs"))["jobs"]
        got = {j["name"]: j["conclusion"] for j in jobs}
        bad = [f"{n}: {got.get(n, 'missing')}" for n in REQUIRED_JOBS if got.get(n) != "success"]
        if not bad:
            return r["databaseId"], None
        why.append(f"run {r['databaseId']}: " + ", ".join(bad))
    return None, "; ".join(why)


def phonon_dll(sha):
    script = run("git", "show", f"{sha}:tools/fetch_steamaudio.sh").decode()
    ver = re.search(r"^SA_VERSION=(\S+)", script, re.M).group(1)
    digest = re.search(r"^SA_SHA256=(\S+)", script, re.M).group(1)
    cache = os.path.expanduser("~/.cache/raylib-playtest")
    path = os.path.join(cache, f"steamaudio_{ver}.zip")
    os.makedirs(cache, exist_ok=True)
    if not os.path.exists(path):
        url = f"https://github.com/ValveSoftware/steam-audio/releases/download/v{ver}/steamaudio_{ver}.zip"
        print(f"downloading {url} (once, ~180 MB)")
        with urllib.request.urlopen(url, timeout=60) as r, open(path + ".part", "wb") as f:
            shutil.copyfileobj(r, f)
        os.replace(path + ".part", path)
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    if h.hexdigest() != digest:
        sys.exit(f"{path}: SHA-256 differs from the pinned one; delete it and run again")
    with zipfile.ZipFile(path) as z:
        return z.read("steamaudio/lib/windows-x64/phonon.dll")


def resources(sha):
    """Returns {path: bytes} of the commit's resources/ files that go into the zip."""
    files = {}
    with tarfile.open(fileobj=io.BytesIO(run("git", "archive", "--format=tar", sha, "resources"))) as tar:
        for m in tar:
            if m.isfile() and not m.name.startswith(LEFT_OUT):
                files[m.name] = tar.extractfile(m).read()
    return files


def publish(tmp, folder, stem):
    """Links tmp to the first free name; os.link fails on an existing file, so nothing is ever overwritten."""
    for suffix in [""] + list(string.ascii_lowercase[1:]):
        path = os.path.join(folder, f"{stem}{suffix}.zip")
        try:
            os.link(tmp, path)
            return path
        except FileExistsError:
            pass
    sys.exit(f"{folder}: every name from {stem}.zip to {stem}z.zip is taken")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("commit")
    ap.add_argument("--out", default="/mnt/storage/files/claude-media/playtest")
    ap.add_argument("--checklist")
    ap.add_argument("--exe")
    a = ap.parse_args()

    run("git", "fetch", "-q", "origin", "staging")
    sha = run("git", "rev-parse", "--verify", a.commit + "^{commit}").decode().strip()
    if subprocess.run(["git", "merge-base", "--is-ancestor", sha, "origin/staging"], cwd=REPO).returncode:
        sys.exit(f"{sha[:9]} is not on origin/staging")
    run_id, why = not_green(sha)
    if why:
        sys.exit(f"{sha[:9]} is not fully green: {why}\nGreen runs: gh run list --workflow pr-checks.yml "
                 "--branch staging --event push --status success")

    with tempfile.TemporaryDirectory() as scratch:
        exe = a.exe
        if not exe:
            run(GH, "run", "download", str(run_id), "--name", ARTIFACT, "--dir", scratch)
            exe = os.path.join(scratch, "game.exe")
        with open(exe, "rb") as f:
            game = f.read()
    if game[:2] != b"MZ":
        sys.exit("game.exe is not a Windows executable")

    date = datetime.date.today().isoformat()
    top = f"RaylibGame-playtest-{date}/"
    commit_date = run("git", "show", "-s", "--format=%cs", sha).decode().strip()
    version = f"staging {sha[:9]} ({commit_date})\r\nCI run {run_id}\r\n"
    if a.exe:
        version += "game.exe supplied by hand (--exe): not checked against this commit\r\n"
    files = {"game.exe": game, "phonon.dll": phonon_dll(sha), "VERSION.txt": version.encode()}
    if a.checklist:
        with open(a.checklist, "rb") as f:
            files["CHECKLIST.md"] = f.read()
    files.update(resources(sha))

    folder = os.path.join(a.out, date)
    os.makedirs(folder, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=folder, suffix=".part")
    try:
        with os.fdopen(fd, "wb") as f, zipfile.ZipFile(f, "w", zipfile.ZIP_DEFLATED) as z:
            for name, data in files.items():
                z.writestr(top + name, data)
        os.chmod(tmp, 0o664)
        path = publish(tmp, folder, f"RaylibGame-playtest-{date}")
    finally:
        os.unlink(tmp)
    print(f"{path}: {len(files)} files, {os.path.getsize(path)} bytes")


if __name__ == "__main__":
    main()
