#!/usr/bin/env python3
"""PostToolUse (Edit|Write) build check: Python port of build-check.ps1 (#4823; #1197, #1378, #1477, #2669).

After a C++ source edit, rebuild <checkout of the edited file>/build/check and report errors (or warnings in that file)
on stderr with exit 2. Skips when the checkout is not configured or someone else holds a quiet slot. Fails open.
Differences from the .ps1: low priority via nice, an flock file instead of a named mutex, no w64devkit PATH, the whole
process group is stopped at the deadline, the deadline shrinks by any time spent before the build (quiet check, lock
wait), and stdout and stderr are read as one stream.
"""
import fcntl
import hashlib
import json
import os
import re
import signal
import subprocess
import sys
import tempfile
import time

LOCK_WAIT = 90  # s to wait for another hook build of the same checkout
DEADLINE = 200  # s a build may run
TOTAL = 230     # s for wait + build; the hook timeout is 240


def find_checkout(path):
    """The first folder above path with both CMakeLists.txt and a .git entry, else None."""
    d = os.path.dirname(path)
    while True:
        if os.path.isfile(os.path.join(d, 'CMakeLists.txt')) and os.path.exists(os.path.join(d, '.git')):
            return d
        parent = os.path.dirname(d)
        if parent == d:
            return None
        d = parent


def _quiet_window(repo):
    slot = os.path.join(repo, 'tools', 'slot.sh')
    if not os.path.isfile(slot):
        return False
    try:
        return subprocess.run(['bash', slot, 'quiet-other'], cwd=repo, capture_output=True, timeout=10).returncode == 0
    except Exception:
        return False


def _lock(repo, env, wait):
    """An open, locked file for this checkout, or None when another build still holds it after `wait` seconds."""
    name = 'raylibgame-build-check-%s.lock' % hashlib.md5(repo.encode()).hexdigest()
    fh = open(os.path.join(env.get('TEMP') or '/tmp', name), 'a')
    end = time.monotonic() + wait
    while True:
        try:
            fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)
            return fh
        except BlockingIOError:
            if time.monotonic() >= end:
                fh.close()
                return None
            time.sleep(0.2)


def run_build(build, env, deadline):
    """(exit code, output lines); exit code None when stopped at the deadline."""
    with tempfile.TemporaryFile() as out:
        p = subprocess.Popen(['cmake', '--build', build, '-j', '4'], stdout=out, stderr=subprocess.STDOUT, env=dict(env),
                             start_new_session=True, preexec_fn=lambda: os.nice(10))
        try:
            rc = p.wait(timeout=deadline)
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL)
            p.wait()
            return None, []
        out.seek(0)
        return rc, out.read().decode('utf-8', errors='replace').splitlines()


def decide(hook, env, deadline=DEADLINE, lock_wait=LOCK_WAIT):
    """(exit code, stdout text, stderr text)."""
    allow = (0, '', '')
    path = str((hook.get('tool_input') or {}).get('file_path') or '')
    if not re.search(r'\.(cpp|cc|c|h|hpp)$', path, re.I):
        return allow
    path = os.path.normpath(os.path.join(str(hook.get('cwd') or os.getcwd()), path))
    repo = find_checkout(path)
    if not repo:
        return allow
    build = os.path.join(repo, 'build', 'check')
    if not os.path.isfile(os.path.join(build, 'CMakeCache.txt')):
        return allow
    start = time.monotonic()
    if _quiet_window(repo):
        return allow
    lock = _lock(repo, env, lock_wait)
    if not lock:
        return allow
    with lock:
        deadline = min(deadline, TOTAL - (time.monotonic() - start))
        rc, lines = run_build(build, env, deadline)
    leaf = os.path.basename(path)
    if rc is None:
        return (0, "build-check: the build after editing %s was stopped at %d s; this is not a failure. Run it through "
                   "tools/quiet.sh to see the result (it continues from the objects built so far).\n" % (leaf, deadline), '')
    if rc == 0:
        warns = [l for l in lines if re.search('warning:', l, re.I) and leaf.lower() in l.lower()][:10]
        if warns:
            return 2, '', 'build-check: build ok, but warnings in %s:\n%s\n' % (leaf, '\n'.join(warns))
        return allow
    errs = [l for l in lines if re.search(r'error:|undefined reference|Error [0-9]', l, re.I)][:25]
    if not errs:
        return (0, 'build-check: cmake exited %d after editing %s with no compiler error in its output (killed or disk '
                   'full?); last lines:\n%s\n' % (rc, leaf, '\n'.join(lines[-8:])), '')
    return 2, '', 'build-check: build/check failed after editing %s:\n%s\n' % (leaf, '\n'.join(errs))


def main():
    try:
        code, out, err = decide(json.loads(sys.stdin.read()), os.environ)
        sys.stdout.write(out)
        sys.stderr.write(err)
        return code
    except Exception:
        return 0


if __name__ == '__main__':
    sys.exit(main())
