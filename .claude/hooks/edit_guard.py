#!/usr/bin/env python3
"""PreToolUse (Edit|Write|MultiEdit|NotebookEdit) edit guard: Python port of edit-guard.ps1 + edit-guard-classify.ps1 (#4823, #3612).

The code_worker rule as a hook. A manual edit under src/, tests/, resources/ or tools/ of a RaylibGame checkout is refused
(exit 2, message on stderr) unless build/manual-edit.txt (gitignored) names an exception from docs/notes/code-worker.md on its
first line: failed-twice, visual-loop, big-refactor, protocol-save, server-down, one-line, hook-tests, merge-join,
s0-default (a Claude subagent on work for S0 as the default water; remove the keyword once S0 is the default),
local-mode (any task, only while ~/llm/LOCAL_MODE exists), or claude-only (only before Thu 2026-12-24 11:00 CST).
Fail open: any error exits 0. Off switch: RAYLIBGAME_EDIT_GUARD=0.
Differences from the .ps1: no stand-down for the Windows user-level runner (rg-run-current.ps1 does not exist on Linux);
path matching is case-sensitive (Linux file system); s0-default and local-mode exist only here (user, 2026-12-24).
Pure functions (get_guard_top, test_exception, test_raylibgame_root) are imported by tests/hooks/test_edit_guard.py.
"""
import json
import os
import sys
import time

# Thu 2026-12-24 11:00 CST: `claude-only` is refused from this instant on.
CLAUDE_ONLY_END = 1798131600
EXCEPTIONS = ('failed-twice', 'visual-loop', 'big-refactor', 'protocol-save', 'server-down', 'one-line', 'hook-tests',
              'merge-join', 's0-default')
GUARD_TOPS = ('src', 'tests', 'resources', 'tools')
MESSAGE = ("edit-guard: manual edits to src/, tests/, resources/, tools/ need a declared exception (docs/notes/code-worker.md). "
           "Declare it: write build/manual-edit.txt in the checkout; its first line names one of: failed-twice, visual-loop, "
           "big-refactor, protocol-save, server-down, one-line, hook-tests, merge-join, s0-default (until S0 is the default water), "
           "local-mode (only while ~/llm/LOCAL_MODE exists), claude-only (until Thu 2026-12-24 "
           "11:00 CST). The PR body must repeat it: "
           "\"manual edit: <file>, <why code_worker couldn't>\". Off: RAYLIBGAME_EDIT_GUARD=0.")


def get_guard_top(rel_path):
    """The guarded top-level folder a repo-relative path is under, else ''."""
    if not rel_path:
        return ''
    p = rel_path.replace('\\', '/').lstrip('/')
    first = p.split('/')[0]
    for t in GUARD_TOPS:
        if first.lower() == t and '/' in p:
            return t
    return ''


def local_mode_on(env):
    """True while local mode is on: ~/llm/LOCAL_MODE exists."""
    home = env.get('HOME')
    return bool(home) and os.path.exists(os.path.join(home, 'llm', 'LOCAL_MODE'))


def test_exception(marker_line, now=None, local_mode=False):
    """True when the first line of build/manual-edit.txt names an exception keyword valid at `now` (epoch)
    and, for `local-mode`, while local mode is on."""
    if not marker_line:
        return False
    low = marker_line.lower()
    if any(k in low for k in EXCEPTIONS):
        return True
    if 'local-mode' in low and local_mode:
        return True
    return 'claude-only' in low and (time.time() if now is None else now) < CLAUDE_ONLY_END


def test_raylibgame_root(root):
    """True when the checkout root has src/space and docs/notes/code-worker.md (any other repo is not guarded)."""
    if not root:
        return False
    return (os.path.isdir(os.path.join(root, 'src', 'space'))
            and os.path.isfile(os.path.join(root, 'docs', 'notes', 'code-worker.md')))


def decide(hook, env):
    """Return 0 (allow) or 2 (refuse) for a parsed hook JSON object."""
    if env.get('RAYLIBGAME_EDIT_GUARD') == '0':
        return 0
    cwd = hook.get('cwd') or env.get('CLAUDE_PROJECT_DIR') or os.getcwd()
    ti = hook.get('tool_input') or {}
    p = ti.get('file_path') or ti.get('notebook_path')
    if not p:
        return 0
    if not os.path.isabs(p):
        p = os.path.join(cwd, p)
    p = os.path.normpath(p)
    root = None
    d = os.path.dirname(p)
    while d:
        if os.path.exists(os.path.join(d, '.git')):
            root = d
            break
        parent = os.path.dirname(d)
        if parent == d:
            break
        d = parent
    if not root:
        return 0
    root_full = os.path.normpath(root).rstrip('/\\')
    if not p.startswith(root_full + os.sep):
        return 0
    rel = p[len(root_full) + 1:]
    if not test_raylibgame_root(root):
        return 0
    if not get_guard_top(rel):
        return 0
    m = os.path.join(root, 'build', 'manual-edit.txt')
    if os.path.isfile(m):
        with open(m, encoding='utf-8', errors='replace') as f:
            line = f.readline().rstrip('\r\n')
        if test_exception(line, local_mode=local_mode_on(env)):
            return 0
    sys.stderr.write(MESSAGE + '\n')
    return 2


def main():
    try:
        hook = json.loads(sys.stdin.read())
        if not isinstance(hook, dict):
            return 0
        return decide(hook, os.environ)
    except Exception:
        return 0


if __name__ == '__main__':
    sys.exit(main())
