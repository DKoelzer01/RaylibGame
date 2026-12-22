#!/usr/bin/env python3
"""PreToolUse (Read) size hint: Python port of read-size.ps1 (#4823, #3584).

A Read with no `limit` that would return more than 600 lines is refused (permissionDecision deny) with the line count.
Images, PDFs, notebooks, network paths and missing files are never touched. Fails open. Off switch: RAYLIBGAME_READ_SIZE=0.
Difference from the .ps1: no /c/... to c:/ path rewrite (Linux paths).
"""
import json
import os
import re
import sys

MAX_LINES = 600


def get_read_overflow(tool_input):
    """The file's line count when the Read must be refused, else None."""
    path = str(tool_input.get('file_path') or '')
    if not path or tool_input.get('limit') not in (None, ''):
        return None
    if re.match(r'\\\\|//', path) or re.search(r'\.(png|jpe?g|gif|webp|bmp|ico|svg|pdf|ipynb)$', path, re.I):
        return None
    if not os.path.isfile(path):
        return None
    with open(path, encoding='utf-8', errors='replace') as fh:
        n = sum(1 for _ in fh)
    off = str(tool_input.get('offset') or '')
    rest = n - max(0, (int(off) if off.isdecimal() else 0) - 1)
    return n if rest > MAX_LINES else None


def decide(hook, env):
    """The deny JSON to print, or '' to allow."""
    if env.get('RAYLIBGAME_READ_SIZE') == '0' or hook.get('tool_name') != 'Read':
        return ''
    ti = hook.get('tool_input') or {}
    n = get_read_overflow(ti)
    if n is None:
        return ''
    why = ("read-size (#3584): %s has %d lines; a whole-file Read stays in the context for every later call. Re-call Read "
           "with offset and limit (e.g. limit 200), or for source use code_outline / code_body / code_grep first."
           % (ti.get('file_path'), n))
    return json.dumps({'hookSpecificOutput': {'hookEventName': 'PreToolUse', 'permissionDecision': 'deny',
                                              'permissionDecisionReason': why}}, separators=(',', ':'))


def main():
    try:
        out = decide(json.loads(sys.stdin.read()), os.environ)
        if out:
            sys.stdout.write(out + '\n')
    except Exception:
        pass
    return 0


if __name__ == '__main__':
    sys.exit(main())
