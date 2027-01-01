#!/usr/bin/env python3
"""Lookup gate: Python port of lookup-hint.ps1 (#4823; #1958, #2266).

PreToolUse (Bash, PowerShell, Grep): a call that searches or prints source files (src/, tests/, resources/) is refused,
unless every path it names is one of the branch's own changes, or deweyserver is unreachable. PostToolUse(Failure) on a
code_* lookup only logs a miss. Fails open. Off switch: RAYLIBGAME_LOOKUP_GATE=0. Log: ~/.claude/lookup-gate.log.
Differences from the .ps1: no stand-down for the Windows user-level runner; no /c/... to c:/ path rewrite; the branch's
own paths are compared case-sensitively (Linux file system); log and probe cache live under $HOME and $TEMP or /tmp.
PowerShell's -match ignores case and -cmatch does not: re.I below mirrors that.
"""
import datetime
import glob
import json
import os
import re
import subprocess
import sys
import time
import urllib.error
import urllib.request

PROBE_URL = 'https://mcp.tail68a71f.ts.net/mcp'
SOURCE_DIRS = ('src', 'tests', 'resources')
SRC_RE = re.compile(r'\b(src|tests|resources)([/\\]|\s|$|"|\*)', re.I)
ABS_RE = re.compile(r'^([A-Za-z]:|[\\/]|~)')
READER = (r'(?<![\w./\\$@:-])(grep|egrep|fgrep|rg|ag|ack|cat|bat|head|tail|sed|awk|gawk|perl|less|more|nl|strings|od|xxd|cut|'
          r'tac|(?i:select-string|get-content|sls|gc|type|findstr)|git\s+(grep|show|blame))(?![\w.\\/=:-])')
GIT_PATCH = r'(?<![\w-])git\s+log\b.*\s(-p|--patch|-L\S*)(\s|$)'
LISTER = r'^\s*(ls|find|(?i:Get-ChildItem|gci|dir)|git\s+ls-files)(?![\w.-])'
SEARCH_FIRST = r'^\s*(rg|ag|ack|git\s+grep|grep\s+(-\w+\s+)*-\w*[rR]\w*|grep\s.*--recursive|(?i:findstr\s.*/s\b))(?![\w.-])'
LIST_FIRST = r'^\s*(find|(?i:Get-ChildItem|gci|dir|ls)(\s.*)?\s-(?i:r\w*)|ls(\s.*)?\s-\w*R)\b'
DENY = ("LOOKUP REQUIRED (#1958, #2266, the user's rule: no hand searches of source): this searches or prints source files "
        "with a shell command or Grep. Use the deweyserver lookups: mcp__deweyserver__code_find(symbol), code_refs(symbol), "
        "code_outline(path), code_grep(pattern, path_glob, branch) (branch: staging, ladder or develop only, not a feature "
        "branch; load once with ToolSearch \"select:mcp__deweyserver__code_find,mcp__deweyserver__code_refs,"
        "mcp__deweyserver__code_outline,mcp__deweyserver__code_grep\"), then Read the lines they point at with offset/limit. "
        "A lookup that finds nothing means try another lookup (a looser code_grep pattern, another branch), not a grep. "
        "Allowed without a lookup: files your branch changed or added, and only when every path in the call is such a file "
        "written out in full (src/engine/foo.cpp): a directory, a glob (src/**, *.cpp) or a path you did not change is "
        "searched like any other source.")


def is_repo_dir(d):
    return bool(d) and os.path.isdir(os.path.join(os.path.expanduser(d), 'src', 'engine'))


def _search_targets(first, cwd):
    """What a recursive search looks at: globs' matches, absolute paths, relative arguments that exist."""
    targets = []
    for a in [w for w in re.split(r'\s+', first) if w and not w.startswith('-')][1:]:
        a = a.replace('\\', '/')  # PowerShell's separator, as the .ps1 takes it
        absolute = bool(ABS_RE.match(a))
        full = a if absolute or not cwd else os.path.join(cwd, a)
        if re.search(r'[*?]', full):
            for m in glob.glob(os.path.expanduser(full)):
                m = os.path.abspath(m)
                parent = os.path.dirname(m)
                targets.append(parent if os.path.basename(m).lower() in SOURCE_DIRS and is_repo_dir(parent) else m)
        elif absolute:
            targets.append(a)
        elif os.path.exists(os.path.expanduser(full)):  # ~ stays in full after cd ~/x
            targets.append(full)
    return targets or [cwd]


def get_source_read(tool, tool_input, cwd):
    """None when the call reads no source; else {'text': where its paths come from, 'whole': bool, 'dir': cwd it reads in}.
    whole = it searches a whole checkout (no own-file exemption then)."""
    if tool == 'Grep':
        path = str(tool_input.get('path') or '')
        pattern_glob = str(tool_input.get('glob') or '')
        where = '%s %s' % (path, pattern_glob)
        if SRC_RE.search(where) or str(tool_input.get('type') or '').lower() in ('cpp', 'c', 'h', 'glsl'):
            return {'text': where, 'whole': False, 'dir': cwd}
        non_src = (re.search(r'^(tools|docs|build|\.github|\.claude)[/\\]', pattern_glob, re.I)
                   or re.search(r'^(\*\*/)?\*\.(md|sh|ps1|py|yml|yaml|json|log|cmake)$', pattern_glob, re.I))
        if is_repo_dir(path or cwd) and not non_src:
            return {'text': '', 'whole': True}
        return None
    cmd = str(tool_input.get('command') or '')
    if not cmd:
        return None
    # heredoc bodies and quoted text are text (PR bodies, patterns, messages), not paths to read
    c = re.sub(r'''(?s)<<-?\s*(['"]?)(\w+)\1([^\n]*)\n.*?\n[ \t]*\2[ \t]*(?=\r?\n|$)''', r'<<HEREDOC\3', cmd)
    c = re.sub(r"'[^']*'", "''", c)
    c = re.sub(r'"[^"]*"', '""', c)
    c = re.sub(r'(?<![\w-])(sed|perl)\s+(-\w+\s+)*-p?i\w*', 'EDIT', c)  # in-place edits print nothing
    d = cwd
    hit = None
    for seg in re.split(r'&&|\|\||;|(?<![>&|])&(?![>&])|\r?\n', c):
        m = re.match(r'\s*(cd|pushd|Set-Location|sl)\s+(\S+)', seg, re.I)
        if m:
            t = m.group(2)
            if t not in ("''", '""'):
                if ABS_RE.match(t):
                    d = t
                elif d:
                    d = os.path.join(d, t)
            continue
        if not any(re.search(p, seg, re.I) for p in (READER, LIST_FIRST, SEARCH_FIRST)):
            continue
        # a reader after a pipe reads source only when the first stage reads or lists files (ls src | xargs grep); after
        # git log, cmake or gh it filters their output
        stages = seg.split('|')
        first = stages[0]
        first_reads = bool(re.search(READER, first) or re.search(GIT_PATCH, first, re.I)
                           or (re.search(LISTER, first, re.I) and any(re.search(READER, s) for s in stages[1:])))
        if first_reads and SRC_RE.search(seg):
            if hit is None:
                hit = {'text': '', 'whole': False, 'dir': d}
            hit['text'] += ' ' + seg
            continue
        rest = seg.split('|', 1)
        reads_after = len(rest) == 2 and bool(re.search(READER, rest[1]) or re.search('-exec', first, re.I))
        if re.search(SEARCH_FIRST, first) or (re.search(LIST_FIRST, first, re.I)
                                              and (reads_after or re.search(r'\s-exec\s', first, re.I))):
            if any(is_repo_dir(t) for t in _search_targets(first, d)):
                return {'text': '', 'whole': True}
    return hit


def _git(cwd, *args):
    try:
        r = subprocess.run(['git', '-C', cwd] + list(args), capture_output=True, text=True, timeout=3)
        return r.stdout.split('\n') if r.returncode == 0 else []
    except Exception:
        return []


def reads_only_own_files(read, cwd):
    """True when every named source path is one of this branch's own changes (committed, staged, unstaged, untracked)."""
    if read['whole']:
        return False
    paths = []
    for m in re.finditer(r'(?<![\w:])(?:[\w.-]+:)?((?:src|tests|resources)/[\w./-]*)', read['text'].replace('\\', '/')):
        if re.match(r'[\w.-]+:(src|tests|resources)/', m.group(0), re.I):
            return False  # a path at another ref
        paths.append(m.group(1).rstrip('/.'))
    if not paths:
        return False
    cwd = os.path.expanduser(read.get('dir') or cwd)
    # the branch's own base: of staging and ladder, the one it differs from least
    changed = None
    for b in ('origin/staging', 'origin/ladder'):
        mb = _git(cwd, 'merge-base', 'HEAD', b)
        if not mb or not mb[0]:
            continue
        diff = [x for x in _git(cwd, 'diff', '--name-only', mb[0]) if x]
        if changed is None or len(diff) < len(changed):
            changed = diff
    changed = (changed or []) + _git(cwd, 'ls-files', '--others', '--exclude-standard', '--', *SOURCE_DIRS)
    return all(p in changed for p in paths)


def server_up(env):
    """Probed at most once a minute, 3 s timeout; the answer is cached in the temp dir."""
    probe = os.path.join(env.get('TEMP') or '/tmp', 'claude-lookup-probe.txt')
    now = int(time.time())
    try:
        with open(probe, encoding='ascii') as fh:
            parts = fh.readline().split()
        if len(parts) == 2 and now - int(parts[0]) <= 60:
            return parts[1] == 'up'
    except (OSError, ValueError):
        pass
    try:
        urllib.request.urlopen(urllib.request.Request(PROBE_URL, method='HEAD'), timeout=3).close()
        up = True
    except urllib.error.HTTPError:
        up = True  # any HTTP answer (401, 405...) means the server is there
    except Exception:
        up = False
    try:
        with open(probe, 'w', encoding='ascii') as fh:
            fh.write('%d %s\n' % (now, 'up' if up else 'down'))
    except OSError:
        pass
    return up


def _log(env, sid, what):
    try:
        path = os.path.join(env.get('HOME') or os.path.expanduser('~'), '.claude', 'lookup-gate.log')
        with open(path, 'a', encoding='ascii', errors='replace') as fh:
            fh.write('%s %s %s\n' % (datetime.datetime.now(datetime.timezone.utc).strftime('%Y-%m-%dT%H:%M:%S'), sid, what))
    except OSError:
        pass


def decide(hook, env):
    """The deny JSON to print, or '' to allow."""
    if str(env.get('RAYLIBGAME_LOOKUP_GATE', '')).lower() in ('0', 'false', 'off'):
        return ''
    sid = re.sub(r'[^A-Za-z0-9_-]', '', str(hook.get('session_id') or '')) or 'none'
    tool = str(hook.get('tool_name') or '')
    event = str(hook.get('hook_event_name') or '')
    if event == 'PostToolUseFailure':
        if tool.startswith('mcp__deweyserver__code_'):
            _log(env, sid, 'miss-failed ' + tool)
        return ''
    if event == 'PostToolUse':
        if tool.startswith('mcp__deweyserver__code_'):
            response = hook.get('tool_response')
            r = '' if response in (None, []) else json.dumps(response, separators=(',', ':'))
            if not r or re.search(r'total_hits\W{1,6}0\b|(results|matches|refs|symbols|definitions)\W{1,6}\[\s*\]|'
                                  r'not found|no match|not indexed|unknown branch|"?error\\?"\s*:', r, re.I):
                _log(env, sid, 'miss ' + tool)
        return ''
    cwd = str(hook.get('cwd') or env.get('CLAUDE_PROJECT_DIR') or '')
    ti = hook.get('tool_input') or {}
    read = get_source_read(tool, ti, cwd)
    if read is None:
        return ''
    if not server_up(env):
        _log(env, sid, 'allow server-down')
        return ''
    if reads_only_own_files(read, cwd):
        _log(env, sid, 'allow own')
        return ''
    if tool == 'Grep':
        shown = 'pattern=%s path=%s glob=%s type=%s' % tuple(ti.get(k) or '' for k in ('pattern', 'path', 'glob', 'type'))
    else:
        shown = str(ti.get('command') or '')
    _log(env, sid, 'deny %s %s' % (tool, re.sub(r'\s+', ' ', shown).strip()[:200]))
    return json.dumps({'hookSpecificOutput': {'hookEventName': 'PreToolUse', 'permissionDecision': 'deny',
                                              'permissionDecisionReason': DENY}}, separators=(',', ':'))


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
