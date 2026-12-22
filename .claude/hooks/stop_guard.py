#!/usr/bin/env python3
"""Stop hook: Python port of stop-guard.ps1 + stop-guard-classify.ps1 + stop-guard-queue.ps1 (#4823; #2466, #2560, #2951, #2966).

A topic session may not end its turn on announced work. A refusal is the JSON {"decision":"block","reason":...} on stdout, exit 0;
a stop that is allowed prints nothing and exits 0. Fails open: any error lets the stop through.
Allowed stops, in order: CLAUDE_LOCAL=1; RAYLIBGAME_STOP_GUARD=0; <main checkout>/build/stop-all-work exists; not a topic
session; build/restart-requested in the cwd; a fresh (< 3 min) $TMP/cw-wait-<session>.txt; then the queue check (an open,
unblocked item in docs/queues/<area>.txt refuses) and the announce-phrase check; cap of 5 refusals with no tool call between.
Differences from the .ps1: (1) a Linux lane checkout (/lanes/<name>/repo or /lanes/<name>/wt/<task>) also counts as a topic
session (LANE_RE); (2) no stand-down for the Windows user-level runner; (3) TEMP is $TEMP or /tmp (the rule of tools/cw-wait.sh), not $TMPDIR;
(4) the same gh lookups (issue state, run status) as the .ps1, all inside one 8 s budget (the hook timeout is 10 s), failing open;
(5) a lane checkout's stop-all-work file is <lane>/repo/build/stop-all-work;
(6) a final line "Next check|wake|run: <time>" is a schedule, not announced work (the .ps1 still refuses it).
Test hooks (same names as the .ps1 tests): RAYLIBGAME_STOP_ALL_FILE, RAYLIBGAME_STOP_GUARD_OPEN, RAYLIBGAME_STOP_GUARD_LIVE.
"""
import datetime
import json
import os
import re
import subprocess
import sys
import time

REPO = 'DKoelzer01/RaylibGame'
CAP = 5
TAIL_BYTES = 512 * 1024
BUDGET = 8.0  # seconds for all git/gh calls together; the hook timeout is 10 s
_deadline = [0.0]
LANE_RE = r'/lanes/[^/]+/(repo|wt)(/|$)'  # difference (1): Linux lane checkouts are topic sessions

# ---- classifier (stop-guard-classify.ps1) ----
STOP_QUEUE_DONE = [
    r'every item (in (my|the) queue )?(is |are )?(done|blocked)',
    r'queue (is )?(empty|done)',
    r'nothing (left|queued|ready) (to do|in my queue)',
]
STOP_ANNOUNCING = [
    r'(?im)^\W*next\b[^.\r\n]{0,12}:',
    r'(?i)\b(next up|up next)\b',
    r"(?i)\b(i.ll|i will|i.m going to|going to|let me) (now )?(start|begin|continue|carry on|move on|work on|take|build|fix|write|do|look|check|dispatch|watch|wait|bring|post|send|report|pick)",
    r'(?i)\b(i.m|i am) (now )?(continuing|carrying on|starting|moving on|working on)\b',
    r'(?i)\bcontinuing with\b',
    r'(?i)\bcarry on\b',
    r'(?i)\bnext,? i.ll\b',
    r'(?i)\b(then|after that|afterwards),? i.ll\b',
    r'(?i)\bonce (it|the run|that) (finishes|completes|is done)\b',
    r'(?im)^\W*(remaining|still to do|to do|plan)\b[^.\r\n]{0,12}:',
    r'(?i)\bthe next step\b',
    None,  # waiting/pausing/...: handled in _waiting_hit (the .NET variable-width lookbehind)
    r'(?im)^\W*now (doing|working on|running|starting)\b',
    r'(?i)\b(i.ll|i will)\s+(?!not\b|never\b)[a-z]+',
]
WAITING_RE = re.compile(r'\b(pausing|paused|waiting|holding|standing by)\s+(until|for|on)\b', re.I)
WAITING_PREV_RE = re.compile(r'\b(was|were|is|are|been)\s+$', re.I)
STOP_WAIT_OK = re.compile(r'\b(woken session|its done-message|done-message)\b[^.\r\n]*\b(resum|wake)', re.I)
QUOTED_ANNOUNCE = re.compile(r'(?im)^\W{0,3}["\u201c`]\s*(next\b[^.\r\n]{0,12}:|i.ll\s|i will\s)')
# A wake-up schedule as the last line: nothing but a time after the colon, so "Next run: add ready" is still announced work.
_TIME = (r'(?:in ~?\d+ ?(?:s|m|h|mins?|minutes?|hours?)'
         r'|(?:at )?(?:(?:(?:\d{4}-)?\d\d-\d\d|today|tomorrow|(?:mon|tue|wed|thu|fri|sat|sun)[a-z]*) )?~?\d{1,2}:\d\d(?: ?(?:Z|UTC|CST|CDT))?)')
SCHEDULE_LINE = re.compile(r'[\s>*_#-]*next (?:check|wake(?:-?up)?|run)[*_]*\s*:[*_\s]*' + _TIME + r'[\s.*_]*', re.I)


def _drop_schedule_line(text):
    head, _, last = text.rstrip().rpartition('\n')
    return head if SCHEDULE_LINE.fullmatch(last) else text


def _waiting_hit(text):
    # not after was/were/is/are/been: "UI/UX was waiting on two jobs" describes another session (#2951)
    for m in WAITING_RE.finditer(text):
        if not WAITING_PREV_RE.search(text[:m.start()]):
            return m
    return None


def test_stop_announce(text):
    """The matched announcement phrase, or '' when the turn may end."""
    text = _drop_schedule_line(text or '')
    if not text:
        return ''
    m = QUOTED_ANNOUNCE.search(text)
    if m:
        return m.group(0).strip()
    text = re.sub(r'(?s)```.*?```', ' ', text)
    text = re.sub(r'`[^`\r\n]*`', ' ', text)
    text = re.sub(r'"[^"\r\n]*"', ' ', text)
    text = re.sub(r'\u201c[^\u201d\r\n]*\u201d', ' ', text)
    if STOP_WAIT_OK.search(text):
        return ''
    for p in STOP_ANNOUNCING:
        m = _waiting_hit(text) if p is None else re.search(p, text)
        if m:
            hit = m.group(0).strip()
            for a in STOP_QUEUE_DONE:
                if re.search(a, text, re.I):
                    return ''
            return hit
    return ''


# ---- queue half (stop-guard-queue.ps1) ----
def select_open_queue_item(queue_text, skip, is_open, max_lookups=4):
    """The first queue line whose issue is open and not skipped, or ''."""
    looked = 0
    for line in re.split(r'\r?\n', queue_text or ''):
        m = re.match(r'\s*#(\d+)\b', line)
        if not m:
            continue
        n = m.group(1)
        if re.search(r'\(blocked', line, re.I) or n in skip:
            continue
        if looked >= max_lookups:
            break
        looked += 1
        if is_open(n):
            return line.strip()
    return ''


def get_session_area(cwd, transcript=''):
    """build/session-area.txt, else the first docs/queues/areas.txt 'regex | area' line matching the cwd. '' = unknown."""
    f = os.path.join(cwd, 'build', 'session-area.txt')
    if os.path.isfile(f):
        with open(f, encoding='utf-8', errors='replace') as fh:
            a = fh.readline().strip()
        if a:
            return a
    amap = os.path.join(cwd, 'docs', 'queues', 'areas.txt')
    if os.path.isfile(amap):
        with open(amap, encoding='utf-8', errors='replace') as fh:
            lines = fh.read().splitlines()
        cwd_n = cwd.replace('\\', '/')
        for l in lines:
            if re.match(r'\s*#', l) or '|' not in l:
                continue
            rx, area = [s.strip() for s in l.split('|', 1)]
            if rx.lower().startswith('prompt:'):
                if transcript and area and os.path.isfile(transcript):
                    with open(transcript, 'rb') as t:
                        head = t.read(61440).decode('utf-8', errors='replace')
                    if re.search(rx[7:], head, re.I):
                        return area
                continue
            if rx and area and re.search(rx, cwd_n, re.I):
                return area
    return ''


def _remaining():
    return _deadline[0] - time.monotonic() if _deadline[0] else BUDGET


def get_queue_text(cwd, area):
    """The queue file from origin/staging, else the working copy."""
    try:
        left = _remaining()
        if left > 0.2:
            r = subprocess.run(['git', '-C', cwd, 'show', 'origin/staging:docs/queues/%s.txt' % area], capture_output=True,
                               text=True, timeout=min(5, left))
            if r.returncode == 0 and r.stdout:
                return r.stdout
    except Exception:
        pass
    f = os.path.join(cwd, 'docs', 'queues', '%s.txt' % area)
    if os.path.isfile(f):
        with open(f, encoding='utf-8', errors='replace') as fh:
            return fh.read()
    return ''


def get_valid_blocks(lines, is_live, today=None):
    """Issue numbers of build/session-blocked.txt lines whose reason still holds (#2560)."""
    today = today or datetime.date.today()
    valid = []
    for line in lines:
        m = re.search(r'#(\d+)', line)
        if not m:
            continue
        n = m.group(1)
        dates = re.findall(r'\b(20\d\d-\d\d-\d\d)\b', line)
        if dates:
            try:
                d = datetime.date.fromisoformat(dates[-1])
                if (today - d).days > 2:
                    continue
            except ValueError:
                pass
        ok = False
        if re.search(r'\b(the )?user\b', line, re.I) or (
                re.search(r'\b(waiting|waits|blocked)\b', line, re.I)
                and re.search(r'\b(Lighting|Terrain|Art|Tools|UI/UX|Progression|Water|Space|Infrastructure|coordinator)\b', line, re.I)):
            ok = True
        if not ok:
            for mm in re.finditer(r'#(\d+)', line):
                if mm.group(1) != n and is_live('issue', mm.group(1)):
                    ok = True
                    break
        if not ok:
            for mm in re.finditer(r'\b(\d{8,})\b', line):
                if is_live('run', mm.group(1)):
                    ok = True
                    break
        if ok:
            valid.append(n)
    return valid


def _gh(args):
    try:
        left = _remaining()
        if left <= 0.2:
            return ''
        r = subprocess.run(['gh'] + args, capture_output=True, text=True, timeout=min(5, left))
        return r.stdout.strip() if r.returncode == 0 else ''
    except Exception:
        return ''


# ---- the hook ----
def _last_text_from_transcript(path):
    last = ''
    with open(path, 'rb') as fh:
        fh.seek(0, 2)
        size = fh.tell()
        fh.seek(max(0, size - TAIL_BYTES))
        lines = fh.read().decode('utf-8', errors='replace').splitlines()[-40:]
        if size > TAIL_BYTES:
            lines = lines[1:]  # the first line is probably cut
    for line in lines:
        try:
            o = json.loads(line)
            content = (o.get('message') or {}).get('content')
            if o.get('type') == 'assistant' and content:
                if isinstance(content, str):
                    t = content
                else:
                    t = '\n'.join(c.get('text', '') for c in content if isinstance(c, dict) and c.get('type') == 'text')
                if t:
                    last = t
        except Exception:
            pass
    return last


def _rm(path):
    try:
        os.remove(path)
    except OSError:
        pass


def decide(hook, env, now=None):
    """Return the JSON block string to print, or '' to allow the stop."""
    if env.get('CLAUDE_LOCAL') == '1' or env.get('RAYLIBGAME_STOP_GUARD') == '0':
        return ''
    _deadline[0] = time.monotonic() + BUDGET
    cwd = str(hook.get('cwd') or '').replace('\\', '/')
    stop_all = env.get('RAYLIBGAME_STOP_ALL_FILE')
    if not stop_all:
        m = re.match(r'^(.*?)/\.claude/worktrees/', cwd, re.I)
        if m:
            stop_all = m.group(1) + '/build/stop-all-work'
        else:
            m = re.match(r'^(.*)/RaylibGame-[^/]+(/|$)', cwd, re.I)
            if m:
                stop_all = m.group(1) + '/RaylibGame/build/stop-all-work'
            else:
                m = re.match(r'^(.*/lanes/[^/]+)/(repo|wt)(/|$)', cwd)
                if m:
                    stop_all = m.group(1) + '/repo/build/stop-all-work'
    if stop_all and os.path.exists(stop_all):
        return ''
    if not (re.search(r'/\.claude/worktrees/', cwd, re.I) or re.search(r'/RaylibGame-[^/]+(/|$)', cwd, re.I)
            or re.search(LANE_RE, cwd)):
        return ''
    if os.path.exists(os.path.join(cwd, 'build', 'restart-requested')):
        return ''
    transcript = str(hook.get('transcript_path') or '')
    text = str(hook.get('last_assistant_message') or '')
    if not text and transcript and os.path.isfile(transcript):
        text = _last_text_from_transcript(transcript)

    tmp = env.get('TEMP') or '/tmp'
    sid = re.sub(r'[^A-Za-z0-9_-]', '', str(hook.get('session_id') or ''))
    state = os.path.join(tmp, 'stop-guard-%s.count' % sid)
    log = os.path.join(tmp, 'stop-guard.log')
    wait = os.path.join(tmp, 'cw-wait-%s.txt' % sid)
    now = now or time.time()
    if sid and os.path.isfile(wait) and (now - os.path.getmtime(wait)) / 60 < 3:
        _rm(state)
        return ''
    hit = test_stop_announce(text)

    qitem = ''
    area = ''
    try:
        area = get_session_area(cwd, transcript)
        if area:
            skip = []
            skip_file = os.path.join(cwd, 'build', 'session-blocked.txt')
            if os.path.isfile(skip_file):
                def is_live(kind, id_):
                    if env.get('RAYLIBGAME_STOP_GUARD_LIVE'):
                        return id_ in env['RAYLIBGAME_STOP_GUARD_LIVE'].split(',')
                    if _remaining() < 4:
                        return True  # out of budget: believe the line
                    if kind == 'run':
                        s = _gh(['run', 'view', id_, '--repo', REPO, '--json', 'status', '--jq', '.status'])
                        return bool(s) and s != 'completed'
                    return _gh(['api', 'repos/%s/issues/%s' % (REPO, id_), '--jq', '.state']) == 'open'
                with open(skip_file, encoding='utf-8', errors='replace') as fh:
                    skip = get_valid_blocks(fh.read().splitlines(), is_live)

            def is_open(n):
                if env.get('RAYLIBGAME_STOP_GUARD_OPEN'):
                    return n in env['RAYLIBGAME_STOP_GUARD_OPEN'].split(',')
                if _remaining() < 2:
                    return False
                out = _gh(['issue', 'view', n, '--repo', REPO, '--json', 'state,labels'])
                if not out:
                    return False
                j = json.loads(out)
                return j.get('state') == 'OPEN' and not any(l.get('name') == 'fixed in open PR' for l in j.get('labels', []))
            qitem = select_open_queue_item(get_queue_text(cwd, area), skip, is_open)
    except Exception as e:
        qitem = ''
        _append(log, '%s queue check failed: %s' % (_stamp(), e))
    if not hit and not qitem:
        _rm(state)
        return ''
    if not hit:
        hit = 'queue: ' + qitem

    # State file "<refusals> <transcript bytes at the last refusal>"; the count resets when a tool call appears since (#2560).
    n = 0
    off = 0
    if os.path.isfile(state) and (now - os.path.getmtime(state)) / 60 < 30:
        try:
            parts = open(state, encoding='utf-8').read().split()
            n = int(parts[0])
            if len(parts) > 1:
                off = int(parts[1])
        except Exception:
            n, off = 0, 0
    size = 0
    if transcript and os.path.isfile(transcript):
        size = os.path.getsize(transcript)
        if n > 0 and size > off:
            with open(transcript, 'rb') as fh:
                fh.seek(max(off, size - TAIL_BYTES))  # only the tail, however much the transcript grew
                buf = fh.read(size - fh.tell()).decode('utf-8', errors='replace')
            if re.search(r'"type"\s*:\s*"tool_use"', buf):
                n = 0
    if n >= CAP:
        _append(log, "%s %s cap reached after %d refusals with no tool call; stop allowed ('%s')" % (_stamp(), sid, n, hit))
        _rm(state)
        return ''
    with open(state, 'w', encoding='utf-8') as fh:
        fh.write('%d %d\n' % (n + 1, size))
    _append(log, "%s %s refused (%d/%d): '%s'" % (_stamp(), sid, n + 1, CAP, hit))
    wait_hint = (" Waiting on code_worker jobs? Run tools/cw-wait.sh <job-id>... in the background (run_in_background): "
                 "you may stop while it runs and are woken when they finish.")
    if qitem:
        reason = ('Your queue (%s) has an open item: %s. Take it now (CLAUDE.md, Don\'t wait; my_queue(area="%s") lists the rest). '
                  'If it is blocked, add its number and the reason to build/session-blocked.txt and comment on the issue; '
                  'then you may stop.' % (area, qitem, area)) + wait_hint
    elif area:
        reason = ("Your last message names work you have not done ('%s'). Do it now, or take the next item of my_queue(area=\"%s\") "
                  "(CLAUDE.md, Don't wait). To stop, say which queue items are done or blocked, and on what." % (hit, area)) + wait_hint
    else:
        reason = ("Your last message names work you have not done ('%s'). Do it now, or take the next Ready issue of your area "
                  "(CLAUDE.md, Don't wait). To stop, say which queue items are done or blocked, and on what." % hit) + wait_hint
    return json.dumps({'decision': 'block', 'reason': reason}, separators=(',', ':'))


def _stamp():
    return datetime.datetime.now().strftime('%Y-%m-%dT%H:%M:%S')


def _append(path, line):
    try:
        with open(path, 'a', encoding='utf-8') as fh:
            fh.write(line + '\n')
    except OSError:
        pass


def main():
    try:
        raw = sys.stdin.read()
        if not raw.strip():
            return 0
        hook = json.loads(raw)
        if not isinstance(hook, dict):
            return 0
        out = decide(hook, os.environ)
        if out:
            sys.stdout.write(out + '\n')
        return 0
    except Exception:
        return 0


if __name__ == '__main__':
    sys.exit(main())
