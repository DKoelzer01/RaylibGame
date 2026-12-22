"""Tests for .claude/hooks/stop_guard.py (#4823). Run: python3 -I -m unittest discover -s tests/hooks -p 'test_*.py'"""
import datetime
import json
import os
import subprocess
import sys
import tempfile
import time
import unittest

HOOKS = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '.claude', 'hooks')
HOOK = os.path.join(HOOKS, 'stop_guard.py')
sys.path.insert(0, HOOKS)
import stop_guard as g  # noqa: E402


class Classify(unittest.TestCase):
    def test_announcements(self):
        for t in ('Next: fix the thing', "I'll start on the queue now", 'Up next is the lod work', 'Waiting for the run to finish',
                  'I will merge it', 'Then I\'ll push it', 'the next step is review', 'Remaining: 3 items'):
            self.assertTrue(g.test_stop_announce(t), t)

    def test_plain_ends(self):
        for t in ('Done. PR #12 merged.', '', 'UI/UX was waiting on two jobs', 'I will not do that', 'The PR is open.'):
            self.assertEqual(g.test_stop_announce(t), '', t)

    def test_schedule_line_allowed(self):
        for t in ('Next check: 18:00', 'PR #12 is open.\n\nNext wake: ~06:15Z.\n', '**Next run:** 2026-12-22 08:00 CST',
                  'Done.\nNext check: in 30 min'):
            self.assertEqual(g.test_stop_announce(t), '', t)

    def test_next_work_still_refused(self):
        for t in ('Next: do X', 'Next run: add ready when CI is ok', 'Next check: 18:00, then merge the rest',
                  'Next: fix it\nNext check: 18:00', 'Next check: 18:00\nI will fix it'):
            self.assertTrue(g.test_stop_announce(t), t)

    def test_quoted_text_dropped(self):
        self.assertEqual(g.test_stop_announce('The hook matches "I\'ll start" and `next: x` phrases.'), '')
        self.assertEqual(g.test_stop_announce('Sample: ```\nNext: x\n``` Done.'), '')

    def test_queue_done_lets_it_end(self):
        self.assertEqual(g.test_stop_announce("Every item is done or blocked. I'll start nothing."), '')
        self.assertTrue(g.test_stop_announce("Item blocked. Next: I'll start Y."))

    def test_wait_ok(self):
        self.assertEqual(g.test_stop_announce("Waiting for the woken session's done-message to resume me."), '')

    def test_select_open_queue_item(self):
        q = '#1 a\n#2 b (blocked on x)\n#3 c\n#4 d\n'
        self.assertEqual(g.select_open_queue_item(q, ['1'], lambda n: n in ('3', '4')), '#3 c')
        self.assertEqual(g.select_open_queue_item(q, [], lambda n: False), '')
        self.assertEqual(g.select_open_queue_item(q, [], lambda n: True, max_lookups=0), '')

    def test_valid_blocks(self):
        today = datetime.date(2026, 12, 21)
        lines = ['#10 waiting on the user 2026-12-20', '#11 old, user 2026-12-01', '#12 past my context limit',
                 '#13 blocked by #99', '#14 run 12345678 pending']
        live = lambda kind, i: i in ('99', '12345678')
        self.assertEqual(g.get_valid_blocks(lines, live, today), ['10', '13', '14'])

    def test_session_area(self):
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, 'docs/queues'))
            with open(os.path.join(d, 'docs/queues/areas.txt'), 'w') as f:
                f.write('# c\nRaylibGame-lod | lighting\nprompt:you are UI | ui\n')
            lod = os.path.join(d, 'RaylibGame-lod')
            os.makedirs(os.path.join(lod, 'docs/queues'))
            os.rename(os.path.join(d, 'docs/queues/areas.txt'), os.path.join(lod, 'docs/queues/areas.txt'))
            self.assertEqual(g.get_session_area(lod), 'lighting')
            self.assertEqual(g.get_session_area(d), '')
            tr = os.path.join(d, 't.jsonl')
            with open(tr, 'w') as f:
                f.write('You are UI/UX')
            other = os.path.join(d, 'other')
            os.makedirs(os.path.join(other, 'docs/queues'))
            with open(os.path.join(other, 'docs/queues/areas.txt'), 'w') as f:
                f.write('prompt:you are UI | ui\n')
            self.assertEqual(g.get_session_area(other, tr), 'ui')
            self.assertEqual(g.get_session_area(other), '')
            os.makedirs(os.path.join(other, 'build'))
            with open(os.path.join(other, 'build/session-area.txt'), 'w') as f:
                f.write('water\n')
            self.assertEqual(g.get_session_area(other), 'water')


class HookProcess(unittest.TestCase):
    g = g
    def setUp(self):
        self.td = tempfile.TemporaryDirectory()
        self.tmp = os.path.join(self.td.name, 'tmp')
        os.makedirs(self.tmp)
        self.cwd = os.path.join(self.td.name, 'RaylibGame-lod')
        os.makedirs(os.path.join(self.cwd, 'build'))

    def tearDown(self):
        self.td.cleanup()

    def run_hook(self, msg, cwd=None, sid='s1', env_extra=None, transcript=None):
        env = {k: v for k, v in os.environ.items() if not k.startswith('RAYLIBGAME_') and k != 'CLAUDE_LOCAL'}
        env['TEMP'] = self.tmp
        env['TMPDIR'] = os.path.join(self.td.name, 'decoy-tmp')
        env['RAYLIBGAME_STOP_ALL_FILE'] = os.path.join(self.td.name, 'none', 'stop-all-work')
        env.update(env_extra or {})
        hook = {'cwd': cwd or self.cwd, 'session_id': sid, 'last_assistant_message': msg}
        if transcript:
            hook['transcript_path'] = transcript
        p = subprocess.run([sys.executable, '-I', HOOK], input=json.dumps(hook), capture_output=True, text=True, env=env, timeout=30)
        self.assertEqual(p.returncode, 0)
        return json.loads(p.stdout) if p.stdout.strip() else None

    def test_announcement_refused(self):
        out = self.run_hook("Next: I'll fix it")
        self.assertEqual(out['decision'], 'block')
        self.assertIn('names work you have not done', out['reason'])

    def test_schedule_line_allowed_by_hook(self):
        self.assertIsNone(self.run_hook('All done.\nNext check: 18:00'))
        self.assertEqual(self.run_hook('Next: do X', sid='s2')['decision'], 'block')

    def test_clean_message_allowed(self):
        self.assertIsNone(self.run_hook('All done.'))

    def test_user_root_session_allowed(self):
        root = os.path.join(self.td.name, 'RaylibGame')
        os.makedirs(root)
        self.assertIsNone(self.run_hook("Next: x", cwd=root))

    def test_lane_checkout_guarded(self):
        lane = os.path.join(self.td.name, 'lanes', 'coordinator-22', 'repo')
        os.makedirs(lane)
        self.assertEqual(self.run_hook("Next: x", cwd=lane)['decision'], 'block')

    def test_off_switches(self):
        self.assertIsNone(self.run_hook('Next: x', env_extra={'CLAUDE_LOCAL': '1'}))
        self.assertIsNone(self.run_hook('Next: x', env_extra={'RAYLIBGAME_STOP_GUARD': '0'}))

    def test_stop_all_work_file(self):
        f = os.path.join(self.td.name, 'stop-all-work')
        open(f, 'w').close()
        self.assertIsNone(self.run_hook('Next: x', env_extra={'RAYLIBGAME_STOP_ALL_FILE': f}))

    def test_restart_marker(self):
        open(os.path.join(self.cwd, 'build', 'restart-requested'), 'w').close()
        self.assertIsNone(self.run_hook('Next: x'))

    def test_cw_wait_fresh_and_stale(self):
        w = os.path.join(self.tmp, 'cw-wait-s1.txt')
        open(w, 'w').close()
        self.assertIsNone(self.run_hook('Next: x'))
        old = time.time() - 600
        os.utime(w, (old, old))
        self.assertEqual(self.run_hook('Next: x')['decision'], 'block')

    def test_cap_after_five_refusals(self):
        for _ in range(5):
            self.assertEqual(self.run_hook('Next: x')['decision'], 'block')
        self.assertIsNone(self.run_hook('Next: x'))  # cap: stop allowed, count reset
        self.assertEqual(self.run_hook('Next: x')['decision'], 'block')

    def test_queue_item_refuses_despite_clean_message(self):
        os.makedirs(os.path.join(self.cwd, 'docs/queues'))
        with open(os.path.join(self.cwd, 'build/session-area.txt'), 'w') as f:
            f.write('lighting\n')
        with open(os.path.join(self.cwd, 'docs/queues/lighting.txt'), 'w') as f:
            f.write('#7 do the light\n#8 later\n')
        out = self.run_hook('Queue empty.', env_extra={'RAYLIBGAME_STOP_GUARD_OPEN': '7'})
        self.assertIn('has an open item: #7 do the light', out['reason'])
        self.assertIsNone(self.run_hook('Queue empty.', sid='s2', env_extra={'RAYLIBGAME_STOP_GUARD_OPEN': '99'}))
        with open(os.path.join(self.cwd, 'build/session-blocked.txt'), 'w') as f:
            f.write('#7 waiting on the user\n')
        self.assertIsNone(self.run_hook('Queue empty.', sid='s3', env_extra={'RAYLIBGAME_STOP_GUARD_OPEN': '7'}))

    def test_message_from_transcript(self):
        tr = os.path.join(self.td.name, 't.jsonl')
        with open(tr, 'w') as f:
            f.write(json.dumps({'type': 'assistant', 'message': {'content': [{'type': 'text', 'text': "Next: go"}]}}) + '\n')
        self.assertEqual(self.run_hook('', transcript=tr)['decision'], 'block')

    def _tr(self, *objs):
        tr = os.path.join(self.td.name, 't.jsonl')
        with open(tr, 'w') as f:
            for o in objs:
                f.write(json.dumps(o) + '\n')
        return tr

    def test_tool_use_resets_cap(self):
        tr = self._tr({'type': 'assistant', 'message': {'content': [{'type': 'text', 'text': 'hi'}]}})
        for _ in range(5):
            self.assertEqual(self.run_hook('Next: x', transcript=tr)['decision'], 'block')
        with open(tr, 'a') as f:
            f.write(json.dumps({'type': 'assistant', 'message': {'content': [{'type': 'tool_use', 'name': 'Bash'}]}}) + '\n')
        self.assertEqual(self.run_hook('Next: x', transcript=tr)['decision'], 'block')  # count was reset, not capped
        self.assertEqual(open(os.path.join(self.tmp, 'stop-guard-s1.count')).read().split()[0], '1')

    def test_state_file_uses_temp_not_tmpdir(self):
        self.run_hook('Next: x')
        self.assertTrue(os.path.isfile(os.path.join(self.tmp, 'stop-guard-s1.count')))

    def test_stop_all_work_for_lane_paths(self):
        lane = os.path.join(self.td.name, 'lanes', 'coordinator-22')
        wt = os.path.join(lane, 'wt', 'task')
        os.makedirs(wt)
        os.makedirs(os.path.join(lane, 'repo', 'build'))
        env = {'RAYLIBGAME_STOP_ALL_FILE': ''}
        self.assertEqual(self.run_hook('Next: x', cwd=wt, env_extra=env)['decision'], 'block')
        open(os.path.join(lane, 'repo', 'build', 'stop-all-work'), 'w').close()
        self.assertIsNone(self.run_hook('Next: x', cwd=wt, env_extra=env))
        self.assertIsNone(self.run_hook('Next: x', cwd=os.path.join(lane, 'repo'), env_extra=env))

    def test_worktree_with_git_file(self):
        wt = os.path.join(self.td.name, 'lanes', 'l', 'wt', 'task')
        os.makedirs(wt)
        with open(os.path.join(wt, '.git'), 'w') as f:
            f.write('gitdir: /nonexistent\n')
        os.makedirs(os.path.join(wt, 'docs/queues'))
        with open(os.path.join(wt, 'docs/queues/x.txt'), 'w') as f:
            f.write('#7 item\n')
        os.makedirs(os.path.join(wt, 'build'))
        with open(os.path.join(wt, 'build/session-area.txt'), 'w') as f:
            f.write('x\n')
        out = self.run_hook('Done.', cwd=wt, env_extra={'RAYLIBGAME_STOP_GUARD_OPEN': '7'})
        self.assertIn('#7 item', out['reason'])  # git show fails, the working copy is read

    def test_gh_absent_or_failing_fails_open(self):
        os.makedirs(os.path.join(self.cwd, 'docs/queues'))
        with open(os.path.join(self.cwd, 'build/session-area.txt'), 'w') as f:
            f.write('lighting\n')
        with open(os.path.join(self.cwd, 'docs/queues/lighting.txt'), 'w') as f:
            f.write('#7 do the light\n')
        empty = os.path.join(self.td.name, 'emptybin')
        os.makedirs(empty)
        self.assertIsNone(self.run_hook('Done.', env_extra={'PATH': empty}))  # no gh, no git
        fake = os.path.join(self.td.name, 'failbin')
        os.makedirs(fake)
        g = os.path.join(fake, 'gh')
        with open(g, 'w') as f:
            f.write('#!/bin/sh\nexit 1\n')
        os.chmod(g, 0o755)
        self.assertIsNone(self.run_hook('Done.', sid='s2', env_extra={'PATH': fake + os.pathsep + os.environ['PATH']}))

    def test_budget_cutoffs(self):
        g = self.g
        g._deadline[0] = time.monotonic() - 1
        self.assertEqual(g._gh(['version']), '')  # out of budget: no call
        self.assertEqual(g.get_queue_text(self.cwd, 'nope'), '')
        g._deadline[0] = time.monotonic() + 8
        self.assertLessEqual(g._remaining(), 8)
        g._deadline[0] = 0.0

    def test_transcript_tail_only(self):
        tr = os.path.join(self.td.name, 'big.jsonl')
        with open(tr, 'w') as f:
            f.write(json.dumps({'type': 'assistant', 'message': {'content': 'Next: old'}}) + '\n')
            f.write(('x' * 1000 + '\n') * 1200)
            f.write(json.dumps({'type': 'assistant', 'message': {'content': 'All done.'}}) + '\n')
        self.assertEqual(self.g._last_text_from_transcript(tr), 'All done.')
        self.assertIsNone(self.run_hook('', transcript=tr))

    def test_fail_open_on_bad_input(self):
        for data in ('', 'garbage', '[]'):
            p = subprocess.run([sys.executable, '-I', HOOK], input=data, capture_output=True, text=True, timeout=30)
            self.assertEqual((p.returncode, p.stdout), (0, ''))


if __name__ == '__main__':
    unittest.main()
