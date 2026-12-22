"""Tests for .claude/hooks/lookup_hint.py (#4823). Run: python3 -I -m unittest discover -s tests/hooks -p 'test_*.py'

The classifier cases are those of .claude/hooks/lookup-gate.tests.ps1. No test touches the network: the reachability
probe is answered from its cache file in a temp dir."""
import json
import os
import re
import subprocess
import sys
import tempfile
import time
import unittest
from unittest import mock

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
HOOKS = os.path.join(REPO, '.claude', 'hooks')
HOOK = os.path.join(HOOKS, 'lookup_hint.py')
sys.path.insert(0, HOOKS)
import lookup_hint as g  # noqa: E402

# 'read' = a source read, 'whole' = a search of the whole checkout, '' = not a source read
BASH = [
    ('read', 'grep -n "simSpeed" src/engine/factory.cpp | head -8'),
    ('read', 'cd /c/Users/dewey/RaylibGame-c9log; grep -n "gPrewarmStarted" src/engine/gpucompute.cpp'),
    ('read', 'cd x && grep -n "^sand " resources/data/items.txt | cut -c1-60'),
    ('read', 'sed -n 1,20p tests/scenarios/factory_assembler_pick.cpp | grep include'),
    ('read', 'cat src/engine/voxel.cpp'),
    ('read', 'ls src/engine/*.cpp | xargs grep -l Foo'),
    ('read', 'find src -name "*.cpp" -exec grep -l Foo {} +'),
    ('read', 'git show origin/staging:src/engine/voxel.cpp | head -50'),
    ('read', 'awk "/Foo/" src/engine/factory.cpp'),
    ('read', 'perl -ne "print if /x/" src/engine/factory.cpp'),
    ('read', 'git log -p -- src/engine/factory.cpp | tail -40'),
    ('read', 'echo start; cat C:/Users/dewey/RaylibGame/src/engine/factory.cpp'),
    ('whole', 'rg Foo'),
    ('whole', 'grep -rn Foo .'),
    ('whole', 'git grep -n Foo'),
    ('whole', 'find . -name "*.cpp" | xargs grep Foo'),
    ('whole', 'cd %s && rg -n Foo' % REPO),
    ('whole', 'grep -rn Foo *'),
    ('whole', 'ls -R | xargs grep Foo'),
    ('', 'grep -rn "Fixes" .claude/skills/*/SKILL.md .claude/agents/*.md'),
    ('', 'git add src/engine/factory.cpp tests/scenarios/x.cpp && git commit -q -m "x" && git push -q origin b 2>&1 '
         '| grep -v "^remote:" | tail -1'),
    ('', "sed -i 's/$/\r/' tests/scenarios/factory_gem_byproduct.cpp"),
    ('', 'perl -pi -e "s/a/b/" src/engine/factory.cpp'),
    ('', "cat > build/pr.md <<'EOF'\nFixes #1. grep src/engine/factory.cpp shows head and tail\ncat src/x.cpp\nEOF\n"
         'gh pr create --body-file build/pr.md'),
    ('', 'gh issue create --title "grep src/ is refused" --body "cat src/engine/x.cpp"'),
    ('', 'git diff --stat origin/staging..HEAD | tail -2'),
    ('', 'git log --oneline -- src/engine/factory.cpp | head -5'),
    ('', 'cmake --build build/check -j 4 2>&1 | grep -E "error|warning" | head'),
    ('', 'rg -n FAIL tools/ci'),
    ('', 'grep -rn Foo tools docs'),
    ('', 'find . -name "*.log"'),
    ('', 'ls -la src/engine'),
    ('', 'tools/quiet.sh -- tools/sandbox.sh "$TESTS --gtest_brief=1"'),
    ('', 'git status --short | head -30'),
    ('', 'git -C C:/Users/dewey/RaylibGame-p2-scale log --oneline -8 origin/staging..HEAD; '
         'ls Z:/claude-media/agent-runs/p2-scale 2>&1 | head'),
    ('', 'grep -rn -i -E "foo|bar" Z:/claude-media/notes/2026-12-09-claude-md-audit.md '
         'Z:/claude-media/notes/tools-and-ci/*2026-12-10*'),
]
POWERSHELL = [
    ('read', 'Get-ChildItem -Recurse src | Select-String "Foo"'),
    ('read', 'Get-Content src\\engine\\factory.cpp -TotalCount 40'),
    ('read', 'sls Foo .\\src\\engine\\*.cpp'),
    ('whole', 'Get-ChildItem -Recurse -Filter *.cpp | Select-String Foo'),
    ('', 'Get-ChildItem -Recurse tools\\ci | Select-String FAIL'),
]
GREP = [
    ('read', {'pattern': 'Foo', 'path': 'src/engine'}),
    ('read', {'pattern': 'Foo', 'type': 'cpp'}),
    ('whole', {'pattern': 'Foo'}),
    ('whole', {'pattern': 'Foo', 'path': REPO}),
    ('whole', {'pattern': 'Foo', 'glob': '*.txt'}),
    ('', {'pattern': 'Foo', 'path': 'build/logs'}),
    ('', {'pattern': 'Foo', 'glob': '*.md'}),
    ('', {'pattern': 'Foo', 'glob': 'tools/**'}),
]


def kind(read):
    return '' if read is None else 'whole' if read['whole'] else 'read'


class Classify(unittest.TestCase):
    def test_cases(self):
        cases = ([('Bash', w, {'command': c}) for w, c in BASH]
                 + [('PowerShell', w, {'command': c}) for w, c in POWERSHELL]
                 + [('Grep', w, a) for w, a in GREP])
        for tool, want, arg in cases:
            with self.subTest(tool=tool, arg=arg):
                self.assertEqual(kind(g.get_source_read(tool, arg, REPO)), want)

    def test_relative_args_after_cd_home(self):
        with tempfile.TemporaryDirectory() as home:
            os.makedirs(os.path.join(home, 'co', 'src', 'engine'))
            os.makedirs(os.path.join(home, 'co', 'tools'))
            with mock.patch.dict(os.environ, {'HOME': home, 'USERPROFILE': home}):
                for want, command in (('', 'cd ~/co && rg -n Foo tools'),
                                      ('', 'cd ~ && cd co && grep -rn Foo tools'),
                                      ('whole', 'cd ~/co && rg -n Foo .'),
                                      ('whole', 'cd ~/co && rg -n Foo')):
                    with self.subTest(command=command):
                        self.assertEqual(kind(g.get_source_read('Bash', {'command': command}, REPO)), want)

    def test_deny_text_matches_ps1(self):
        with open(os.path.join(HOOKS, 'lookup-hint.ps1'), encoding='utf-8') as fh:
            why = re.search(r'^\$why = "(.*)"$', fh.read(), re.M).group(1)
        self.assertEqual(g.DENY, why.replace('""', '"'))


class Hook(unittest.TestCase):
    """A temp checkout: a.cpp changed, b.cpp untracked, c.cpp as on origin/staging."""

    def setUp(self):
        self.td = tempfile.TemporaryDirectory()
        self.home = os.path.join(self.td.name, 'home')
        os.makedirs(os.path.join(self.home, '.claude'))
        self.repo = os.path.join(self.td.name, 'repo')
        os.makedirs(os.path.join(self.repo, 'src', 'engine'))
        self._write('a.cpp')
        self._write('c.cpp')
        self._git('init', '-q')
        self._git('add', '.')
        self._git('commit', '-q', '-m', 'base')
        self._git('update-ref', 'refs/remotes/origin/staging', 'HEAD')
        self._write('a.cpp', 'changed\n')
        self._write('b.cpp')
        self._probe('up')
        self.env = {'HOME': self.home, 'TEMP': self.td.name}

    def tearDown(self):
        self.td.cleanup()

    def _write(self, name, text='x\n'):
        with open(os.path.join(self.repo, 'src', 'engine', name), 'w') as fh:
            fh.write(text)

    def _git(self, *args):
        subprocess.run(['git', '-C', self.repo, '-c', 'user.name=t', '-c', 'user.email=t@example.invalid',
                        '-c', 'commit.gpgsign=false'] + list(args), check=True, capture_output=True)

    def _probe(self, state):
        with open(os.path.join(self.td.name, 'claude-lookup-probe.txt'), 'w') as fh:
            fh.write('%d %s\n' % (time.time(), state))

    def _log(self):
        path = os.path.join(self.home, '.claude', 'lookup-gate.log')
        if not os.path.exists(path):
            return ''
        with open(path) as fh:
            return fh.read()

    def event(self, command, **extra):
        return dict({'hook_event_name': 'PreToolUse', 'tool_name': 'Bash', 'session_id': 's-1', 'cwd': self.repo,
                     'tool_input': {'command': command}}, **extra)

    def test_own_files_allowed(self):
        for command in ('cat src/engine/a.cpp', 'cat src/engine/a.cpp src/engine/b.cpp',
                        'cd %s && head src/engine/b.cpp' % self.repo):
            self.assertEqual(g.decide(self.event(command), self.env), '', command)
        self.assertIn('s-1 allow own', self._log())

    def test_other_files_denied(self):
        for command in ('cat src/engine/c.cpp', 'cat src/engine/a.cpp src/engine/c.cpp', 'grep x src/engine',
                        'git show origin/staging:src/engine/a.cpp', 'rg x'):
            out = json.loads(g.decide(self.event(command), self.env))['hookSpecificOutput']
            self.assertEqual(out['permissionDecision'], 'deny', command)
            self.assertEqual(out['permissionDecisionReason'], g.DENY)
        self.assertIn('s-1 deny Bash cat src/engine/c.cpp', self._log())

    def test_server_down_and_off_switch(self):
        ev = self.event('cat src/engine/c.cpp')
        for off in ('0', 'False', 'off'):
            self.assertEqual(g.decide(ev, dict(self.env, RAYLIBGAME_LOOKUP_GATE=off)), '')
        self._probe('down')
        self.assertEqual(g.decide(ev, self.env), '')
        self.assertIn('allow server-down', self._log())

    def test_post_tool_use_logs_misses_only(self):
        tool = 'mcp__deweyserver__code_grep'

        def post(event, response=None):
            ev = {'hook_event_name': event, 'tool_name': tool, 'session_id': 's-1', 'tool_response': response}
            self.assertEqual(g.decide(ev, self.env), '')

        post('PostToolUse', 'src/engine/a.cpp:1: x')
        self.assertEqual(self._log(), '')
        for response in (None, [], {'total_hits': 0}, {'matches': []}, 'unknown branch', {'error': 'x'}):
            before = self._log().count('s-1 miss ' + tool)
            post('PostToolUse', response)
            self.assertEqual(self._log().count('s-1 miss ' + tool), before + 1, response)
        post('PostToolUseFailure')
        self.assertIn('s-1 miss-failed ' + tool, self._log())

    def test_hook_json(self):
        env = {k: v for k, v in os.environ.items() if not k.startswith('RAYLIBGAME_')}
        env.update(self.env)

        def run(data):
            p = subprocess.run([sys.executable, '-I', HOOK], input=data, capture_output=True, text=True, env=env,
                               timeout=30)
            self.assertEqual(p.returncode, 0)
            return p.stdout

        self.assertIn('"permissionDecision":"deny"', run(json.dumps(self.event('cat src/engine/c.cpp'))))
        self.assertEqual(run(json.dumps(self.event('git status'))), '')
        self.assertEqual(run('garbage'), '')


if __name__ == '__main__':
    unittest.main()
